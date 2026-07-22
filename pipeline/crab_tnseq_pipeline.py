"""
CRAB (Carbapenem-Resistant Acinetobacter baumannii) Tn-seq 신규 후보 유전자 발굴 파이프라인
============================================================================================
데이터 출처: Geisinger et al. 2020, Nat Commun (DOI 10.1038/s41467-020-18301-2)
             ENA/SRA BioProjects: PRJNA636211/637031/638316/638415/639060

이 스크립트는 전체 분석 과정을 순서대로 재현하기 위한 개요다. 실제 실행은 원격 컴퓨트
(56-core 워크스테이션)에서 각 단계를 job으로 제출했으며, 이 파일은 그 절차를 하나의
선형 파이프라인으로 정리한 것이다.
"""

import subprocess, os

REFERENCE_ACCESSIONS = {
    "chromosome": "NZ_CP012004",  # A. baumannii ATCC 17978-mff, 3,857,743 bp
    "plasmid_pAB3": "NZ_CP012005",  # 148,955 bp
}

# ---------------------------------------------------------------------------
# STEP 1. 참조 유전체 및 주석 다운로드 (NCBI eutils)
# ---------------------------------------------------------------------------
def fetch_reference(accessions, outdir="reference"):
    """efetch로 FASTA + GFF3 다운로드, bowtie1 인덱스 및 samtools faidx 생성."""
    os.makedirs(outdir, exist_ok=True)
    for acc in accessions.values():
        subprocess.run([
            "curl", "-s",
            f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
            f"?db=nuccore&id={acc}&rettype=fasta&retmode=text",
            "-o", f"{outdir}/{acc}.fasta"
        ])
        subprocess.run([
            "curl", "-s",
            f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
            f"?db=nuccore&id={acc}&rettype=gff3&retmode=text",
            "-o", f"{outdir}/{acc}.gff3"
        ])
    # cat -> combined genome, then:
    subprocess.run(f"cat {outdir}/*.fasta > {outdir}/ATCC17978_genome.fasta", shell=True)
    subprocess.run(["bowtie-build", f"{outdir}/ATCC17978_genome.fasta", f"{outdir}/ATCC17978_bt1idx"])
    subprocess.run(["samtools", "faidx", f"{outdir}/ATCC17978_genome.fasta"])


# ---------------------------------------------------------------------------
# STEP 2. FASTQ 다운로드 (ENA) — 197개 run, Tn10 계열 매칭 2-timepoint 조건
# ---------------------------------------------------------------------------
def download_fastq(run_url_manifest, outdir="fastq", n_parallel=16):
    """manifest.tsv (run\turl\tmd5) 기반 병렬 다운로드.
    xargs -P N -d '\n' -I CMD bash -c "CMD" 패턴 사용 (필드분할 버그 회피를 위해
    run별로 완결된 curl 문장을 사전 생성)."""
    os.makedirs(outdir, exist_ok=True)
    script_lines = []
    with open(run_url_manifest) as f:
        for line in f:
            run, url, md5 = line.strip().split("\t")
            script_lines.append(
                f'curl -sL "https://{url}" -o "{outdir}/{run}.fastq.gz"'
            )
    with open("download_script.sh", "w") as f:
        f.write("\n".join(script_lines))
    cmd = "cat download_script.sh | xargs -P " + str(n_parallel) + " -d '\n' -I CMD bash -c \"CMD\""
    subprocess.run(cmd, shell=True)


# ---------------------------------------------------------------------------
# STEP 3. QC + 품질 트리밍 (cutadapt) — Tn10 리드는 이미 어댑터 제거된 상태로 확인됨
# ---------------------------------------------------------------------------
def trim_reads(run, indir="fastq", outdir="trimmed"):
    os.makedirs(outdir, exist_ok=True)
    subprocess.run([
        "cutadapt", "-q", "20", "-m", "16", "--max-n", "0.1",
        "-o", f"{outdir}/{run}.trim.fastq.gz", f"{indir}/{run}.fastq.gz"
    ])


# ---------------------------------------------------------------------------
# STEP 4. 참조유전체 매핑 (bowtie1, unique best-strata)
# ---------------------------------------------------------------------------
def map_reads(run, ref_index="reference/ATCC17978_bt1idx", indir="trimmed", outdir="bam"):
    os.makedirs(outdir, exist_ok=True)
    cmd = (
        f"bowtie -p 6 -v 1 -m 1 --best --strata -x {ref_index} "
        f"-q {indir}/{run}.trim.fastq.gz -S 2> {outdir}/{run}.bowtie.log | "
        f"samtools sort -@ 2 -o {outdir}/{run}.sorted.bam -"
    )
    subprocess.run(cmd, shell=True)
    subprocess.run(["samtools", "index", f"{outdir}/{run}.sorted.bam"])


# ---------------------------------------------------------------------------
# STEP 5. 삽입 위치 계수 (pysam, 5' 말단 위치·strand 기준)
# ---------------------------------------------------------------------------
def count_insertions(bam_path, out_csv):
    import pysam, csv
    from collections import Counter
    bam = pysam.AlignmentFile(bam_path, "rb")
    counts = Counter()
    for read in bam.fetch(until_eof=True):
        if read.is_unmapped:
            continue
        seqid = bam.get_reference_name(read.reference_id)
        if read.is_reverse:
            pos, strand = read.reference_end - 1, "-"
        else:
            pos, strand = read.reference_start, "+"
        counts[(seqid, pos, strand)] += 1
    with open(out_csv, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["seqid", "position", "strand", "count"])
        for (seqid, pos, strand), cnt in sorted(counts.items()):
            w.writerow([seqid, pos, strand, cnt])


# ---------------------------------------------------------------------------
# STEP 6. 유전자 좌표 매핑 (bisect 기반 구간탐색) + long/wide 테이블 생성
# ---------------------------------------------------------------------------
def aggregate_gene_counts(insertion_csv_dir, gene_coords_csv, out_long, out_wide):
    import pandas as pd, glob, os, bisect
    genes = pd.read_csv(gene_coords_csv)
    intervals = {}
    for seqid, sub in genes.groupby("seqid"):
        sub = sub.sort_values("start")
        intervals[seqid] = list(zip(sub["start"], sub["end"], sub["locus_tag"]))

    def gene_for_pos(seqid, pos):
        if seqid not in intervals:
            return None
        ivs = intervals[seqid]
        starts = [iv[0] for iv in ivs]
        i = bisect.bisect_right(starts, pos) - 1
        for j in range(max(0, i - 2), min(len(ivs), i + 3)):
            s, e, tag = ivs[j]
            if s <= pos + 1 <= e:
                return tag
        return None

    rows = []
    for f in sorted(glob.glob(f"{insertion_csv_dir}/*.insertions.csv")):
        run = os.path.basename(f).replace(".insertions.csv", "")
        df = pd.read_csv(f)
        gene_totals = {}
        for _, r in df.iterrows():
            g = gene_for_pos(r["seqid"], r["position"])
            if g is None:
                continue
            gene_totals[g] = gene_totals.get(g, 0) + r["count"]
        for g, cnt in gene_totals.items():
            rows.append((run, g, cnt))

    out = pd.DataFrame(rows, columns=["run", "locus_tag", "insertion_reads"])
    out.to_csv(out_long, index=False)
    wide = out.pivot_table(index="locus_tag", columns="run", values="insertion_reads", fill_value=0)
    wide.to_csv(out_wide)


# ---------------------------------------------------------------------------
# STEP 7. 필수유전자 판정 (2-component GMM on log10 insertion density)
# ---------------------------------------------------------------------------
def call_essentiality(wide_csv, gene_coords_csv, baseline_runs, out_csv):
    import pandas as pd, numpy as np
    from sklearn.mixture import GaussianMixture
    wide = pd.read_csv(wide_csv, index_col=0)
    genes = pd.read_csv(gene_coords_csv).set_index("locus_tag")
    genes["length"] = genes["end"] - genes["start"] + 1
    baseline_runs = [r for r in baseline_runs if r in wide.columns]
    baseline_sum = wide[baseline_runs].sum(axis=1).reindex(genes.index, fill_value=0)
    density = baseline_sum / (genes["length"] / 1000.0)
    log_density = np.log10(density + 1.0)
    gmm = GaussianMixture(n_components=2, random_state=42, n_init=10)
    gmm.fit(log_density.values.reshape(-1, 1))
    essential_component = np.argmin(gmm.means_.flatten())
    p_essential = gmm.predict_proba(log_density.values.reshape(-1, 1))[:, essential_component]
    result = pd.DataFrame({
        "locus_tag": density.index, "baseline_density": density.values,
        "p_essential": p_essential, "essential_call": p_essential > 0.9,
    })
    result.to_csv(out_csv, index=False)


# ---------------------------------------------------------------------------
# STEP 8. 조건별 차등 fitness 비교 (CPM 정규화 + Welch t-test + BH-FDR)
# ---------------------------------------------------------------------------
def compute_condition_fitness(wide_csv, gene_coords_csv, treated_runs, control_runs, condition_name):
    import pandas as pd, numpy as np
    from scipy import stats
    from statsmodels.stats.multitest import multipletests
    wide = pd.read_csv(wide_csv, index_col=0)
    genes = pd.read_csv(gene_coords_csv).set_index("locus_tag")
    wide_full = wide.reindex(genes.index, fill_value=0)
    lib_size = wide_full.sum(axis=0)

    cpm_t = wide_full[treated_runs].div(lib_size[treated_runs], axis=1) * 1e6
    cpm_c = wide_full[control_runs].div(lib_size[control_runs], axis=1) * 1e6
    log_t, log_c = np.log2(cpm_t + 1), np.log2(cpm_c + 1)
    lfc = log_t.mean(axis=1) - log_c.mean(axis=1)
    tstat, pval = stats.ttest_ind(log_t.values, log_c.values, axis=1, equal_var=False)
    valid = ~np.isnan(pval)
    qval = np.full_like(pval, np.nan)
    qval[valid] = multipletests(pval[valid], method="fdr_bh")[1]
    return pd.DataFrame({
        "locus_tag": genes.index, "condition": condition_name,
        "log2FC": lfc.values, "pval": pval, "qval": qval,
    })


# ---------------------------------------------------------------------------
# STEP 9. 다중조건 통합 + 기존 CRAB 내성유전자 대비 신규성 판정
#          (candidate_novelty_assessment.csv / cross_condition_summary.csv 생성 로직 참조)
# ---------------------------------------------------------------------------
# 상세 novelty 매칭 로직(조건부-필수 파라로그 vs 완전신규 vs 기지)은
# CRAB_novel_candidates_report.md 및 candidate_novelty_assessment.csv 참조.
#
# [코드 검토 수정사항 - novelty_classification_fix.py 참조]
# 원래 substring 매칭(gn in tok or tok in gn)은 이론상 오탐 가능(예: def->adefgh,
# radC/nadC->adc, paaC->aac). classify_novelty_v4()는 토큰 경계 기반 매칭으로 교체.
# 34개 실제 후보에 대한 분류 결과는 원래 버전과 동일함(전수 검증 완료), 향후 재실행 시
# 견고성을 위해 v4 사용 권장.
#
# [코드 검토 수정사항 - category_tag]
# 기존 category_tag는 n_priority_hits>=2인 유전자가 대조군에도 hit한 경우(7개)를
# "common_priority_candidate"로만 표시하고 대조군 중복을 라벨에 드러내지 않았음.
# 새 태그 "common_priority_candidate_with_contrast_overlap"을 추가해 명시적으로 구분.

# ---------------------------------------------------------------------------
# STEP 10. 단백질 기능 주석 (UniProt ID mapping + InterPro domain architecture)
# ---------------------------------------------------------------------------
# NCBI RefSeq WP_ accession -> UniProt ID mapping (rest.uniprot.org/idmapping)
# -> get_domain_architecture (InterPro, via protein-annotation MCP connector)

if __name__ == "__main__":
    print("이 파일은 파이프라인 함수 정의 모음입니다. 실제 실행은 원격 컴퓨트에서")
    print("job으로 각 단계를 순서대로 제출했습니다 (README 및 세션 기록 참조).")
