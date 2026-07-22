PERSIST=/home/keunsoo/claude_scratch/crab_tnseq
cd "$PERSIST"
mkdir -p bam map_logs
source /home/keunsoo/miniforge3/etc/profile.d/conda.sh
conda activate tnseq

map_one() {
  run="$1"
  bowtie -p 6 -v 1 -m 1 --best --strata \
    -x reference/ATCC17978_bt1idx \
    -q "trimmed/${run}.trim.fastq.gz" \
    -S 2> "map_logs/${run}.bowtie.log" | \
    samtools sort -@ 2 -o "bam/${run}.sorted.bam" -
  samtools index "bam/${run}.sorted.bam"
}
export -f map_one

ls trimmed/*.trim.fastq.gz | sed 's#trimmed/##; s#.trim.fastq.gz##' > run_list2.txt
wc -l run_list2.txt

cat run_list2.txt | xargs -P 8 -I RUN bash -c 'map_one "RUN"'

echo "=== mapping done ==="
echo "bam count: $(ls bam/*.sorted.bam | wc -l)"

python3 - <<'EOF'
import re, glob, csv
rows=[]
for f in sorted(glob.glob("map_logs/*.bowtie.log")):
    run = f.split("/")[-1].replace(".bowtie.log","")
    txt = open(f).read()
    proc = re.search(r"reads processed:\s*(\d+)", txt)
    aligned = re.search(r"reads with at least one reported alignment:\s*(\d+)\s*\(([\d.]+)%\)", txt)
    failed = re.search(r"reads that failed to align:\s*(\d+)\s*\(([\d.]+)%\)", txt)
    supp = re.search(r"reads with alignments suppressed due to -m:\s*(\d+)\s*\(([\d.]+)%\)", txt)
    rows.append({
        "run": run,
        "reads_processed": proc.group(1) if proc else "",
        "reads_aligned": aligned.group(1) if aligned else "",
        "pct_aligned": aligned.group(2) if aligned else "",
        "pct_failed": failed.group(2) if failed else "",
        "pct_suppressed_multi": supp.group(2) if supp else "",
    })
with open("mapping_summary.csv","w",newline="") as f:
    w=csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)
print(f"wrote mapping_summary.csv, {len(rows)} rows")
pct = [float(r["pct_aligned"]) for r in rows if r["pct_aligned"]]
print(f"pct_aligned: mean={sum(pct)/len(pct):.1f}%, min={min(pct):.1f}%, max={max(pct):.1f}%")
EOF
