PERSIST=/home/keunsoo/claude_scratch/crab_tnseq
cd "$PERSIST"
mkdir -p trimmed qc_reports
source /home/keunsoo/miniforge3/etc/profile.d/conda.sh
conda activate tnseq

ls fastq/*.fastq.gz | sed 's#fastq/##; s#.fastq.gz##' > run_list.txt
wc -l run_list.txt

trim_one() {
  run="$1"
  cutadapt -q 20 -m 16 --max-n 0.1 -o "trimmed/${run}.trim.fastq.gz" "fastq/${run}.fastq.gz" > "qc_reports/${run}.cutadapt.log" 2>&1
}
export -f trim_one

cat run_list.txt | xargs -P 20 -I RUN bash -c 'trim_one "RUN"'

echo "=== trimming done ==="
echo "trimmed file count: $(ls trimmed/*.trim.fastq.gz | wc -l)"

# aggregate cutadapt stats
python3 - <<'EOF'
import re, glob, csv
rows=[]
for f in sorted(glob.glob("qc_reports/*.cutadapt.log")):
    run = f.split("/")[-1].replace(".cutadapt.log","")
    txt = open(f).read()
    tp = re.search(r"Total reads processed:\s*([\d,]+)", txt)
    rp = re.search(r"Reads written \(passing filters\):\s*([\d,]+)\s*\(([\d.]+)%\)", txt)
    bp_in = re.search(r"Total basepairs processed:\s*([\d,]+)", txt)
    bp_out = re.search(r"Total written \(filtered\):\s*([\d,]+)\s*bp\s*\(([\d.]+)%\)", txt)
    rows.append({
        "run":run,
        "reads_in": tp.group(1).replace(",","") if tp else "",
        "reads_out": rp.group(1).replace(",","") if rp else "",
        "pct_passing": rp.group(2) if rp else "",
    })
with open("trim_summary.csv","w",newline="") as f:
    w=csv.DictWriter(f, fieldnames=["run","reads_in","reads_out","pct_passing"])
    w.writeheader(); w.writerows(rows)
print(f"wrote trim_summary.csv, {len(rows)} rows")
tot_in = sum(int(r["reads_in"]) for r in rows if r["reads_in"])
tot_out = sum(int(r["reads_out"]) for r in rows if r["reads_out"])
print(f"total reads in: {tot_in}, out: {tot_out}, retention: {tot_out/tot_in*100:.1f}%")
EOF

# fastqc on subsample (one per drug condition, not all 197, to save time) - actually run on all trimmed, using 20 threads
mkdir -p qc_reports/fastqc
fastqc -q -t 20 -o qc_reports/fastqc trimmed/*.trim.fastq.gz > qc_reports/fastqc_run.log 2>&1
echo "fastqc done: $(ls qc_reports/fastqc/*.zip | wc -l) reports"
cp trim_summary.csv "$OLDPWD"/trim_summary.csv 2>/dev/null || true
