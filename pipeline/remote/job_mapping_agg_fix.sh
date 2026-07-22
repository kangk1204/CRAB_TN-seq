PERSIST=/home/keunsoo/claude_scratch/crab_tnseq
JOBDIR="$(pwd)"
cd "$PERSIST"
python3 - <<'EOF'
import re, glob, csv
rows=[]
for f in sorted(glob.glob("map_logs/*.bowtie.log")):
    run = f.split("/")[-1].replace(".bowtie.log","")
    txt = open(f).read()
    proc = re.search(r"reads processed:\s*(\d+)", txt)
    aligned = re.search(r"reads with at least one alignment:\s*(\d+)\s*\(([\d.]+)%\)", txt)
    failed = re.search(r"reads that failed to align:\s*(\d+)\s*\(([\d.]+)%\)", txt)
    supp = re.search(r"alignments suppressed due to -m:\s*(\d+)\s*\(([\d.]+)%\)", txt)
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
print(f"pct_aligned: mean={sum(pct)/len(pct):.1f}%, min={min(pct):.1f}%, max={max(pct):.1f}%, n_missing={len(rows)-len(pct)}")
EOF
cp mapping_summary.csv "$JOBDIR/mapping_summary.csv"
