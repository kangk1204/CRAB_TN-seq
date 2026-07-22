PERSIST=/home/keunsoo/claude_scratch/crab_tnseq
JOBDIR="$(pwd)"
cd "$PERSIST"
source /home/keunsoo/miniforge3/etc/profile.d/conda.sh
conda activate tnseq

cat > aggregate_gene_counts.py <<'PYEOF'
import pandas as pd, glob, os, bisect

genes = pd.read_csv("gene_coords.csv")
# build per-seqid sorted interval lists for fast lookup
intervals = {}
for seqid, sub in genes.groupby("seqid"):
    sub = sub.sort_values("start")
    intervals[seqid] = list(zip(sub["start"], sub["end"], sub["locus_tag"]))

def gene_for_pos(seqid, pos):
    if seqid not in intervals: return None
    ivs = intervals[seqid]
    # linear scan is too slow for 20k queries x 3700 genes; use bisect on starts
    starts = [iv[0] for iv in ivs]
    i = bisect.bisect_right(starts, pos) - 1
    # check a small window around i since genes may overlap/not perfectly sorted by start only
    for j in range(max(0,i-2), min(len(ivs), i+3)):
        s,e,tag = ivs[j]
        if s <= pos+1 <= e:  # GFF is 1-based; pysam pos is 0-based -> +1
            return tag
    return None

files = sorted(glob.glob("insertion_counts/*.insertions.csv"))
print(f"{len(files)} files to aggregate")

rows = []
for i, f in enumerate(files):
    run = os.path.basename(f).replace(".insertions.csv","")
    df = pd.read_csv(f)
    gene_totals = {}
    for _, r in df.iterrows():
        g = gene_for_pos(r["seqid"], r["position"])
        if g is None: continue
        gene_totals[g] = gene_totals.get(g, 0) + r["count"]
    for g, cnt in gene_totals.items():
        rows.append((run, g, cnt))
    if i % 40 == 0:
        print(f"  {i}/{len(files)} done")

out = pd.DataFrame(rows, columns=["run","locus_tag","insertion_reads"])
out.to_csv("gene_level_counts_long.csv", index=False)
print("wrote gene_level_counts_long.csv", out.shape)

# pivot to wide: locus_tag x run
wide = out.pivot_table(index="locus_tag", columns="run", values="insertion_reads", fill_value=0)
wide.to_csv("gene_level_counts_wide.csv")
print("wrote gene_level_counts_wide.csv", wide.shape)
PYEOF

python3 aggregate_gene_counts.py > aggregate_log.txt 2>&1
tail -20 aggregate_log.txt
cp aggregate_log.txt "$JOBDIR/aggregate_log.txt"
cp gene_level_counts_wide.csv "$JOBDIR/gene_level_counts_wide.csv" 2>/dev/null || echo "wide csv not found"
cp gene_level_counts_long.csv "$JOBDIR/gene_level_counts_long.csv" 2>/dev/null || echo "long csv not found"
