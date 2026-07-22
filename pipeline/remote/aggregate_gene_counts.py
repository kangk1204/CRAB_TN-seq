import pandas as pd, glob, os, bisect

genes = pd.read_csv("gene_coords.csv")
intervals = {}
for seqid, sub in genes.groupby("seqid"):
    sub = sub.sort_values("start")
    intervals[seqid] = list(zip(sub["start"], sub["end"], sub["locus_tag"]))

def gene_for_pos(seqid, pos):
    if seqid not in intervals: return None
    ivs = intervals[seqid]
    starts = [iv[0] for iv in ivs]
    i = bisect.bisect_right(starts, pos) - 1
    for j in range(max(0,i-2), min(len(ivs), i+3)):
        s,e,tag = ivs[j]
        if s <= pos+1 <= e:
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

wide = out.pivot_table(index="locus_tag", columns="run", values="insertion_reads", fill_value=0)
wide.to_csv("gene_level_counts_wide.csv")
print("wrote gene_level_counts_wide.csv", wide.shape)
