import re
import pandas as pd

genes = []
for line in open("/home/keunsoo/.claude-science/orgs/c5c39923-e730-4589-8491-873f73b8878b/artifacts/proj_36847cc1cf86/30ece0f6-ad31-4741-a5d5-64b4a9285480/v1ee4529f_ATCC17978_genome.gff3"):
    if line.startswith("#") or not line.strip(): continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 9: continue
    seqid, source, ftype, start, end, score, strand, phase, attrs = f
    if ftype != "gene": continue
    d = dict(kv.split("=",1) for kv in attrs.split(";") if "=" in kv)
    locus = d.get("locus_tag", d.get("ID",""))
    name = d.get("Name","")
    genes.append(dict(seqid=seqid, start=int(start), end=int(end), strand=strand, locus_tag=locus, gene_name=name, gene_id=d.get("ID","")))

genes_df = pd.DataFrame(genes)
print(genes_df.shape)
print(genes_df.head())
genes_df.to_csv("gene_coords.csv", index=False)