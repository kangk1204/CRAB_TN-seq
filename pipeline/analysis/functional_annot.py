import pandas as pd
import numpy as np
import json
import re
from collections import defaultdict
import urllib.request
import urllib.parse
import time

# Load dependencies
candidates = pd.read_csv("/home/keunsoo/.claude-science/orgs/c5c39923-e730-4589-8491-873f73b8878b/artifacts/proj_36847cc1cf86/4fa71592-9a76-4f31-bfe3-e3f0a2eea315/v68dc2b92_candidate_novelty_assessment.csv")
genes_df = pd.read_csv("/home/keunsoo/.claude-science/orgs/c5c39923-e730-4589-8491-873f73b8878b/artifacts/proj_36847cc1cf86/84dc770f-a5ff-4ee7-891f-32ce2d737952/v1bb3dcec_gene_coords.csv").set_index("locus_tag")
domain_data = json.load(open("/home/keunsoo/.claude-science/orgs/c5c39923-e730-4589-8491-873f73b8878b/artifacts/proj_36847cc1cf86/a79b2a1f-6ec1-4524-a70f-75cc167abde1/v27643f73_domain_architecture.json"))["summaries"]

# Build CDS product annotations from GFF3 (fetched from NCBI)
import urllib.request

def fetch_gff3(acc):
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}&rettype=gff3&retmode=text"
    req = urllib.request.Request(url, headers={"User-Agent": "python-urllib"})
    with urllib.request.urlopen(req, timeout=120) as f:
        return f.read().decode()

gff3_chr = fetch_gff3("NZ_CP012004")
gff3_pla = fetch_gff3("NZ_CP012005")
combined_gff = gff3_chr + "\n" + gff3_pla

cds_products = {}
for line in combined_gff.split("\n"):
    if line.startswith("#") or not line.strip():
        continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 9:
        continue
    seqid, source, ftype, start, end, score, strand, phase, attrs = f
    if ftype != "CDS":
        continue
    d = dict(kv.split("=", 1) for kv in attrs.split(";") if "=" in kv)
    locus = d.get("locus_tag", "")
    product = d.get("product", "")
    protein_id = d.get("protein_id", "")
    if locus:
        cds_products[locus] = dict(product=product, protein_id=protein_id)

print(f"{len(cds_products)} CDS with product annotations")

# Build operon/genomic context helper
import bisect

def get_operon_context(locus_tag, window=2):
    row = genes_df.loc[locus_tag]
    seqid = row["seqid"]
    sub = genes_df[genes_df.seqid == seqid].sort_values("start").reset_index()
    idx = sub[sub.locus_tag == locus_tag].index[0]
    lo = max(0, idx - window)
    hi = min(len(sub), idx + window + 1)
    context = sub.iloc[lo:hi]
    return context[["locus_tag", "gene_name", "strand", "start", "end"]]

# Add protein_id to candidates
protein_ids = []
for lt in candidates.locus_tag:
    pid = cds_products.get(lt, {}).get("protein_id", "")
    protein_ids.append(pid)
candidates["protein_id"] = protein_ids

# UniProt ID mapping
def uniprot_idmapping_stream(ids, from_db="RefSeq_Protein", to_db="UniProtKB", fields="accession,gene_names,protein_name,xref_refseq"):
    submit_url = "https://rest.uniprot.org/idmapping/run"
    data = urllib.parse.urlencode({"from": from_db, "to": to_db, "ids": ",".join(ids)}).encode()
    req = urllib.request.Request(submit_url, data=data, headers={"User-Agent": "python-urllib"})
    with urllib.request.urlopen(req, timeout=30) as f:
        job = json.loads(f.read())
    job_id = job["jobId"]
    for _ in range(30):
        time.sleep(3)
        req2 = urllib.request.Request(f"https://rest.uniprot.org/idmapping/status/{job_id}", headers={"User-Agent": "python-urllib"})
        with urllib.request.urlopen(req2, timeout=30) as f:
            status = json.loads(f.read())
        if status.get("jobStatus") == "FINISHED" or "results" in status or "redirectURL" in status:
            break
    stream_url = f"https://rest.uniprot.org/idmapping/stream/{job_id}?format=json&fields={fields}"
    req3 = urllib.request.Request(stream_url, headers={"User-Agent": "python-urllib"})
    with urllib.request.urlopen(req3, timeout=60) as f:
        data = json.loads(f.read())
    return data.get("results", [])

valid_protein_ids = [p for p in protein_ids if p]
stream_results = uniprot_idmapping_stream(valid_protein_ids)

grouped = defaultdict(list)
for r in stream_results:
    grouped[r["from"]].append(r["to"]["primaryAccession"])

best_uniprot = {wp: accs[0] for wp, accs in grouped.items()}
candidates["uniprot_accession"] = candidates["protein_id"].map(best_uniprot)

# Build annotation rows
annotation_rows = []
for _, row in candidates.iterrows():
    lt = row["locus_tag"]
    product = cds_products.get(lt, {}).get("product", "")
    acc = row["uniprot_accession"]
    domains = []
    if pd.notna(acc) and acc in domain_data:
        entries = domain_data[acc].get("entries", [])
        domains = list(dict.fromkeys([e.get("name") for e in entries if e.get("type") in ("domain", "family", "repeat")]))[:5]
    ctx = get_operon_context(lt)
    same_strand_neighbors = ctx[ctx.strand == genes_df.loc[lt, "strand"]]["gene_name"].tolist()
    annotation_rows.append({
        "locus_tag": lt,
        "gene_name": row["gene_name"],
        "product": product,
        "uniprot_accession": acc if pd.notna(acc) else "",
        "interpro_domains": "; ".join(domains) if domains else "",
        "operon_neighbors_same_strand": ", ".join(same_strand_neighbors),
    })

annot_df = pd.DataFrame(annotation_rows)
candidates_annotated = candidates.merge(annot_df, on=["locus_tag", "gene_name"], how="left")

# Fix duplicate uniprot_accession columns if present
if "uniprot_accession_x" in candidates_annotated.columns:
    candidates_annotated["uniprot_accession"] = candidates_annotated["uniprot_accession_x"]
    candidates_annotated = candidates_annotated.drop(columns=["uniprot_accession_x", "uniprot_accession_y"])

candidates_annotated.to_csv("candidate_functional_annotation.csv", index=False)
print("saved candidate_functional_annotation.csv, shape:", candidates_annotated.shape)