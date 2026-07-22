import pandas as pd
import numpy as np
import re
from collections import defaultdict

# Load dependencies
fitness_df = pd.read_csv("/home/keunsoo/.claude-science/orgs/c5c39923-e730-4589-8491-873f73b8878b/artifacts/proj_36847cc1cf86/c3ff4eb1-8123-450e-9425-e739967d6262/v7223bcf3_fitness_by_condition.csv")
cross_condition_summary = pd.read_csv("/home/keunsoo/.claude-science/orgs/c5c39923-e730-4589-8491-873f73b8878b/artifacts/proj_36847cc1cf86/8c6c0900-4553-4f8f-aba7-d223937bdaeb/vddf9ef90_cross_condition_summary.csv")
essentiality = pd.read_csv("/home/keunsoo/.claude-science/orgs/c5c39923-e730-4589-8491-873f73b8878b/artifacts/proj_36847cc1cf86/e266ff96-3a70-46ca-8d5c-d031174166fe/vfb88d827_gene_essentiality_calls.csv")

# Known CRAB resistance genes from literature table (CRAB_resistance_genes.csv contents inline)
known_genes_raw = [
    "blaOXA-23", "blaOXA-24/40", "blaOXA-58", "blaOXA-51-like (e.g. OXA-66)",
    "blaOXA-143 / blaOXA-235", "blaNDM(-1)", "blaVIM / blaIMP", "blaADC",
    "adeABC (regulated by adeRS)", "adeIJK", "adeFGH (regulated by adeL)",
    "craA", "amvA", "abeM", "carO", "omp33-36 (ompW-like)", "ompA",
    "oprD-like", "gyrA (Ser83Leu)", "parC (Ser80Leu)", "gyrB / parE",
    "qnrA, aac(6')-Ib-cr", "pmrCAB (mutations in pmrA/pmrB)", "lpxA, lpxC, lpxD",
    "mcr", "armA (also rmtB)", "aph, aac, ant families (e.g. aphA6, aac(3), ant(2'')-Ia)",
]

known_gene_tokens = set()
for g in known_genes_raw:
    parts = re.split(r'[,/;]| \(|\)| or |e\.g\.', g)
    for p in parts:
        p = p.strip().lower()
        p = re.sub(r'^bla', '', p)
        p = re.sub(r'-like.*', '', p)
        p = re.sub(r'[^a-z0-9\-]', '', p)
        if p and len(p) > 1:
            known_gene_tokens.add(p)

known_family_prefixes = ["ade", "amv", "cra", "abe", "omp", "caro", "oprd", "gyr", "par", "pmr", "lpx", "mcr",
                          "arma", "aac", "ant", "aph", "oxa", "ndm", "vim", "imp", "adc", "qnr"]

def expand_condensed_token(tok):
    variants = {tok}
    m2 = re.match(r'^(ade)([a-z]{2,6})$', tok)
    if m2:
        prefix, letters = m2.groups()
        for L in letters:
            variants.add(prefix + L)
    return variants

expanded_known_tokens = set()
for t in known_gene_tokens:
    expanded_known_tokens |= expand_condensed_token(t)

def classify_novelty_v3(gene_name):
    gn = str(gene_name).lower() if pd.notna(gene_name) else ""
    if not gn or gn.startswith("acx60"):
        return "novel (unannotated locus)"
    if gn in expanded_known_tokens:
        matched_tok = [t for t in known_gene_tokens if gn in expand_condensed_token(t)]
        matched = matched_tok[0] if matched_tok else gn
        return f"known (matches literature table entry: '{matched}')"
    for tok in known_gene_tokens:
        if gn and (gn in tok or tok in gn) and len(gn) >= 3:
            return f"known (matches literature table entry: '{tok}')"
    for fam in known_family_prefixes:
        if gn.startswith(fam):
            return f"known family, new paralog (family={fam}, mechanism-related but not itself named in original 27-gene table)"
    return "novel (no overlap with known CRAB resistance gene families)"

# Get candidates (priority hits >= 1)
candidates = cross_condition_summary[cross_condition_summary["n_priority_hits"] >= 1].copy()
candidates["novelty_tier"] = candidates["gene_name"].apply(classify_novelty_v3)
candidates["novelty_final"] = candidates["novelty_tier"].apply(
    lambda t: "known" if t.startswith("known (") else ("known_family_new_paralog" if "new paralog" in t else "novel")
)

# Add product annotations (placeholder since no GFF3 here — use empty strings)
candidates["product"] = ""
candidates["uniprot_accession"] = ""
candidates["interpro_domains"] = ""
candidates["operon_neighbors_same_strand"] = ""

# Merge essentiality
essentiality_indexed = essentiality.set_index("locus_tag")
candidates["p_essential"] = essentiality_indexed.reindex(candidates["locus_tag"].values)["p_essential"].values

cond_order = ["IMI", "SUL", "COL", "PB", "LEV", "TMPSMX", "RIF", "TOB"]
lfc_cols = [f"log2FC_{c}" for c in cond_order]
q_cols = [f"qval_{c}" for c in cond_order]

# Compute rank score
priority_cols_lfc = [f"log2FC_{c}" for c in ["IMI", "SUL", "COL", "PB"]]
candidates["priority_lfc_mean"] = candidates[priority_cols_lfc].mean(axis=1)
candidates["rank_score"] = candidates["n_priority_hits"] * 10 - candidates["priority_lfc_mean"].fillna(0)

final_table = candidates.sort_values("rank_score", ascending=False).reset_index(drop=True)
final_table["rank"] = final_table.index + 1

out_cols = ["rank", "locus_tag", "gene_name", "product", "uniprot_accession", "interpro_domains",
            "operon_neighbors_same_strand", "n_priority_hits", "n_contrast_hits", "hit_conditions",
            "novelty_final", "p_essential"] + lfc_cols + q_cols

final_ranking = final_table[[c for c in out_cols if c in final_table.columns]].copy()
final_ranking = final_ranking.rename(columns={
    "novelty_final": "novelty_classification",
    "p_essential": "baseline_essentiality_probability"
})
final_ranking.to_csv("CRAB_novel_candidate_ranking.csv", index=False)
print(final_ranking.shape)
print(final_ranking[["rank", "locus_tag", "gene_name", "product", "novelty_classification", "n_priority_hits"]].to_string())