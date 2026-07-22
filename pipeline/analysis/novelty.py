import pandas as pd
import numpy as np
import re
from sklearn.mixture import GaussianMixture

# Load data
wide = pd.read_csv("/home/keunsoo/.claude-science/orgs/c5c39923-e730-4589-8491-873f73b8878b/artifacts/proj_36847cc1cf86/9bdf6511-208c-40f8-8cb3-2cddf33716a0/v2833e6bb_gene_level_counts_wide.csv", index_col=0)
genes_df = pd.read_csv("/home/keunsoo/.claude-science/orgs/c5c39923-e730-4589-8491-873f73b8878b/artifacts/proj_36847cc1cf86/84dc770f-a5ff-4ee7-891f-32ce2d737952/v1bb3dcec_gene_coords.csv").set_index("locus_tag")
genes_df["length"] = genes_df["end"] - genes_df["start"] + 1

fitness_df = pd.read_csv("/home/keunsoo/.claude-science/orgs/c5c39923-e730-4589-8491-873f73b8878b/artifacts/proj_36847cc1cf86/c3ff4eb1-8123-450e-9425-e739967d6262/v7223bcf3_fitness_by_condition.csv")
known = pd.read_csv("/home/keunsoo/.claude-science/orgs/c5c39923-e730-4589-8491-873f73b8878b/artifacts/proj_36847cc1cf86/f7cd1241-db40-40ce-93a0-6dd615168967/va5ac6ab7_CRAB_resistance_genes.csv")
cross_condition_summary = pd.read_csv("/home/keunsoo/.claude-science/orgs/c5c39923-e730-4589-8491-873f73b8878b/artifacts/proj_36847cc1cf86/8c6c0900-4553-4f8f-aba7-d223937bdaeb/vddf9ef90_cross_condition_summary.csv")

# Build baseline runs list (dose==0, t==1) - reconstruct from tnseq_download_list logic
# We need tnseq_download_list.csv - parse from the cross_condition_summary and fitness_df
# Actually we need to reconstruct the baseline essentiality calls

# Parse gene metadata from GFF3
cds_products = {}
for line in open("/home/keunsoo/.claude-science/orgs/c5c39923-e730-4589-8491-873f73b8878b/artifacts/proj_36847cc1cf86/30ece0f6-ad31-4741-a5d5-64b4a9285480/v1ee4529f_ATCC17978_genome.gff3"):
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

# Reconstruct essentiality calls using wide counts
all_genes = genes_df.index

# We need baseline runs - these were dose==0, t==1 samples
# The run names in wide.columns encode condition info. Identify dose-0, T1 runs.
# From the trace: base = tn10[(tn10["dose"]==0) & (tn10["t"]==1)]
# The libnames for dose-0 T1 look like WT_0_DRUG_REP_T1
# Find columns in wide that match this pattern
import re as _re
baseline_runs = [c for c in wide.columns if _re.search(r'_0_\w+_[A-L]_T1$', c)]
# If none found via libname pattern, fall back to all T1 columns
if not baseline_runs:
    baseline_runs = [c for c in wide.columns if c.endswith('_T1')]

wide_full = wide.reindex(all_genes, fill_value=0)

if baseline_runs:
    baseline_runs_present = [r for r in baseline_runs if r in wide_full.columns]
else:
    baseline_runs_present = list(wide_full.columns)

baseline_sum = wide_full[baseline_runs_present].sum(axis=1)
baseline_full = baseline_sum.reindex(all_genes, fill_value=0)
density = baseline_full / (genes_df["length"] / 1000.0)

pseudo = 1.0
log_density = np.log10(density + pseudo)

gmm = GaussianMixture(n_components=2, random_state=42, n_init=10)
labels = gmm.fit_predict(log_density.values.reshape(-1, 1))
means = gmm.means_.flatten()
essential_component = np.argmin(means)

probs = gmm.predict_proba(log_density.values.reshape(-1, 1))
p_essential = probs[:, essential_component]

essentiality_df = pd.DataFrame({
    "locus_tag": density.index,
    "gene_name": genes_df.loc[density.index, "gene_name"].values,
    "length_bp": genes_df.loc[density.index, "length"].values,
    "baseline_reads": baseline_full.values,
    "baseline_density": density.values,
    "log10_density_plus1": log_density.values,
    "p_essential": p_essential,
    "essential_call": p_essential > 0.9,
})
essentiality_df = essentiality_df.set_index("locus_tag")

# Build cross-condition hit matrix
SIG_Q = 0.05
SIG_LFC = -1.0

fitness_df["is_hit"] = (fitness_df.qval < SIG_Q) & (fitness_df.log2FC < SIG_LFC)

priority_conditions = ["IMI", "SUL", "COL", "PB"]
contrast_conditions = ["LEV", "TMPSMX", "RIF", "TOB"]

hit_matrix = fitness_df.pivot_table(index="locus_tag", columns="condition", values="is_hit", fill_value=False)
lfc_matrix = fitness_df.pivot_table(index="locus_tag", columns="condition", values="log2FC")
q_matrix = fitness_df.pivot_table(index="locus_tag", columns="condition", values="qval")

# Only use conditions that are present
priority_conditions_present = [c for c in priority_conditions if c in hit_matrix.columns]
contrast_conditions_present = [c for c in contrast_conditions if c in hit_matrix.columns]

n_priority_hits = hit_matrix[priority_conditions_present].sum(axis=1)
n_contrast_hits = hit_matrix[contrast_conditions_present].sum(axis=1)
n_total_hits = hit_matrix.sum(axis=1)

cond_cols = list(hit_matrix.columns)

def hit_str(lt):
    row = hit_matrix.loc[lt]
    return ",".join([c for c in cond_cols if bool(row[c])])

hit_conditions_list = [hit_str(lt) for lt in hit_matrix.index]

summary = pd.DataFrame({
    "locus_tag": hit_matrix.index,
    "gene_name": genes_df.loc[hit_matrix.index, "gene_name"].values,
    "n_priority_hits": n_priority_hits.values,
    "n_contrast_hits": n_contrast_hits.values,
    "n_total_hits": n_total_hits.values,
    "hit_conditions": hit_conditions_list,
    "p_essential": essentiality_df.reindex(hit_matrix.index)["p_essential"].values,
})
for c in cond_cols:
    summary[f"log2FC_{c}"] = lfc_matrix[c].reindex(hit_matrix.index).values
    summary[f"qval_{c}"] = q_matrix[c].reindex(hit_matrix.index).values

summary["category_tag"] = np.where(summary.n_priority_hits >= 2, "common_priority_candidate",
                            np.where((summary.n_priority_hits >= 1) & (summary.n_contrast_hits == 0), "priority_specific_candidate",
                            np.where(summary.n_priority_hits >= 1, "priority_hit_with_contrast",
                            np.where(summary.n_contrast_hits >= 1, "contrast_only", "no_hit"))))

summary = summary.sort_values(["n_priority_hits", "n_total_hits"], ascending=False)

# Build known gene tokens from CRAB resistance gene table
known_gene_tokens = set()
for g in known["Gene(s)"]:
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
        matched_tok = [t for t in known_gene_tokens if gn in expand_condensed_token(t)][0]
        return f"known (matches literature table entry: '{matched_tok}')"
    for tok in known_gene_tokens:
        if gn and (gn in tok or tok in gn) and len(gn) >= 3:
            return f"known (matches literature table entry: '{tok}')"
    for fam in known_family_prefixes:
        if gn.startswith(fam):
            return f"known family, new paralog (family={fam}, mechanism-related but not itself named in original 27-gene table)"
    return "novel (no overlap with known CRAB resistance gene families)"

candidates = summary[summary.n_priority_hits >= 1].copy()
candidates["novelty_tier"] = candidates["gene_name"].apply(classify_novelty_v3)
candidates["novelty_final"] = candidates["novelty_tier"].apply(
    lambda t: "known" if t.startswith("known (") else ("known_family_new_paralog" if "new paralog" in t else "novel")
)

candidates.to_csv("candidate_novelty_assessment.csv", index=False)
print("saved candidate_novelty_assessment.csv, shape:", candidates.shape)
print(candidates.novelty_final.value_counts())