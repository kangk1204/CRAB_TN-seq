import pandas as pd
import numpy as np

fitness_df = pd.read_csv("/home/keunsoo/.claude-science/orgs/c5c39923-e730-4589-8491-873f73b8878b/artifacts/proj_36847cc1cf86/c3ff4eb1-8123-450e-9425-e739967d6262/v7223bcf3_fitness_by_condition.csv")
genes_df = pd.read_csv("/home/keunsoo/.claude-science/orgs/c5c39923-e730-4589-8491-873f73b8878b/artifacts/proj_36847cc1cf86/84dc770f-a5ff-4ee7-891f-32ce2d737952/v1bb3dcec_gene_coords.csv").set_index("locus_tag")
essentiality = pd.read_csv("/home/keunsoo/.claude-science/orgs/c5c39923-e730-4589-8491-873f73b8878b/artifacts/proj_36847cc1cf86/e266ff96-3a70-46ca-8d5c-d031174166fe/vfb88d827_gene_essentiality_calls.csv").set_index("locus_tag")

SIG_Q = 0.05
SIG_LFC = -1.0

fitness_df["is_hit"] = (fitness_df.qval < SIG_Q) & (fitness_df.log2FC < SIG_LFC)

priority_conditions = ["IMI","SUL","COL","PB"]
contrast_conditions = ["LEV","TMPSMX","RIF","TOB"]

hit_matrix = fitness_df.pivot_table(index="locus_tag", columns="condition", values="is_hit", fill_value=False)
lfc_matrix = fitness_df.pivot_table(index="locus_tag", columns="condition", values="log2FC")
q_matrix = fitness_df.pivot_table(index="locus_tag", columns="condition", values="qval")

n_priority_hits = hit_matrix[priority_conditions].sum(axis=1)
n_contrast_hits = hit_matrix[contrast_conditions].sum(axis=1)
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
    "p_essential": essentiality.reindex(hit_matrix.index)["p_essential"].values,
})
for c in ["IMI","SUL","COL","PB","LEV","TMPSMX","RIF","TOB"]:
    summary[f"log2FC_{c}"] = lfc_matrix[c].reindex(hit_matrix.index).values
    summary[f"qval_{c}"] = q_matrix[c].reindex(hit_matrix.index).values

summary = summary.sort_values(["n_priority_hits","n_total_hits"], ascending=False)

summary["category_tag"] = np.where(summary.n_priority_hits>=2, "common_priority_candidate",
                            np.where((summary.n_priority_hits>=1)&(summary.n_contrast_hits==0), "priority_specific_candidate",
                            np.where(summary.n_priority_hits>=1, "priority_hit_with_contrast",
                            np.where(summary.n_contrast_hits>=1, "contrast_only", "no_hit"))))

summary.to_csv("cross_condition_summary.csv", index=False)