import pandas as pd
import numpy as np
from sklearn.mixture import GaussianMixture

wide = pd.read_csv("/home/keunsoo/.claude-science/orgs/c5c39923-e730-4589-8491-873f73b8878b/artifacts/proj_36847cc1cf86/9bdf6511-208c-40f8-8cb3-2cddf33716a0/v2833e6bb_gene_level_counts_wide.csv", index_col=0)
genes_df = pd.read_csv("/home/keunsoo/.claude-science/orgs/c5c39923-e730-4589-8491-873f73b8878b/artifacts/proj_36847cc1cf86/84dc770f-a5ff-4ee7-891f-32ce2d737952/v1bb3dcec_gene_coords.csv")
genes_df["length"] = genes_df["end"] - genes_df["start"] + 1
genes_df = genes_df.set_index("locus_tag")

tn10 = pd.read_csv("/home/keunsoo/.claude-science/orgs/c5c39923-e730-4589-8491-873f73b8878b/artifacts/proj_36847cc1cf86/6bc357f4-9341-4d06-b7c0-881e8cfea6d1/vf4ee2045_tnseq_download_list.csv")
base = tn10[(tn10["dose"]==0) & (tn10["t"]==1)]
baseline_runs = [r for r in base["run"].tolist() if r in wide.columns]

baseline_sum = wide[baseline_runs].sum(axis=1)
all_genes = genes_df.index
baseline_full = baseline_sum.reindex(all_genes, fill_value=0)
density = baseline_full / (genes_df["length"]/1000.0)

pseudo = 1.0
log_density = np.log10(density + pseudo)

gmm = GaussianMixture(n_components=2, random_state=42, n_init=10)
labels = gmm.fit_predict(log_density.values.reshape(-1,1))
means = gmm.means_.flatten()
essential_component = np.argmin(means)

probs = gmm.predict_proba(log_density.values.reshape(-1,1))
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
essentiality_df = essentiality_df.sort_values("p_essential", ascending=False)
essentiality_df.to_csv("gene_essentiality_calls.csv", index=False)