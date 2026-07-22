import pandas as pd
import numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests

wide = pd.read_csv("/home/keunsoo/.claude-science/orgs/c5c39923-e730-4589-8491-873f73b8878b/artifacts/proj_36847cc1cf86/9bdf6511-208c-40f8-8cb3-2cddf33716a0/v2833e6bb_gene_level_counts_wide.csv", index_col=0)
genes_df = pd.read_csv("/home/keunsoo/.claude-science/orgs/c5c39923-e730-4589-8491-873f73b8878b/artifacts/proj_36847cc1cf86/84dc770f-a5ff-4ee7-891f-32ce2d737952/v1bb3dcec_gene_coords.csv").set_index("locus_tag")
tn10 = pd.read_csv("/home/keunsoo/.claude-science/orgs/c5c39923-e730-4589-8491-873f73b8878b/artifacts/proj_36847cc1cf86/6bc357f4-9341-4d06-b7c0-881e8cfea6d1/vf4ee2045_tnseq_download_list.csv")

genes_df["length"] = genes_df["end"] - genes_df["start"] + 1

all_genes = genes_df.index
wide_full = wide.reindex(all_genes, fill_value=0)

lib_size = wide_full.sum(axis=0)

condition_map = {
    "IMI":     dict(treated=("IMI",2), control=("IMI_SUL",0), category="carbapenem"),
    "SUL":     dict(treated=("SUL",2), control=("IMI_SUL",0), category="beta-lactamase-inhibitor"),
    "COL":     dict(treated=("COL",2), control=("COL",0),     category="colistin"),
    "PB":      dict(treated=("PB",1),  control=("PB",0),      category="polymyxin"),
    "LEV":     dict(treated=("LEV",2), control=("LEV_TMPSMX",0), category="fluoroquinolone_contrast"),
    "TMPSMX":  dict(treated=("TMPSMX",2), control=("LEV_TMPSMX",0), category="folate_contrast"),
    "RIF":     dict(treated=("RIF",2), control=("TOB_RIF",0), category="rifamycin_contrast"),
    "TOB":     dict(treated=("TOB",2), control=("TOB_RIF",0), category="aminoglycoside_contrast"),
}

def compute_fitness(cond, m):
    td, tdose = m["treated"]; cd, cdose = m["control"]
    treated_runs = tn10[(tn10.drug==td)&(tn10.dose==tdose)&(tn10.t==2)]["run"].tolist()
    control_runs = tn10[(tn10.drug==cd)&(tn10.dose==cdose)&(tn10.t==2)]["run"].tolist()
    treated_runs = [r for r in treated_runs if r in wide_full.columns]
    control_runs = [r for r in control_runs if r in wide_full.columns]

    cpm_t = wide_full[treated_runs].div(lib_size[treated_runs], axis=1) * 1e6
    cpm_c = wide_full[control_runs].div(lib_size[control_runs], axis=1) * 1e6
    log_t = np.log2(cpm_t + 1)
    log_c = np.log2(cpm_c + 1)

    lfc = log_t.mean(axis=1) - log_c.mean(axis=1)
    tstat, pval = stats.ttest_ind(log_t.values, log_c.values, axis=1, equal_var=False)

    valid = ~np.isnan(pval)
    qval = np.full_like(pval, np.nan)
    qval[valid] = multipletests(pval[valid], method="fdr_bh")[1]

    res = pd.DataFrame({
        "locus_tag": all_genes,
        "condition": cond,
        "log2FC": lfc.values,
        "pval": pval,
        "qval": qval,
        "mean_cpm_treated": cpm_t.mean(axis=1).values,
        "mean_cpm_control": cpm_c.mean(axis=1).values,
        "n_treated": len(treated_runs),
        "n_control": len(control_runs),
    })
    return res

all_results = []
for cond, m in condition_map.items():
    res = compute_fitness(cond, m)
    res["category"] = m["category"]
    all_results.append(res)

fitness_df = pd.concat(all_results, ignore_index=True)
fitness_df.to_csv("fitness_by_condition.csv", index=False)