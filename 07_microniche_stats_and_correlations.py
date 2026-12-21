# Microniche validation, spatial colocalization, and macrophage-state association analyses
# (Figs. S4C-C', S6D-F, S8G, S9C).
#
# Inputs:
# - artifacts/injury_microniches/model/ (from 05_NicheCompass.py)
# - scRNA-seq macrophage subset exported from 01_scRNAseq.r (macs_rna.loom + macs_meta.data.csv)

from collections import defaultdict
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
from scipy.sparse import issparse
from scipy.spatial import cKDTree
from scipy.stats import mannwhitneyu, pearsonr
from statsmodels.stats.multitest import multipletests

from nichecompass.models import NicheCompass

os.makedirs("figures", exist_ok=True)
os.makedirs("results", exist_ok=True)

SEED = 0
rng = np.random.default_rng(SEED)

gp_names_key = "nichecompass_gp_names"
latent_key = "nichecompass_latent"

# Load injury-zone NicheCompass model (WT 11a + csf1ra mutant 7c)
model = NicheCompass.load(
    dir_path="artifacts/injury_microniches/model",
    adata=None,
    adata_file_name="adata.h5ad",
    gp_names_key=gp_names_key,
)
if "leiden_0.3" not in model.adata.obs:
    sc.tl.leiden(
        adata=model.adata,
        resolution=0.3,
        key_added="leiden_0.3",
        neighbors_key=latent_key,
    )

adata_11a = model.adata[model.adata.obs["region"] == "11a"].copy()


# --- Part 1: 1000x microniche-label permutation test for GP log Bayes factors (Fig. S6D) ---
target_gps = [
    "IL34_combined_GP",
    "HBEGF_ligand_receptor_target_gene_GP",
    "SEMA3E_combined_GP",
    "IL15_ligand_receptor_target_gene_GP",
]


def get_lbf_table(nc_model, adata_sub, cat_key):
    nc_model.run_differential_gp_tests(
        cat_key=cat_key,
        selected_cats=None,
        comparison_cats="rest",
        log_bayes_factor_thresh=0,
        n_sample=5000,
        adata=adata_sub,
    )
    res = adata_sub.uns["nichecompass_differential_gp_test_results"]
    res = res[res["gene_program"].isin(target_gps)]
    return {
        (str(r["category"]), r["gene_program"]): float(r["log_bayes_factor"])
        for _, r in res.iterrows()
    }


observed_lbf = get_lbf_table(model, adata_11a, "leiden_0.3")

labels = adata_11a.obs["leiden_0.3"].to_numpy()
null_lbf = {k: [] for k in observed_lbf}
for _ in range(1000):
    adata_11a.obs["leiden_perm"] = rng.permutation(labels)
    perm = get_lbf_table(model, adata_11a, "leiden_perm")
    for k in observed_lbf:
        null_lbf[k].append(perm.get(k, np.nan))

# Pool null distribution per GP across microniche labels
null_by_gp = defaultdict(list)
for (_, gp), vals in null_lbf.items():
    null_by_gp[gp].extend(vals)

keys_to_plot = [
    ("2", "IL34_combined_GP"),
    ("0", "IL15_ligand_receptor_target_gene_GP"),
    ("0", "SEMA3E_combined_GP"),
    ("5", "HBEGF_ligand_receptor_target_gene_GP"),
]

fig, axes = plt.subplots(2, 2, figsize=(6, 4.5))
for ax, (niche, gp) in zip(axes.ravel(), keys_to_plot):
    nd = np.abs(np.asarray(null_by_gp[gp]))
    nd = nd[~np.isnan(nd)]
    obs = abs(observed_lbf[(niche, gp)])
    ax.hist(nd, bins=40, color="0.7", edgecolor="none")
    ax.axvline(obs, color="crimson", lw=2, label=f"observed = {obs:.2f}")
    ax.axvline(np.percentile(nd, 95), color="navy", ls="--", lw=1, label="null 95th pct")
    ax.set_title(f"Microniche {niche} | {gp}", fontsize=8)
    ax.set_xlabel("|log Bayes factor|", fontsize=7)
    ax.set_ylabel("Count", fontsize=7)
    ax.legend(fontsize=6, frameon=False)
fig.tight_layout()
fig.savefig("figures/figS6D_gp_permutation.pdf", bbox_inches="tight")
plt.close(fig)


# --- Part 2: Nearest-neighbour spatial colocalization (Fig. S6E-F) ---
def positive_mask(ad, gene, thresh=0):
    x = ad[:, gene].X
    x = np.asarray(x.todense()).ravel() if hasattr(x, "todense") else np.asarray(x).ravel()
    return x > thresh


def nn_dist(coords_from, coords_to):
    if len(coords_from) == 0 or len(coords_to) == 0:
        return np.array([])
    d, _ = cKDTree(coords_to).query(coords_from, k=1)
    return d


def ecdf(x):
    xs = np.sort(x)
    return xs, np.arange(1, len(xs) + 1) / len(xs)


coords = adata_11a.obsm["spatial"]
is_fib = adata_11a.obs["celltype_major_lineage"].eq("Fibroblasts").to_numpy()
is_mac = adata_11a.obs["celltype_major_lineage"].eq("Macrophages").to_numpy()

sender_mask = is_fib & positive_mask(adata_11a, "il34")
receiver_mask = is_mac & positive_mask(adata_11a, "csf1ra")

d_partner = nn_dist(coords[sender_mask], coords[receiver_mask])

# Compare against structural control populations
control_types = [
    "Endothelial cells",
    "Endocardium",
    "Angiogenic",
    "Epicardium",
    "Cardiomyocytes",
    "Perivascular cells",
    "Smooth muscle cells",
]
dist_by_group = {"csf1ra+ macrophage": d_partner}
records = []
for ct in control_types:
    ctrl_mask = adata_11a.obs["celltype_major_lineage"].eq(ct).to_numpy()
    d_ctrl = nn_dist(coords[sender_mask], coords[ctrl_mask])
    dist_by_group[ct] = d_ctrl
    if len(d_ctrl):
        _, p = mannwhitneyu(d_partner, d_ctrl, alternative="less")
        records.append(
            {
                "control": ct,
                "n_control_cells": int(ctrl_mask.sum()),
                "median_partner": np.median(d_partner),
                "median_control": np.median(d_ctrl),
                "delta_median": np.median(d_ctrl) - np.median(d_partner),
                "p_value": p,
            }
        )

nn_results = pd.DataFrame(records)
nn_results["p_adj"] = multipletests(nn_results["p_value"], method="fdr_bh")[1]
nn_results.sort_values("delta_median", ascending=False).to_csv(
    "results/nn_il34_fib_to_partners.csv", index=False
)

# 1000x permutation within the macrophage pool
mac_idx = np.where(is_mac)[0]
n_rec = int(receiver_mask.sum())
obs_med = np.median(d_partner)
null_medians = np.array(
    [
        np.median(nn_dist(coords[sender_mask], coords[rng.choice(mac_idx, size=n_rec, replace=False)]))
        for _ in range(1000)
    ]
)
p_spatial = (np.sum(null_medians <= obs_med) + 1) / (len(null_medians) + 1)
print(f"il34+ fib -> csf1ra+ mac median NN = {obs_med:.2f} um (spatial-null p = {p_spatial:.3e})")

fig, ax = plt.subplots(figsize=(4, 3))
for label, d in dist_by_group.items():
    if len(d) == 0:
        continue
    xs, ys = ecdf(d)
    is_p = label == "csf1ra+ macrophage"
    ax.plot(xs, ys, lw=1.5 if is_p else 1.0, color="crimson" if is_p else None, alpha=1.0 if is_p else 0.65, label=label)
ax.set_xlabel("Nearest-neighbour distance from il34+ fibroblast (um)")
ax.set_ylabel("Cumulative fraction of cells")
ax.legend(frameon=False, fontsize=7)
sns.despine(ax=ax)
fig.tight_layout()
fig.savefig("figures/figS6F_nn_ecdf.pdf", bbox_inches="tight")
plt.close(fig)


# --- Part 3: Microniche-macrophage-state correlation and WT vs mutant scoring (Fig. S4C-C', S8G, S9C) ---
sc_mac = sc.read_loom("macs_rna.loom")
sc_meta = pd.read_csv("macs_meta.data.csv", index_col=0)
sc_mac.obs["subpop_macs"] = sc_meta.loc[sc_mac.obs_names, "subpop_macs"]
sc_mac = sc_mac[~sc_mac.obs["subpop_macs"].isin(["5 - Translating", "10 - Erythrophagocytic"])].copy()
sc_mac = sc_mac[sc_mac.obs["condition"] == "Regeneration"].copy()
sc.pp.normalize_total(sc_mac, target_sum=1e4)
sc.pp.log1p(sc_mac)

sp_all = model.adata.copy()
sc.pp.normalize_total(sp_all, target_sum=1e4)
sc.pp.log1p(sp_all)

# Top-30 panel-restricted markers per scRNA-seq macrophage state (Wilcoxon)
shared_genes = sorted(set(sc_mac.var_names) & set(sp_all.var_names))
sc_panel = sc_mac[:, shared_genes].copy()
sc_panel.obs["subpop_macs"] = sc_panel.obs["subpop_macs"].astype("category")
sc.tl.rank_genes_groups(
    sc_panel, groupby="subpop_macs", method="wilcoxon", pts=True, tie_correct=True, use_raw=False
)
deg = sc.get.rank_genes_groups_df(sc_panel, group=None).rename(columns={"names": "gene"})
deg_flt = deg[(deg["pvals_adj"] < 0.05) & (deg["logfoldchanges"] > 0.25) & (deg["pct_nz_group"] >= 0.05)]

signatures = {}
for grp, sub in deg_flt.groupby("group", observed=True):
    top_genes = sub.sort_values("scores", ascending=False).head(30)["gene"].tolist()
    if len(top_genes) >= 5:
        signatures[str(grp)] = top_genes

# Pseudobulk Pearson correlation between WT (11a) microniche macrophages and scRNA-seq states
sp_wt_mac = sp_all[
    (sp_all.obs["region"] == "11a") & (sp_all.obs["celltype_major_lineage"] == "Macrophages")
].copy()
union_genes = sorted({g for genes in signatures.values() for g in genes})

X_sc = sc_panel[:, union_genes].X
X_sc = X_sc.toarray() if issparse(X_sc) else np.asarray(X_sc)
sc_prof = pd.DataFrame(X_sc, columns=union_genes).groupby(sc_panel.obs["subpop_macs"].astype(str).values).mean().T

X_sp = sp_wt_mac[:, union_genes].X
X_sp = X_sp.toarray() if issparse(X_sp) else np.asarray(X_sp)
sp_prof = pd.DataFrame(X_sp, columns=union_genes).groupby(sp_wt_mac.obs["leiden_0.3"].astype(str).values).mean().T

sc_z = sc_prof.sub(sc_prof.mean(axis=1), axis=0).div(sc_prof.std(axis=1, ddof=0), axis=0).dropna()
sp_z = sp_prof.sub(sp_prof.mean(axis=1), axis=0).div(sp_prof.std(axis=1, ddof=0), axis=0).dropna()
shared_z = sc_z.index.intersection(sp_z.index)
sc_z, sp_z = sc_z.loc[shared_z], sp_z.loc[shared_z]

corr = pd.DataFrame(index=sp_z.columns, columns=sc_z.columns, dtype=float)
for n in sp_z.columns:
    for s in sc_z.columns:
        corr.loc[n, s], _ = pearsonr(sp_z[n].values, sc_z[s].values)

# Gene-label permutation null (1000 permutations, 95th percentile threshold)
null_r = np.zeros((1000, sp_z.shape[1], sc_z.shape[1]))
for k in range(1000):
    shuf = sc_z.values[rng.permutation(len(sc_z))]
    for i, n in enumerate(sp_z.columns):
        for j in range(sc_z.shape[1]):
            null_r[k, i, j] = pearsonr(sp_z[n].values, shuf[:, j])[0]

null_95 = np.percentile(np.abs(null_r), 95)
emp_p = pd.DataFrame(
    (np.abs(null_r) >= np.abs(corr.values)[None]).mean(axis=0),
    index=corr.index,
    columns=corr.columns,
)
corr.to_csv("results/microniche_mac_state_correlation.csv")
emp_p.to_csv("results/microniche_mac_state_empirical_p.csv")
print(f"Gene-label permutation null |r| 95th percentile: {null_95:.3f}")

fig, ax = plt.subplots(figsize=(8, 4.5))
lim = float(np.nanmax(np.abs(corr.values))) or 1.0
sns.heatmap(corr, cmap="RdBu_r", center=0, vmin=-lim, vmax=lim, annot=True, fmt=".2f", ax=ax)
ax.set_title(f"Microniche vs macrophage-state correlation (null 95th pct |r| = {null_95:.2f})")
ax.set_xlabel("Macrophage state")
ax.set_ylabel("Microniche (WT 11a)")
plt.setp(ax.get_xticklabels(), rotation=45, ha="right")
fig.tight_layout()
fig.savefig("figures/figS4C_microniche_state_correlation.pdf", bbox_inches="tight")
plt.close(fig)

# Score WT vs csf1ra mutant injury-zone macrophages against macrophage-state signatures (Fig. S8G)
sp_inj_mac = sp_all[sp_all.obs["celltype_major_lineage"] == "Macrophages"].copy()
sc.pp.scale(sp_inj_mac)
state_order = [
    "9 - Resident - Metabolic",
    "1 - Resident - Inflammatory",
    "7 - Stress adapted - Inflammatory",
    "2 - APC - Inflammatory",
    "3 - APC - Recruiting",
    "4 - Phagolysosomal",
    "8 - Pro-resolving - Clearance",
    "6 - Remodelling",
]
for state, genes in signatures.items():
    present = [g for g in genes if g in sp_inj_mac.var_names]
    sc.tl.score_genes(sp_inj_mac, gene_list=present, ctrl_size=50, score_name=state, random_state=SEED)

sc.pl.matrixplot(
    sp_inj_mac,
    [s for s in state_order if s in sp_inj_mac.obs.columns],
    groupby="condition",
    cmap="Reds",
    show=False,
)
plt.savefig("figures/figS8G_wt_vs_mutant_mac_states.pdf", bbox_inches="tight")
plt.close()

# Mean egr1 expression across WT microniches vs mutant injury area (Fig. S9C)
sp_egr1 = sp_all[sp_all.obs["celltype_major_lineage"] == "Macrophages"].copy()
sp_egr1.obs["group_egr1"] = np.where(
    sp_egr1.obs["region"].astype(str) == "11a",
    "WT_microniche_" + sp_egr1.obs["leiden_0.3"].astype(str),
    "Mutant_injury",
)
sc.pl.matrixplot(sp_egr1, ["egr1"], groupby="group_egr1", cmap="RdBu_r", standard_scale="var", show=False)
plt.savefig("figures/figS9C_egr1_microniches_vs_mutant.pdf", bbox_inches="tight")
plt.close()
