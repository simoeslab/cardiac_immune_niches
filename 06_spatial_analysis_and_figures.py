# Spatial transcriptomics analysis and figure generation (Figs. 3, 4A-F, 5, S4, S8, S9).
#
# Inputs:
# - artifacts/major_niches/model/       (from 05_NicheCompass.py)
# - artifacts/injury_microniches/model/ (from 05_NicheCompass.py)
# - Detected transcript table (columns: region, x, y, gene) for fluorescence-style glow plots

import os

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
from adjustText import adjust_text
from matplotlib_scalebar.scalebar import ScaleBar
from scipy.ndimage import gaussian_filter

from nichecompass.models import NicheCompass

os.makedirs("figures", exist_ok=True)

gp_names_key = "nichecompass_gp_names"
latent_key = "nichecompass_latent"

# Niche and cell-type mappings and colour palettes
niche_labels = {
    "0": "Remote myocardium 1",
    "1": "Outflow tract",
    "2": "Epicardium 1",
    "3": "Injury core",
    "4": "Atrium 1",
    "5": "Atrium 2",
    "6": "Blood 1",
    "7": "Valves",
    "8": "Blood 2",
    "9": "Regenerating ventricle",
    "10": "Injury epicardium",
    "11": "Remote myocardium 2",
    "12": "Border zone",
    "13": "Other",
    "14": "Other",
}

niche_colors = {
    "Remote myocardium 1": "#906c30",
    "Outflow tract": "#83473d",
    "Epicardium 1": "#8c4c80",
    "Injury core": "#612638",
    "Atrium 1": "#323230",
    "Atrium 2": "#a6884a",
    "Blood 1": "#4e7499",
    "Valves": "#798a92",
    "Blood 2": "#af9e94",
    "Regenerating ventricle": "#969372",
    "Injury epicardium": "#5f7b53",
    "Remote myocardium 2": "#3b6d62",
    "Border zone": "#32534a",
    "Other": "#000000",
}

scanvi_to_lineage = {
    "Fibroblasts": "Fibroblasts",
    "18 - Macrophage Heme-associated": "Erythrocytes/Macrophages heme-associated",
    "Epicardium (Ventricle)": "Epicardium",
    "Epicardium (Atrium)": "Epicardium",
    "1 - Macrophage (igf2b+ il1b+ ccl34a.4+ (transitioning))1": "Macrophages",
    "Fibroblast-like cells": "Fibroblast-like cells",
    "Cardiomyocytes A": "Cardiomyocytes",
    "Cardiomyocytes (ttn.2) V": "Cardiomyocytes",
    "Cardiomyocytes (ttn.2) A": "Cardiomyocytes",
    "Endocardium (A)": "Endocardium",
    "Bl.ves.EC (plvapb)": "Endothelial cells",
    "Cardiomyocytes V": "Cardiomyocytes",
    "Endocardium (V)": "Endocardium",
    "2 - Macrophage (csf1ra+ spi1+ cd40+)1": "Macrophages",
    "4 - Macrophage (igf2b+ il1b+ ccl34a.4+ (transitioning))2": "Macrophages",
    "Endocardium (frzb)": "Endocardium",
    "6 - NK cell (lck- flt3+ il2rb+/- tbx21+ nkl.4+ runx3+)": "NK cells",
    "10 - Macrophage (complement+ mafb+ marco+ lgf2b+)": "Macrophages",
    "Myelin cells": "Myelin cells",
    "B-cells": "B-cells",
    "7 - cDCs": "DCs",
    "T-cells": "T-cells",
    "12 - Unidentified (NK cell progenitor or myeloid? csf1ra -/+)": "Unidentified",
    "11 - Macrophage (igf2b+ il1b+ ccl34a.4+ (transitioning))3": "Macrophages",
    "15 - Angiogenic (tox2+ gata3+ flt3- ccr2- il2rb-)": "Angiogenic",
    "19 - Macrophage Hemogenic": "Macrophage Hemogenic",
    "8 - Macrophage (hamp++ grn1+ grn2+)": "Macrophages",
    "Smooth muscle cells": "Smooth muscle cells",
    "Bl.ves.EC (apnln)": "Endothelial cells",
    "Bl.ves.EC (lyve1)": "Endothelial cells",
    "Perivascular cells": "Perivascular cells",
    "0 - NK cell (lck+ flt3+ il2rb+ tbx21+/- zbtb32+ ccr2+)": "NK cells",
    "Monocytes": "Monocytes",
    "Cardiomyocytes (proliferating)": "Cardiomyocytes (proliferating)",
    "Neuronal cells": "Neuronal cells",
    "3 - Macrophage antigen-presenting pro-inflammatory": "Macrophages",
    "Neutrophils": "Neutrophils",
    "16 - pDCs": "DCs",
    "17 - B cells": "B-cells",
    "14 - Macrophage (csf1ra+ spi1a+ marco+ cd40+)2": "Macrophages",
    "20 - IL6R": "IL6R",
}

lineage_to_group = {
    "Macrophages": "Macrophages",
    "Macrophage Hemogenic": "Macrophages",
    "Erythrocytes/Macrophages heme-associated": "Erythrocytes",
    "Monocytes": "Other myeloid",
    "Neutrophils": "Other myeloid",
    "DCs": "Other myeloid",
    "B-cells": "Lymphoid",
    "T-cells": "Lymphoid",
    "NK cells": "Lymphoid",
    "Cardiomyocytes": "Cardiomyocytes",
    "Cardiomyocytes (proliferating)": "Cardiomyocytes",
    "Fibroblasts": "Fibroblasts/Stromal",
    "Fibroblast-like cells": "Fibroblasts/Stromal",
    "Perivascular cells": "Fibroblasts/Stromal",
    "Endothelial cells": "Endothelial",
    "Endocardium": "Endocardium",
    "Angiogenic": "Angiogenic",
    "Smooth muscle cells": "Smooth muscle cells",
    "Epicardium": "Epicardium",
    "Neuronal cells": "Neural",
    "Myelin cells": "Neural",
    "Unidentified": "Lymphoid",
    "IL6R": "Other myeloid",
}

cell_type_colors = {
    "Cardiomyocytes": "#3283FEFF",
    "Endocardium": "#FEAF16FF",
    "Endothelial": "#B00068FF",
    "Epicardium": "#782AB6FF",
    "Fibroblasts/Stromal": "#5A5156FF",
    "Neural": "#1CBE4FFF",
    "Smooth muscle cells": "#1C8356FF",
    "Angiogenic": "#16FF32FF",
    "Lymphoid": "#2ED9FFFF",
    "Macrophages": "#FE00FAFF",
    "Other myeloid": "#C4451CFF",
    "Erythrocytes": "#F6222EFF",
}

section_rotations = {"3b": 20, "11a": 24, "7c": 240, "2c": 220}


def rotate_spatial(adata_obj, theta_deg):
    rad = np.radians(theta_deg)
    rot = np.array([[np.cos(rad), -np.sin(rad)], [np.sin(rad), np.cos(rad)]])
    coords = adata_obj.obsm["spatial"]
    centroid = coords.mean(axis=0)
    adata_obj.obsm["spatial"] = (coords - centroid) @ rot.T + centroid
    return adata_obj


def plot_section_spatial(adata_obj, color, palette, out_path, groups=None, spot_size=7):
    plt.style.use("default")
    mpl.rcParams["figure.figsize"] = [8, 8]
    mpl.rcParams["savefig.transparent"] = True
    sc.pl.spatial(
        adata=adata_obj,
        color=[color],
        spot_size=spot_size,
        palette=palette,
        groups=groups,
        title="",
        legend_loc=None,
        frameon=False,
        show=False,
    )
    ax = plt.gca()
    ax.add_artist(
        ScaleBar(
            dx=1,
            units="um",
            length_fraction=0.25,
            location="lower right",
            box_alpha=0.7,
            color="black",
            font_properties={"size": 10},
        )
    )
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close()


# Fluorescence-style transcript plotting (Gaussian blur + additive RGB + gamma correction)
def plot_spatial_genes_fluorescence(
    df,
    genes_to_plot,
    gene_colors,
    background_genes=None,
    save_dir="figures/transcript_glow",
    order_regions=None,
    spot_size=3.0,
    glow_sigma=2.0,
    intensity=1.0,
    gamma=0.7,
    resolution_scale=2.0,
    file_name="spatial_genes_plot.png",
):
    os.makedirs(save_dir, exist_ok=True)
    regions = order_regions if order_regions else sorted(df["region"].unique().tolist())

    def hex_to_rgb(hex_color):
        h = hex_color.lstrip("#")
        return tuple(int(h[i : i + 2], 16) / 255.0 for i in (0, 2, 4))

    for region in regions:
        df_region = df[df["region"] == region]
        if df_region.empty:
            continue

        x_min, x_max = df_region["x"].min(), df_region["x"].max()
        y_min, y_max = df_region["y"].min(), df_region["y"].max()
        pad = 0.05
        x_min_pad = x_min - (x_max - x_min) * pad
        x_max_pad = x_max + (x_max - x_min) * pad
        y_min_pad = y_min - (y_max - y_min) * pad
        y_max_pad = y_max + (y_max - y_min) * pad

        img_w = int((x_max_pad - x_min_pad) * resolution_scale)
        img_h = int((y_max_pad - y_min_pad) * resolution_scale)
        image_rgb = np.zeros((img_h, img_w, 3), dtype=np.float64)

        def add_layer(df_sub, color_hex, mult=1.0):
            if df_sub.empty:
                return
            rgb = hex_to_rgb(color_hex)
            layer = np.zeros((img_h, img_w), dtype=np.float64)
            r = int(spot_size * resolution_scale)
            yy, xx = np.ogrid[-r : r + 1, -r : r + 1]
            kernel = np.exp(-(xx**2 + yy**2) / (2.0 * (spot_size * resolution_scale / 2.0) ** 2))
            for x_val, y_val in zip(df_sub["x"].values, df_sub["y"].values):
                px = int((x_val - x_min_pad) * resolution_scale)
                py = int((y_val - y_min_pad) * resolution_scale)
                y0, y1 = max(0, py - r), min(img_h, py + r + 1)
                x0, x1 = max(0, px - r), min(img_w, px + r + 1)
                if y0 < y1 and x0 < x1:
                    ky0, kx0 = y0 - (py - r), x0 - (px - r)
                    layer[y0:y1, x0:x1] += kernel[ky0 : ky0 + (y1 - y0), kx0 : kx0 + (x1 - x0)] * mult
            blurred = gaussian_filter(layer, sigma=glow_sigma * resolution_scale)
            for c, val in enumerate(rgb):
                image_rgb[:, :, c] += blurred * val * intensity

        if background_genes:
            for g in background_genes:
                if g in gene_colors:
                    add_layer(df_region[df_region["gene"] == g], gene_colors[g], mult=0.3)

        for g in genes_to_plot:
            add_layer(df_region[df_region["gene"] == g], gene_colors[g], mult=1.0)

        image_rgb = np.clip(np.power(np.clip(image_rgb, 0, None), gamma), 0, 1)

        fig, ax = plt.subplots(figsize=(8, 7), facecolor="black")
        ax.set_facecolor("black")
        ax.imshow(
            image_rgb,
            extent=[x_min_pad, x_max_pad, y_max_pad, y_min_pad],
            interpolation="bilinear",
            aspect="equal",
            origin="upper",
        )
        ax.axis("off")
        out_path = os.path.join(save_dir, f"{region}_{file_name}")
        fig.savefig(out_path, dpi=600, bbox_inches="tight", facecolor="black")
        plt.close(fig)


def volcano_plot(
    adata_obj,
    group_name,
    group_key="rank_genes_groups",
    title="",
    genes_of_interest=None,
    n_labels=15,
    log_fold_change=0.5,
    fdr=0.05,
    out_path=None,
):
    res = sc.get.rank_genes_groups_df(adata_obj, group=group_name, key=group_key).copy()
    res["-logQ"] = -np.log10(res["pvals_adj"].astype(float) + 1e-300)
    sig_up = (res["pvals_adj"] < fdr) & (res["logfoldchanges"] > log_fold_change)
    sig_dn = (res["pvals_adj"] < fdr) & (res["logfoldchanges"] < -log_fold_change)

    fig, ax = plt.subplots(figsize=(6, 5))
    ax.scatter(res.loc[~(sig_up | sig_dn), "logfoldchanges"], res.loc[~(sig_up | sig_dn), "-logQ"],
               c="lightgrey", s=10, alpha=0.7)
    ax.scatter(res.loc[sig_up, "logfoldchanges"], res.loc[sig_up, "-logQ"], c="#BB0C00", s=14)
    ax.scatter(res.loc[sig_dn, "logfoldchanges"], res.loc[sig_dn, "-logQ"], c="#00AFBB", s=14)
    ax.axvline(0, color="grey", ls="--", lw=0.8)
    ax.axhline(-np.log10(fdr), color="grey", ls="--", lw=0.8)

    if genes_of_interest is not None:
        to_label = res[res["names"].isin(genes_of_interest)]
    else:
        to_label = res[sig_up | sig_dn].nlargest(n_labels, "-logQ")

    texts = [
        ax.text(r["logfoldchanges"], r["-logQ"], r["names"], fontsize=8)
        for _, r in to_label.iterrows()
    ]
    if texts:
        adjust_text(texts, ax=ax, arrowprops=dict(arrowstyle="-", color="grey", lw=0.5))

    ax.set_xlabel("Log2FC")
    ax.set_ylabel("-log10(adjusted P-value)")
    ax.set_title(title)
    sns.despine(ax=ax)
    fig.tight_layout()
    if out_path:
        fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


# --- 1. Whole-heart cell type and niche maps (Fig. 3A-F, Fig. 5A-C', Fig. S8A-C) ---
major_model = NicheCompass.load(
    dir_path="artifacts/major_niches/model",
    adata=None,
    adata_file_name="adata.h5ad",
    gp_names_key=gp_names_key,
)
adata = major_model.adata.copy()

if "latent_leiden_0.5" not in adata.obs:
    sc.tl.leiden(adata=adata, resolution=0.5, key_added="latent_leiden_0.5", neighbors_key=latent_key)

adata.obs["niches_0.5"] = adata.obs["latent_leiden_0.5"].map(niche_labels)
adata.obs["celltype_major_lineage"] = adata.obs["C_scANVI"].map(scanvi_to_lineage)
adata.obs["celltype_major_lineage2"] = adata.obs["celltype_major_lineage"].map(lineage_to_group)

for region, angle in section_rotations.items():
    sub = rotate_spatial(adata[adata.obs["region"] == region].copy(), angle)
    plot_section_spatial(sub, "celltype_major_lineage2", cell_type_colors, f"figures/{region}_celltypes.pdf")
    plot_section_spatial(
        sub, "celltype_major_lineage2", cell_type_colors, f"figures/{region}_macrophages.png",
        groups=["Macrophages"],
    )
    plot_section_spatial(sub, "niches_0.5", niche_colors, f"figures/{region}_niches.pdf")

# Fig. 3C: Cell type proportions across balanced WT sections (3 homeostatic, 3 regenerating)
wt_sections = {
    "3b": "Homeostatic 1", "5b": "Homeostatic 2", "6b": "Homeostatic 3",
    "11a": "Regenerating 1", "8b.1": "Regenerating 2", "9b": "Regenerating 3",
}
wt_sub = adata[adata.obs["region"].isin(wt_sections)].copy()
wt_sub.obs["section_label"] = wt_sub.obs["region"].map(wt_sections)
ct_props = pd.crosstab(wt_sub.obs["section_label"], wt_sub.obs["celltype_major_lineage2"], normalize="index")
ct_props = ct_props.reindex(list(wt_sections.values()))
ax = ct_props.plot(
    kind="bar",
    stacked=True,
    figsize=(6, 4),
    color=[cell_type_colors[c] for c in ct_props.columns],
)
ax.set_ylabel("Proportion")
ax.set_xlabel("")
ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False)
sns.despine(ax=ax)
plt.tight_layout()
plt.savefig("figures/fig3C_celltype_proportions.pdf", dpi=300, bbox_inches="tight")
plt.close()


# --- 2. Injury-zone microniches and WT vs csf1ra mutant DEGs (Fig. 4A-F, Fig. 5B, D-J) ---
micro_model = NicheCompass.load(
    dir_path="artifacts/injury_microniches/model",
    adata=None,
    adata_file_name="adata.h5ad",
    gp_names_key=gp_names_key,
)
adata_inj = micro_model.adata.copy()

if "latent_leiden_0.3" not in adata_inj.obs:
    sc.tl.leiden(adata=adata_inj, resolution=0.3, key_added="latent_leiden_0.3", neighbors_key=latent_key)

adata_inj.obs["celltype_major_lineage"] = adata_inj.obs["C_scANVI"].map(scanvi_to_lineage)
adata_inj.obs["celltype_major_lineage2"] = adata_inj.obs["celltype_major_lineage"].map(lineage_to_group)

# Fig. 5B: Delta cell-type proportions in the injury zone (csf1ra mutant 7c vs WT 11a)
inj_props = pd.crosstab(adata_inj.obs["region"], adata_inj.obs["celltype_major_lineage2"], normalize="index") * 100
delta_pp = (inj_props.loc["7c"] - inj_props.loc["11a"]).sort_values()
fig, ax = plt.subplots(figsize=(5, 4))
delta_pp.plot(kind="barh", ax=ax, color=[cell_type_colors[c] for c in delta_pp.index])
ax.axvline(0, color="black", lw=0.8)
ax.set_xlabel("Delta proportion (percentage points, mutant - WT)")
sns.despine(ax=ax)
fig.tight_layout()
fig.savefig("figures/fig5B_injury_delta_proportions.pdf", dpi=300, bbox_inches="tight")
plt.close(fig)

# Fig. 5E & 5J: Differential expression in injury-zone macrophages and whole injury territory
adata_inj_norm = adata_inj.copy()
sc.pp.normalize_total(adata_inj_norm)
sc.pp.log1p(adata_inj_norm)

# Whole injury zone (WT vs csf1ra mutant, Fig. 5J)
sc.tl.rank_genes_groups(adata_inj_norm, groupby="condition", use_raw=False)
volcano_plot(
    adata_inj_norm,
    group_name="cryo_5dpi_mutant_1",
    title="Injury area: wild type vs csf1ra mutant",
    genes_of_interest=[
        "ccn2b", "serpine1", "il34", "acta2", "tgfbr2a",
        "itgae.1", "dcn", "plvapb", "ctnnbip1", "timp4.3",
        "sema3e", "cdh5", "egr1", "tbx18", "mdkb",
    ],
    out_path="figures/fig5J_volcano_injury_area.pdf",
)

# Macrophages in injury zone (WT vs csf1ra mutant, Fig. 5E)
adata_inj_macs = adata_inj_norm[adata_inj_norm.obs["celltype_major_lineage"] == "Macrophages"].copy()
sc.tl.rank_genes_groups(adata_inj_macs, groupby="condition", use_raw=False)
volcano_plot(
    adata_inj_macs,
    group_name="cryo_5dpi_mutant_1",
    title="Injury macrophages: wild type vs csf1ra mutant",
    genes_of_interest=["socs3a", "eif4ebp1", "mmp14b", "cxcr4b", "cebpa", "dusp1", "fosab", "csf1ra", "egr1"],
    out_path="figures/fig5E_volcano_macrophages.pdf",
)
