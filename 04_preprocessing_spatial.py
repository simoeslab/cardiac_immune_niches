# Spatial transcriptomics (MERFISH / MERSCOPE) label transfer using scVI and scANVI.
#
# Note on upstream spatial preprocessing:
# Baysor (v0.7.1) .loom files from each imaged region were combined into a single AnnData
# object and cells were annotated with heart section (region) and experimental condition
# for the relevant sections passing QC.
#
# Inputs:
# - scRNA-seq reference (combined whole-heart atlas + mpeg1.1+ dataset, RNA counts)
# - Combined Baysor-segmented MERFISH AnnData (500-gene panel, annotated by region/condition)
#
# Output:
# - new_ref_merfish_integration_latest.h5ad (MERFISH cells with scANVI cell type predictions)

import numpy as np
import pandas as pd
import scanpy as sc
import scvi
import torch

scvi.settings.seed = 0
torch.set_float32_matmul_precision("high")

# Load combined scRNA-seq reference and Baysor-segmented MERFISH data
sc_data = sc.read_h5ad("immune.ref.combined.rna.h5ad")
adata = sc.read_h5ad("combined_all_runs_annotated.h5ad")

sc_data.obs["cond"] = sc_data.obs["cond"].fillna(sc_data.obs["sample"])
sc_data.obs["cond"] = sc_data.obs["cond"].where(
    ~sc_data.obs["sample"].isin(["unopened", "cryoinjury", "sham"]),
    sc_data.obs["sample"],
)

if "spatial" not in adata.obsm:
    adata.obsm["spatial"] = np.column_stack([adata.obs["x"].values, adata.obs["y"].values])

# Align gene symbols between the scRNA-seq reference and the 500-gene MERFISH panel
translation_genes = {
    "ADAM12": "ADAM12 (1 of many)",
    "MYADM_1": "si:dkeyp-66d1.7",
    "ccn2a": "ctgfa",
    "ccn2b": "ctgfb",
    "cert1a": "col4a3bpa",
    "icam3": "si:ch211-74m13.3",
    "il15ra": "zgc:195175",
    "sc_d189": "sc:d189",
    "si_ch211-147m6.1": "si:ch211-147m6.1",
    "si_ch211-204c21.1": "si:ch211-204c21.1",
    "si_ch211-212k18.7": "si:ch211-212k18.7",
    "si_ch211-222l21.1": "si:ch211-222l21.1",
    "si_ch73-22o12.1": "si:ch73-22o12.1",
    "si_dkey-102g19.3": "si:dkey-102g19.3",
    "si_dkey-21e2.11": "si:dkey-21e2.11",
    "si_dkey-33i11.9": "si:dkey-33i11.9",
    "si_dkey-5n18.1": "si:dkey-5n18.1",
    "zgc_158343": "zgc:158343",
    "zgc_174904": "zgc:174904",
    "zgc_194275": "zgc:194275",
    "zgc_64065": "zgc:64065",
    "zmp_0000000936": "zmp:0000000936",
    "si_ch211-213b8.4": "si:ch211-213b8.4",
}
translation_genes_swap = {v: k for k, v in translation_genes.items()}

sc_data.var["gene_name_aligned"] = (
    sc_data.var["features"].map(translation_genes_swap).fillna(sc_data.var["features"])
)
sc_data.var.index = sc_data.var["gene_name_aligned"]

# Exclude reference macrophages (covered by our mpeg1.1+ dataset), translating and cycling clusters
exclude_clusters = [
    "Macrophages",
    "9 - Translating",
    "5 - Macrophage antigen-presenting translating",
    "Proliferating cells",
    "13 - Cycling",
]
sc_data.obs["celltypes"] = sc_data.obs["celltypes"].astype(str)
sc_data = sc_data[~sc_data.obs["celltypes"].isin(exclude_clusters)].copy()
sc_data.obs["celltypes"] = sc_data.obs["celltypes"].astype("category")

# Concatenate MERFISH and scRNA-seq on shared 500-gene panel
merged = adata.concatenate(
    sc_data, batch_key="assay", batch_categories=["MERSCOPE", "scRNA-seq"]
)

# Treat each MERFISH heart section and each scRNA-seq sample as a separate batch
merged.obs["batch_total"] = merged.obs["region"].astype(object).fillna(merged.obs["sample"])

# Basic filtering and log-normalization (raw counts kept in layer for scVI)
sc.pp.filter_cells(merged, min_counts=10)
merged.layers["counts"] = merged.X.copy()
merged.raw = merged
sc.pp.normalize_total(merged)
sc.pp.log1p(merged)

# Train scVI integration model
scvi.model.SCVI.setup_anndata(merged, layer="counts", batch_key="batch_total")
scvi_model = scvi.model.SCVI(
    merged,
    use_layer_norm="both",
    use_batch_norm="none",
    encode_covariates=True,
    dropout_rate=0.2,
    n_layers=2,
    n_latent=30,
)
scvi_model.train(max_epochs=200)

merged.obsm["X_scVI"] = scvi_model.get_latent_representation()
sc.pp.neighbors(merged, use_rep="X_scVI")
sc.tl.umap(merged, min_dist=0.3)

# Train scANVI for semi-supervised label transfer onto MERFISH cells
merged.obs["celltype_scanvi"] = "Unknown"
sc_mask = merged.obs["assay"] == "scRNA-seq"
merged.obs.loc[sc_mask, "celltype_scanvi"] = merged.obs.loc[sc_mask, "celltypes"].values

scanvi_model = scvi.model.SCANVI.from_scvi_model(
    scvi_model,
    adata=merged,
    unlabeled_category="Unknown",
    labels_key="celltype_scanvi",
)
scanvi_model.train(max_epochs=20, n_samples_per_label=500)

merged.obs["C_scANVI"] = scanvi_model.predict(merged)
merged.obsm["X_scANVI"] = scanvi_model.get_latent_representation(merged)

# Subset back to MERFISH cells and save annotated object
stdata = merged[merged.obs["assay"] == "MERSCOPE"].copy()
stdata.write("new_ref_merfish_integration_latest.h5ad")
