# Whole-heart niche and injury-zone microniche identification using NicheCompass (v0.3.0)
# adapted for zebrafish (human-to-zebrafish Ensembl BioMart orthologs).
#
# Input:
# - new_ref_merfish_integration_latest.h5ad from 04_preprocessing_spatial.py
#
# Outputs:
# - artifacts/major_niches/model/       (whole-heart niches, 14 sections, Leiden res = 0.5)
# - artifacts/injury_microniches/model/ (injury-zone microniches, WT 11a + mutant 7c, Leiden res = 0.3)

import os
import warnings

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import squidpy as sq
from biomart import BiomartServer

from nichecompass.models import NicheCompass
from nichecompass.utils import (
    add_gps_from_gp_dict_to_adata,
    extract_gp_dict_from_mebocost_ms_interactions,
    extract_gp_dict_from_nichenet_lrt_interactions,
    extract_gp_dict_from_omnipath_lr_interactions,
    filter_and_combine_gp_dict_gps_v2,
)

warnings.filterwarnings("ignore")

# AnnData keys and shared model parameters
species = "zebrafish"
spatial_key = "spatial"
counts_key = "counts"
adj_key = "spatial_connectivities"
gp_names_key = "nichecompass_gp_names"
active_gp_names_key = "nichecompass_active_gp_names"
gp_targets_mask_key = "nichecompass_gp_targets"
gp_targets_categories_mask_key = "nichecompass_gp_targets_categories"
gp_sources_mask_key = "nichecompass_gp_sources"
gp_sources_categories_mask_key = "nichecompass_gp_sources_categories"
latent_key = "nichecompass_latent"

n_neighbors = 4
cat_covariates_embeds_injection = ["gene_expr_decoder"]
cat_covariates_embeds_nums = [3]
cat_covariates_no_edges = [True]
conv_layer_encoder = "gatv2conv"
active_gp_thresh_ratio = 0.01

n_epochs = 400
lr = 0.001
lambda_edge_recon = 500000.0
lambda_gene_expr_recon = 300.0
lambda_l1_masked = 0.0
edge_batch_size = 2048
n_sampled_neighbors = 4
use_cuda_if_available = True

# Paths for prior gene program databases and outputs
ga_data_folder_path = "data/gene_annotations"
gp_data_folder_path = "data/gene_programs"
omnipath_lr_network_file_path = f"{gp_data_folder_path}/omnipath_lr_network.csv"
nichenet_lr_network_file_path = f"{gp_data_folder_path}/nichenet_lr_network_v2_{species}.csv"
nichenet_ligand_target_matrix_file_path = f"{gp_data_folder_path}/nichenet_ligand_target_matrix_v2_{species}.csv"
mebocost_enzyme_sensor_interactions_folder_path = f"{gp_data_folder_path}/metabolite_enzyme_sensor_gps"
gene_orthologs_mapping_file_path = f"{ga_data_folder_path}/human_zebrafish_gene_orthologs.csv"

os.makedirs(ga_data_folder_path, exist_ok=True)
os.makedirs(gp_data_folder_path, exist_ok=True)


# Retrieve human-to-zebrafish ortholog table from Ensembl BioMart if not already saved
def get_human_zebrafish_mapping():
    server = BiomartServer("http://ensembl.org/biomart")
    human_dataset = server.datasets["hsapiens_gene_ensembl"]
    response = human_dataset.search(
        {
            "attributes": [
                "ensembl_gene_id",
                "external_gene_name",
                "drerio_homolog_ensembl_gene",
                "drerio_homolog_associated_gene_name",
            ],
            "filters": {"with_drerio_homolog": True},
        }
    )
    df = pd.DataFrame(response.text.strip().split("\n"))
    df = df[0].str.split("\t", expand=True)
    df.columns = [
        "Gene stable ID",
        "Gene name",
        "Zebrafish gene stable ID",
        "Zebrafish gene name",
    ]
    df = df.dropna()
    df = df[df["Zebrafish gene stable ID"] != ""]
    return df


if not os.path.exists(gene_orthologs_mapping_file_path):
    mapping_df = get_human_zebrafish_mapping()
    mapping_df.to_csv(gene_orthologs_mapping_file_path, index=False)


# Build combined zebrafish gene program dictionary (OmniPath + NicheNet v2 + MEBOCOST)
omnipath_gp_dict = extract_gp_dict_from_omnipath_lr_interactions(
    species=species,
    load_from_disk=True,
    save_to_disk=True,
    lr_network_file_path=omnipath_lr_network_file_path,
    gene_orthologs_mapping_file_path=gene_orthologs_mapping_file_path,
    plot_gp_gene_count_distributions=False,
)

nichenet_gp_dict = extract_gp_dict_from_nichenet_lrt_interactions(
    species=species,
    version="v2",
    keep_target_genes_ratio=1.0,
    max_n_target_genes_per_gp=250,
    load_from_disk=True,
    save_to_disk=True,
    lr_network_file_path=nichenet_lr_network_file_path,
    ligand_target_matrix_file_path=nichenet_ligand_target_matrix_file_path,
    gene_orthologs_mapping_file_path=gene_orthologs_mapping_file_path,
    plot_gp_gene_count_distributions=False,
)

mebocost_gp_dict = extract_gp_dict_from_mebocost_ms_interactions(
    dir_path=mebocost_enzyme_sensor_interactions_folder_path,
    species=species,
    plot_gp_gene_count_distributions=False,
)

combined_gp_dict = filter_and_combine_gp_dict_gps_v2(
    [omnipath_gp_dict, nichenet_gp_dict, mebocost_gp_dict],
    verbose=True,
)


# Helper: build per-section spatial neighbor graphs and combine into a block-diagonal adjacency matrix
def build_multi_sample_adata(stdata, batches):
    adata_batch_list = []
    for batch in batches:
        adata_batch = stdata[stdata.obs["region"] == batch].copy()
        sq.gr.spatial_neighbors(
            adata_batch,
            coord_type="generic",
            spatial_key=spatial_key,
            n_neighs=n_neighbors,
        )
        adata_batch.obsp[adj_key] = adata_batch.obsp[adj_key].maximum(
            adata_batch.obsp[adj_key].T
        )
        adata_batch_list.append(adata_batch)

    adata = ad.concat(adata_batch_list, join="inner")
    adata.obsp[adj_key] = sp.block_diag(
        [b.obsp[adj_key] for b in adata_batch_list], format="csr"
    )
    return adata


# Map fine scANVI labels to major cell lineages
mapping_dict_celltype = {
    "Fibroblasts": "Fibroblasts",
    "18 - Macrophage Heme-associated": "Macrophages Heme-associated",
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
    "7 - cDCs": "cDCs",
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
    "16 - pDCs": "pDCs",
    "17 - B cells": "B-cells",
    "14 - Macrophage (csf1ra+ spi1a+ marco+ cd40+)2": "Macrophages",
    "20 - IL6R": "IL6R",
}

# Load scANVI-annotated MERFISH dataset
stdata = sc.read_h5ad("new_ref_merfish_integration_latest.h5ad")
stdata.X = stdata.layers["counts"].copy()
if spatial_key not in stdata.obsm:
    stdata.obsm[spatial_key] = np.column_stack(
        [stdata.obs["x"].values, stdata.obs["y"].values]
    )


# --- Part 1: Whole-heart major niches (14 QC-passed sections) ---
major_batches = [
    "11a", "1b", "2c", "3b", "3c", "4c", "5b",
    "6b", "6c", "7b", "7c", "8b.1", "8c", "9b",
]

adata_major = build_multi_sample_adata(stdata, major_batches)

region_replicate_map = {
    "11a": "5dpi2_1", "1b": "unopened2_1", "2c": "unopened_mut1_1",
    "3b": "unopened1_1", "3c": "unopened_mut2_1", "4c": "unopened_mut2_2",
    "5b": "unopened1_2", "6b": "unopened1_3", "6c": "5dpi_mut1_1",
    "7b": "5dpi1_1", "7c": "5dpi_mut1_2", "8b.1": "5dpi1_2",
    "8c": "5dpi_mut1_3", "9b": "5dpi1_3",
}
region_heart_map = {
    "11a": "5dpi2", "1b": "unopened2", "2c": "unopened_mut1",
    "3b": "unopened1", "3c": "unopened_mut2", "4c": "unopened_mut2",
    "5b": "unopened1", "6b": "unopened1", "6c": "5dpi_mut1",
    "7b": "5dpi1", "7c": "5dpi_mut1", "8b.1": "5dpi1",
    "8c": "5dpi_mut1", "9b": "5dpi1",
}
adata_major.obs["replicates"] = adata_major.obs["region"].map(region_replicate_map)
adata_major.obs["hearts"] = adata_major.obs["region"].map(region_heart_map)
adata_major.obs["celltype_major_lineage"] = adata_major.obs["C_scANVI"].map(mapping_dict_celltype)

add_gps_from_gp_dict_to_adata(
    gp_dict=combined_gp_dict,
    adata=adata_major,
    gp_targets_mask_key=gp_targets_mask_key,
    gp_targets_categories_mask_key=gp_targets_categories_mask_key,
    gp_sources_mask_key=gp_sources_mask_key,
    gp_sources_categories_mask_key=gp_sources_categories_mask_key,
    gp_names_key=gp_names_key,
    min_genes_per_gp=2,
    min_source_genes_per_gp=1,
    min_target_genes_per_gp=1,
)

major_model = NicheCompass(
    adata_major,
    counts_key=counts_key,
    adj_key=adj_key,
    cat_covariates_embeds_injection=cat_covariates_embeds_injection,
    cat_covariates_keys=["hearts"],
    cat_covariates_no_edges=cat_covariates_no_edges,
    cat_covariates_embeds_nums=cat_covariates_embeds_nums,
    gp_names_key=gp_names_key,
    active_gp_names_key=active_gp_names_key,
    gp_targets_mask_key=gp_targets_mask_key,
    gp_targets_categories_mask_key=gp_targets_categories_mask_key,
    gp_sources_mask_key=gp_sources_mask_key,
    gp_sources_categories_mask_key=gp_sources_categories_mask_key,
    latent_key=latent_key,
    conv_layer_encoder=conv_layer_encoder,
    active_gp_thresh_ratio=active_gp_thresh_ratio,
)

major_model.adata.layers["counts"] = major_model.adata.layers["counts"].astype("float32")
major_model.train(
    n_epochs=n_epochs,
    n_epochs_all_gps=25,
    lr=lr,
    lambda_edge_recon=lambda_edge_recon,
    lambda_gene_expr_recon=lambda_gene_expr_recon,
    lambda_l1_masked=lambda_l1_masked,
    edge_batch_size=edge_batch_size,
    n_sampled_neighbors=n_sampled_neighbors,
    use_cuda_if_available=use_cuda_if_available,
    verbose=True,
)

sc.pp.neighbors(major_model.adata, use_rep=latent_key, key_added=latent_key)
sc.tl.umap(major_model.adata, neighbors_key=latent_key)
sc.tl.leiden(
    adata=major_model.adata,
    resolution=0.5,
    key_added="latent_leiden_0.5",
    neighbors_key=latent_key,
)

major_model_path = "artifacts/major_niches/model"
os.makedirs(major_model_path, exist_ok=True)
major_model.save(
    dir_path=major_model_path,
    overwrite=True,
    save_adata=True,
    adata_file_name="adata.h5ad",
)


# --- Part 2: Injury-zone microniches (WT 11a and csf1ra mutant 7c) ---
# Subset cells belonging to the injury core and injury epicardium niches from Part 1
# (in our run, latent_leiden_0.5 clusters "3" = Injury_area and "10" = Epicardium_injury)
injury_clusters = ["3", "10"]
injury_sections = ["11a", "7c"]

injury_cells = major_model.adata.obs.loc[
    major_model.adata.obs["region"].isin(injury_sections)
    & major_model.adata.obs["latent_leiden_0.5"].isin(injury_clusters),
    "Name",
].unique()

stdata_injury = stdata[stdata.obs["Name"].isin(injury_cells)].copy()
adata_micro = build_multi_sample_adata(stdata_injury, injury_sections)
adata_micro.obs["celltype_major_lineage"] = adata_micro.obs["C_scANVI"].map(mapping_dict_celltype)

add_gps_from_gp_dict_to_adata(
    gp_dict=combined_gp_dict,
    adata=adata_micro,
    gp_targets_mask_key=gp_targets_mask_key,
    gp_targets_categories_mask_key=gp_targets_categories_mask_key,
    gp_sources_mask_key=gp_sources_mask_key,
    gp_sources_categories_mask_key=gp_sources_categories_mask_key,
    gp_names_key=gp_names_key,
    min_genes_per_gp=2,
    min_source_genes_per_gp=1,
    min_target_genes_per_gp=1,
)

micro_model = NicheCompass(
    adata_micro,
    counts_key=counts_key,
    adj_key=adj_key,
    cat_covariates_embeds_injection=cat_covariates_embeds_injection,
    cat_covariates_keys=["region"],
    cat_covariates_no_edges=cat_covariates_no_edges,
    cat_covariates_embeds_nums=cat_covariates_embeds_nums,
    gp_names_key=gp_names_key,
    active_gp_names_key=active_gp_names_key,
    gp_targets_mask_key=gp_targets_mask_key,
    gp_targets_categories_mask_key=gp_targets_categories_mask_key,
    gp_sources_mask_key=gp_sources_mask_key,
    gp_sources_categories_mask_key=gp_sources_categories_mask_key,
    latent_key=latent_key,
    conv_layer_encoder=conv_layer_encoder,
    active_gp_thresh_ratio=active_gp_thresh_ratio,
)

micro_model.adata.layers["counts"] = micro_model.adata.layers["counts"].astype("float32")
micro_model.train(
    n_epochs=n_epochs,
    n_epochs_all_gps=50,
    lr=lr,
    lambda_edge_recon=lambda_edge_recon,
    lambda_gene_expr_recon=lambda_gene_expr_recon,
    lambda_l1_masked=lambda_l1_masked,
    edge_batch_size=edge_batch_size,
    n_sampled_neighbors=n_sampled_neighbors,
    use_cuda_if_available=use_cuda_if_available,
    verbose=True,
)

sc.pp.neighbors(micro_model.adata, use_rep=latent_key, key_added=latent_key)
sc.tl.umap(micro_model.adata, neighbors_key=latent_key)
sc.tl.leiden(
    adata=micro_model.adata,
    resolution=0.3,
    key_added="latent_leiden_0.3",
    neighbors_key=latent_key,
)

# Differential GP enrichment testing across microniches (|log Bayes factor| >= 2.3)
enriched_gps = micro_model.run_differential_gp_tests(
    cat_key="latent_leiden_0.3",
    selected_cats=None,
    comparison_cats="rest",
    log_bayes_factor_thresh=2.3,
)

micro_model_path = "artifacts/injury_microniches/model"
os.makedirs(micro_model_path, exist_ok=True)
micro_model.save(
    dir_path=micro_model_path,
    overwrite=True,
    save_adata=True,
    adata_file_name="adata.h5ad",
)
