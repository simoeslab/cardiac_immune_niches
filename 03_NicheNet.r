# Differential NicheNet analysis adapted for zebrafish (structural senders -> mpeg1.1+ receivers)
# Input: combined_sct_atlas_mpeg.rds from 02_AtlasCombining.r

suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
  library(ggplot2)
  library(nichenetr)
  library(RColorBrewer)
})

combined <- readRDS('combined_sct_atlas_mpeg.rds')

sample_map_ref <- c(
  "GSM4817933_Hr1_v3Dr11"           = "ref_Regenerating",
  "GSM4817934_Hr2_v3Dr11"           = "ref_Regenerating",
  "GSM4817935_Hr2_morecells_v3Dr11" = "ref_Regenerating",
  "GSM4817942_Hr9_v3Dr11"           = "ref_Regenerating",
  "GSM4817943_Hr10_v3Dr11"          = "ref_Regenerating",
  "GSM4817944_Hr12_v3Dr11"          = "ref_Regenerating",
  "GSM4817945_Hr13_v3Dr11"          = "ref_Regenerating",
  "GSM4817946_Hr14_v3Dr11"          = "ref_Regenerating",
  "GSM4817928_H5_v3Dr11"            = "ref_Homeostatic",
  "GSM4817929_H6_v3Dr11"            = "ref_Homeostatic",
  "GSM4817930_H7_v3Dr11"            = "ref_Homeostatic",
  "mpeg1.1_Regeneration"                      = "mpeg1.1_Regenerating",
  "mpeg1.1_Sham"                            = "mpeg1.1_Sham",
  "mpeg1.1_Homeostatic"                        = "mpeg1.1_Homeostatic"
)
combined$condition2 <- unname(sample_map_ref[as.character(combined$sample)])

combined$celltypes_aggregate = paste(combined$celltypes, combined$condition2,sep = "_") 
celltype_id = "celltypes_aggregate" 

Idents(combined) <- 'celltypes_aggregate'

# Map human gene symbols to zebrafish orthologs in specified columns
gene_names_hs_to_dr <- function(input_df,
                                gene_name_columns_input_df,
                                hs_dr_file,
                                from_column_hs_dr_file,
                                to_column_hs_dr_file) {
  for (col in gene_name_columns_input_df) {
    tmp <- merge(input_df,
                 hs_dr_file[, c(from_column_hs_dr_file, to_column_hs_dr_file)],
                 by.x = col, by.y = from_column_hs_dr_file)
    tmp[, col] <- tmp[, to_column_hs_dr_file]
    tmp[, to_column_hs_dr_file] <- NULL
    input_df <- tmp
  }
  return(input_df)
}

# Run differential NicheNet comparing two conditions using zebrafish-mapped databases
nichenet_differential <- function(orthologs_file,
                                  niches,
                                  all_data,
                                  cond1,
                                  cond2,
                                  receiver_oi,
                                  expression_pct = 0.10,
                                  lfc_cutoff     = 0.35,
                                  top_n_target   = 250) {
 
  # Load human-to-zebrafish orthologs table
  hs_dr_file <- read.table(orthologs_file, sep = "\t", header = TRUE)
  colnames(hs_dr_file) <- c("gene_id_hs", "gene_name_hs",
                            "gene_id_dr", "gene_name_dr")
  hs_dr_file <- hs_dr_file[!(hs_dr_file$gene_name_hs == "" |
                             hs_dr_file$gene_name_dr == ""), ]
 
  # Ligand-target matrix mapped to zebrafish symbols (cached locally)
  if (file.exists("ligand_target_matrix_danio_rerio")) {
    ligand_target_matrix <- readRDS("ligand_target_matrix_danio_rerio")
  } else {
    if (file.exists("ligand_target_matrix_original")) {
      ltm <- readRDS("ligand_target_matrix_original")
    } else {
      ltm <- readRDS(url(
        "https://zenodo.org/record/3260758/files/ligand_target_matrix.rds"))
      saveRDS(ltm, "ligand_target_matrix_original")
    }
 
    ltm <- as.data.frame(ltm)
    ltm$target <- rownames(ltm)
    ltm_long <- pivot_longer(ltm, cols = !target,
                             names_to = "ligand", values_to = "count")
 
    ltm_dr <- gene_names_hs_to_dr(
      ltm_long,
      gene_name_columns_input_df = c("target", "ligand"),
      hs_dr_file                 = hs_dr_file,
      from_column_hs_dr_file     = "gene_name_hs",
      to_column_hs_dr_file       = "gene_name_dr")
 
    ltm_wide <- pivot_wider(ltm_dr,
                            names_from  = "ligand",
                            values_from = "count",
                            values_fn   = mean)
    ltm_wide <- as.data.frame(ltm_wide)
    rownames(ltm_wide) <- ltm_wide$target
    ltm_wide$target <- NULL
 
    ligand_target_matrix <- apply(as.matrix(ltm_wide), 2, as.numeric)
    rownames(ligand_target_matrix) <- rownames(ltm_wide)
    saveRDS(ligand_target_matrix, "ligand_target_matrix_danio_rerio")
  }
 
  # Ligand-receptor network mapped to zebrafish symbols
  if (file.exists("lr_network_original")) {
    lr_network <- readRDS("lr_network_original")
  } else {
    lr_network <- readRDS(url(
      "https://zenodo.org/record/3260758/files/lr_network.rds"))
    saveRDS(lr_network, "lr_network_original")
  }
  lr_network <- gene_names_hs_to_dr(
    lr_network,
    gene_name_columns_input_df = c("from", "to"),
    hs_dr_file                 = hs_dr_file,
    from_column_hs_dr_file     = "gene_name_hs",
    to_column_hs_dr_file       = "gene_name_dr")
  lr_network <- lr_network %>%
    dplyr::rename(ligand = from, receptor = to) %>%
    distinct(ligand, receptor)
 
  # Differential expression for senders and receivers
  assay_oi <- "SCT"
 
  DE_sender <- calculate_niche_de(
    seurat_obj = all_data %>% subset(features = unique(lr_network$ligand)),
    niches     = niches,
    type       = "sender",
    assay_oi   = assay_oi)
 
  DE_receiver <- calculate_niche_de(
    seurat_obj = all_data %>% subset(features = unique(lr_network$receptor)),
    niches     = niches,
    type       = "receiver",
    assay_oi   = assay_oi)
 
  # Replace +/- Inf log2FCs with the finite max/min.
  cap_infinite_lfc <- function(df) {
    df %>% mutate(avg_log2FC = ifelse(
      avg_log2FC ==  Inf, max(avg_log2FC[is.finite(avg_log2FC)]),
      ifelse(avg_log2FC == -Inf, min(avg_log2FC[is.finite(avg_log2FC)]),
             avg_log2FC)))
  }
  DE_sender   <- cap_infinite_lfc(DE_sender)
  DE_receiver <- cap_infinite_lfc(DE_receiver)
 
  DE_sender_processed <- process_niche_de(
    DE_table       = DE_sender,
    niches         = niches,
    expression_pct = expression_pct,
    type           = "sender")
  DE_receiver_processed <- process_niche_de(
    DE_table       = DE_receiver,
    niches         = niches,
    expression_pct = expression_pct,
    type           = "receiver")
 
  DE_sender_receiver <- combine_sender_receiver_de(
    DE_sender_processed, DE_receiver_processed, lr_network,
    specificity_score = "min_lfc")
 
  # Non-spatial placeholder scores (spatial weights set to 0 below)
  spatial_info <- tibble(
    celltype_region_oi    = "Endocardium (frzb)_7pi",
    celltype_other_region = "Epicardium (Ventricle)_7pi",
    niche                 = "cryoinjury",
    celltype_type         = "sender")
 
  sender_spatial_DE_processed <- get_non_spatial_de(
      niches       = niches,
      spatial_info = spatial_info,
      type         = "sender",
      lr_network   = lr_network) %>%
    mutate(scaled_ligand_score_spatial =
             scale_quantile_adapted(ligand_score_spatial))
 
  receiver_spatial_DE_processed <- get_non_spatial_de(
      niches       = niches,
      spatial_info = spatial_info,
      type         = "receiver",
      lr_network   = lr_network) %>%
    mutate(scaled_receptor_score_spatial =
             scale_quantile_adapted(receptor_score_spatial))
 
  # Target gene DE in receiver cells
  DE_receiver_targets <- calculate_niche_de_targets(
    seurat_obj     = all_data,
    niches         = niches,
    lfc_cutoff     = lfc_cutoff,
    expression_pct = expression_pct,
    assay_oi       = assay_oi)
 
  DE_receiver_processed_targets <- process_receiver_target_de(
    DE_receiver_targets = DE_receiver_targets,
    niches              = niches,
    expression_pct      = expression_pct,
    specificity_score   = "min_lfc")
 
  background <- DE_receiver_processed_targets %>%
    pull(target) %>% unique()
 
  geneset_for_niche <- function(niche_receiver) {
    DE_receiver_processed_targets %>%
      filter(receiver           == niche_receiver,
             target_score       >= lfc_cutoff,
             target_significant == 1,
             target_present     == 1) %>%
      pull(target) %>% unique()
  }
  geneset_niche1 <- geneset_for_niche(niches[[1]]$receiver)
  geneset_niche2 <- geneset_for_niche(niches[[2]]$receiver)
 
  message("number of geneset niche1:    ", length(geneset_niche1))
  message("number of geneset niche2:    ", length(geneset_niche2))
  message("number of geneset background: ", length(background))
 
  # Ligand activity inference
  niche_geneset_list <- setNames(
    list(
      list(receiver   = niches[[1]]$receiver,
           geneset    = geneset_niche1,
           background = background),
      list(receiver   = niches[[2]]$receiver,
           geneset    = geneset_niche2,
           background = background)),
    c(cond1, cond2))
 
  ligand_activities_targets <- get_ligand_activities_targets(
    niche_geneset_list   = niche_geneset_list,
    ligand_target_matrix = ligand_target_matrix,
    top_n_target         = top_n_target)
 
  # Average expression and detection fraction for ligands, receptors and targets
  features_oi <- union(lr_network$ligand, lr_network$receptor) %>%
    union(ligand_activities_targets$target) %>%
    setdiff(NA)
 
  dotplot <- suppressWarnings(Seurat::DotPlot(
    all_data %>% subset(idents = unique(unlist(niches))),
    features = features_oi,
    assay    = assay_oi))
 
  exprs_tbl <- dotplot$data %>%
    as_tibble() %>%
    rename(celltype          = id,
           gene              = features.plot,
           expression        = avg.exp,
           expression_scaled = avg.exp.scaled,
           fraction          = pct.exp) %>%
    mutate(fraction = fraction / 100,
           gene     = as.character(gene)) %>%
    select(celltype, gene, expression, expression_scaled, fraction) %>%
    distinct() %>%
    arrange(gene)
 
  exprs_tbl_ligand <- exprs_tbl %>%
    filter(gene %in% lr_network$ligand) %>%
    rename(sender                   = celltype,
           ligand                   = gene,
           ligand_expression        = expression,
           ligand_expression_scaled = expression_scaled,
           ligand_fraction          = fraction) %>%
    mutate(scaled_ligand_expression_scaled =
             scale_quantile_adapted(ligand_expression_scaled),
           ligand_fraction_adapted = ligand_fraction) %>%
    mutate_cond(ligand_fraction >= expression_pct,
                ligand_fraction_adapted = expression_pct) %>%
    mutate(scaled_ligand_fraction_adapted =
             scale_quantile_adapted(ligand_fraction_adapted))
 
  exprs_tbl_receptor <- exprs_tbl %>%
    filter(gene %in% lr_network$receptor) %>%
    rename(receiver                   = celltype,
           receptor                   = gene,
           receptor_expression        = expression,
           receptor_expression_scaled = expression_scaled,
           receptor_fraction          = fraction) %>%
    mutate(scaled_receptor_expression_scaled =
             scale_quantile_adapted(receptor_expression_scaled),
           receptor_fraction_adapted = receptor_fraction) %>%
    mutate_cond(receptor_fraction >= expression_pct,
                receptor_fraction_adapted = expression_pct) %>%
    mutate(scaled_receptor_fraction_adapted =
             scale_quantile_adapted(receptor_fraction_adapted))
 
  exprs_tbl_target <- exprs_tbl %>%
    filter(gene %in% ligand_activities_targets$target) %>%
    rename(receiver                 = celltype,
           target                   = gene,
           target_expression        = expression,
           target_expression_scaled = expression_scaled,
           target_fraction          = fraction)
 
  exprs_sender_receiver <- lr_network %>%
    inner_join(exprs_tbl_ligand,   by = "ligand") %>%
    inner_join(exprs_tbl_receptor, by = "receptor") %>%
    inner_join(DE_sender_receiver %>% distinct(niche, sender, receiver))
 
  ligand_scaled_receptor_expression_fraction_df <- exprs_sender_receiver %>%
    group_by(ligand, receiver) %>%
    mutate(rank_receptor_expression = dense_rank(receptor_expression),
           rank_receptor_fraction   = dense_rank(receptor_fraction),
           ligand_scaled_receptor_expression_fraction =
             0.5 * ((rank_receptor_fraction / max(rank_receptor_fraction)) +
                    (rank_receptor_expression / max(rank_receptor_expression)))) %>%
    distinct(ligand, receptor, receiver,
             ligand_scaled_receptor_expression_fraction) %>%
    ungroup()
 
  # Prioritization scoring
  prioritizing_weights <- c(
    "scaled_ligand_score"                        = 5,
    "scaled_ligand_expression_scaled"            = 1,
    "ligand_fraction"                            = 1,
    "scaled_ligand_score_spatial"                = 0,
    "scaled_receptor_score"                      = 0.5,
    "scaled_receptor_expression_scaled"          = 0.5,
    "receptor_fraction"                          = 1,
    "ligand_scaled_receptor_expression_fraction" = 1,
    "scaled_receptor_score_spatial"              = 0,
    "scaled_activity"                            = 0,
    "scaled_activity_normalized"                 = 1)
 
  output <- list(
    DE_sender_receiver                            = DE_sender_receiver,
    ligand_scaled_receptor_expression_fraction_df = ligand_scaled_receptor_expression_fraction_df,
    sender_spatial_DE_processed                   = sender_spatial_DE_processed,
    receiver_spatial_DE_processed                 = receiver_spatial_DE_processed,
    ligand_activities_targets                     = ligand_activities_targets,
    DE_receiver_processed_targets                 = DE_receiver_processed_targets,
    exprs_tbl_ligand                              = exprs_tbl_ligand,
    exprs_tbl_receptor                            = exprs_tbl_receptor,
    exprs_tbl_target                              = exprs_tbl_target)
 
  prioritization_tables <- get_prioritization_tables(output,
                                                     prioritizing_weights)
 
  output_original <- output
 
  # Select top prioritized ligands and ligand-receptor pairs
  top_ligand_niche_df <-
    prioritization_tables$prioritization_tbl_ligand_receptor %>%
    select(niche, sender, receiver, ligand, receptor, prioritization_score) %>%
    group_by(ligand) %>%
    top_n(1, prioritization_score) %>%
    ungroup() %>%
    select(ligand, receptor, niche) %>%
    rename(top_niche = niche)
 
  top_ligand_receptor_niche_df <-
    prioritization_tables$prioritization_tbl_ligand_receptor %>%
    select(niche, sender, receiver, ligand, receptor, prioritization_score) %>%
    group_by(ligand, receptor) %>%
    top_n(1, prioritization_score) %>%
    ungroup() %>%
    select(ligand, receptor, niche) %>%
    rename(top_niche = niche)
 
  ligand_prioritized_tbl_oi <-
    prioritization_tables$prioritization_tbl_ligand_receptor %>%
    select(niche, sender, receiver, ligand, prioritization_score) %>%
    group_by(ligand, niche) %>%
    top_n(1, prioritization_score) %>%
    ungroup() %>%
    distinct() %>%
    inner_join(top_ligand_niche_df) %>%
    filter(niche == top_niche) %>%
    group_by(niche) %>%
    top_n(50, prioritization_score) %>%
    ungroup()
 
  # LFC plot for top 50 ligands
  filtered_ligands_50 <- ligand_prioritized_tbl_oi %>%
    filter(receiver == receiver_oi) %>%
    pull(ligand) %>% unique()
 
  prioritized_tbl_oi_50 <-
    prioritization_tables$prioritization_tbl_ligand_receptor %>%
    filter(ligand %in% filtered_ligands_50) %>%
    select(niche, sender, receiver, ligand, receptor,
           ligand_receptor, prioritization_score) %>%
    distinct() %>%
    inner_join(top_ligand_receptor_niche_df) %>%
    group_by(ligand) %>%
    filter(receiver == receiver_oi) %>%
    top_n(2, prioritization_score) %>%
    ungroup()
 
  lfc_plot <- make_ligand_receptor_lfc_plot(
      receiver_oi, prioritized_tbl_oi_50,
      prioritization_tables$prioritization_tbl_ligand_receptor,
      plot_legend = TRUE, heights = 1000, widths = 200) +
    theme(axis.text.x = element_text(angle = 10, hjust = 0.5))
 
  ggsave(paste0(Sys.Date(), "_", receiver_oi, "_lfc_plot.png"),
         lfc_plot, width = 4000, height = 5000,
         units = "px", limitsize = FALSE)
 
  # Ligand activity and target expression plot
  exprs_activity_target_plot <- make_ligand_activity_target_exprs_plot(
    receiver_oi, prioritized_tbl_oi_50,
    prioritization_tables$prioritization_tbl_ligand_receptor,
    prioritization_tables$prioritization_tbl_ligand_target,
    output$exprs_tbl_ligand,
    output$exprs_tbl_target,
    lfc_cutoff,
    ligand_target_matrix,
    plot_legend = FALSE,
    heights = NULL, widths = NULL)
 
  ggsave(paste0(Sys.Date(), "_", receiver_oi,
                "_exprs_activity_target_plot.png"),
         exprs_activity_target_plot$combined_plot,
         width = 6000, height = 5000, units = "px", limitsize = FALSE)
  ggsave(paste0(receiver_oi, "_", Sys.Date(),
                "_exprs_activity_target_plot_legends.png"),
         exprs_activity_target_plot$legends)
 
  # Circos plot for top 15 ligands
  filtered_ligands_15 <- ligand_prioritized_tbl_oi %>%
    filter(receiver == receiver_oi) %>%
    top_n(15, prioritization_score) %>%
    pull(ligand) %>% unique()
 
  prioritized_tbl_oi <-
    prioritization_tables$prioritization_tbl_ligand_receptor %>%
    filter(ligand %in% filtered_ligands_15) %>%
    select(niche, sender, receiver, ligand, receptor,
           ligand_receptor, prioritization_score) %>%
    distinct() %>%
    inner_join(top_ligand_receptor_niche_df) %>%
    group_by(ligand) %>%
    filter(receiver == receiver_oi) %>%
    top_n(2, prioritization_score) %>%
    ungroup()
 
  senders_sorted   <- sort(unique(prioritized_tbl_oi$sender))
  receivers_sorted <- sort(unique(prioritized_tbl_oi$receiver))
  colors_sender    <- brewer.pal(n = length(senders_sorted),
                                 name = "Spectral") %>%
    magrittr::set_names(senders_sorted)
  colors_receiver  <- c("lavender") %>%
    magrittr::set_names(receivers_sorted)
 
  circos_output <- make_circos_lr(prioritized_tbl_oi,
                                  colors_sender, colors_receiver)
 
  return(list(
    prioritization_tables      = prioritization_tables,
    output                     = output,
    prioritized_tbl_oi         = prioritized_tbl_oi,
    exprs_activity_target_plot = exprs_activity_target_plot,
    lfc_plot                   = lfc_plot,
    circos_output              = circos_output,
    output_original            = output_original))
}

frequency_table <- table(combined@meta.data$celltypes,
                         combined@meta.data$condition2)
frequency_table <- as.data.frame.matrix(frequency_table)
frequency_table

# Check cell counts per cell type across Homeostatic and Regenerating
keep_cols <- grepl("Homeostatic|Regenerating", colnames(frequency_table))
frequency_table <- frequency_table[, keep_cols]

mpeg_cols <- grepl("^mpeg1\\.1", colnames(frequency_table))
ref_cols  <- grepl("^ref",       colnames(frequency_table))

mpeg_ok <- apply(frequency_table[, mpeg_cols, drop = FALSE], 1,
                 function(x) all(x > 10))
ref_ok  <- apply(frequency_table[, ref_cols,  drop = FALSE], 1,
                 function(x) all(x > 10))

frequency_table <- frequency_table[mpeg_ok | ref_ok, ]

combined <- PrepSCTFindMarkers(combined)
saveRDS(combined, 'combined_sct_atlas_mpeg_prepsct.rds')

default_senders <- c(
  "Bl.ves.EC (apnln)",
  "Bl.ves.EC (lyve1)",
  "Bl.ves.EC (plvapb)",
  "Cardiomyocytes (proliferating)",
  "Cardiomyocytes (ttn.2) A",
  "Cardiomyocytes (ttn.2) V",
  "Cardiomyocytes A",
  "Cardiomyocytes V",
  "Endocardium (A)",
  "Endocardium (frzb)",
  "Endocardium (V)",
  "Epicardium (Atrium)",
  "Epicardium (Ventricle)",
  "Fibroblast-like cells",
  "Fibroblasts",
  "Monocytes",
  "Myelin cells",
  "Neutrophils",
  "Perivascular cells",
  "Smooth muscle cells",
  "T-cells"
)
 
default_receivers <- c(
  "1 - Resident - Inflammatory",
  "2 - APC - Inflammatory",
  "3 - APC - Recruiting",
  "4 - Phagolysosomal",
  "6 - Remodelling",
  "7 - Stress adapted - Inflammatory",
  "8 - Pro-resolving - Clearance",
  "9 - Resident - Metabolic",
  "Angiogenic",
  "B-cells",
  "DCs",
  "NK-like cells",
  "Unidentified"
)

senders_regenerating = paste0(default_senders, "_ref_Regenerating")
senders_homeostatic = paste0(default_senders, "_ref_Homeostatic")

cond1 <- "regenerating"
cond2 <- "homeostatic"

# If default_receivers is a list, make it a character vector
default_receivers <- unlist(default_receivers)

orthologs_file <- "human_to_zebrafish_orthologs.txt"

all_data <- combined

pipeline <- list()

for (receiver in default_receivers) {

  niches <- list(
    "regenerating" = list(
      "sender" = senders_regenerating,
      "receiver" = paste0(receiver, "_mpeg1.1_Regenerating")
    ),

    "homeostatic" = list(
      "sender" = senders_homeostatic,
      "receiver" = paste0(receiver, "_mpeg1.1_Homeostatic")
    )
  )

  receiver_oi <- paste0(receiver, "_mpeg1.1_Regenerating")

  pipeline[[receiver]] <- nichenet_differential(
    orthologs_file = orthologs_file,
    niches = niches,
    all_data = all_data,
    cond1 = cond1,
    cond2 = cond2,
    receiver_oi = receiver_oi
  )
}

saveRDS(pipeline, "nichenet_pipeline_results.rds")
