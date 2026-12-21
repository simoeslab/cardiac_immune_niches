# scRNA-seq analysis of mpeg1.1+ cardiac immune cells (homeostatic, sham, 5 dpi cryoinjury)
# Covers QC, integration, annotation, macrophage subclustering, and Fig. 1 / Fig. S1 plots.
# Raw CellBender-filtered h5 files and processed objects are deposited under GEO GSE316360.

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratDisk)
  library(tidyverse)
  library(ggplot2)
  library(gridExtra)
  library(leidenAlg)
  library(patchwork)
  library(dplyr)
  library(SCP)
  library(scCustomize)
})

# Load CellBender-filtered 10x matrices (adjust paths to your local GSE316360 files)
regen <- Read10X_h5("~/Thesis/raw_data/cryoinjury_cellbender/cryoinjury_cellbender_raw_feature_bc_matrix_filtered.h5") %>% CreateSeuratObject(min.cells = 3, min.features = 200)

sham <- Read10X_h5("~/Thesis/raw_data/sham_cellbender/sham_cellbender_raw_feature_bc_matrix_filtered.h5") %>% CreateSeuratObject(min.cells = 3, min.features = 200)

homeostatic <- Read10X_h5("~/Thesis/raw_data/unopened_cellbender/unopened_cellbender_raw_feature_bc_matrix_filtered.h5") %>% CreateSeuratObject(min.cells = 3, min.features = 200)

# QC metrics and filtering (200 < features < 4500, < 10% mitochondrial reads)
homeostatic[["percent.mt"]] <- PercentageFeatureSet(homeostatic, pattern = "^mt-")
sham[["percent.mt"]] <- PercentageFeatureSet(sham, pattern = "^mt-")
regen[["percent.mt"]] <- PercentageFeatureSet(regen, pattern = "^mt-")

VlnPlot(homeostatic, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
VlnPlot(sham, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
VlnPlot(regen, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

# Add condition metadata to each Seurat object
homeostatic$condition <- "Homeostatic"
sham$condition <- "Sham"
regen$condition <- "Regeneration"

# Merge for consistent plotting
all_data <- merge(homeostatic, y = list(sham, regen))

all_data$condition <- factor(all_data$condition, levels = c("Homeostatic", "Sham", "Regeneration"))

# Violin plots
vln_genes <- VlnPlot(all_data, features = "nFeature_RNA", group.by = "condition", pt.size = 0.1) +
  geom_hline(yintercept = 200, linetype = "dashed", color = "red") +
  geom_hline(yintercept = 4500, linetype = "dashed", color = "red") +
  labs(y = "Genes per cell") +
  theme_classic() +
  theme(legend.position = "none") + ggtitle("")

vln_counts <- VlnPlot(all_data, features = "nCount_RNA", group.by = "condition", pt.size = 0.1) +
  labs(y = "UMI counts per cell") +
  theme_classic() +
  theme(legend.position = "none") + ggtitle("")

vln_mito <- VlnPlot(all_data, features = "percent.mt", group.by = "condition", pt.size = 0.1) +
  geom_hline(yintercept = 10, linetype = "dashed", color = "red") +
  labs(y = "Mitochondrial %") +
  theme_classic() + ggtitle("")

# Combine all into one figure
combined_plot <- vln_genes + vln_counts + vln_mito + plot_layout(ncol = 3)
combined_plot

homeostatic <- subset(homeostatic, subset = nFeature_RNA > 200 & nFeature_RNA < 4500 & percent.mt < 10)
sham <- subset(sham, subset = nFeature_RNA > 200 & nFeature_RNA < 4500 & percent.mt < 10)
regen <- subset(regen, subset = nFeature_RNA > 200 & nFeature_RNA < 4500 & percent.mt < 10)

# Doublet detection and removal (Scrublet via SCP)
homeostatic <- RunDoubletCalling(homeostatic, db_method = "Scrublet")
sham <- RunDoubletCalling(sham, db_method = "Scrublet")
regen <- RunDoubletCalling(regen, db_method = "Scrublet")

homeostatic@meta.data %>% nrow()
homeostatic@meta.data %>% filter(db.Scrublet_class == 'doublet') %>% nrow()

sham@meta.data %>% nrow()
sham@meta.data %>% filter(db.Scrublet_class == 'doublet') %>% nrow()

regen@meta.data %>% nrow()
regen@meta.data %>% filter(db.Scrublet_class == 'doublet') %>% nrow()

regen$db.Scrublet_class %>% unique()

homeostatic <- subset(homeostatic, subset = db.Scrublet_class == 'singlet')
sham <- subset(sham, subset = db.Scrublet_class == 'singlet')
regen <- subset(regen, subset = db.Scrublet_class == 'singlet')

# SCTransform v2 normalization and dataset integration
library(sctransform)
regen <- SCTransform(regen, vst.flavor = "v2", verbose = FALSE) %>%
    RunPCA(npcs = 100, verbose = FALSE)
sham <- SCTransform(sham, vst.flavor = "v2", verbose = FALSE) %>%
    RunPCA(npcs = 100, verbose = FALSE)
homeostatic <- SCTransform(homeostatic, vst.flavor = "v2", verbose = FALSE) %>%
    RunPCA(npcs = 100, verbose = FALSE)

combined_obj <- list(regen = regen, sham = sham, homeostatic = homeostatic)
features <- SelectIntegrationFeatures(object.list = combined_obj, nfeatures = 3000)
combined_obj <- PrepSCTIntegration(object.list = combined_obj, anchor.features = features)
sct.anchors <- FindIntegrationAnchors(object.list = combined_obj, normalization.method = "SCT",
    anchor.features = features)
integrated <- IntegrateData(anchorset = sct.anchors, normalization.method = "SCT")

# PCA, UMAP, and Leiden clustering (30 PCs, resolution = 1.0)
integrated <- RunPCA(integrated, verbose = FALSE)
ElbowPlot(integrated, ndims = 100)

integrated <- RunUMAP(integrated, reduction = "pca", dims = 1:30, verbose = FALSE)
integrated <- FindNeighbors(integrated, reduction = "pca", dims = 1:30)
integrated <- FindClusters(integrated, resolution = 1, algorithm = 4)
DimPlot_scCustom(integrated, reduction = "umap")

integrated <- BuildClusterTree(
  integrated,
  dims = 1:30,
  reorder = TRUE,
  reorder.numeric = FALSE
)

# Annotation of clusters based on marker genes
Idents(integrated) <- 'seurat_clusters'
major_annotation <- c(
  'NK-like cells', #1
  'Macrophages',
  'Macrophages',
  'Macrophages',
  'Macrophages',
  'Macrophages',
  'DCs',
  'NK-like cells',
  'Macrophages',
  'Unidentified',
  'Macrophages',
  'Macrophages',
  'Translating',
  'Cycling',
  'Macrophages',
  'Angiogenic',
  'DCs',
  'B-cells',
  'Macrophages',
  'Angiogenic',
  'IL6R'
)

names(major_annotation) <- levels(integrated)
integrated <- RenameIdents(integrated, major_annotation)
integrated$celltypes <- Idents(integrated)

DefaultAssay(integrated) <- 'SCT'
integrated[['ribosome']] <- PercentageFeatureSet(integrated, pattern = "^rpl", assay = 'SCT')

major_lineages <- list(
  Macrophages = c('marco','mfap4','csf1ra','mrc1b','cxcr3.3','irf8'), #cassatt2
  DCs = c('spock3','zbtb46','id2a','znf366','ctsbb','tlr7','tlr9'),
  `B-cells` = c('pax5','cd79a','igl4v8'),
  `NK-like cells` = c('flt3','il2rb','tbx21'),
  Angiogenic = c('fli1a','apln','vegfc','egfl7','notch1b','nfatc1'),
  IL6R = c('il6r','il6st'),
  Translating = 'ribosome',
  Cycling = c('pcna','mki67'),
  General = c('ptprc','mpeg1.1')
)

cluster_gene_df <- do.call(rbind, lapply(names(major_lineages), function(x) {
  data.frame(cluster = x, gene = major_lineages[[x]], stringsAsFactors = FALSE)
}))


#### Patch GroupHeatmap for better visualization of gene expression across clusters
library(SCP)
# ============================================================================
# patch_GroupHeatmap.R
#
# Scriptable replacement for `trace(SCP::GroupHeatmap, edit = TRUE)`.
#
# Patches the `if (isTRUE(add_violin)) { ... }` branch inside GroupHeatmap so
# that each feature's violin gets its own colour cycled from `fill_palcolor`,
# instead of every violin sharing the whole palette.
#
# Usage:
#   source("patch_GroupHeatmap.R")        # apply the patch in the current R session
#   patch_GroupHeatmap()                  # or call explicitly / re-apply after reload
#
# Notes:
# - Edits the function in place via assignInNamespace(); package on-disk files
#   are untouched, so reinstalling SCP reverts this. Re-source this script
#   after any package reload.
# - Uses regex with flexible whitespace to survive cosmetic deparse() drift
#   between R versions. The old block is anchored on the unique FeatureStatPlot
#   argument list, so it should not collide with anything else in the function.
# - If SCP is updated and the original block changes, this script aborts loudly
#   rather than patching the wrong thing.
# ============================================================================

patch_GroupHeatmap <- function(pkg = "SCP", fn_name = "GroupHeatmap",
                               verbose = TRUE) {

  # ---- 1. Locate the live function ------------------------------------------
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(sprintf("Package '%s' is not installed.", pkg))
  }
  fn <- utils::getFromNamespace(fn_name, pkg)
  if (!is.function(fn)) {
    stop(sprintf("%s::%s is not a function.", pkg, fn_name))
  }

  # ---- 2. Deparse to a single string for regex work -------------------------
  # width.cutoff = 500L keeps deparse from inserting awkward line breaks mid
  # argument list, which makes the regex below easier to write.
  fn_text <- paste(deparse(fn, width.cutoff = 500L), collapse = "\n")

  # ---- 3. The block we want to replace --------------------------------------
  # \\s* between tokens absorbs any whitespace/newline differences that
  # deparse() might introduce. The pattern is anchored tightly enough that a
  # collision elsewhere in the function is extremely unlikely.
  old_pattern <- paste0(
    "if \\(isTRUE\\(add_violin\\)\\) \\{\\s*",
    "vlnplots <- FeatureStatPlot\\(srt,\\s*assay = assay,\\s*slot = \"data\",\\s*",
    "flip = flip,\\s*stat\\.by = rownames\\(mat_list\\[\\[cell_group\\]\\]\\),\\s*",
    "cells = names\\(cell_groups\\[\\[cell_group\\]\\]\\),\\s*group\\.by = cell_group,\\s*",
    "split\\.by = split\\.by,\\s*palette = fill_palette,\\s*",
    "palcolor = fill_palcolor,\\s*fill\\.by = fill\\.by,\\s*",
    "same\\.y\\.lims = TRUE,\\s*individual = TRUE,\\s*combine = FALSE\\)"
  )

  # ---- 4. The replacement block ---------------------------------------------
  # Kept faithful to what you supplied. Note: if `fill_palcolor` has length 0
  # the original snippet leaves `current_color` undefined; preserving that
  # behaviour so the patch is exactly what was requested. Add an `else` branch
  # here if you want a fallback.
  new_block <- 'if (isTRUE(add_violin)) {
    vlnplots <- list()
    feature_names <- rownames(mat_list[[cell_group]])
    for (i in seq_along(feature_names)) {
      if (length(fill_palcolor) > 0) {
        color_index <- i %% length(fill_palcolor)
        color_index <- if (color_index == 0) length(fill_palcolor) else color_index
        current_color <- fill_palcolor[color_index]
      }
      feature <- feature_names[i]
      vlnplot <- FeatureStatPlot(srt,
        assay = assay, slot = "data", flip = flip,
        stat.by = feature,
        cells = names(cell_groups[[cell_group]]),
        group.by = cell_group, split.by = split.by,
        palette = fill_palette, palcolor = current_color,
        fill.by = fill.by, same.y.lims = TRUE,
        individual = TRUE, combine = FALSE
      )
      vlnplots <- c(vlnplots, vlnplot)
    }'

  # ---- 5. Verify exactly one match before mutating --------------------------
  hits <- gregexpr(old_pattern, fn_text, perl = TRUE)[[1]]
  n_hits <- if (hits[1] == -1) 0L else length(hits)
  if (n_hits != 1L) {
    stop(sprintf(
      paste("Expected exactly 1 match for the add_violin block in %s::%s,",
            "found %d. The function source may have changed (SCP update?).",
            "Aborting patch — inspect deparse(%s::%s) and update old_pattern."),
      pkg, fn_name, n_hits, pkg, fn_name
    ))
  }

  # ---- 6. Splice in the new block -------------------------------------------
  # Escape backreference markers in the replacement so $ / \ are literal.
  new_block_escaped <- gsub("\\\\", "\\\\\\\\", new_block, fixed = FALSE)
  new_fn_text <- sub(old_pattern, new_block_escaped, fn_text, perl = TRUE)

  if (identical(new_fn_text, fn_text)) {
    stop("sub() did not change the function text. Patch aborted.")
  }

  # ---- 7. Parse text -> function and restore the original environment -------
  # Without this, internal SCP helpers (FeatureStatPlot, etc.) won't be found.
  new_fn <- eval(parse(text = new_fn_text))
  environment(new_fn) <- environment(fn)

  # ---- 8. Install over the original -----------------------------------------
  utils::assignInNamespace(fn_name, new_fn, ns = pkg)

  # Also drop a copy in globalenv so unqualified `GroupHeatmap(...)` calls in
  # the user's session pick up the patched version regardless of search order.
  assign(fn_name, new_fn, envir = globalenv())

  if (isTRUE(verbose)) {
    message(sprintf("Patched %s::%s.", pkg, fn_name))
    message("Quick check — the new branch should be visible here:")
    body_text <- paste(deparse(body(new_fn)), collapse = "\n")
    # Print just the patched region for confirmation.
    m <- regmatches(
      body_text,
      regexpr("if \\(isTRUE\\(add_violin\\)\\) \\{[\\s\\S]*?vlnplots <- c\\(vlnplots, vlnplot\\)\\s*\\}",
              body_text, perl = TRUE)
    )
    if (length(m) == 1L) cat(m, "\n", sep = "")
  }

  invisible(new_fn)
}

# Run on source() so `source("patch_GroupHeatmap.R")` is enough.
patch_GroupHeatmap()

color_assignment_major <- c(
  "NK-like cells" = "#2e2585", 
  "Macrophages" = "#337538", 
  "Angiogenic" = "#dcce7d",
  "DCs" = "#5da899",
  "B-cells" = "#FF8320",
  "IL6R" = "#c26a77",
  "Translating" = "#9f4a97",
  "Cycling" = "#7e2954",
  "Unidentified" = "#dddddd"
)

color_assignment_minor <- c(
  "1" = "#2e2585",
  "2" = "#337538",
  "3" = "#3c7540", 
  "4" = "#509155", 
  "5" = "#44914a", 
  "6" = "#4cb053", 
  "7" = "#3E9FB3",
  "8" = "#3c348a", 
  "9" = "#38ab40",
  "10" = "#dddddd",
  "11" = "#298c30", 
  "12" = "#216b26", 
  "13" = "#9f4a97", 
  "14" = "#7e2954",
  "15" = "#225e26",
  "16"= "#dcce7d", 
  "17" = "#B8DEE6",
  "18" = "#FF8320", 
  "19" = "#326b36",
  "20" = "#a6994c",
  "21" = "#c26a77"
)

integrated$celltypes <- factor(integrated$celltypes, levels = c("Macrophages","DCs","B-cells","NK-like cells", "Angiogenic","IL6R","Translating","Cycling","Unidentified"))


p <- GroupHeatmap(integrated,
  features = cluster_gene_df$gene, assay = 'SCT', 
  feature_split = cluster_gene_df$cluster, 
  split.by = "seurat_clusters",
  add_violin = TRUE, 
  fill.by = "feature", 
  cluster_rows = F,
  nlabel = 0, 
  show_row_names = TRUE, 
  show_column_names = TRUE, 
  group.by = 'celltypes', 
  column_title = 'Major lineage markers',
  
  fill_palcolor = c("#337538","#337538","#337538","#337538","#337538","#337538", "#5da899","#5da899","#5da899","#5da899","#5da899","#5da899","#5da899","#FF8320", "#FF8320", "#FF8320","#2e2585","#2e2585", "#2e2585","#dcce7d","#dcce7d","#dcce7d","#dcce7d","#dcce7d","#dcce7d","#c26a77","#c26a77","#9f4a97","#7e2954", "#7e2954","#636363","#636363"), 
  
  group_palcolor = list(color_assignment_major[match(integrated$celltypes %>% levels(), names(color_assignment_major))] %>% unname()),
  
  cell_split_palcolor = color_assignment_minor[match(integrated$seurat_clusters %>% levels(), names(color_assignment_minor))] %>% unname(),
  
  feature_split_palcolor = c("#337538","#5da899", "#FF8320","#2e2585","#dcce7d","#c26a77"
                             ,"#9f4a97","#7e2954","#dddddd")
  )

p$plot

DimPlot(integrated, group.by='seurat_clusters', cols=color_assignment_minor[match(integrated$seurat_clusters %>% levels(), names(color_assignment_minor))] %>% unname())

# Save the integrated Seurat object
saveRDS(integrated, 'integrated_scRNAseq_mpeg1.rds')

# Macrophage subclustering (re-clustered on the integrated assay, 12 PCs, resolution = 0.5)
Idents(integrated) <- "celltypes"
macs <- subset(integrated, idents = "Macrophages")

# Option A: stay on the integrated assay (fastest, uses existing batch correction)
DefaultAssay(macs) <- "integrated"
macs <- RunPCA(macs, npcs = 50, verbose = FALSE)

ElbowPlot(macs, ndims = 50)
dims_use <- 1:12   # adjust

macs <- FindNeighbors(macs, dims = dims_use)
macs <- RunUMAP(macs, dims = dims_use)
macs <- FindClusters(macs, resolution = 0.5, algorithm = 4)

DimPlot_scCustom(macs, group.by = "condition")
DimPlot_scCustom(macs, label = TRUE) + NoLegend()

# Annotation of macrophage subclusters based on marker genes
modules <- list(
  `Resident core` = c('csf1ra', 'spi1a'),
  `Metabolic/\nlipid handling` = c('klf2a','ucp2', 'slc40a1', 'abca1a', 'me1', 'lpin1', 'fabp3', 'plpp2a'),
  `Damage-sensing\nInflammatory` = c('cd40','nfkbiaa', 'nfkbiab', 'ddit3','il1b', 'tnfa','tnfb','tnfrsf1a', 'atf3'),
  `Stress adaptation/\ntransitioning` = c('socs3a', 'zfp36l1a', 'ddit4', 'jdp2b', 'dusp1'),
  `Pro-survival\ncheckpoint` = c('mcl1a', 'mcl1b'),
  `Antigen\npresentation` = c('cd74a', 'cd74b', 'mhc2dab', 'b2m', 'cd83'),
  `Chemoattractant/\nrecruitment` = c('cxcl20', 'cxcl11.1', 'ccl39.3', 'ccl35.1', 'ccl34b.8', 'ccl34a.4'),
  `Lysosomal/\ngranule` = c('grn1', 'grn2'),
  `Phagolysosomal` = c('ctsd','ctsla','lgmn','lamp2'),
  `Heme-handling` = c('hbaa1', 'hbba2', 'epor','prdx2'),
  `Phagocytosis/\nclearance` = c('marco', 'mertka', 'ctsba','c1qa', 'c1qb', 'c1qc'),
  `Matrix\npro-remodelling` = c('timp2b', 'mfap4'),
  `Translation` = c('ribosome')
)
macs[['ribosome']] <- PercentageFeatureSet(macs, pattern = "^rpl", assay = 'SCT')

go_df <- do.call(rbind, lapply(names(modules), function(x) {
  data.frame(cluster = x, gene = modules[[x]], stringsAsFactors = FALSE)
}))

DefaultAssay(macs) <- 'SCT'
DotPlot_scCustom(macs, go_df$gene, x_lab_rotate = TRUE)

macs_annotation <- c(
"1 - Resident - Inflammatory",
"2 - APC - Inflammatory",
"3 - APC - Recruiting",
"4 - Phagolysosomal",
"5 - Translating",
"6 - Remodelling",
"7 - Stress adapted - Inflammatory",
"8 - Pro-resolving - Clearance",
"9 - Resident - Metabolic",
"10 - Erythrophagocytic"
)

Idents(macs) <- 'seurat_clusters'
names(macs_annotation) <- levels(macs)
macs <- RenameIdents(macs, macs_annotation)
macs$subpop_macs <- Idents(macs)
Idents(macs) <- 'subpop_macs'

macs$subpop_macs <- factor(macs$subpop_macs, levels = c(
"9 - Resident - Metabolic",
"1 - Resident - Inflammatory",
"7 - Stress adapted - Inflammatory",
"2 - APC - Inflammatory",
"3 - APC - Recruiting",
"4 - Phagolysosomal",
"10 - Erythrophagocytic",
"8 - Pro-resolving - Clearance",
"6 - Remodelling",
"5 - Translating"
  ))

p <- GroupHeatmap(macs,
  features = go_df$gene, feature_split = go_df$cluster, nlabel = 0, show_column_names = TRUE,
  group.by = 'subpop_macs', add_dot = TRUE, show_row_names = TRUE, width=unit(25, "cm"), flip = TRUE
)

p$plot

macs <- PrepSCTFindMarkers(macs)
allmarkers <- FindAllMarkers(macs, assay='SCT', group.by = 'subpop_macs')
saveRDS(macs, 'macs_scRNAseq_subset.rds')

DimPlot_scCustom(macs, reduction = "umap", group.by='subpop_macs', split.by='condition')

integrated <- readRDS('integrated_scRNAseq_mpeg1.rds')
macs <- readRDS('macs_scRNAseq_subset.rds')

# Combine the macrophage subcluster annotations back into the integrated object
stopifnot("celltypes"   %in% colnames(integrated@meta.data))
stopifnot("subpop_macs" %in% colnames(macs@meta.data))
stopifnot(all(colnames(macs) %in% colnames(integrated)))

integrated$celltypes_original <- integrated$celltypes
mac_labels <- as.character(macs$subpop_macs)
names(mac_labels) <- colnames(macs)        # cell barcodes
new_celltypes <- as.character(integrated$celltypes)
names(new_celltypes) <- colnames(integrated)
new_celltypes[names(mac_labels)] <- mac_labels
integrated$celltypes <- new_celltypes
table(integrated$celltypes, useNA = "ifany")
all(integrated$celltypes[colnames(macs)] == as.character(macs$subpop_macs))

DimPlot_scCustom(integrated, reduction = "umap", group.by='celltypes')
saveRDS(integrated, 'integrated_annotated.rds')

# --- Part 2: Figures (can start here using integrated_annotated.rds) ---
# Note: GroupHeatmap plots below require patch_GroupHeatmap() from Part 1.
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratDisk)
  library(tidyverse)
  library(ggplot2)
  library(gridExtra)
  library(leidenAlg)
  library(patchwork)
  library(dplyr)
  library(SCP)
  library(scCustomize)
})

integrated <- readRDS('integrated_annotated.rds')
color_assignment_major <- c(
  "NK-like cells" = "#2e2585", 
  "Macrophages" = "#337538", 
  "Angiogenic" = "#dcce7d",
  "DCs" = "#5da899",
  "B-cells" = "#FF8320",
  "IL6R" = "#c26a77",
  "Translating" = "#9f4a97",
  "Cycling" = "#7e2954",
  "Unidentified" = "#dddddd"
)

color_assignment_minor <- c(
  "1" = "#2e2585",
  "2" = "#337538",
  "3" = "#3c7540", 
  "4" = "#509155", 
  "5" = "#44914a", 
  "6" = "#4cb053", 
  "7" = "#3E9FB3",
  "8" = "#3c348a", 
  "9" = "#38ab40",
  "10" = "#dddddd",
  "11" = "#298c30", 
  "12" = "#216b26", 
  "13" = "#9f4a97", 
  "14" = "#7e2954",
  "15" = "#225e26",
  "16"= "#dcce7d", 
  "17" = "#B8DEE6",
  "18" = "#FF8320", 
  "19" = "#326b36",
  "20" = "#a6994c",
  "21" = "#c26a77"
)

color_assignment_condition = c(
  'Homeostatic' = "#4477AA",
  'Sham' = "#228833",
  'Regeneration' = "#AA3377"
)

# Fig. 1B, B': UMAPs coloured by cluster and condition
p <- DimPlot_scCustom(
  integrated,
  group.by   = "seurat_clusters",
  colors_use = color_assignment_minor  
) +
  NoLegend() +
  NoAxes() +
  theme(plot.title = element_blank())

ggsave(
  filename = "figures/fig1_umap_clusters.pdf",
  plot     = p,
  width    = 80,
  height   = 80,
  units    = "mm"
)

p <- DimPlot_scCustom(
  integrated,
  group.by   = "condition",
  colors_use = color_assignment_condition  
) +
  NoLegend() +
  NoAxes() +
  theme(plot.title = element_blank())

ggsave(
  filename = "figures/fig1_umap_condition.pdf",
  plot     = p,
  width    = 80,
  height   = 80,
  units    = "mm"
)

# Fig. 1C: Major lineage marker violin/heatmap plot (requires patch_GroupHeatmap())
DefaultAssay(integrated) <- 'SCT'
integrated[['ribosome']] <- PercentageFeatureSet(integrated, pattern = "^rpl", assay = 'SCT')

major_lineages <- list(
  Macrophages = c('marco','mfap4','csf1ra','mrc1b','cxcr3.3','irf8'), 
  DCs = c('spock3','zbtb46','id2a','znf366','ctsbb','tlr7','tlr9'),
  `B-cells` = c('pax5','cd79a','igl4v8'),
  `NK-like cells` = c('flt3','il2rb','tbx21'),
  Angiogenic = c('fli1a','apln','vegfc','egfl7','notch1b','nfatc1'),
  IL6R = c('il6r','il6st'),
  Translating = 'ribosome',
  Cycling = c('pcna','mki67'),
  General = c('ptprc','mpeg1.1')
)

cluster_gene_df <- do.call(rbind, lapply(names(major_lineages), function(x) {
  data.frame(cluster = x, gene = major_lineages[[x]], stringsAsFactors = FALSE)
}))


p <- GroupHeatmap(integrated,
  features = cluster_gene_df$gene, assay = 'SCT', 
  feature_split = cluster_gene_df$cluster, 
  split.by = "seurat_clusters",
  add_violin = TRUE, 
  fill.by = "feature", 
  cluster_rows = F,
  nlabel = 0, 
  show_row_names = TRUE, 
  show_column_names = TRUE, 
  group.by = 'celltypes_original', 
  column_title = 'Major lineage markers',
  
  fill_palcolor = c("#337538","#337538","#337538","#337538","#337538","#337538", "#5da899","#5da899","#5da899","#5da899","#5da899","#5da899","#5da899","#FF8320", "#FF8320", "#FF8320","#2e2585","#2e2585", "#2e2585","#dcce7d","#dcce7d","#dcce7d","#dcce7d","#dcce7d","#dcce7d","#c26a77","#c26a77","#9f4a97","#7e2954", "#7e2954","#636363","#636363"), 
  
  group_palcolor = list(color_assignment_major[match(integrated$celltypes_original %>% levels(), names(color_assignment_major))] %>% unname()),
  
  cell_split_palcolor = color_assignment_minor[match(integrated$seurat_clusters %>% levels(), names(color_assignment_minor))] %>% unname(),
  
  feature_split_palcolor = c("#337538","#5da899", "#FF8320","#2e2585","#dcce7d","#c26a77"
                             ,"#9f4a97","#7e2954","#dddddd"),
  height=unit('300', 'mm'), width=unit('250', 'mm')
  )

pdf('figures/fig1_violin.pdf', width=unit('30', 'mm'), height=unit('15', 'mm'))
p$plot
dev.off()

# Fig. S1A: T-cell markers (absent in NK-like clusters)
DefaultAssay(integrated) <- 'SCT'
integrated[['ribosome']] <- PercentageFeatureSet(integrated, pattern = "^rpl", assay = 'SCT')

major_lineages <- list(
  other = c('il7r','cd8a','cd8b','cd4-1')
)

cluster_gene_df <- do.call(rbind, lapply(names(major_lineages), function(x) {
  data.frame(cluster = x, gene = major_lineages[[x]], stringsAsFactors = FALSE)
}))


supplementary_genes <- c('il7r','cd8a','cd8b','cd4-1')

p <- GroupHeatmap(integrated,
  features = supplementary_genes, assay = 'RNA', 
  split.by = "seurat_clusters",
  add_violin = TRUE, 
  fill.by = "feature", 
  cluster_rows = F,
  nlabel = 0, 
  show_row_names = TRUE, 
  show_column_names = TRUE, 
  group.by = 'celltypes_original', 
  column_title = 'Major lineage markers',
  
  fill_palcolor = c("#636363","#636363","#636363","#636363"), 
  
  group_palcolor = list(color_assignment_major[match(integrated$celltypes_original %>% levels(), names(color_assignment_major))] %>% unname()),
  
  cell_split_palcolor = color_assignment_minor[match(integrated$seurat_clusters %>% levels(), names(color_assignment_minor))] %>% unname(),
    height=unit('100', 'mm'), width=unit('250', 'mm')
  )

pdf('figures/figure1_supp.pdf', height = 1504*2/300, width = 2256*2/300)
p$plot
dev.off()

integrated$seurat_clusters <- factor(integrated$seurat_clusters, levels = c(
  "2","3","4","5","6","9","11","12","15","19","7","17","18","1","8","16","20","21","13","14","10"
))

p2 <- FeatureStatPlot(integrated,
  stat.by = cluster_gene_df$gene,
  legend.position = "top", legend.direction = "horizontal",
  group.by = "seurat_clusters", bg.by = "celltypes_original", stack = TRUE
)

p2

# Fig. 1D: Lineage proportions across conditions
integrated$condition <- factor(integrated$condition, levels = c(
  "Homeostatic","Sham","Regeneration"
))


p2 <- CellStatPlot(
  integrated,
  stat.by = "celltypes_original",
  group.by = "condition",
  plot_type = "bar",
  palcolor = c(color_assignment_major[
    match(
      levels(integrated$celltypes_original),
      names(color_assignment_major)
    )
  ] %>% unname()),
#  title = 'Lineage proportion changes upon injury',
  label.size = 25
) + 
theme(
  legend.position = 'none',
  axis.title.x = element_text(size = 20),
  axis.title.y = element_text(size = 20),
  axis.text.x = element_text(size = 18),
  axis.text.y = element_text(size = 18),
  plot.title = element_text(size = 24, face = "bold")
)

ggsave(
    filename = 'figures/fig1_composition.pdf',
    plot = p2,
    width = 1500,
    height = 1900,
    unit = 'px',
    dpi = 300
  )



# Volcano plot helper used for Fig. S1B-D
library(ggplot2)
library(ggrepel)

VolcanoPlot_DF <- function(
    df,
    gene_column   = "gene",      # column with gene names ("rowname" to use rownames)
    DE_threshold  = NULL,        # optional string override, e.g. "abs(avg_log2FC) > 1 & p_val_adj < 0.05"
    pval_cutoff   = 0.05,        # horizontal threshold line + significance call
    log2FC_cutoff = 1,           # vertical threshold lines + significance call
    pt.size = 1,
    pt.alpha = 1,
    cols.highlight = "black",
    sizes.highlight = 1,
    alpha.highlight = 1,
    stroke.highlight = 0.5,
    color.up   = "red",          # significant, log2FC > 0
    color.down = "blue",         # significant, log2FC < 0
    color.ns   = "grey70",       # not significant (now solid + visible)
    nlabel = 5,
    features_label = NULL,        # vector of gene names to label
    label.fg = "black",
    label.bg = "white",
    label.bg.r = 0.1,
    label.size = 4,
    line.color = "grey40",        # threshold line colour
    line.type  = "dashed",        # threshold line type
    aspect.ratio = NULL,
    xlab = "log2 Fold Change",
    ylab = "-log10(adjusted p-value)",
    title = NULL
) {

  # --- Step 1: validate input ---
  if (!is.data.frame(df)) stop("Input must be a data.frame")
  required_cols <- c("avg_log2FC", "p_val_adj")
  missing_cols  <- setdiff(required_cols, colnames(df))
  if (length(missing_cols) > 0)
    stop("Missing required columns: ", paste(missing_cols, collapse = ", "))

  # gene column handling
  if (gene_column == "rowname" && !"rowname" %in% colnames(df)) {
    if (!is.null(rownames(df))) {
      df$gene <- rownames(df); gene_column <- "gene"
    } else stop("No rownames found and 'gene' column not specified")
  } else if (!gene_column %in% colnames(df)) {
    stop("Gene column '", gene_column, "' not found in dataframe")
  }
  if (gene_column != "gene") df$gene <- df[[gene_column]]

  de_df <- df

  # --- Step 2: clip extreme log2FC for display ---
  x_upper <- quantile(de_df$avg_log2FC[is.finite(de_df$avg_log2FC)], 0.99, na.rm = TRUE)
  x_lower <- quantile(de_df$avg_log2FC[is.finite(de_df$avg_log2FC)], 0.01, na.rm = TRUE)
  if (x_upper > 0 & x_lower < 0) {                 # make symmetric if it crosses zero
    value_range <- min(abs(c(x_upper, x_lower)), na.rm = TRUE)
    x_upper <-  value_range
    x_lower <- -value_range
  }
  de_df$border <- FALSE
  de_df$border[de_df$avg_log2FC > x_upper] <- TRUE
  de_df$avg_log2FC[de_df$avg_log2FC > x_upper] <- x_upper
  de_df$border[de_df$avg_log2FC < x_lower] <- TRUE
  de_df$avg_log2FC[de_df$avg_log2FC < x_lower] <- x_lower

  # --- Step 3: coordinates ---
  de_df$x <- de_df$avg_log2FC
  de_df$y <- -log10(de_df$p_val_adj)
  de_df$distance <- de_df$x^2 + de_df$y^2

  # --- Step 4: significance status (drives colour AND matches the drawn lines) ---
  if (is.null(DE_threshold)) {
    de_df$DE <- de_df$p_val_adj < pval_cutoff & abs(de_df$x) > log2FC_cutoff
  } else {
    de_df$DE <- FALSE
    de_df$DE[with(de_df, eval(rlang::parse_expr(DE_threshold)))] <- TRUE
  }
  de_df$status <- "NS"
  de_df$status[de_df$DE & de_df$x > 0] <- "Up"
  de_df$status[de_df$DE & de_df$x < 0] <- "Down"
  de_df$status <- factor(de_df$status, levels = c("Down", "NS", "Up"))

  # --- Step 5: which genes to label ---
  de_df$label <- FALSE
  if (is.null(features_label)) {
    de_df$label[head(order(de_df$distance, decreasing = TRUE), nlabel)] <- TRUE
  } else {
    de_df$label[de_df$gene %in% features_label] <- TRUE
  }

  # --- Step 6: build plot ---
  jitter <- position_jitter(width = 0.2, height = 0.2, seed = 11)

  p <- ggplot() +
    # NS points (solid grey -> always visible, even near 0)
    geom_point(data = de_df[!de_df$DE & !de_df$border, ],
               aes(x = x, y = y), color = color.ns, size = pt.size, alpha = pt.alpha) +
    geom_point(data = de_df[!de_df$DE & de_df$border, ],
               aes(x = x, y = y), color = color.ns, size = pt.size, alpha = pt.alpha,
               position = jitter) +
    # significant points: black ring
    geom_point(data = de_df[de_df$DE & !de_df$border, ],
               aes(x = x, y = y), color = cols.highlight,
               size = sizes.highlight + stroke.highlight, alpha = alpha.highlight) +
    geom_point(data = de_df[de_df$DE & de_df$border, ],
               aes(x = x, y = y), color = cols.highlight,
               size = sizes.highlight + stroke.highlight, alpha = alpha.highlight,
               position = jitter) +
    # significant points: coloured by direction (up/down)
    geom_point(data = de_df[de_df$DE & !de_df$border, ],
               aes(x = x, y = y, color = status), size = pt.size, alpha = pt.alpha) +
    geom_point(data = de_df[de_df$DE & de_df$border, ],
               aes(x = x, y = y, color = status), size = pt.size, alpha = pt.alpha,
               position = jitter) +
    # threshold lines
    geom_vline(xintercept = c(-log2FC_cutoff, log2FC_cutoff),
               color = line.color, linetype = line.type) +
    geom_hline(yintercept = -log10(pval_cutoff),
               color = line.color, linetype = line.type) +
    # gene labels
    geom_text_repel(
      data = de_df[de_df$label, ],
      aes(x = x, y = y, label = gene),
      min.segment.length = 0, max.overlaps = 100,
      segment.colour = "grey40",
      color = label.fg, bg.color = label.bg, bg.r = label.bg.r,
      size = label.size, force = 20
    ) +
    labs(x = xlab, y = ylab, title = title) +
    scale_color_manual(
      name   = NULL,
      values = c(Down = color.down, NS = color.ns, Up = color.up),
      breaks = c("Down", "Up")     # only show Up/Down in the legend
    ) +
    theme_bw() +
    theme(aspect.ratio = aspect.ratio, panel.grid.minor = element_blank())

  return(p)
}


# Fig. 1E-G & Fig. S1B-D: DGE (Regeneration vs Homeostatic) and GO enrichment
integrated <- readRDS('integrated_annotated.rds')

# Macrophages (Fig. 1E, Fig. S1B)
macrophages <- subset(integrated, subset = celltypes_original == "Macrophages")
# Set the comparison axis as the identity
Idents(macrophages) <- "condition"
macrophages <- PrepSCTFindMarkers(macrophages)
deg <- FindMarkers(
  object         = macrophages,
  ident.1        = "Regeneration",   # numerator
  ident.2        = "Homeostatic",    # denominator
  assay          = "SCT",
  test.use       = "poisson",         # default; solid choice
)

library(clusterProfiler)
library(enrichplot)
library(org.Dr.eg.db)
org_db <- org.Dr.eg.db

deg$gene <- rownames(deg)

# Significant genes, split by direction
sig_up <- deg$gene[deg$p_val_adj < 0.05 & deg$avg_log2FC > 1]

go_up <- enrichGO(
  gene          = sig_up,
  OrgDb         = org_db,
  keyType       = "SYMBOL",
  ont           = "BP",          # "BP", "MF", "CC", or "ALL"
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE
)

as.data.frame(go_up)

go_terms <- c("cytokine-mediated signaling pathway", # <--
              "response to cytokine",# <--
              "vacuolar transport",# <--
              "phagocytosis",# <--
              "oxidative phosphorylation",# <--
              "aerobic respiration",# <--
              "ubiquitin-dependent protein catabolic process",
              "superoxide anion generation", # <--
              "regulation of hemopoiesis",
              "myeloid cell development", # <--
              "response to lipopolysaccharide" # <--
              )

go_up_filtered <- as.data.frame(go_up) %>% filter(Description %in% go_terms)

plot <- VolcanoPlot_DF(
  df = deg,
  pval_cutoff   = 0.05,
  color.up   = "#BB0C00",      
  color.down = "#00AFBB",      
  color.ns   = "#BEBEBE",     
  log2FC_cutoff = 1,   
  gene_column = "rowname", 
  features_label = c("il1b",'csf1ra','stat1a','plekhf1','mertka','marco','cox4i1','sdhb','cybb','ncf1')
)

ggsave("figures/supFig1_mac_volcano.pdf", plot = plot, width = 8, height = 6)


go_data <- go_up@result
selected_terms <- c("cytokine-mediated signaling pathway", # <--
              "response to cytokine",# <--
              "vacuolar transport",# <--
              "phagocytosis",# <--
              "oxidative phosphorylation",# <--
              "aerobic respiration",# <--
              "superoxide anion generation", # <--
              "regulation of hemopoiesis",
              "myeloid cell development", # <--
              "response to lipopolysaccharide")
# Filter data
go_data$neg_log10_padj <- -log10(go_data$p.adjust)

plot_data <- go_data %>%
  filter(Description %in% selected_terms)

# Calculate threshold line position
threshold <- -log10(0.05)
# Create plot
p <- ggplot(plot_data, aes(x = reorder(Description, neg_log10_padj), 
                            y = neg_log10_padj)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
  geom_hline(yintercept = threshold, linetype = "dotted", color = "black", size = 0.8) +
  coord_flip() +
  labs(x = "GO Term", 
       y = "-log10(adjusted p-value)", 
       fill = "Comparison",
       title = "GO Term Enrichment") +
  theme_classic() +
  theme(axis.text.y = element_text(size = 10),
        legend.position = "bottom")


ggsave(
  filename = 'figures/go_macs_selected_1.pdf',
  plot = p,
  width = 15,
  height = 8,
  dpi = 300
)

# NK-like cells (Fig. 1F, Fig. S1C)
nklike <- subset(integrated, subset = celltypes_original == "NK-like cells")
# Set the comparison axis as the identity
Idents(nklike) <- "condition"
nklike <- PrepSCTFindMarkers(nklike)

deg <- FindMarkers(
  object         = nklike,
  ident.1        = "Regeneration",   # numerator
  ident.2        = "Homeostatic",    # denominator
  assay          = "SCT",
  test.use       = "poisson"         # default; solid choice
)

library(clusterProfiler)
library(enrichplot)
library(org.Dr.eg.db)
org_db <- org.Dr.eg.db

deg$gene <- rownames(deg)

# Significant genes, split by direction
sig_up <- deg$gene[deg$p_val_adj < 0.05 & deg$avg_log2FC > 1]

go_up <- enrichGO(
  gene          = sig_up,
  OrgDb         = org_db,
  keyType       = "SYMBOL",
  ont           = "BP",          # "BP", "MF", "CC", or "ALL"
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE
)

as.data.frame(go_up)

go_terms <- c("leukocyte activation",
              "adaptive immune response",
              "positive regulation of immune response",
              "immune effector process",
              "positive regulation of cytokine production",
              "actin filament organization"
              )

go_up_filtered <- as.data.frame(go_up) %>% filter(Description %in% go_terms)

plot <- VolcanoPlot_DF(
  df = deg,
  pval_cutoff   = 0.05,
  color.up   = "#BB0C00",      
  color.down = "#00AFBB",      
  color.ns   = "#BEBEBE",     
  log2FC_cutoff = 1,   
  gene_column = "rowname", 
  features_label = c("cyfip1","skap2","lcp1","grna","diaph2","cfl1","il1b","cd83")
)

ggsave("figures/supFig1_NKlike_volcano.pdf", plot = plot, width = 8, height = 6)

go_data <- go_up@result
selected_terms <- c("leukocyte activation",
              "adaptive immune response",
              "positive regulation of immune response",
              "immune effector process",
              "positive regulation of cytokine production")
# Filter data
go_data$neg_log10_padj <- -log10(go_data$p.adjust)

plot_data <- go_data %>%
  filter(Description %in% selected_terms)

# Calculate threshold line position
threshold <- -log10(0.05)
# Create plot
p <- ggplot(plot_data, aes(x = reorder(Description, neg_log10_padj), 
                            y = neg_log10_padj)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
  geom_hline(yintercept = threshold, linetype = "dotted", color = "black", size = 0.8) +
  coord_flip() +
  labs(x = "GO Term", 
       y = "-log10(adjusted p-value)", 
       fill = "Comparison",
       title = "GO Term Enrichment") +
  theme_classic() +
  theme(axis.text.y = element_text(size = 10),
        legend.position = "bottom")


ggsave(
  filename = 'figures/go_nklike_selected_1.pdf',
  plot = p,
  width = 15,
  height = 8,
  dpi = 300
)

# DCs (Fig. 1G, Fig. S1D)
dcs <- subset(integrated, subset = celltypes_original == "DCs")
# Set the comparison axis as the identity
Idents(dcs) <- "condition"
dcs <- PrepSCTFindMarkers(dcs)

deg <- FindMarkers(
  object         = dcs,
  ident.1        = "Regeneration",   # numerator
  ident.2        = "Homeostatic",    # denominator
  assay          = "SCT",
  test.use       = "poisson"         # default; solid choice
)

library(clusterProfiler)
library(enrichplot)
library(org.Dr.eg.db)
org_db <- org.Dr.eg.db

deg$gene <- rownames(deg)

# Significant genes, split by direction
sig_up <- deg$gene[deg$p_val_adj < 0.05 & deg$avg_log2FC > 1]

go_up <- enrichGO(
  gene          = sig_up,
  OrgDb         = org_db,
  keyType       = "SYMBOL",
  ont           = "BP",          # "BP", "MF", "CC", or "ALL"
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2,
  readable      = TRUE
)

as.data.frame(go_up)

go_terms <- c(
              "cytokine-mediated signaling pathway",
              "response to peptide",
              "response to cytokine",
              "cell chemotaxis"
              )

go_up_filtered <- as.data.frame(go_up) %>% filter(Description %in% go_terms)

plot <- VolcanoPlot_DF(
  df = deg,
  pval_cutoff   = 0.05,
  color.up   = "#BB0C00",      
  color.down = "#00AFBB",      
  color.ns   = "#BEBEBE",     
  log2FC_cutoff = 1,   
  gene_column = "rowname", 
  features_label = c("ccr9a","il1b","cxcr4a","crfb4","gnb1a","nek7","cxcr4b")
)

ggsave("figures/supFig1_DCs_volcano.pdf", plot = plot, width = 8, height = 6)

go_data <- go_up@result
selected_terms <- c("cytokine-mediated signaling pathway",
              "response to peptide",
              "response to cytokine",
              "cell chemotaxis")
# Filter data
go_data$neg_log10_padj <- -log10(go_data$p.adjust)

plot_data <- go_data %>%
  filter(Description %in% selected_terms)

# Calculate threshold line position
threshold <- -log10(0.05)
# Create plot
p <- ggplot(plot_data, aes(x = reorder(Description, neg_log10_padj), 
                            y = neg_log10_padj)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
  geom_hline(yintercept = threshold, linetype = "dotted", color = "black", size = 0.8) +
  coord_flip() +
  labs(x = "GO Term", 
       y = "-log10(adjusted p-value)", 
       fill = "Comparison",
       title = "GO Term Enrichment") +
  theme_classic() +
  theme(axis.text.y = element_text(size = 10),
        legend.position = "bottom")


ggsave(
  filename = 'figures/go_DCs_selected_1.pdf',
  plot = p,
  width = 15,
  height = 8,
  dpi = 300
)

# Fig. S1E & Fig. 1H: Macrophage subcluster UMAP and functional module heatmap
macrophages <- readRDS('macs_scRNAseq_subset.rds')

macrophages$subpop_macs <- factor(macrophages$subpop_macs, levels = c(
"9 - Resident - Metabolic",
"1 - Resident - Inflammatory",
"7 - Stress adapted - Inflammatory",
"2 - APC - Inflammatory",
"3 - APC - Recruiting",
"4 - Phagolysosomal",
"8 - Pro-resolving - Clearance",
"6 - Remodelling",
"10 - Erythrophagocytic",
"5 - Translating"
  ))

pdf("fig1supp_umap.pdf", width=unit(20, "cm"))
CellDimPlot(macrophages, label=F, group.by='subpop_macs', split.by='condition')
dev.off()

modules <- list(
  `Damage-sensing\nInflammatory` = c( 'ddit3','nfkbiaa', 'nfkbiab','il1b','tnfb','tnfrsf1a', 'tnfrsf1b'),
  `Resident core` = c('csf1ra', 'spi1a','diaph2','elf1','celf2','cd40'),
  `Metabolic/\nlipid handling` = c('klf2a','ucp2', 'slc40a1', 'abca1a', 'me1', 'lpin1', 'plpp2a'),
  `Stress adaptation/\ntransitioning` = c('socs3a', 'zfp36l1a', 'ddit4', 'jdp2b', 'dusp1', 'mcl1a', 'mcl1b'),
  `Antigen\npresentation` = c('cd74a', 'cd74b', 'mhc2dab', 'cd83'),
  `Chemoattractant/\nrecruitment` = c('cxcl20', 'cxcl11.1', 'ccl39.3', 'ccl35.1', 'ccl34b.8'),
  `Lysosomal/\ngranule` = c('grn1', 'grn2'),
  `Phagolysosomal` = c('ctsd','ctsla','lgmn','lamp2'),
  `Phagocytosis/\nclearance` = c('marco', 'mertka', 'ctsba','c1qa', 'c1qb', 'c1qc'),
  `Matrix\npro-remodelling` = c('timp2b', 'mfap4'),
  `Heme-handling` = c('hbaa1', 'hbba2', 'epor','prdx2'),
  `Translation` = c('ribosome')
)

macrophages[['ribosome']] <- PercentageFeatureSet(macrophages, pattern = "^rpl", assay = 'SCT')

go_df <- do.call(rbind, lapply(names(modules), function(x) {
  data.frame(cluster = x, gene = modules[[x]], stringsAsFactors = FALSE)
}))

p <- GroupHeatmap(macrophages,
  features = go_df$gene, feature_split = go_df$cluster, nlabel = 0, show_column_names = TRUE,
  group.by = 'subpop_macs', show_row_names = TRUE, width=unit(25, "cm"), height=unit(5, "cm"),  flip = TRUE
)

pdf("fig1_H.pdf", width=unit(25, "cm"))
p$plot
dev.off()

