# Combine our mpeg1.1+ scRNA-seq dataset with the published whole-heart zebrafish atlas
# (Hu et al. 2022, GSE159032: unopened, 3 dpi and 7 dpi samples) and run SCTransform v2.
#
# External inputs required:
# - Hu et al. 2022 raw loom files (GSE159032): https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE159032
# - Lawson v4.3.2 gene info table (v4_3_2geneinfo.xlsx): https://umms.dolphinnext.com/pub/umw_biocore/dnext_data/genome_data_other/cellranger/zebrafish/GRCz11_v4.3.2/V4.3.2.validated.gtf
# - integrated_annotated.rds from 01_scRNAseq.r

library(Seurat)
library(SeuratDisk)
library(readxl)
library(sctransform)

# Load cell annotations from Hu et al. 2022 and reformat barcodes to match loom files
data_url <- "https://raw.githubusercontent.com/Bastiaanspanjaard/Heart_regeneration/refs/heads/master/Data/cell.id.table.csv"
cell_table <- read.csv(data_url, stringsAsFactors = FALSE)

reformat_id <- function(x) {
  idx <- regexpr("_", x, fixed = TRUE)
  if (idx == -1L) return(x)
  paste0(substr(x, 1, idx - 1L),
         "_v3Dr11:",
         substr(x, idx + 1L, nchar(x)),
         "x")
}
cell_table[, 1] <- vapply(cell_table[, 1], reformat_id, character(1))
rownames(cell_table) <- cell_table[, 1]

# Read a single Hu et al. loom file, attach cell type labels, and index by Ensembl Accession
process_ref_data <- function(path, cell_table) {
  sample_name <- tools::file_path_sans_ext(basename(path))
  message("Processing: ", sample_name)

  lfile <- Connect(filename = path, mode = "r")
  seu   <- as.Seurat(lfile)
  lfile$close_all()

  common_cells <- intersect(Cells(seu), rownames(cell_table))
  if (length(common_cells) == 0L) {
    warning("No matching cells for ", sample_name, " - returning NULL.")
    return(NULL)
  }
  seu <- subset(seu, cells = common_cells)

  seu$celltypes <- cell_table[Cells(seu), "celltypes"]
  seu$sample    <- sample_name

  feat_meta <- seu[["RNA"]][[]]
  if (!"Accession" %in% colnames(feat_meta)) {
    warning("'Accession' not found in feature metadata for ", sample_name)
    return(seu)
  }
  feat_meta$SYMBOL <- rownames(feat_meta)
  new_ids <- feat_meta$Accession

  keep <- !is.na(new_ids) & nzchar(new_ids)
  new_ids[keep] <- make.unique(new_ids[keep])

  counts <- GetAssayData(seu, assay = "RNA", slot = "counts")[keep, , drop = FALSE]
  rownames(counts) <- new_ids[keep]

  new_assay <- CreateAssayObject(counts = counts)
  feat_meta <- feat_meta[keep, , drop = FALSE]
  rownames(feat_meta) <- new_ids[keep]
  new_assay@meta.features <- feat_meta

  CreateSeuratObject(counts = new_assay, meta.data = seu@meta.data)
}

process_directory <- function(directory, cell_table) {
  loom_files <- list.files(directory, pattern = "\\.loom$", full.names = TRUE)
  if (length(loom_files) == 0L) stop("No .loom files in: ", directory)

  stems <- tools::file_path_sans_ext(basename(loom_files))
  out   <- setNames(lapply(loom_files, process_ref_data, cell_table = cell_table), stems)
  out[!vapply(out, is.null, logical(1))]
}

# Process all reference loom files (unopened, 3 dpi, 7 dpi from GSE159032)
ref_dir <- "GSE159032_RAW_loom_3_7_dpi/"
processed_data <- process_directory(ref_dir, cell_table)

common_feat        <- Reduce(intersect, lapply(processed_data, rownames))
processed_data_sub <- lapply(processed_data, function(s) s[common_feat, ])
adata <- merge(processed_data_sub[[1]], y = processed_data_sub[-1])

sample_map_ref <- c(
  "GSM4817933_Hr1_v3Dr11"           = "cryoinjury_7dpi",
  "GSM4817934_Hr2_v3Dr11"           = "cryoinjury_7dpi",
  "GSM4817935_Hr2_morecells_v3Dr11" = "cryoinjury_7dpi",
  "GSM4817942_Hr9_v3Dr11"           = "cryoinjury_7dpi",
  "GSM4817943_Hr10_v3Dr11"          = "cryoinjury_3dpi",
  "GSM4817944_Hr12_v3Dr11"          = "cryoinjury_3dpi",
  "GSM4817945_Hr13_v3Dr11"          = "cryoinjury_7dpi",
  "GSM4817946_Hr14_v3Dr11"          = "cryoinjury_7dpi",
  "GSM4817928_H5_v3Dr11"            = "unopened_ref",
  "GSM4817929_H6_v3Dr11"            = "unopened_ref",
  "GSM4817930_H7_v3Dr11"            = "unopened_ref",
  "cryoinjury"                      = "cryoinjury_5dpi_mpeg",
  "sham"                            = "sham_5dpi_mpeg",
  "unopened"                        = "unopened_mpeg"
)
adata$cond <- unname(sample_map_ref[as.character(adata$sample)])

# Load mpeg1.1+ dataset from 01_scRNAseq.r
integrated <- readRDS("integrated_annotated.rds")
integrated$sample <- paste0("mpeg1.1_", integrated$condition)
integrated$cond   <- integrated$condition

# Map Hu et al. Ensembl IDs to Lawson v4.3.2 gene symbols to match our dataset
# Download v4_3_2geneinfo.xlsx from: <LINK_TO_LAWSON_V4_3_2_GENEINFO>
ensembl_symbol <- as.data.frame(read_excel("v4_3_2geneinfo.xlsx"))
ensembl_symbol$Ens99geneIDversion <- sub("\\..*$", "", ensembl_symbol$Ens99geneIDversion)
ensembl_symbol <- ensembl_symbol[ensembl_symbol$Ens99geneIDversion %in% rownames(adata), ]
ensembl_symbol <- ensembl_symbol[!duplicated(ensembl_symbol$Ens99geneIDversion), ]
rownames(ensembl_symbol) <- ensembl_symbol$Ens99geneIDversion

adata[["RNA"]][["gene_symbol"]] <- ensembl_symbol[rownames(adata), "LLgeneSymbol (V4.3.2.gtf)"]

gene_symbols <- adata[["RNA"]][[]]$gene_symbol
keep         <- !is.na(gene_symbols)
message("Dropping ", sum(!keep), " of ", length(keep), " features without a symbol.")
adata <- subset(adata, features = rownames(adata)[keep])

counts    <- GetAssayData(adata, assay = "RNA", slot = "counts")
new_names <- make.unique(adata[["RNA"]][[]]$gene_symbol)

feat_meta            <- adata[["RNA"]][[]]
feat_meta$ensembl_id <- rownames(feat_meta)
rownames(feat_meta)  <- new_names
rownames(counts)     <- new_names

adata_sym <- CreateSeuratObject(counts = counts, meta.data = adata@meta.data)
adata_sym[["RNA"]]@meta.features <- feat_meta
adata <- adata_sym
rm(adata_sym)

# Merge reference atlas and mpeg1.1+ dataset on shared genes
DefaultAssay(integrated) <- "RNA"
integrated <- DietSeurat(integrated, assays = "RNA")
common_feat <- intersect(rownames(adata), rownames(integrated))
message("Common features: ", length(common_feat),
        " | adata: ", nrow(adata),
        " | integrated: ", nrow(integrated))

combined <- merge(
  x = adata[common_feat, ],
  y = integrated[common_feat, ],
  add.cell.ids = c("atlas", "mpeg"),
  project      = "homeostatic_regenerating"
)

rm(counts, integrated, processed_data, processed_data_sub, adata)
saveRDS(combined, "combined_raw_atlas_mpeg.rds")

# Run SCTransform v2 per sample and merge
combined_list <- SplitObject(combined, split.by = "sample")
combined_list <- lapply(combined_list, function(seu) {
  SCTransform(seu, vst.flavor = "v2", verbose = FALSE)
})

combined <- merge(combined_list[[1]], y = combined_list[-1])
saveRDS(combined, "combined_sct_atlas_mpeg.rds")
