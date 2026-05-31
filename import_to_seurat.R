# import_to_seurat.R
# -------------------
# Build a Seurat object from the files produced by export_anndata.py.
#
# Run export_anndata.py first, then point EXPORT_DIR at its output folder.
#
# Requirements: Matrix, Seurat (v5)
# Install:  install.packages("Matrix"); install.packages("Seurat")

library(Matrix)
library(Seurat)

# -----------------------------------------------------------------------
# CUSTOMIZE: set this to the folder created by export_anndata.py.
# Use a relative path from your R working directory, or an absolute path.
# -----------------------------------------------------------------------
EXPORT_DIR <- "export_for_R"


# --- Load matrices ---
counts_mtx <- readMM(file.path(EXPORT_DIR, "matrix_counts.mtx"))
norm_mtx   <- readMM(file.path(EXPORT_DIR, "matrix_data.mtx"))

# --- Gene names and cell barcodes ---
features <- read.delim(
  file.path(EXPORT_DIR, "features.tsv.gz"),
  header = FALSE, sep = "\t", stringsAsFactors = FALSE
)
barcodes <- read.delim(
  file.path(EXPORT_DIR, "barcodes.tsv.gz"),
  header = FALSE, sep = "\t", stringsAsFactors = FALSE
)

gene_names <- make.unique(features[[2]])   # display symbols (column 2)
cell_ids   <- make.unique(barcodes[[1]])

rownames(counts_mtx) <- gene_names
colnames(counts_mtx) <- cell_ids
rownames(norm_mtx)   <- gene_names
colnames(norm_mtx)   <- cell_ids

# --- Cell metadata ---
meta_path <- file.path(EXPORT_DIR, "obs_metadata.csv")
if (file.exists(meta_path)) {
  meta <- read.csv(meta_path, row.names = 1, stringsAsFactors = FALSE, check.names = TRUE)
  meta <- meta[cell_ids, , drop = FALSE]
} else {
  message("obs_metadata.csv not found. Creating Seurat object without metadata.")
  meta <- data.frame(row.names = cell_ids)
}

# --- Coerce to dgCMatrix (required by Seurat) ---
to_dgc <- function(m) {
  if (inherits(m, "dgCMatrix")) return(m)
  if (is.matrix(m))            return(Matrix(m, sparse = TRUE))
  as(m, "dgCMatrix")
}

counts_mtx <- to_dgc(counts_mtx)
norm_mtx   <- to_dgc(norm_mtx)

# --- Build Seurat object ---
seu <- CreateSeuratObject(counts = counts_mtx, meta.data = meta, assay = "RNA")
seu[["RNA"]] <- SetAssayData(seu[["RNA"]], layer = "data", new.data = norm_mtx)
DefaultAssay(seu) <- "RNA"

message("Seurat object created.")
message("  Cells : ", ncol(seu))
message("  Genes : ", nrow(seu))
message("  Metadata columns: ", paste(colnames(seu@meta.data), collapse = ", "))
