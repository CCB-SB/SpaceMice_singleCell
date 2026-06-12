# ============================================================
# Export Seurat objects to h5ad for CellTypist TM prediction
# Run this first, then run train_celltypist_tabula_muris.py
# ============================================================

library(Seurat)
library(reticulate)

SEURAT_DIR          <- "/local/s8frgran/Space_Mice_SingleCell/data/data/"
EXPERT_LABEL_COLUMN <- "CellOntology_Name"
QUERY_DIR           <- "query_h5ad/"
PYTHON_BIN          <- "/home/s8frgran/miniconda3/envs/celltypist_env/bin/python"

dir.create(QUERY_DIR, showWarnings = FALSE)
use_python(PYTHON_BIN, required = TRUE)
anndata <- import("anndata")

# Tissues that have a TM model (skip Eye — not in TM)
TISSUES_TO_EXPORT <- c(
  "BAT", "GAT", "MAT", "SCAT",
  "Heart_Atria", "Heart_Ventricles",
  "Lung", "Liver",
  "Marrow", "Blood", "Bone", "Skeletal_Stem_Cells",
  "Large_Intestine", "Pancreas",
  "Diaphragm", "Limb_Muscle",
  "Myeloid_Forebrain", "Myeloid_Hippocampus", "Myeloid_Cerebellum",
  "Non-myeloid_Forebrain", "Non-myeloid_Hippocampus", "Non-myeloid_Cerebellum"
)

tissue_dirs  <- list.dirs(SEURAT_DIR, full.names = TRUE, recursive = FALSE)
tissue_names <- basename(tissue_dirs)
rds_files    <- file.path(tissue_dirs, "AnnotatedObject_cleaned_wAgeGroup.rds")

# Filter to exportable tissues with existing files
mask <- tissue_names %in% TISSUES_TO_EXPORT & file.exists(rds_files)
tissue_names <- tissue_names[mask]
rds_files    <- rds_files[mask]

message("Exporting ", length(rds_files), " tissues to h5ad...")

for (i in seq_along(rds_files)) {
  tname   <- tissue_names[i]
  outfile <- file.path(QUERY_DIR, paste0(tname, ".h5ad"))
  
  if (file.exists(outfile)) {
    message("  Skipping (exists): ", tname)
    next
  }
  
  message("  Exporting ", tname, "...")
  tryCatch({
    seu <- readRDS(rds_files[i])
    DefaultAssay(seu) <- "RNA"
    
    # Use log-normalized data layer (already LogNormalize scaled to 10k)
    norm_data <- GetAssayData(seu, layer = "data")
    
    # Gene symbols: already mouse, TM is also mouse — no conversion needed!
    gene_names <- rownames(norm_data)
    cell_names <- colnames(norm_data)
    
    # Build obs data frame with expert label
    obs_df <- data.frame(
      row.names         = cell_names,
      CellOntology_Name = seu@meta.data[[EXPERT_LABEL_COLUMN]]
    )
    
    ad <- anndata$AnnData(
      X   = t(as.matrix(norm_data)),
      obs = obs_df,
      var = data.frame(row.names = gene_names)
    )
    ad$write_h5ad(outfile)
    message("    Saved: ", outfile,
            " (", ncol(norm_data), " cells, ", nrow(norm_data), " genes)")
    
    rm(seu, norm_data, ad)
    gc()
    
  }, error = function(e) {
    message("    Failed for ", tname, ": ", e$message)
  })
}

message("\nDone! h5ad files written to: ", normalizePath(QUERY_DIR))
message("Now run: python train_celltypist_tabula_muris.py")