# ============================================================
# FindAllMarkers per tissue → combined supplementary table
# ============================================================

library(Seurat)

SEURAT_DIR <- "../../data/data/"
OUT_FILE   <- "Analysis/supplementary_findallmarkers.csv"

# ============================================================
# Settings
# ============================================================
LABEL_COL      <- "CellOntology_Name"
MIN_PCT        <- 0.1
LOGFC_THRESH   <- 0.25
TEST_USE       <- "wilcox"

# Cell types to exclude from marker testing (QC clusters)
EXCLUDE_LABELS <- c("to_delete", "Mixed Cluster", "Low Quality",
                    "Endothelial Stromal Doublet", "Low Quality Endothelial cell",
                    "mixed populations", "stressed cells", NA)

# ============================================================
# Tissue list — bone and skeletal stem cells merged
# ============================================================
tissues <- list(
  Adipose                  = c("BAT", "GAT", "MAT", "SCAT"),
  Blood                    = "Blood",
  Bone_SkeletalStemCells   = c("Bone", "Skeletal_Stem_Cells"),  # merged
  Diaphragm                = "Diaphragm",
  Eye                      = "Eye",
  Heart_Atria              = "Heart_Atria",
  Heart_Ventricles         = "Heart_Ventricles",
  Large_Intestine          = "Large_Intestine",
  Limb_Muscle              = "Limb_Muscle",
  Liver                    = "Liver",
  Lung                     = "Lung",
  Marrow                   = "Marrow",
  Myeloid_Cerebellum       = "Myeloid_Cerebellum",
  Myeloid_Forebrain        = "Myeloid_Forebrain",
  Myeloid_Hippocampus      = "Myeloid_Hippocampus",
  Nonmyeloid_Cerebellum    = "Non-myeloid_Cerebellum",
  Nonmyeloid_Forebrain     = "Non-myeloid_Forebrain",
  Nonmyeloid_Hippocampus   = "Non-myeloid_Hippocampus",
  Pancreas                 = "Pancreas"
)

# ============================================================
# Run FindAllMarkers per tissue
# ============================================================
run_fam <- function(tissue_label, tissue_dirs) {
  
  # Load — merge if multiple dirs
  if (length(tissue_dirs) > 1) {
    objs <- lapply(tissue_dirs, function(d) {
      readRDS(file.path(SEURAT_DIR, d, "AnnotatedObject_cleaned_wAgeGroup.rds"))
    })
    seu <- merge(objs[[1]], objs[-1])
    rm(objs)
  } else {
    seu <- readRDS(file.path(SEURAT_DIR, tissue_dirs,
                             "AnnotatedObject_cleaned_wAgeGroup.rds"))
  }
  
  # Migrate v4 → v5 Assay format
  # Drop integrated assay — not needed for FindAllMarkers and causes v4/v5 conflicts
  if ("integrated" %in% Assays(seu)) {
    DefaultAssay(seu) <- "RNA"
    seu[["integrated"]] <- NULL
  }
  seu <- UpdateSeuratObject(seu)
  DefaultAssay(seu) <- "RNA"
  
  # Set identity
  Idents(seu) <- LABEL_COL
  
  # Remove QC/excluded clusters
  keep <- !Idents(seu) %in% EXCLUDE_LABELS & !is.na(Idents(seu))
  seu  <- subset(seu, cells = colnames(seu)[keep])
  
  # Need at least 2 clusters and 3 cells per cluster
  tab <- table(Idents(seu))
  valid <- names(tab)[tab >= 3]
  if (length(valid) < 2) {
    message("  Skipping ", tissue_label, " — fewer than 2 valid clusters")
    return(NULL)
  }
  seu <- subset(seu, idents = valid)
  
  message("  Running FindAllMarkers for ", tissue_label,
          " (", length(valid), " cell types, ", ncol(seu), " cells)...")
  
  tryCatch({
    markers <- FindAllMarkers(
      seu,
      only.pos        = TRUE,
      min.pct         = MIN_PCT,
      logfc.threshold = LOGFC_THRESH,
      test.use        = TEST_USE,
      verbose         = FALSE
    )
    
    if (nrow(markers) == 0) {
      message("  No markers found for ", tissue_label)
      return(NULL)
    }
    
    markers$tissue <- tissue_label
    markers <- markers[, c("tissue", "cluster", "gene", "avg_log2FC",
                           "pct.1", "pct.2", "p_val", "p_val_adj")]
    markers <- markers[markers$p_val_adj < 0.05, ]
    markers <- markers[order(markers$cluster, -markers$avg_log2FC), ]
    
    message("  Done: ", nrow(markers), " markers")
    return(markers)
    
  }, error = function(e) {
    message("  Failed for ", tissue_label, ": ", e$message)
    return(NULL)
  })
  
  rm(seu); gc()
}

# ============================================================
# Run all tissues
# ============================================================
message("=== Running FindAllMarkers ===")

all_markers <- list()

for (tissue_label in names(tissues)) {
  message("\nTissue: ", tissue_label)
  result <- run_fam(tissue_label, tissues[[tissue_label]])
  if (!is.null(result)) {
    all_markers[[tissue_label]] <- result
  }
  gc()
}

# ============================================================
# Combine and save
# ============================================================
message("\n=== Saving results ===")

combined <- do.call(rbind, all_markers)

# Rename columns
combined <- combined[, c("tissue", "cluster", "gene", "avg_log2FC",
                         "pct.1", "pct.2", "p_val", "p_val_adj")]
colnames(combined) <- c("Tissue", "Cell_type", "Gene", "Avg_log2FC",
                        "Pct_expr_in", "Pct_expr_out", "P_value", "P_adj")

write.csv(combined, OUT_FILE, row.names = FALSE)

message("Saved: ", OUT_FILE)
message("Total markers: ", nrow(combined))
message("Tissues: ", length(unique(combined$Tissue)))
message("Cell types: ", length(unique(combined$Cell_type)))