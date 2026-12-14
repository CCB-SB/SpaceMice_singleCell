library(Seurat)

SEURAT_DIR <- snakemake@params$seurat_dir
OUT_FILE   <- snakemake@output[[1]]
TISSUES_FLAT <- snakemake@params$tissues

LABEL_COL      <- snakemake@params$celltype_column
MIN_PCT        <- 0.1
LOGFC_THRESH   <- 0.25
TEST_USE       <- "wilcox"

EXCLUDE_LABELS <- c("to_delete", "Mixed Cluster", "Low Quality",
                    "Endothelial Stromal Doublet", "Low Quality Endothelial cell",
                    "mixed populations", "stressed cells", NA)

tissues <- setNames(as.list(TISSUES_FLAT), TISSUES_FLAT)

run_fam <- function(tissue_label, tissue_dirs) {
  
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
  
  if ("integrated" %in% Assays(seu)) {
    DefaultAssay(seu) <- "RNA"
    seu[["integrated"]] <- NULL
  }
  seu <- UpdateSeuratObject(seu)
  DefaultAssay(seu) <- "RNA"
  
  Idents(seu) <- LABEL_COL
  
  keep <- !Idents(seu) %in% EXCLUDE_LABELS & !is.na(Idents(seu))
  seu  <- subset(seu, cells = colnames(seu)[keep])
  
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

message("\n=== Saving results ===")

combined <- do.call(rbind, all_markers)

combined <- combined[, c("tissue", "cluster", "gene", "avg_log2FC",
                         "pct.1", "pct.2", "p_val", "p_val_adj")]
colnames(combined) <- c("Tissue", "Cell_type", "Gene", "Avg_log2FC",
                        "Pct_expr_in", "Pct_expr_out", "P_value", "P_adj")

write.csv(combined, gzfile(OUT_FILE), row.names = FALSE)

message("Saved: ", OUT_FILE)
message("Total markers: ", nrow(combined))
message("Tissues: ", length(unique(combined$Tissue)))
message("Cell types: ", length(unique(combined$Cell_type)))