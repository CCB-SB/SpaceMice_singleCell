# ============================================================
# PrepareServerFiles.R
# Generate updated server files from cleaned RDS objects.
#
# Per tissue (output to OUT_DIR):
#   {Tissue}__AnnotatedObject.h5ad          full h5ad with all metadata + UMAP
#   {Tissue}__de_wilcox_for_CellOntology_Name_FCandP_filtered.csv
#   {Tissue}_metadata.csv                   per-sample metadata
#   highly_variable_genes__{Tissue}.csv
#
# Run from the pipeline root:
#   cd /local/s8frgran/Space_Mice_SingleCell/Revision_Pipeline/Space_Mice_SingleCell
#   .snakemake/conda/6844c33fff0f4033523cdfe11441d5a1_/bin/Rscript PrepareServerFiles.R
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(reticulate)
  library(dplyr)
})

# ── Paths ─────────────────────────────────────────────────────────────────────
RDS_DIR     <- "/local/s8frgran/Space_Mice_SingleCell/Revision_Pipeline/ServerFiles"
RESULTS_DIR <- "Results"   # relative to pipeline root (run script from there)
OUT_DIR     <- "/local/s8frgran/Space_Mice_SingleCell/Revision_Pipeline/ServerFiles_Updated"

# Use the same python that is active in the current conda env
PYTHON_BIN <- Sys.getenv("CONDA_PREFIX")
PYTHON_BIN <- if (nchar(PYTHON_BIN) > 0) file.path(PYTHON_BIN, "bin", "python") else Sys.which("python")

# ── Setup ─────────────────────────────────────────────────────────────────────
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
use_python(PYTHON_BIN, required = TRUE)
anndata <- import("anndata")

# ── Discover tissues ──────────────────────────────────────────────────────────
rds_files    <- sort(list.files(RDS_DIR, pattern = "\\.rds$", full.names = TRUE))
tissue_names <- sub("\\.rds$", "", basename(rds_files))

message("Found ", length(rds_files), " tissues")
message("RDS source:  ", RDS_DIR)
message("Output:      ", OUT_DIR)
message()

# ── Helper: identify sample-level metadata columns ───────────────────────────
sample_level_meta <- function(meta, sample_col) {
  # Columns constant within each sample (not cell-level noise)
  n_samples <- length(unique(meta[[sample_col]]))
  is_sample_level <- sapply(colnames(meta), function(col) {
    n_vals <- tapply(meta[[col]], meta[[sample_col]], function(x) length(unique(x)))
    all(n_vals == 1)
  })
  # Always keep known sample-level columns when present
  core <- c("sample", "orig.ident", "group", "age", "tissue",
            "plate", "pool", "num")
  # Drop known cell-level columns even if they pass the uniqueness test
  drop_pat <- "seurat_clusters|^UMAP|^umap|^PC_|nCount_|nFeature_|percent\\.|
               CellOntology|prediction\\.score|predicted\\.|doublet|S\\.Score|
               G2M\\.Score|Phase"
  keep <- union(names(which(is_sample_level)), intersect(core, colnames(meta)))
  keep <- keep[!grepl(drop_pat, keep, perl = TRUE)]
  unique(meta[, keep, drop = FALSE])
}

# ── Per-tissue loop ───────────────────────────────────────────────────────────
for (i in seq_along(rds_files)) {
  tname <- tissue_names[i]
  rds   <- rds_files[i]
  message("── [", i, "/", length(rds_files), "] ", tname)

  seu <- tryCatch(readRDS(rds), error = function(e) {
    message("  SKIP — could not read RDS: ", e$message); NULL })
  if (is.null(seu)) next
  DefaultAssay(seu) <- "RNA"

  # ── 1. h5ad: full meta.data + UMAP + log-normalised expression ────────────
  out_h5ad <- file.path(OUT_DIR, paste0(tname, "__AnnotatedObject.h5ad"))
  if (!file.exists(out_h5ad)) {
    tryCatch({
      norm_data  <- GetAssayData(seu, layer = "data")
      gene_names <- rownames(norm_data)
      cell_names <- colnames(norm_data)

      ad <- anndata$AnnData(
        X   = t(as.matrix(norm_data)),
        obs = seu@meta.data,
        var = data.frame(row.names = gene_names)
      )
      if ("umap" %in% names(seu@reductions))
        ad$obsm[["X_umap"]] <- unname(seu@reductions[["umap"]]@cell.embeddings)

      ad$write_h5ad(out_h5ad)
      message("  h5ad : ", length(cell_names), " cells × ",
              length(gene_names), " genes → ", basename(out_h5ad))
      rm(norm_data, ad)
    }, error = function(e) message("  ERROR h5ad: ", e$message))
  } else {
    message("  h5ad : exists, skipping")
  }

  # ── 2. DEG CSV (Wilcoxon) — remap comparison labels, drop raw columns ────
  deg_src <- file.path(RESULTS_DIR, tname, "DEGs",
                       "de_wilcox_for_CellOntology_Name_FCandP_filtered.csv")
  out_deg <- file.path(OUT_DIR,
                       paste0(tname, "__de_wilcox_for_CellOntology_Name_FCandP_filtered.csv"))
  if (file.exists(deg_src)) {
    tryCatch({
      degs <- read.csv(deg_src, check.names = FALSE)
      degs[["Unnamed: 0"]] <- NULL

      # Remap contrast and subset_group to human-readable labels
      degs$contrast     <- dplyr::recode(as.character(degs$contrast),
                                         "group_4vsgroup_9" = "Age3vsAge8")
      degs$subset_group <- dplyr::recode(as.character(degs$subset_group),
                                         "4" = "3", "9" = "8")

      # Map contrast + subset_group → paper comparison names
      degs$comparison <- mapply(function(ct, sg) {
        sg <- as.character(sg)
        if (is.na(sg) || sg %in% c("NA", "")) return("SP_All")
        if (grepl("HCvsLAR",         ct, fixed = TRUE) && sg == "3")   return("SPY")
        if (grepl("HCvsLAR",         ct, fixed = TRUE) && sg == "8")   return("SPO")
        if (ct == "Age3vsAge8" && sg == "HC")  return("AGE")
        if (ct == "Age3vsAge8" && sg == "LAR") return("AGS")
        return(NA_character_)
      }, degs$contrast, degs$subset_group)

      # Derive age_group from subset_group
      degs$age_group <- mapply(function(ct, sg) {
        sg <- as.character(sg)
        if (is.na(sg) || sg %in% c("NA", "")) return("all")
        if (grepl("HCvsLAR", ct, fixed = TRUE) && sg == "3") return("young")
        if (grepl("HCvsLAR", ct, fixed = TRUE) && sg == "8") return("mature")
        return(NA_character_)   # AGE/AGS compare the two age groups — not applicable
      }, degs$contrast, degs$subset_group)

      keep <- intersect(c("gene", "celltype", "contrast", "subset_group",
                          "comparison", "age_group",
                          "avg_log2FC", "p_val_adj", "pct.1", "pct.2", "category"),
                        colnames(degs))
      write.csv(degs[, keep], out_deg, row.names = FALSE)
      message("  DEGs : ", nrow(degs), " rows, comparison labels remapped")
    }, error = function(e) message("  ERROR DEGs: ", e$message))
  } else {
    message("  DEGs : NOT FOUND — ", deg_src)
  }

  # ── 3. Per-sample metadata CSV ────────────────────────────────────────────
  out_meta <- file.path(OUT_DIR, paste0(tname, "_metadata.csv"))
  tryCatch({
    meta <- seu@meta.data
    candidates <- c("sample", "orig.ident", "SampleID", "Sample",
                    "sample_id", "sampleID", "SampleName")
    sample_col <- Filter(function(c) c %in% colnames(meta), candidates)[1]
    if (!is.na(sample_col)) {
      smeta <- sample_level_meta(meta, sample_col)
      smeta <- smeta[order(smeta[[sample_col]]), ]
      write.csv(smeta, out_meta, row.names = FALSE)
      message("  meta : ", nrow(smeta), " samples × ", ncol(smeta), " cols")
    } else {
      message("  meta : no sample column found. Available columns: ",
              paste(colnames(meta), collapse = ", "))
    }
  }, error = function(e) message("  ERROR meta: ", e$message))

  # ── 4. Highly variable genes CSV ─────────────────────────────────────────
  out_hvg <- file.path(OUT_DIR, paste0("highly_variable_genes__", tname, ".csv"))
  tryCatch({
    # Try each method in turn; fall back to raw feature metadata slot
    hvg_df <- tryCatch(HVFInfo(seu, method = "vst"),
               error = function(e) tryCatch(HVFInfo(seu, method = "disp"),
               error = function(e) tryCatch(HVFInfo(seu, method = "mvp"),
               error = function(e) {
                 # Seurat v4: @meta.features; Seurat v5: @meta.data on the assay
                 feat <- tryCatch(seu@assays[["RNA"]]@meta.features,
                          error = function(e) seu@assays[["RNA"]]@meta.data)
                 if (is.null(feat) || nrow(feat) == 0) stop("no feature metadata")
                 feat
               })))
    # If HVFInfo came back with no variance stats, recompute from counts
    has_stats <- any(c("variance.standardized", "dispersion.scaled",
                       "variance", "dispersion") %in% colnames(hvg_df))
    if (!has_stats || length(VariableFeatures(seu)) == 0) {
      message("  HVG  : running FindVariableFeatures (not stored in object)...")
      seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000,
                                  verbose = FALSE)
      hvg_df <- HVFInfo(seu, method = "vst")
    }
    hvg_df$gene <- rownames(hvg_df)
    vs_col <- Filter(function(c) c %in% colnames(hvg_df),
                     c("variance.standardized", "dispersion.scaled",
                       "variance", "dispersion"))[1]
    vf  <- VariableFeatures(seu)
    n_hv <- length(vf)
    hvg_df$highly_variable <- rownames(hvg_df) %in% vf
    hvg_df$highly_variable_rank <- NA_integer_
    if (!is.na(vs_col) && n_hv > 0)
      hvg_df$highly_variable_rank[hvg_df$highly_variable] <-
        rank(-hvg_df[[vs_col]][hvg_df$highly_variable])
    write.csv(hvg_df, out_hvg)
    message("  HVG  : ", n_hv, " variable features written")
  }, error = function(e) message("  ERROR HVG: ", e$message))

  rm(seu); invisible(gc(verbose = FALSE))
  message()
}

message("Done. Output in: ", OUT_DIR)
