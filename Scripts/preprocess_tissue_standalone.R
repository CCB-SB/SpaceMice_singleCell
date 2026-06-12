#!/usr/bin/env Rscript
##############################################################################
## preprocess_tissue_standalone.R
##
## Standalone preprocessing script for one tissue.
## Run on the server that has the CellRanger outputs.
##
## Usage:
##   Rscript preprocess_tissue_standalone.R \
##     --info         /path/to/all_sample_information.csv \
##     --out_dir      /path/to/Results               \
##     [--tissue      BAT]      # optional: process only one tissue \
##     [--out_rds_dir /path/to/data]  # optional: also save Seurat RDS \
##     [--min_feat    200]   \
##     [--max_feat    2500]  \
##     [--max_mt      5]     \
##     [--min_cells   50]    \
##     [--max_cont    0.10]
##
## sample_information.csv required columns:
##   sample   – e.g. BAT-HC_2_3-Mouse_1-Pool_1  (tissue extracted from prefix)
##   paths    – path to the CellRanger *outs/* directory for that sample
## Tissue is extracted automatically as the part before the first '-'.
## Any additional columns (group, age, ...) are optional.
##
## Outputs per tissue:
##   {out_dir}/{Tissue}/Preprocessing/sample_qc_stats.csv  ← copy this back
##
## Outputs:
##   sample_qc_stats.csv  – lightweight CSV to copy to the pipeline server
##   Preprocessed.rds     – list of filtered Seurat objects (optional, large)
##############################################################################

suppressPackageStartupMessages({
  library(Seurat)
  library(SoupX)
  library(DoubletFinder)
  library(Matrix)
  library(stringr)
})

# ── Parse arguments — works both standalone (Rscript --args) and via Snakemake
if (exists("snakemake")) {
  info_file   <- snakemake@params$info
  out_dir     <- snakemake@params$out_dir
  tissue_filter <- snakemake@params$tissue   # may be NULL = all tissues
  out_rds_dir <- if (!is.null(snakemake@params$out_rds_dir)) snakemake@params$out_rds_dir else NULL
  p           <- snakemake@params
  MIN_FEATURES  <- if (!is.null(p$min_feat))  as.integer(p$min_feat)  else 200L
  MAX_FEATURES  <- if (!is.null(p$max_feat))  as.integer(p$max_feat)  else 2500L
  MAX_MT_PCT    <- if (!is.null(p$max_mt))    as.numeric(p$max_mt)    else 10
  MIN_CELLS     <- if (!is.null(p$min_cells)) as.integer(p$min_cells) else 50L
  MAX_CONT_FRAC <- if (!is.null(p$max_cont))  as.numeric(p$max_cont)  else 0.10
} else {
  args <- commandArgs(trailingOnly = TRUE)
  get_arg <- function(flag, default = NULL) {
    idx <- which(args == flag)
    if (length(idx) == 0) return(default)
    if (idx == length(args)) stop(flag, " requires a value")
    args[idx + 1]
  }
  info_file     <- get_arg("--info")
  out_dir       <- get_arg("--out_dir")
  tissue_filter <- get_arg("--tissue")       # optional — process only one tissue
  out_rds_dir   <- get_arg("--out_rds_dir")  # optional
  if (is.null(info_file) || is.null(out_dir))
    stop("Usage: Rscript preprocess_tissue_standalone.R ",
         "--info <csv> --out_dir <dir> [--tissue <name>] [--out_rds_dir <dir>] ",
         "[--min_feat 200] [--max_feat 2500] [--max_mt 5] ",
         "[--min_cells 50] [--max_cont 0.10]")
  MIN_FEATURES  <- as.integer(get_arg("--min_feat",  200))
  MAX_FEATURES  <- as.integer(get_arg("--max_feat",  2500))
  MAX_MT_PCT    <- as.numeric(get_arg("--max_mt",    10))
  MIN_CELLS     <- as.integer(get_arg("--min_cells", 50))
  MAX_CONT_FRAC <- as.numeric(get_arg("--max_cont",  0.10))
}

sample_info <- read.csv(info_file, stringsAsFactors = FALSE)
stopifnot(all(c("sample","paths") %in% colnames(sample_info)))

# Extract tissue from sample name — split on -HC or -LAR to handle names like
# "Non-myeloid_Hippocampus-LAR_1_1-Mouse_1-Pool_3" → "Non-myeloid_Hippocampus"
sample_info$tissue <- sub("-(HC|LAR)_.*", "", sample_info$sample)

# Optionally restrict to one tissue
if (!is.null(tissue_filter) && nchar(tissue_filter) > 0) {
  sample_info <- sample_info[sample_info$tissue == tissue_filter, ]
  if (nrow(sample_info) == 0)
    stop("No samples found for tissue: ", tissue_filter)
}

tissues <- unique(sample_info$tissue)
cat(sprintf("Tissues to process: %s\n", paste(tissues, collapse = ", ")))
cat(sprintf("QC thresholds: features %d–%d, MT < %.0f%%, min cells %d, max contamination %.0f%%\n",
            MIN_FEATURES, MAX_FEATURES, MAX_MT_PCT, MIN_CELLS, MAX_CONT_FRAC * 100))

# ── Tissue-specific SoupX marker genes ────────────────────────────────────────
# tissue variable is set per-iteration in the loop below
soupx_markers <- list(
  Myeloid_Forebrain    = list(genes = c("Cd74","Jaml","Mgl2"),
                               use_clusters = FALSE),
  Skin                 = list(genes = c("Cd4","Cd3d","Cd3e","Cd8a"),
                               use_clusters = TRUE),
  Skeletal_Stem_Cells  = list(genes = c("Igha","Ighg1","Ighg2b","Ighg3",
                                         "Ighd","Ighe","Ighm",
                                         "Iglc1","Iglc2","Iglc3",
                                         "Iglc4","Igkc"),
                               use_clusters = FALSE)
)
# ── Helper: run SoupX on one sample ──────────────────────────────────────────
run_soupx <- function(filt_mat, raw_mat, sample_name) {
  sc <- SoupChannel(raw_mat, filt_mat)

  cluster_cells <- function(mat) {
    suppressWarnings({
      tmp <- CreateSeuratObject(mat)
      tmp <- NormalizeData(tmp, verbose = FALSE)
      tmp <- FindVariableFeatures(tmp, verbose = FALSE)
      tmp <- ScaleData(tmp, verbose = FALSE)
      tmp <- RunPCA(tmp, verbose = FALSE)
      tmp <- FindNeighbors(tmp, verbose = FALSE)
      tmp <- FindClusters(tmp, resolution = 0.5, verbose = FALSE)
      tmp
    })
  }

  if (is.null(tissue_markers)) {
    tmp <- cluster_cells(filt_mat)
    sc  <- setClusters(sc, setNames(Idents(tmp), colnames(tmp)))
    sc  <- tryCatch(
      autoEstCont(sc, tfidfMin = 0.5, verbose = FALSE),
      error = function(e) {
        message(sample_name, ": autoEstCont failed — using forceAccept=TRUE")
        autoEstCont(sc, tfidfMin = 0.5, forceAccept = TRUE, verbose = FALSE)
      }
    )
  } else {
    if (tissue_markers$use_clusters) {
      tmp <- cluster_cells(filt_mat)
      sc  <- setClusters(sc, setNames(Idents(tmp), colnames(tmp)))
    }
    use_to_est <- tryCatch(
      estimateNonExpressingCells(
        sc,
        nonExpressedGeneList = list(MARKERS = tissue_markers$genes),
        clusters = tissue_markers$use_clusters
      ),
      error = function(e) NULL
    )
    sc <- if (!is.null(use_to_est)) {
      calculateContaminationFraction(
        sc,
        list(MARKERS = tissue_markers$genes),
        useToEst = use_to_est
      )
    } else {
      message(sample_name, ": marker-based SoupX failed — falling back to autoEstCont")
      autoEstCont(sc, tfidfMin = 0.5, forceAccept = TRUE, verbose = FALSE)
    }
  }

  cont_frac  <- tryCatch(sc$metaData$rho[1], error = function(e) NA_real_)
  adj_counts <- tryCatch({
    adj <- suppressWarnings(adjustCounts(sc, verbose = FALSE))
    # Force to dgCMatrix — adjustCounts may return dgTMatrix (triplet format)
    # which causes CreateSeuratObject to fail with "No cells found"
    if (!inherits(adj, "dgCMatrix")) adj <- as(adj, "dgCMatrix")
    adj
  }, error = function(e) {
    message(sample_name, ": adjustCounts failed (", conditionMessage(e),
            ") — using original counts with 0% contamination assumption")
    as(filt_mat, "dgCMatrix")
  })
  list(counts = adj_counts, contamination_frac = cont_frac)
}

# ── Helper: run DoubletFinder on one Seurat object ────────────────────────────
run_doubletfinder <- function(seur) {
  suppressWarnings({
    seur <- NormalizeData(seur, verbose = FALSE)
    seur <- FindVariableFeatures(seur, verbose = FALSE)
    seur <- ScaleData(seur, verbose = FALSE)
    seur <- RunPCA(seur, verbose = FALSE)
    seur <- RunUMAP(seur, dims = 1:30, verbose = FALSE)
    seur <- FindNeighbors(seur, verbose = FALSE)
    seur <- FindClusters(seur, resolution = 0.5, verbose = FALSE)
  })
  sweep_res   <- paramSweep_v3(seur, PCs = 1:30, sct = FALSE)
  sweep_stats <- summarizeSweep(sweep_res, GT = FALSE)
  best_idx    <- which.max(sweep_stats$BCmetric)
  pK <- if (length(best_idx) > 0 && !is.na(sweep_stats$BCmetric[best_idx]))
    as.numeric(as.character(sweep_stats$pK[best_idx]))
  else {
    message("  pK selection failed — using default pK = 0.09")
    0.09
  }
  nExp <- round(0.075 * ncol(seur))   # ~7.5% expected doublet rate
  doubletFinder_v3(seur, PCs = 1:30, pN = 0.25, pK = pK,
                   nExp = nExp, reuse.pANN = FALSE, sct = FALSE)
}

# ── Process each tissue → each sample ────────────────────────────────────────
for (tissue in tissues) {
  cat(sprintf("\n══ Tissue: %s ══\n", tissue))
  tissue_markers <- soupx_markers[[tissue]]   # NULL → automatic

  tis_info    <- sample_info[sample_info$tissue == tissue, ]
  stats_list  <- list()
  seurat_list <- list()
  qc_df_list  <- list()   # per-cell QC metrics before filtering

  out_stats   <- file.path(out_dir, tissue, "Preprocessing", "sample_qc_stats.csv")
  dir.create(dirname(out_stats), recursive = TRUE, showWarnings = FALSE)
  out_rds     <- if (!is.null(out_rds_dir))
                   file.path(out_rds_dir, tissue, "Preprocessed.rds") else NULL
  if (!is.null(out_rds))
    dir.create(dirname(out_rds), recursive = TRUE, showWarnings = FALSE)

for (i in seq_len(nrow(tis_info))) {
  sname    <- tis_info$sample[i]
  cr_path  <- tis_info$paths[i]
  # Auto-detect: try with outs/ subdir first, then directly under cr_path
  filt_dir <- file.path(cr_path, "outs", "filtered_feature_bc_matrix")
  raw_dir  <- file.path(cr_path, "outs", "raw_feature_bc_matrix")
  if (!dir.exists(filt_dir)) {
    filt_dir <- file.path(cr_path, "filtered_feature_bc_matrix")
    raw_dir  <- file.path(cr_path, "raw_feature_bc_matrix")
  }

  cat(sprintf("\n[%d/%d] %s\n", i, nrow(sample_info), sname))

  if (!dir.exists(filt_dir) || !dir.exists(raw_dir)) {
    message("  SKIP — not found:")
    message("    filtered: ", filt_dir, "  exists=", dir.exists(filt_dir))
    message("    raw:      ", raw_dir,  "  exists=", dir.exists(raw_dir))
    next
  }

  filt_mat <- Read10X(filt_dir)
  raw_mat  <- Read10X(raw_dir)

  # SoupX
  sx <- tryCatch(
    run_soupx(filt_mat, raw_mat, sname),
    error = function(e) {
      message(sprintf("  SoupX failed: %s — skipping sample", conditionMessage(e)))
      NULL
    }
  )
  if (is.null(sx)) {
    stats_list[[sname]] <- data.frame(
      sample = sname, tissue = tissue, contamination_pct = NA,
      excluded = TRUE, exclusion_reason = "SoupX error",
      n_cells_before_qc = NA, n_cells_final = NA,
      doublet_rate_pct = NA, median_nCount = NA,
      median_nFeature = NA, median_pct_mt = NA
    )
    next
  }
  cont_frac <- sx$contamination_frac
  cat(sprintf("  SoupX contamination: %.1f%%\n", cont_frac * 100))

  if (!is.na(cont_frac) && cont_frac > MAX_CONT_FRAC) {
    message(sprintf("  EXCLUDED: contamination %.1f%% > %.0f%%",
                    cont_frac * 100, MAX_CONT_FRAC * 100))
    stats_list[[sname]] <- data.frame(
      sample = sname, tissue = tissue,
      contamination_pct = round(cont_frac * 100, 2),
      excluded = TRUE, exclusion_reason = "contamination > 10%",
      n_cells_before_qc = ncol(filt_mat), n_cells_final = NA,
      doublet_rate_pct = NA, median_nCount = NA,
      median_nFeature = NA, median_pct_mt = NA
    )
    next
  }

  # Seurat + QC metrics
  if (ncol(sx$counts) == 0) {
    message("  SKIP: count matrix has 0 cells after SoupX correction")
    stats_list[[sname]] <- data.frame(
      sample = sname, tissue = tissue, contamination_pct = round(cont_frac * 100, 2),
      excluded = TRUE, exclusion_reason = "empty matrix after SoupX",
      n_cells_before_qc = 0, n_cells_final = NA,
      doublet_rate_pct = NA, median_nCount = NA, median_nFeature = NA, median_pct_mt = NA
    )
    next
  }
  seur <- CreateSeuratObject(sx$counts, project = sname, min.cells = 0, min.features = 0)
  seur$soupx_contamination_frac <- cont_frac
  seur[["percent.mt"]] <- PercentageFeatureSet(seur, pattern = "^mt-")

  # Add sample metadata
  for (col in setdiff(colnames(tis_info), c("sample","paths","tissue"))) {
    seur[[col]] <- tis_info[[col]][i]
  }

  # Collect per-cell QC metrics BEFORE filtering (for the QC violin plot)
  qc_df_list[[sname]] <- data.frame(
    sample     = sname,
    nCount     = seur$nCount_RNA,
    nFeature   = seur$nFeature_RNA,
    percent_mt = seur$percent.mt,
    stringsAsFactors = FALSE
  )

  n_before <- ncol(seur)
  seur <- subset(seur,
                 subset = nFeature_RNA >= MIN_FEATURES &
                          nFeature_RNA <= MAX_FEATURES &
                          percent.mt   <  MAX_MT_PCT)
  n_after_qc <- ncol(seur)
  cat(sprintf("  QC: %d → %d cells\n", n_before, n_after_qc))

  if (n_after_qc < MIN_CELLS) {
    message(sprintf("  EXCLUDED: only %d cells after QC", n_after_qc))
    stats_list[[sname]] <- data.frame(
      sample = sname, tissue = tissue,
      contamination_pct = round(cont_frac * 100, 2),
      excluded = TRUE, exclusion_reason = "< 50 cells after QC",
      n_cells_before_qc = n_before, n_cells_final = n_after_qc,
      doublet_rate_pct = NA, median_nCount = NA,
      median_nFeature = NA, median_pct_mt = NA
    )
    next
  }

  # DoubletFinder
  doublet_rate <- NA_real_
  tryCatch({
    seur <- run_doubletfinder(seur)
    df_col <- grep("DF\\.classifications", colnames(seur@meta.data), value = TRUE)[1]
    doublet_rate <- mean(seur@meta.data[[df_col]] == "Doublet", na.rm = TRUE) * 100
    cat(sprintf("  DoubletFinder: %.1f%% doublets\n", doublet_rate))
    seur <- subset(seur, cells = Cells(seur)[seur@meta.data[[df_col]] == "Singlet"])
  }, error = function(e) {
    message("  DoubletFinder failed: ", conditionMessage(e), " — keeping all cells")
  })

  n_final <- ncol(seur)
  cat(sprintf("  Final: %d cells\n", n_final))

  stats_list[[sname]] <- data.frame(
    sample            = sname,
    tissue            = tissue,
    contamination_pct = round(cont_frac * 100, 2),
    excluded          = FALSE,
    exclusion_reason  = "",
    n_cells_before_qc = n_before,
    n_cells_final     = n_final,
    doublet_rate_pct  = round(doublet_rate, 2),
    median_nCount     = round(median(seur$nCount_RNA)),
    median_nFeature   = round(median(seur$nFeature_RNA)),
    median_pct_mt     = round(median(seur$percent.mt), 2)
  )
  seurat_list[[sname]] <- seur
}

  # ── Save per-cell QC metrics (pre-filter) ────────────────────────────────────
  if (length(qc_df_list) > 0) {
    qc_df     <- do.call(rbind, qc_df_list)
    qc_df$tissue          <- tissue
    qc_df$min_feat_thresh <- MIN_FEATURES
    qc_df$max_feat_thresh <- MAX_FEATURES
    qc_df$max_mt_thresh   <- MAX_MT_PCT
    out_qc_cells <- file.path(out_dir, tissue, "Preprocessing", "QC_per_cell.csv.gz")
    write.csv(qc_df, gzfile(out_qc_cells), row.names = FALSE)
    cat(sprintf("  Per-cell QC metrics written to: %s\n", out_qc_cells))
  }

  # ── Write per-tissue outputs ────────────────────────────────────────────────
  stats_df <- do.call(rbind, stats_list)
  write.csv(stats_df, out_stats, row.names = FALSE)
  cat(sprintf("\n  Stats written to: %s\n", out_stats))

  if (!is.null(out_rds) && length(seurat_list) > 0) {
    saveRDS(seurat_list, out_rds)
    cat(sprintf("  RDS written to: %s\n", out_rds))
  }
} # end tissue loop

cat("\nDone.\n")
