#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(SoupX)
  library(DoubletFinder)
  library(Matrix)
  library(stringr)
})

if (exists("snakemake")) {
  info_file     <- snakemake@params$info
  out_dir       <- snakemake@params$out_dir
  qc_stats_dir  <- if (!is.null(snakemake@params$qc_stats_dir)) snakemake@params$qc_stats_dir else NULL
  tissue_filter <- snakemake@params$tissue
  out_rds_dir   <- if (!is.null(snakemake@params$out_rds_dir)) snakemake@params$out_rds_dir else NULL
  check_paths   <- isTRUE(snakemake@params$check_paths)
  soupx_auto    <- isTRUE(snakemake@params$soupx_auto)
  expect_file   <- if (!is.null(snakemake@params$expect_retained)) snakemake@params$expect_retained else NULL
  p             <- snakemake@params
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
    idx <- idx[1]
    if (idx == length(args)) stop(flag, " requires a value")
    args[idx + 1]
  }
  has_flag <- function(flag) any(args == flag)
  info_file     <- get_arg("--info")
  out_dir       <- get_arg("--out_dir")
  qc_stats_dir  <- get_arg("--qc_stats_dir")
  tissue_filter <- get_arg("--tissue")
  out_rds_dir   <- get_arg("--out_rds_dir")
  check_paths   <- has_flag("--check_paths")
  soupx_auto    <- has_flag("--soupx_auto")
  expect_file   <- get_arg("--expect_retained")
  if (is.null(info_file) || is.null(out_dir))
    stop("Usage: Rscript preprocess_tissue_standalone.R ",
         "--info <csv> --out_dir <dir> [--qc_stats_dir <dir>] ",
         "[--tissue <name>] [--out_rds_dir <dir>] ",
         "[--check_paths] [--expect_retained <csv>] ",
         "[--min_feat 200] [--max_feat 2500] [--max_mt 5] ",
         "[--min_cells 50] [--max_cont 0.10]")
  MIN_FEATURES  <- as.integer(get_arg("--min_feat",  200))
  MAX_FEATURES  <- as.integer(get_arg("--max_feat",  2500))
  MAX_MT_PCT    <- as.numeric(get_arg("--max_mt",    10))
  MIN_CELLS     <- as.integer(get_arg("--min_cells", 50))
  MAX_CONT_FRAC <- as.numeric(get_arg("--max_cont",  0.10))
}

if (is.null(qc_stats_dir) || !nzchar(qc_stats_dir))
  qc_stats_dir <- file.path(out_dir, "precomputed")

if (!file.exists(info_file))
  stop("--info file not found: ", info_file,
       "\n  resolved against working directory: ", getwd())
if (!is.null(expect_file) && nzchar(expect_file) && !file.exists(expect_file))
  stop("--expect_retained file not found: ", expect_file,
       "\n  resolved against working directory: ", getwd(),
       "\n  Copy Analysis/cell_counts_per_sample.csv to this server, or drop",
       " --expect_retained\n  to run without the inclusion check.")

sample_info <- read.csv(info_file, stringsAsFactors = FALSE)
stopifnot(all(c("sample", "paths") %in% colnames(sample_info)))
sample_info$sample <- trimws(sample_info$sample)
sample_info$paths  <- trimws(sample_info$paths)

sample_info$tissue <- sub("-(HC|LAR)_.*", "", sample_info$sample)

dup <- unique(sample_info$sample[duplicated(sample_info$sample)])
if (length(dup) > 0)
  stop("duplicated sample IDs in ", info_file, ": ", paste(dup, collapse = ", "))

if (!is.null(tissue_filter) && nchar(tissue_filter) > 0) {
  known <- sort(unique(sample_info$tissue))
  sample_info <- sample_info[sample_info$tissue == tissue_filter, ]
  if (nrow(sample_info) == 0)
    stop("No samples found for tissue: ", tissue_filter,
         "\nTissues present in the info file: ", paste(known, collapse = ", "))
}

tissues <- unique(sample_info$tissue)
cat(sprintf("Tissues to process: %s\n", paste(tissues, collapse = ", ")))
cat(sprintf("QC thresholds: features %d–%d, MT < %.0f%%, min cells %d, max contamination %s\n",
            MIN_FEATURES, MAX_FEATURES, MAX_MT_PCT, MIN_CELLS,
            if (MAX_CONT_FRAC >= 1) "disabled" else sprintf("%.0f%%", MAX_CONT_FRAC * 100)))
cat(sprintf("SoupX estimator: %s\n",
            if (soupx_auto) "autoEstCont for every tissue (--soupx_auto, matches the production pipeline)"
            else "marker-based where soupx_markers lists the tissue, autoEstCont otherwise"))

expect_retained <- NULL
if (!is.null(expect_file) && nzchar(expect_file)) {
  exp_df <- read.csv(expect_file, stringsAsFactors = FALSE)
  if (!"sample" %in% colnames(exp_df))
    stop("--expect_retained file has no 'sample' column: ", expect_file)
  expect_retained <- trimws(exp_df$sample)
  cat(sprintf("Comparing against %d samples listed in %s\n",
              length(expect_retained), expect_file))
}

STATS_PROTO <- data.frame(
  sample            = character(),
  tissue            = character(),
  contamination_pct = numeric(),
  excluded          = logical(),
  exclusion_reason  = character(),
  n_cells_before_qc = integer(),
  n_cells_final     = integer(),
  doublet_rate_pct  = numeric(),
  median_nCount     = numeric(),
  median_nFeature   = numeric(),
  median_pct_mt     = numeric(),
  stringsAsFactors  = FALSE
)

stat_row <- function(sample, tissue, excluded, exclusion_reason = "",
                     contamination_pct = NA_real_,
                     n_cells_before_qc = NA_integer_,
                     n_cells_final     = NA_integer_,
                     doublet_rate_pct  = NA_real_,
                     median_nCount     = NA_real_,
                     median_nFeature   = NA_real_,
                     median_pct_mt     = NA_real_) {
  data.frame(
    sample            = sample,
    tissue            = tissue,
    contamination_pct = as.numeric(contamination_pct),
    excluded          = as.logical(excluded),
    exclusion_reason  = exclusion_reason,
    n_cells_before_qc = as.integer(n_cells_before_qc),
    n_cells_final     = as.integer(n_cells_final),
    doublet_rate_pct  = as.numeric(doublet_rate_pct),
    median_nCount     = as.numeric(median_nCount),
    median_nFeature   = as.numeric(median_nFeature),
    median_pct_mt     = as.numeric(median_pct_mt),
    stringsAsFactors  = FALSE)
}

write_stats <- function(stats_list, path) {
  df <- if (length(stats_list) > 0) do.call(rbind, stats_list) else NULL
  if (is.null(df)) df <- STATS_PROTO
  write.csv(df, path, row.names = FALSE)
  df
}

resolve_cellranger <- function(cr_path) {
  if (is.na(cr_path) || !nzchar(cr_path))
    return(list(ok = FALSE, tried = "<empty 'paths' entry in the info file>"))

  candidates <- list(
    list(filt = file.path(cr_path, "outs", "filtered_feature_bc_matrix"),
         raw  = file.path(cr_path, "outs", "raw_feature_bc_matrix")),
    list(filt = file.path(cr_path, "filtered_feature_bc_matrix"),
         raw  = file.path(cr_path, "raw_feature_bc_matrix")),
    list(filt = file.path(cr_path, "outs", "per_sample_outs", "count",
                          "sample_filtered_feature_bc_matrix"),
         raw  = file.path(cr_path, "outs", "multi", "count",
                          "raw_feature_bc_matrix"))
  )

  tried <- character()
  for (cand in candidates) {
    tried <- c(tried, cand$filt, cand$raw)
    if (dir.exists(cand$filt) && dir.exists(cand$raw))
      return(list(ok = TRUE, filt = cand$filt, raw = cand$raw, tried = tried))
  }
  list(ok = FALSE, tried = tried)
}

soupx_markers <- list(
  Myeloid_Forebrain    = list(genes = c("Cd74", "Jaml", "Mgl2"),
                              use_clusters = FALSE),
  Skin                 = list(genes = c("Cd4", "Cd3d", "Cd3e", "Cd8a"),
                              use_clusters = TRUE),
  Skeletal_Stem_Cells  = list(genes = c("Igha", "Ighg1", "Ighg2b", "Ighg3",
                                        "Ighd", "Ighe", "Ighm",
                                        "Iglc1", "Iglc2", "Iglc3",
                                        "Iglc4", "Igkc"),
                              use_clusters = FALSE)
)

run_soupx <- function(filt_mat, raw_mat, sample_name, tissue_markers) {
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
    if (!inherits(adj, "dgCMatrix")) adj <- as(adj, "dgCMatrix")
    adj
  }, error = function(e) {
    message(sample_name, ": adjustCounts failed (", conditionMessage(e),
            ") — using original counts with 0% contamination assumption")
    as(filt_mat, "dgCMatrix")
  })
  list(counts = adj_counts, contamination_frac = cont_frac)
}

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
  nExp <- round(0.075 * ncol(seur))
  doubletFinder_v3(seur, PCs = 1:30, pN = 0.25, pK = pK,
                   nExp = nExp, reuse.pANN = FALSE, sct = FALSE)
}

process_sample <- function(sname, cr_path, tissue, tissue_markers, meta_row) {

  loc <- resolve_cellranger(cr_path)
  if (!loc$ok) {
    message("  EXCLUDED — CellRanger output not found. Tried:")
    for (p in loc$tried) message("    ", p)
    return(list(stats = stat_row(sname, tissue, TRUE,
                                 "CellRanger output not found"),
                seurat = NULL, qc = NULL))
  }

  filt_mat <- Read10X(loc$filt)
  raw_mat  <- Read10X(loc$raw)

  sx <- tryCatch(
    run_soupx(filt_mat, raw_mat, sname, tissue_markers),
    error = function(e) {
      message(sprintf("  SoupX failed: %s", conditionMessage(e)))
      NULL
    }
  )
  if (is.null(sx))
    return(list(stats = stat_row(sname, tissue, TRUE, "SoupX error",
                                 n_cells_before_qc = ncol(filt_mat)),
                seurat = NULL, qc = NULL))

  cont_frac <- sx$contamination_frac
  cat(sprintf("  SoupX contamination: %.1f%%\n", cont_frac * 100))

  if (!is.na(cont_frac) && cont_frac > MAX_CONT_FRAC) {
    message(sprintf("  EXCLUDED: contamination %.1f%% > %.0f%%",
                    cont_frac * 100, MAX_CONT_FRAC * 100))
    return(list(stats = stat_row(sname, tissue, TRUE,
                                 sprintf("contamination > %.0f%%", MAX_CONT_FRAC * 100),
                                 contamination_pct = round(cont_frac * 100, 2),
                                 n_cells_before_qc = ncol(filt_mat)),
                seurat = NULL, qc = NULL))
  }

  if (ncol(sx$counts) == 0) {
    message("  EXCLUDED: count matrix has 0 cells after SoupX correction")
    return(list(stats = stat_row(sname, tissue, TRUE, "empty matrix after SoupX",
                                 contamination_pct = round(cont_frac * 100, 2),
                                 n_cells_before_qc = 0L),
                seurat = NULL, qc = NULL))
  }

  seur <- CreateSeuratObject(sx$counts, project = sname,
                             min.cells = 0, min.features = 0)
  seur$soupx_contamination_frac <- cont_frac
  seur[["percent.mt"]] <- PercentageFeatureSet(seur, pattern = "^mt-")

  for (col in setdiff(colnames(meta_row), c("sample", "paths", "tissue"))) {
    seur[[col]] <- meta_row[[col]][1]
  }

  qc <- data.frame(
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
    return(list(stats = stat_row(sname, tissue, TRUE,
                                 sprintf("< %d cells after QC", MIN_CELLS),
                                 contamination_pct = round(cont_frac * 100, 2),
                                 n_cells_before_qc = n_before,
                                 n_cells_final     = n_after_qc),
                seurat = NULL, qc = qc))
  }

  doublet_rate <- NA_real_
  dbl <- tryCatch({
    s      <- run_doubletfinder(seur)
    df_col <- grep("DF\\.classifications", colnames(s@meta.data), value = TRUE)[1]
    list(seur = subset(s, cells = Cells(s)[s@meta.data[[df_col]] == "Singlet"]),
         rate = mean(s@meta.data[[df_col]] == "Doublet", na.rm = TRUE) * 100)
  }, error = function(e) {
    message("  DoubletFinder failed: ", conditionMessage(e), " — keeping all cells")
    NULL
  })
  if (!is.null(dbl)) {
    seur         <- dbl$seur
    doublet_rate <- dbl$rate
    cat(sprintf("  DoubletFinder: %.1f%% doublets\n", doublet_rate))
  }

  n_final <- ncol(seur)
  cat(sprintf("  Final: %d cells\n", n_final))

  list(stats = stat_row(sname, tissue, FALSE, "",
                        contamination_pct = round(cont_frac * 100, 2),
                        n_cells_before_qc = n_before,
                        n_cells_final     = n_final,
                        doublet_rate_pct  = round(doublet_rate, 2),
                        median_nCount     = round(median(seur$nCount_RNA)),
                        median_nFeature   = round(median(seur$nFeature_RNA)),
                        median_pct_mt     = round(median(seur$percent.mt), 2)),
       seurat = seur, qc = qc)
}

if (check_paths) {
  cat("\n── Path check (no processing) ──\n")
  bad <- 0L
  for (i in seq_len(nrow(sample_info))) {
    r <- resolve_cellranger(sample_info$paths[i])
    if (r$ok) {
      cat(sprintf("  OK    %s\n", sample_info$sample[i]))
    } else {
      bad <- bad + 1L
      cat(sprintf("  MISS  %s\n", sample_info$sample[i]))
      for (p in r$tried) cat(sprintf("          tried: %s\n", p))
    }
  }
  cat(sprintf("\n%d of %d samples resolved; %d unresolved.\n",
              nrow(sample_info) - bad, nrow(sample_info), bad))
  quit(status = if (bad > 0) 1L else 0L)
}

run_summary <- list()

for (tissue in tissues) {
  cat(sprintf("\n══ Tissue: %s ══\n", tissue))
  tissue_markers <- if (soupx_auto) NULL else soupx_markers[[tissue]]

  tis_info    <- sample_info[sample_info$tissue == tissue, ]
  stats_list  <- list()
  seurat_list <- list()
  qc_df_list  <- list()

  out_stats <- file.path(qc_stats_dir, paste0("sample_qc_stats__", tissue, ".csv"))
  dir.create(dirname(out_stats), recursive = TRUE, showWarnings = FALSE)
  out_rds   <- if (!is.null(out_rds_dir))
                 file.path(out_rds_dir, tissue, "Preprocessed.rds") else NULL
  if (!is.null(out_rds))
    dir.create(dirname(out_rds), recursive = TRUE, showWarnings = FALSE)

  for (i in seq_len(nrow(tis_info))) {
    sname <- tis_info$sample[i]
    cat(sprintf("\n[%d/%d] %s\n", i, nrow(tis_info), sname))

    res <- tryCatch(
      process_sample(sname, tis_info$paths[i], tissue, tissue_markers,
                     tis_info[i, , drop = FALSE]),
      error = function(e) {
        message(sprintf("  EXCLUDED — unexpected error: %s", conditionMessage(e)))
        list(stats = stat_row(sname, tissue, TRUE,
                              paste0("error: ", conditionMessage(e))),
             seurat = NULL, qc = NULL)
      }
    )

    stats_list[[sname]] <- res$stats
    if (!is.null(res$seurat)) seurat_list[[sname]] <- res$seurat
    if (!is.null(res$qc))     qc_df_list[[sname]]  <- res$qc
  }

  if (length(qc_df_list) > 0) {
    qc_df                 <- do.call(rbind, qc_df_list)
    qc_df$tissue          <- tissue
    qc_df$min_feat_thresh <- MIN_FEATURES
    qc_df$max_feat_thresh <- MAX_FEATURES
    qc_df$max_mt_thresh   <- MAX_MT_PCT
    out_qc_cells <- file.path(out_dir, tissue, "Preprocessing", "QC_per_cell.csv.gz")
    write.csv(qc_df, gzfile(out_qc_cells), row.names = FALSE)
    cat(sprintf("\n  Per-cell QC metrics written to: %s\n", out_qc_cells))
  }

  stats_df <- write_stats(stats_list, out_stats)
  cat(sprintf("  Stats written to: %s\n", out_stats))

  if (nrow(stats_df) != nrow(tis_info)) {
    missing <- setdiff(tis_info$sample, stats_df$sample)
    message(sprintf("  BUG: %d samples in the info file but %d rows written.",
                    nrow(tis_info), nrow(stats_df)))
    if (length(missing) > 0)
      message("  unaccounted: ", paste(missing, collapse = ", "))
  }

  n_kept <- sum(!stats_df$excluded)
  cat(sprintf("  %d samples, %d retained, %d excluded\n",
              nrow(stats_df), n_kept, nrow(stats_df) - n_kept))

  run_summary[[tissue]] <- list(n_info = nrow(tis_info),
                                n_rows = nrow(stats_df),
                                n_kept = n_kept,
                                kept   = stats_df$sample[!stats_df$excluded],
                                lost   = stats_df$sample[stats_df$excluded],
                                reason = setNames(stats_df$exclusion_reason,
                                                  stats_df$sample))

  if (!is.null(out_rds) && length(seurat_list) > 0) {
    saveRDS(seurat_list, out_rds)
    cat(sprintf("  RDS written to: %s\n", out_rds))
  }
}

cat("\n══ Summary ══\n")
cat(sprintf("%-28s %8s %8s %9s\n", "tissue", "in info", "rows", "retained"))
empty_tissues <- character()
mismatched    <- character()
for (tis in names(run_summary)) {
  s <- run_summary[[tis]]
  cat(sprintf("%-28s %8d %8d %9d%s\n", tis, s$n_info, s$n_rows, s$n_kept,
              if (s$n_kept == 0) "   <-- NOTHING RETAINED" else ""))
  if (s$n_kept == 0)          empty_tissues <- c(empty_tissues, tis)
  if (s$n_rows != s$n_info)   mismatched    <- c(mismatched, tis)
}
cat(sprintf("\ntotal: %d samples, %d retained\n",
            sum(vapply(run_summary, function(s) s$n_rows, integer(1))),
            sum(vapply(run_summary, function(s) s$n_kept, integer(1)))))

disagreements <- character()
if (!is.null(expect_retained)) {
  processed <- unlist(lapply(run_summary, function(s) c(s$kept, s$lost)),
                      use.names = FALSE)
  expected  <- intersect(expect_retained, processed)
  got       <- unlist(lapply(run_summary, function(s) s$kept), use.names = FALSE)
  reasons   <- do.call(c, unname(lapply(run_summary, function(s) s$reason)))

  now_excluded <- setdiff(expected, got)
  now_included <- setdiff(got, expect_retained)

  cat("\n── Agreement with the expected sample set ──\n")
  if (length(now_excluded) == 0 && length(now_included) == 0) {
    cat("  identical: this run retained exactly the expected samples\n")
  } else {
    for (s in now_excluded)
      cat(sprintf("  EXCLUDED HERE, used in the analysis: %s  (%s)\n",
                  s, reasons[[s]]))
    for (s in now_included)
      cat(sprintf("  RETAINED HERE, not in the analysis:  %s\n", s))
    disagreements <- c(now_excluded, now_included)
  }
}

problems <- character()
if (length(disagreements) > 0)
  problems <- c(problems,
                paste("this run disagrees with the expected sample set for:",
                      paste(disagreements, collapse = ", "),
                      "- resolve before copying the QC metrics into Data S1"))
if (length(mismatched) > 0)
  problems <- c(problems,
                paste("samples unaccounted for in:", paste(mismatched, collapse = ", ")))
if (length(empty_tissues) > 0)
  problems <- c(problems,
                paste("no sample retained in:", paste(empty_tissues, collapse = ", "),
                      "- these tissues will be missing from every downstream table;",
                      "check the paths with --check_paths before copying results back"))

cat("\nDone.\n")

if (length(problems) > 0) {
  msg <- paste(problems, collapse = "\n")
  if (exists("snakemake")) stop(msg, call. = FALSE) else {
    message("\n", msg)
    quit(status = 1L)
  }
}
if (!exists("snakemake")) quit(status = 0L)
