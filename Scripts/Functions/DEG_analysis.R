SEURAT_LATENT_VAR_TESTS <- c("LR", "negbinom", "poisson", "MAST")

getDEGsCelltypeSeparated_Seurat <- function(pbmc, group1, group2, meta_data_column,celltype_column,  latent_vars = c(""), test.use = "MAST", logfc.threshold = 0){
  degs <- NULL
  Idents(pbmc) <- celltype_column
  for (cellt in unique(pbmc[[celltype_column]][,1])){
    if (length(pbmc[[celltype_column]][pbmc[[celltype_column]] == cellt])>1) {
      pbmc$split <- pbmc[[celltype_column]]
      pmbc_sub_tmp <- subset(pbmc, subset = split == cellt)
    } else {next}
    print(meta_data_column)
    print(test.use)
    print(latent_vars)
    if ((sum(pmbc_sub_tmp[[meta_data_column]]==group1)>3)
        & (sum(pmbc_sub_tmp[[meta_data_column]]==group2)>3)) {
      marker_args <- list(
        object          = pmbc_sub_tmp,
        ident.1         = group1,
        ident.2         = group2,
        group.by        = meta_data_column,
        logfc.threshold = 0.001,
        min.pct         = 0.1,
        test.use        = test.use,
        assay           = "RNA",
        layer           = "data"
      )
      if (test.use %in% SEURAT_LATENT_VAR_TESTS &&
          length(latent_vars) > 0 && any(nzchar(latent_vars))) {
        marker_args$latent.vars <- latent_vars
      }
      pbmc.markers <- tryCatch(
        do.call(FindMarkers, marker_args),
        error = function(e) {
          warning("FindMarkers failed for cell type '", cellt, "': ",
                  conditionMessage(e), call. = FALSE, immediate. = TRUE)
          NULL
        }
      )
      print(head(pbmc.markers))
      if (is.null(pbmc.markers) || nrow(pbmc.markers) == 0) next
      pbmc.markers$celltype <- cellt
      pbmc.markers$gene <- rownames(pbmc.markers)
    } else { next }
    degs <- rbind(degs, pbmc.markers)
  }
  return(degs)
}

detectionRatesByCluster <- function(sce, group1, group2) {
  assay_name <- if ("counts" %in% SummarizedExperiment::assayNames(sce)) {
    "counts"
  } else if ("logcounts" %in% SummarizedExperiment::assayNames(sce)) {
    warning("No 'counts' assay for the min.pct filter; using 'logcounts'",
            call. = FALSE, immediate. = TRUE)
    "logcounts"
  } else {
    stop("min.pct filter needs a 'counts' or 'logcounts' assay; found: ",
         paste(SummarizedExperiment::assayNames(sce), collapse = ", "))
  }
  cnt <- SummarizedExperiment::assay(sce, assay_name)
  cl  <- as.character(sce$cluster_id)
  gp  <- as.character(sce$group_id)
  genes <- rownames(cnt)

  pct_in <- function(idx) {
    if (length(idx) == 0) return(rep(NA_real_, length(genes)))
    as.numeric(Matrix::rowMeans(cnt[, idx, drop = FALSE] > 0))
  }

  out <- lapply(unique(cl), function(k) {
    p1 <- pct_in(which(cl == k & gp == group1))
    p2 <- pct_in(which(cl == k & gp == group2))
    data.frame(celltype = k, gene = genes, pct_1 = p1, pct_2 = p2,
               stringsAsFactors = FALSE)
  })
  res <- do.call(rbind, out)
  res$pct_max <- pmax(res$pct_1, res$pct_2, na.rm = TRUE)
  res
}

applyMinPctFilter <- function(degs, det, min_pct) {
  if (is.null(min_pct) || !is.finite(min_pct) || min_pct <= 0) return(degs)

  before <- nrow(degs)
  keyed  <- merge(degs, det[, c("celltype", "gene", "pct_max")],
                  by = c("celltype", "gene"), all.x = TRUE, sort = FALSE)

  unmatched <- sum(is.na(keyed$pct_max))
  if (unmatched > 0) {
    warning(sprintf("min.pct filter: %d call(s) had no detection record and were dropped",
                    unmatched), call. = FALSE, immediate. = TRUE)
  }

  keep <- !is.na(keyed$pct_max) & keyed$pct_max >= min_pct
  kept <- keyed[keep, setdiff(colnames(keyed), "pct_max"), drop = FALSE]

  sig_before <- sum(degs$p_val_adj < 0.05, na.rm = TRUE)
  sig_after  <- sum(kept$p_val_adj < 0.05, na.rm = TRUE)
  message(sprintf(
    "min.pct filter at %.0f%%: %d of %d calls kept (%.1f%%); significant calls %d -> %d (%.1f%%)",
    100 * min_pct, nrow(kept), before, 100 * nrow(kept) / max(before, 1),
    sig_before, sig_after, 100 * sig_after / max(sig_before, 1)))

  kept
}

getDEGsCelltypeSeparated_muskat <- function(pbmc, group1, group2, meta_data_column, celltype_column, test.use = "limma-voom", logfc.threshold = 0, block_column = NULL, min_pct = 0){
  DefaultAssay(pbmc) = "RNA"
  pbmc = DietSeurat(pbmc, assays="RNA")
  print(pbmc)
  pbmc_sce = as.SingleCellExperiment(pbmc)

  block_map <- NULL
  if (!is.null(block_column) && nzchar(block_column)) {
    cd <- as.data.frame(colData(pbmc_sce))
    if (!all(c("orig.ident", block_column) %in% colnames(cd))) {
      stop("block_column '", block_column, "' or 'orig.ident' missing from the ",
           "object metadata; available: ", paste(colnames(cd), collapse = ", "))
    }
    block_map <- unique(cd[, c("orig.ident", block_column)])
    colnames(block_map) <- c("sample_id", block_column)
    block_map$sample_id <- as.character(block_map$sample_id)
    if (anyDuplicated(block_map$sample_id)) {
      stop("block_column '", block_column, "' is not constant within a sample")
    }
  }

  sce <- prepSCE(pbmc_sce,
                 kid = celltype_column,
                 gid = meta_data_column,
                 sid = "orig.ident",
                 drop = TRUE)
  
  sce$cluster_id[sce$cluster_id == ""] <- NA
  sce <- sce[, !is.na(sce$cluster_id)]
  
  df_check <- as.data.frame(colData(sce))
  
  table_check <- df_check %>%
    dplyr::group_by(cluster_id, group_id) %>%
    dplyr::summarise(n_cells = dplyr::n(), .groups = "drop")
  
  print(table_check)
  
  if (ncol(sce) == 0) {
    warning("prepSCE returned empty SCE. Skipping.")
    return(NULL)
  }
  
  if (!"cluster_id" %in% names(colData(sce))) {
    warning("prepSCE did not create 'cluster_id'. Skipping.")
    return(NULL)
  }
  
  pb = aggregateData(sce, assay="counts", fun="sum")
  
  df_check <- as.data.frame(colData(sce))
  
  valid_clusters <- df_check %>%
    dplyr::group_by(cluster_id, group_id) %>%
    dplyr::summarise(n_samples = dplyr::n_distinct(sample_id), .groups = "drop") %>%
    dplyr::filter(n_samples >= 2) %>%
    dplyr::group_by(cluster_id) %>%
    dplyr::filter(n() == 2) %>%
    dplyr::pull(cluster_id) %>%
    unique()
  
  if (length(valid_clusters) == 0) {
    warning("No clusters with both groups present. Skipping.")
    return(NULL)
  }
  
  sce <- sce[, sce$cluster_id %in% valid_clusters]
  pb = aggregateData(sce, assay="counts", fun="sum")
  
  ei <- metadata(pb)$experiment_info
  ei$group_id <- factor(ei$group_id)

  blocked <- FALSE
  if (!is.null(block_map)) {
    ei$sample_id <- as.character(ei$sample_id)
    ei <- merge(ei, block_map, by = "sample_id", all.x = TRUE, sort = FALSE)
    if (anyNA(ei[[block_column]])) {
      stop("No ", block_column, " value for sample(s): ",
           paste(ei$sample_id[is.na(ei[[block_column]])], collapse = ", "))
    }
    ei[[block_column]] <- factor(ei[[block_column]])

    if (nlevels(ei[[block_column]]) < 2) {
      message(sprintf("Blocking on '%s' skipped: only one level present", block_column))
    } else {
      candidate <- model.matrix(
        stats::as.formula(paste0("~ 0 + group_id + ", block_column)), data = ei)
      if (qr(candidate)$rank < ncol(candidate)) {
        message(sprintf(
          "Blocking on '%s' skipped: design is rank-deficient (%d < %d), ",
          block_column, qr(candidate)$rank, ncol(candidate)),
          "covariate is confounded with the contrast; using unblocked design")
      } else {
        design  <- candidate
        blocked <- TRUE
      }
    }
  }

  if (!blocked) {
    design <- model.matrix(~ 0 + group_id, data = ei)
  }
  attr(design, "contrasts") <- NULL

  colnames(design)[seq_len(nlevels(ei$group_id))] <- levels(ei$group_id)
  rownames(design) <- ei$sample_id
  message(sprintf("Design: %d samples, %d coefficients, blocked on %s",
                  nrow(design), ncol(design),
                  if (blocked) block_column else "nothing"))
  
  contrast <- matrix(0, ncol = 1, nrow = ncol(design))
  rownames(contrast) <- colnames(design)
  colnames(contrast) <- "contrast"

  contrast[group1, 1] <- 1
  contrast[group2, 1] <- -1
  
  print(contrast)
  
  ds_pb <- tryCatch({
    pbDS(pb, method = test.use, design = design, contrast = contrast)
  }, error = function(e) {
    warning("pbDS() failed: ", conditionMessage(e))
    return(NULL)
  })
  
  if (is.null(ds_pb)) return(NULL)
  
  res_args <- list(x = sce, y = ds_pb, bind = "col")
  if ("digits" %in% names(formals(muscat::resDS))) {
    res_args$digits <- 22
  } else {
    warning("muscat::resDS() has no 'digits' argument; results stay rounded ",
            "to its default precision, which degrades GSEA rankings.",
            call. = FALSE, immediate. = TRUE)
  }
  ds_pb.all_col = as.data.frame(do.call(muscat::resDS, res_args))
  print(head(ds_pb.all_col))
  
  contrast_name <- paste0(group1, "-", group2)
  ds_pb.all_col$contrast   <- paste(group1, "vs", group2)
  ds_pb.all_col$avg_log2FC <- ds_pb.all_col$logFC__contrast
  ds_pb.all_col$p_val_adj  <- ds_pb.all_col$p_adj.loc__contrast
  ds_pb.all_col$p_val      <- ds_pb.all_col$p_val__contrast
  ds_pb.all_col$celltype   <- ds_pb.all_col$cluster_id
  
  stat_cols <- grep("^(t|F|B)__", colnames(ds_pb.all_col), value = TRUE)
  if (length(stat_cols) > 0) {
    ds_pb.all_col$stat      <- ds_pb.all_col[[stat_cols[1]]]
    ds_pb.all_col$stat_name <- sub("__.*$", "", stat_cols[1])
    message("Moderated statistic kept from column '", stat_cols[1], "'")
  } else {
    ds_pb.all_col$stat      <- NA_real_
    ds_pb.all_col$stat_name <- NA_character_
    warning("No moderated statistic column (t/F/B) returned by resDS(); ",
            "GSEA cannot be ranked on it. Columns available: ",
            paste(colnames(ds_pb.all_col), collapse = ", "),
            call. = FALSE, immediate. = TRUE)
  }

  ds_pb.all_col <- ds_pb.all_col[, c("gene", "contrast", "celltype",
                                     "avg_log2FC", "p_val_adj", "p_val",
                                     "stat", "stat_name")]

  if (!is.null(min_pct) && is.finite(min_pct) && min_pct > 0) {
    det <- detectionRatesByCluster(sce, group1, group2)
    ds_pb.all_col <- applyMinPctFilter(ds_pb.all_col, det, min_pct)
  }

  return(ds_pb.all_col)
}

getInteractionDEGs_muskat <- function(pbmc, 
                                      condition_col,
                                      age_col,
                                      celltype_column,
                                      flight_label,
                                      ground_label,
                                      young_label,
                                      old_label) {
  
  DefaultAssay(pbmc) <- "RNA"
  pbmc <- DietSeurat(pbmc, assays = "RNA")
  
  pbmc$interaction_group <- paste(pbmc[[condition_col]][,1], 
                                  pbmc[[age_col]][,1], sep = "_")
  
  pbmc_sce <- as.SingleCellExperiment(pbmc)
  print(names(colData(pbmc_sce)))
  
  sce <- prepSCE(pbmc_sce,
                 kid = celltype_column,
                 gid = "interaction_group",
                 sid = "orig.ident",
                 drop = TRUE)
  
  df_check <- as.data.frame(colData(sce))
  
  valid_clusters <- df_check %>%
    dplyr::group_by(cluster_id, group_id) %>%
    dplyr::summarise(n_samples = dplyr::n_distinct(sample_id), .groups = "drop") %>%
    dplyr::filter(n_samples >= 2) %>%
    dplyr::group_by(cluster_id) %>%
    dplyr::filter(n() == 4) %>%
    dplyr::pull(cluster_id) %>%
    unique()
  
  all_clusters <- unique(df_check$cluster_id)
  excluded <- setdiff(all_clusters, valid_clusters)
  message(sprintf("Running interaction model in %d/%d celltypes", 
                  length(valid_clusters), length(all_clusters)))
  message("Excluded: ", paste(excluded, collapse = ", "))
  
  if (length(valid_clusters) == 0) {
    warning("No celltypes with sufficient replicates for interaction model.")
    return(NULL)
  }
  
  sce <- sce[, sce$cluster_id %in% valid_clusters]
  pb  <- aggregateData(sce, assay = "counts", fun = "sum")
  ei  <- metadata(pb)$experiment_info
  
  ei$condition <- factor(ifelse(grepl(flight_label, ei$group_id), 
                                flight_label, ground_label),
                         levels = c(ground_label, flight_label))
  ei$age       <- factor(ifelse(grepl(young_label, ei$group_id), 
                                young_label, old_label),
                         levels = c(young_label, old_label))
  
  design <- model.matrix(~ condition * age, data = ei)
  rownames(design) <- ei$sample_id
  
  contrast <- matrix(0, nrow = ncol(design), ncol = 1)
  rownames(contrast) <- colnames(design)
  colnames(contrast) <- "interaction"
  contrast[paste0("condition", flight_label, ":age", old_label), 1] <- 1
  
  ds_pb <- tryCatch({
    pbDS(pb, method = "limma-voom", design = design, contrast = contrast)
  }, error = function(e) {
    warning("pbDS() failed: ", conditionMessage(e))
    return(NULL)
  })
  
  if (is.null(ds_pb)) return(NULL)
  
  results <- as.data.frame(resDS(sce, ds_pb, bind = "col"))
  results$celltype <- results$cluster_id
  results$avg_log2FC <- results$logFC__interaction
  results$p_val_adj  <- results$p_adj.loc__interaction
  results$p_val      <- results$p_val__interaction
  results$n_celltypes_tested   <- length(valid_clusters)
  results$n_celltypes_excluded <- length(excluded)
  
  return(results)
}

getPseudobulkLogFC <- function(pbmc, group1, group2, meta_data_column,
                               celltype_column, min_mice = 1,
                               min_cells = 10,
                               min_total_count = 10) {
  DefaultAssay(pbmc) <- "RNA"
  pbmc <- DietSeurat(pbmc, assays = "RNA")
  sce  <- as.SingleCellExperiment(pbmc)

  sce <- prepSCE(sce, kid = celltype_column, gid = meta_data_column,
                 sid = "orig.ident", drop = TRUE)
  sce$cluster_id[sce$cluster_id == ""] <- NA
  sce <- sce[, !is.na(sce$cluster_id)]
  if (ncol(sce) == 0) return(NULL)

  info <- as.data.frame(colData(sce))

  cells_per <- info %>%
    dplyr::group_by(cluster_id, group_id, sample_id) %>%
    dplyr::summarise(n_cells = dplyr::n(), .groups = "drop") %>%
    dplyr::filter(n_cells >= min_cells)

  per_cell <- cells_per %>%
    dplyr::group_by(cluster_id, group_id) %>%
    dplyr::summarise(n_mice = dplyr::n_distinct(sample_id), .groups = "drop")

  usable <- per_cell %>%
    dplyr::filter(group_id %in% c(group1, group2), n_mice >= min_mice) %>%
    dplyr::group_by(cluster_id) %>%
    dplyr::filter(dplyr::n() == 2) %>%
    dplyr::pull(cluster_id) %>%
    unique()
  if (length(usable) == 0) return(NULL)

  keep_samples <- split(as.character(cells_per$sample_id),
                        list(as.character(cells_per$cluster_id)))

  sce <- sce[, sce$cluster_id %in% usable]
  pb  <- aggregateData(sce, assay = "counts", fun = "sum")
  ei  <- metadata(pb)$experiment_info

  results <- NULL
  for (cellt in usable) {
    counts <- SummarizedExperiment::assay(pb, as.character(cellt))
    s1 <- as.character(ei$sample_id[ei$group_id == group1])
    s2 <- as.character(ei$sample_id[ei$group_id == group2])
    ok <- keep_samples[[as.character(cellt)]]
    s1 <- intersect(intersect(s1, colnames(counts)), ok)
    s2 <- intersect(intersect(s2, colnames(counts)), ok)
    if (length(s1) < min_mice || length(s2) < min_mice) next

    counts <- counts[, c(s1, s2), drop = FALSE]

    lib <- colSums(counts)
    if (any(!is.finite(lib)) || any(lib <= 0)) next

    keep   <- rowSums(counts) >= min_total_count
    counts <- counts[keep, , drop = FALSE]
    if (nrow(counts) == 0) next

    dge    <- edgeR::calcNormFactors(edgeR::DGEList(counts))
    logcpm <- edgeR::cpm(dge, log = TRUE, prior.count = 1)
    lfc <- rowMeans(logcpm[, s1, drop = FALSE]) -
           rowMeans(logcpm[, s2, drop = FALSE])

    results <- rbind(results, data.frame(
      gene            = rownames(counts),
      celltype        = cellt,
      avg_log2FC      = as.numeric(lfc),
      n_mice_group1   = length(s1),
      n_mice_group2   = length(s2),
      inferential     = FALSE,
      stringsAsFactors = FALSE))
  }
  results
}

getPerMousePseudobulk <- function(pbmc, meta_data_column, celltype_column,
                                  genes = NULL, covariate_column = NULL,
                                  min_cells = 10, min_total_count = 10) {
  DefaultAssay(pbmc) <- "RNA"
  pbmc <- DietSeurat(pbmc, assays = "RNA")
  sce  <- as.SingleCellExperiment(pbmc)

  covar_map <- NULL
  if (!is.null(covariate_column) && nzchar(covariate_column)) {
    cd <- as.data.frame(colData(sce))
    if (all(c("orig.ident", covariate_column) %in% colnames(cd))) {
      covar_map <- unique(cd[, c("orig.ident", covariate_column)])
      colnames(covar_map) <- c("sample_id", "covariate")
      covar_map$sample_id <- as.character(covar_map$sample_id)
      if (anyDuplicated(covar_map$sample_id)) {
        warning("covariate_column '", covariate_column, "' is not constant ",
                "within a sample; dropping it", call. = FALSE)
        covar_map <- NULL
      }
    } else {
      warning("covariate_column '", covariate_column, "' not found; dropping it",
              call. = FALSE)
    }
  }

  sce <- prepSCE(sce, kid = celltype_column, gid = meta_data_column,
                 sid = "orig.ident", drop = TRUE)
  sce$cluster_id[sce$cluster_id == ""] <- NA
  sce <- sce[, !is.na(sce$cluster_id)]
  if (ncol(sce) == 0) return(NULL)

  info <- as.data.frame(colData(sce))
  cells_per <- info %>%
    dplyr::group_by(cluster_id, group_id, sample_id) %>%
    dplyr::summarise(n_cells = dplyr::n(), .groups = "drop") %>%
    dplyr::filter(n_cells >= min_cells)
  if (nrow(cells_per) == 0) return(NULL)

  pb <- aggregateData(sce, assay = "counts", fun = "sum")
  ei <- metadata(pb)$experiment_info
  group_of <- stats::setNames(as.character(ei$group_id), as.character(ei$sample_id))

  results <- NULL
  for (cellt in unique(as.character(cells_per$cluster_id))) {
    counts <- SummarizedExperiment::assay(pb, cellt)
    keep_s <- intersect(
      as.character(cells_per$sample_id[cells_per$cluster_id == cellt]),
      colnames(counts))

    groups_here <- unique(unname(group_of[keep_s]))
    if (length(keep_s) < 2 || length(groups_here) < 2) next

    counts <- counts[, keep_s, drop = FALSE]
    lib <- colSums(counts)
    if (any(!is.finite(lib)) || any(lib <= 0)) next

    counts <- counts[rowSums(counts) >= min_total_count, , drop = FALSE]
    if (nrow(counts) < 2) next

    lib <- colSums(counts)
    if (any(!is.finite(lib)) || any(lib <= 0)) next

    dge    <- edgeR::calcNormFactors(edgeR::DGEList(counts))
    logcpm <- edgeR::cpm(dge, log = TRUE, prior.count = 1)
    if (!is.null(genes)) {
      logcpm <- logcpm[rownames(logcpm) %in% genes, , drop = FALSE]
    }
    if (nrow(logcpm) == 0) next

    n_by_sample <- stats::setNames(
      cells_per$n_cells[cells_per$cluster_id == cellt],
      as.character(cells_per$sample_id[cells_per$cluster_id == cellt]))

    long <- data.frame(
      gene      = rep(rownames(logcpm), times = ncol(logcpm)),
      celltype  = cellt,
      sample_id = rep(colnames(logcpm), each = nrow(logcpm)),
      logcpm    = as.numeric(logcpm),
      stringsAsFactors = FALSE)
    long$group   <- unname(group_of[long$sample_id])
    long$n_cells <- unname(n_by_sample[long$sample_id])
    if (!is.null(covar_map)) {
      long$covariate <- covar_map$covariate[match(long$sample_id, covar_map$sample_id)]
    } else {
      long$covariate <- NA
    }
    results <- rbind(results, long)
  }
  results
}
