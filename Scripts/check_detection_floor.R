suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

source("Scripts/Functions/paths.R")

DATA_ROOT <- get_data_root()
OUT_DIR   <- file.path("Analysis", "detection_floor")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

CELLTYPE_COLUMN <- "CellOntology_Name"
GROUP_COLUMN    <- "group"
DEG_METHOD      <- "limma-voom"
SIG_CUTOFF      <- 0.05

FLOORS <- c(0, 1, 2, 5, 10, 20)

TISSUES <- c("BAT", "Blood", "Bone", "Diaphragm", "Eye", "GAT", "Heart_Atria",
             "Heart_Ventricles", "Large_Intestine", "Limb_Muscle", "Lung",
             "Marrow", "MAT", "Myeloid_Cerebellum", "Myeloid_Forebrain",
             "Myeloid_Hippocampus", "Non-myeloid_Hippocampus",
             "Non-myeloid_Cerebellum", "Non-myeloid_Forebrain", "Pancreas",
             "SCAT", "Skeletal_Stem_Cells", "Liver")

report <- character(0)
say <- function(...) { line <- paste0(...); message(line); report <<- c(report, line) }

read_pooled_sig <- function(tissue) {
  f <- file.path("Results", tissue, "DEGs",
                 sprintf("de_%s_for_%s.csv", DEG_METHOD, CELLTYPE_COLUMN))
  if (!file.exists(f)) return(NULL)
  d <- read.csv(f, stringsAsFactors = FALSE)
  keep <- d$contrast == "HCvsLAR" &
    (is.na(d$subset_group) | d$subset_group == "") &
    !is.na(d$p_val_adj) & d$p_val_adj < SIG_CUTOFF
  d <- d[keep, c("gene", "celltype", "avg_log2FC", "p_val_adj"), drop = FALSE]
  if (nrow(d) == 0) return(NULL)
  d$Tissue <- tissue
  d
}

load_tissue <- function(tissue) {
  path <- file.path(DATA_ROOT, tissue, "AnnotatedObject_cleaned_wAgeGroup.rds")
  if (!file.exists(path)) { message("  MISSING: ", path); return(NULL) }
  message("  reading ", path)
  obj <- readRDS(path)
  if (!"RNA" %in% Assays(obj)) {
    message("  no RNA assay; present: ", paste(Assays(obj), collapse = ", "))
    rm(obj); gc(verbose = FALSE); return(NULL)
  }
  DefaultAssay(obj) <- "RNA"
  obj <- DietSeurat(obj, assays = "RNA")
  if (inherits(obj[["RNA"]], "Assay5")) {
    obj[["RNA"]] <- tryCatch(JoinLayers(obj[["RNA"]]), error = function(e) obj[["RNA"]])
  }
  out <- list(counts = GetAssayData(obj, assay = "RNA", layer = "counts"),
              meta   = obj@meta.data)
  rm(obj); gc(verbose = FALSE)
  out
}

say("================================================================")
say("Per-cell-type detection floor")
say("data root: ", DATA_ROOT)
say("method: ", DEG_METHOD, ", pooled HCvsLAR, p_adj < ", SIG_CUTOFF)
say("run: ", format(Sys.time(), "%Y-%m-%d %H:%M"))
say("================================================================")

det_rows <- list()
deg_rows <- list()

for (tissue in TISSUES) {

  degs <- read_pooled_sig(tissue)
  if (is.null(degs)) { say(sprintf("%-26s no significant pooled calls", tissue)); next }
  deg_rows[[tissue]] <- degs

  obj <- load_tissue(tissue)
  if (is.null(obj)) next

  counts <- obj$counts
  meta   <- obj$meta
  rm(obj); gc(verbose = FALSE)

  genes_needed <- intersect(unique(degs$gene), rownames(counts))
  counts <- counts[genes_needed, , drop = FALSE]

  ct   <- as.character(meta[[CELLTYPE_COLUMN]])
  grp  <- as.character(meta[[GROUP_COLUMN]])

  for (k in unique(ct[!is.na(ct) & nzchar(ct)])) {
    idx <- which(ct == k)
    if (length(idx) == 0) next
    sub <- counts[, idx, drop = FALSE]

    n    <- length(idx)
    pct  <- 100 * Matrix::rowSums(sub > 0) / n
    pct1 <- 100 * Matrix::rowSums(sub >= 1) / n

    is_hc  <- grp[idx] == "HC"
    is_lar <- grp[idx] == "LAR"
    pct_hc  <- if (any(is_hc))  100 * Matrix::rowSums(sub[, is_hc,  drop = FALSE] > 0) / sum(is_hc)  else NA_real_
    pct_lar <- if (any(is_lar)) 100 * Matrix::rowSums(sub[, is_lar, drop = FALSE] > 0) / sum(is_lar) else NA_real_

    det_rows[[length(det_rows) + 1]] <- data.frame(
      Tissue = tissue, celltype = k, gene = rownames(sub),
      n_cells = n,
      pct_detected = as.numeric(pct),
      pct_detected_min1 = as.numeric(pct1),
      pct_detected_HC = as.numeric(pct_hc),
      pct_detected_LAR = as.numeric(pct_lar),
      stringsAsFactors = FALSE
    )
    rm(sub)
  }

  say(sprintf("%-26s %6d significant calls, %5d genes, %2d cell types",
              tissue, nrow(degs), length(unique(degs$gene)),
              length(unique(ct[!is.na(ct) & nzchar(ct)]))))

  rm(counts, meta, ct, grp); gc(verbose = FALSE)
}

detection <- do.call(rbind, det_rows)
rm(det_rows); gc(verbose = FALSE)

all_sig <- do.call(rbind, deg_rows)
calls <- merge(all_sig, detection,
               by = c("Tissue", "celltype", "gene"), all.x = TRUE)

say("")
say("calls with a detection rate: ", sum(!is.na(calls$pct_detected)),
    " of ", nrow(calls))
if (any(is.na(calls$pct_detected))) {
  say("  (unmatched calls come from cell types or genes absent from the object; ",
      "they are excluded from the percentages below)")
}
matched <- calls[!is.na(calls$pct_detected), ]

class_files <- c(
  "cell type-specific" = "Analysis/Celltype_Specific_Space.csv",
  "cluster-specific"   = "Analysis/Cellcluster_Specific_Space.csv",
  "tissue-specific"    = "Analysis/Tissue_Specific_Space.csv"
)

key <- function(d) paste(d$Tissue, d$celltype, d$gene, sep = "||")
matched$key <- key(matched)

class_keys <- lapply(class_files, function(f) {
  if (!file.exists(f)) return(character(0))
  d <- read.csv(f, stringsAsFactors = FALSE)
  key(d)
})

say("")
say("Share of significant calls surviving a per-cell-type detection floor")
say(sprintf("  %-20s %8s %s", "class", "calls",
            paste(sprintf("%7s", paste0(">=", FLOORS, "%")), collapse = "")))

surv_rows <- list()

emit <- function(label, sub) {
  if (nrow(sub) == 0) return(invisible())
  pcts <- sapply(FLOORS, function(fl) 100 * mean(sub$pct_detected >= fl))
  gns  <- sapply(FLOORS, function(fl) length(unique(sub$gene[sub$pct_detected >= fl])))
  say(sprintf("  %-20s %8d %s", label, nrow(sub),
              paste(sprintf("%6.1f%%", pcts), collapse = "")))
  for (i in seq_along(FLOORS)) {
    surv_rows[[length(surv_rows) + 1]] <<- data.frame(
      class = label, floor_pct = FLOORS[i],
      calls_total = nrow(sub),
      calls_surviving = sum(sub$pct_detected >= FLOORS[i]),
      pct_calls_surviving = pcts[i],
      genes_total = length(unique(sub$gene)),
      genes_surviving = gns[i],
      stringsAsFactors = FALSE
    )
  }
}

emit("all significant", matched)
for (cl in names(class_files)) {
  emit(cl, matched[matched$key %in% class_keys[[cl]], ])
}

say("")
say("Same sweep, by tissue")
say(sprintf("  %-26s %8s %s", "tissue", "calls",
            paste(sprintf("%7s", paste0(">=", FLOORS, "%")), collapse = "")))
for (tissue in sort(unique(matched$Tissue))) {
  sub <- matched[matched$Tissue == tissue, ]
  pcts <- sapply(FLOORS, function(fl) 100 * mean(sub$pct_detected >= fl))
  say(sprintf("  %-26s %8d %s", tissue, nrow(sub),
              paste(sprintf("%6.1f%%", pcts), collapse = "")))
}

worst <- matched[order(matched$pct_detected), ]
worst <- worst[seq_len(min(500, nrow(worst))), ]

say("")
say("The 25 significant calls with the lowest detection in their own cell type")
say(sprintf("  %-12s %-24s %-22s %6s %6s %7s %7s", "gene", "celltype", "tissue",
            "pct", "log2FC", "pct_HC", "pct_LAR"))
for (i in seq_len(min(25, nrow(worst)))) {
  w <- worst[i, ]
  say(sprintf("  %-12s %-24s %-22s %5.2f%% %6.2f %6.2f%% %6.2f%%",
              w$gene, substr(w$celltype, 1, 24), substr(w$Tissue, 1, 22),
              w$pct_detected, w$avg_log2FC, w$pct_detected_HC, w$pct_detected_LAR))
}
say("  pct_HC and pct_LAR separate the two cases a pooled floor cannot: a gene")
say("  off in BOTH arms is noise, one on in a single arm may be a real switch.")

matched$key <- NULL
write.csv(matched, file.path(OUT_DIR, "detection_rates.csv"), row.names = FALSE)
write.csv(do.call(rbind, surv_rows), file.path(OUT_DIR, "survival_by_floor.csv"),
          row.names = FALSE)
write.csv(worst, file.path(OUT_DIR, "worst_offenders.csv"), row.names = FALSE)
writeLines(report, file.path(OUT_DIR, "detection_floor_report.txt"))

message("")
message("  wrote ", file.path(OUT_DIR, "detection_rates.csv"), " (", nrow(matched), " rows)")
message("  wrote ", file.path(OUT_DIR, "survival_by_floor.csv"))
message("  wrote ", file.path(OUT_DIR, "worst_offenders.csv"))
message("  wrote ", file.path(OUT_DIR, "detection_floor_report.txt"))
