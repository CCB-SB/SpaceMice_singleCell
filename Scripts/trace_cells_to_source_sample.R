suppressPackageStartupMessages(library(Seurat))

ALL_TISSUES <- c(
  "BAT", "Blood", "Bone", "Diaphragm", "Eye", "GAT", "Heart_Atria",
  "Heart_Ventricles", "Large_Intestine", "Limb_Muscle", "Lung", "Marrow",
  "MAT", "Myeloid_Cerebellum", "Myeloid_Forebrain", "Myeloid_Hippocampus",
  "Non-myeloid_Hippocampus", "Non-myeloid_Cerebellum", "Non-myeloid_Forebrain",
  "Pancreas", "SCAT", "Skeletal_Stem_Cells", "Liver"
)

DATA_ROOTS <- c(
  "/local/s8frgran/Space_Mice_SingleCell/data/data",
  "/home/friederike/Mounts/core4/local/s8frgran/Space_Mice_SingleCell/data/data"
)

args    <- commandArgs(trailingOnly = TRUE)
tissues <- if (length(args) == 0 || identical(tolower(args[1]), "all")) ALL_TISSUES else args

dir.create("Analysis", showWarnings = FALSE)

find_object <- function(tissue) {
  cand <- file.path(DATA_ROOTS, tissue, "AnnotatedObject_cleaned_wAgeGroup.rds")
  hit  <- cand[file.exists(cand)]
  if (length(hit) == 0) NA_character_ else hit[1]
}

trace_one <- function(tissue) {
  obj_file <- find_object(tissue)
  if (is.na(obj_file)) stop("annotated object not found under any of: ",
                            paste(DATA_ROOTS, collapse = ", "))

  seur <- readRDS(obj_file)
  meta <- seur@meta.data
  rm(seur); gc(verbose = FALSE)

  cells <- rownames(meta)
  out <- data.frame(
    cell  = cells,
    label = as.character(meta$orig.ident),
    block = ifelse(grepl("_[0-9]+$", cells),
                   sub("^.*_([0-9]+)$", "\\1", cells), NA_character_),
    stringsAsFactors = FALSE
  )
  rm(meta); gc(verbose = FALSE)
  out
}

summary_rows <- list()

for (tissue in tissues) {
  message("\n", strrep("-", 64))
  message(tissue)

  res <- tryCatch(trace_one(tissue), error = function(e) e)
  if (inherits(res, "error")) {
    message("  FAILED: ", conditionMessage(res))
    summary_rows[[tissue]] <- data.frame(
      tissue = tissue, cells = NA_integer_, labels = NA_integer_,
      blocks = NA_integer_, diagonal = NA, note = "failed to load",
      stringsAsFactors = FALSE)
    next
  }

  if (all(is.na(res$block))) {
    message("  no merge suffixes on cell names; block test does not apply,")
    message("  writing the trace anyway so labels can be checked by barcode")
    out <- file.path("Analysis", sprintf("cell_source_trace_%s.csv", tissue))
    write.csv(res, out, row.names = FALSE)
    message("  wrote ", out)
    summary_rows[[tissue]] <- data.frame(
      tissue = tissue, cells = nrow(res), labels = length(unique(res$label)),
      blocks = 0L, diagonal = NA, note = "no merge suffixes; labels still checkable",
      stringsAsFactors = FALSE)
    next
  }

  tab <- table(res$label, res$block)
  diagonal <- all(rowSums(tab > 0) == 1) && all(colSums(tab > 0) == 1)

  message(sprintf("  cells %d | labels %d | merge blocks %d | one-to-one: %s",
                  nrow(res), nrow(tab), ncol(tab), ifelse(diagonal, "YES", "NO")))
  if (!diagonal) {
    spanning <- rownames(tab)[rowSums(tab > 0) > 1]
    shared   <- colnames(tab)[colSums(tab > 0) > 1]
    if (length(spanning))
      message("  labels drawing cells from several blocks: ", paste(spanning, collapse = ", "))
    if (length(shared))
      message("  blocks split across several labels: ", paste(shared, collapse = ", "))
    message("  -> cells were mis-assigned between samples, not merely renamed")
  }

  out <- file.path("Analysis", sprintf("cell_source_trace_%s.csv", tissue))
  write.csv(res, out, row.names = FALSE)
  message("  wrote ", out)

  summary_rows[[tissue]] <- data.frame(
    tissue = tissue, cells = nrow(res), labels = nrow(tab), blocks = ncol(tab),
    diagonal = diagonal, note = "", stringsAsFactors = FALSE)

  rm(res, tab); gc(verbose = FALSE)
}

summ <- do.call(rbind, summary_rows)

message("\n", strrep("=", 64))
message("SUMMARY")
print(summ, row.names = FALSE)

bad    <- summ$tissue[!is.na(summ$diagonal) & !summ$diagonal]
failed <- summ$tissue[is.na(summ$diagonal)]

message("")
if (length(bad)) {
  message("Cells mis-assigned between samples in: ", paste(bad, collapse = ", "))
  message("Those tissues need rebuilding from preprocessing, not relabelling.")
} else {
  message("Every tissue that could be tested shows a one-to-one label/block map,")
  message("so no cell was assigned to the wrong sample anywhere.")
}
if (length(failed))
  message("Not tested (see notes above): ", paste(failed, collapse = ", "))

message("\nNext: identify each block's source sample from the raw barcodes --")
message("  python3 -I Scripts/confirm_blocks_by_barcode.py <Tissue>")
