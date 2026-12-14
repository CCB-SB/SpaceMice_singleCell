suppressPackageStartupMessages({
  library(Seurat)
  library(Biobase)
  library(pvca)
})

set.seed(42)

TABLE  <- "Results/QPCA_Celltype_Tissue.csv"
BACKUP <- "Results/QPCA_Celltype_Tissue.prepatch.csv"
CELLTYPE_COL <- "Overview_CellID"
VARS <- c("age", "group")
THRESHOLD <- 0.75

DATA_ROOTS <- c(
  "/local/s8frgran/Space_Mice_SingleCell/data/data",
  "/home/friederike/Mounts/core4/local/s8frgran/Space_Mice_SingleCell/data/data"
)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1)
  stop("usage: Rscript --vanilla Scripts/recompute_celltype_pvca_tissue.R <Tissue>")
tissue <- args[1]

if (!file.exists(TABLE)) stop("missing ", TABLE)

obj_file <- {
  cand <- file.path(DATA_ROOTS, tissue, "AnnotatedObject_cleaned_wAgeGroup.rds")
  hit <- cand[file.exists(cand)]
  if (length(hit) == 0) stop("annotated object not found for ", tissue)
  hit[1]
}
message("object: ", obj_file)
message("table : ", TABLE)

old <- read.csv(TABLE, stringsAsFactors = FALSE)
old_rows <- old[old$tissue == tissue, , drop = FALSE]
message("\nexisting rows for ", tissue, ": ", nrow(old_rows))
if (nrow(old_rows))
  for (i in seq_len(nrow(old_rows)))
    message(sprintf("  %-40s age=%.3f  group=%.3f", old_rows$celltype[i],
                    old_rows$age[i], old_rows$group[i]))

object <- readRDS(obj_file)
if (!CELLTYPE_COL %in% colnames(object@meta.data))
  stop("no column '", CELLTYPE_COL, "' in meta.data; found: ",
       paste(colnames(object@meta.data), collapse = ", "))

pvca_for_celltype <- function(object, ct) {
  keep_cells <- rownames(object@meta.data)[
    !is.na(object@meta.data[[CELLTYPE_COL]]) &
      object@meta.data[[CELLTYPE_COL]] == ct]
  if (length(keep_cells) < 2) return(NULL)
  seur_obj <- subset(object, cells = keep_cells)

  if (length(unique(seur_obj$group)) < 2 ||
      length(unique(seur_obj$age)) < 2 ||
      length(unique(seur_obj$orig.ident)) < 5) return(NULL)

  Idents(seur_obj) <- "orig.ident"
  counts <- as.matrix(AverageExpression(seur_obj, assay = "RNA")$RNA)

  meta <- seur_obj@meta.data[, colnames(seur_obj@meta.data) %in%
                               c("orig.ident", "age", "group")]
  meta <- meta[!duplicated(meta), ]
  meta$orig.ident <- gsub("_", "-", meta$orig.ident)
  rownames(meta) <- meta$orig.ident
  meta <- meta[colnames(counts), , drop = FALSE]
  if (any(is.na(rownames(meta)))) return(NULL)

  input <- ExpressionSet(counts, phenoData = AnnotatedDataFrame(data = meta))
  res <- pvcaBatchAssess(input, VARS, THRESHOLD)

  out <- data.frame(tissue = tissue, celltype = ct, stringsAsFactors = FALSE)
  for (v in VARS) out[[v]] <- res$dat[1, res$label == v]
  out
}

cts <- unique(as.character(object@meta.data[[CELLTYPE_COL]]))
cts <- cts[!is.na(cts) & nzchar(cts)]
message("\ncell types in the object: ", length(cts))

new_rows <- list()
for (ct in cts) {
  r <- tryCatch(pvca_for_celltype(object, ct), error = function(e) {
    message("  ", ct, ": failed (", conditionMessage(e), ")"); NULL
  })
  if (is.null(r)) { message("  ", ct, ": skipped (eligibility)"); next }
  message(sprintf("  %-40s age=%.3f  group=%.3f", ct, r$age, r$group))
  new_rows[[ct]] <- r
}

if (!length(new_rows)) stop("no cell type in ", tissue, " met the eligibility rule; ",
                            "refusing to drop the existing rows silently")

new <- do.call(rbind, new_rows)

message("\nrows: ", nrow(old_rows), " replaced by ", nrow(new))
gained <- setdiff(new$celltype, old_rows$celltype)
lost   <- setdiff(old_rows$celltype, new$celltype)
if (length(gained)) message("  newly eligible: ", paste(gained, collapse = ", "))
if (length(lost))   message("  no longer eligible: ", paste(lost, collapse = ", "))

rest <- old[old$tissue != tissue, , drop = FALSE]
keep <- intersect(names(old), c("tissue", "celltype", VARS))
patched <- rbind(rest[, keep, drop = FALSE], new[, keep, drop = FALSE])
patched <- patched[order(patched$tissue, patched$celltype), , drop = FALSE]

if (!file.exists(BACKUP)) {
  file.copy(TABLE, BACKUP)
  message("\nkept the previous table as ", BACKUP)
}
write.csv(patched, TABLE, row.names = TRUE)
message("wrote ", TABLE, " (", nrow(patched), " rows)")

cond_gt_age <- sum(patched$group > patched$age)
message("\nunfiltered over the whole table: condition > age in ",
        cond_gt_age, " of ", nrow(patched))
message("NOTE: the sentence in the Results quotes the figure AFTER the design filter")
message("      (191 cell types, 140 of them). Re-run Scripts/generate_results_stats.R")
message("      to regenerate that pair, and rebuild Fig. 1F.")
