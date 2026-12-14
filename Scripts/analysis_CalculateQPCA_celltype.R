suppressPackageStartupMessages({
  library(Seurat)
  library(Biobase)
  library(pvca)
})

set.seed(42)

VARS <- c("age", "group")
THRESHOLD <- 0.75
CELLTYPE_COL <- "Overview_CellID"

DATA_ROOTS <- c(
  "/local/s8frgran/Space_Mice_SingleCell/data/data",
  "/home/friederike/Mounts/core4/local/s8frgran/Space_Mice_SingleCell/data/data"
)

under_snakemake <- exists("snakemake")

if (under_snakemake) {
  obj_file <- snakemake@input[[1]]
  out_file <- snakemake@output[[1]]
  tissue   <- snakemake@wildcards$Tissue
} else {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) < 1)
    stop("usage: Rscript --vanilla Scripts/analysis_CalculateQPCA_celltype.R <Tissue>")
  tissue <- args[1]
  cand <- file.path(DATA_ROOTS, tissue, "AnnotatedObject_cleaned_wAgeGroup.rds")
  hit  <- cand[file.exists(cand)]
  if (length(hit) == 0) stop("annotated object not found for ", tissue)
  obj_file <- hit[1]
  out_file <- file.path("Results", tissue, "QPCA_celltype_values.csv")
}

message("tissue: ", tissue)
message("object: ", obj_file)

object <- readRDS(obj_file)
if (!CELLTYPE_COL %in% colnames(object@meta.data))
  stop("no column '", CELLTYPE_COL, "' in meta.data")

pvca_for_celltype <- function(object, ct) {
  keep <- rownames(object@meta.data)[
    !is.na(object@meta.data[[CELLTYPE_COL]]) &
      object@meta.data[[CELLTYPE_COL]] == ct]
  if (length(keep) < 2) return(NULL)
  seur_obj <- subset(object, cells = keep)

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
message("cell types: ", length(cts))

rows <- list()
for (ct in cts) {
  r <- tryCatch(pvca_for_celltype(object, ct),
                error = function(e) {
                  message("  ", ct, ": failed (", conditionMessage(e), ")")
                  NULL
                })
  if (is.null(r)) { message("  ", ct, ": skipped"); next }
  message(sprintf("  %-44s age=%.3f  group=%.3f", ct, r$age, r$group))
  rows[[ct]] <- r
}

out <- if (length(rows)) do.call(rbind, rows) else
  data.frame(tissue = character(0), celltype = character(0),
             age = numeric(0), group = numeric(0))

dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
write.csv(out, out_file, row.names = FALSE)
message("wrote ", out_file, " (", nrow(out), " cell types)")
