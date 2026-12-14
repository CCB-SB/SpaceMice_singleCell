suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(muscat)
  library(SingleCellExperiment)
  library(edgeR)
})

source("Scripts/Functions/DEG_analysis.R")

config          <- yaml::yaml.load_file(snakemake@params$config)
celltype_column <- snakemake@params$celltypes
deg_method      <- snakemake@params$deg_method
out_file        <- snakemake@output[[1]]

deg_file <- snakemake@input$degs
degs <- read.csv(deg_file)

is_pooled <- degs$contrast == "HCvsLAR" &
  (is.na(degs$subset_group) | degs$subset_group == "")
deg_genes <- unique(degs$gene[is_pooled])

always_genes <- config$PerMouse$always_export_genes
if (is.null(always_genes)) always_genes <- character(0)
always_genes <- unique(as.character(always_genes))

interaction_genes <- config$PerMouse$interaction_export_genes
if (is.null(interaction_genes)) interaction_genes <- character(0)
interaction_genes <- unique(as.character(interaction_genes))

genes <- union(union(deg_genes, always_genes), interaction_genes)

message(sprintf("%d genes differentially expressed in the pooled contrast",
                length(deg_genes)))
if (length(always_genes) > 0) {
  message(sprintf("%d always-exported gene(s): %s (%d not among the DEGs)",
                  length(always_genes), paste(always_genes, collapse = ", "),
                  length(setdiff(always_genes, deg_genes))))
}
if (length(interaction_genes) > 0) {
  message(sprintf("%d interaction-call gene(s) exported (%d not among the DEGs)",
                  length(interaction_genes),
                  length(setdiff(interaction_genes, deg_genes))))
}

if (length(genes) == 0) {
  message("No genes to export for this tissue — writing an empty table")
  write.csv(data.frame(gene = character(), celltype = character(),
                       sample_id = character(), logcpm = numeric(),
                       group = character(), n_cells = integer(),
                       covariate = character()),
            out_file, row.names = FALSE)
  quit(save = "no", status = 0)
}

pbmc <- readRDS(snakemake@input$object)

comparison       <- config$Comparisons$comp1
meta_data_column <- comparison$metadata
covariate_column <- comparison$block_column

res <- getPerMousePseudobulk(
  pbmc,
  meta_data_column = meta_data_column,
  celltype_column  = celltype_column,
  genes            = genes,
  covariate_column = covariate_column)

if (is.null(res) || nrow(res) == 0) {
  message("No cell type passed the aggregation filters — writing an empty table")
  res <- data.frame(gene = character(), celltype = character(),
                    sample_id = character(), logcpm = numeric(),
                    group = character(), n_cells = integer(),
                    covariate = character())
} else {
  message(sprintf("%d rows: %d genes x %d cell types x %d samples",
                  nrow(res), length(unique(res$gene)),
                  length(unique(res$celltype)), length(unique(res$sample_id))))
}

if (length(always_genes) > 0) {
  for (g in always_genes) {
    n_ct <- length(unique(res$celltype[res$gene == g]))
    message(sprintf("always-export %-10s %s",
                    g,
                    if (n_ct > 0) sprintf("detected in %d cell type(s)", n_ct)
                    else "NOT DETECTED in this tissue (failed min_cells / min_total_count)"))
  }
}

if (length(interaction_genes) > 0) {
  found <- intersect(interaction_genes, unique(res$gene))
  message(sprintf("interaction-export: %d of %d gene(s) detected in this tissue%s",
                  length(found), length(interaction_genes),
                  if (length(found)) paste0(": ", paste(found, collapse = ", ")) else ""))
}

write.csv(res, out_file, row.names = FALSE)
