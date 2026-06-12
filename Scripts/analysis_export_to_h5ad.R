library(Seurat)
library(reticulate)

use_python(Sys.which("python"), required = TRUE)
anndata <- import("anndata")

tissue  <- snakemake@wildcards[["Tissue"]]
infile  <- snakemake@input[[1]]
outfile <- snakemake@output[[1]]

message("Exporting ", tissue, " -> h5ad ...")

seu <- readRDS(infile)
DefaultAssay(seu) <- "RNA"

norm_data  <- GetAssayData(seu, layer = "data")
gene_names <- rownames(norm_data)
cell_names <- colnames(norm_data)

ad <- anndata$AnnData(
  X   = t(as.matrix(norm_data)),
  obs = seu@meta.data,
  var = data.frame(row.names = gene_names)
)

if ("umap" %in% names(seu@reductions)) {
  ad$obsm[["X_umap"]] <- unname(seu@reductions[["umap"]]@cell.embeddings)
}

dir.create(dirname(outfile), recursive = TRUE, showWarnings = FALSE)
ad$write_h5ad(outfile)

message("Saved: ", outfile, " (", length(cell_names), " cells, ", length(gene_names), " genes)")
