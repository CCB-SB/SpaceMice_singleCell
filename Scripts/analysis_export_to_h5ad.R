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

obsm <- list()
if ("umap" %in% names(seu@reductions)) {
  obsm[["X_umap"]] <- unname(seu@reductions[["umap"]]@cell.embeddings)
} else {
  warning("No reduction named 'umap' in ", tissue,
          " -- obsm will be empty. Reductions present: ",
          paste(names(seu@reductions), collapse = ", "),
          immediate. = TRUE)
}

ad <- anndata$AnnData(
  X    = t(as.matrix(norm_data)),
  obs  = seu@meta.data,
  var  = data.frame(row.names = gene_names),
  obsm = if (length(obsm) > 0) obsm else NULL
)

dir.create(dirname(outfile), recursive = TRUE, showWarnings = FALSE)
ad$write_h5ad(outfile)

obsm_keys <- tryCatch(as.character(reticulate::py_to_r(ad$obsm$keys())),
                      error = function(e) NA_character_)
if (length(obsm) > 0 && !identical(obsm_keys, NA_character_) &&
    !("X_umap" %in% obsm_keys)) {
  warning("obsm['X_umap'] did not reach the AnnData object for ", tissue,
          " (keys present: ", paste(obsm_keys, collapse = ", "), ")",
          immediate. = TRUE)
}

message("Saved: ", outfile, " (", length(cell_names), " cells, ",
        length(gene_names), " genes; obsm requested: ",
        if (length(obsm) > 0) paste(names(obsm), collapse = ", ") else "none",
        "; obsm reported: ",
        if (identical(obsm_keys, NA_character_)) "not introspectable from R"
        else if (length(obsm_keys) > 0) paste(obsm_keys, collapse = ", ")
        else "none", ")")
