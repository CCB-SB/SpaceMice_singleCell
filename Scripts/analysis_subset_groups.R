library(Seurat)
library(yaml)

seu <- readRDS(file=snakemake@input[[1]])
DefaultAssay(seu) <- "RNA"

config <- yaml.load_file(snakemake@params$config) 

copmarison_name <- snakemake@params[[1]]
group <- snakemake@params[[2]]
meta_data_column <- config$Comparisons[[copmarison_name]]$metadata
if ("subset_group" %in% names(config$Comparisons[[copmarison_name]])){
  subset_group <- config$Comparisons[[copmarison_name]]$subset_group
  subset_col <- config$Comparisons[[copmarison_name]]$subset_column
} else {
  subset_group <- ""
  subset_col <- ""
}

print("Original seurat object:")
seu

print(group)
print(meta_data_column)

print(subset_group)
print(subset_col)

expr <- as.character(seu@meta.data[[meta_data_column]])

if (subset_group != "") {
  expr_subset <- as.character(seu@meta.data[[subset_col]])
  cell_idx <- which((expr == as.character(group)) & (expr_subset == as.character(subset_group)))
} else {
  cell_idx <- which(expr == as.character(group))
}

if (length(cell_idx) == 0) {
  message("No cells found for group=", group,
          if (subset_group != "") paste0(", subset_group=", subset_group) else "",
          " in tissue — writing NULL placeholder and skipping.")
  saveRDS(NULL, snakemake@output[[1]])
  quit(status = 0)
}

seu <- seu[, cell_idx]

print("Subsetted seurat object:")
seu

saveRDS(seu, snakemake@output[[1]])
