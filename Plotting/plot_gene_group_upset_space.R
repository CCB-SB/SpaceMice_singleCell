library(ComplexHeatmap)
source("Scripts/Functions/Plots_theme.R")

all_degs           <- read.csv("Analysis/Space_Overlap.csv")
celltype_specific  <- read.csv("Analysis/Celltype_Specific_Space.csv")
cellgroup_specific <- read.csv("Analysis/Cellcluster_Specific_Space.csv")
tissue_specific    <- read.csv("Analysis/Tissue_Specific_Space.csv")

gene_list <- list(
  'all degs'                   = as.character(unique(all_degs$gene)),
  'cell type specific'         = as.character(unique(celltype_specific$gene)),
  'cell type cluster specific' = as.character(unique(cellgroup_specific$gene)),
  'tissue specific'            = as.character(unique(tissue_specific$gene))
)

m <- make_comb_mat(gene_list)

save_device_plot(snakemake@output[[1]], function() {
  draw(UpSet(m,
    comb_order       = order(comb_size(m), decreasing = TRUE),
    top_annotation   = upset_top_annotation(m,   gp = gpar(fill = "#a6bddb"),
                                            height = unit(1.2, "cm"),
                                            annotation_name_gp = gpar(fontsize = 6)),
    right_annotation = upset_right_annotation(m, gp = gpar(fill = "#a6bddb"),
                                              width = unit(1.2, "cm"),
                                              annotation_name_gp = gpar(fontsize = 6)),
    row_names_gp     = gpar(fontsize = 6)
  ), padding = unit(c(4, 2, 2, 2), "mm"))
}, width = 4.4, height = 2.0)
