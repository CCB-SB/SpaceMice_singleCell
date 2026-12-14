library(ComplexHeatmap)
source("Scripts/Functions/Plots_theme.R")

all_degs           <- read.csv("Analysis/Age_Specific.csv")
celltype_specific  <- read.csv("Analysis/Celltype_Specific_Age.csv")
cellgroup_specific <- read.csv("Analysis/Cellcluster_Specific_Age.csv")
tissue_specific    <- read.csv("Analysis/Tissue_Specific_Age.csv")

if (length(unique(all_degs$gene)) == 0) {
  message("Age_Specific.csv has no genes — writing placeholder")
  pdf(snakemake@output[[1]], width = 4, height = 4)
  plot.new(); title("No age-specific DEGs found")
  dev.off()
} else {
  gene_list <- list(
    'all degs'                   = as.character(unique(all_degs$gene)),
    'cell type specific'         = as.character(unique(celltype_specific$gene)),
    'cell type cluster specific' = as.character(unique(cellgroup_specific$gene)),
    'tissue specific'            = as.character(unique(tissue_specific$gene))
  )

  m  <- make_comb_mat(gene_list)
  mt <- t(m)

  tryCatch(
    save_device_plot(snakemake@output[[1]], function() {
      draw(UpSet(mt,
        comb_order       = order(comb_size(m), decreasing = TRUE),
        top_annotation   = upset_top_annotation(mt,   gp = gpar(fill = "#a6bddb")),
        right_annotation = upset_right_annotation(mt, gp = gpar(fill = "#a6bddb")),
        column_names_rot = 45
      ))
    }, width = 4, height = 6),
    error = function(e) {
      message("UpSet failed: ", conditionMessage(e), " — writing placeholder")
      pdf(snakemake@output[[1]], width = 4, height = 4)
      plot.new(); title(paste("UpSet error:", conditionMessage(e)))
      dev.off()
    }
  )
}
