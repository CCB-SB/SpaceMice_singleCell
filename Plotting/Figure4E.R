library(ggplot2)
library(ComplexHeatmap)
library(dplyr)
library(ggrepel)
library(data.table)
#library(ggpubr)
library(stringr)
library(viridis)
#library(Seurat)
source("Unknown_Rscripts/Plots_theme.R")
Tissues <- snakemake@params$tissues
gene_sets <- snakemake@params$gene_sets
direction <- snakemake@params$direction
rank_method <- snakemake@params$rank_method
deg_method <- snakemake@params$deg_method
celltype_column <- snakemake@params$celltype_column
pw_collected <- NA

for (tissue in Tissues){
  f <- paste("Results/", tissue, "/Pathways/pathways_", deg_method, "_for_", celltype_column, "_preranked_", rank_method, "_", gene_sets, "_", direction, ".csv", sep = "")
  if (!file.exists(f)) next
  pw <- read.csv(f)
  if (nrow(pw) < 1) next
  # harmonise column names from gseapy output to match downstream code
  pw$X.Name        <- pw$term
  pw$contrast      <- sub("__.*", "", pw$comparison)
  pw$subset_group  <- sub(".*__", "", pw$comparison)
  pw$Regulation_direction <- ifelse(pw$direction == "up", 1, -1)
  pw$P.value       <- pw$fdr.q.val
  pw$Tissue <- tissue
  if (is.na(pw_collected)[1]) {pw_collected <- pw} else {pw_collected <- rbind(pw_collected, pw)}
}

assign_categories <- function(terms) {
  cats <- rep("", length(terms))
  cats[grepl("ribosom", terms, ignore.case = TRUE)] <- "Ribosome"
  cats[grepl("extracellular", terms, ignore.case = TRUE) | grepl("matrix", terms, ignore.case = TRUE)] <- "Extracellular"
  cats[grepl("immune", terms, ignore.case = TRUE)] <- "Immune"
  cats[grepl("migration", terms, ignore.case = TRUE)] <- "Migration"
  factor(cats, levels = c("", "Ribosome", "Extracellular", "Immune", "Migration"))
}

if (is.na(pw_collected)[1]) {
  message("No pathway files found for Figure4E — writing placeholder output")
  pdf(snakemake@output[[1]]); plot.new(); title("No data available"); dev.off()
  quit(save = "no", status = 0)
}

pw_collected <- pw_collected[pw_collected$P.value < 0.05, ]

pw_count <- pw_collected %>%
  group_by(X.Name, contrast, subset_group) %>%
  summarise(n_celltypes = n(), .groups = "drop")

pw_sp_gr1 <- pw_count[pw_count$contrast == "group_4vsgroup_9" & pw_count$subset_group == "HC",]
pw_sp_gr2 <- pw_count[pw_count$contrast == "group_4vsgroup_9" & pw_count$subset_group == "LAR",]

colors <- viridis(n = 4)
names(colors) <- c("Ribosome", "Immune", "Migration", "Extracellular")

if (nrow(pw_sp_gr1) > 0 && nrow(pw_sp_gr2) > 0) {
  data_to_plot <- merge(pw_sp_gr1, pw_sp_gr2, by = "X.Name") %>%
    add_count(n_celltypes.x, n_celltypes.y, name = "n_pathways") %>%
    mutate(text = assign_categories(str_to_lower(X.Name)))

  plot <- ggplot() +
    geom_point(data = data_to_plot[data_to_plot$text == "", ],
               aes(x = n_celltypes.x, y = n_celltypes.y, size = n_pathways),
               color = "gray") +
    geom_point(data = data_to_plot[data_to_plot$text != "", ],
               aes(x = n_celltypes.x, y = n_celltypes.y, color = text, size = n_pathways)) +
    xlab("No. occurrences of pathway\nin AGE") + ylab("No. occurrences of pathway\nin AGS") +
    theme_mouseonaut() +
    geom_abline(slope = 1, intercept =  0, linetype = "dashed", color = "gray") +
    geom_abline(slope = 1, intercept =  10, linetype = "dotted", color = "gray") +
    geom_abline(slope = 1, intercept = -10, linetype = "dotted", color = "gray") +
    scale_color_manual(values = colors, drop = FALSE) +
    scale_size(range = c(1, 3)) +
    labs(size = "No. of\npathways", color = "") +
    guides(size = guide_legend(order = 1), color = guide_legend(order = 2))

  save_plot(snakemake@output[[1]], plot, width = 8, height = 6, unit = "cm")
} else {
  pdf(snakemake@output[[1]]); plot.new(); title("No AGE/AGS data available"); dev.off()
}
