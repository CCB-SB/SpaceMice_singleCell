library(data.table)
library(Seurat)
source("Scripts/Functions/Plots_theme.R")
library(ggplot2)
library(dplyr)
library(viridis)
library(ggrepel)
library(scattermore)
library(stringr)
library(patchwork)
print("READ OBJECT")
space_mice <- readRDS("/local/s8frgran/Space_Mice_SingleCell/data/data/Complete_Dataset/AnnotatedObject_cleaned_union_new_2.rds")
print(paste("Object loaded:", Sys.time()))
set.seed(42)

print("START PLOTTING")
colors = fread("data/colors.csv", strip.white = F)
color_v = colors$Color
names(color_v) = colors$ID

cell_counts <- as.data.frame(table(space_mice$Overview_CellID))
cell_types_to_label <- cell_counts$Var1[cell_counts$Freq > 100]

print(paste("Building plot data frame:", Sys.time()))
umap_mat <- Embeddings(space_mice, "umap")
plot_df <- data.frame(
  UMAP_1 = umap_mat[, 1],
  UMAP_2 = umap_mat[, 2],
  CellID = as.character(space_mice$Overview_CellID),
  tissue = space_mice$tissue,
  age    = as.factor(space_mice$age),
  group  = space_mice$group,
  row.names = colnames(space_mice),
  stringsAsFactors = FALSE
)
print(paste("Plot data frame ready:", Sys.time()))

umap_theme <- theme_classic() +
  theme(
    plot.margin  = margin(0.5, 1, 0.5, 1, "mm"),
    panel.background = element_blank()
  )

umap_axis_labs <- labs(x = "UMAP 1", y = "UMAP 2")

valid_cells <- rownames(plot_df)[
  plot_df$CellID %in% as.character(cell_types_to_label) &
  !is.na(plot_df$UMAP_1) & !is.na(plot_df$UMAP_2) &
  !is.na(plot_df$CellID)
]
p1_df <- plot_df[valid_cells, ]
ct_centers <- p1_df %>%
  group_by(CellID) %>%
  summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2), .groups = "drop") %>%
  rename(CT = CellID)

print(paste("Plot 1 (CellID labeled):", Sys.time()))
plot <- ggplot(p1_df, aes(x = UMAP_1, y = UMAP_2, color = CellID)) +
  geom_scattermore(pointsize = 3, pixels = c(1024, 1024)) +
  geom_text(data = ct_centers, aes(x = UMAP_1, y = UMAP_2, label = CT),
            size = 6 / .pt, fontface = "bold", inherit.aes = FALSE) +
  NoLegend() + umap_theme + umap_axis_labs
save_plot(snakemake@output[[1]], plot, width = 5, height = 5)
print(paste("Plot 1 done:", Sys.time()))

print(paste("Plot 2 (tissue):", Sys.time()))
p2_df <- plot_df[sample(nrow(plot_df)), ]
tissue_labels <- setNames(
  gsub("Heart_|Myeloid_|Non-myeloid_", "", unique(p2_df$tissue)),
  unique(p2_df$tissue)
)
tissue_umap <- ggplot(p2_df, aes(x = UMAP_1, y = UMAP_2, color = tissue)) +
  geom_scattermore(pointsize = 3, pixels = c(2048, 2048), alpha = 0.3) +
  scale_color_manual(values = color_v, labels = tissue_labels) +
  umap_theme + umap_axis_labs +
  theme(legend.position = "none",
        aspect.ratio    = 1)

tissue_umap_only <- tissue_umap

legend_df <- data.frame(
  tissue = factor(names(tissue_labels), levels = names(tissue_labels)),
  UMAP_1 = NA_real_,
  UMAP_2 = NA_real_
)
tissue_legend <- ggplot(legend_df, aes(x = UMAP_1, y = UMAP_2, color = tissue)) +
  geom_point(size = 1.2, na.rm = TRUE) +
  scale_color_manual(values = color_v, labels = tissue_labels) +
  theme_void() +
  theme(legend.position      = "left",
        legend.justification = c(0, 0.5),
        legend.text          = element_text(size = 6),
        legend.key.size      = unit(2.2, "mm"),
        legend.title         = element_blank(),
        legend.margin        = margin(0, 0, 0, 0),
        legend.box.spacing   = unit(0, "mm"),
        plot.margin          = margin(0.5, 1, 0.5, 1, "mm")) +
  guides(color = guide_legend(ncol = 1, override.aes = list(size = 1.2, alpha = 1)))

tissue_panel <- tissue_umap_only + tissue_legend + plot_layout(widths = c(1, 0.1))

save_plot(snakemake@output[[2]], tissue_panel, width = 9/2.54, height = 7/2.54)
save_plot(snakemake@output[[7]], tissue_umap_only, width = 6.5/2.54, height = 6.5/2.54)
save_plot(snakemake@output[[8]], tissue_legend, width = 3.0/2.54, height = 7/2.54)
print(paste("Plot 2 done:", Sys.time()))

print(paste("Plot 3 (age):", Sys.time()))
p3_df <- plot_df[sample(nrow(plot_df)), ]
plot <- ggplot(p3_df, aes(x = UMAP_1, y = UMAP_2, color = age)) +
  geom_scattermore(pointsize = 3, pixels = c(1024, 1024), alpha = 0.3) +
  scale_color_manual(values = viridis(2)) +
  umap_theme + umap_axis_labs
save_plot(snakemake@output[[3]], plot, width = 5, height = 5)
print(paste("Plot 3 done:", Sys.time()))

print(paste("Plot 4 (group):", Sys.time()))
p4_df <- plot_df[sample(nrow(plot_df)), ]
plot <- ggplot(p4_df, aes(x = UMAP_1, y = UMAP_2, color = group)) +
  geom_scattermore(pointsize = 3, pixels = c(1024, 1024), alpha = 0.3) +
  scale_color_manual(values = c("yellow", "darkviolet")) +
  umap_theme + umap_axis_labs
save_plot(snakemake@output[[4]], plot, width = 5, height = 5)
print(paste("Plot 4 done:", Sys.time()))

ct_centroids <- plot_df[!is.na(plot_df$CellID), ] %>%
  group_by(CellID) %>%
  summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2), .groups = "drop") %>%
  rename(CellType = CellID)

print(paste("Plot 5 (tissue + labels):", Sys.time()))
print(paste("ct_centroids rows:", nrow(ct_centroids)))
p5_df <- plot_df[sample(nrow(plot_df)), ]
plot <- ggplot(p5_df, aes(x = UMAP_1, y = UMAP_2, color = tissue)) +
  geom_scattermore(pointsize = 3, pixels = c(2048, 2048), alpha = 0.3) +
  scale_color_manual(values = color_v) +
  geom_text(data = ct_centroids,
            aes(x = UMAP_1, y = UMAP_2, label = CellType),
            size = 6 / .pt, fontface = "bold", inherit.aes = FALSE) +
  NoLegend() + umap_theme + umap_axis_labs +
  theme(plot.margin = margin(0.5, 1, 0.5, 1, "mm"), legend.position = "none")
save_plot(snakemake@output[[5]], plot, width = 9/2.54, height = 8/2.54)
print(paste("Plot 5 done:", Sys.time()))
saveRDS(plot, snakemake@output[[6]])
