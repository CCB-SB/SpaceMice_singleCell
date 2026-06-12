library(data.table)
library(Seurat)
source("Unknown_Rscripts/Plots_theme.R")
library(ggplot2)
library(dplyr)
library(viridis)
library(ggrepel)
library(scattermore)
library(stringr)
print("READ OBJECT")
#space_mice <- readRDS("/local/s8frgran/Space_Mice_SingleCell/data/data/Complete_Dataset/AnnotatedObject_cleaned_union_new.rds")
space_mice <- readRDS("/local/s8frgran/Space_Mice_SingleCell/data/data/Complete_Dataset/AnnotatedObject_cleaned_union_new_2.rds")
print(paste("Object loaded:", Sys.time()))
set.seed(42)
#space_mice <-  ScaleData(space_mice, vars.to.regress = "tissue")
#space_mice <- RunPCA(space_mice)

#space_mice <- FindNeighbors(space_mice, dims = 1:15)
#space_mice <- FindClusters(space_mice, resolution = 0.3)

#space_mice <- RunUMAP(space_mice, dims = 1:15, n.neighbors = 5, n.epochs = 3000, min.dist =  0.1, spread = 0.1)


#space_mice <- RunUMAP(space_mice,
#                      dims        = 1:15,
#                      n.neighbors = 30,
#                      n.epochs    = 500,
#                      min.dist    = 0.01,  # tighter within-cluster packing → more inter-cluster space
#                      spread      = 1.2
#                      # slightly more global spread
#)

#space_mice$age[space_mice$age == 4] <- 3
#space_mice$age[space_mice$age == 9] <- 8

print("START PLOTTING")
colors = fread("data/colors.csv", strip.white = F)
color_v = colors$Color
names(color_v) = colors$ID

#saveRDS(space_mice, snakemake@output[[1]])

cell_counts <- as.data.frame(table(space_mice$Overview_CellID))
cell_types_to_label <- cell_counts$Var1[cell_counts$Freq > 100]

# Extract all needed data from Seurat once — all plots built directly from this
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
    plot.margin  = margin(1, 1, 1, 1, "mm"),
    #axis.line    = element_blank(),
    #axis.ticks   = element_blank(),
    #axis.text    = element_blank(),
    #axis.title   = element_text(size = 6, color = "grey50"),
    #axis.title.x = element_text(hjust = 0.15),
    #axis.title.y = element_text(angle = 90, hjust = 0.15),
    panel.background = element_blank()
  )

# Filter cells for labeled plot — no subset() copy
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
  NoLegend() + umap_theme
save_plot(snakemake@output[[1]], plot, width = 5, height = 5)
print(paste("Plot 1 done:", Sys.time()))

print(paste("Plot 2 (tissue):", Sys.time()))
p2_df <- plot_df[sample(nrow(plot_df)), ]
tissue_labels <- setNames(
  gsub("Heart_|Myeloid_|Non-myeloid_", "", unique(p2_df$tissue)),
  unique(p2_df$tissue)
)
plot <- ggplot(p2_df, aes(x = UMAP_1, y = UMAP_2, color = tissue)) +
  geom_scattermore(pointsize = 3, pixels = c(1024, 1024), alpha = 0.3) +
  scale_color_manual(values = color_v, labels = tissue_labels) +
  umap_theme +
  theme(legend.text = element_text(size = 7),
        legend.key.size = unit(2.5, "mm"),
        legend.title = element_blank(), aspect.ratio = 1) +
  guides(color = guide_legend(ncol = 1))
save_plot(snakemake@output[[2]], plot, width = 9/2.54, height = 9/2.54)
print(paste("Plot 2 done:", Sys.time()))

print(paste("Plot 3 (age):", Sys.time()))
p3_df <- plot_df[sample(nrow(plot_df)), ]
plot <- ggplot(p3_df, aes(x = UMAP_1, y = UMAP_2, color = age)) +
  geom_scattermore(pointsize = 3, pixels = c(1024, 1024), alpha = 0.3) +
  scale_color_manual(values = viridis(2)) +
  umap_theme
save_plot(snakemake@output[[3]], plot, width = 5, height = 5)
print(paste("Plot 3 done:", Sys.time()))

print(paste("Plot 4 (group):", Sys.time()))
p4_df <- plot_df[sample(nrow(plot_df)), ]
plot <- ggplot(p4_df, aes(x = UMAP_1, y = UMAP_2, color = group)) +
  geom_scattermore(pointsize = 3, pixels = c(1024, 1024), alpha = 0.3) +
  scale_color_manual(values = c("yellow", "darkviolet")) +
  umap_theme
save_plot(snakemake@output[[4]], plot, width = 5, height = 5)
print(paste("Plot 4 done:", Sys.time()))

# Tissue-colored UMAP labeled by Overview_CellID
ct_centroids <- plot_df[!is.na(plot_df$CellID), ] %>%
  group_by(CellID) %>%
  summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2), .groups = "drop") %>%
  rename(CellType = CellID)

print(paste("Plot 5 (tissue + labels):", Sys.time()))
print(paste("ct_centroids rows:", nrow(ct_centroids)))
p5_df <- plot_df[sample(nrow(plot_df)), ]
plot <- ggplot(p5_df, aes(x = UMAP_1, y = UMAP_2, color = tissue)) +
  geom_scattermore(pointsize = 3, pixels = c(1024, 1024), alpha = 0.3) +
  scale_color_manual(values = color_v) +
  geom_text(data = ct_centroids,
            aes(x = UMAP_1, y = UMAP_2, label = CellType),
            size = 6 / .pt, fontface = "bold", inherit.aes = FALSE) +
  NoLegend() + umap_theme +
  theme(plot.margin = margin(3, 3, 3, 3, "mm"), legend.position = "none")
save_plot(snakemake@output[[5]], plot, width = 9/2.54, height = 8/2.54)
print(paste("Plot 5 done:", Sys.time()))
saveRDS(plot, snakemake@output[[6]])
