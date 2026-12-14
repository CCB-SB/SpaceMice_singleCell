library(dplyr)
library(ggplot2)
library(ggrepel)
library(ggpubr)
library(RColorBrewer)
library(viridis)
library(lsa)
library(ComplexHeatmap)
library(circlize)
library(ggraph)
library(igraph)
library(data.table)

source("Scripts/Functions/Plots_theme.R")

W_CM <- 7.25 * 2.54
H_CM <- 9.00 * 2.54

colors <- fread("data/colors.csv", strip.white = FALSE)
color_v <- colors$Color
names(color_v) <- colors$ID

Tissues         <- snakemake@params$tissues
deg_method      <- snakemake@params$deg_method
celltype_column <- snakemake@params$celltype_column

dir.create(snakemake@output[[3]], showWarnings = FALSE, recursive = TRUE)

celltype_overview <- read.csv("data/Celltypes_Tissues.csv")

degs_collected <- NULL
for (tissue in Tissues) {
  f <- paste0("Results/", tissue, "/DEGs/de_", deg_method, "_for_", celltype_column, ".csv")
  if (!file.exists(f)) {
    stop("Expected input not found: ", f)
  }
  degs <- read.csv(f)
  if (nrow(degs) == 0) next
  degs$Tissue <- tissue
  degs_collected <- rbind(degs_collected, degs)
}
degs_collected <- degs_collected[degs_collected$contrast == "HCvsLAR" &
                                   degs_collected$subset_group == "4", ]

degs_collected$celltype_overview1 <- unlist(sapply(
  seq_len(nrow(degs_collected)),
  function(x) celltype_overview$Overview[
    celltype_overview$CellOntology_Name == degs_collected$celltype[x] &
    celltype_overview$tissue            == degs_collected$Tissue[x]][1]
))
degs_collected$celltype_overview2 <- unlist(sapply(
  seq_len(nrow(degs_collected)),
  function(x) celltype_overview$Overview2[
    celltype_overview$CellOntology_Name == degs_collected$celltype[x] &
    celltype_overview$tissue            == degs_collected$Tissue[x]][1]
))

degs_collected$Celltype_tissue <- paste(degs_collected$celltype, degs_collected$Tissue, sep = "~")

degs_matrix <- NULL
for (celltype in unique(degs_collected$Celltype_tissue)) {
  sub <- degs_collected[degs_collected$Celltype_tissue == celltype,
                        colnames(degs_collected) %in% c("avg_log2FC", "gene")]
  sub$rank <- NA
  sub$rank[order(sub$avg_log2FC, decreasing = TRUE)] <- seq_len(nrow(sub))
  sub <- sub[, colnames(sub) %in% c("rank", "gene")]

  if (is.null(degs_matrix)) {
    degs_matrix <- sub
    colnames(degs_matrix)[colnames(degs_matrix) == "rank"] <- celltype
  } else {
    degs_matrix <- merge(degs_matrix, sub, by = "gene", all = TRUE)
    colnames(degs_matrix)[colnames(degs_matrix) == "rank"] <- celltype
  }
}

degs_matrix[is.na(degs_matrix)] <- 0
degs_matrix <- as.matrix(degs_matrix[, -1])

similarity <- cosine(degs_matrix)
similarity_without_diag <- similarity
similarity_without_diag[similarity_without_diag == 1] <- 0
keep <- abs(apply(similarity_without_diag, 1, max, na.rm = TRUE)) > 0.3
message("Global filter: ", sum(!keep), " of ", length(keep),
        " cell-type~tissue entries removed (max sim ≤ 0.3); ", sum(keep), " kept")
similarity <- similarity[keep, keep]

cell_information <- data.frame(
  celltype = rownames(similarity),
  ct       = sapply(rownames(similarity), function(ct) degs_collected$celltype[degs_collected$Celltype_tissue == ct][1]),
  tissue   = sapply(rownames(similarity), function(ct) degs_collected$Tissue[degs_collected$Celltype_tissue == ct][1]),
  overview1 = sapply(rownames(similarity), function(ct) degs_collected$celltype_overview1[degs_collected$Celltype_tissue == ct][1]),
  overview2 = sapply(rownames(similarity), function(ct) degs_collected$celltype_overview2[degs_collected$Celltype_tissue == ct][1])
)

plot_similarity_plot <- function(similarity_subset, low_limit_sim = 0.5, forTissues = TRUE, title = "") {
  similarity_subset[similarity_subset < low_limit_sim] <- 0
  if (forTissues) {
    rownames(similarity_subset) <- gsub("~.*", "", rownames(similarity_subset))
    colnames(similarity_subset) <- gsub("~.*", "", colnames(similarity_subset))
  } else {
    rownames(similarity_subset) <- gsub(".*~", "", rownames(similarity_subset))
    colnames(similarity_subset) <- gsub(".*~", "", colnames(similarity_subset))
  }
  graph <- igraph::graph_from_adjacency_matrix(similarity_subset, weighted = TRUE,
                                               mode = "undirected", diag = FALSE)

  node_names  <- igraph::V(graph)$name
  node_colors <- color_v[node_names]
  node_colors[is.na(node_colors)] <- "gray70"
  names(node_colors) <- node_names

  ggraph(graph, layout = "linear", circular = TRUE) +
    geom_edge_arc(aes(color = weight, edge_width = abs(weight), alpha = abs(weight))) +
    geom_node_text(aes(label = name), angle = 0, hjust = -0.2, size = 8 / .pt) +
    geom_node_point(shape = 21, size = 4, aes(fill = name)) +
    theme_mouseonaut() +
    theme(axis.text  = element_blank(),
          axis.ticks = element_blank(),
          axis.title = element_blank(),
          panel.grid = element_blank()) +
    scale_edge_color_gradientn(name   = "Cosine similarity",
                               colours = c("lightgray", viridis(1)),
                               limits  = c(0.3, 1.0)) +
    scale_edge_width(range = c(0.5, 2.5), guide = "none") +
    scale_edge_alpha(guide  = "none") +
    scale_fill_manual(values = node_colors, guide = "none") +
    coord_fixed(xlim = c(-1.4, 1.4), ylim = c(-1.4, 1.4)) +
    ggtitle(title) +
    theme(plot.title = element_text(size = 7, hjust = 0.5))
}

tissues_to_include <- c("BAT", "Diaphragm", "Mammary", "SCAT")
tissues_to_include <- tissues_to_include[tissues_to_include %in% unique(cell_information$tissue)]

get_tissue_plot <- function(tissue) {
  sub <- similarity[!is.na(cell_information$tissue) & cell_information$tissue == tissue,
                    !is.na(cell_information$tissue) & cell_information$tissue == tissue]
  if (length(sub) <= 1) return(NULL)
  if (max(sub[sub != 1]) <= 0.3) return(NULL)
  plot_similarity_plot(sub, low_limit_sim = 0.3, forTissues = TRUE, title = tissue)
}

tissue_plots <- lapply(tissues_to_include, get_tissue_plot)
tissue_plots <- tissue_plots[!sapply(tissue_plots, is.null)]
if (length(tissue_plots) >= 1) {
  plot <- cowplot::plot_grid(plotlist = tissue_plots, nrow = 2, ncol = 2)
  save_plot(snakemake@output[[1]], plot, width = W_CM, height = H_CM, units = "cm")
} else {
  save_plot(snakemake@output[[1]], ggplot() + theme_void() + annotate("text",0.5,0.5,label="No tissue plots"),
            width = 9, height = 9, units = "cm")
}

message("Available overview1 groups after filter:")
print(sort(table(cell_information$overview1), decreasing = TRUE))
message("T cell entries after global filter: ",
        sum(cell_information$overview1 == "T cell", na.rm = TRUE))
avail_ct <- unique(cell_information$overview1[!is.na(cell_information$overview1)])
preferred <- c("T cell", "Macrophage", "Microglial cell", "B cell",
               "Fibroblast", "Progenitor/Stem cell", "NK cell")
celltypes_to_include <- preferred[preferred %in% avail_ct]
if (length(celltypes_to_include) == 0)
  celltypes_to_include <- names(sort(table(avail_ct), decreasing = TRUE))[1:min(4, length(avail_ct))]

get_celltype_plot <- function(ct) {
  sub <- similarity[!is.na(cell_information$overview1) & cell_information$overview1 == ct,
                    !is.na(cell_information$overview1) & cell_information$overview1 == ct]
  if (length(sub) <= 1) return(NULL)
  message("  ", ct, ": ", nrow(sub), " entries; max intra-sim = ",
          round(max(sub[sub != 1], na.rm = TRUE), 3))
  if (max(sub[sub != 1], na.rm = TRUE) <= 0.3) {
    message("    → skipped (max sim ≤ 0.3)")
    return(NULL)
  }
  plot_similarity_plot(sub, low_limit_sim = 0.3, forTissues = FALSE, title = ct)
}

ct_plot_single <- NULL
for (ct in celltypes_to_include) {
  ct_plot_single <- get_celltype_plot(ct)
  if (!is.null(ct_plot_single)) break
}
if (!is.null(ct_plot_single)) {
  save_plot(snakemake@output[[2]], ct_plot_single,
            width = W_CM / 2, height = H_CM / 2, units = "cm")
} else {
  save_plot(snakemake@output[[2]], ggplot() + theme_void() + annotate("text",0.5,0.5,label="No celltype plots"),
            width = 9, height = 9, units = "cm")
}

col_fun <- colorRamp2(c(0, 0.5, 1), c("blue", "white", "red"))

tis_colors <- color_v[unique(cell_information$tissue[!is.na(cell_information$tissue)])]
tis_colors[is.na(tis_colors)] <- "gray70"

ct2_vals   <- sort(unique(cell_information$overview2[!is.na(cell_information$overview2)]))
ct2_pal    <- setNames(
  colorRampPalette(RColorBrewer::brewer.pal(8, "Set2"))(length(ct2_vals)),
  ct2_vals)

tis_col_sub <- tis_colors[names(tis_colors) %in% cell_information$tissue]
row_ha <- rowAnnotation(
  `Cell type` = cell_information$overview2,
  Tissue      = cell_information$tissue,
  col         = list(`Cell type` = ct2_pal, Tissue = tis_col_sub),
  show_legend = c(TRUE, FALSE),
  annotation_name_gp = gpar(fontsize = 8)
)
col_ha <- HeatmapAnnotation(
  `Cell type` = cell_information$overview2,
  Tissue      = cell_information$tissue,
  col         = list(`Cell type` = ct2_pal, Tissue = tis_col_sub),
  show_legend = FALSE,
  annotation_name_gp = gpar(fontsize = 8)
)
sim_clean <- similarity
diag(sim_clean) <- NA
ht_full <- Heatmap(sim_clean, col = col_fun, name = "Cosine\nsimilarity",
                   show_row_names = FALSE, show_column_names = FALSE,
                   bottom_annotation = col_ha,
                   left_annotation  = row_ha,
                   cluster_rows = TRUE, cluster_columns = TRUE,
                   row_names_gp    = gpar(fontsize = 8),
                   column_names_gp = gpar(fontsize = 8),
                   row_title_gp    = gpar(fontsize = 8),
                   column_title_gp = gpar(fontsize = 0),
                   column_title    = "",
                   row_title       = "",
                   heatmap_legend_param = list(
                     title_gp  = gpar(fontsize = 8),
                     labels_gp = gpar(fontsize = 8)))
save_device_plot(snakemake@output[[4]], function() {
  draw(ht_full, merge_legend = TRUE)
}, width = 7.25 * 0.65, height = 7.25 * 0.65 * 0.8)

n <- nrow(similarity)
pairs_raw <- vector("list", n * (n - 1) / 2)
k <- 0L
for (i in seq_len(n - 1)) {
  for (j in seq(i + 1, n)) {
    same_ct     <- !is.na(cell_information$ct[i]) && !is.na(cell_information$ct[j]) &&
                   cell_information$ct[i] == cell_information$ct[j]
    same_tissue <- !is.na(cell_information$tissue[i]) && !is.na(cell_information$tissue[j]) &&
                   cell_information$tissue[i] == cell_information$tissue[j]
    if (same_ct && same_tissue) next
    grp <- if (same_ct)     "Same cell type\n(different tissue)"
           else if (same_tissue) "Same tissue\n(different cell type)"
           else                  "Different cell type\n& tissue"
    k <- k + 1L
    pairs_raw[[k]] <- data.frame(similarity = similarity[i, j], group = grp,
                                  stringsAsFactors = FALSE)
  }
}
pairs_df <- do.call(rbind, pairs_raw[seq_len(k)])

if (!is.null(pairs_df) && nrow(pairs_df) > 0) {
  pairs_df$group <- factor(pairs_df$group,
    levels = c("Different cell type\n& tissue",
               "Same cell type\n(different tissue)",
               "Same tissue\n(different cell type)"))
  levels(pairs_df$group) <- c("Between\nSample and\nCelltype",
                               "Within\nCelltype\nSimilarity",
                               "Within\nTissue\nSimilarity")

  p_box <- ggplot(pairs_df, aes(x = group, y = similarity, fill = group)) +
    geom_jitter(size = 0.3, alpha = 0.15, width = 0.15,
                color = "gray30", show.legend = FALSE) +
    geom_boxplot(width = 0.4, outlier.shape = NA, linewidth = 0.3,
                 fill = "white", color = "gray30") +
    scale_fill_manual(values = c("#2166ac","#74c476","#bdbdbd")) +
    theme_mouseonaut() +
    theme(legend.position  = "none",
          plot.title        = element_blank(),
          axis.title = element_text(size = 8),
          axis.text         = element_text(size = 8),
          axis.text.x       = element_text(angle = 0, hjust = 0.5, size = 8),
          aspect.ratio      = 1,
          legend.text       = element_text(size = 6),
          legend.key.size   = unit(2.5, "mm"),
          plot.margin       = margin(2, 3, 2, 2, "mm")) +
    xlab("") + ylab("Cosine similarity")

  save_plot(snakemake@output[[5]], p_box,
            width = W_CM * 0.35, height = H_CM / 2, units = "cm")
}

for (ct in unique(cell_information$overview1)[!is.na(unique(cell_information$overview1))]) {
  sub <- similarity[!is.na(cell_information$overview1) & cell_information$overview1 == ct,
                    !is.na(cell_information$overview1) & cell_information$overview1 == ct]
  sub[is.na(sub)] <- 0
  ct_name <- gsub("/", "_", ct)
  pdf(file.path(snakemake@output[[3]], paste0("Heatmap_celltype_", ct_name, ".pdf")), width = 20)
  print(Heatmap(sub, col = col_fun))
  dev.off()
}

for (tissue in unique(cell_information$tissue)[!is.na(unique(cell_information$tissue))]) {
  sub <- similarity[!is.na(cell_information$tissue) & cell_information$tissue == tissue,
                    !is.na(cell_information$tissue) & cell_information$tissue == tissue]
  sub[is.na(sub)] <- 0
  pdf(file.path(snakemake@output[[3]], paste0("Heatmap_tissue_", tissue, ".pdf")), width = 20)
  print(Heatmap(sub, col = col_fun))
  dev.off()
}

out6 <- snakemake@output[[6]]
dir.create(dirname(out6), recursive = TRUE, showWarnings = FALSE)
W_S15 <- 7.25
H_S15 <- 7.25 * 0.65 * 0.8
pdf(out6, width = W_S15, height = H_S15)
grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(
  nrow = 2, ncol = 2,
  widths  = grid::unit(c(0.65, 0.35), "npc"),
  heights = grid::unit(c(0.55, 0.45), "npc"))))
grid::pushViewport(grid::viewport(layout.pos.row = 1:2, layout.pos.col = 1))
grid::grid.text("A", x = grid::unit(2, "mm"), y = grid::unit(1, "npc") - grid::unit(2, "mm"),
                just = c("left", "top"), gp = grid::gpar(fontsize = 9, fontface = "bold"))
ComplexHeatmap::draw(ht_full, merge_legend = TRUE, newpage = FALSE)
grid::popViewport()
grid::pushViewport(grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
grid::grid.text("B", x = grid::unit(1, "mm"), y = grid::unit(1, "npc") - grid::unit(1, "mm"),
                just = c("left", "top"), gp = grid::gpar(fontsize = 9, fontface = "bold"))
if (exists("p_box") && !is.null(p_box))
  grid::grid.draw(ggplot2::ggplotGrob(p_box))
grid::popViewport()
grid::pushViewport(grid::viewport(layout.pos.row = 2, layout.pos.col = 2))
grid::grid.text("C", x = grid::unit(1, "mm"), y = grid::unit(1, "npc") - grid::unit(1, "mm"),
                just = c("left", "top"), gp = grid::gpar(fontsize = 9, fontface = "bold"))
if (!is.null(ct_plot_single))
  grid::grid.draw(ggplot2::ggplotGrob(ct_plot_single))
grid::popViewport()
grid::popViewport()
dev.off()
