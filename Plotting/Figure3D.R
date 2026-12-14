library(ggplot2)
library(aplot)
library(ggplotify)
library(patchwork)
library(data.table)
library(stringr)
source("Scripts/Functions/Plots_theme.R")

W_CM <- 7.25 * 2.54
H_CM <- 9.00 * 2.54

W_SUPP_CM <- 20.5

ct_theme <- theme(
  plot.title      = element_blank(),
  axis.title = element_text(size = 8),
  axis.text.x     = element_text(angle = 45, hjust = 1, size = 6, face = "italic"),
  axis.text.y = element_text(size = 6),
  strip.text      = element_text(size = 6),
  strip.background = element_rect(fill = "gray95", color = "gray70"),
  legend.text     = element_text(size = 6),
  legend.key.size = unit(2.5, "mm"),
  plot.margin     = margin(2, 3, 2, 2, "mm")
)
pw_cellCluster     <- tryCatch(read.csv("Analysis/ORA_cellCluster_Space.csv"),
                               error = function(e) data.frame())
cellgroup_specific <- tryCatch(read.csv("Analysis/Cellcluster_Specific_Space.csv"),
                               error = function(e) data.frame())

if (nrow(pw_cellCluster) == 0 || nrow(cellgroup_specific) == 0) {
  message("ORA_cellCluster_Space.csv or Cellcluster_Specific_Space.csv is empty — writing placeholder")
  for (out in snakemake@output) {
    pdf(out); plot.new()
    title("No cell-cluster ORA data for space analysis", cex.main = 0.9); dev.off()
  }
  quit(save = "no", status = 0)
}

pw_cellCluster$gene <- as.list(strsplit(pw_cellCluster$geneID, '/'))
pw_cellCluster <- pw_cellCluster[!is.na(pw_cellCluster$group),]
cellgroup_specific <- cellgroup_specific[!is.na(cellgroup_specific$celltype_overview2),]

pw_plotting <- NA
for (i in 1:length(pw_cellCluster$ID)){
  genes <- pw_cellCluster$gene[i]
  pathway_label <- str_trunc(pw_cellCluster$Description[i], 56)
  df <- data.frame(gene = unlist(genes),
                   pathway = rep(pathway_label, length(genes)),
                   wordcloud = rep(pw_cellCluster$wordcloud[i], length(genes)))
  if (is.na(pw_plotting)[1]){pw_plotting <- df} else {pw_plotting <- rbind(pw_plotting, df)}
}

pw_plotting <- merge(pw_plotting, cellgroup_specific, by = "gene")
pw_plotting$pathway <- factor(pw_plotting$pathway, levels = unique(pw_plotting$pathway[order(pw_plotting$wordcloud)])) 
pw_plotting$gene <- factor(pw_plotting$gene, levels = unique(pw_plotting$gene[order(pw_plotting$wordcloud)])) 

get_CellCluster_PLot <- function(pw_plotting, ct, legend = T){
  pw_sub <- pw_plotting[pw_plotting$celltype_overview2 == ct,]
  if (nrow(pw_sub) == 0) return(ggplot() + theme_void())
  genes <- as.data.table(table(pw_sub$gene))
  genes <- genes$V1[order(genes$N, decreasing = T)][1:min(35, nrow(genes))]
  pw_sub <- pw_sub[pw_sub$gene %in% genes,]
  if (nrow(pw_sub) == 0) return(ggplot() + theme_void())
  pw_sub$cluster_id <- paste(pw_sub$celltype, pw_sub$Tissue, sep = ", ")
  pw_sub$cluster_id <- str_replace_all(pw_sub$cluster_id, "_", " ")
  pw_sub$avg_log2FC[pw_sub$avg_log2FC > 2] <- 2
  pw_sub$avg_log2FC[pw_sub$avg_log2FC < -2] <- -2
  plot1 <- ggplot(pw_sub, aes(x = gene, y = celltype, fill = avg_log2FC)) +
    geom_point(shape = 21, size = 2, color = "grey30", stroke = 0.2) +
    facet_grid(str_replace(Tissue, "_", " ") ~ ., scales = "free", space = "free") +
    theme_mouseonaut() +
    scale_fill_gradient2(low = "#4575b4", mid = "white", high = "#d73027",
                         midpoint = 0, limits = c(-2, 2),
                         breaks = c(-2, -1, 0, 1, 2),
                         labels = c("<=-2", "-1", "0", "1", ">=2")) +
    theme(axis.ticks.x    = element_blank(),
          axis.title.x    = element_blank(),
          axis.text.x     = element_blank(),
          axis.text.y     = element_text(size = 6),
          strip.text.y    = element_text(angle = 0, size = 6),
          strip.background = element_rect(fill = "grey94", color = NA),
          plot.title      = element_blank(),
          legend.text     = element_text(size = 6),
          legend.title    = element_text(size = 7),
          legend.key.size = unit(3, "mm")) +
    ylab("") + labs(fill = "log2(fold-change)")
  if (!legend) plot1 <- plot1 + theme(legend.position = "none")
  plot2 <- ggplot(pw_sub, aes(x = gene, y = pathway, group = gene)) +
    geom_line(color = "grey70", linewidth = 0.3) +
    geom_point(size = 1.2, color = "grey20") +
    theme_mouseonaut() + xlab("") + ylab("") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6, face = "italic"),
          axis.text.y = element_text(size = 6))
  
  plot <- plot1 %>% insert_bottom(plot2, height = .6)
  return(plot)
}
get_CellCluster_PLot_legend <- function(pw_plotting){
  plot1 <- ggplot(pw_plotting, aes(x = gene, y = celltype, fill = avg_log2FC)) +
    geom_point(shape = 21) +
    scale_fill_gradient2(low = "#4575b4", mid = "white", high = "#d73027",
                         midpoint = 0, limits = c(-2, 2),
                         breaks = c(-2, -1, 0, 1, 2),
                         labels = c("<=-2", "-1", "0", "1", ">=2")) +
    theme_mouseonaut() +
    theme(legend.text     = element_text(size = 6),
          legend.title    = element_text(size = 7),
          legend.key.size = unit(3, "mm"), aspect.ratio = 1) +
    labs(fill = "log2(fold-change)")
  return(get_legend(plot1))
}

safe_panel <- function(pw_plotting, ct, legend = FALSE) {
  tryCatch(
    get_CellCluster_PLot(pw_plotting, ct, legend = legend),
    error = function(e) { message("Skipping ", ct, ": ", conditionMessage(e)); ggplot() + theme_void() }
  )
}

p1 <- safe_panel(pw_plotting, "Endothelial cell", legend = T)
legend_panel <- get_CellCluster_PLot_legend(pw_plotting)

save_plot(snakemake@output[[1]], as.ggplot(p1), width = W_CM, height = W_CM*0.9, units = "cm")

panel_weight <- function(ct) {
  sub <- pw_plotting[pw_plotting$celltype_overview2 == ct, ]
  if (nrow(sub) == 0) return(1)
  g    <- as.data.table(table(sub$gene))
  keep <- g$V1[order(g$N, decreasing = TRUE)][1:min(35, nrow(g))]
  sub  <- sub[sub$gene %in% keep, ]
  if (nrow(sub) == 0) return(1)
  n_rows <- length(unique(paste(sub$celltype, sub$Tissue)))
  n_pw   <- length(unique(as.character(sub$pathway)))
  n_rows + 0.6 * n_pw + 4
}

ct_others <- unique(pw_plotting$celltype_overview2)[
  !unique(pw_plotting$celltype_overview2) %in% c("Endothelial cell")]
raw     <- lapply(ct_others, function(ct) safe_panel(pw_plotting, ct, legend = TRUE))
kept    <- !sapply(raw, is.null)
ct_kept <- ct_others[kept]
plots   <- lapply(raw[kept], function(pl) tryCatch(as.ggplot(pl), error = function(e) ggplot() + theme_void()))
if (length(plots) == 0) {
  p <- ggplot() + theme_void() + annotate("text", x = 0.5, y = 0.5, label = "No additional cell types with data")
} else {
  p <- plot_grid(plotlist    = plots,
                 ncol        = 1,
                 rel_heights = vapply(ct_kept, panel_weight, numeric(1)),
                 labels      = panel_letters(first_panel_label("B"), length(plots)),
                 label_size  = 9)
}
save_plot(snakemake@output[[2]], p, width = W_SUPP_CM, height = H_CM, units = "cm")

