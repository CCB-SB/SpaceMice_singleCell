library(data.table)
library(aplot)
library(ggplot2)
library(patchwork)
library(stringr)
library(ggplotify)
source("Unknown_Rscripts/Plots_theme.R")

pw_cellCluster     <- tryCatch(read.csv("Analysis/ORA_cellCluster_Age.csv"),
                               error = function(e) data.frame())
cellgroup_specific <- tryCatch(read.csv("Analysis/Cellcluster_Specific_Age.csv"),
                               error = function(e) data.frame())

if (nrow(pw_cellCluster) == 0 || nrow(cellgroup_specific) == 0) {
  message("ORA_cellCluster_Age.csv or Cellcluster_Specific_Age.csv is empty — writing placeholder")
  for (out in snakemake@output) {
    pdf(out); plot.new()
    title("No cell-cluster ORA data for age analysis", cex.main = 0.9); dev.off()
  }
  quit(save = "no", status = 0)
}

################################################################################


# Pathways 

pw_cellCluster$gene <- as.list(strsplit(pw_cellCluster$geneID, '/'))
pw_cellCluster <- pw_cellCluster[!is.na(pw_cellCluster$group),]
cellgroup_specific <- cellgroup_specific[!is.na(cellgroup_specific$celltype_overview2),]


# Get df with information which gene is in which pathway
pw_plotting <- NA
for (i in 1:length(pw_cellCluster$ID)){
  genes <- pw_cellCluster$gene[i]
  df <- data.frame(gene = unlist(genes), 
                   pathway = rep(pw_cellCluster$Description[i], length(genes)), 
                   wordcloud = rep(pw_cellCluster$wordcloud[i], length(genes)))
  #df$pathway = pw_merged$Description[i]
  if (is.na(pw_plotting)[1]){pw_plotting <- df} else {pw_plotting <- rbind(pw_plotting, df)}
}

pw_plotting <- merge(pw_plotting, cellgroup_specific, by = "gene")
pw_plotting$pathway <- factor(pw_plotting$pathway, levels = unique(pw_plotting$pathway[order(pw_plotting$wordcloud)])) 
pw_plotting$gene <- factor(pw_plotting$gene, levels = unique(pw_plotting$gene[order(pw_plotting$wordcloud)])) 


get_CellCluster_PLot <- function(pw_plotting, ct, legend = T, nfeat = 20){
  pw_sub <- pw_plotting[pw_plotting$celltype_overview2 == ct,]
  if (nrow(pw_sub) == 0) return(ggplot() + theme_void())
  genes <- as.data.table(table(pw_sub$gene))
  genes <- genes$V1[order(genes$N, decreasing = T)][1:min(nfeat, nrow(genes))]
  pw_sub <- pw_sub[pw_sub$gene %in% genes,]
  if (nrow(pw_sub) == 0) return(ggplot() + theme_void())
  pw_sub$cluster_id <- paste(pw_sub$celltype, pw_sub$Tissue, sep = ", ")
  pw_sub$cluster_id <- str_replace_all(pw_sub$cluster_id, "_", " ")
  pw_sub$avg_log2FC.y[pw_sub$avg_log2FC.y > 2] <- 2
  pw_sub$avg_log2FC.y[pw_sub$avg_log2FC.y < -2] <- -2
  gene_order <- names(sort(tapply(pw_sub$avg_log2FC.y, as.character(pw_sub$gene), mean, na.rm = TRUE)))
  pw_sub$gene <- factor(pw_sub$gene, levels = gene_order)
  clust_order <- names(sort(tapply(pw_sub$avg_log2FC.y, as.character(pw_sub$cluster_id), mean, na.rm = TRUE), decreasing = TRUE))
  pw_sub$cluster_id <- factor(pw_sub$cluster_id, levels = clust_order)
  plot1 <- ggplot(pw_sub, aes(x = gene, y = cluster_id, fill = avg_log2FC.y)) +
    geom_point(shape = 21, size = 2, color = "grey30", stroke = 0.2) +
    theme_mouseonaut() +
    scale_fill_gradient2(low = "#4575b4", mid = "white", high = "#d73027",
                         midpoint = 0, limits = c(-2, 2),
                         breaks = c(-2, -1, 0, 1, 2),
                         labels = c("<=-2", "-1", "0", "1", ">=2")) +
    theme(axis.ticks.x    = element_blank(),
          axis.title.x    = element_blank(),
          axis.text.x     = element_blank(),
          axis.text.y     = element_text(size = 6),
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
  plot <- plot1 %>% insert_bottom(plot2, height = .5)
  return(plot)
}
get_CellCluster_PLot_legend <- function(pw_plotting){
  plot1 <- ggplot(pw_plotting, aes(x = gene, y = celltype, fill = avg_log2FC.y)) +
    geom_point(shape = 21) +
    scale_fill_gradient2(low = "#4575b4", mid = "white", high = "#d73027",
                         midpoint = 0, limits = c(-2, 2),
                         breaks = c(-2, -1, 0, 1, 2),
                         labels = c("<=-2", "-1", "0", "1", ">=2")) +
    theme_mouseonaut() +
    theme(legend.text     = element_text(size = 6),
          legend.title    = element_text(size = 7),
          legend.key.size = unit(3, "mm")) +
    labs(fill = "log2(fold-change)")
  return(get_legend(plot1))
}

p1 <- get_CellCluster_PLot(pw_plotting, "Immune Cell", legend = T, nfeat = 30)

#min(pw_plotting$avg_log2FC.y[pw_plotting$celltype_overview2 %in% c("Immune Cell", "Endothelial cell")])

#legend <- get_CellCluster_PLot_legend(pw_plotting)
#plot <- ggarrange(as.ggplot(p1),as.ggplot(p2),legend, widths = c(1,1,0.15),nrow = 1)#, ncol = 3)

save_plot(snakemake@output[[1]], as.ggplot(p1), width = 18.4, height = 10, units = "cm")


plots <- lapply(unique(pw_plotting$celltype_overview2)[!unique(pw_plotting$celltype_overview2) %in% c("Immune Cell")], function(ct) {
  tryCatch({
    pl <- get_CellCluster_PLot(pw_plotting, ct, legend = T)
    if (inherits(pl, "gg")) pl else as.ggplot(pl)
  }, error = function(e) { message("Skipping ", ct, ": ", conditionMessage(e)); ggplot() + theme_void() })
})
plots <- plots[!sapply(plots, is.null)]
if (length(plots) == 0) {
  p <- ggplot() + theme_void() + annotate("text", x = 0.5, y = 0.5, label = "No additional cell types with data")
} else {
  p <- wrap_plots(plots, nrow = min(4, length(plots)))
}
save_plot(snakemake@output[[2]], p, width = 18.4, height = 22.9, units = "cm")


