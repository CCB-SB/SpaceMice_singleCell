library(monocle3)
library(Seurat)
library(SeuratWrappers)
library(ggplot2)
library(dplyr)
library(patchwork)

set.seed(1234)



#Convert Seurat object to Monocle cell data set
seu <- readRDS(file=snakemake@input[[1]])

if (is.null(seu)) {
  message("Input is NULL placeholder (no cells for this group) — skipping trajectory analysis.")
  pdf(snakemake@output[[1]])
  plot.new()
  text(0.5, 0.5, "No cells for this group", cex = 1.5)
  dev.off()
  quit(status = 0)
}

cds <- as.cell_data_set(seu, assay="RNA")
fData(cds)$gene_short_name <- rownames(fData(cds))

#Clustering
cds <- cluster_cells(cds)

#Plot clusters and partitions
clusters.plot <- plot_cells(cds, color_cells_by="cluster", label_groups_by_cluster=FALSE, group_label_size=5, show_trajectory_graph=FALSE) + theme(legend.position="right")
partitions.plot <- plot_cells(cds, color_cells_by="partition", label_groups_by_cluster=FALSE, group_label_size=5, show_trajectory_graph=FALSE) + theme(legend.position="right")

#Trajectory inference
cds <- learn_graph(cds)
trajectory.plot <- plot_cells(cds, color_cells_by="manual_annotation", label_cell_groups=TRUE, label_leaves=FALSE, label_branch_points=FALSE, graph_label_size=1.5) + theme(legend.text=element_text(size=5), legend.position="bottom")

#Choose root cells
get_earliest_principal_node <- function(cds, prog_cell_type=snakemake@params[[1]]){
  cell_ids <- which(colData(cds)[, "manual_annotation"] == prog_cell_type)
  closest_vertex <-
  cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  closest_vertex <- as.matrix(closest_vertex[colnames(cds), ])
  root_pr_nodes <-
  igraph::V(principal_graph(cds)[["UMAP"]])$name[as.numeric(names
  (which.max(table(closest_vertex[cell_ids,]))))]
  root_pr_nodes
}

cds <- order_cells(cds, root_pr_nodes=get_earliest_principal_node(cds))

#Plot pseudotime
pseudotime.plot <- plot_cells(cds,
           color_cells_by = "pseudotime",
           label_cell_groups=FALSE,
           label_leaves=FALSE,
           label_branch_points=FALSE,
           graph_label_size=1.5)



pdf(file=snakemake@output[[1]])
clusters.plot
partitions.plot
trajectory.plot
pseudotime.plot
dev.off()