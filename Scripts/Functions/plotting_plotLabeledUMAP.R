plotAnnotation <- function(pbmc,labels, filename){
  Idents(pbmc) <- "label"
  pbmc[["label"]] <- labels 
  pbmc$label[pbmc$label==""] <- "NA"
  plot <- DimPlot(pbmc, reduction = "umap", group.by = "label", repel = FALSE)+ NoLegend()
  plot <- LabelClusters(plot = plot, id = "label")
  ggplot2::ggsave(filename = filename, plot = plot, width=20)

}

plotAnnotationWithLegend <- function(pbmc,labels, filename){
  Idents(pbmc) <- "label"
  pbmc[["label"]] <- labels 
  pbmc$label[pbmc$label==""] <- "NA"
  plot <- DimPlot(pbmc, reduction = "umap", group.by = "label", repel = FALSE)
  ggplot2::ggsave(filename = filename, plot = plot, width=20)
}

