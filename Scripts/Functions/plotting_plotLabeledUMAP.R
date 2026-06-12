# Plot UMAP of the objet using the given labels on the data without a legend
plotAnnotation <- function(pbmc,labels, filename){
  Idents(pbmc) <- "label"
  pbmc[["label"]] <- labels 
  pbmc$label[pbmc$label==""] <- "NA"
  plot <- DimPlot(pbmc, reduction = "umap", group.by = "label", repel = FALSE)+ NoLegend()#ident
  plot <- LabelClusters(plot = plot, id = "label")
  ggplot2::ggsave(filename = filename, plot = plot, width=20)

}

#Plot UMAP of the object using the given labels with a legend
plotAnnotationWithLegend <- function(pbmc,labels, filename){
  Idents(pbmc) <- "label"
  pbmc[["label"]] <- labels 
  pbmc$label[pbmc$label==""] <- "NA"
  plot <- DimPlot(pbmc, reduction = "umap", group.by = "label", repel = FALSE)
  ggplot2::ggsave(filename = filename, plot = plot, width=20)
}

