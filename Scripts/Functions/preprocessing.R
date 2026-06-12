removeContamination <- function(sc){ 
  sc = autoEstCont(sc)
  out = adjustCounts(sc)
  return(out)
}

removeOutliers <- function(){
  pbmc[["percent.mt"]] <- PercentageFeatureSet(pbmc, pattern = "^MT-")
  #plot Before status
  #plotFeatures(pbmc, 'a')
  subset(pbmc, subset = nFeature_RNA > 200 & nFeature_RNA < 5000 & percent.mt < 5)
  # plot after status
  #plotFeatures(pbmc, 'b')
  #return(pbmc)
}

plotFeatures <- function( name){
  name1 <- paste('plot1', paste(name,'.png', sep=''), sep='')
  name2 <- paste('plot2', paste(name,'.png', sep=''), sep='')
  png(file=name1)
  plot1a <- VlnPlot(pbmc, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
  dev.off()
  png(file=name2)
  plot1 <- FeatureScatter(pbmc, feature1 = "nCount_RNA", feature2 = "percent.mt")
  plot2 <- FeatureScatter(pbmc, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
  plot1 + plot2
  dev.off()
  return(plot1a, plot1, plot2)
}

removeDoublets <- function(){
  #sweep.res.list_pbmc <- paramSweep_v3(pbmc, PCs = 1:10, sct = TRUE)
  #sweep.stats_pbmc <- summarizeSweep(sweep.res.list_pbmc, GT = FALSE)
  #bcmvn_pbmc <- find.pK(sweep.stats_pbmc)
  
  annotations <- pbmc@meta.data$ClusteringResults
  
  ## Homotypic Doublet Proportion Estimate -------------------------------------------------------------------------------------
  homotypic.prop <- modelHomotypic(annotations)           ## ex: annotations <- seu_kidney@meta.data$ClusteringResults
  nExp_poi <- round(0.075*nrow(pbmc@meta.data))  ## Assuming 7.5% doublet formation rate - tailor for your dataset
  #nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop))
  
  doubletFinder_v3(pbmc, PCs = 1:10, pN = 0.25, pK = 0.09, nExp = nExp_poi, sct = TRUE)
  
  #return(pbmc)
}

printAndPlotMarkers <- function(pbmc){
  pbmc.markers %>%
    group_by(cluster) %>%
    top_n(n = 2, wt = avg_log2FC)
  
  top10 <- pbmc.markers %>%
    group_by(cluster) %>%
    top_n(n = 10, wt = avg_log2FC)
  png(file="plot5.png")
  DoHeatmap(pbmc, features = top10$gene) + NoLegend()
  dev.off()
}