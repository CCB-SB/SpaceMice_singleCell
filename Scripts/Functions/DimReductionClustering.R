
# Perform Normalization, Feature Selection and Scaling either with the separate Seurat methods or with the SCTransfrom function
NormalizationAndScaling <- function(pbmc, norm = "Default"){
  if(norm == "Default") {
    if (DefaultAssay(pbmc) == "RNA") pbmc <- NormalizeData(pbmc)
    if (DefaultAssay(pbmc)!= "SCT") pbmc <- FindVariableFeatures(pbmc)
    pbmc <- ScaleData(pbmc, verbose = FALSE)
  } else {
    pbmc <- SCTransform(pbmc)
  }
}

# Calculate an Embedding and clustering with harmony as batch-correction-method
CompleteEmbeddingHarmony <- function(pbmc, BatchFactors, nDims =30, npcs=100, resolution = 0.8, EllbowPlotsFile = "Plots/Ellbowplot.png", norm = "Default"){
  pbmc <- NormalizationAndScaling(pbmc, norm)
  pbmc <- RunPCA(pbmc,npcs=npcs)
  pbmc <- RunHarmony(pbmc, BatchFactors)
  pbmc <- FindNeighbors(pbmc, dims = 1:nDims)
  pbmc <- FindClusters(pbmc, resolution = resolution)
  RunUMAP(pbmc, dims = 1:nDims, reduction = "harmony")
  
  print(paste("Check the Ellbow-Plot at the following location if the dimensionality of the embedding fits your data:", EllbowPlotsFile))
  plot <- ElbowPlot(pbmc, reduction = "harmony", ndims = npcs)
  ggsave(plot, filename = EllbowPlotsFile)
  return(pbmc)
}

# Calculate an Embedding and clustering when NOT using harmony as batch-correction-method
CompleteEmbedding <- function(pbmc, nDims =30, npcs=100, resolution = 0.8, EllbowPlotsFile = "Plots/Ellbowplot.png", norm = "Default"){
  pbmc <- NormalizationAndScaling(pbmc, norm)
  pbmc <- RunPCA(pbmc,npcs=npcs)
  pbmc <- FindNeighbors(pbmc, dims = 1:nDims)
  pbmc <- FindClusters(pbmc, resolution = resolution)
  pbmc <- RunUMAP(pbmc, dims = 1:nDims)
  
  print(paste("Check the Ellbow-Plot at the following location if the dimensionality of the embedding fits your data:", EllbowPlotsFile))
  plot <- ElbowPlot(pbmc, reduction = "pca", ndims = npcs)
  ggsave(plot, filename = EllbowPlotsFile)
  return(pbmc)
}
