integrateData <- function(pbmc.list, k.weight=100){
  # if there are less than 100 cells, reduce the k.weight parameter
  if (k.weight < 100) print(paste('less than 100 cells, using alternative value for k.weight', k.weight, sep=''))
  # Get Integration Features and anchors
  features <- SelectIntegrationFeatures(object.list = pbmc.list)
  
  pbmc.list <- lapply(X = pbmc.list, FUN = function(x) {
    x <- ScaleData(x, features = features ,verbose = FALSE)
    x <- RunPCA(x, features = features ,verbose = FALSE)
  })

  pbmc.anchors <- FindIntegrationAnchors(object.list = pbmc.list, reduction = "cca", dims = 1:30)  #, anchor.features = features)
  # Only use the genes that occur in all samples
  all_genes <- lapply(pbmc.list, row.names) %>% Reduce(intersect, .) 
  # Integrate the data
  pbmc <- IntegrateData(anchorset = pbmc.anchors , dims = 1:20) # , k.weight=k.weight #, features.to.integrate = all_genes)
  
  DefaultAssay(pbmc) <- "integrated"
  pbmc
}



#features <- SelectIntegrationFeatures(object.list = obj.list)
#obj.list <- lapply(X = obj.list, FUN = function(x) {
#    x <- ScaleData(x, features = features, verbose = FALSE)#,vars.to.regress=("nCount_RNA"))
#    x <- RunPCA(x, features = features, verbose = FALSE)
#})
#anchors <- FindIntegrationAnchors(object.list = obj.list,  reduction = "cca",
#    dims = 1:30)
    
#mouse.integrated <- IntegrateData(anchorset = anchors, dims = 1:20)

#mouse.integrated <- ScaleData(mouse.integrated, verbose = FALSE)
#mouse.integrated <- RunPCA(mouse.integrated, verbose = FALSE)
#mouse.integrated <- RunUMAP(mouse.integrated, dims = 1:20)
