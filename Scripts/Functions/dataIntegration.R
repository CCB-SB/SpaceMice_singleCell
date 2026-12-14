integrateData <- function(pbmc.list, k.weight=100){
  if (k.weight < 100) print(paste('less than 100 cells, using alternative value for k.weight', k.weight, sep=''))
  features <- SelectIntegrationFeatures(object.list = pbmc.list)
  
  pbmc.list <- lapply(X = pbmc.list, FUN = function(x) {
    x <- ScaleData(x, features = features ,verbose = FALSE)
    x <- RunPCA(x, features = features ,verbose = FALSE)
  })

  pbmc.anchors <- FindIntegrationAnchors(object.list = pbmc.list, reduction = "cca", dims = 1:30)
  all_genes <- lapply(pbmc.list, row.names) %>% Reduce(intersect, .) 
  pbmc <- IntegrateData(anchorset = pbmc.anchors , dims = 1:20)
  
  DefaultAssay(pbmc) <- "integrated"
  pbmc
}

    

