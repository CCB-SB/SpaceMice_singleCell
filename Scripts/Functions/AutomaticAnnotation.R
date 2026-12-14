CalculateSCMAP <- function(sce_ref, sce_pbmc, meta_data_column){
  
  sce_ref <- selectFeatures(sce_ref, suppress_plot = FALSE)
  sce_ref <- indexCell(sce_ref)
  
  scmapCell_results <- scmapCell(projection = sce_pbmc, index_list = list(metadata(sce_ref)$scmap_cell_index))
  scmapCell_clusters <- scmapCell2Cluster(scmapCell_results, list(as.character(colData(sce_ref)[[meta_data_column]])))
  
  return(scmapCell_clusters)
}

CreateSCMAPAnnotation <- function(pbmc, ref, meta_data_column){
  
  sce_ref <- transformToSCE(ref)
  
  sce_pbmc <- transformToSCE(pbmc)
  scmapCell_clusters <- CalculateSCMAP(sce_ref, sce_pbmc, meta_data_column)
  
  pbmc[["scmap.labels"]] <- scmapCell_clusters$scmap_cluster_labs
  similarities <- scmapCell_clusters$scmap_cluster_siml
  pbmc[["scmap.confidence"]] <- scmapCell_clusters$scmap_cluster_siml
  
  return(pbmc)
}

CreateAUCellAnnotation <- function(pbmc, Tissue = "", Organism = "Mouse"){
  exp_data <- as.matrix(GetAssayData(object = pbmc, assay = DefaultAssay(object = pbmc), slot = "scale.data"))
  rownames(exp_data)= lapply(rownames(exp_data), toupper)
  
  markerlist <- read.table("Scripts/CellTypeMarkers/Mouse_cell_markers_CellMarker.txt", header=TRUE, sep='\t', quote='')
  if (Tissue == "") markerlist <- markerlist[(markerlist$speciesType==Organism)&(markerlist$cellType=="Normal cell"),] else
    markerlist <- markerlist[(markerlist$speciesType==Organism)&(markerlist$cellType=="Normal cell")&(markerlist$tissueType==Tissue),]
  cellTypes <- unique(markerlist$cellName)
  
  geneLists<- lapply(cellTypes, function(type){
    markerColumns <- (toupper(markerlist$cellMarker[markerlist$cellName==type]))
    markers <- unique(unlist(lapply(markerColumns, function(line) gsub(" ", "", (strsplit(line, ",")[[1]])))))
    GeneSet(markers, setName=type)
  })
  geneSets <- GeneSetCollection(geneLists)
  
  cells_rankings <- AUCell::AUCell_buildRankings(t(t(exp_data)), nCores=1, plotStats=FALSE)
  cells_AUC <- AUCell::AUCell_calcAUC(geneSets, cells_rankings,aucMaxRank = ceiling(0.2 * nrow(cells_rankings)), verbose=TRUE)
  
  results <- t(assay(cells_AUC))
  pbmc[["AUCell.labels"]] <- colnames(results)[max.col(results,ties.method = "first")]
  pbmc[["AUCell.confidence"]] <- results[max.col(results,ties.method = "first")]
  
  return(pbmc)
}

CreateIntAnnotation <- function(pbmc, reference, meta_data_column){
  anchors <- FindTransferAnchors(reference = reference, query = pbmc, dims = 1:30, reference.reduction = "pca")
  predictions <- TransferData(anchorset = anchors, refdata = as.vector(t(reference[[meta_data_column]])), dims = 1:30)
  pbmc[["SeuratIntegration"]] <- predictions$predicted.id
  return(pbmc)
}

CreateSingleRAnnotation_cluster <- function(pbmc, reference, meta_data_column, cluster_label){
  assay<- GetAssayData(pbmc, assay = "RNA", slot = "counts")
  prediction <- SingleR(assay, ref=as.SingleCellExperiment(DietSeurat(reference)), labels=as.vector(t(reference[[meta_data_column]])), clusters=as.vector(t(pbmc[[cluster_label]])))
  pbmc[["SingleR.cluster.labels"]] <- NA
  pbmc$SingleR.cluster.labels <- lapply(as.vector(t(pbmc[[cluster_label]])), function(cluster) prediction$labels[rownames(prediction) == cluster]) 
  return(pbmc)
}
