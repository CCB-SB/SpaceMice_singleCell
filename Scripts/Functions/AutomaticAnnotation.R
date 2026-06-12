## Contains Functions that are used in the annotation_AutomaticAnnotation.R file
# 


####################### SCMAP annotation ###########################

# Function that maps cells in the query dataset to the corresponding cell types in the reference dataset based on gene expression profiles
CalculateSCMAP <- function(sce_ref, sce_pbmc, meta_data_column){
  
  # selects informative genes that distinguish between different cell types in the reference dataset
  sce_ref <- selectFeatures(sce_ref, suppress_plot = FALSE)
  # indexes the reference dataset using teh informative genes
  sce_ref <- indexCell(sce_ref)
  
  # Project query to reference dataset and assign cell types based on scmap similarity scores
  scmapCell_results <- scmapCell(projection = sce_pbmc, index_list = list(metadata(sce_ref)$scmap_cell_index))
  scmapCell_clusters <- scmapCell2Cluster(scmapCell_results, list(as.character(colData(sce_ref)[[meta_data_column]])))
  
  return(scmapCell_clusters)
}

CreateSCMAPAnnotation <- function(pbmc, ref, meta_data_column){
  
  sce_ref <- transformToSCE(ref)
  
  #transform into singleCellExperiment
  sce_pbmc <- transformToSCE(pbmc)
  # Calculate the annotation
  scmapCell_clusters <- CalculateSCMAP(sce_ref, sce_pbmc, meta_data_column)
  
  #Assign annotation and confidence of the annotation
  pbmc[["scmap.labels"]] <- scmapCell_clusters$scmap_cluster_labs
  similarities <- scmapCell_clusters$scmap_cluster_siml
  pbmc[["scmap.confidence"]] <- scmapCell_clusters$scmap_cluster_siml
  
  return(pbmc)
}


####################### AUCell annotation #######################

CreateAUCellAnnotation <- function(pbmc, Tissue = "", Organism = "Mouse"){
  exp_data <- as.matrix(GetAssayData(object = pbmc, assay = DefaultAssay(object = pbmc), slot = "scale.data"))
  rownames(exp_data)= lapply(rownames(exp_data), toupper)
  
  # Read the reference database containing known marker-genes for each cell-type
  markerlist <- read.table("Scripts/CellTypeMarkers/Mouse_cell_markers_CellMarker.txt", header=TRUE, sep='\t', quote='')
  if (Tissue == "") markerlist <- markerlist[(markerlist$speciesType==Organism)&(markerlist$cellType=="Normal cell"),] else
    markerlist <- markerlist[(markerlist$speciesType==Organism)&(markerlist$cellType=="Normal cell")&(markerlist$tissueType==Tissue),]
  cellTypes <- unique(markerlist$cellName)
  
  # Create GeneSetCollection from the list of known cell type markers 
  geneLists<- lapply(cellTypes, function(type){
    markerColumns <- (toupper(markerlist$cellMarker[markerlist$cellName==type]))
    markers <- unique(unlist(lapply(markerColumns, function(line) gsub(" ", "", (strsplit(line, ",")[[1]])))))
    GeneSet(markers, setName=type)
  })
  geneSets <- GeneSetCollection(geneLists)
  
  # calculate the area under the curve (AUC) for each cell in the dataset, using the known cell type marker genes.
  cells_rankings <- AUCell::AUCell_buildRankings(t(t(exp_data)), nCores=1, plotStats=FALSE)
  cells_AUC <- AUCell::AUCell_calcAUC(geneSets, cells_rankings,aucMaxRank = ceiling(0.2 * nrow(cells_rankings)), verbose=TRUE)
  
  # extract the cell type with the highest confidence score for each cell based on the AUC results
  results <- t(assay(cells_AUC))
  pbmc[["AUCell.labels"]] <- colnames(results)[max.col(results,ties.method = "first")]
  pbmc[["AUCell.confidence"]] <- results[max.col(results,ties.method = "first")]
  
  return(pbmc)
}


#######################Annotation with Seurat Integration#######################

CreateIntAnnotation <- function(pbmc, reference, meta_data_column){
  anchors <- FindTransferAnchors(reference = reference, query = pbmc, dims = 1:30, reference.reduction = "pca")
  predictions <- TransferData(anchorset = anchors, refdata = as.vector(t(reference[[meta_data_column]])), dims = 1:30)
  pbmc[["SeuratIntegration"]] <- predictions$predicted.id
  return(pbmc)
}

#######################Annotation with SingleR on Cluster level#######################

CreateSingleRAnnotation_cluster <- function(pbmc, reference, meta_data_column, cluster_label){
  assay<- GetAssayData(pbmc, assay = "RNA", slot = "counts")
  # Calculate the annotation based on the reference dataset
  prediction <- SingleR(assay, ref=as.SingleCellExperiment(DietSeurat(reference)), labels=as.vector(t(reference[[meta_data_column]])), clusters=as.vector(t(pbmc[[cluster_label]])))
  pbmc[["SingleR.cluster.labels"]] <- NA
  pbmc$SingleR.cluster.labels <- lapply(as.vector(t(pbmc[[cluster_label]])), function(cluster) prediction$labels[rownames(prediction) == cluster]) 
  return(pbmc)
}
