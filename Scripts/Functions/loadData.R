loadReference <- function(filename, filename_metadata, Tissue=NA){
  print("Load Reference for Scmap")
  tm.droplet.matrix = readRDS(filename)
  tm.droplet.metadata = read_csv(filename_metadata)
  row.names(tm.droplet.metadata) = tm.droplet.metadata %>% pull(cell)
  
  ref <- CreateSeuratObject(counts = tm.droplet.matrix, project = "TabulaMuris")
  ref <- AddMetaData(ref, tm.droplet.metadata)

  annotated_cells = tm.droplet.metadata %>% filter(!is.na(cell_ontology_class)) %>% pull(cell)
  ref <- subset(ref, cells = annotated_cells)
  
  sce_ref <- Seurat::as.SingleCellExperiment(ref)
  if (!is.na(Tissue)){
    if (Tissue %in% colData(sce_ref)[["tissue"]]){
      sce_ref <- sce_ref[,colData(sce_ref)[["tissue"]]==Tissue]
    }
  }
  sce_ref <- addMetaData(sce_ref)
  return(sce_ref)
}

addMetaData <- function(sce){
  print("Add meta-data")
  counts <- assay(sce, "logcounts")
  logcounts(sce)<- counts
  colData(sce)$cell_type1 <- colData(sce)$label.fine
  rowData(sce)$feature_symbol <- rownames(sce)
  return(sce)
}

transformToSCE <- function(pbmc){
  print("Transform to SingleCellExperiment")
  DefaultAssay(pbmc) <- "RNA"
  assay <- DefaultAssay(object = pbmc)
  assays = list(
    counts = GetAssayData(object = pbmc, assay = assay, slot = "counts"),
    logcounts = GetAssayData(object = pbmc, assay = assay, slot = "data")
  )
  assays <- assays[sapply(X = assays, FUN = nrow) != 0]
  sce_pbmc <- SingleCellExperiment::SingleCellExperiment(assays = assays, colData = pbmc@meta.data)
  
  sce_pbmc <- addMetaData(sce_pbmc)
  sce_pbmc <- selectFeatures(sce_pbmc, suppress_plot = TRUE)
  return(sce_pbmc[!duplicated(rownames(sce_pbmc)), ])
}

getSampleList <- function(tissue){
  print("Get Sample List")
  dirs <- directory_list[unlist(lapply(directory_list ,function(y) grepl(tissue, y, fixed=TRUE)))]
  dirs <- lapply(dirs, function(x) paste(x ,'/outs/', sep=""))
  return(dirs)
}

getSampleListSeurat <- function(tissue, tissue.list, group.list){
  print("Get Sample List")
  dirs <- directory_list[unlist(lapply(directory_list ,function(y) grepl(tissue , y, fixed=TRUE)))]
  
  sample_information <- lapply(dirs, function(x) {
    id <- gsub("^.*?/cellranger/","",x)
    tissue <- tissue.list[unlist(lapply(tissue.list,function(y) grepl(y , x, fixed=TRUE)))]
    group <- group.list[unlist(lapply(group.list,function(y) grepl(y , x, fixed=TRUE)))]
    new("sample", id=id,tissue=tissue, group=group, NC = 0, RpC= 0, RpG = 0, GpC=0, NG=0, NRNA=0)
  })
  dirs <- lapply(dirs, function(x) paste(x ,'/outs/filtered_feature_bc_matrix/', sep=""))
  
  for (i in 1: length(dirs)){
    print(unlist(dirs)[i])
    if (!dir.exists(unlist(dirs)[i])){ dirs <- dirs[-i]; sample_information <- sample_information[-i]}
  }
  
  return(list(dirs, sample_information))
}

