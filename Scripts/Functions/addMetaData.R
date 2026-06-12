addMetaData <- function(pbmc, metadata, id){
  infos <- colnames(metadata)
  for (info in infos){
    pbmc[[info]] <- metadata[[info]][metadata$sample==id]
  }
  return(pbmc)
}
