getProperties <- function(pbmc.list){
  
  list_of_idents <- c()
  list_of_percMT <- c()
  list_of_feat <- c()
  list_of_count <- c()
  
  for (pbmc in pbmc.list){
    pbmc[["percent.mt"]] <- PercentageFeatureSet(pbmc, pattern = "^mt-", assay = 'RNA');
    #print(head(pbmc@meta.data))
    ident <- levels(pbmc$orig.ident[[1]])
    if (is.null(ident)){ident <- (pbmc$orig.ident[[1]])}
    list_of_idents <- c(list_of_idents, rep(ident, length(pbmc$percent.mt)))
    list_of_percMT <- c(list_of_percMT, pbmc$percent.mt)
    list_of_feat <- c(list_of_feat, pbmc$nFeature_RNA)
    list_of_count <- c(list_of_count, pbmc$nCount_RNA)
    
  }
  data <- data.frame(idents= list_of_idents, percent.mt = list_of_percMT, nCount_RNA = list_of_count, nFeature_RNA = list_of_feat)
  data$idents <- as.factor(data$idents)
  
  return(data)
}

plotProperties <- function(pbmc.list, fileNameAppend){
  
  data <- getProperties(pbmc.list)
  
  p <- ggplot(data, aes(x=idents, y=percent.mt, fill=idents)) +
    geom_violin() +
    #geom_dotplot(binaxis='y', stackdir='center', dotsize=0.1)+
    scale_x_discrete(guide = guide_axis(angle = 45)) +
    geom_jitter(shape=16, position=position_jitter(0.2), size=0.05) +
    geom_hline(yintercept=5)+
    geom_hline(yintercept=10)
  filename <- paste(paste("Plots_Preprocessing/", Tissue, sep=""),paste("_PercMT_PerSample_", fileNameAppend, sep = ""), sep="")
  # print(filename)
  ggplot2::ggsave(filename = filename, plot = p, width=10)
  
  p <- ggplot(data, aes(x=idents, y=nCount_RNA, fill=idents)) +
    geom_violin() +
    #geom_dotplot(binaxis='y', stackdir='center', dotsize=0.1)+
    scale_x_discrete(guide = guide_axis(angle = 45)) +
    geom_jitter(shape=16, position=position_jitter(0.2), size=0.05)
  filename <- paste(paste("Plots_Preprocessing/", Tissue, sep=""),paste("_nCount_RNA_PerSample_", fileNameAppend, sep = ""), sep="")
  # print(filename)
  ggplot2::ggsave(filename = filename, plot = p, width=10)
  
  p <- ggplot(data, aes(x=idents, y=nFeature_RNA, fill=idents)) +
    geom_violin() +
    #geom_dotplot(binaxis='y', stackdir='center', dotsize=0.1)+
    scale_x_discrete(guide = guide_axis(angle = 45)) +
    geom_jitter(shape=16, position=position_jitter(0.2), size=0.05) +
    geom_hline(yintercept=200)+
    geom_hline(yintercept=2500)
  filename <- paste(paste("Plots_Preprocessing/", Tissue, sep=""),paste("_nFeature_RNA_PerSample_", fileNameAppend, sep = ""), sep="")
  # print(filename)
  ggplot2::ggsave(filename = filename, plot = p, width=10)
  
}
