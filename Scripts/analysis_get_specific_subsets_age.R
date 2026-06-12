library(ComplexHeatmap)
library(circlize)
library(ggplot2)
library(data.table)
library(cowplot)

Tissues          <- snakemake@params$tissues
deg_method       <- snakemake@params$deg_method
celltype_column  <- snakemake@params$celltype_column

celltype_overview <- read.csv("data/Celltypes_Tissues.csv")

degs_unfiltered <- NA
for (tissue in Tissues){
  f <- paste("Results/", tissue, "/DEGs/de_", deg_method, "_for_", celltype_column, ".csv", sep = "")
  if (!file.exists(f)) next
  degs <- read.csv(f)
  if (nrow(degs) < 1) next
  degs$Tissue <- tissue
  if (is.na(degs_unfiltered)[1]) {degs_unfiltered <- degs} else {degs_unfiltered <- rbind(degs_unfiltered, degs)}
}
degs_unfiltered$comparison <- paste(degs_unfiltered$contrast, degs_unfiltered$subset_group, sep = "_")
degs_unfiltered$ID <- paste(degs_unfiltered$celltype, degs_unfiltered$Tissue, sep = " ")

degs_filtered <- degs_unfiltered[degs_unfiltered$comparison %in% c("group_4vsgroup_9_HC", "group_4vsgroup_9_LAR"),]
degs_filtered <- degs_filtered[abs(degs_filtered$avg_log2FC)>0.5 & degs_filtered$p_val_adj < 0.05,]

degs_filtered$celltype_overview1 <- NA
degs_filtered$celltype_overview2 <- NA
for (name in unique(degs_filtered$celltype)){
  for (tissue in unique(degs_filtered$Tissue[degs_filtered$celltype == name])){
    degs_filtered$celltype_overview1[degs_filtered$celltype == name & degs_filtered$Tissue == tissue] <- celltype_overview$Overview[celltype_overview$celltype == name & celltype_overview$tissue == tissue][1]
    degs_filtered$celltype_overview2[degs_filtered$celltype == name & degs_filtered$Tissue == tissue] <- celltype_overview$Overview2[celltype_overview$celltype == name & celltype_overview$tissue == tissue][1]
  }
}

degs_overlap <- merge( degs_filtered[degs_filtered$comparison == "group_4vsgroup_9_HC",],
                       degs_filtered[degs_filtered$comparison == "group_4vsgroup_9_LAR",], by = c("gene", "Tissue", "celltype", "celltype_overview2"), all.y = T)
degs_overlap$category.x[is.na(degs_overlap$category.x)] <- ""
degs_overlap$category.y[is.na(degs_overlap$category.y)] <- ""
degs_overlap <- degs_overlap[degs_overlap$category.x != degs_overlap$category.y,]

write.csv(degs_overlap, snakemake@output[[1]])

freq <- as.data.frame(table(degs_overlap$gene))
freq <- freq[freq$Freq ==1,]
degs_celltype <- degs_overlap[degs_overlap$gene %in% freq$Var1,]
write.csv(degs_celltype, snakemake@output[[2]])

freq <- as.data.frame(table(degs_overlap$gene))
degs_overlap_sup <- degs_overlap[degs_overlap$gene %in% freq$Var1[freq$Freq > 1],]
l <- lapply(unique(degs_overlap_sup$celltype_overview2), function(ct){
  unique(degs_overlap_sup$gene[degs_overlap_sup$celltype_overview2 == ct])
})
names(l) <- unique(degs_overlap_sup$celltype_overview2)
freq <- as.data.frame(table(unlist((l))))
freq <- freq[freq$Freq ==1,]
degs_overlap_sup <- degs_overlap_sup[degs_overlap_sup$gene %in% freq$Var1,]
l <- lapply(unique(degs_overlap_sup$celltype_overview2), function(ct){
  t <- as.data.frame(table(degs_overlap_sup$gene[degs_overlap_sup$celltype_overview2 == ct]))
  unique(as.character(t$Var1[t$Freq > 1]))
})
names(l) <- unique(degs_overlap_sup$celltype_overview2)
degs_cellcluster <- degs_overlap_sup[degs_overlap_sup$gene %in% unlist(l),]
write.csv(degs_cellcluster, snakemake@output[[3]])

freq <- as.data.frame(table(degs_overlap$gene))
degs_overlap_sup <- degs_overlap[degs_overlap$gene %in% freq$Var1[freq$Freq > 1],]
l <- lapply(unique(degs_overlap_sup$Tissue), function(ct){
  unique(as.character(degs_overlap_sup$gene[degs_overlap_sup$Tissue == ct]))
})
names(l) <- unique(degs_overlap_sup$Tissue)
freq <- as.data.frame(table(unlist((l))))
freq <- freq[freq$Freq ==1,]
degs_overlap_sup <- degs_overlap_sup[degs_overlap_sup$gene %in% freq$Var1,]
l <- lapply(unique(degs_overlap_sup$Tissue), function(ct){
  t <- as.data.frame(table(degs_overlap_sup$gene[degs_overlap_sup$Tissue == ct]))
  unique(as.character(t$Var1[t$Freq > 1]))
})
names(l) <- unique(degs_overlap_sup$Tissue)
degs_tissue <- degs_overlap_sup[degs_overlap_sup$gene %in% unlist(l),]
write.csv(degs_tissue, snakemake@output[[4]])
