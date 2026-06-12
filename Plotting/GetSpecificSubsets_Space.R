library(ComplexHeatmap)
library(circlize)
library(ComplexHeatmap)
library(ggplot2)
library(data.table)
library(cowplot)

###############################################################################
##################### Get the tissue/ cell type specific signal ###############
degs_unfiltered <- NA
for (tissue in Tissues){
  degs <- read.csv(paste("Results/", tissue, "/DEGs/de_limma-voom_for_CellOntology_Name.csv", sep = ""))
  degs$Tissue <- tissue
  if (is.na(degs_unfiltered)[1]) {degs_unfiltered <- degs} else {degs_unfiltered <- rbind(degs_unfiltered, degs)}
}
degs_unfiltered$comparison <- paste(degs_unfiltered$contrast, degs_unfiltered$subset_group, sep = "_")
degs_unfiltered$ID <- paste(degs_unfiltered$celltype, degs_unfiltered$Tissue, sep = " ")

degs_filtered <- degs_unfiltered[degs_unfiltered$comparison %in% c("HCvsLAR_4", "HCvsLAR_9"),]
degs_filtered <- degs_filtered[abs(degs_filtered$avg_log2FC)>0.5 & degs_filtered$p_val_adj < 0.05,]

degs_filtered$celltype_overview1 <- NA
degs_filtered$celltype_overview2 <- NA
for (name in unique(degs_filtered$celltype)){
  for (tissue in unique(degs_filtered$Tissue[degs_filtered$celltype == name])){
    degs_filtered$celltype_overview1[degs_filtered$celltype == name & degs_filtered$Tissue == tissue] <- celltype_overview$Overview_CellID[celltype_overview$CellOntology_Name == name & celltype_overview$tissue == tissue][1]
    degs_filtered$celltype_overview2[degs_filtered$celltype == name & degs_filtered$Tissue == tissue] <- celltype_overview$Overview2[celltype_overview$CellOntology_Name == name & celltype_overview$tissue == tissue][1]
  }
}

degs_overlap <- merge( degs_filtered[degs_filtered$comparison == "HCvsLAR_4",], 
                       degs_filtered[degs_filtered$comparison == "HCvsLAR_9",], by = c("gene", "Tissue", "celltype", "category", "celltype_overview2"))

write.csv(degs_overlap, "Analysis/Space_Overlap.csv")

####### Cell type specific #####################################################
freq <- as.data.frame(table(degs_overlap$gene))
freq <- freq[freq$Freq ==1,]

degs_celltype <- degs_overlap[degs_overlap$gene %in% freq$Var1,]
write.csv(degs_celltype, "Analysis/Celltype_Specific_Space.csv")


####### Cell group specific ####################################################

# Filter out cell-type specific genes
freq <- as.data.frame(table(degs_overlap$gene))
degs_overlap_sup <- degs_overlap[degs_overlap$gene %in% freq$Var1[freq$Freq > 1],]

# Get genes that only occure in one cell cluster
l <- lapply(unique(degs_overlap_sup$celltype_overview2), function(ct){
  unique(degs_overlap_sup$gene[degs_overlap_sup$celltype_overview2 == ct])
})
names(l) <- unique(degs_overlap_sup$celltype_overview2)

freq <- as.data.frame(table(unlist((l))))
freq <- freq[freq$Freq ==1,]
degs_overlap_sup <- degs_overlap_sup[degs_overlap_sup$gene %in% freq$Var1,]

# Get genes that show up in more than one celltype in a cluster
l <- lapply(unique(degs_overlap_sup$celltype_overview2), function(ct){
  t <- as.data.frame(table(degs_overlap_sup$gene[degs_overlap_sup$celltype_overview2 == ct]))
  unique(as.character(t$Var1[t$Freq > 1]))
})
names(l) <- unique(degs_overlap_sup$celltype_overview2)

degs_cellcluster <- degs_overlap_sup[degs_overlap_sup$gene %in% unlist(l),]

write.csv(degs_cellcluster, "Analysis/Cellcluster_Specific_Space.csv")

####### Tissue specific ########################################################


# Filter out cell-type specific genes
freq <- as.data.frame(table(degs_overlap$gene))
degs_overlap_sup <- degs_overlap[degs_overlap$gene %in% freq$Var1[freq$Freq > 1],]

# Get genes that only occure in one tissue
l <- lapply(unique(degs_overlap_sup$Tissue), function(ct){
  unique(as.character(degs_overlap_sup$gene[degs_overlap_sup$Tissue == ct]))
})
names(l) <- unique(degs_overlap_sup$Tissue)

freq <- as.data.frame(table(unlist((l))))
freq <- freq[freq$Freq ==1,]
degs_overlap_sup <- degs_overlap_sup[degs_overlap_sup$gene %in% freq$Var1,]

# Get genes that show up in more than one celltype in a tissue
l <- lapply(unique(degs_overlap_sup$Tissue), function(ct){
  t <- as.data.frame(table(degs_overlap_sup$gene[degs_overlap_sup$Tissue == ct]))
  unique(as.character(t$Var1[t$Freq > 1]))
})
names(l) <- unique(degs_overlap_sup$Tissue)

degs_tissue <- degs_overlap_sup[degs_overlap_sup$gene %in% unlist(l),]
write.csv(degs_tissue, "Analysis/Tissue_Specific_Space.csv")
