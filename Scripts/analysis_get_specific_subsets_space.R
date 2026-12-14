source("Scripts/Functions/gene_frequency.R")

Tissues          <- snakemake@params$tissues
deg_method       <- snakemake@params$deg_method
celltype_column  <- snakemake@params$celltype_column

celltype_overview <- read.csv("data/celltype_info_updated.csv")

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

is_pooled_spaceflight <- degs_unfiltered$contrast == "HCvsLAR" &
  (is.na(degs_unfiltered$subset_group) | degs_unfiltered$subset_group == "")
degs_filtered <- degs_unfiltered[is_pooled_spaceflight, ]
degs_filtered <- degs_filtered[abs(degs_filtered$avg_log2FC)>0.5 & degs_filtered$p_val_adj < 0.05,]

if (nrow(degs_filtered) == 0) {
  stop("No pooled HCvsLAR rows found. Expected contrast 'HCvsLAR' with an ",
       "empty subset_group (comp1); check analysis.config.yaml Comparisons.")
}
message(sprintf("Pooled spaceflight contrast: %d significant gene x cell type rows, %d cell types",
                nrow(degs_filtered), length(unique(degs_filtered$ID))))

degs_filtered$celltype_overview1 <- NA
degs_filtered$celltype_overview2 <- NA
for (name in unique(degs_filtered$celltype)){
  for (tissue in unique(degs_filtered$Tissue[degs_filtered$celltype == name])){
    degs_filtered$celltype_overview1[degs_filtered$celltype == name & degs_filtered$Tissue == tissue] <- celltype_overview$Overview_CellID[celltype_overview$CellOntology_Name == name & celltype_overview$tissue == tissue][1]
    degs_filtered$celltype_overview2[degs_filtered$celltype == name & degs_filtered$Tissue == tissue] <- celltype_overview$Overview2[celltype_overview$CellOntology_Name == name & celltype_overview$tissue == tissue][1]
  }
}

degs_overlap <- degs_filtered

write.csv(degs_overlap, snakemake@output[[1]])

degs_celltype <- degs_overlap[degs_overlap$gene %in% genes_occurring_once(degs_overlap$gene),]
write.csv(degs_celltype, snakemake@output[[2]])

degs_overlap_sup <- degs_overlap[degs_overlap$gene %in% genes_occurring_multiple(degs_overlap$gene),]
l <- lapply(unique(degs_overlap_sup$celltype_overview2), function(ct){
  unique(degs_overlap_sup$gene[degs_overlap_sup$celltype_overview2 == ct])
})
names(l) <- unique(degs_overlap_sup$celltype_overview2)
degs_overlap_sup <- degs_overlap_sup[degs_overlap_sup$gene %in% genes_occurring_once(unlist((l))),]
l <- lapply(unique(degs_overlap_sup$celltype_overview2), function(ct){
  t <- as.data.frame(table(degs_overlap_sup$gene[degs_overlap_sup$celltype_overview2 == ct]))
  unique(as.character(t$Var1[t$Freq > 1]))
})
names(l) <- unique(degs_overlap_sup$celltype_overview2)
degs_cellcluster <- degs_overlap_sup[degs_overlap_sup$gene %in% unlist(l),]
write.csv(degs_cellcluster, snakemake@output[[3]])

degs_overlap_sup <- degs_overlap[degs_overlap$gene %in% genes_occurring_multiple(degs_overlap$gene),]
l <- lapply(unique(degs_overlap_sup$Tissue), function(ct){
  unique(as.character(degs_overlap_sup$gene[degs_overlap_sup$Tissue == ct]))
})
names(l) <- unique(degs_overlap_sup$Tissue)
degs_overlap_sup <- degs_overlap_sup[degs_overlap_sup$gene %in% genes_occurring_once(unlist((l))),]
l <- lapply(unique(degs_overlap_sup$Tissue), function(ct){
  t <- as.data.frame(table(degs_overlap_sup$gene[degs_overlap_sup$Tissue == ct]))
  unique(as.character(t$Var1[t$Freq > 1]))
})
names(l) <- unique(degs_overlap_sup$Tissue)
degs_tissue <- degs_overlap_sup[degs_overlap_sup$gene %in% unlist(l),]
write.csv(degs_tissue, snakemake@output[[4]])
