set.seed(42)
library(dplyr)
library(Seurat)
library(patchwork)
library(tidyverse)

packages <- c("Seurat","dplyr", "patchwork")
lapply(packages, function(x) paste(x, packageVersion(x))) %>% write_lines("PackageVersions_Annotation.txt", append = T)

source("Scripts/Functions/plotting_plotLabeledUMAP.R")

seur_obj <- readRDS(snakemake@input[[1]])

annotation <- read.csv(snakemake@input[[2]])
mapping <- as.data.frame(annotation)

print(head(seur_obj$orig.ident))
seur_obj[["manual_annotation"]] <- NA
for (sample in unique(mapping$ident)){
  mapping_sample <- mapping[mapping$ident == sample,]
  cells_seur_obj <- substring(Cells(seur_obj)[seur_obj$orig.ident == sample],0,16)
  cells_annotation <- substring(mapping_sample$cell,0,16)
  seur_obj$manual_annotation[seur_obj$orig.ident == sample] <- unlist(lapply(cells_seur_obj, function(x) if (x %in% cells_annotation) {mapping_sample$celltype[cells_annotation==x]} else {"none"}))
}

filename <- snakemake@output[[1]]
saveRDS(seur_obj, file =snakemake@output[[1]])

filename <- snakemake@output[[2]]
plotAnnotationWithLegend(seur_obj, seur_obj$manual_annotation, filename)

for (cl  in unique(seur_obj$seurat_clusters)) print(table(seur_obj$manual_annotation[seur_obj$seurat_clusters==cl]))

annotation <- data.frame(cell = Cells(seur_obj), celltype = seur_obj$manual_annotation, ident = seur_obj$orig.ident)
write.csv(annotation, snakemake@output[[3]])
