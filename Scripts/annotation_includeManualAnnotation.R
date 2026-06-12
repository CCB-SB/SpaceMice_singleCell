
#' Single-cell Preprocessing
#' 
#' Method: 
#' Includes the annotation to the seurat object
#'
#' Input: 
#' 1) The pre-processed and integrated/merged dataset as a seurat object
#' 2) Cell-type annotation file (.csv format with columns cell, sample, celltype)
#'
#' Output: 
#' The annotated seurat object
#' 

set.seed(42)
library(dplyr)
library(Seurat)
library(patchwork)
library(tidyverse)

#Write the remaining package versions to the PackageVersions_Annotation-File for Reproducability
packages <- c("Seurat","dplyr", "patchwork")
lapply(packages, function(x) paste(x, packageVersion(x))) %>% write_lines("PackageVersions_Annotation.txt", append = T)

source("Scripts/Functions/plotting_plotLabeledUMAP.R")

#Read Seurat Object from folder
seur_obj <- readRDS(snakemake@input[[1]])#file=snakemake@input[[1]])

#Read Cell-type mapping file from Folder
annotation <- read.csv(snakemake@input[[2]])
mapping <- as.data.frame(annotation)

print(head(seur_obj$orig.ident))
# Transfer annotation to seurat object
seur_obj[["manual_annotation"]] <- NA
for (sample in unique(mapping$ident)){
  mapping_sample <- mapping[mapping$ident == sample,]
  cells_seur_obj <- substring(Cells(seur_obj)[seur_obj$orig.ident == sample],0,16) # get only cellname without extension from the seurat object
  cells_annotation <- substring(mapping_sample$cell,0,16) # get cell names from annotation file
  seur_obj$manual_annotation[seur_obj$orig.ident == sample] <- unlist(lapply(cells_seur_obj, function(x) if (x %in% cells_annotation) {mapping_sample$celltype[cells_annotation==x]} else {"none"}))
}

filename <- snakemake@output[[1]]
# Save the annoated seurat object
saveRDS(seur_obj, file =snakemake@output[[1]])

# Create a UMAP-Plot of teh Manual Annotation
filename <- snakemake@output[[2]]
plotAnnotationWithLegend(seur_obj, seur_obj$manual_annotation, filename)

for (cl  in unique(seur_obj$seurat_clusters)) print(table(seur_obj$manual_annotation[seur_obj$seurat_clusters==cl]))

annotation <- data.frame(cell = Cells(seur_obj), celltype = seur_obj$manual_annotation, ident = seur_obj$orig.ident)
write.csv(annotation, snakemake@output[[3]])
