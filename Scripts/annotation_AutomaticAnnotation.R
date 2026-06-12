#chooseCRANmirror(graphics=FALSE, ind=39)
#install.packages("stringi")

suppressMessages(library(Seurat))
suppressMessages(library(SingleR))
suppressMessages(library(ggplot2))
suppressMessages(library(GSEABase))
suppressMessages(library(scmap))
suppressMessages(library(SingleCellExperiment))
suppressMessages(library(yaml))
suppressMessages(library(tidyverse))
suppressMessages(library(future))

#Write the remaining package versions to the PackageVersions_Annotation-File for Reproducability
packages <- c("Seurat","SingleR", "ggplot2", "GSEABase", "scmap", "SingleCellExperiment", "yaml", "tidyverse", "future")
lapply(packages, function(x) paste(x, packageVersion(x))) %>% write_lines("PackageVersions_Annotation.txt")

source("Scripts/Functions/AutomaticAnnotation.R")
source("Scripts/Functions/loadData.R")
source("Scripts/Functions/DimReductionClustering.R")

plan("multicore")
set.seed(42)

# If the method needs a reference dataset: prepare it
pbmc <- readRDS(snakemake@input[[1]])

config <- yaml.load_file(snakemake@params$config) 

method = snakemake@params$method #"SCMap"

if (method %in% c("SeurIntegration", "SingleR", "SCMap")){
  reference <- readRDS(file=config$automaticAnnotation$reference)
  reference@assays$RNA@key <- "rna_"  ## Solves problems with the normalization in this Seurat version
  CompleteEmbedding(reference, nDims =config$dimRedAndClust$nDims, npcs=config$dimRedAndClust$npcs, resolution = config$dimRedAndClust$resolution, EllbowPlotsFile = "Plots/Ellbowplot_Reference.png")
}

if (method == "SCMap"){
  pbmc <- CreateSCMAPAnnotation(pbmc, reference, config$automaticAnnotation$metaData)
  label = "scmap.labels"
} else if (method == "AUCell"){
  pbmc <- CreateAUCellAnnotation(pbmc, Tissue = config$automaticAnnotation$AUCell-Tissue)
  label = "AUCell.labels"
} else if (method == "SeurIntegration"){
  pbmc <- CreateIntAnnotation(pbmc, reference, config$automaticAnnotation$metaData)
  label = "SeuratIntegration"
} else if (method == "SingleR"){
  pbmc <- CreateSingleRAnnotation_cluster(pbmc, reference, config$automaticAnnotation$metaData, "seurat_clusters")
  label <- "SingleR.cluster.labels"
} else {stop(paste(method, "is not a valid choice for the Automatic Annotation Method! Please choose one of the following: SCMap, AUCell, SeurIntegration, SingleR", sep=" "))}

p <- DimPlot(pbmc, group.by = c(label))
ggsave(snakemake@output[[2]], p)

annotation <- data.frame(Cells = Cells(pbmc), Annotation = pbmc[[label]])


write.csv(annotation, snakemake@output[[1]])
