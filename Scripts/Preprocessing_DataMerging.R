suppressMessages(library(dplyr))
suppressMessages(library(Seurat))
suppressMessages(library(patchwork)) 
suppressMessages(library(ggplot2))
suppressMessages(library(yaml))
suppressMessages(library(tidyverse))
suppressMessages(library(future))

packages <- c("dplyr","ggplot2")
lapply(packages, function(x) paste(x, packageVersion(x))) %>% write_lines("PackageVersions_Preprocessing.txt", append = T)

source('Scripts/Functions/DimReductionClustering.R')

plan("multicore")
set.seed(42)

pbmcs <- readRDS(file =snakemake@input[[1]])
config <- yaml.load_file(snakemake@input$config) 

if (DefaultAssay(pbmcs[[1]]) == "SCT") var_features <- Reduce(intersect, lapply(pbmcs, VariableFeatures))

print(config["ProjectName"])
pbmc <- base::merge(pbmcs[[1]], y= c(unlist(pbmcs[2:length(pbmcs)])), project = unlist(config["ProjectName"]))

if (DefaultAssay(pbmcs[[1]]) == "SCT") VariableFeatures(pbmc) <- var_features

pbmc <- CompleteEmbedding(pbmc, nDims =config$dimRedAndClust$nDims, npcs=config$dimRedAndClust$npcs, resolution = config$dimRedAndClust$resolution, EllbowPlotsFile = snakemake@output[[2]], norm = unlist(config$normalization))

saveRDS(pbmc, file = snakemake@output[[1]])

