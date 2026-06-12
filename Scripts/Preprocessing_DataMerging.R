#' DataMerging
#' 
#' Method: 
#' Merges the samples and performs dimensionality-reduction and clustering 
#'
#' Input: 
#' 1) The path to the list of pre-processed seurat objects
#' 2) the path to the config-file
#'
#' Output: 
#' The merged seurat object
#' 

suppressMessages(library(dplyr))
suppressMessages(library(Seurat))
suppressMessages(library(patchwork)) 
suppressMessages(library(ggplot2))
suppressMessages(library(yaml))
suppressMessages(library(tidyverse))
suppressMessages(library(future))

# Write the remaining package versions to the PackageVersions_Preprocessing-File for Reproducability
packages <- c("dplyr","ggplot2")
lapply(packages, function(x) paste(x, packageVersion(x))) %>% write_lines("PackageVersions_Preprocessing.txt", append = T)

source('Scripts/Functions/DimReductionClustering.R')

plan("multicore")
set.seed(42)

pbmcs <- readRDS(file =snakemake@input[[1]])
config <- yaml.load_file(snakemake@input$config) 

#### Merge all samples from one tissue ####

# Get the intersection of the variable features in the separate samples
if (DefaultAssay(pbmcs[[1]]) == "SCT") var_features <- Reduce(intersect, lapply(pbmcs, VariableFeatures))

print(config["ProjectName"])
# Merge the samples
pbmc <- base::merge(pbmcs[[1]], y= c(unlist(pbmcs[2:length(pbmcs)])), project = unlist(config["ProjectName"]))

# Define the Variable features of the nex combined object to be the interection of the variable features of each sample
if (DefaultAssay(pbmcs[[1]]) == "SCT") VariableFeatures(pbmc) <- var_features

# Calculate Embedding and Clustering of the new object
pbmc <- CompleteEmbedding(pbmc, nDims =config$dimRedAndClust$nDims, npcs=config$dimRedAndClust$npcs, resolution = config$dimRedAndClust$resolution, EllbowPlotsFile = snakemake@output[[2]], norm = unlist(config$normalization))

#### Save Result after before annotation ####
saveRDS(pbmc, file = snakemake@output[[1]])

