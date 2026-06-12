#' DataIntegration
#' 
#' Method: 
#' Uses Seurat's data-integration method to merge the samples and performs 
#' dimensionality-reduction and clustering 
#'
#' Input: 
#' 1) The path to the list of pre-processed seurat objects
#' 2) the path to the config-file
#'
#' Output: 
#' The integrated seurat object
#' 

suppressMessages(library(dplyr))
suppressMessages(library(Seurat))
suppressMessages(library(patchwork))
suppressMessages(library(harmony))
suppressMessages(library(yaml))
suppressMessages(library(ggplot2))
suppressMessages(library(tidyverse))
#suppressMessages(library(future))

# Write the remaining package versions to the PackageVersions_Preprocessing-File for Reproducability
packages <- c("dplyr", "harmony", "ggplot2")
lapply(packages, function(x) paste(x, packageVersion(x))) %>% write_lines("PackageVersions_Preprocessing.txt", append = T)

source('Scripts/Functions/DimReductionClustering.R')
source('Scripts/Functions/dataIntegration.R')
set.seed(42)

#plan("multicore")

pbmcs <- readRDS(file =snakemake@input[[1]])
config <- yaml.load_file(snakemake@input$config) 

if (is.null(config$BatchCorrection)|
    is.null(config$BatchCorrection$Method)|
    is.null(config$BatchCorrection$Factors)){
  warning("No Batch-Correction performed on the data. Please check for Batch-Effects before proceeding!")
}

if (DefaultAssay(pbmcs[[1]]) == "SCT") var_features <- Reduce(intersect, lapply(pbmcs, VariableFeatures))

if (config$BatchCorrection$Method == "Harmony"){
  #### Merge all samples from one tissue and apply Batch-correction with Harmony ####
  pbmc <- base::merge(pbmcs[[1]], y= c(unlist(pbmcs[2:length(pbmcs)])), project = unlist(config["ProjectName"]))
  if (DefaultAssay(pbmcs[[1]]) == "SCT") VariableFeatures(pbmc) <- var_features
  pbmc <- CompleteEmbeddingHarmony(pbmc, config$BatchCorrection$Factors, nDims =config$dimRedAndClust$nDims, npcs=config$dimRedAndClust$npcs, resolution = config$dimRedAndClust$resolution, EllbowPlotsFile = snakemake@output[[2]], norm = unlist(config$normalization))
} else if (config$BatchCorrection$Method == "Integration"){
  #### Data integration of all samples from one tissue ####
  numCells <- lapply(pbmcs, ncol) # Get number of cells to define the maximal neighbor size for the integration
  k.weight = min(unlist(c(numCells,100)))
  if (k.weight < 100) {warning(paste("Sample size is below 100. Smallest sample only has", k.weight, "cells. This may lead to poor results for the embedding!"))}
  pbmc <- integrateData(pbmcs, k.weight = k.weight)
  if (DefaultAssay(pbmcs[[1]]) == "SCT") VariableFeatures(pbmc) <- var_features
  pbmc <- CompleteEmbedding(pbmc, nDims =config$dimRedAndClust$nDims, npcs=config$dimRedAndClust$npcs, resolution = config$dimRedAndClust$resolution, EllbowPlotsFile = snakemake@output[[2]], norm = unlist(config$normalization))
} else if (config$BatchCorrection$Method == "None"){
  #### Merge all samples from one tissue without Batch-Correction ####
  pbmc <- base::merge(pbmcs[[1]], y= c(unlist(pbmcs[2:length(pbmcs)])), project = unlist(config["ProjectName"]))
  if (DefaultAssay(pbmcs[[1]]) == "SCT") VariableFeatures(pbmc) <- var_features
  pbmc <- CompleteEmbedding(pbmc, nDims =config$dimRedAndClust$nDims, npcs=config$dimRedAndClust$npcs, resolution = config$dimRedAndClust$resolution, EllbowPlotsFile = snakemake@output[[2]], norm = unlist(config$normalization))
} else {stop(paste(config$BatchCorrection$Method, "is not a valid choice for a Batch-Correction Method. Pleace choose 'Harmony', 'Integration' or 'None'", sep=""))}


#### Save Result after before annotation ####
saveRDS(pbmc, file = snakemake@output[[1]])
