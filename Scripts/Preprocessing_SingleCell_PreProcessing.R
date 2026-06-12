
#' Single-cell Preprocessing
#' 
#' Method: 
#' Performs the necessary preprocessing steps for single-cell data inclusing: 
#' 1) Use soupX to remove ambient cell-free contamination
#' 2) Filter low-quality cells using user-defined parameters
#' 3) Use doubletFinder to remove doublets from the data
#'
#' Input: 
#' 1) The name of the tissue that is processed
#' 2) The directory that contains the cellranger outputs of all samples
#' 3) A file containing all sample information
#' 4) A config file defining all parameters for the pre-processing
#'
#' Output: 
#' A list containing all pre-processed objects from one group/tissue
#' 

suppressMessages(library(Seurat))
suppressMessages(library(patchwork))
suppressMessages(library(tidyverse))
suppressMessages(library(cluster))
suppressMessages(library(yaml))
suppressMessages(library(future))

packages <- c("Seurat","patchwork","tidyverse","cluster","yaml", "future")


#Load the pre-processing config file
ConfigFile = snakemake@input$config
config <- yaml.load_file(ConfigFile) 

if (config$Preprocessing$soupXandDoubletFinder == T) {
  suppressMessages(library(DoubletFinder))
  suppressMessages(library(SoupX))
  suppressMessages(library(SingleCellExperiment))
  
  # Write the loaded package versions to the PackageVersions_Preprocessing-File for Reproducability
  packages <- c(packages, "DoubletFinder", "SoupX",  "SingleCellExperiment")
  lapply(packages, function(x) paste(x, packageVersion(x))) %>% write_lines("PackageVersions_Preprocessing.txt")
} else {
  library(SeuratDisk)
  
  # Write the loaded package versions to the PackageVersions_Preprocessing-File for Reproducability
  packages <- c(packages, "SeuratDisk")
  lapply(packages, function(x) paste(x, packageVersion(x))) %>% write_lines("PackageVersions_Preprocessing.txt")
}

source('Scripts/Functions/DoubletFinder.R')
source('Scripts/Functions/loadData.R')
source('Scripts/Functions/performSoupX.R')
source("Scripts/Functions/addMetaData.R")

set.seed(42)
plan("multicore")

# loadData ---------------------------------------------------------------------

#Get meta-data
Sample_Info_Dir = snakemake@input$metaData
sample_information <- as.data.frame(read.csv(Sample_Info_Dir))

#Load the pre-processing config file
ConfigFile = snakemake@input$config
config <- yaml.load_file(ConfigFile) 

# Get all directories for this one tissue
dirs <- sample_information$paths
# Extract the sample IDs from the directories
ids <- sample_information$sample



if (config$Preprocessing$soupXandDoubletFinder == T) {
  
  #### Load samples and remove empty samples ####
  pbmcs <- lapply(dirs, function(x) if (dir.exists(x)) load10X(x) )
  pbmcs = pbmcs[!sapply(pbmcs, is.null)]
  
  
  # SoupX ------------------------------------------------------------------------
  #### Remove ambient RNA content using soupX ####
  pbmcs <- lapply(pbmcs, function(pbmc){
    if (!is.null(config$Preprocessing$soupX_genes)) {
      igGenes=config$Preprocessing$soupX_genes # Manually define Genes to use if automatic methods fails
    }
    performSoupX(pbmc , igGenes = igGenes) # Run with automatic estimation of the contamination fraction
  })

  # Capture contamination fractions before they are lost in CreateSeuratObject
  contamination_fracs <- sapply(pbmcs, function(m)
    tryCatch(attr(m, "contamination_fraction"), error = function(e) NA_real_))
  names(contamination_fracs) <- ids

  #### Transform samples into seurat objects ####
  pbmcs <- lapply(c(1:length(pbmcs)), function(i){
    pbmc <- CreateSeuratObject(pbmcs[[i]], project= ids[i]);
    pbmc <- addMetaData(pbmc, sample_information, ids[i])
    pbmc$soupx_contamination_frac <- contamination_fracs[ids[i]]
    return(pbmc)
  })
  
} else {
  
  pbmcs <- lapply(c(1:nrow(sample_information)), function(i)  {
    directory <- sample_information$paths[i] #paste(path, x, "DF_scTransform_seuratv4_3_0.h5Seurat", sep="/")
    seur_obj <- LoadH5Seurat(directory)
    seur_obj$orig.ident <- sample_information$sample[i]
    seur_obj
  })
  
  #### Transform samples into seurat objects ####
  pbmcs <- lapply(pbmcs, function(x){
    #pbmc <- CreateSeuratObject(pbmcs[[i]], project= ids[i]);
    x <- addMetaData(x, sample_information, x$orig.ident[1])
    return(x)
  })
}

# Filtering --------------------------------------------------------------------
pbmcs = pbmcs[!sapply(pbmcs, is.null)]
pbmcs <- lapply(pbmcs, function(x) if (ncol(x)>=config$filtering$min_number_cells){return(x)} else {print("One sample removed"); return(NULL)})
pbmcs = pbmcs[!sapply(pbmcs, is.null)]


print("Before Filtering")
print(pbmcs)
#### Filtering ####
# remove cells with too few or many features and with more than a defined limit of mitochondrial RNA
pbmcs <- lapply(pbmcs, function(x) {
  x[["percent.mt"]] <- PercentageFeatureSet(x, pattern = "^mt-");
  tryCatch({subset(x, subset = nFeature_RNA > config$filtering$min_features & nFeature_RNA < config$filtering$max_features & percent.mt < config$filtering$mt_RNA)},error= function(e) NULL)
})

pbmcs = pbmcs[!sapply(pbmcs, is.null)]
print("After filtering")
print(pbmcs)

#### Remove samples with less than 50 cells ####
pbmcs <- lapply(pbmcs, function(x) if (ncol(x)>=config$filtering$min_number_cells){return(x)} else {print("One sample removed"); return(NULL)})
pbmcs = pbmcs[!sapply(pbmcs, is.null)]


# DoubletFinder ----------------------------------------------------------------

if (config$Preprocessing$soupXandDoubletFinder == T) {
  
  #### Normalization, Scaling and Feature selection ####
  pbmcs <- lapply(pbmcs, NormalizeData)
  pbmcs <- lapply(pbmcs, FindVariableFeatures)
  pbmcs <- lapply(pbmcs, ScaleData)
  
  #### Dimensionality reduction ####
  pbmcs <- lapply(pbmcs, RunPCA)
  pbmcs <- lapply(pbmcs, function(x) {RunUMAP(x, dims=1:config$dimRedAndClust$nDims)})
  
  #### Use DoubletFinder to remove doublets in the data ####
  pbmcs <- lapply(pbmcs, performDoubletFinder)
  
}

pdf(snakemake@output$doubletFinder)
for(x in pbmcs) plot(DimPlot(x, group.by = unlist(colnames(x@meta.data)[grep("DF.classifications", colnames(x@meta.data))])))
dev.off()

# remove doublets
pbmcs <- lapply(pbmcs, function(x) {x$CellNames <- Cells(x); x})
pbmcs <- lapply(pbmcs, function(x) subset(x, subset = CellNames %in% Cells(x)[which(x[[colnames(x@meta.data)[grep("DF.classifications", colnames(x@meta.data))][1]]] == "Singlet")]))

# ── Per-sample QC stats CSV (lightweight — copy this to the pipeline server) ──
stats_rows <- lapply(pbmcs, function(x) {
  if (is.null(x)) return(NULL)
  meta    <- x@meta.data
  df_col  <- grep("DF\\.classifications", colnames(meta), value = TRUE)
  data.frame(
    sample            = unique(meta$orig.ident),
    tissue            = snakemake@wildcards$Tissue,
    n_cells_final     = nrow(meta),
    contamination_pct = round(unique(meta$soupx_contamination_frac) * 100, 2),
    doublet_rate_pct  = if (length(df_col) > 0)
                          round(mean(meta[[df_col[1]]] == "Doublet", na.rm = TRUE) * 100, 2)
                        else NA_real_,
    median_nCount     = round(median(meta$nCount_RNA,   na.rm = TRUE)),
    median_nFeature   = round(median(meta$nFeature_RNA, na.rm = TRUE)),
    median_pct_mt     = round(median(meta$percent.mt,   na.rm = TRUE), 2),
    stringsAsFactors  = FALSE
  )
})
stats_df <- do.call(rbind, stats_rows[!sapply(stats_rows, is.null)])
dir.create(dirname(snakemake@output$qc_stats), showWarnings = FALSE, recursive = TRUE)
write.csv(stats_df, snakemake@output$qc_stats, row.names = FALSE)

# saveRDS ----------------------------------------------------------------------
saveRDS(pbmcs, file = snakemake@output$data)
