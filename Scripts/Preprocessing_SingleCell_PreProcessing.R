suppressMessages(library(Seurat))
suppressMessages(library(patchwork))
suppressMessages(library(tidyverse))
suppressMessages(library(cluster))
suppressMessages(library(yaml))
suppressMessages(library(future))

packages <- c("Seurat","patchwork","tidyverse","cluster","yaml", "future")

ConfigFile = snakemake@input$config
config <- yaml.load_file(ConfigFile) 

if (config$Preprocessing$soupXandDoubletFinder == T) {
  suppressMessages(library(DoubletFinder))
  suppressMessages(library(SoupX))
  suppressMessages(library(SingleCellExperiment))
  
  packages <- c(packages, "DoubletFinder", "SoupX",  "SingleCellExperiment")
  lapply(packages, function(x) paste(x, packageVersion(x))) %>% write_lines("PackageVersions_Preprocessing.txt")
} else {
  library(SeuratDisk)
  
  packages <- c(packages, "SeuratDisk")
  lapply(packages, function(x) paste(x, packageVersion(x))) %>% write_lines("PackageVersions_Preprocessing.txt")
}

source('Scripts/Functions/DoubletFinder.R')
source('Scripts/Functions/loadData.R')
source('Scripts/Functions/performSoupX.R')
source("Scripts/Functions/addMetaData.R")

set.seed(42)
plan("multicore")

Sample_Info_Dir = snakemake@input$metaData
sample_information <- as.data.frame(read.csv(Sample_Info_Dir))

ConfigFile = snakemake@input$config
config <- yaml.load_file(ConfigFile) 

dirs <- sample_information$paths
ids <- sample_information$sample

if (config$Preprocessing$soupXandDoubletFinder == T) {
  
  pbmcs <- lapply(dirs, function(x) if (dir.exists(x)) load10X(x) )
  pbmcs = pbmcs[!sapply(pbmcs, is.null)]
  
  
  pbmcs <- lapply(pbmcs, function(pbmc){
    if (!is.null(config$Preprocessing$soupX_genes)) {
      igGenes=config$Preprocessing$soupX_genes
    }
    performSoupX(pbmc , igGenes = igGenes)
  })

  contamination_fracs <- sapply(pbmcs, function(m)
    tryCatch(attr(m, "contamination_fraction"), error = function(e) NA_real_))
  names(contamination_fracs) <- ids

  pbmcs <- lapply(c(1:length(pbmcs)), function(i){
    pbmc <- CreateSeuratObject(pbmcs[[i]], project= ids[i]);
    pbmc <- addMetaData(pbmc, sample_information, ids[i])
    pbmc$soupx_contamination_frac <- contamination_fracs[ids[i]]
    return(pbmc)
  })
  
} else {
  
  pbmcs <- lapply(c(1:nrow(sample_information)), function(i)  {
    directory <- sample_information$paths[i]
    seur_obj <- LoadH5Seurat(directory)
    seur_obj$orig.ident <- sample_information$sample[i]
    seur_obj
  })
  
  pbmcs <- lapply(pbmcs, function(x){
    x <- addMetaData(x, sample_information, x$orig.ident[1])
    return(x)
  })
}

pbmcs = pbmcs[!sapply(pbmcs, is.null)]
pbmcs <- lapply(pbmcs, function(x) if (ncol(x)>=config$filtering$min_number_cells){return(x)} else {print("One sample removed"); return(NULL)})
pbmcs = pbmcs[!sapply(pbmcs, is.null)]

print("Before Filtering")
print(pbmcs)
pbmcs <- lapply(pbmcs, function(x) {
  x[["percent.mt"]] <- PercentageFeatureSet(x, pattern = "^mt-");
  tryCatch({subset(x, subset = nFeature_RNA > config$filtering$min_features & nFeature_RNA < config$filtering$max_features & percent.mt < config$filtering$mt_RNA)},error= function(e) NULL)
})

pbmcs = pbmcs[!sapply(pbmcs, is.null)]
print("After filtering")
print(pbmcs)

pbmcs <- lapply(pbmcs, function(x) if (ncol(x)>=config$filtering$min_number_cells){return(x)} else {print("One sample removed"); return(NULL)})
pbmcs = pbmcs[!sapply(pbmcs, is.null)]

if (config$Preprocessing$soupXandDoubletFinder == T) {
  
  pbmcs <- lapply(pbmcs, NormalizeData)
  pbmcs <- lapply(pbmcs, FindVariableFeatures)
  pbmcs <- lapply(pbmcs, ScaleData)
  
  pbmcs <- lapply(pbmcs, RunPCA)
  pbmcs <- lapply(pbmcs, function(x) {RunUMAP(x, dims=1:config$dimRedAndClust$nDims)})
  
  pbmcs <- lapply(pbmcs, performDoubletFinder)
  
}

pdf(snakemake@output$doubletFinder)
for(x in pbmcs) plot(DimPlot(x, group.by = unlist(colnames(x@meta.data)[grep("DF.classifications", colnames(x@meta.data))])))
dev.off()

pbmcs <- lapply(pbmcs, function(x) {x$CellNames <- Cells(x); x})
pbmcs <- lapply(pbmcs, function(x) subset(x, subset = CellNames %in% Cells(x)[which(x[[colnames(x@meta.data)[grep("DF.classifications", colnames(x@meta.data))][1]]] == "Singlet")]))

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

saveRDS(pbmcs, file = snakemake@output$data)
