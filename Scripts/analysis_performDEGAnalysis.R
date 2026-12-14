suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(yaml))
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(stringr))
suppressPackageStartupMessages(library(SingleCellExperiment))
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(muscat))
suppressPackageStartupMessages(library(limma))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(pbapply))
suppressPackageStartupMessages(library(cowplot))

source("Scripts/Functions/VolcanoPlot.R")
source("Scripts/Functions/DEG_analysis.R")
set.seed(42)

config <- yaml.load_file(snakemake@params$config) 
filename = snakemake@input[[1]]
latent_vars = config$DEG$latent_variables
celltypes = snakemake@params$celltypes
test = snakemake@params$deg_method

pbmc <- readRDS(filename)
if (!inherits(pbmc[["RNA"]], "Assay5")) {
  message("Converting v4 Assay to Assay5 format for Seurat v5 compatibility...")
  pbmc <- UpdateSeuratObject(pbmc)
}
pbmc <- NormalizeData(pbmc, assay="RNA")

deg_list <- NA

for (i in c(1: length(config$Comparisons))){
  comparison <- names(config$Comparisons)[i]
  meta_data_column <- config$Comparisons[[comparison]]$metadata
  group1 <- config$Comparisons[[comparison]]$v1
  group2 <- config$Comparisons[[comparison]]$v2
  
  if ("subset_group" %in% names(config$Comparisons[[comparison]])){
    subset_group <- config$Comparisons[[comparison]]$subset_group
    subset_column <- config$Comparisons[[comparison]]$subset_column
    pbmc$Test <- pbmc[[subset_column]]
    pbmc_test <- subset(pbmc, subset = Test == subset_group)
  } else {
    subset_group <- ""
    subset_column <- ""
    pbmc_test <- pbmc
  }
  
  if (substr(pbmc_test[[meta_data_column]][1,1], 1, 1) %in% as.character(c(0:9))) {
    group1 <- paste("group_", as.character(config$Comparisons[[comparison]]$v1), sep="" )
    group2 <- paste("group_", as.character(config$Comparisons[[comparison]]$v2), sep="" )
    pbmc_test[[meta_data_column]] <- lapply(pbmc_test[[meta_data_column]], function(x) paste("group_", as.character(x), sep="" ))
  }

  block_column <- config$Comparisons[[comparison]]$block_column
  if (is.null(block_column)) block_column <- ""

  if (test %in% c("wilcox", "bimod", "roc", "t", "negbinom", "poisson", "LR", "MAST", "DESeq2")) {
    if (nzchar(block_column)) {
      message(sprintf(
        "Comparison '%s' sets block_column='%s', but the Seurat test '%s' cannot block on a covariate - ignoring it for this method.",
        comparison, block_column, test))
    }
    degs <- getDEGsCelltypeSeparated_Seurat(pbmc_test, group2, group1, meta_data_column,celltypes, test.use = test,  latent_vars = latent_vars)
  } else if (test %in% c("edgeR", "limma-voom", "DESeq2", "limma-trend")){
    if (nzchar(block_column) && !block_column %in% colnames(pbmc_test@meta.data)) {
      stop(sprintf("block_column '%s' (comparison '%s') is not a column of the Seurat metadata",
                   block_column, comparison))
    }
    min_pct <- config$DEG$min_pct
    if (is.null(min_pct)) min_pct <- 0

    degs <- getDEGsCelltypeSeparated_muskat(pbmc_test, group2, group1, meta_data_column,celltypes, test.use = test,
                                            block_column = if (nzchar(block_column)) block_column else NULL,
                                            min_pct = min_pct)
  } else {stop(paste(test, " is not a valid DEG-analysis. Please choose one of the following: "))}

  if (is.null(degs) || !is.data.frame(degs) || nrow(degs) == 0) next
  
  degs$category <- unlist(lapply(1:length(degs$avg_log2FC), function(i) {
    if(degs$p_val_adj[i] < 0.05 & degs$avg_log2FC[i]>0.5){"Sig. upregulated"} 
    else if (degs$p_val_adj[i] < 0.05 & degs$avg_log2FC[i]<(-0.5)) {"Sig. downregulated"} 
    else {"Not deregulated"}
  }))
  
  
  degs$category <- as.factor(degs$category)
  degs$genes <- rownames(degs)
  degs$contrast <- paste(group1, "vs", group2, sep = "")
  degs$meta_data_column <- meta_data_column
  degs$subset_group = subset_group
  degs$subset_column = subset_column
  
  p <- make_volcano_plot(setDT(degs), fc_limit=0.5, show_label=T)
  
  if (is.na(deg_list)[1]) {deg_list <- degs} else {deg_list <- rbind(deg_list, degs)}
  
}
print("here")
for (i in 1:10)
{
  print(i)
  date_time<-Sys.time()
  while((as.numeric(Sys.time()) - as.numeric(date_time))<2.5){}
}

if (!is.data.frame(deg_list) || nrow(deg_list) == 0) {
  message("No DEGs found across all comparisons for this tissue. Writing empty output files.")
  empty_df <- data.frame(
    gene       = character(),
    contrast   = character(),
    celltype   = character(),
    avg_log2FC = numeric(),
    p_val_adj  = numeric(),
    p_val      = numeric()
  )
  write.csv(empty_df, snakemake@output[[1]], row.names = TRUE)
  write.csv(empty_df, snakemake@output[[2]], row.names = TRUE)
  quit(status = 0)
}

write.csv(deg_list, snakemake@output[[1]], row.names = TRUE)
deg_list_filtered <- deg_list[deg_list$p_val_adj < 0.05 & abs(deg_list$avg_log2FC) > 0.5, ]
write.csv(deg_list_filtered, snakemake@output[[2]], row.names = TRUE)
