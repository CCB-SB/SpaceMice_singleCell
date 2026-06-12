#' PVCA
#' 
#' Method: 
#' Calculate the proportion of variance each variable given has on the data
#'
#' Input: 
#' 1) The pre-processed and integrated/merged dataset as a seurat object
#'
#' Output: 
#' A QPCA plot and a table containing all QPCA values
#' 

library(pvca)
library(Seurat)
library(Biobase)
library(ggplot2)
library(yaml)
library(cowplot)

set.seed(42)

input_files = snakemake@input[[1]]


config_file <- snakemake@params$config
config <- yaml.load_file(config_file) 
vars=config$PVCA$Vars

seur_obj <- readRDS(input_files)

# get Count matrix
Idents(seur_obj) <- "orig.ident"
counts <- as.matrix(AverageExpression(seur_obj, assay="RNA")$RNA)

# Build meta from unique orig.ident values
meta <- seur_obj@meta.data[, colnames(seur_obj@meta.data) %in% c("orig.ident", vars), drop = FALSE]
meta <- meta[!duplicated(meta$orig.ident), ]

# Mimic Seurat's sanitization: replace _ with -, then apply make.names()
# Mimic Seurat's sanitization exactly: only replace _ with -
sanitized_meta   <- gsub("_", "-", meta$orig.ident)
sanitized_counts <- colnames(counts)

idx <- match(sanitized_counts, sanitized_meta)
if (any(is.na(idx))) {
  unmatched <- sanitized_counts[is.na(idx)]
  stop("Unmatched counts columns: ", paste(unmatched, collapse=", "))
}

meta <- meta[idx, , drop = FALSE]
rownames(meta) <- sanitized_counts
meta$orig.ident <- sanitized_counts

stopifnot(identical(rownames(meta), colnames(counts)))
threshold <- 0.75
input <- ExpressionSet(counts, phenoData = AnnotatedDataFrame(data = meta))
res <- pvcaBatchAssess(input, vars, threshold)

# save results in data frame
data <- data.frame(tissue = unique(seur_obj$tissue) )
for (i in 1: length(vars)) data[[vars[i]]] <- res$dat[1,res$label == vars[i]]

#Save the QPCA values in a table
write.csv(data, snakemake@output[[1]])


result <- data.frame(res = res$dat[1,], label = res$label)
bp <- ggplot(as.data.frame(result), aes(x = label, y = res)) + geom_bar(stat='identity')

save_plot(snakemake@output[[2]], bp)



