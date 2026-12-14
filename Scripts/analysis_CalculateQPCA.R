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

Idents(seur_obj) <- "orig.ident"
counts <- as.matrix(AverageExpression(seur_obj, assay="RNA")$RNA)

meta <- seur_obj@meta.data[, colnames(seur_obj@meta.data) %in% c("orig.ident", vars), drop = FALSE]
meta <- meta[!duplicated(meta$orig.ident), ]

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

data <- data.frame(tissue = unique(seur_obj$tissue) )
for (i in 1: length(vars)) data[[vars[i]]] <- res$dat[1,res$label == vars[i]]

write.csv(data, snakemake@output[[1]])

result <- data.frame(res = res$dat[1,], label = res$label)
bp <- ggplot(as.data.frame(result), aes(x = label, y = res)) + geom_bar(stat='identity')

save_plot(snakemake@output[[2]], bp)

