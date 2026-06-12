library(Seurat)
library(CellChat)
library(patchwork)



seu <- readRDS(file=snakemake@input[[1]])

if (is.null(seu)) {
  message("Input is NULL placeholder (no cells for this group) — writing NULL output and skipping.")
  saveRDS(NULL, snakemake@output[[1]])
  quit(status = 0)
}

DefaultAssay(seu) <- "RNA"
seu = seu[, !is.na(seu@meta.data$manual_annotation)]
celltype_col <- snakemake@params$celltypes
#seu@meta.data$manual_annotation <- factor(seu@meta.data$manual_annotation)

data.input <- GetAssayData(seu, assay = "RNA", slot = "data") # normalized data matrix
labels <- seu[[celltype_col]]

meta <- as.data.frame(seu[[celltype_col]]) # create a dataframe of the cell labels

#cellchat <- createCellChat(object=seu, group.by=celltype_col, assay="RNA")
cellchat <- createCellChat(object = data.input, meta = meta, group.by = celltype_col)

if (snakemake@config[["CellChat"]][["DB"]] == "mouse") {
  CellChatDB <- CellChatDB.mouse
} else if (snakemake@config[["CellChat"]][["DB"]] == "human") {
  CellChatDB <- CellChatDB.human
} else {
  stop("Please specify a valid CellChat database ('mouse' or 'human') in the config file")
}
cellchat@DB <- CellChatDB
cellchat <- subsetData(cellchat)

cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)

cellchat <- computeCommunProb(cellchat, population.size=TRUE)
cellchat <- filterCommunication(cellchat, min.cells=10)

cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)

#cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")

saveRDS(cellchat, file=snakemake@output[[1]])


