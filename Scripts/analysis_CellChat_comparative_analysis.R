suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(CellChat))
suppressPackageStartupMessages(library(patchwork))
suppressPackageStartupMessages(library(ComplexHeatmap))
suppressPackageStartupMessages(library(ggplot2))


#Read and merge CellChat objects
cellchat.group1 <- readRDS(snakemake@input[[1]])
cellchat.group2 <- readRDS(snakemake@input[[2]])

# One or both groups may lack sufficient interactions (NULL object from prediction step)
if (is.null(cellchat.group1) || !is(cellchat.group1, "CellChat") ||
    is.null(cellchat.group2) || !is(cellchat.group2, "CellChat")) {
  message("One or both CellChat objects are NULL or invalid — skipping comparative analysis.")
  pdf(file = snakemake@output[[1]])
  plot.new()
  title("CellChat comparative analysis skipped\n(insufficient interactions in one or both groups)")
  dev.off()
  dir.create(snakemake@output[[2]], recursive = TRUE, showWarnings = FALSE)
  quit(save = "no", status = 0)
}

object.list <- list(cellchat.group1, cellchat.group2)
names(object.list) <- c(snakemake@config[["Comparisons"]][[snakemake@params[["comparison"]]]][["v1"]], snakemake@config[["Comparisons"]][[snakemake@params[["comparison"]]]][["v2"]])
cellchat <- mergeCellChat(object.list, add.names=names(object.list))

cellchat <- tryCatch(
  liftCellChat(cellchat, group.new = levels(cellchat@idents$joint)),
  error = function(e) {
    message("liftCellChat failed (likely incompatible cell-type sets between groups): ", conditionMessage(e))
    message("Writing placeholder output and skipping comparative analysis.")
    pdf(file = snakemake@output[[1]])
    plot.new()
    title("CellChat comparative analysis skipped\n(cell-type mismatch between groups)")
    dev.off()
    dir.create(snakemake@output[[2]], recursive = TRUE, showWarnings = FALSE)
    quit(save = "no", status = 0)
  }
)

# After lifting, check that there are actual pathway communications to compare.
# liftCellChat can "succeed" but leave an empty network when cell-type overlap is minimal.
pathways_union <- union(object.list[[1]]@netP$pathways, object.list[[2]]@netP$pathways)
if (length(pathways_union) == 0) {
  message("No pathway communications remain after liftCellChat — skipping comparative analysis.")
  pdf(file = snakemake@output[[1]])
  plot.new()
  title("CellChat comparative analysis skipped\n(no pathway communications after lifting)")
  dev.off()
  dir.create(snakemake@output[[2]], recursive = TRUE, showWarnings = FALSE)
  quit(save = "no", status = 0)
}

group1.size <- as.numeric(table(cellchat.group1@idents))
group2.size <- as.numeric(table(cellchat.group2@idents))

#Compare total number of interactions and interaction strength
gg1 <- compareInteractions(cellchat, show.legend=F, group=c(1,2))
gg2 <- compareInteractions(cellchat, show.legend=F, group=c(1,2), measure="weight")

#Differential number of interactions and interaction strength
#gg3 <- netVisual_heatmap(cellchat)
#gg4 <- netVisual_heatmap(cellchat, measure="weight")

#Compare major sources and targets in 2D space
num.link <- unlist(sapply(object.list, function(x) {rowSums(x@net$count) + colSums(x@net$count) - diag(x@net$count)}))
weight.MinMax <- c(min(num.link), max(num.link))
gg <- tryCatch({
  plots <- list()
  for (i in 1:length(object.list)) {
    object.list[[i]] <- netAnalysis_computeCentrality(object.list[[i]], slot.name="netP")
    plots[[i]] <- netAnalysis_signalingRole_scatter(object.list[[i]], title=names(object.list)[i], weight.MinMax=weight.MinMax)
  }
  plots
}, error = function(e) {
  message("netAnalysis_computeCentrality failed — skipping signaling role scatter: ", conditionMessage(e))
  NULL
})
# Point reticulate at the conda env's Python so umap-learn is found
reticulate::use_python(file.path(Sys.getenv("CONDA_PREFIX"), "bin", "python"),
                       required = FALSE)

# netClustering calls future::plan("multiprocess") internally, which was removed
# in future >=1.20 and causes a hard error. Wrap both clustering blocks so the
# rest of the analysis continues even if clustering fails.
functional_ok <- tryCatch({
  cellchat <- computeNetSimilarityPairwise(cellchat, type="functional")
  cellchat <- netEmbedding(cellchat, type="functional")
  cellchat <- netClustering(cellchat, type="functional")
  TRUE
}, error = function(e) {
  message("Functional similarity clustering failed (skipping embedding plots): ", conditionMessage(e))
  FALSE
})

structural_ok <- tryCatch({
  cellchat <- computeNetSimilarityPairwise(cellchat, type="structural")
  cellchat <- netEmbedding(cellchat, type="structural")
  cellchat <- netClustering(cellchat, type="structural")
  TRUE
}, error = function(e) {
  message("Structural similarity clustering failed (skipping embedding plots): ", conditionMessage(e))
  FALSE
})

#Compare the overall information flow of each signaling pathway
ranknet_ok <- tryCatch({
  gg5 <<- rankNet(cellchat, mode="comparison", stacked=T, do.stat=TRUE)
  gg6 <<- rankNet(cellchat, mode="comparison", stacked=F, do.stat=TRUE)
  TRUE
}, error = function(e) {
  message("rankNet failed (skipping information flow plots): ", conditionMessage(e))
  FALSE
})

#Identify differential signaling by using differential expression analysis
#pos.dataset = names(object.list)[1]
#neg.dataset = names(object.list)[2]
#features.name = pos.dataset
#cellchat <- identifyOverExpressedGenes(cellchat, group.dataset="datasets", pos.dataset=pos.dataset, features.name=features.name, only.pos=FALSE, thresh.pc=0.1, thresh.fc=0.1, thresh.p=1)
#net <- netMappingDEG(cellchat, features.name=features.name)
#net.up <- subsetCommunication(cellchat, net=net, datasets=pos.dataset, ligand.logFC=0.2, receptor.logFC=NULL)
#net.down <- subsetCommunication(cellchat, net=net, datasets=neg.dataset, ligand.logFC=-0.1, receptor.logFC=-0.1)

#Visualize individual signaling pathways showing significant communications
cellchat@meta$datasets = factor(cellchat@meta$datasets, levels=c(names(object.list)[1], names(object.list[2])))
pathways.intersection <- intersect(object.list[[1]]@netP$pathways, object.list[[2]]@netP$pathways)

# Individual per-pathway per-group PDFs in the directory output
for (i in seq_along(pathways.intersection)) {
  weight.max <- getMaxWeight(object.list, slot.name=c("netP"), attribute=c(pathways.intersection[i]))
  for (j in seq_along(object.list)) {
    group_name <- names(object.list)[j]
    pdf(paste0(snakemake@output[[2]], "/Pathways_", pathways.intersection[i], "_", group_name, ".pdf"))
    netVisual_aggregate(object.list[[j]], signaling=pathways.intersection[i], layout="circle", edge.weight.max=weight.max[1], edge.width.max=10, vertex.label.cex=0.3, show.legend=TRUE, signaling.name=paste(pathways.intersection[i], group_name))
    dev.off()
  }
}

#Compare signaling patterns
pathways.union <- union(object.list[[1]]@netP$pathways, object.list[[2]]@netP$pathways)
#ht1 = netAnalysis_signalingRole_heatmap(object.list[[1]], pattern="outgoing", signaling=pathways.union, title=names(object.list)[1], height=14, font.size=7)
#ht2 = netAnalysis_signalingRole_heatmap(object.list[[2]], pattern="outgoing", signaling=pathways.union, title=names(object.list)[2], height=14, font.size=7)
#ht3 = netAnalysis_signalingRole_heatmap(object.list[[1]], pattern="incoming", signaling=pathways.union, title=names(object.list)[1], height=14, font.size=7)
#ht4 = netAnalysis_signalingRole_heatmap(object.list[[2]], pattern="incoming", signaling=pathways.union, title=names(object.list)[2], height=14, font.size=7)

#Save plots
pdf(file=snakemake@output[[1]])
netVisual_circle(cellchat.group1@net$count, vertex.weight=group1.size, weight.scale=T, label.edge=F, title.name=paste(names(object.list)[1], "- Number of interactions"))
netVisual_circle(cellchat.group1@net$weight, vertex.weight=group1.size, weight.scale=T, label.edge=F, title.name=paste(names(object.list)[1], "- Interaction weights/strength"))
netVisual_circle(cellchat.group2@net$count, vertex.weight=group2.size, weight.scale=T, label.edge=F, title.name=paste(names(object.list)[2], "- Number of interactions"))
netVisual_circle(cellchat.group2@net$weight, vertex.weight=group2.size, weight.scale=T, label.edge=F, title.name=paste(names(object.list)[2], "- Interaction weights/strength"))
gg1+gg2
#gg3
#gg4
#netVisual_diffInteraction(cellchat, weight.scale=T)
#netVisual_diffInteraction(cellchat, weight.scale=T, measure="weight")
if (!is.null(gg) && length(gg) > 0) patchwork::wrap_plots(plots=gg)
if (functional_ok) {
  netVisual_embeddingPairwise(cellchat, type="functional", title="Functional Pathway Similarity", label.size=3.5)
  rankSimilarity(cellchat, type="functional")
}
if (structural_ok) {
  netVisual_embeddingPairwise(cellchat, type="structural", title="Structural Pathway Similarity", label.size=3.5)
}
if (ranknet_ok) gg5+gg6
#ht1
#ht2
#ht3
#ht4
#computeEnrichmentScore(net.up, species="mouse") #error
#computeEnrichmentScore(net.down, species="mouse")
dev.off()
