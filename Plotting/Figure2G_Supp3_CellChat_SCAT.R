library(CellChat)
library(Seurat)
library(ggplot2)
library(grImport2)
library(grid)
library(cowplot)

source("Scripts/Functions/Plots_theme.R")

SEURAT_DATA <- "/local/s8frgran/Space_Mice_SingleCell/data/data"
dir.create("Plots_For_Paper", showWarnings = FALSE, recursive = TRUE)

CACHE_FILE <- "Results/SCAT/CellChat/cellchat_objects.rds"
dir.create(dirname(CACHE_FILE), showWarnings = FALSE, recursive = TRUE)

if (file.exists(CACHE_FILE)) {
  message("Loading cached SCAT CellChat objects")
  object.list  <- readRDS(CACHE_FILE)
  cellChat_HC  <- object.list$HC
  cellChat_LAR <- object.list$LAR
} else {
  seurat_object <- readRDS(file.path(SEURAT_DATA, "SCAT/AnnotatedObject_cleaned_wAgeGroup.rds"))
  seurat_object <- subset(seurat_object, subset = CellOntology_Name != "")
  cellChat_HC  <- createCellChat(subset(seurat_object, subset = group == "HC"),
                                  group.by = "CellOntology_Name", assay = "RNA")
  cellChat_LAR <- createCellChat(subset(seurat_object, subset = group == "LAR"),
                                  group.by = "CellOntology_Name", assay = "RNA")
  rm(seurat_object); gc()
}

ts <- function(msg) message("[", format(Sys.time(), "%H:%M:%S"), "] ", msg)

performCellchat <- function(cellChat_HC, cellChat_LAR) {
  CellChatDB <- CellChatDB.mouse
  cellChat_HC@DB <- CellChatDB
  cellChat_LAR@DB <- CellChatDB

  ts("HC: subsetData");                    cellChat_HC <- subsetData(cellChat_HC)
  ts("HC: identifyOverExpressedGenes");    cellChat_HC <- identifyOverExpressedGenes(cellChat_HC)
  ts("HC: identifyOverExpressedInteractions"); cellChat_HC <- identifyOverExpressedInteractions(cellChat_HC)
  ts("HC: computeCommunProb (slowest)");   cellChat_HC <- computeCommunProb(cellChat_HC, type = "triMean")
  ts("HC: filterCommunication");           cellChat_HC <- filterCommunication(cellChat_HC, min.cells = 10)
  ts("HC: computeCommunProbPathway");      cellChat_HC <- computeCommunProbPathway(cellChat_HC)
  ts("HC: aggregateNet");                  cellChat_HC <- aggregateNet(cellChat_HC)
  ts("HC: done")

  ts("LAR: subsetData");                    cellChat_LAR <- subsetData(cellChat_LAR)
  ts("LAR: identifyOverExpressedGenes");    cellChat_LAR <- identifyOverExpressedGenes(cellChat_LAR)
  ts("LAR: identifyOverExpressedInteractions"); cellChat_LAR <- identifyOverExpressedInteractions(cellChat_LAR)
  ts("LAR: computeCommunProb (slowest)");   cellChat_LAR <- computeCommunProb(cellChat_LAR, type = "triMean")
  ts("LAR: filterCommunication");           cellChat_LAR <- filterCommunication(cellChat_LAR, min.cells = 10)
  ts("LAR: computeCommunProbPathway");      cellChat_LAR <- computeCommunProbPathway(cellChat_LAR)
  ts("LAR: aggregateNet");                  cellChat_LAR <- aggregateNet(cellChat_LAR)
  ts("LAR: done")

  cellChat_HC <- updateCellChat(cellChat_HC)
  cellChat_LAR <- updateCellChat(cellChat_LAR)

  group.new <- levels(cellChat_HC@idents)
  cellChat_LAR <- liftCellChat(cellChat_LAR, group.new)

  list(HC = cellChat_HC, LAR = cellChat_LAR)
}

if (!file.exists(CACHE_FILE)) {
  object.list <- performCellchat(cellChat_HC, cellChat_LAR)
  saveRDS(object.list, CACHE_FILE)
  message("Saved SCAT CellChat cache")
} else {
  object.list <- readRDS(CACHE_FILE)
}

source("Scripts/Functions/cellchat_labels.R")
object.list <- lapply(object.list, cc_wrap_labels, width = 14)
invisible(Map(cc_check_labels_wrapped, object.list, names(object.list)))

CIRCLE_IN  <- 3.5
CIRCLE_CEX <- 0.9

save_circle <- function(obj, ps, wm_list, out_path) {
  wm <- getMaxWeight(wm_list, slot.name = c("netP"), attribute = ps)
  draw_one <- function() {
    par(mar = c(1.5, 1.5, 1.5, 1.5))
    netVisual_aggregate(obj, signaling = ps, layout = "circle",
                        edge.weight.max = wm[1], edge.width.max = 10,
                        vertex.label.cex = CIRCLE_CEX)
  }
  pdf(out_path, width = CIRCLE_IN, height = CIRCLE_IN)
  draw_one()
  dev.off()

  svg_path <- sub("\\.pdf$", ".svg", out_path)
  if (identical(svg_path, out_path)) {
    warning("Output path does not end in .pdf; no SVG written for ", out_path,
            call. = FALSE)
    return(invisible(NULL))
  }
  svg(svg_path, width = CIRCLE_IN, height = CIRCLE_IN)
  draw_one()
  dev.off()
}

cellchat <- mergeCellChat(object.list, add.names = names(object.list), cell.prefix = TRUE)
plot_overview <- rankNet(cellchat, mode = "comparison", measure = "weight",
                         sources.use = NULL, targets.use = NULL,
                         stacked = FALSE, do.stat = TRUE)
save_plot(snakemake@output[[1]], plot_overview, width = 7.25, height = 9)

save_circle(object.list$HC,  "COLLAGEN", object.list, snakemake@output[[2]])
save_circle(object.list$LAR, "COLLAGEN", object.list, snakemake@output[[3]])
