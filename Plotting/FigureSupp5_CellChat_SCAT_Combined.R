library(CellChat)
library(Seurat)
library(ggplot2)
library(cowplot)
library(grid)
source("Unknown_Rscripts/Plots_theme.R")

W_IN <- 7.25
H_IN <- 9.00
SEURAT_DATA <- "/local/s8frgran/Space_Mice_SingleCell/data/data"

# ── Load icons via rsvg raster (avoids grImport2 hanging) ─────────────────────
svg_to_grob <- function(svg_path) {
  if (!file.exists(svg_path) || file.size(svg_path) == 0)
    return(grid::rectGrob(gp = grid::gpar(fill = "white", col = NA)))
  img <- tryCatch(rsvg::rsvg_nativeraster(svg_path, width = 400, height = 400),
                  error = function(e) NULL)
  if (!is.null(img)) return(grid::rasterGrob(img, interpolate = TRUE))
  grid::rectGrob(gp = grid::gpar(fill = "white", col = NA))
}

icon_panel <- function(svg_path) {
  ggdraw() +
    draw_grob(svg_to_grob(svg_path), x = 0.2, y = 0.1, width = 0.6, height = 0.6)
}
p_hc_icon  <- icon_panel("Plots_For_Paper/earth.svg")
p_lar_icon <- icon_panel("Plots_For_Paper/iss.svg")

ts <- function(msg) message("[", format(Sys.time(), "%H:%M:%S"), "] ", msg)

# ── Run CellChat ───────────────────────────────────────────────────────────────
performCellchat <- function(cellChat_HC, cellChat_LAR) {
  CellChatDB <- CellChatDB.mouse
  cellChat_HC@DB  <- CellChatDB
  cellChat_LAR@DB <- CellChatDB
  process <- function(cc, label) {
    ts(paste0(label, ": subsetData"));                   cc <- subsetData(cc)
    ts(paste0(label, ": identifyOverExpressedGenes"));   cc <- identifyOverExpressedGenes(cc)
    ts(paste0(label, ": identifyOverExpressedInteractions")); cc <- identifyOverExpressedInteractions(cc)
    ts(paste0(label, ": computeCommunProb (slowest)")); cc <- computeCommunProb(cc, type = "triMean")
    ts(paste0(label, ": filterCommunication"));          cc <- filterCommunication(cc, min.cells = 10)
    ts(paste0(label, ": computeCommunProbPathway"));     cc <- computeCommunProbPathway(cc)
    ts(paste0(label, ": aggregateNet"));                 cc <- aggregateNet(cc)
    ts(paste0(label, ": done")); updateCellChat(cc)
  }
  HC  <- process(cellChat_HC, "HC")
  LAR <- process(cellChat_LAR, "LAR")
  group.new <- levels(HC@idents)
  ts("liftCellChat"); LAR <- liftCellChat(LAR, group.new)
  list(HC = HC, LAR = LAR)
}

CACHE_FILE <- "Results/SCAT/CellChat/cellchat_objects.rds"
dir.create(dirname(CACHE_FILE), showWarnings = FALSE, recursive = TRUE)

if (file.exists(CACHE_FILE)) {
  message("Loading cached SCAT CellChat objects")
  object.list <- readRDS(CACHE_FILE)
} else {
  seurat_object <- readRDS(file.path(SEURAT_DATA, "SCAT/AnnotatedObject_cleaned_wAgeGroup.rds"))
  seurat_object <- subset(seurat_object, subset = CellOntology_Name != "")
  cellChat_HC  <- createCellChat(subset(seurat_object, subset = group == "HC"),
                                  group.by = "CellOntology_Name", assay = "RNA")
  cellChat_LAR <- createCellChat(subset(seurat_object, subset = group == "LAR"),
                                  group.by = "CellOntology_Name", assay = "RNA")
  rm(seurat_object); gc()
  object.list <- performCellchat(cellChat_HC, cellChat_LAR)
  names(object.list) <- c("HC", "LAR")
  saveRDS(object.list, CACHE_FILE)
  message("Saved SCAT CellChat cache")
}

# ── Panel A: overview rankNet ──────────────────────────────────────────────────
cellchat_merged <- mergeCellChat(object.list, add.names = names(object.list),
                                  cell.prefix = TRUE)
p_overview <- rankNet(cellchat_merged, mode = "comparison", measure = "weight",
                      sources.use = NULL, targets.use = NULL,
                      stacked = FALSE, do.stat = TRUE) +
  theme(plot.title    = element_blank(),
        axis.text     = element_text(size = 6),
        axis.title    = element_text(size = 7),
        legend.text   = element_text(size = 6),
        legend.key.size = unit(2.5, "mm"))

# ── Save circle plots individually: CellChat_SCAT_{Pathway}_{Group}.pdf ────────
save_circle <- function(obj, ps, out_path) {
  wm <- getMaxWeight(object.list, slot.name = c("netP"), attribute = ps)
  pdf(out_path, width = 5, height = 5)
  par(mar = c(0.5, 0.5, 0.5, 0.5))
  netVisual_aggregate(obj, signaling = ps, layout = "circle",
                      edge.weight.max = wm[1], edge.width.max = 8,
                      vertex.label.cex = 0.8)
  dev.off()
}

save_plot(snakemake@output[[1]], p_overview, width = W_IN * 2.54 / 3, height = H_IN * 2.54, units = "cm")

save_circle(object.list$HC,  "PECAM1", snakemake@output[[2]])
save_circle(object.list$LAR, "PECAM1", snakemake@output[[3]])
save_circle(object.list$HC,  "LAMININ", snakemake@output[[4]])
save_circle(object.list$LAR, "LAMININ", snakemake@output[[5]])
save_circle(object.list$HC,  "ICAM",   snakemake@output[[6]])
save_circle(object.list$LAR, "ICAM",   snakemake@output[[7]])
save_circle(object.list$HC,  "THBS",   snakemake@output[[8]])
save_circle(object.list$LAR, "THBS",   snakemake@output[[9]])
