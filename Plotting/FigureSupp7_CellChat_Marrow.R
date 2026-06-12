library(CellChat)
library(Seurat)
library(ggplot2)
library(cowplot)
library(grid)
# grImport2 removed — causes hanging on complex SVGs
library(rsvg)
library(stringr)

source("Unknown_Rscripts/Plots_theme.R")

svg_to_grob <- function(svg_path) {
  if (!file.exists(svg_path) || file.size(svg_path) == 0)
    return(grid::rectGrob(gp = grid::gpar(fill = "white", col = NA)))
  img <- tryCatch(rsvg::rsvg_nativeraster(svg_path, width = 600, height = 600),
                  error = function(e) NULL)
  if (!is.null(img)) return(grid::rasterGrob(img, interpolate = TRUE))
  grid::rectGrob(gp = grid::gpar(fill = "white", col = NA))
}

# Wrap long idents at word boundaries
wrap_idents <- function(obj, width = 15) {
  levels(obj@idents) <- stringr::str_wrap(levels(obj@idents), width = width)
  obj
}

# Capture a circle plot as vector grob.
# Re-render SVG through librsvg first — produces a clean SVG that grImport2
# can read without hanging (raw CellChat SVGs use patterns that block grImport2).
circle_grob <- function(obj, ps, wm_list) {
  wm  <- getMaxWeight(wm_list, slot.name = c("netP"), attribute = ps)
  tmp <- tempfile(fileext = ".svg")
  svg(tmp, width = 3, height = 3)
  par(mar = c(0.2, 0.2, 0.2, 0.2))
  netVisual_aggregate(obj, signaling = ps, layout = "circle",
                      edge.weight.max = wm[1], edge.width.max = 10,
                      vertex.label.cex = 0.8)
  dev.off()
  # Re-render through librsvg to get a clean, grImport2-compatible SVG
  tmp2 <- tempfile(fileext = ".svg")
  writeBin(rsvg::rsvg_svg(tmp), tmp2)
  pic  <- tryCatch(grImport2::readPicture(tmp2), error = function(e) NULL)
  if (!is.null(pic))
    return(grImport2::pictureGrob(pic, ext = "none", expansion = 0, distort = FALSE))
  # Last resort: rsvg raster
  img <- rsvg::rsvg_nativeraster(tmp, width = 600, height = 600)
  grid::rasterGrob(img, interpolate = TRUE)
}

SEURAT_DATA <- "/local/s8frgran/Space_Mice_SingleCell/data/data"
dir.create("Plots_For_Paper", showWarnings = FALSE, recursive = TRUE)
CACHE_DIR   <- "Results/Marrow/CellChat"
dir.create(CACHE_DIR, showWarnings = FALSE, recursive = TRUE)

cached <- function(path, expr) {
  if (file.exists(path)) { message("Loading cached: ", path); return(readRDS(path)) }
  result <- expr; saveRDS(result, path); result
}

ts <- function(msg) message("[", format(Sys.time(), "%H:%M:%S"), "] ", msg)

performCellchat <- function(cellChat_HC, cellChat_LAR) {
  CellChatDB <- CellChatDB.mouse
  cellChat_HC@DB <- CellChatDB
  cellChat_LAR@DB <- CellChatDB

  ts("HC: subsetData"); cellChat_HC <- subsetData(cellChat_HC)
  ts("HC: identifyOverExpressedGenes"); cellChat_HC <- identifyOverExpressedGenes(cellChat_HC)
  ts("HC: identifyOverExpressedInteractions"); cellChat_HC <- identifyOverExpressedInteractions(cellChat_HC)
  ts("HC: computeCommunProb (slowest step)"); cellChat_HC <- computeCommunProb(cellChat_HC, type = "triMean")
  ts("HC: filterCommunication"); cellChat_HC <- filterCommunication(cellChat_HC, min.cells = 10)
  ts("HC: computeCommunProbPathway"); cellChat_HC <- computeCommunProbPathway(cellChat_HC)
  ts("HC: aggregateNet"); cellChat_HC <- aggregateNet(cellChat_HC)
  ts("HC: done")

  ts("LAR: subsetData"); cellChat_LAR <- subsetData(cellChat_LAR)
  ts("LAR: identifyOverExpressedGenes"); cellChat_LAR <- identifyOverExpressedGenes(cellChat_LAR)
  ts("LAR: identifyOverExpressedInteractions"); cellChat_LAR <- identifyOverExpressedInteractions(cellChat_LAR)
  ts("LAR: computeCommunProb (slowest step)"); cellChat_LAR <- computeCommunProb(cellChat_LAR, type = "triMean")
  ts("LAR: filterCommunication"); cellChat_LAR <- filterCommunication(cellChat_LAR, min.cells = 10)
  ts("LAR: computeCommunProbPathway"); cellChat_LAR <- computeCommunProbPathway(cellChat_LAR)
  ts("LAR: aggregateNet"); cellChat_LAR <- aggregateNet(cellChat_LAR)
  ts("LAR: done")

  cellChat_HC <- updateCellChat(cellChat_HC)
  cellChat_LAR <- updateCellChat(cellChat_LAR)

  group.new <- levels(cellChat_HC@idents)
  ts("liftCellChat"); cellChat_LAR <- liftCellChat(cellChat_LAR, group.new)

  list(HC = cellChat_HC, LAR = cellChat_LAR)
}

ts("=== Starting 3-month Marrow (HC vs LAR) ===")
object.list_Y <- cached(file.path(CACHE_DIR, "cellchat_young.rds"), {
  seurat_object <- readRDS(file.path(SEURAT_DATA, "Marrow/AnnotatedObject_cleaned_wAgeGroup.rds"))
  seurat_object <- subset(seurat_object, subset = CellOntology_Name != "" & age == "4")
  cellChat_HC  <- createCellChat(subset(seurat_object, subset = group == "HC"),  group.by = "CellOntology_Name", assay = "RNA")
  cellChat_LAR <- createCellChat(subset(seurat_object, subset = group == "LAR"), group.by = "CellOntology_Name", assay = "RNA")
  rm(seurat_object); gc()
  performCellchat(cellChat_HC, cellChat_LAR)
})

ts("=== Starting 8-month Marrow (HC vs LAR) ===")
object.list_O <- cached(file.path(CACHE_DIR, "cellchat_old.rds"), {
  seurat_object <- readRDS(file.path(SEURAT_DATA, "Marrow/AnnotatedObject_cleaned_wAgeGroup.rds"))
  seurat_object <- subset(seurat_object, subset = CellOntology_Name != "" & age == "9")
  cellChat_HC  <- createCellChat(subset(seurat_object, subset = group == "HC"),  group.by = "CellOntology_Name", assay = "RNA")
  cellChat_LAR <- createCellChat(subset(seurat_object, subset = group == "LAR"), group.by = "CellOntology_Name", assay = "RNA")
  rm(seurat_object); gc()
  performCellchat(cellChat_HC, cellChat_LAR)
})

# Wrap cell type labels in all 4 objects
object.list_Y <- lapply(object.list_Y, wrap_idents)
object.list_O <- lapply(object.list_O, wrap_idents)

ps <- c("ITGAL-ITGB2")
wm_all <- getMaxWeight(
  list(HC_young = object.list_Y$HC, LAR_young = object.list_Y$LAR,
       HC_old   = object.list_O$HC, LAR_old   = object.list_O$LAR),
  slot.name = c("netP"), attribute = ps
)

# ── Panel A: overview rankNet — HC (Earth icon) and LAR (ISS icon) ─────────────
add_icon <- function(p, svg_path) {
  ggdraw(p + theme(plot.title = element_blank())) +
    draw_grob(svg_to_grob(svg_path),
              x = 0.82, y = 0.88, width = 0.12, height = 0.1)
}

cc_hc <- mergeCellChat(list(object.list_Y$HC, object.list_O$HC),
                        add.names = c("3 months", "8 months"), cell.prefix = TRUE)
p_hc_ov <- rankNet(cc_hc, mode = "comparison", measure = "weight",
                    sources.use = NULL, targets.use = NULL,
                    stacked = FALSE, do.stat = TRUE)
p_hc_ov <- add_icon(p_hc_ov, "Plots_For_Paper/earth.svg")
save_plot(snakemake@output[[2]], p_hc_ov, width = 3.6, height = 6)

cc_lar <- mergeCellChat(list(object.list_Y$LAR, object.list_O$LAR),
                         add.names = c("3 months", "8 months"), cell.prefix = TRUE)
p_lar_ov <- rankNet(cc_lar, mode = "comparison", measure = "weight",
                     sources.use = NULL, targets.use = NULL,
                     stacked = FALSE, do.stat = TRUE)
p_lar_ov <- add_icon(p_lar_ov, "Plots_For_Paper/iss.svg")
save_plot(snakemake@output[[3]], p_lar_ov, width = 3.6, height = 6)

# ── Circle plots: save individually for manual assembly in Inkscape ────────────
save_circle <- function(obj, wm_list, out_path) {
  wm <- getMaxWeight(wm_list, slot.name = c("netP"), attribute = ps)
  pdf(out_path, width = 4, height = 4)
  par(mar = c(0.2, 0.2, 0.2, 0.2))
  netVisual_aggregate(obj, signaling = ps, layout = "circle",
                      edge.weight.max = wm[1], edge.width.max = 10,
                      vertex.label.cex = 0.8)
  dev.off()
}

save_circle(object.list_Y$HC,  list(object.list_Y$HC),  snakemake@output[[1]])
save_circle(object.list_Y$LAR, list(object.list_Y$LAR), snakemake@output[[4]])
save_circle(object.list_O$HC,  list(object.list_O$HC),  snakemake@output[[5]])
save_circle(object.list_O$LAR, list(object.list_O$LAR), snakemake@output[[6]])
