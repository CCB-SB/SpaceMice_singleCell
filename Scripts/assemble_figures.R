################################################################################
## assemble_figures.R
## Assembles multi-panel paper figures from per-panel RDS objects.
##
## Follows Science Advances figure preparation guidelines:
##   - Widths: 1-col = 3.55 in | intermediate ≤ 5.67 in | 2-col = 7.25 in
##   - Max depth (2-col, incl. legend): 7.8 in
##   - Panel labels: 9 pt bold sans-serif, upper-left, A/B/C order
##   - Axis/tick labels: 6–8 pt sans-serif (handled by theme_mouseonaut)
##   - No figure titles inside images
##   - Output: PDF (vector, primary) + PNG at 600 dpi (raster line art)
##   - Color: RGB
##
## Run from the pipeline root:
##   Rscript assemble_figures.R
## or source interactively — each Figure block is self-contained.
##
## Prerequisites: snakemake plotting_all must have run so *.rds files exist
##   under Plots_For_Paper/
################################################################################

suppressPackageStartupMessages({
  library(patchwork)
  library(cowplot)
  library(ggplot2)
})
.magick_available   <- requireNamespace("magick",   quietly = TRUE)
.grimport2_available <- requireNamespace("grImport2", quietly = TRUE)

# ── Journal dimensions (inches, Science Advances) ─────────────────────────────
COL1   <- 3.55   # 1-column           (9.0 cm  / 21p3)
COL1_5 <- 5.67   # intermediate max   (14.4 cm / 34p0)  — not full 2-col
COL2   <- 7.25   # 2-column           (18.4 cm / 43p6)
MAX_H  <- 7.80   # recommended max depth with legend  (19.9 cm / 47p0)
ABS_H  <- 9.00   # absolute page height               (22.75 cm / 53p9)

# Panel-label theme: 9 pt bold sans-serif, upper-left (Science Advances §4)
TAG_THEME <- theme(
  plot.tag          = element_text(size = 9, face = "bold", family = "sans"),
  plot.tag.position = "topleft"
)

# ── Helpers ───────────────────────────────────────────────────────────────────

# Wrap an SVG file as a patchwork-compatible panel.
# Tries grImport2 first (vector, Cairo-generated SVGs only).
# Falls back to magick rasterisation for non-Cairo SVGs (schematics, etc.).
.svg_to_panel <- function(svg_path, label = basename(svg_path)) {
  if (.grimport2_available) {
    result <- tryCatch(
      withCallingHandlers(
        {
          pic  <- grImport2::readPicture(svg_path)
          grob <- grImport2::pictureGrob(pic, expansion = 0)
          obj  <- cowplot::ggdraw() + cowplot::draw_grob(grob) +
            ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA))
          message(sprintf("  Loaded '%s' via grImport2 (vector)", label))
          obj
        },
        warning = function(w) invokeRestart("muffleWarning")
      ),
      error = function(e) {
        message(sprintf("  grImport2 failed for '%s' (%s) — using magick", label, conditionMessage(e)))
        NULL
      }
    )
    if (!is.null(result)) return(result)
  }
  if (!.magick_available) stop("Neither grImport2 nor magick available — cannot load SVG: ", svg_path)
  img <- magick::image_read_svg(svg_path)
  obj <- cowplot::ggdraw() + cowplot::draw_image(img) +
    ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA))
  message(sprintf("  Loaded '%s' via magick (raster)", label))
  obj
}

load_panel <- function(name) {
  # search subfolders first (new structure), then flat Plots_For_Paper/ (backward-compat)
  find_file <- function(ext) {
    sub_hits <- Sys.glob(file.path("Plots_For_Paper", "*", paste0(name, ext)))
    if (length(sub_hits) > 0) return(sub_hits[1])
    flat <- file.path("Plots_For_Paper", paste0(name, ext))
    if (file.exists(flat)) return(flat)
    NULL
  }
  svg_path <- find_file(".svg")
  rds_path <- find_file(".rds")
  png_path <- find_file(".png")

  # 1. SVG — vector quality in PDF output
  if (file.exists(svg_path)) {
    message(sprintf("Loading '%s' from SVG", name))
    return(.svg_to_panel(svg_path, label = name))
  }

  # 2. RDS — original ggplot object (may be ggplot2 3.x style)
  if (file.exists(rds_path)) {
    obj <- readRDS(rds_path)
    message(sprintf("Loaded '%s' from RDS — class: %s", name, paste(class(obj), collapse = ", ")))
    if (!inherits(obj, "S7_object") || inherits(obj, "aplot")) {
      message(sprintf("  Wrapping '%s' in ggdraw (ggplot2 3.x / aplot)", name))
      obj <- tryCatch(
        cowplot::ggdraw(plot = obj),
        error = function(e) {
          message(sprintf("  ggdraw failed (%s); trying PNG", conditionMessage(e)))
          if (!file.exists(png_path))
            stop("No renderable source for '", name, "': RDS failed and no PNG found")
          img <- magick::image_read(png_path)
          cowplot::ggdraw() + cowplot::draw_image(img) +
            ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA))
        }
      )
    }
    return(obj)
  }

  # 3. PNG raster fallback
  if (file.exists(png_path)) {
    message(sprintf("Loading '%s' from PNG (raster)", name))
    img <- magick::image_read(png_path)
    obj <- cowplot::ggdraw() + cowplot::draw_image(img) +
      ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA))
    return(obj)
  }

  # 4. Blank placeholder so the rest of the figure still assembles
  message(sprintf("WARNING: no SVG/RDS/PNG for '%s' — blank placeholder", name))
  ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0.5, y = 0.5,
                      label = paste0("[", name, "\nnot found]"),
                      size = 3, colour = "grey50") +
    ggplot2::theme_void() +
    ggplot2::theme(plot.background = ggplot2::element_rect(fill = "grey95", colour = "grey70"))
}

# Load an SVG schematic as a patchwork-compatible ggplot panel (vector via grImport2).
load_svg <- function(path) {
  if (!file.exists(path)) stop("SVG not found: ", path)
  message(sprintf("Loading SVG '%s'", basename(path)))
  .svg_to_panel(path, label = basename(path))
}

save_figure <- function(fig, name, width, height) {
  # Dimension guards
  if (width  > COL2)  warning(name, ": width ",  width,  " in exceeds 2-col max (", COL2,  " in)")
  if (height > MAX_H) warning(name, ": height ", height, " in exceeds recommended max (", MAX_H, " in)")
  if (height > ABS_H) stop(name, ": height ", height, " in exceeds absolute page height (", ABS_H, " in)")

  dir.create("Plots_For_Paper/Assembled", showWarnings = FALSE)
  base <- file.path("Plots_For_Paper/Assembled", name)

  # PDF — vector, preferred submission format
  ggsave(paste0(base, ".pdf"), fig,
         width = width, height = height, units = "in",
         device = cairo_pdf)   # cairo_pdf embeds fonts properly

  # PNG — 600 dpi (journal accepts up to 600; above 600 is downsampled anyway)
  ggsave(paste0(base, ".png"), fig,
         width = width, height = height, units = "in",
         dpi = 600, bg = "white")

  message(sprintf("%-20s  %.2f x %.2f in  →  %s", name, width, height, base))
}

# Convenience wrapper: apply tag theme to a composed patchwork
compose <- function(..., tag = "A") {
  (...) + plot_annotation(tag_levels = tag) & TAG_THEME
}


################################################################################
## Figure 1
################################################################################
p1a <- load_svg("Plots_For_Paper/Fig1a_OverviewGroups.svg")
p1b <- load_svg("Plots_For_Paper/Fig1b_TimelineOverview.svg")
p1c <- load_panel("Number_Cells_Overview")
#p1d <- load_panel("Overview_tissue_celltype_labeled_DimPlot")

p1e <- load_panel("DotPlot_CellGroups")
p1f <- load_panel("QPCA_compariative")
p1g <- load_panel("CorrelationAGandSP")

fig1 <- ((p1a/p1b) | p1c) / (p1f | p1g) +
  plot_annotation(tag_levels = "A") & TAG_THEME

save_figure(fig1, "Figure1", width = COL2, height = 7.0)


################################################################################
## Figure 2
################################################################################

p2a <- load_panel("BarplotNumberDEGsPerTissue_SP")
p2b <- load_panel("ScatterPlotNumDEGs_4vs9")
p2e <- load_panel("Pathway_SP_colored")

fig2 <- (p2a | p2b) / p2e +
  plot_annotation(tag_levels = "A") & TAG_THEME

save_figure(fig2, "Figure2", width = COL2, height = MAX_H)


################################################################################
## Figure 3
################################################################################

p3a <- load_panel("Upset_Gene_Groups")
p3b <- load_panel("Number_Specific_Tissue_DEGs")
p3c <- load_panel("Number_Specific_CellGroup_DEGs")
p3e <- load_panel("Overview_Specific_RNA")

fig3 <- (p3a | p3b | p3c) / p3e +
  plot_annotation(tag_levels = "A") & TAG_THEME

save_figure(fig3, "Figure3", width = COL2, height = MAX_H)


################################################################################
## Figure 4
################################################################################

p4a <- load_panel("BarplotNumberDEGsPerTissue_AG")
p4b <- load_panel("ScatterPlotNumDEGs_HCvsLAR")
p4c <- load_panel("Significant_Correlations_AG")
p4e <- load_panel("Pathway_AG_colored")

fig4 <- (p4a | p4b | p4c) / p4e +
  plot_annotation(tag_levels = "A") & TAG_THEME

save_figure(fig4, "Figure4", width = COL2, height = MAX_H)


################################################################################
## Supplementary — Systemic genes (Fig S6)
################################################################################

pS6a <- load_panel("Deregulated_Ribosomal_Genes")
pS6b <- load_panel("Deregulated_NonRibosomal_Genes")

figS6 <- pS6a / pS6b +
  plot_annotation(tag_levels = "A") & TAG_THEME

save_figure(figS6, "FigureS6", width = COL2, height = MAX_H)


################################################################################
## Supplementary — Similarity (Fig S9)
################################################################################

pSim_tis <- load_panel("Similarities_Tissues")
pSim_ct  <- load_panel("Similarities_Celltypes")

figS9 <- (pSim_tis | pSim_ct) +
  plot_annotation(tag_levels = "A") & TAG_THEME

save_figure(figS9, "FigureS9", width = COL2, height = 4.0)


message("\nDone. Figures in Plots_For_Paper/Assembled/")
