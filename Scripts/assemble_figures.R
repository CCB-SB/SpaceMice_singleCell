suppressPackageStartupMessages({
  library(patchwork)
  library(cowplot)
  library(ggplot2)
  library(svglite)
})
.magick_available   <- requireNamespace("magick",   quietly = TRUE)
.grimport2_available <- requireNamespace("grImport2", quietly = TRUE)

for (.pkg in c("stringr", "ggrepel", "ggraph", "aplot", "ggplotify",
               "dplyr", "scales", "viridis", "ggh4x", "scattermore")) {
  if (requireNamespace(.pkg, quietly = TRUE)) {
    suppressPackageStartupMessages(
      library(.pkg, character.only = TRUE, warn.conflicts = FALSE))
  } else {
    message("NOTE: '", .pkg, "' not installed - panels relying on it will rasterise")
  }
}

.fig_cfg <- if (exists("snakemake")) {
  list(deg_method      = snakemake@params$deg_method,
       celltype_column = snakemake@params$celltype_column,
       rank_method     = snakemake@params$rank_method,
       gene_sets       = snakemake@params$gene_sets,
       direction       = snakemake@params$direction)
} else {
  cfg <- yaml::yaml.load_file("analysis.config.yaml")
  list(deg_method      = cfg$Figures$primary_deg_method,
       celltype_column = cfg$DEG$celltype_column,
       rank_method     = cfg$Figures$primary_rank_method,
       gene_sets       = cfg$Figures$primary_gene_sets,
       direction       = cfg$Figures$primary_direction)
}

PANEL_SUFFIXES <- c(
  sprintf("_%s_%s_%s_%s_%s", .fig_cfg$deg_method, .fig_cfg$celltype_column,
          .fig_cfg$rank_method, .fig_cfg$gene_sets, .fig_cfg$direction),
  sprintf("_%s_%s", .fig_cfg$deg_method, .fig_cfg$celltype_column),
  ""
)

message(sprintf("Assembling figures from '%s' panels (%s ranking)",
                .fig_cfg$deg_method, .fig_cfg$rank_method))

.missing_panels <- character(0)

.rasterised_panels <- character(0)

COL1   <- 3.55
COL1_5 <- 5.67
COL2   <- 7.25
MAX_H  <- 7.80
ABS_H  <- 9.00

TAG_THEME <- theme(
  plot.tag          = element_text(size = 9, face = "bold", family = "sans",
                                   margin = margin(0, 0, 0, 0)),
  plot.tag.position = "topleft",
  plot.tag.location = "plot"
)

.is_cairo_svg <- function(svg_path) {
  head_txt <- tryCatch(
    paste(readLines(svg_path, n = 200, warn = FALSE), collapse = " "),
    error = function(e) "")
  if (grepl("svglite|inkscape:|sodipodi:", head_txt, ignore.case = TRUE))
    return(FALSE)
  grepl("cairo", head_txt, ignore.case = TRUE) ||
    grepl('id="glyph-', head_txt, fixed = TRUE) ||
    grepl("rgb\\([0-9.]+%", head_txt)
}

.to_cairo_svg <- function(svg_path) {
  if (!requireNamespace("rsvg", quietly = TRUE)) return(NULL)
  out <- tempfile(fileext = ".svg")
  ok <- tryCatch({
    rsvg::rsvg_svg(svg_path, out)
    file.exists(out) && file.size(out) > 0
  }, error = function(e) FALSE)
  if (!ok || !.is_cairo_svg(out)) return(NULL)
  out
}

.svg_vector_panel <- function(svg_path, label = basename(svg_path)) {
  if (!.grimport2_available) return(NULL)

  if (!.is_cairo_svg(svg_path)) {
    converted <- .to_cairo_svg(svg_path)
    if (is.null(converted)) {
      message(sprintf("  '%s' is not Cairo SVG and could not be converted - skipping grImport2",
                      label))
      return(NULL)
    }
    message(sprintf("  '%s' converted to Cairo SVG via rsvg", label))
    svg_path <- converted
  }

  on.exit(setTimeLimit(elapsed = Inf, transient = TRUE), add = TRUE)
  setTimeLimit(elapsed = 120, transient = TRUE)

  bad_colours <- FALSE
  obj <- tryCatch(
    withCallingHandlers(
      {
        pic <- grImport2::readPicture(svg_path)
        if (length(pic@content) == 0)
          stop("picture imported with no content")
        grob <- grImport2::pictureGrob(pic,
                                       width   = unit(1, "npc"),
                                       height  = unit(1, "npc"),
                                       distort = FALSE,
                                       expansion = 0)
        cowplot::ggdraw() + cowplot::draw_grob(grob) +
          ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA))
      },
      warning = function(w) {
        if (grepl("NAs", conditionMessage(w))) bad_colours <<- TRUE
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) {
      message(sprintf("  grImport2 cannot parse '%s' (%s)", label, conditionMessage(e)))
      NULL
    }
  )
  if (bad_colours) {
    message(sprintf("  grImport2: '%s' imported with NA colours - treating as foreign SVG",
                    label))
    return(NULL)
  }
  if (!is.null(obj)) message(sprintf("  Loaded '%s' via grImport2 (vector)", label))
  obj
}

RASTER_LONG_PX <- 2400

.raster_panel <- function(path, label = basename(path)) {
  if (!.magick_available)
    stop("magick not available — cannot rasterise: ", path)
  img <- if (tolower(tools::file_ext(path)) == "svg") {
    base_img <- magick::image_read_svg(path)
    info     <- magick::image_info(base_img)
    scale    <- RASTER_LONG_PX / max(info$width, info$height)
    if (is.finite(scale) && scale > 1) {
      magick::image_read_svg(path,
                             width  = round(info$width  * scale),
                             height = round(info$height * scale))
    } else base_img
  } else magick::image_read(path)

  img <- magick::image_flatten(magick::image_background(img, "white"))

  .rasterised_panels <<- c(.rasterised_panels, label)
  message(sprintf("  Loaded '%s' via magick (RASTER - not vector)", label))
  cowplot::ggdraw() + cowplot::draw_image(img) +
    ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA))
}

.svg_to_panel <- function(svg_path, label = basename(svg_path)) {
  obj <- .svg_vector_panel(svg_path, label)
  if (!is.null(obj)) return(obj)
  .raster_panel(svg_path, label)
}

.icon_grob <- function(svg_path, px = 400) {
  if (!file.exists(svg_path) || file.size(svg_path) == 0) {
    message("WARNING: icon not found, drawing blank: ", svg_path)
    return(grid::nullGrob())
  }
  img <- tryCatch(rsvg::rsvg_nativeraster(svg_path, width = px, height = px),
                  error = function(e) NULL)
  if (is.null(img)) {
    message("WARNING: icon could not be rendered, drawing blank: ", svg_path)
    return(grid::nullGrob())
  }
  grid::rasterGrob(img, interpolate = TRUE)
}

icon_panel <- function(svg_path) {
  cowplot::ggdraw() + cowplot::draw_grob(.icon_grob(svg_path))
}

.is_working_copy <- function(paths) {
  rel <- sub("^Plots_For_Paper/", "", paths)
  grepl("(^|/)_", rel)
}

resolve_panel <- function(name) {
  all_files <- list.files("Plots_For_Paper", recursive = TRUE, full.names = TRUE)
  all_files <- all_files[!.is_working_copy(all_files)]
  for (suffix in PANEL_SUFFIXES) {
    found <- list()
    for (ext in c("svg", "rds", "png")) {
      hit <- all_files[basename(all_files) == paste0(name, suffix, ".", ext)]
      if (length(hit) > 1)
        message(sprintf("NOTE: %d candidates for '%s%s.%s'; using %s",
                        length(hit), name, suffix, ext, hit[1]))
      if (length(hit) > 0) found[[ext]] <- hit[1]
    }
    if (length(found) > 0) return(found)
  }
  list()
}

.rds_panel <- function(rds_path, name, png_path = NULL, align = FALSE) {
  obj <- readRDS(rds_path)
  cls <- paste(class(obj), collapse = ", ")

  if (inherits(obj, "aplot")) {
    converted <- tryCatch(ggplotify::as.ggplot(obj), error = function(e) {
      message(sprintf("  cannot convert aplot for '%s' (%s)", name, conditionMessage(e)))
      NULL
    })
    if (!is.null(converted))
      message(sprintf("  Loaded '%s' from RDS (vector) - class: %s", name, cls))
    return(converted)
  }

  if (inherits(obj, "S7_object")) {
    message(sprintf("  '%s' was written by ggplot2 4.x (S7); this environment has %s",
                    name, as.character(utils::packageVersion("ggplot2"))))
    message("    falling back to SVG/PNG - pin ggplot2 consistently across envs to keep it vector")
    return(NULL)
  }

  if (align && inherits(obj, "ggplot") && !inherits(obj, "patchwork")) {
    message(sprintf("  Loaded '%s' from RDS (vector, axis-aligned) - class: %s",
                    name, cls))
    return(obj)
  }

  {
    obj <- tryCatch(
      cowplot::ggdraw(plot = obj),
      error = function(e) {
        message(sprintf("  cannot render RDS for '%s' (%s)", name, conditionMessage(e)))
        message(sprintf("    ggplot2 in this environment: %s",
                        as.character(utils::packageVersion("ggplot2"))))
        NULL
      }
    )
  }
  if (!is.null(obj))
    message(sprintf("  Loaded '%s' from RDS (vector) - class: %s", name, cls))
  obj
}

load_panel <- function(name, align = FALSE) {
  paths <- resolve_panel(name)

  if (!is.null(paths$rds)) {
    message(sprintf("Loading '%s' from %s", name, paths$rds))
    obj <- .rds_panel(paths$rds, name, paths$png, align = align)
    if (!is.null(obj)) return(obj)
  }

  if (!is.null(paths$svg)) {
    message(sprintf("Loading '%s' from %s", name, paths$svg))
    obj <- .svg_vector_panel(paths$svg, label = name)
    if (!is.null(obj)) return(obj)
  }

  if (!is.null(paths$svg)) return(.raster_panel(paths$svg, label = name))
  if (!is.null(paths$png)) return(.raster_panel(paths$png, label = name))

  message(sprintf("WARNING: no SVG/RDS/PNG for '%s' - blank placeholder", name))
  .missing_panels <<- c(.missing_panels, name)
  ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0.5, y = 0.5,
                      label = paste0("[", name, "\nnot found]"),
                      size = 3, colour = "grey50") +
    ggplot2::theme_void() +
    ggplot2::theme(plot.background = ggplot2::element_rect(fill = "grey95", colour = "grey70"))
}

load_svg <- function(path) {
  if (!file.exists(path)) {
    message(sprintf("WARNING: schematic '%s' not found — blank placeholder", path))
    .missing_panels <<- c(.missing_panels, path)
    return(
      ggplot2::ggplot() +
        ggplot2::annotate("text", x = 0.5, y = 0.5,
                          label = paste0("[", basename(path), "\nnot found]"),
                          size = 3, colour = "grey50") +
        ggplot2::theme_void() +
        ggplot2::theme(plot.background = ggplot2::element_rect(fill = "grey95", colour = "grey70"))
    )
  }
  message(sprintf("Loading SVG '%s'", basename(path)))
  .svg_to_panel(path, label = basename(path))
}

save_figure <- function(fig, name, width, height) {
  if (width  > COL2)  warning(name, ": width ",  width,  " in exceeds 2-col max (", COL2,  " in)")
  if (height > MAX_H) warning(name, ": height ", height, " in exceeds recommended max (", MAX_H, " in)")
  if (height > ABS_H) stop(name, ": height ", height, " in exceeds absolute page height (", ABS_H, " in)")

  dir.create("Plots_For_Paper/Assembled", showWarnings = FALSE)
  base <- file.path("Plots_For_Paper/Assembled", name)

  ggsave(paste0(base, ".pdf"), fig,
         width = width, height = height, units = "in",
         device = cairo_pdf)

  ggsave(paste0(base, ".svg"), fig,
         width = width, height = height, units = "in")

  ggsave(paste0(base, ".png"), fig,
         width = width, height = height, units = "in",
         dpi = 600, bg = "white")

  message(sprintf("%-20s  %.2f x %.2f in  →  %s", name, width, height, base))
}

compose <- function(..., tag = "A") {
  (...) + plot_annotation(tag_levels = tag) & TAG_THEME
}

p1a <- load_svg("Plots_For_Paper/Fig1a_OverviewGroups.svg")
p1b <- load_svg("Plots_For_Paper/Fig1b_TimelineOverview.svg")
p1c <- load_panel("Number_Cells_Overview")
p1d <- load_panel("Overview_tissue_DimPlot_NR_wLegend")

p1e <- load_panel("DotPlot_CellGroups")
p1f <- load_panel("QPCA_compariative")
p1g <- load_panel("CorrelationAGandSP")

p1ab <- (p1a / p1b) + plot_layout(heights = c(1.45, 1))

SHOW_MOUSE_GRID <- FALSE
p1c_mice <- if (SHOW_MOUSE_GRID) load_panel("Number_Cells_MouseGrid_bare") else NULL

row1 <- if (is.null(p1c_mice)) {
  (p1ab | p1c) + plot_layout(widths = c(1, 1.8))
} else {
  (p1ab | p1c | p1c_mice) + plot_layout(widths = c(1, 1.7, 0.35))
}

row3 <- (p1f | p1g) + plot_layout(widths = c(1.8, 1.6))

fig1_tags <- if (is.null(p1c_mice)) "A" else
  list(c("A", "B", "C", "", "D", "E", "F", "G"))

fig1 <- row1 / (p1d | p1e) / row3 +
  plot_layout(heights = c(1, 1.15, 0.85)) +
  plot_annotation(tag_levels = fig1_tags) & TAG_THEME

save_figure(fig1, "Overview_Variance", width = COL2, height = MAX_H)

p2a <- load_panel("BarplotNumberDEGsPerTissue_SP", align = TRUE)
p2b_hist  <- load_panel("Histogram_mRNA_freq", align = TRUE)
p2b_annot <- load_panel("Histogram_mRNA_freq_annot")
p2c <- load_panel("DotPlotRibosomal", align = TRUE)
p2d <- load_panel("PerMouseConsistency", align = TRUE)
p2e <- load_panel("Pathway_SP_colored", align = TRUE)
p2f <- load_panel("Heatmap_Pathways_POOLED")
.icon_row <- function(svg_path, panel, icon_frac = 0.16) {
  plot_grid(icon_panel(svg_path), panel, nrow = 1,
            rel_widths = c(icon_frac, 1))
}
p2g <- plot_grid(
  .icon_row("Plots_For_Paper/earth.svg", load_panel("CellChat_SCAT_COLLAGEN_HC")),
  .icon_row("Plots_For_Paper/iss.svg",   load_panel("CellChat_SCAT_COLLAGEN_LAR")),
  ncol = 1)

row1 <- plot_grid(p2a, p2b_hist, p2c, nrow = 1,
                  rel_widths = c(1.3, 1.6, 1.0),
                  align = "h", axis = "tb",
                  labels = c("A", "B", "C"), label_size = 9,
                  label_fontface = "bold", label_fontfamily = "sans")

row2 <- plot_grid(p2d, p2e, nrow = 1,
                  rel_widths = c(1.25, 1),
                  align = "h", axis = "tb",
                  labels = c("D", "E"), label_size = 9,
                  label_fontface = "bold", label_fontfamily = "sans")

row3 <- plot_grid(p2f, p2g, nrow = 1,
                  rel_widths = c(2.15, 0.85),
                  labels = c("F", "G"), label_size = 9,
                  label_fontface = "bold", label_fontfamily = "sans")

fig2 <- plot_grid(row1, row2, row3, ncol = 1, rel_heights = c(1, 1.0, 1.4))

save_figure(fig2, "SpaceResponse_Recurrent", width = COL2, height = MAX_H)

p3a <- load_panel("Upset_Gene_Groups")
p3b <- load_panel("Number_Specific_Tissue_DEGs")
p3c <- load_panel("Number_Specific_CellGroup_DEGs")
p3d <- load_panel("ORA_Tissue_ByCelltype")
p3e <- load_panel("ORA_CellCluster_ByTissue")
p3f <- load_panel("Overview_Specific_RNA")

fig3col1 <- (p3a / (p3b | p3c)) + plot_layout(heights = c(1, 1.15))

fig3row1 <- (fig3col1 | p3d) + plot_layout(widths = c(1.55, 1))

fig3 <- fig3row1 / (p3e | p3f) +
  plot_layout(heights = c(1.2, 1.15)) +
  plot_annotation(tag_levels = "A") & TAG_THEME

save_figure(fig3, "SpaceSpecificity", width = COL2, height = MAX_H)

p4a <- load_panel("Pathway_AG_colored")
p4b <- load_panel("Age_Recurrent_Sets")
p4c <- load_panel("Age_Inflammation_PerMouse")

fig4row1 <- (p4a | p4c) + plot_layout(widths = c(1.35, 1))

fig4 <- fig4row1 / p4b +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(tag_levels = list(c("A", "C", "B"))) & TAG_THEME

save_figure(fig4, "AgeResponse_Pathways", width = COL2, height = 5.9)

.go_suffix <- sprintf("_%s_%s_%s_go_all", .fig_cfg$deg_method,
                      .fig_cfg$celltype_column, .fig_cfg$rank_method)

pS4_main      <- load_panel("PooledVsStratified")
pS4_partition <- load_panel("RibosomalScatter")

figS4 <- pS4_main / pS4_partition +
  plot_layout(heights = c(8.5, 4.5))

save_figure(figS4, "PooledVsStrata", width = COL2, height = 13.0 / 2.54)

pS5ab <- load_panel("Stability")
pS5c  <- load_panel(sprintf("DEGMethod_Comparison_%s_signed_p_hallmark_all",
                            .fig_cfg$celltype_column), align = TRUE)
pS5d  <- load_panel("AUCC_Concordance", align = TRUE)

figS5 <- pS5ab / (pS5c | pS5d) +
  plot_layout(heights = c(8.5, 5.5)) +
  plot_annotation(tag_levels = list(c("", "C", "D"))) & TAG_THEME

save_figure(figS5, "AnalysisStability", width = COL2, height = 14.0 / 2.54)

pS6 <- load_panel("Systemic_Genes_Heatmap")

figS6 <- pS6

save_figure(figS6, "RecurrentGenesDetail", width = COL2, height = MAX_H)

pS7a <- load_panel(paste0("Pathway_SP_colored", .go_suffix))
pS7b <- load_panel(paste0("Heatmap_Pathways_POOLED", .go_suffix))
pS7c <- load_panel("Heatmap_Pathways_SPY")
pS7d <- load_panel("Heatmap_Pathways_SPO")

figS7 <- pS7a / pS7b / (pS7c | pS7d) +
  plot_layout(heights = c(2.05, 2.36, 4.20)) +
  plot_annotation(tag_levels = "A") & TAG_THEME

save_figure(figS7, "PathwayAlternatives", width = COL2, height = 2.05 + 2.36 + 4.20)

figS8 <- load_panel("CellChat_SCAT_S5_Overview")

save_figure(figS8, "CellChatSCAT", width = COL1, height = ABS_H)

pS9a <- load_panel("TissueSpecific_ECM_DEGs")
pS9b <- load_panel("CellClusterSpecific_DEGs")

figS9 <- pS9a / pS9b +
  plot_layout(heights = c(11.5, 11.36)) +
  plot_annotation(tag_levels = "A") & TAG_THEME

save_figure(figS9, "TissueClusterSpecificDetail", width = COL2, height = (11.5 + 11.36) / 2.54)

pS11a <- load_panel("BarplotNumberDEGsPerTissue_AG")
pS11b <- load_panel("ScatterPlotNumDEGs_HCvsLAR")
pS11c <- load_panel("Significant_Correlations_AG")
pS11d <- load_panel("Upset_Gene_Groups_Age")
pS11e <- load_panel("Heatmap_Pathways_AGS")
pS11f <- load_panel("Heatmap_Pathways_AGE")

figS11 <- pS11a / (pS11b | pS11c | pS11d) / (pS11e | pS11f) +
  plot_layout(heights = c(6.0, 5.5, 11.36)) +
  plot_annotation(tag_levels = "A") & TAG_THEME

save_figure(figS11, "AgeBurdenAndPathways", width = COL2, height = ABS_H)

pS12ad <- load_panel("InteractionModel_TopGenes")
pS12ef <- load_panel("Interaction_Model_Validation")

.s12_design <- "
AAAA
BBBB
"

figS12 <- pS12ad + pS12ef +
  plot_layout(design = .s12_design, heights = c(15.2, 7.0)) +
  plot_annotation(tag_levels = list(c("", ""))) & TAG_THEME

save_figure(figS12, "InteractionModel", width = COL2, height = ABS_H)

figS14 <- load_panel("DotPlot_SpecificityScore")

save_figure(figS14, "SimilarityAndSpecificity", width = COL1_5, height = 3.1)

pS15 <- load_panel("InteractionPerMouse")

figS15 <- pS15

save_figure(figS15, "InteractionPerMouse", width = COL2, height = ABS_H)

manifest <- file.path("Plots_For_Paper", "Assembled", "MISSING_PANELS.txt")
if (length(.missing_panels) > 0) {
  writeLines(c(
    "# Panels that could not be resolved during figure assembly.",
    "# Each appears as a grey [name not found] placeholder in the output,",
    "# so these figures are NOT submission-ready.",
    paste0("# Generated ", format(Sys.time(), "%Y-%m-%d %H:%M")),
    "",
    unique(.missing_panels)
  ), manifest)
  message("\n", strrep("=", 70))
  message(sprintf("WARNING: %d panel(s) missing — placeholders used. See %s",
                  length(unique(.missing_panels)), manifest))
  for (p in unique(.missing_panels)) message("  - ", p)
  message(strrep("=", 70))
} else {
  if (file.exists(manifest)) unlink(manifest)
  message("\nAll panels resolved.")
}

if (length(.rasterised_panels) > 0) {
  message("\n", strrep("=", 70))
  message(sprintf("WARNING: %d panel(s) rasterised — the PDFs are not fully vector:",
                  length(unique(.rasterised_panels))))
  for (p in unique(.rasterised_panels)) message("  - ", p)
  message(strrep("=", 70))
} else {
  message("All panels rendered as vector.")
}

message("\nDone. Figures in Plots_For_Paper/Assembled/")
