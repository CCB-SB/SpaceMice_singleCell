library(ggplot2)
library(ggrepel)
library(cowplot)

source("Scripts/Functions/Plots_theme.R")

W_CM        <- 7.25 * 2.54
H_CM        <- 9.00 * 2.54
PANEL_IN    <- W_CM * 0.5 / 2.54
LIM         <- 10
RPS_PATTERN <- "^Rp[sl]|^Rplp|^Rpsa"

colors  <- read.csv("data/colors.csv")
color_v <- setNames(colors$Color, colors$ID)

Tissues         <- snakemake@params$tissues
celltype_column <- snakemake@params$celltype_column
deg_methods     <- snakemake@params$deg_methods

load_scatter <- function(deg_method, ribo) {
  degs <- do.call(rbind, lapply(Tissues, function(tissue) {
    f <- paste0("Results/", tissue, "/DEGs/de_", deg_method,
                "_for_", celltype_column, ".csv")
    d <- tryCatch(read.csv(f, stringsAsFactors = FALSE),
                  error = function(e) NULL)
    if (is.null(d) || nrow(d) == 0) return(NULL)
    d$Tissue <- tissue
    d
  }))
  if (is.null(degs) || nrow(degs) == 0) return(NULL)
  rps <- grep(RPS_PATTERN, unique(degs$gene), value = TRUE)
  degs <- if (ribo) degs[degs$gene %in% rps, ] else degs[!degs$gene %in% rps, ]
  degs <- degs[!is.na(degs$p_val_adj) & degs$p_val_adj < 0.05 &
               abs(degs$avg_log2FC) > 0.5, ]
  spy <- degs[degs$contrast == "HCvsLAR" & degs$subset_group == 4, ]
  spo <- degs[degs$contrast == "HCvsLAR" & degs$subset_group == 9, ]
  merge(spy, spo, by = c("gene", "celltype", "Tissue"))
}

scatter_theme <- theme(
  plot.title   = element_blank(),
  plot.subtitle = element_text(size = 7, hjust = 0, margin = margin(b = 1)),
  axis.title   = element_text(size = 8),
  axis.text    = element_text(size = 6),
  legend.position = "none",
  plot.margin  = margin(2, 3, 2, 2, "mm"),
  aspect.ratio = 1
)

MAX_LABELS <- 12L

make_scatter <- function(dtp, label_opposite, subtitle = NULL) {
  p <- ggplot(dtp, aes(x = avg_log2FC.x, y = avg_log2FC.y, color = Tissue)) +
    geom_point(alpha = 0.5, size = 0.5) +
    scale_color_manual(values = color_v) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray", linewidth = 0.3) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray", linewidth = 0.3) +
    theme_mouseonaut() + scatter_theme +
    labs(subtitle = subtitle) +
    xlab("avg. log2FC in SPY") + ylab("avg. log2FC in SPO") +
    scale_x_continuous(limits = c(-LIM, LIM)) +
    scale_y_continuous(limits = c(-LIM, LIM))
  if (label_opposite) {
    opp <- dtp[dtp$avg_log2FC.x * dtp$avg_log2FC.y < 0, ]
    if (nrow(opp) > MAX_LABELS) {
      d <- sqrt(opp$avg_log2FC.x^2 + opp$avg_log2FC.y^2)
      opp <- opp[order(d, decreasing = TRUE), ][seq_len(MAX_LABELS), ]
    }
    p <- p + geom_text_repel(data = opp, aes(label = gene),
                              size = 5 / .pt, max.overlaps = Inf,
                              box.padding = 0.4, point.padding = 0.15,
                              min.segment.length = 0, segment.size = 0.2,
                              force = 4, seed = 1,
                              fontface = "italic", show.legend = FALSE)
  }
  p
}

make_inset <- function(dtp, xlim, ylim) {
  sub <- dtp[dtp$avg_log2FC.x >= xlim[1] & dtp$avg_log2FC.x <= xlim[2] &
             dtp$avg_log2FC.y >= ylim[1] & dtp$avg_log2FC.y <= ylim[2], ]
  if (nrow(sub) == 0) return(NULL)
  xr <- range(sub$avg_log2FC.x, finite = TRUE)
  yr <- range(sub$avg_log2FC.y, finite = TRUE)
  xpad <- max(diff(xr) * 0.15, 0.1); ypad <- max(diff(yr) * 0.15, 0.1)
  ggplot(sub, aes(x = avg_log2FC.x, y = avg_log2FC.y, color = Tissue)) +
    geom_point(size = 0.5, alpha = 0.7) +
    geom_text_repel(aes(label = gene), size = 4.5 / .pt, max.overlaps = 30,
                    fontface = "italic", show.legend = FALSE) +
    scale_color_manual(values = color_v) +
    theme_mouseonaut() +
    theme(legend.position = "none", axis.title = element_blank(),
          axis.text = element_text(size = 6),
          plot.background = element_rect(fill = "white", color = "gray70", linewidth = 0.3),
          plot.margin = margin(1, 1, 1, 1, "mm"), aspect.ratio = 1) +
    coord_cartesian(xlim = c(xr[1] - xpad, xr[2] + xpad),
                    ylim = c(yr[1] - ypad, yr[2] + ypad))
}

add_insets <- function(main_plot, dtp) {
  q2 <- make_inset(dtp, xlim = c(-LIM, 0), ylim = c(0, LIM))
  q4 <- make_inset(dtp, xlim = c(0, LIM),  ylim = c(-LIM, 0))
  p  <- ggdraw(main_plot)
  if (!is.null(q2)) p <- p + draw_plot(q2, x = 0.17, y = 0.50, width = 0.33, height = 0.36)
  if (!is.null(q4)) p <- p + draw_plot(q4, x = 0.63, y = 0.17, width = 0.33, height = 0.36)
  p
}

blank <- function(msg) ggplot() + theme_void() +
  annotate("text", x = 0.5, y = 0.5, label = msg, size = 7 / .pt)

STATE_FILL <- c(
  "same direction, significant"     = "#2166AC",
  "same direction, not significant" = "#92C5DE",
  "opposite direction"              = "#D6604D",
  "gene not fitted"                 = "#BABABA",
  "cell type not tested"            = "#E5E5E5"
)
STATE_INK <- c(
  "same direction, significant"     = "white",
  "same direction, not significant" = "black",
  "opposite direction"              = "white",
  "gene not fitted"                 = "black",
  "cell type not tested"            = "black"
)

make_partition <- function(csv_path) {
  d <- read.csv(csv_path, stringsAsFactors = FALSE)
  d$frac <- d$n / d$total
  d$bar  <- sprintf("%s DEGs vs the %s fit", d$focus, d$other)

  d$bar   <- factor(d$bar, levels = rev(unique(d$bar)))
  d$label <- factor(d$label, levels = unique(d$label))

  d$pct_lab <- ifelse(d$frac >= 0.08, sprintf("%.0f%%", 100 * d$frac), "")

  per_bar <- do.call(rbind, lapply(split(d, d$bar, drop = TRUE), function(b) {
    data.frame(bar    = b$bar[1],
               chance = 0.5 * sum(b$frac[b$testable]),
               total  = b$total[1])
  }))

  ggplot(d, aes(x = frac, y = bar, fill = label)) +
    geom_col(width = 0.6, position = position_stack(reverse = TRUE),
             color = "white", linewidth = 0.2) +
    geom_text(aes(label = pct_lab, color = label),
              position = position_stack(vjust = 0.5, reverse = TRUE),
              size = 6 / .pt, show.legend = FALSE) +
    geom_segment(data = per_bar, inherit.aes = FALSE,
                 aes(x = chance, xend = chance,
                     y = as.numeric(bar) - 0.38, yend = as.numeric(bar) + 0.38),
                 linetype = "dashed", linewidth = 0.4) +
    geom_text(data = per_bar[1, , drop = FALSE], inherit.aes = FALSE,
              aes(x = chance, y = as.numeric(bar) + 0.42),
              label = "chance", vjust = 0, hjust = 0.5, size = 5.5 / .pt) +
    geom_text(data = per_bar, inherit.aes = FALSE,
              aes(x = 1.02, y = bar,
                  label = sprintf("n = %s", format(total, big.mark = ","))),
              hjust = 0, size = 6 / .pt) +
    scale_fill_manual(values = STATE_FILL, name = NULL, drop = FALSE) +
    scale_color_manual(values = STATE_INK, guide = "none") +
    scale_x_continuous(limits = c(0, 1.2), breaks = seq(0, 1, 0.25),
                       labels = function(x) sprintf("%.0f%%", 100 * x),
                       expand = c(0, 0)) +
    xlab("share of that stratum's DEGs") +
    theme_mouseonaut() +
    theme(
      axis.title.y    = element_blank(),
      axis.title.x    = element_text(size = 8),
      axis.text       = element_text(size = 6),
      panel.grid.major.y = element_blank(),
      legend.position = "bottom",
      legend.text     = element_text(size = 6),
      legend.key.size = grid::unit(3, "mm"),
      legend.margin   = margin(0, 0, 0, 0),
      plot.margin     = margin(2, 3, 2, 2, "mm")
    ) +
    guides(fill = guide_legend(nrow = 2, byrow = TRUE))
}

include_scatters_requested <- function(default = TRUE) {
  if (!exists("snakemake")) return(default)
  v <- tryCatch(snakemake@params[["include_scatters"]], error = function(e) NULL)
  if (is.null(v) || !length(v)) default else as.logical(v)[1]
}

INCLUDE_SCATTERS <- include_scatters_requested()

panels <- list()
for (m in if (INCLUDE_SCATTERS) deg_methods else character(0)) {
  d_nr <- load_scatter(m, ribo = FALSE)
  p_nr <- if (!is.null(d_nr) && nrow(d_nr) > 0)
    add_insets(make_scatter(d_nr, label_opposite = FALSE,
                            subtitle = sprintf("%s, non-ribosomal genes", m)),
               d_nr)
  else blank("No non-ribosomal DEGs")

  d_r  <- load_scatter(m, ribo = TRUE)
  p_r  <- if (!is.null(d_r) && nrow(d_r) > 0)
    make_scatter(d_r, label_opposite = TRUE,
                 subtitle = sprintf("%s, ribosomal genes (up to %d opposite-direction genes labelled)",
                                    m, MAX_LABELS))
  else blank("No ribosomal DEGs")

  panels <- c(panels, list(p_nr, p_r))
}

.first  <- first_panel_label("A")
.letters <- panel_letters(.first, length(panels) + 1L)

n_rows      <- ceiling(length(panels) / 2)
scatter_cm  <- H_CM * n_rows / 2

PARTITION_CM <- 4.5

conc_csv <- if ("concordance" %in% names(snakemake@input))
  snakemake@input$concordance else NULL

if (is.null(conc_csv) && length(panels) == 0) {
  stop("FigureS11_RibosomalScatter.R: nothing to draw -- params.include_scatters ",
       "is FALSE and no `concordance` input was given, so the figure would be ",
       "empty. Either drop include_scatters from this rule (it defaults to ",
       "TRUE) or give it the concordance CSV as an input.")
}

partition_letter <- .letters[length(panels) + 1L]

if (length(panels) == 0) {
  grid     <- plot_grid(make_partition(conc_csv), labels = partition_letter,
                        label_size = 9)
  total_cm <- PARTITION_CM
} else if (is.null(conc_csv)) {
  grid     <- plot_grid(plotlist = panels, ncol = 2,
                        labels = .letters[seq_along(panels)], label_size = 9)
  total_cm <- scatter_cm
} else {
  scatter_grid <- plot_grid(plotlist = panels, ncol = 2,
                            labels = .letters[seq_along(panels)], label_size = 9)
  grid <- plot_grid(scatter_grid, make_partition(conc_csv), ncol = 1,
                    rel_heights = c(scatter_cm, PARTITION_CM),
                    labels = c("", partition_letter),
                    label_size = 9)
  total_cm <- scatter_cm + PARTITION_CM
}

dir.create(dirname(snakemake@output[[1]]), recursive = TRUE, showWarnings = FALSE)
save_plot(snakemake@output[[1]], grid,
          width = W_CM, height = total_cm, units = "cm")
