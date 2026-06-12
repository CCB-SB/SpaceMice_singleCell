library(ggplot2)
library(ggrepel)
library(cowplot)

source("Unknown_Rscripts/Plots_theme.R")

W_CM <- 7.25 * 2.54   # 18.4 cm
H_CM <- 9.00 * 2.54   # 22.9 cm
PANEL_IN <- W_CM * 0.5 / 2.54   # half-page square panel

colors <- read.csv("data/colors.csv")
color_v <- colors$Color
names(color_v) <- colors$ID

Tissues         <- snakemake@params$tissues
deg_method      <- snakemake@params$deg_method
celltype_column <- snakemake@params$celltype_column

RPS_PATTERN <- "^Rp[sl]|^Rplp|^Rpsa"

load_scatter_data <- function(ribo = TRUE) {
  degs <- do.call(rbind, lapply(Tissues, function(tissue) {
    f <- paste0("Results/", tissue, "/DEGs/de_", deg_method,
                "_for_", celltype_column, ".csv")
    d <- tryCatch(read.csv(f, stringsAsFactors = FALSE),
                  error = function(e) data.frame())
    if (nrow(d) == 0) return(NULL)
    d$Tissue <- tissue
    d
  }))
  if (is.null(degs) || nrow(degs) == 0) return(NULL)

  rps_genes <- grep(RPS_PATTERN, unique(degs$gene), value = TRUE)
  degs <- if (ribo) degs[degs$gene %in% rps_genes, ]
          else       degs[!degs$gene %in% rps_genes, ]

  spy <- degs[degs$contrast == "HCvsLAR" & degs$subset_group == 4, ]
  spo <- degs[degs$contrast == "HCvsLAR" & degs$subset_group == 9, ]

  # Same filtering for both: p_val_adj < 0.05, |FC| > 0.5, inner merge
  degs <- degs[!is.na(degs$p_val_adj) & degs$p_val_adj < 0.05 &
               abs(degs$avg_log2FC) > 0.5, ]
  spy <- degs[degs$contrast == "HCvsLAR" & degs$subset_group == 4, ]
  spo <- degs[degs$contrast == "HCvsLAR" & degs$subset_group == 9, ]
  merge(spy, spo, by = c("gene", "celltype", "Tissue"))
}

# ── Shared scatter theme ──────────────────────────────────────────────────────
scatter_theme <- theme(
  plot.title      = element_blank(),
  axis.title = element_text(size = 8),
  axis.text       = element_text(size = 6),
  legend.position = "none",
  plot.margin     = margin(2, 3, 2, 2, "mm"),
  aspect.ratio    = 1
)

make_scatter <- function(dtp, lim, label_opposite = TRUE) {
  p <- ggplot(dtp, aes(x = avg_log2FC.x, y = avg_log2FC.y, color = Tissue)) +
    geom_point(alpha = 0.5, size = 0.5) +
    scale_color_manual(values = color_v) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray", linewidth = 0.3) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray", linewidth = 0.3) +
    theme_mouseonaut() + scatter_theme +
    xlab("avg. log2(fold-change) in SPY") + ylab("avg. log2(fold-change) in SPO") +
    scale_x_continuous(limits = c(-lim, lim)) +
    scale_y_continuous(limits = c(-lim, lim))

  if (label_opposite) {
    opp <- dtp[dtp$avg_log2FC.x * dtp$avg_log2FC.y < 0, ]
    p <- p + geom_text_repel(data = opp, aes(label = gene),
                              size = 5 / .pt, max.overlaps = 20,
                              fontface = "italic", show.legend = FALSE)
  }
  p
}

# ── Inset for Q2 (upper-left: SPY−, SPO+) and Q4 (lower-right: SPY+, SPO−) ──
make_inset <- function(dtp, xlim, ylim) {
  sub <- dtp[dtp$avg_log2FC.x >= xlim[1] & dtp$avg_log2FC.x <= xlim[2] &
             dtp$avg_log2FC.y >= ylim[1] & dtp$avg_log2FC.y <= ylim[2], ]
  if (nrow(sub) == 0) return(NULL)
  # Adapt axis limits to the actual data range
  xr <- range(sub$avg_log2FC.x, finite = TRUE)
  yr <- range(sub$avg_log2FC.y, finite = TRUE)
  xpad <- diff(xr) * 0.15; if (xpad == 0) xpad <- 0.1
  ypad <- diff(yr) * 0.15; if (ypad == 0) ypad <- 0.1
  ggplot(sub, aes(x = avg_log2FC.x, y = avg_log2FC.y, color = Tissue)) +
    geom_point(size = 0.5, alpha = 0.7) +
    geom_text_repel(aes(label = gene), size = 4.5 / .pt, max.overlaps = 30,
                    fontface = "italic", show.legend = FALSE) +
    scale_color_manual(values = color_v) +
    theme_mouseonaut() +
    theme(legend.position = "none",
          axis.title = element_blank(),
          axis.text = element_text(size = 6),
          plot.background = element_rect(fill = "white", color = "gray70", linewidth = 0.3),
          plot.margin = margin(1, 1, 1, 1, "mm"),
          aspect.ratio = 1) +
    coord_cartesian(xlim = c(xr[1] - xpad, xr[2] + xpad),
                    ylim = c(yr[1] - ypad, yr[2] + ypad))
}

add_insets <- function(main_plot, dtp, lim) {
  q2 <- make_inset(dtp, xlim = c(-lim, 0), ylim = c(0, lim))   # SPY−, SPO+
  q4 <- make_inset(dtp, xlim = c(0, lim),  ylim = c(-lim, 0))   # SPY+, SPO−
  p <- ggdraw(main_plot)
  if (!is.null(q2)) p <- p + draw_plot(q2, x = 0.02, y = 0.55, width = 0.35, height = 0.38)
  if (!is.null(q4)) p <- p + draw_plot(q4, x = 0.63, y = 0.05, width = 0.35, height = 0.38)
  p
}

# ── Ribosomal ─────────────────────────────────────────────────────────────────
LIM_RIBO    <- 10  # same scale as non-ribosomal
LIM_NONRIBO <- 10

dtp_ribo <- load_scatter_data(ribo = TRUE)
if (!is.null(dtp_ribo) && nrow(dtp_ribo) > 0) {
  p_ribo <- make_scatter(dtp_ribo, lim = LIM_RIBO, label_opposite = TRUE)
} else {
  p_ribo <- ggplot() + theme_void() + annotate("text", x=0.5, y=0.5, label="No ribosomal DEGs")
}

save_plot(snakemake@output[[1]], p_ribo,
          width = PANEL_IN, height = PANEL_IN)

# ── Non-ribosomal (with insets) ───────────────────────────────────────────────
dtp_nonribo <- load_scatter_data(ribo = FALSE)
if (!is.null(dtp_nonribo) && nrow(dtp_nonribo) > 0) {
  p_nr      <- make_scatter(dtp_nonribo, lim = LIM_NONRIBO, label_opposite = FALSE)
  p_nonribo <- add_insets(p_nr, dtp_nonribo, lim = LIM_NONRIBO)
} else {
  p_nonribo <- ggplot() + theme_void() + annotate("text", x=0.5, y=0.5, label="No non-ribosomal DEGs")
}

save_plot(snakemake@output[[2]], p_nonribo,
          width = PANEL_IN, height = PANEL_IN)

# ── Shared tissue legend (output 3) ──────────────────────────────────────────
legend_plot <- ggplot(data.frame(Tissue = names(color_v), x = 1, y = seq_along(color_v)),
                      aes(x = x, y = y, color = Tissue)) +
  geom_point(size = 2) +
  scale_color_manual(values = color_v, name = "Tissue") +
  theme_void() +
  theme(legend.text      = element_text(size = 6),
        legend.title     = element_text(size = 7),
        legend.key.size  = unit(3, "mm"),
        legend.position  = "right")
leg <- get_legend(legend_plot)
save_plot(snakemake@output[[3]], ggdraw() + draw_grob(leg), width = 3, height = 5)
