library(ggplot2)
library(data.table)
library(stringr)
library(cowplot)

source("Scripts/Functions/Plots_theme.R")

colors <- read.csv("data/colors.csv")
color_v <- colors$Color
names(color_v) <- colors$ID

celltype_specific <- read.csv("Analysis/Celltype_Specific_Space.csv")
all_degs <- read.csv("Analysis/Space_Overlap.csv")

freq_ct         <- as.data.table(table(celltype_specific$celltype, celltype_specific$Tissue))
freq_ct_general <- as.data.table(table(all_degs$celltype, all_degs$Tissue))
freq <- merge(freq_ct, freq_ct_general, by = c("V1", "V2"))
freq$quot <- freq$N.x / freq$N.y
freq <- freq[is.finite(freq$quot) & freq$N.y > 0, ]
freq <- freq[order(freq$quot, decreasing = TRUE), ]

freq$V2_label <- str_replace(freq$V2, "Non-myeloid", "Nm.")
freq$V2_label <- str_replace(freq$V2_label, "Myeloid", "M.")
freq$V2_label <- str_replace(freq$V2_label, "_", " ")
freq$V2_label <- factor(
  freq$V2_label,
  levels = unique(freq$V2_label)[
    order(sapply(unique(freq$V2_label),
                 function(ct) max(freq$quot[freq$V2_label == ct])),
          decreasing = TRUE)
  ]
)

MIN_QUOT     <- 0.15
MAX_SPECIFIC <- 8

MAX_GENES_NAMED <- MAX_SPECIFIC
MAX_LABELS      <- 15

x_max   <- ceiling(max(freq$quot, na.rm = TRUE) * 20) / 20
x_fixed <- x_max + 0.06

label_data <- freq[freq$quot > MIN_QUOT &
                   freq$N.x <= MAX_SPECIFIC, , drop = FALSE]
message(sprintf("plot_celltype_specific_deg_share: %d of %d cell types selected (quot > %.2f, <= %d specific genes); at most %d labelled",
                nrow(label_data), nrow(freq), MIN_QUOT, MAX_SPECIFIC,
                MAX_LABELS))

excluded <- freq[freq$quot > MIN_QUOT & freq$N.x > MAX_SPECIFIC, , drop = FALSE]
if (nrow(excluded) > 0)
  message(sprintf("plot_celltype_specific_deg_share: above the %d-gene ceiling, NOT labelled: %s",
                  MAX_SPECIFIC,
                  paste(sprintf("%s (%s) %d/%d", excluded$V1, excluded$V2,
                                excluded$N.x, excluded$N.y), collapse = "; ")))

WEAK_DENOMINATOR <- 20
weak <- label_data[label_data$N.y < WEAK_DENOMINATOR, , drop = FALSE]
if (nrow(weak) > 0)
  message(sprintf("plot_celltype_specific_deg_share: CAPTION -- %d labelled cell type(s) rest on fewer than %d total DEGs: %s",
                  nrow(weak), WEAK_DENOMINATOR,
                  paste(sprintf("%s (%s) %d/%d", weak$V1, weak$V2,
                                weak$N.x, weak$N.y), collapse = "; ")))

segs1 <- segs2 <- segs3 <- label_ct <- label_genes <- NULL

if (nrow(label_data) > 0) {
  label_data$genes_str <- sapply(seq_len(nrow(label_data)), function(i) {
    sub <- celltype_specific[
      celltype_specific$celltype == label_data$V1[i] &
      celltype_specific$Tissue   == label_data$V2[i], ]
    g <- sort(unique(sub$gene))
    if (length(g) <= MAX_GENES_NAMED) paste(g, collapse = ", ")
    else sprintf("%s specific genes", format(length(g), big.mark = ","))
  })

  label_data <- label_data[order(label_data$V2,
                                 -label_data$quot,
                                 -label_data$N.y), ]
  dropped_second <- label_data[duplicated(label_data$V2), , drop = FALSE]
  label_data     <- label_data[!duplicated(label_data$V2), , drop = FALSE]
  if (nrow(dropped_second) > 0)
    message(sprintf("plot_celltype_specific_deg_share: not labelled, second in their tissue: %s",
                    paste(sprintf("%s (%s) %d/%d", dropped_second$V1,
                                  dropped_second$V2, dropped_second$N.x,
                                  dropped_second$N.y), collapse = "; ")))

  label_data$y_dot <- as.integer(label_data$V2_label)

  label_data <- label_data[order(-label_data$quot), ][seq_len(min(nrow(label_data), MAX_LABELS)), ]
  label_data <- label_data[order(label_data$y_dot, -label_data$quot), ]

  n_labels <- nrow(label_data)
  n_levels <- nlevels(freq$V2_label)
  label_data$y_lab <- if (n_labels == 1) label_data$y_dot else
    seq(1, n_levels, length.out = n_labels)

  knee_hi <- x_max + 0.03
  knee_lo <- max(0.35 * x_max, min(label_data$quot, na.rm = TRUE) + 0.04)
  x_gut   <- if (n_labels == 1) knee_hi else
    seq(knee_hi, knee_lo, length.out = n_labels)
  x_gut <- pmax(x_gut, label_data$quot + 0.03)

  segs1 <- data.frame(
    x = label_data$quot, y = label_data$y_dot,
    xend = x_gut,        yend = label_data$y_dot
  )
  segs2 <- data.frame(
    x = x_gut,           y = label_data$y_dot,
    xend = x_fixed,      yend = label_data$y_lab
  )
  segs3 <- NULL

  .segments_cross <- function(a, b) {
    side <- function(px, py, qx, qy, rx, ry)
      (qx - px) * (ry - py) - (qy - py) * (rx - px)
    d1 <- side(b$x, b$y, b$xend, b$yend, a$x,    a$y)
    d2 <- side(b$x, b$y, b$xend, b$yend, a$xend, a$yend)
    d3 <- side(a$x, a$y, a$xend, a$yend, b$x,    b$y)
    d4 <- side(a$x, a$y, a$xend, a$yend, b$xend, b$yend)
    d1 * d2 < 0 && d3 * d4 < 0
  }
  leaders  <- rbind(segs1, segs2)
  n_cross  <- 0
  if (nrow(leaders) > 1) {
    for (a in seq_len(nrow(leaders) - 1))
      for (b in (a + 1):nrow(leaders))
        if (.segments_cross(leaders[a, ], leaders[b, ])) n_cross <- n_cross + 1
  }
  if (n_cross > 0) {
    message(sprintf(paste("plot_celltype_specific_deg_share: staggered leader lines cross %d times;",
                          "falling back to a single gutter at x_max."), n_cross))
    x_gut      <- rep(x_max + 0.01, n_labels)
    segs1$xend <- x_gut
    segs2$x    <- x_gut
  } else {
    message(sprintf("plot_celltype_specific_deg_share: leader lines turn at %s%% specificity",
                    paste(round(x_gut * 100), collapse = ", ")))
  }

  label_ct <- data.frame(
    x     = x_fixed + 0.005,
    y     = label_data$y_lab + 0.2,
    label = stringr::str_wrap(as.character(label_data$V1), width = 20)
  )
  label_genes <- data.frame(
    x     = x_fixed + 0.005,
    y     = label_data$y_lab - 0.2,
    label = stringr::str_wrap(label_data$genes_str, width = 20)
  )
}

x_brk <- pretty(c(0, x_max), n = 4)
x_brk <- x_brk[x_brk <= x_max]

plot <- ggplot(freq, aes(x = quot, y = V2_label)) +
  geom_point(aes(color = V2, fill = V2, size = N.x), shape = 21, alpha = 0.5) +
  theme_mouseonaut() +
  scale_x_continuous(breaks = x_brk, labels = round(x_brk * 100)) +
  ylab("") + xlab("% cell type specific DEGs") +
  scale_color_manual(values = color_v) +
  scale_fill_manual(values = color_v) +
  guides(color = "none", fill = "none") +
  theme(legend.position = "bottom",
        plot.margin = margin(5, 100, 5, 5, "pt")) +
  scale_size_continuous(range = c(.5, 3), breaks = c(0, 100, 200)) +
  labs(size = "No. specific\nDEGs") +
  coord_cartesian(xlim = c(0, x_max), clip = "off")

if (!is.null(segs1)) {
  plot <- plot +
    geom_segment(data = segs1,
                 aes(x = x, y = y, xend = xend, yend = yend),
                 color = "gray50", linewidth = 0.3, inherit.aes = FALSE) +
    geom_segment(data = segs2,
                 aes(x = x, y = y, xend = xend, yend = yend),
                 color = "gray50", linewidth = 0.3, inherit.aes = FALSE) +
    geom_text(data = label_ct,
              aes(x = x, y = y, label = label),
              hjust = 0, vjust = 0, size = 7 / .pt, fontface = "bold",
              inherit.aes = FALSE) +
    geom_text(data = label_genes,
              aes(x = x, y = y, label = label),
              hjust = 0, vjust = 1, size = 6 / .pt, inherit.aes = FALSE)
}

gt <- ggplot_gtable(ggplot_build(plot))
gt$layout$clip[gt$layout$name == "panel"] <- "off"
save_plot(snakemake@output[[1]], gt, width = 9, height = 10, units = "cm")
