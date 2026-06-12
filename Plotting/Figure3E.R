library(ggplot2)
library(data.table)
library(stringr)
library(cowplot)

source("Unknown_Rscripts/Plots_theme.R")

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

# ── Label data: >22 % cell-type-specific AND <10 genes ──────────────────────────
x_max   <- ceiling(max(freq$quot, na.rm = TRUE) * 20) / 20
x_fixed <- x_max + 0.06   # fixed x column where all label text is aligned

label_data <- freq[freq$quot > 0.22 & freq$N.x < 10, , drop = FALSE]

segs1 <- segs2 <- segs3 <- label_ct <- label_genes <- NULL

if (nrow(label_data) > 0) {
  label_data$genes_str <- sapply(seq_len(nrow(label_data)), function(i) {
    sub <- celltype_specific[
      celltype_specific$celltype == label_data$V1[i] &
      celltype_specific$Tissue   == label_data$V2[i], ]
    paste(sort(sub$gene), collapse = ", ")
  })

  # Numeric y (factor level index)
  label_data$y_dot <- as.integer(label_data$V2_label)

  # Keep top 15 overall by specificity, then sort by tissue position
  label_data <- label_data[order(-label_data$quot), ][seq_len(min(nrow(label_data), 15)), ]
  label_data <- label_data[order(label_data$y_dot, -label_data$quot), ]

  # Spread labels evenly across the full y-range
  n_labels <- nrow(label_data)
  n_levels <- nlevels(freq$V2_label)
  label_data$y_lab <- if (n_labels == 1) label_data$y_dot else
    seq(1, n_levels, length.out = n_labels)

  # x position of the vertical segment = midpoint between dot and label column
  x_jog <- (label_data$quot + x_fixed) / 2

  # Segment 1: horizontal from dot rightward to its vertical column
  segs1 <- data.frame(
    x = label_data$quot, y = label_data$y_dot,
    xend = x_jog,        yend = label_data$y_dot
  )
  # Segment 2: vertical at dot's x+jog, from dot y to label y
  segs2 <- data.frame(
    x = x_jog,           y = label_data$y_dot,
    xend = x_jog,        yend = label_data$y_lab
  )
  # Segment 3: horizontal from vertical to fixed label column
  segs3 <- data.frame(
    x = x_jog,           y = label_data$y_lab,
    xend = x_fixed,      yend = label_data$y_lab
  )

  # Cell type name above, gene list below; both at fixed x column
  label_ct <- data.frame(
    x     = x_fixed + 0.01,
    y     = label_data$y_lab + 0.2,
    label = as.character(label_data$V1)
  )
  label_genes <- data.frame(
    x     = x_fixed + 0.01,
    y     = label_data$y_lab - 0.2,
    label = stringr::str_wrap(label_data$genes_str, width = 25)
  )
}

# ── Plot ────────────────────────────────────────────────────────────────────────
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
        plot.margin = margin(5, 60, 5, 5, "pt")) +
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
    geom_segment(data = segs3,
                 aes(x = x, y = y, xend = xend, yend = yend),
                 color = "gray50", linewidth = 0.3, inherit.aes = FALSE) +
    geom_text(data = label_ct,
              aes(x = x, y = y, label = label),
              hjust = 0, vjust = 0, size = 7 / .pt, inherit.aes = FALSE) +
    geom_text(data = label_genes,
              aes(x = x, y = y, label = label),
              hjust = 0, vjust = 1, size = 6 / .pt, inherit.aes = FALSE)
}

gt <- ggplot_gtable(ggplot_build(plot))
gt$layout$clip[gt$layout$name == "panel"] <- "off"
save_plot(snakemake@output[[1]], gt, width = 7, height = 10, units = "cm")
