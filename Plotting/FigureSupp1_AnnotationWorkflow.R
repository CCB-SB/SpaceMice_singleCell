library(Seurat)
library(ggplot2)
library(dplyr)
library(cowplot)
library(scattermore)
library(stringr)
library(ggforce)       # for geom_mark_ellipse (circling clusters)
source("Unknown_Rscripts/Plots_theme.R")

W_CM <- 7.25 * 2.54
H_CM <- 6.00 * 2.54   # reduced from 9 in — figure was too tall

# Returns "black" for bright/light fills, "white" for dark fills
label_col <- function(hex) {
  rgb <- col2rgb(hex) / 255
  lum <- 0.2126 * rgb[1,] + 0.7152 * rgb[2,] + 0.0722 * rgb[3,]
  ifelse(lum > 0.45, "black", "white")
}

space_mice <- readRDS("/local/s8frgran/Space_Mice_SingleCell/data/data/Complete_Dataset/AnnotatedObject_cleaned_union_new_2.rds")

# Abbreviation lookup from celltype_info_updated.csv
ct_info  <- tryCatch(read.csv("data/celltype_info_updated.csv", stringsAsFactors = FALSE),
                     error = function(e) data.frame())
abbr_map <- if (nrow(ct_info) > 0 && "abbreviation" %in% names(ct_info))
  setNames(ct_info$abbreviation, ct_info$CellOntology_Name) else character(0)
abbrev <- function(x) ifelse(x %in% names(abbr_map), abbr_map[x], x)

colors  <- read.csv("data/colors.csv", stringsAsFactors = FALSE)
color_v <- setNames(colors$Color, colors$ID)

umap_mat <- Embeddings(space_mice, "umap")
plot_df  <- data.frame(
  UMAP_1  = umap_mat[, 1],
  UMAP_2  = umap_mat[, 2],
  CellID  = as.character(space_mice$Overview_CellID),
  tissue  = space_mice$tissue,
  age     = as.character(space_mice$age),
  group   = space_mice$group,
  cluster = as.character(Idents(space_mice)),
  stringsAsFactors = FALSE
)

# ── Assign broad cell type to each cell ──────────────────────────────────────
plot_df$broad <- dplyr::case_when(
  grepl("T cell|NK cell|NKT", plot_df$CellID, ignore.case = TRUE)        ~ "T / NK cells",
  grepl("endothelial", plot_df$CellID, ignore.case = TRUE)               ~ "Endothelial cells",
  grepl("macrophage|monocyte|granulocyte|neutrophil", plot_df$CellID,
        ignore.case = TRUE)                                                ~ "Macrophages / Monocytes",
  TRUE ~ NA_character_
)

example_groups <- c("T / NK cells", "Endothelial cells", "Macrophages / Monocytes")
ellipse_cols   <- c("T / NK cells"           = "#d73027",
                    "Endothelial cells"       = "#2166ac",
                    "Macrophages / Monocytes" = "#1a9850")

# ── Hardcoded cluster → broad-type mapping (verified from DimPlot inspection) ─
dominant_clusters <- data.frame(
  cluster = c("6", "8", "17", "9"),
  broad   = c("T / NK cells", "T / NK cells",
               "Endothelial cells", "Macrophages / Monocytes"),
  stringsAsFactors = FALSE
)

# Cells to use for ellipses = only cells in those specific clusters,
# with outliers removed (keep cells within 2 SD of cluster centroid)
remove_outliers <- function(df, sd_thresh = 2) {
  df %>%
    group_by(broad) %>%
    mutate(
      mu1  = median(UMAP_1), mu2 = median(UMAP_2),
      sd1  = sd(UMAP_1),     sd2 = sd(UMAP_2),
      keep = abs(UMAP_1 - mu1) <= sd_thresh * sd1 &
             abs(UMAP_2 - mu2) <= sd_thresh * sd2
    ) %>%
    filter(keep) %>%
    select(-mu1, -mu2, -sd1, -sd2, -keep) %>%
    ungroup()
}

ellipse_df <- plot_df %>%
  filter(!is.na(broad)) %>%
  inner_join(dominant_clusters, by = c("cluster", "broad")) %>%
  remove_outliers(sd_thresh = 2)

# ── Panel A: schematic (no UMAP box) + tissue UMAP + cluster UMAP ─────────────
library(ggrepel)
# Tissue boxes: Tissue 1, Tissue 2, ..., Tissue N (generic notation)
n_tissues_total <- length(unique(plot_df$tissue[!is.na(plot_df$tissue)]))

# Boxes: Tissue 1, Tissue 2, "..." separator, Tissue N
tis_ymin  <- c(4.0, 2.8, 1.8, 0.6)
tis_ymax  <- c(4.9, 3.7, 2.7, 1.5)
tis_label <- c("Tissue 1", "Tissue 2",
               sprintf("  ...  \n(%d tissues)", n_tissues_total),
               sprintf("Tissue %d", n_tissues_total))
tis_fill  <- c("#d0d1e6", "#d0d1e6", "white", "#d0d1e6")
tis_col   <- c("gray20", "gray20", "gray50", "gray20")
tis_lwd   <- c(0.35, 0.35, 0, 0.35)   # no border for "..." row

box_df <- rbind(
  data.frame(xmin = 0, xmax = 1.8,
             ymin = tis_ymin, ymax = tis_ymax,
             label = tis_label, fill = tis_fill, tcol = tis_col),
  data.frame(xmin = 2.5, xmax = 4.3, ymin = 1.5, ymax = 3.5,
             label = "Per-tissue\nexpert\nannotation", fill = "#a6bddb", tcol = "gray20")
)
arr_df <- data.frame(
  x    = c(1.85, 4.35),
  xend = c(2.45, 5.20),
  y    = c(2.5,  2.5),
  yend = c(2.5,  2.5)
)

p_schema <- ggplot() +
  geom_rect(data = box_df[box_df$fill != "white", ],
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill),
            color = "gray50", linewidth = 0.35) +
  geom_text(data = box_df,
            aes(x = (xmin + xmax) / 2, y = (ymin + ymax) / 2,
                label = label, color = tcol),
            size = 6 / .pt, lineheight = 0.9) +
  geom_segment(data = arr_df,
               aes(x = x, xend = xend, y = y, yend = yend),
               arrow = arrow(length = unit(2, "mm"), type = "closed"),
               color = "gray40", linewidth = 0.4) +
  annotate("text", x = 5.25, y = 2.5, label = "Joint\nUMAP",
           hjust = 0, size = 6 / .pt, color = "gray40", lineheight = 0.9) +
  scale_fill_identity() + scale_color_identity() +
  theme_void() + theme(plot.margin = margin(1, 1, 1, 1, "mm"))

# Shared ellipse + label helpers
panel_refs <- c("T / NK cells" = "B", "Endothelial cells" = "C",
                "Macrophages / Monocytes" = "D")
centroids <- ellipse_df %>%
  group_by(broad) %>%
  summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2), .groups = "drop") %>%
  mutate(label = sprintf("%s (%s)", broad, panel_refs[broad]))

ellipse_layers <- list(
  geom_mark_ellipse(data = ellipse_df,
                    aes(fill = broad, color = broad),
                    alpha = 0.08, linewidth = 0.5,
                    label.fontsize = 0, expand = unit(1.5, "mm")),
  geom_label_repel(data = centroids,
                   aes(x = UMAP_1, y = UMAP_2, label = label, color = broad),
                   size = 5 / .pt, fontface = "bold",
                   fill = alpha("white", 0.85), label.size = 0.15,
                   label.padding = unit(0.12, "lines"),
                   max.overlaps = 20, seed = 42,
                   inherit.aes = FALSE)
)

umap_theme <- list(
  scale_color_manual(values = c(color_v, ellipse_cols), guide = "none"),
  scale_fill_manual(values = ellipse_cols, guide = "none"),
  theme_classic(base_size = 8),
  theme(legend.position = "none", aspect.ratio = 1,
        plot.margin = margin(1, 1, 1, 1, "mm"))
)

# Tissue-coloured UMAP
p2_df   <- plot_df[sample(nrow(plot_df)), ]
p_umap <- ggplot(p2_df, aes(x = UMAP_1, y = UMAP_2)) +
  geom_scattermore(aes(color = tissue), pointsize = 2,
                   pixels = c(1024, 1024), alpha = 0.3) +
  ellipse_layers + umap_theme

# Cluster-numbered UMAP
cl_centers <- plot_df %>%
  filter(!is.na(cluster)) %>%
  group_by(cluster) %>%
  summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2), .groups = "drop")

n_clusters  <- length(unique(plot_df$cluster[!is.na(plot_df$cluster)]))
cluster_pal <- setNames(
  scales::hue_pal()(n_clusters),
  sort(unique(plot_df$cluster[!is.na(plot_df$cluster)]))
)

p_clusters <- ggplot(p2_df, aes(x = UMAP_1, y = UMAP_2)) +
  geom_scattermore(aes(color = cluster), pointsize = 2,
                   pixels = c(1024, 1024), alpha = 0.4) +
  geom_text_repel(data = cl_centers,
                  aes(x = UMAP_1, y = UMAP_2, label = cluster),
                  size = 4.5 / .pt, color = "gray20", fontface = "bold",
                  max.overlaps = 30, seed = 42, inherit.aes = FALSE) +
  # Ellipses same as tissue UMAP but coloured by ellipse_cols
  geom_mark_ellipse(data = ellipse_df,
                    aes(fill = broad, color = broad),
                    alpha = 0.08, linewidth = 0.5,
                    label.fontsize = 0, expand = unit(1.5, "mm")) +
  geom_label_repel(data = centroids,
                   aes(x = UMAP_1, y = UMAP_2, label = label, color = broad),
                   size = 5 / .pt, fontface = "bold",
                   fill = alpha("white", 0.85), label.size = 0.15,
                   label.padding = unit(0.12, "lines"),
                   max.overlaps = 20, seed = 42, inherit.aes = FALSE) +
  scale_color_manual(values = c(cluster_pal, ellipse_cols), guide = "none") +
  scale_fill_manual(values = ellipse_cols, guide = "none") +
  theme_classic(base_size = 8) +
  theme(legend.position = "none", aspect.ratio = 1,
        plot.margin = margin(1, 1, 1, 1, "mm"))

panel_A <- plot_grid(p_schema, p_umap, p_clusters,
                     nrow = 1, rel_widths = c(0.7, 1, 1),
                     labels = c("A", "", ""), label_size = 9)

# ── Panels B–D: dual pie charts (tissue + cell type) per example cluster ──────
make_pie_pair <- function(group_label) {
  # Use only cells from seurat clusters that are predominantly this type
  dom_cls <- dominant_clusters$cluster[dominant_clusters$broad == group_label]
  sub <- plot_df[plot_df$cluster %in% dom_cls &
                 !is.na(plot_df$broad), ]
  if (nrow(sub) == 0) return(NULL)

  # Tissue pie — labels outside the ring
  tis_df <- sub %>% count(tissue) %>%
    arrange(tissue) %>%
    mutate(pct       = n / sum(n),
           ypos      = cumsum(pct) - pct / 2,
           tis_label = ifelse(pct >= 0.05,
                              gsub("_", "\n", gsub("Heart_|Myeloid_|Non-myeloid_", "", tissue)),
                              ""))
  p_tis <- ggplot(tis_df, aes(x = 1, y = pct, fill = tissue)) +
    geom_bar(stat = "identity", width = 1, color = "white", linewidth = 0.2) +
    coord_polar("y") +
    geom_text(aes(y = ypos, label = tis_label),
              x = 1.6, color = "black",
              size = 4.5 / .pt, lineheight = 0.85) +
    scale_x_continuous(limits = c(0.5, 2.3)) +
    scale_fill_manual(values = color_v) +
    labs(caption = sprintf("%d tissues", nrow(tis_df))) +
    theme_void() + guides(fill = "none") +
    theme(plot.margin  = margin(2, 2, 2, 2, "mm"),
          plot.title   = element_blank(),
          plot.caption = element_text(size = 6, hjust = 0.5, vjust = 1))

  # Cell type pie
  ct_df <- sub %>% count(CellID) %>%
    mutate(pct = n / sum(n)) %>%
    arrange(desc(pct)) %>%
    mutate(
      # Label slices >= 5%; abbreviate long names
      slice_label = ifelse(pct >= 0.05,
                           str_wrap(abbrev(CellID), 18),
                           ""),
      # Position label at midpoint of slice
      ypos = cumsum(pct) - pct / 2
    )
  ct_col <- scales::hue_pal()(nrow(ct_df))
  names(ct_col) <- ct_df$CellID
  known <- intersect(names(color_v), names(ct_col))
  ct_col[known] <- color_v[known]

  p_ct <- ggplot(ct_df, aes(x = 1, y = pct, fill = CellID)) +
    geom_bar(stat = "identity", width = 1, color = "white", linewidth = 0.2) +
    coord_polar("y") +
    geom_text(aes(y = ypos, label = slice_label),
              x = 1.6, color = "black",
              size = 4.5 / .pt, lineheight = 0.9) +
    scale_x_continuous(limits = c(0.5, 2.3)) +
    scale_fill_manual(values = ct_col) +
    labs(caption = sprintf("%d cell types", nrow(ct_df))) +
    theme_void() + guides(fill = "none") +
    theme(plot.margin  = margin(2, 2, 2, 2, "mm"),
          plot.title   = element_blank(),
          plot.caption = element_text(size = 6, hjust = 0.5, vjust = 1))

  # Equal-sized pies, sub-labels below via caption
  plot_grid(p_tis, p_ct, nrow = 1, rel_widths = c(1, 1),
            labels = c("Tissue", "Cell type"),
            label_size = 6, label_fontface = "plain", label_x = 0.5, hjust = 0.5)
}

pie_row <- plot_grid(
  make_pie_pair("T / NK cells"),
  make_pie_pair("Endothelial cells"),
  make_pie_pair("Macrophages / Monocytes"),
  nrow = 1, labels = c("B", "C", "D"), label_size = 9
)

# ── Panels E–G: absolute-count barplots per cluster (from FigureS1B.R logic) ──
# Use absolute cell counts (not proportions) — keeps existing script approach
make_abs_bar <- function(fill_var, fill_vals, fill_name, legend_nrow = 3) {
  df     <- plot_df[!is.na(plot_df$cluster) & !is.na(plot_df[[fill_var]]), ]
  cl_ord <- names(sort(table(df$cluster), decreasing = TRUE))
  cnt_df <- df %>%
    count(cluster, .data[[fill_var]]) %>%
    mutate(cluster = factor(cluster, levels = cl_ord))

  ggplot(cnt_df, aes(x = cluster, y = n, fill = .data[[fill_var]])) +
    geom_bar(stat = "identity", width = 0.8) +
    scale_fill_manual(values = fill_vals, name = fill_name) +
    scale_y_continuous(labels = scales::comma, expand = c(0, 0)) +
    theme_mouseonaut() +
    theme(axis.text.x     = element_text(angle = 45, hjust = 1, size = 6),
          legend.text     = element_text(size = 6),
          legend.key.size = unit(2, "mm"),
          legend.position = "bottom",
          legend.direction = "horizontal",
          legend.box      = "horizontal",
          plot.title      = element_blank(),
          plot.margin     = margin(2, 3, 1, 2, "mm"),
          aspect.ratio    = 1) +
    xlab("Cluster") + ylab("No. cells") +
    guides(fill = guide_legend(nrow = legend_nrow))
}

# Panel E: no legend (too large — tissue colours are shown in UMAP)
p_tis_bal <- make_abs_bar("tissue", color_v, "Tissue", legend_nrow = 4) +
  guides(fill = "none")

# Panels F/G: hardcode hex from colors.csv — numeric IDs can fail named lookup
age_cols <- c("4" = "#ECC846", "9" = "#480091",
              "3" = "#ECC846", "8" = "#480091")   # 3/8 = remapped 4/9
p_age_bal <- make_abs_bar("age", age_cols, "Age", legend_nrow = 1)

grp_cols  <- c("HC" = "#e76f51", "LAR" = "#457b9d")
p_grp_bal <- make_abs_bar("group", grp_cols, "Condition", legend_nrow = 1)

bal_row <- plot_grid(p_tis_bal, p_age_bal, p_grp_bal,
                     nrow = 1,
                     labels = c("E", "F", "G"), label_size = 9)

# ── Assemble ──────────────────────────────────────────────────────────────────
full_plot <- plot_grid(
  plot_grid(panel_A, labels = "A", label_size = 9),
  pie_row,
  bal_row,
  ncol = 1, rel_heights = c(1.1, 0.9, 1.2)
)

save_plot(snakemake@output[[1]], full_plot, width = W_CM, height = H_CM, unit = "cm")
