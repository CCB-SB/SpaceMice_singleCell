library(ggplot2)
library(ComplexHeatmap)
library(dplyr)
library(ggrepel)
library(data.table)
library(stringr)
library(viridis)
source("Scripts/Functions/Plots_theme.R")
Tissues <- snakemake@params$tissues
gene_sets <- snakemake@params$gene_sets
direction <- snakemake@params$direction
rank_method <- snakemake@params$rank_method
deg_method <- snakemake@params$deg_method
celltype_column <- snakemake@params$celltype_column
pw_collected <- NA

for (tissue in Tissues){
  f <- paste("Results/", tissue, "/Pathways/pathways_", deg_method, "_for_", celltype_column, "_preranked_", rank_method, "_", gene_sets, "_", direction, ".csv", sep = "")
  if (!file.exists(f)) {
    stop("Expected input not found: ", f)
  }
  pw <- read.csv(f)
  if (nrow(pw) < 1) next
  pw$X.Name        <- pw$term
  pw$contrast      <- sub("__.*", "", pw$comparison)
  pw$subset_group  <- sub(".*__", "", pw$comparison)
  pw$Regulation_direction <- ifelse(pw$direction == "up", 1, -1)
  pw$P.value       <- pw$fdr.q.val
  pw$Tissue <- tissue
  if (is.na(pw_collected)[1]) {pw_collected <- pw} else {pw_collected <- rbind(pw_collected, pw)}
}

if (is.na(pw_collected)[1]) {
  message("No pathway files found for plot_pathway_recurrence_age — writing placeholder output")
  pdf(snakemake@output[[1]]); plot.new(); title("No data available"); dev.off()
  quit(save = "no", status = 0)
}

pw_unfiltered <- pw_collected

pw_collected <- pw_collected[!is.na(pw_collected$P.value) &
                             pw_collected$P.value < 0.05, ]

source("Scripts/Functions/pathway_clusters.R")

POOLED_LABELS <- c("POOLED", "nan", "")

pw_pooled_rows <- pw_collected[pw_collected$contrast == "HCvsLAR" &
                               pw_collected$subset_group %in% POOLED_LABELS, ]
if (!nrow(pw_pooled_rows)) {
  warning("No pooled rows available; clustering on the plotted AGE/AGS rows ",
          "instead. Categories are NOT comparable with Figure 2E.",
          call. = FALSE)
  pw_pooled_rows <- pw_collected
}
catmap <- pw_build_category_map(pw_pooled_rows)
assign_categories <- pw_make_assign_categories(catmap)

source("Scripts/Functions/pathway_breadth.R")
breadth_pairs <- pw_breadth_pairs(pw_unfiltered, q_cut = 0.05,
                                  contrast = "group_4vsgroup_9",
                                  arm_x = "HC", arm_y = "LAR")
names(breadth_pairs) <- c("X.Name", "n_celltypes.x", "n_celltypes.y")

dir_rows <- pw_collected[pw_collected$contrast == "group_4vsgroup_9" &
                         pw_collected$subset_group %in% c("HC", "LAR"), ]
dir_class <- dir_rows %>%
  group_by(X.Name) %>%
  summarise(n_up   = sum(nes > 0, na.rm = TRUE),
            n_down = sum(nes < 0, na.rm = TRUE),
            .groups = "drop") %>%
  mutate(dir_class = ifelse(n_down == 0 & n_up > 0, "All up",
                     ifelse(n_up == 0 & n_down > 0, "All down", "Mixed")),
         frac_up = ifelse(n_up + n_down > 0, n_up / (n_up + n_down), NA_real_))

DIR_LEVELS <- c("All up", "Mixed", "All down")
DIR_COLORS <- c("All up"   = "#d73027",
                "Mixed"    = "grey55",
                "All down" = "#4575b4")

use_direction_scale <- !length(catmap$levels)

pretty_set <- function(x) {
  x <- sub("^HALLMARK_", "", x)
  x <- str_to_sentence(gsub("_", " ", x))
  x <- sub("^Tnfa signaling via nfkb$", "TNFα signalling via NF-κB", x)
  x <- sub("^Il2 stat5 signaling$",     "IL2–STAT5 signalling",          x)
  x <- sub("^Il6 jak stat3 signaling$", "IL6–JAK–STAT3 signalling", x)
  x <- sub("^Myc targets v1$",          "MYC targets V1",                     x)
  sub("^Myc targets v2$",               "MYC targets V2",                     x)
}

colors <- viridis(n = max(length(catmap$levels), 1))
names(colors) <- if (length(catmap$levels)) catmap$levels else ""

if (nrow(breadth_pairs) > 0) {
  data_to_plot <- breadth_pairs %>%
    add_count(n_celltypes.x, n_celltypes.y, name = "n_pathways") %>%
    mutate(text = assign_categories(X.Name))

  if (use_direction_scale) {
    data_to_plot <- data_to_plot %>%
      left_join(dir_class[, c("X.Name", "dir_class", "frac_up")], by = "X.Name") %>%
      mutate(text = factor(ifelse(is.na(dir_class), "Mixed", dir_class),
                           levels = DIR_LEVELS),
             frac_up = ifelse(is.na(frac_up), 0.5, frac_up))
    message(sprintf("breadth panel: %d all-up, %d mixed, %d all-down of %d sets",
                    sum(data_to_plot$text == "All up"),
                    sum(data_to_plot$text == "Mixed"),
                    sum(data_to_plot$text == "All down"),
                    nrow(data_to_plot)))
    message(sprintf("breadth panel: fraction of calls up -- median %.2f, range %.2f-%.2f",
                    median(data_to_plot$frac_up), min(data_to_plot$frac_up),
                    max(data_to_plot$frac_up)))
  }

  label_layer <- if (!use_direction_scale) {
    message("clustered collection: skipping the term labels on the breadth panel")
    NULL
  } else {
    label_data <- head(data_to_plot[order(-(data_to_plot$n_celltypes.x +
                                            data_to_plot$n_celltypes.y)), ], 6)
    label_data$set_label <- pretty_set(label_data$X.Name)
    ggrepel::geom_text_repel(
      data = label_data,
      aes(x = n_celltypes.x, y = n_celltypes.y, label = set_label),
      size = 6 / .pt, lineheight = 0.85, min.segment.length = 0,
      segment.size = 0.2, box.padding = 0.3, max.overlaps = Inf, seed = 42)
  }

  ax_max <- max(c(data_to_plot$n_celltypes.x, data_to_plot$n_celltypes.y),
                na.rm = TRUE)

  if (use_direction_scale) {
    point_layers <- geom_point(
      data = data_to_plot,
      aes(x = n_celltypes.x, y = n_celltypes.y, fill = frac_up, size = n_pathways),
      shape = 21, colour = "grey40", stroke = 0.15)
    colour_scale <- scale_fill_gradient2(
      low      = DIR_COLORS[["All down"]],
      mid      = "white",
      high     = DIR_COLORS[["All up"]],
      midpoint = 0.5,
      limits   = c(0, 1),
      breaks   = c(0, 0.5, 1),
      labels   = c("all down", "half", "all up"),
      guide    = guide_colourbar(order = 2, ticks = FALSE,
                                 barwidth  = unit(2.5, "mm"),
                                 barheight = unit(14, "mm")))
    colour_labs <- labs(fill = "Enriched calls\nwith NES > 0")
    size_guide <- guide_legend(order = 1,
                               override.aes = list(shape = 21, fill = "grey70",
                                                   colour = "grey40"))
  } else {
    point_layers <- list(
      geom_point(data = data_to_plot[data_to_plot$text == "", ],
                 aes(x = n_celltypes.x, y = n_celltypes.y, size = n_pathways),
                 color = "gray"),
      geom_point(data = data_to_plot[data_to_plot$text != "", ],
                 aes(x = n_celltypes.x, y = n_celltypes.y, color = text,
                     size = n_pathways)))
    colour_scale <- scale_color_manual(values = colors, drop = FALSE,
                                       guide = guide_legend(order = 2))
    colour_labs <- labs(color = "")
    size_guide  <- guide_legend(order = 1)
  }

  plot <- ggplot() +
    point_layers +
    xlab("No. occurrences of pathway\nin AGE") +
    ylab("No. occurrences of pathway\nin AGS") +
    theme_mouseonaut() +
    geom_abline(slope = 1, intercept =  0, linetype = "dashed", color = "gray") +
    label_layer +
    colour_scale +
    scale_size(range = c(1, 3), guide = size_guide) +
    scale_x_continuous(limits = c(0, ax_max), expand = expansion(mult = 0.07)) +
    scale_y_continuous(limits = c(0, ax_max), expand = expansion(mult = 0.07)) +
    coord_fixed(ratio = 1) +
    labs(size = "No. of\npathways") +
    colour_labs

  message(sprintf(
    "FOR THE LEGEND (Fig. 4A): r = %+.3f over %d hallmark sets enriched in both arms.",
    cor(data_to_plot$n_celltypes.x, data_to_plot$n_celltypes.y,
        use = "complete.obs"),
    nrow(data_to_plot)))

  save_plot(snakemake@output[[1]], plot, width = 8, height = 7, unit = "cm")
} else {
  pdf(snakemake@output[[1]]); plot.new(); title("No AGE/AGS data available"); dev.off()
}
