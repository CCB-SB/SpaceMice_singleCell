library(dplyr)
library(ggrepel)
library(data.table)
library(stringr)
library(viridis)
source("Scripts/Functions/Plots_theme.R")

Tissues         <- snakemake@params$tissues
gene_sets       <- snakemake@params$gene_sets
direction       <- snakemake@params$direction
rank_method     <- snakemake@params$rank_method
deg_method      <- snakemake@params$deg_method
celltype_column <- snakemake@params$celltype_column

pw_collected <- NULL
for (tissue in Tissues) {
  f <- paste0("Results/", tissue, "/Pathways/pathways_", deg_method,
              "_for_", celltype_column, "_preranked_", rank_method,
              "_", gene_sets, "_", direction, ".csv")
  if (!file.exists(f)) {
    stop("Expected input not found: ", f)
  }
  pw <- read.csv(f)
  if (nrow(pw) < 1) next
  pw$Tissue <- tissue
  pw_collected <- if (is.null(pw_collected)) pw else rbind(pw_collected, pw)
}

placeholder <- function(out, msg = "No data available") {
  pdf(out); plot.new(); title(msg); dev.off()
}

if (is.null(pw_collected)) {
  message("No pathway files found for plot_pathway_breadth_space — writing placeholder outputs")
  placeholder(snakemake@output[[1]])
  placeholder(snakemake@output[[2]])
  quit(save = "no", status = 0)
}

pw_collected <- pw_collected[pw_collected$fdr.q.val < 0.05, ]
pw_collected$contrast     <- str_replace(pw_collected$comparison, "__.*", "")
pw_collected$subset_group <- str_replace(pw_collected$comparison, ".*__", "")

POOLED_LABELS <- c("POOLED", "nan", "")

source("Scripts/Functions/pathway_clusters.R")

pw_pooled_rows <- pw_collected[pw_collected$contrast == "HCvsLAR" &
                               pw_collected$subset_group %in% POOLED_LABELS, ]
catmap <- pw_build_category_map(pw_pooled_rows)
assign_categories <- pw_make_assign_categories(catmap)

pw_signed <- pw_collected %>%
  mutate(signed_p = -log10(pmax(fdr.q.val, 1e-20)) *
                    ifelse(direction == "up", 1, -1)) %>%
  group_by(term, contrast, subset_group, direction) %>%
  summarise(mean_signed_p = mean(signed_p, na.rm = TRUE),
            n_celltypes   = n(),
            .groups = "drop")

pw_pooled <- pw_signed[pw_signed$contrast == "HCvsLAR" &
                       pw_signed$subset_group %in% POOLED_LABELS, ]

colors <- viridis(n = max(length(catmap$levels), 1))
names(colors) <- if (length(catmap$levels)) catmap$levels else ""

data_scatter_all <- pw_pooled

scatter_floor <- if (length(catmap$levels)) MIN_BREADTH else 1L
pw_pooled <- pw_pooled[pw_pooled$n_celltypes >= scatter_floor, ]
message(sprintf("scatter: %d of %d enriched terms shown (>= %d cell types)",
                nrow(pw_pooled), nrow(data_scatter_all), scatter_floor))

total_breadth <- tapply(data_scatter_all$n_celltypes, data_scatter_all$term, sum)

Y_PAD <- 1

if (nrow(pw_pooled) > 0) {
  data_scatter <- pw_pooled %>%
    mutate(text = assign_categories(term))

  y_abs_max <- max(abs(data_scatter$mean_signed_p), na.rm = TRUE)
  Y_LIMITS  <- c(-1, 1) * (y_abs_max + Y_PAD)
  message(sprintf("scatter: y range %.2f to %.2f (largest |mean signed -log10(FDR)| = %.2f + %g)",
                  Y_LIMITS[1], Y_LIMITS[2], y_abs_max, Y_PAD))

  p_scatter <- ggplot() +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray") +
    geom_point(data = data_scatter[data_scatter$text == "", ],
               aes(x = n_celltypes, y = mean_signed_p),
               color = "gray", size = 0.8, alpha = 0.6) +
    geom_point(data = data_scatter[data_scatter$text != "", ],
               aes(x = n_celltypes, y = mean_signed_p, color = text), size = 0.8) +
    xlab(sprintf("No. of cell types in which\npathway is enriched (≥ %d)",
                 MIN_BREADTH)) +
    ylab("Mean signed -log10(FDR)") +
    theme_mouseonaut() +
    guides(color = guide_legend(ncol = 2, byrow = TRUE,
                                override.aes = list(size = 1.6))) +
    labs(color = "") +
    theme(
          legend.text      = element_text(size = 5),
          legend.key.size  = unit(2.5, "mm"),
          plot.margin      = margin(5, 2, 2, 2, "mm"),
          ) +
    coord_cartesian(ylim = Y_LIMITS) +
    annotate("text", x = Inf, y = 0, label = "enriched up",
             hjust = 1.1, vjust = -0.5, size = 5 / .pt, color = "grey40") +
    annotate("text", x = Inf, y = 0, label = "enriched down",
             hjust = 1.1, vjust = 1.5, size = 5 / .pt, color = "grey40")

  if (!length(catmap$levels)) {
    in_heatmap <- data_scatter$term %in%
      names(total_breadth)[total_breadth > PW_HEATMAP_MIN_BREADTH]
    marked <- data_scatter[in_heatmap, , drop = FALSE]

    SCATTER_LABEL_MIN_BREADTH <- 27
    top_lab <- marked[marked$n_celltypes >= SCATTER_LABEL_MIN_BREADTH, , drop = FALSE]
    top_lab$lab <- str_wrap(pw_clean_term_label(top_lab$term), width = 18)
    lab_terms <- unique(top_lab$term)

    SCATTER_LABEL_PT <- 6

    p_scatter <- p_scatter +
      geom_point(data = marked,
                 aes(x = n_celltypes, y = mean_signed_p, fill = mean_signed_p),
                 shape = 21, colour = "grey30", stroke = 0.15, size = 1.6) +
      scale_fill_gradient2(
        low = "#4575b4", mid = "white", high = "#d73027", midpoint = 0,
        name = "Mean signed\n-log10(FDR)",
        guide = guide_colourbar(
          title.position = "top",
          barwidth  = unit(1.5, "mm"),
          barheight = unit(16, "mm"),
          ticks.colour = NA,
          title.theme = element_text(size = 6, lineheight = 0.9),
          label.theme = element_text(size = 6))) +
      ggrepel::geom_text_repel(
        data = top_lab, aes(x = n_celltypes, y = mean_signed_p, label = lab),
        size = SCATTER_LABEL_PT / .pt, colour = "grey15", min.segment.length = 0,
        lineheight = 0.85,
        segment.size = 0.2, box.padding = 0.3, max.overlaps = Inf,
        seed = 42)

    message(sprintf(
      "FOR THE LEGEND (panel E): coloured points mark the %d sets shown in the heatmap panel (enriched in > %d cell types), filled by mean signed -log10(FDR) on the same scale as that panel; grey points are the remaining sets; sets enriched in >= %d cell types are named.",
      length(unique(marked$term)), PW_HEATMAP_MIN_BREADTH,
      SCATTER_LABEL_MIN_BREADTH))
    message(sprintf("scatter: marked %d points from %d sets; labelled %d points from %d sets (>= %d cell types)",
                    nrow(marked), length(unique(marked$term)),
                    nrow(top_lab), length(lab_terms), SCATTER_LABEL_MIN_BREADTH))
  }

  save_plot(snakemake@output[[1]], p_scatter, width = 8, height = 8, unit = "cm")
} else {
  placeholder(snakemake@output[[1]], "No pooled pathway data")
}

pw_count <- pw_collected %>%
  filter(contrast == "HCvsLAR", subset_group %in% POOLED_LABELS) %>%
  group_by(term) %>%
  summarise(n_celltypes = n(), .groups = "drop")

if (nrow(pw_count) > 0) {
  top_terms <- pw_count %>% slice_max(n_celltypes, n = 20) %>% pull(term)

  order_terms <- pw_count %>%
    filter(term %in% top_terms) %>%
    arrange(n_celltypes) %>%
    pull(term)

  clean <- function(x) str_wrap(str_to_title(str_replace_all(x, "[_:]", " ")), 35)

  plot_df <- pw_count %>%
    filter(term %in% top_terms) %>%
    mutate(term_clean = factor(clean(term), levels = clean(order_terms)),
           text = assign_categories(term))

  dir.create(dirname(snakemake@output[[2]]), recursive = TRUE, showWarnings = FALSE)
  p_top20 <- ggplot(plot_df, aes(x = n_celltypes, y = term_clean, fill = text)) +
    geom_bar(stat = "identity", width = 0.7) +
    scale_fill_manual(values = c(setNames("grey70", ""), colors),
                      drop = FALSE, name = "") +
    theme_mouseonaut() +
    xlab("No. of cell types in which pathway is enriched (FDR < 0.05)") + ylab("") +
    theme(legend.position = "bottom")

  save_plot(snakemake@output[[2]], p_top20, width = 12, height = 14, unit = "cm")
} else {
  dir.create(dirname(snakemake@output[[2]]), recursive = TRUE, showWarnings = FALSE)
  placeholder(snakemake@output[[2]], "No pooled pathway data")
}
