library(ggplot2)
library(dplyr)
library(stringr)
library(cowplot)
source("Scripts/Functions/Plots_theme.R")

W_IN <- 7.25
H_IN <- 9.00

tis_theme <- theme(
  axis.text.x  = element_text(angle = 45, hjust = 1, size = 6),
  axis.text.y  = element_text(size = 7),
  axis.title.y = element_text(size = 8),
  plot.title   = element_blank(),
  plot.margin  = margin(3, 4, 2, 2, "mm")
)

stats_files <- snakemake@input$stats
all_stats <- do.call(rbind, lapply(stats_files, function(f) {
  tryCatch(read.csv(f, stringsAsFactors = FALSE), error = function(e) NULL)
}))

if (is.null(all_stats) || nrow(all_stats) == 0)
  stop("No QC stats found — expected data/precomputed/sample_qc_stats__{Tissue}.csv ",
       "(these are committed to the repository; see that folder's README.md)")

write.csv(all_stats, snakemake@output$table, row.names = FALSE)

TISSUE_ORDER <- c(
  "Heart_Atria", "Heart_Ventricles",
  "BAT", "GAT", "MAT", "SCAT",
  "Diaphragm", "Limb_Muscle",
  "Blood", "Marrow", "Bone", "Skeletal_Stem_Cells",
  "Myeloid_Forebrain", "Myeloid_Hippocampus", "Myeloid_Cerebellum",
  "Non-myeloid_Forebrain", "Non-myeloid_Hippocampus", "Non-myeloid_Cerebellum",
  "Large_Intestine", "Liver", "Pancreas",
  "Lung", "Eye"
)

present <- unique(all_stats$tissue)
tis_order <- c(
  intersect(TISSUE_ORDER, present),
  setdiff(present, TISSUE_ORDER)
)

all_stats$tissue_label <- factor(
  str_replace_all(all_stats$tissue, "_", " "),
  levels = str_replace_all(tis_order, "_", " ")
)

p_cont <- ggplot(all_stats, aes(x = tissue_label, y = contamination_pct)) +
  geom_boxplot(fill = "#a6bddb", outlier.size = 0.3, linewidth = 0.3, alpha = 0.8) +
  geom_jitter(width = 0.15, size = 0.5, alpha = 0.5, color = "gray30") +
  geom_hline(yintercept = 10, linetype = "dashed", color = "#d73027", linewidth = 0.4) +
  annotate("text", x = 0.5, y = 11, label = "10% threshold",
           hjust = 0, vjust = 0, size = 6 / .pt, color = "#d73027") +
  theme_mouseonaut() + tis_theme +
  xlab("") + ylab("SoupX contamination (%)")

has_doublets <- !all(is.na(all_stats$doublet_rate_pct))

if (has_doublets) {
  tis_order_db <- all_stats %>%
    group_by(tissue) %>%
    summarise(med = median(doublet_rate_pct, na.rm = TRUE), .groups = "drop") %>%
    arrange(desc(med)) %>% pull(tissue)
  all_stats$tissue_db <- factor(str_replace_all(all_stats$tissue, "_", " "),
                                 levels = str_replace_all(tis_order_db, "_", " "))
  p_doublet <- ggplot(all_stats, aes(x = tissue_db, y = doublet_rate_pct)) +
    geom_boxplot(fill = "#fdae61", outlier.size = 0.3, linewidth = 0.3, alpha = 0.8) +
    geom_jitter(width = 0.15, size = 0.5, alpha = 0.5, color = "gray30") +
    theme_mouseonaut() + tis_theme +
    xlab("") + ylab("Doublet rate (%)")
} else {
  p_doublet <- ggplot() + theme_void() +
    annotate("text", x = 0.5, y = 0.5,
             label = "DoubletFinder not run", size = 7 / .pt, color = "gray50")
}

p_cells <- ggplot(all_stats, aes(x = tissue_label, y = n_cells_final)) +
  geom_boxplot(fill = "#78c679", outlier.size = 0.3, linewidth = 0.3, alpha = 0.8) +
  geom_jitter(width = 0.15, size = 0.5, alpha = 0.5, color = "gray30") +
  scale_y_log10(labels = scales::comma) +
  theme_mouseonaut() + tis_theme +
  xlab("") + ylab("Cells per sample")

qc_cell_files <- snakemake@params$qc_cells
qc_cell_df    <- do.call(rbind, lapply(qc_cell_files, function(f) {
  if (!file.exists(f)) return(NULL)
  tryCatch(read.csv(gzfile(f), stringsAsFactors = FALSE), error = function(e) NULL)
}))

cell_panels <- list()

if (!is.null(qc_cell_df) && nrow(qc_cell_df) > 0) {
  qc_cell_df$tissue_label <- factor(str_replace_all(qc_cell_df$tissue, "_", " "),
                                     levels = str_replace_all(tis_order, "_", " "))
  qc_cell_df$group <- sub(".*-(HC|LAR)_.*", "\\1", qc_cell_df$sample)
  qc_cell_df$group[!qc_cell_df$group %in% c("HC","LAR")] <- "Unknown"

  min_f <- qc_cell_df$min_feat_thresh[1]
  max_f <- qc_cell_df$max_feat_thresh[1]
  max_m <- qc_cell_df$max_mt_thresh[1]

  p_ncount <- ggplot(qc_cell_df, aes(x = tissue_label, y = nCount)) +
    geom_violin(fill = "#a6bddb", color = NA, scale = "width", alpha = 0.85) +
    scale_y_log10(labels = scales::comma) +
    theme_mouseonaut() + tis_theme +
    xlab("") + ylab("UMIs per cell")

  p_nfeat <- ggplot(qc_cell_df, aes(x = tissue_label, y = nFeature)) +
    geom_violin(fill = "#74a9cf", color = NA, scale = "width", alpha = 0.85) +
    geom_hline(yintercept = c(min_f, max_f), linetype = "dashed",
               color = "#d73027", linewidth = 0.35) +
    annotate("text", x = 0.5, y = max_f + 20,
             label = sprintf("%d – %d", min_f, max_f),
             hjust = 0, vjust = 0, size = 6 / .pt, color = "#d73027") +
    theme_mouseonaut() + tis_theme +
    xlab("") + ylab("Genes per cell")

  p_mt <- ggplot(qc_cell_df, aes(x = tissue_label, y = percent_mt, fill = group)) +
    geom_violin(color = NA, scale = "width", alpha = 0.75,
                position = position_dodge(0.8)) +
    geom_hline(yintercept = max_m, linetype = "dashed",
               color = "#d73027", linewidth = 0.35) +
    annotate("text", x = 0.5, y = max_m + 0.3,
             label = sprintf("%g%% threshold", max_m),
             hjust = 0, vjust = 0, size = 6 / .pt, color = "#d73027") +
    scale_fill_manual(values = c("HC" = "#2166ac", "LAR" = "#d73027"),
                      name = "Condition") +
    theme_mouseonaut() + tis_theme +
    theme(legend.position  = "bottom",
          legend.text      = element_text(size = 6),
          legend.key.size  = unit(2.5, "mm")) +
    xlab("") + ylab("% mitochondrial RNA")

  cell_panels <- list(p_ncount, p_nfeat, p_mt)
} else {
  message(strrep("=", 78))
  message("WARNING: no per-cell QC files found — Figure S1 panels D-F ",
          "(UMIs, genes and % mitochondrial RNA per cell) are OMITTED.")
  message("Missing ", length(qc_cell_files), " file(s), e.g.: ",
          if (length(qc_cell_files)) qc_cell_files[1] else "(none expected)")
  message("These are not part of the repository. Copy them from the ",
          "pre-processing server, or regenerate them with ",
          "Scripts/preprocess_tissue_standalone.R, to get the full figure.")
  message(strrep("=", 78))
}

all_panels  <- c(list(p_cont, p_doublet, p_cells), cell_panels)
panel_labels <- LETTERS[seq_along(all_panels)]

if (length(all_panels) %% 2 != 0) {
  all_panels   <- c(all_panels, list(ggplot() + theme_void()))
  panel_labels <- c(panel_labels, "")
}

n_rows <- length(all_panels) / 2
plot   <- plot_grid(plotlist = all_panels, ncol = 2,
                    labels = panel_labels, label_size = 9,
                    rel_heights = rep(1, n_rows))

save_plot(snakemake@output$plot, plot,
          width = W_IN * 2.54, height = min(H_IN, n_rows * 6) * 2.54,
          unit = "cm")
