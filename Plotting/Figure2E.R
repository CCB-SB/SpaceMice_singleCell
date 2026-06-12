library(dplyr)
library(ggrepel)
library(data.table)
library(stringr)
library(viridis)
source("Unknown_Rscripts/Plots_theme.R")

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
  if (!file.exists(f)) next
  pw <- read.csv(f)
  if (nrow(pw) < 1) next
  pw$Tissue <- tissue
  pw_collected <- if (is.null(pw_collected)) pw else rbind(pw_collected, pw)
}

placeholder <- function(out, msg = "No data available") {
  pdf(out); plot.new(); title(msg); dev.off()
}

if (is.null(pw_collected)) {
  message("No pathway files found for Figure2E — writing placeholder outputs")
  placeholder(snakemake@output[[1]])
  placeholder(snakemake@output[[2]])
  quit(save = "no", status = 0)
}

pw_collected <- pw_collected[pw_collected$fdr.q.val < 0.05, ]
pw_collected$contrast     <- str_replace(pw_collected$comparison, "__.*", "")
pw_collected$subset_group <- str_replace(pw_collected$comparison, ".*__", "")

assign_categories <- function(terms) {
  cats <- rep("", length(terms))
  cats[grepl("ribosom",      terms, fixed = TRUE)] <- "Ribosome"
  cats[grepl("extracellular", terms, fixed = TRUE) |
       grepl("matrix",        terms, fixed = TRUE)] <- "Extracellular"
  cats[grepl("immune",       terms, fixed = TRUE)] <- "Immune"
  cats[grepl("migration",    terms, fixed = TRUE)] <- "Migration"
  factor(cats, levels = c("", "Ribosome", "Extracellular", "Immune", "Migration"))
}

pw_signed <- pw_collected %>%
  mutate(signed_p = -log10(pmax(fdr.q.val, 1e-20)) *
                    ifelse(direction == "up", 1, -1)) %>%
  group_by(term, contrast, subset_group) %>%
  summarise(mean_signed_p = mean(signed_p, na.rm = TRUE),
            n_celltypes   = n(),
            .groups = "drop")

pw_sp_gr1 <- pw_signed[pw_signed$contrast == "HCvsLAR" & pw_signed$subset_group == "4", ]
pw_sp_gr2 <- pw_signed[pw_signed$contrast == "HCvsLAR" & pw_signed$subset_group == "9", ]

colors <- viridis(n = 4)
names(colors) <- c("Ribosome", "Immune", "Migration", "Extracellular")

# ── Plot 1: original scatter (SPY vs SPO occurrence count) ───────────────────
if (nrow(pw_sp_gr1) > 0 && nrow(pw_sp_gr2) > 0) {
  data_scatter <- merge(pw_sp_gr1, pw_sp_gr2, by = "term") %>%
    add_count(n_celltypes.x, n_celltypes.y, name = "n_pathways") %>%
    mutate(text = assign_categories(str_to_lower(term)))

  p_scatter <- ggplot() +
    geom_point(data = data_scatter[data_scatter$text == "", ],
               aes(x = n_celltypes.x, y = n_celltypes.y, size = n_pathways),
               color = "gray") +
    geom_point(data = data_scatter[data_scatter$text != "", ],
               aes(x = n_celltypes.x, y = n_celltypes.y, color = text, size = n_pathways)) +
    xlab("No. occurrences of pathway\nin SPY") + ylab("No. occurrences of pathway\nin SPO") +
    theme_mouseonaut() +
    geom_abline(slope = 1, intercept =  0, linetype = "dashed", color = "gray") +
    geom_abline(slope = 1, intercept =  10, linetype = "dotted", color = "gray") +
    geom_abline(slope = 1, intercept = -10, linetype = "dotted", color = "gray") +
    scale_color_manual(values = colors, drop = FALSE) +
    scale_size(range = c(1, 3)) +
    labs(size = "No. of\npathways", color = "") +
    guides(size = guide_legend(order = 1), color = guide_legend(order = 2))

  save_plot(snakemake@output[[1]], p_scatter, width = 8, height = 6, unit = "cm")
} else {
  placeholder(snakemake@output[[1]], "No SPY/SPO data with subset_group 4 & 9")
}

# ── Plot 2: top 10 pathways barplot ──────────────────────────────────────────
pw_count <- pw_collected %>%
  filter(contrast == "HCvsLAR", subset_group %in% c("4", "9")) %>%
  group_by(term, subset_group) %>%
  summarise(n_celltypes = n(), .groups = "drop") %>%
  mutate(label = ifelse(subset_group == "4", "SPY (young)", "SPO (mature)"))

if (nrow(pw_count) > 0) {
  top_terms <- pw_count %>%
    group_by(term) %>%
    summarise(max_n = max(n_celltypes), .groups = "drop") %>%
    slice_max(max_n, n = 20) %>%
    pull(term)

  order_terms <- pw_count %>%
    filter(term %in% top_terms) %>%
    group_by(term) %>%
    summarise(max_n = max(n_celltypes), .groups = "drop") %>%
    arrange(max_n) %>%
    pull(term)

  clean <- function(x) str_wrap(str_to_title(str_replace_all(x, "[_:]", " ")), 35)

  plot_df <- pw_count %>%
    filter(term %in% top_terms) %>%
    mutate(term_clean = factor(clean(term), levels = clean(order_terms)))

  dir.create(dirname(snakemake@output[[2]]), recursive = TRUE, showWarnings = FALSE)
  p_top20 <- ggplot(plot_df, aes(x = n_celltypes, y = term_clean, fill = label)) +
    geom_bar(stat = "identity", position = position_dodge(0.7), width = 0.6) +
    scale_fill_manual(values = c("SPY (young)" = "#4575b4", "SPO (mature)" = "#d73027"),
                      name = "") +
    theme_mouseonaut() +
    xlab("No. occurrences of pathway (FDR < 0.05)") + ylab("") +
    theme(legend.position = "bottom")

  save_plot(snakemake@output[[2]], p_top20, width = 12, height = 14, unit = "cm")
} else {
  dir.create(dirname(snakemake@output[[2]]), recursive = TRUE, showWarnings = FALSE)
  placeholder(snakemake@output[[2]], "No SPY/SPO data with subset_group 4 & 9")
}
