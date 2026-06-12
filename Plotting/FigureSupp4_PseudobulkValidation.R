library(ggplot2)
library(dplyr)
library(tidyr)
library(stringr)
library(cowplot)
library(viridis)
source("Unknown_Rscripts/Plots_theme.R")

W_CM <- 7.25 * 2.54   # 18.4 cm
H_CM <- 9.00 * 2.54   # 22.9 cm

Tissues         <- snakemake@params$tissues
celltype_column <- snakemake@params$celltype_column
gene_sets       <- snakemake@params$gene_sets
rank_method     <- snakemake@params$rank_method
direction       <- snakemake@params$direction

# ── Load filtered DEGs — both methods ─────────────────────────────────────────
load_degs <- function(method) {
  do.call(rbind, lapply(Tissues, function(t) {
    f <- file.path("Results", t, "DEGs",
                   sprintf("de_%s_for_%s_FCandP_filtered.csv", method, celltype_column))
    if (!file.exists(f)) return(NULL)
    d <- tryCatch(read.csv(f, stringsAsFactors = FALSE), error = function(e) NULL)
    if (is.null(d) || nrow(d) == 0) return(NULL)
    d$Tissue <- t
    d$method <- method
    d$comparison <- paste(d$contrast, d$subset_group, sep = "_")
    d
  }))
}

degs_wil <- load_degs("wilcox")
degs_lv  <- load_degs("limma-voom")

# ── Panel A: DEG count per tissue (wilcox vs limma-voom) ──────────────────────
count_degs <- function(degs, label) {
  if (is.null(degs)) return(NULL)
  degs %>%
    filter(comparison %in% c("HCvsLAR_4", "HCvsLAR_9")) %>%
    group_by(Tissue, comparison) %>%
    summarise(n = n(), .groups = "drop") %>%
    mutate(method = label)
}

cnt_wil <- count_degs(degs_wil, "wilcox")
cnt_lv  <- count_degs(degs_lv,  "limma-voom")
cnt_all <- rbind(cnt_wil, cnt_lv)

if (!is.null(cnt_all) && nrow(cnt_all) > 0) {
  tissue_order <- cnt_all %>%
    group_by(Tissue) %>%
    summarise(tot = sum(n), .groups = "drop") %>%
    arrange(tot) %>%
    pull(Tissue)

  cnt_all$Tissue_label <- factor(str_replace_all(cnt_all$Tissue, "_", " "),
                                  levels = str_replace_all(tissue_order, "_", " "))
  cnt_all$comparison_label <- ifelse(cnt_all$comparison == "HCvsLAR_4",
                                      "SPY (young)", "SPO (mature)")

  p_counts <- ggplot(cnt_all,
                     aes(x = Tissue_label, y = n, fill = method, alpha = comparison_label)) +
    geom_bar(stat = "identity", position = position_dodge(0.8), width = 0.7) +
    scale_fill_manual(values = c("wilcox" = "#2166ac", "limma-voom" = "#d73027"),
                      name = "Method") +
    scale_alpha_manual(values = c("SPY (young)" = 1, "SPO (mature)" = 0.5),
                       name = "Comparison") +
    theme_mouseonaut() +
    theme(plot.title  = element_blank(),
          axis.title  = element_text(size = 7),
          axis.text   = element_text(size = 6),
          axis.text.x = element_text(angle = 45, hjust = 1, size = 6),
          legend.text = element_text(size = 6),
          legend.key.size = unit(2.5, "mm"),
          plot.margin = margin(2, 3, 2, 2, "mm")) +
    xlab("") + ylab("No. significant DEGs")
} else {
  p_counts <- ggplot() + theme_void()
}

# ── Panel B: FC concordance scatter (SPY, shared genes) ──────────────────────
if (!is.null(degs_wil) && !is.null(degs_lv)) {
  spy_wil <- degs_wil %>%
    filter(comparison == "HCvsLAR_4") %>%
    select(gene, celltype, Tissue, avg_log2FC) %>%
    rename(FC_wilcox = avg_log2FC)

  spy_lv <- degs_lv %>%
    filter(comparison == "HCvsLAR_4") %>%
    select(gene, celltype, Tissue, avg_log2FC) %>%
    rename(FC_lv = avg_log2FC)

  fc_df <- inner_join(spy_wil, spy_lv, by = c("gene", "celltype", "Tissue"))

  if (nrow(fc_df) > 0) {
    r_val <- round(cor(fc_df$FC_wilcox, fc_df$FC_lv, use = "complete.obs"), 3)

    # Subsample for plotting if large
    fc_plot <- if (nrow(fc_df) > 50000) fc_df[sample(nrow(fc_df), 50000), ] else fc_df

    p_fc <- ggplot(fc_plot, aes(x = FC_wilcox, y = FC_lv)) +
      geom_point(size = 0.2, alpha = 0.4, color = "#4575b4") +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray50",
                  linewidth = 0.4) +
      geom_smooth(method = "lm", formula = y ~ x, se = FALSE, color = "#d73027",
                  linewidth = 0.3) +
      theme_mouseonaut() +
      theme(plot.title   = element_blank(),
            aspect.ratio = 1,
            axis.title   = element_text(size = 7),
            axis.text    = element_text(size = 6),
            legend.text  = element_text(size = 6),
            legend.key.size = unit(2.5, "mm"),
            plot.margin  = margin(2, 3, 2, 2, "mm")) +
      xlab("log2(fold-change) (wilcox, SPY)") + ylab("log2(fold-change) (limma-voom, SPY)")
  } else {
    p_fc <- ggplot() + theme_void()
  }
} else {
  p_fc <- ggplot() + theme_void()
}

# ── Panel C: Pathway occurrence scatter — limma-voom (Figure 2E style) ────────
pw_collected <- NULL
for (tissue in Tissues) {
  f <- paste0("Results/", tissue, "/Pathways/pathways_limma-voom_for_", celltype_column,
              "_preranked_", rank_method, "_", gene_sets, "_", direction, ".csv")
  if (!file.exists(f)) next
  pw <- tryCatch(read.csv(f, stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.null(pw) || nrow(pw) == 0) next
  pw$Tissue <- tissue
  pw_collected <- if (is.null(pw_collected)) pw else rbind(pw_collected, pw)
}

if (!is.null(pw_collected) && nrow(pw_collected) > 0) {
  pw_collected <- pw_collected[pw_collected$fdr.q.val < 0.05, ]
  pw_collected$contrast     <- str_replace(pw_collected$comparison, "__.*", "")
  pw_collected$subset_group <- str_replace(pw_collected$comparison, ".*__", "")

  pw_count <- pw_collected %>%
    filter(contrast == "HCvsLAR", subset_group %in% c("4", "9")) %>%
    group_by(term, subset_group) %>%
    summarise(n_celltypes = n(), .groups = "drop")

  pw_gr1 <- pw_count[pw_count$subset_group == "4", ]
  pw_gr2 <- pw_count[pw_count$subset_group == "9", ]

  if (nrow(pw_gr1) > 0 && nrow(pw_gr2) > 0) {
    scatter_df <- inner_join(pw_gr1, pw_gr2, by = "term") %>%
      add_count(n_celltypes.x, n_celltypes.y, name = "n_pathways") %>%
      mutate(term_lower = str_to_lower(term),
             text = {
               cats <- rep("", n())
               cats[grepl("ribosom",      term_lower)] <- "Ribosome"
               cats[grepl("extracellular", term_lower) |
                    grepl("matrix",        term_lower)] <- "Extracellular"
               cats[grepl("immune",       term_lower)] <- "Immune"
               cats[grepl("migration",    term_lower)] <- "Migration"
               factor(cats, levels = c("","Ribosome","Extracellular","Immune","Migration"))
             })

    colors_pw <- viridis(4)
    names(colors_pw) <- c("Ribosome","Immune","Migration","Extracellular")

    p_pw <- ggplot() +
      geom_point(data = scatter_df[scatter_df$text == "", ],
                 aes(x = n_celltypes.x, y = n_celltypes.y, size = n_pathways),
                 color = "gray") +
      geom_point(data = scatter_df[scatter_df$text != "", ],
                 aes(x = n_celltypes.x, y = n_celltypes.y,
                     color = text, size = n_pathways)) +
      geom_abline(slope = 1, intercept =  0,  linetype = "dashed",  color = "gray") +
      geom_abline(slope = 1, intercept =  10, linetype = "dotted",  color = "gray") +
      geom_abline(slope = 1, intercept = -10, linetype = "dotted",  color = "gray") +
      scale_color_manual(values = colors_pw, drop = FALSE) +
      scale_size(range = c(1, 3)) +
      theme_mouseonaut() +
      theme(plot.title   = element_blank(),
            aspect.ratio = 1,
            axis.title   = element_text(size = 7),
            axis.text    = element_text(size = 6),
            legend.text  = element_text(size = 6),
            legend.key.size = unit(2.5, "mm"),
            plot.margin  = margin(2, 3, 2, 2, "mm")) +
      xlab("No. occurrences of pathway in SPY") +
      ylab("No. occurrences of pathway in SPO") +
      labs(color = "", size = "No. of\npathways")
  } else {
    p_pw <- ggplot() + theme_void()
  }
} else {
  p_pw <- ggplot() + theme_void()
}

# ── Assemble ──────────────────────────────────────────────────────────────────
plot <- plot_grid(p_counts, plot_grid(p_fc, p_pw, ncol = 2, labels = c("B","C"),
                                       label_size = 9),
                  ncol = 1, rel_heights = c(1.1, 1), labels = c("A",""),
                  label_size = 9)

save_plot(snakemake@output[[1]], plot, width = W_CM, height = H_CM * 0.55, unit = "cm")
