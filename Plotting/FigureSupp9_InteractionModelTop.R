library(ggplot2)
library(dplyr)
library(stringr)
library(ggrepel)
library(cowplot)
library(clusterProfiler)
library(org.Mm.eg.db)
source("Scripts/Functions/Plots_theme.R")

W_IN <- 7.25

colors  <- read.csv("data/colors.csv", stringsAsFactors = FALSE)
color_v <- setNames(colors$Color, colors$ID)

int_dat <- tryCatch(
  read.csv("Analysis/Condition_Age_MixedModel.csv", stringsAsFactors = FALSE),
  error = function(e) data.frame()
)

if (nrow(int_dat) == 0) {
  message("Condition_Age_MixedModel.csv empty — writing placeholder")
  pdf(snakemake@output[[1]]); plot.new()
  title("Interaction model: no data yet"); dev.off()
  quit(save = "no", status = 0)
}

int_dat$sig <- !is.na(int_dat$p_val_adj) & int_dat$p_val_adj < 0.05 &
               abs(int_dat$avg_log2FC) > 0.5

tissue_counts <- int_dat[int_dat$sig, ] %>%
  group_by(Tissue) %>%
  summarise(n_degs = n_distinct(paste(gene, celltype)),
            n_cts  = n_distinct(celltype), .groups = "drop") %>%
  arrange(desc(n_degs)) %>%
  mutate(Tissue_label = factor(str_replace_all(Tissue, "_", " "),
                               levels = str_replace_all(Tissue, "_", " ")),
         ct_label = sprintf("%d cell type%s", n_cts, ifelse(n_cts == 1, "", "s")))

p_A <- ggplot(tissue_counts, aes(x = Tissue_label, y = n_degs, fill = Tissue)) +
  geom_bar(stat = "identity", width = 0.8) +
  geom_text(aes(label = ct_label), vjust = -0.4, size = 5 / .pt, colour = "grey25") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
  scale_fill_manual(values = color_v, guide = "none") +
  theme_mouseonaut() +
  theme(plot.title   = element_blank(),
        axis.title = element_text(size = 8),
        axis.text    = element_text(size = 6),
        axis.text.x  = element_text(angle = 45, hjust = 1),
        plot.margin  = margin(6, 3, 2, 2, "mm")) +
  xlab("") + ylab("Significant DEGs")

top_tissues <- tissue_counts %>%
  slice_max(n_degs, n = 6) %>%
  pull(Tissue)

make_mini_volcano <- function(tis) {
  d <- int_dat[int_dat$Tissue == tis, ] %>%
    mutate(neg_log10p = -log10(pmax(p_val_adj, 1e-300)))
  top_lab <- d[d$sig, ] %>% slice_max(abs(avg_log2FC), n = 10)

  ggplot(d, aes(x = avg_log2FC, y = neg_log10p)) +
    geom_point(aes(color = sig), size = 0.5, alpha = 0.5) +
    geom_text_repel(data = top_lab, aes(label = gene),
                    size = 5 / .pt, max.overlaps = 15,
                    fontface = "italic", show.legend = FALSE) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed",
               color = "gray50", linewidth = 0.3) +
    geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed",
               color = "gray50", linewidth = 0.3) +
    scale_color_manual(values = c("FALSE" = "gray70", "TRUE" = color_v[tis]),
                       guide = "none") +
    theme_mouseonaut() +
    theme(plot.title   = element_text(size = 6, hjust = 0.5),
          axis.title   = element_text(size = 6),
          axis.text    = element_text(size = 6),
          aspect.ratio = 1,
          plot.margin  = margin(1, 2, 1, 1, "mm")) +
    xlab("Interaction log2(fold-change)") + ylab("-log10(adj. p-value)") +
    ggtitle(sprintf("%s (%d cell type%s)",
                    str_replace_all(tis, "_", " "),
                    n_distinct(int_dat$celltype[int_dat$Tissue == tis]),
                    ifelse(n_distinct(int_dat$celltype[int_dat$Tissue == tis]) == 1, "", "s")))
}

volcano_plots <- lapply(top_tissues, make_mini_volcano)
p_B <- plot_grid(plotlist = volcano_plots, ncol = length(volcano_plots))

run_ora_tissue <- function(tis) {
  genes <- unique(int_dat$gene[int_dat$sig & int_dat$Tissue == tis])
  if (length(genes) < 3) return(NULL)
  eg <- tryCatch(bitr(genes, fromType = "SYMBOL", toType = "ENTREZID",
                      OrgDb = org.Mm.eg.db), error = function(e) NULL)
  if (is.null(eg) || nrow(eg) == 0) return(NULL)

  bg_genes <- unique(int_dat$gene[int_dat$Tissue == tis])
  bg <- tryCatch(bitr(bg_genes, fromType = "SYMBOL", toType = "ENTREZID",
                      OrgDb = org.Mm.eg.db), error = function(e) NULL)
  universe_ids <- if (!is.null(bg) && nrow(bg) > 0) unique(bg$ENTREZID) else NULL

  go_res <- tryCatch(
    enrichGO(gene = eg$ENTREZID, universe = universe_ids,
             OrgDb = org.Mm.eg.db, ont = "BP",
             pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2,
             readable = TRUE, minGSSize = 5, maxGSSize = 500),
    error = function(e) NULL)
  if (is.null(go_res)) return(NULL)
  top5 <- go_res@result[go_res@result$p.adjust < 0.05, ]
  if (nrow(top5) == 0) return(NULL)
  top5 <- top5[order(top5$p.adjust), ][1:min(5, nrow(top5)), ]
  data.frame(Tissue = tis,
             Description = top5$Description,
             log_p = -log10(top5$p.adjust),
             stringsAsFactors = FALSE)
}

ora_per_tissue <- do.call(rbind, lapply(as.character(tissue_counts$Tissue), run_ora_tissue))

p_C <- if (!is.null(ora_per_tissue) && nrow(ora_per_tissue) > 0) {
  ora_per_tissue$Tissue <- factor(ora_per_tissue$Tissue, levels = tissue_counts$Tissue)
  ora_per_tissue <- ora_per_tissue[order(ora_per_tissue$Tissue, ora_per_tissue$log_p), ]
  ora_per_tissue$key <- factor(paste0(ora_per_tissue$Tissue, ":", ora_per_tissue$Description),
                               levels = paste0(ora_per_tissue$Tissue, ":", ora_per_tissue$Description))
  ggplot(ora_per_tissue, aes(y = key, x = log_p)) +
    geom_col(fill = "#a6bddb", width = 0.7) +
    geom_vline(xintercept = -log10(0.05), linetype = "dashed",
               color = "gray50", linewidth = 0.3) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.1))) +
    scale_y_discrete(labels = function(x) str_wrap(sub("^[^:]+:", "", x), width = 25)) +
    facet_grid(Tissue ~ ., scales = "free_y", space = "free_y") +
    theme_mouseonaut() +
    theme(plot.title  = element_blank(),
          axis.title  = element_text(size = 8),
          axis.text   = element_text(size = 6),
          strip.text  = element_text(size = 6),
          plot.margin = margin(2, 3, 2, 2, "mm")) +
    xlab("-log10(adj. p-value)") + ylab("")
} else {
  ggplot() + theme_void() +
    annotate("text", x = 0.5, y = 0.5, label = "ORA: insufficient data per tissue",
             size = 7 / .pt)
}

top_tissue_genes <- int_dat[int_dat$sig, ] %>%
  mutate(log10p = -log10(pmax(p_val_adj, 1e-300)),
         dir    = ifelse(avg_log2FC > 0, "UP", "DOWN")) %>%
  group_by(Tissue) %>%
  slice_max(log10p, n = 5, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(Tissue = factor(Tissue, levels = tissue_counts$Tissue)) %>%
  mutate(unit_label = paste0(str_replace_all(as.character(Tissue), "_", " "),
                             "\n", celltype)) %>%
  arrange(Tissue, celltype, log10p) %>%
  mutate(unit_label = factor(unit_label, levels = unique(unit_label)),
         gene_key   = factor(paste0(unit_label, ":", gene),
                             levels = paste0(unit_label, ":", gene)))

fc_lim <- ceiling(quantile(abs(top_tissue_genes$avg_log2FC), 0.95, na.rm = TRUE))
p_D <- ggplot(top_tissue_genes, aes(y = gene_key, x = log10p, fill = avg_log2FC)) +
  geom_col(width = 0.7) +
  scale_fill_gradient2(low = "#4575b4", mid = "white", high = "#d73027",
                       midpoint = 0, limits = c(-fc_lim, fc_lim),
                       oob = scales::squish, name = "log2(fold-change)") +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 4),
                     expand = expansion(mult = c(0, 0.1))) +
  scale_y_discrete(labels = function(x) sub("^[^:]+:", "", x)) +
  facet_grid(unit_label ~ ., scales = "free_y", space = "free_y") +
  theme_mouseonaut() +
  theme(plot.title    = element_blank(),
        axis.title    = element_text(size = 8),
        axis.text     = element_text(size = 6),
        axis.text.y   = element_text(face = "italic"),
        strip.text.y  = element_text(size = 5, angle = 0, lineheight = 0.9),
        strip.text    = element_text(size = 5),
        legend.text   = element_text(size = 6),
        legend.title  = element_text(size = 7),
        legend.key.size = unit(3, "mm"),
        plot.margin   = margin(2, 3, 2, 2, "mm")) +
  xlab("-log10(adj. p-value)") + ylab("")

top_row  <- plot_grid(p_A,      ncol = 1, labels = "A",         label_size = 9)
mid_row  <- plot_grid(p_B,      ncol = 1, labels = "B",         label_size = 9)
bot_row  <- plot_grid(p_C, p_D, ncol = 2, labels = c("C", "D"), label_size = 9)

full <- plot_grid(top_row, mid_row, bot_row,
                  ncol = 1, rel_heights = c(0.26, 0.29, 0.45))

save_plot(snakemake@output[[1]], full, width = W_IN, height = 15.2 / 2.54)
