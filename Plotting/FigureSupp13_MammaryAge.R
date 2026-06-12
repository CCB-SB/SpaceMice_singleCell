library(ggplot2)
library(dplyr)
library(stringr)
library(cowplot)
library(clusterProfiler)
library(org.Mm.eg.db)
source("Unknown_Rscripts/Plots_theme.R")

W_CM <- 7.25 * 2.54   # 18.4 cm
H_CM <- 9.00 * 2.54   # 22.9 cm

TISSUE   <- "Marrow"    # tissue with most tissue-specific age genes (101 genes)
deg_file <- snakemake@input$degs

# ── Load Mammary age DEGs ──────────────────────────────────────────────────────
degs <- read.csv(deg_file, stringsAsFactors = FALSE)
degs$comparison <- paste(degs$contrast, degs$subset_group, sep = "_")

ags <- degs[degs$comparison == "group_4vsgroup_9_LAR", ]
age <- degs[degs$comparison == "group_4vsgroup_9_HC",  ]

if (nrow(ags) == 0) {
  message("No AGS DEGs found for ", TISSUE, " — writing placeholder")
  for (out in snakemake@output) { pdf(out); plot.new(); title("No Mammary AGS data"); dev.off() }
  quit(save = "no", status = 0)
}

# ── Classify genes ────────────────────────────────────────────────────────────
# AGS-specific: in AGS but NOT same direction in AGE (= not shared aging effect)
ags_genes  <- unique(ags$gene)
age_genes  <- unique(age$gene)

# Within Mammary AGS: classify specificity
# Cell-type-specific: appears in only ONE cell type in Mammary AGS
gene_ct_freq <- table(ags$gene)
ct_specific  <- names(gene_ct_freq[gene_ct_freq == 1])
multi_ct     <- names(gene_ct_freq[gene_ct_freq > 1])

# Among multi-cell-type genes, those only in AGS (not AGE) = tissue-AGS-specific
ags_only <- setdiff(multi_ct, age_genes)

# Cluster-specific (appears in ≥2 cell types in Mammary but across ≥2 cell type groups)
# Simplified: multi-cell-type AND not age-shared
cluster_specific <- ags_only

n_total    <- length(ags_genes)
n_ct_spec  <- length(ct_specific)
n_clust    <- length(cluster_specific)
n_tissue   <- length(setdiff(ags_only, ct_specific))  # multi-ct, AGS-only

# ── Panel A: bar chart ────────────────────────────────────────────────────────
bar_df <- data.frame(
  Category = factor(
    c("All AGS DEGs", "Cell type-\nspecific", "Cell cluster-\nspecific", "Tissue-\nspecific (AGS)"),
    levels = c("All AGS DEGs", "Cell type-\nspecific", "Cell cluster-\nspecific", "Tissue-\nspecific (AGS)")
  ),
  n = c(n_total, n_ct_spec, n_clust, n_tissue),
  fill = c("#bdbdbd", "#fc8d59", "#4575b4", "#74c476")
)

p_bar <- ggplot(bar_df, aes(x = Category, y = n, fill = fill)) +
  geom_bar(stat = "identity", width = 0.6) +
  geom_text(aes(label = n), vjust = -0.3, size = 7 / .pt) +
  scale_fill_identity() +
  theme_mouseonaut() +
  theme(plot.title   = element_text(size = 8, face = "bold"),
        axis.title = element_text(size = 8),
        axis.text    = element_text(size = 6),
        axis.text.x  = element_text(angle = 45, hjust = 1, size = 6),
        legend.text  = element_text(size = 6),
        legend.key.size = unit(2.5, "mm"),
        plot.margin  = margin(2, 3, 2, 2, "mm")) +
  xlab("") + ylab("No. genes") +
  ggtitle("")

# ── Panel B: top cell types by DEG count ─────────────────────────────────────
top_ct <- ags %>%
  count(celltype, name = "n_degs") %>%
  arrange(desc(n_degs)) %>%
  head(15) %>%
  mutate(celltype = factor(celltype, levels = rev(celltype)))

p_ct <- ggplot(top_ct, aes(x = n_degs, y = celltype)) +
  geom_bar(stat = "identity", fill = "#fc8d59", width = 0.7) +
  theme_mouseonaut() +
  theme(plot.title   = element_text(size = 8, face = "bold"),
        axis.title = element_text(size = 8),
        axis.text    = element_text(size = 6),
        legend.text  = element_text(size = 6),
        legend.key.size = unit(2.5, "mm"),
        plot.margin  = margin(2, 3, 2, 2, "mm")) +
  xlab("No. DEGs in AGS") + ylab("") +
  ggtitle("")

# ── Panel C: ORA on AGS-specific Mammary genes ───────────────────────────────
ora_genes <- unique(ags$gene[ags$gene %in% ags_only])

p_ora <- tryCatch({
  eg <- bitr(str_to_title(ora_genes), fromType = "ALIAS", toType = "ENTREZID",
             OrgDb = "org.Mm.eg.db", drop = TRUE)
  eg <- eg[!duplicated(eg$ALIAS), ]

  ego <- enrichGO(gene = eg$ENTREZID, OrgDb = org.Mm.eg.db,
                  ont = "ALL", pAdjustMethod = "BH", pvalueCutoff = 0.05,
                  readable = TRUE)

  if (is.null(ego) || nrow(ego@result) == 0) stop("No significant GO terms")

  pw <- ego@result[ego@result$p.adjust < 0.05, ]
  pw <- pw[order(pw$p.adjust), ][1:min(15, nrow(pw)), ]
  pw$log_padj <- -log10(pw$p.adjust)
  pw$Description <- factor(str_wrap(pw$Description, 45),
                            levels = rev(str_wrap(pw$Description, 45)))

  ggplot(pw, aes(x = log_padj, y = Description, fill = ONTOLOGY)) +
    geom_bar(stat = "identity", width = 0.7) +
    scale_fill_manual(values = c(BP = "#4575b4", MF = "#74c476", CC = "#fc8d59"),
                      name = "Ontology") +
    theme_mouseonaut() +
    theme(plot.title   = element_text(size = 8, face = "bold"),
          axis.title = element_text(size = 8),
          axis.text    = element_text(size = 6),
          legend.text  = element_text(size = 6),
          legend.key.size = unit(2.5, "mm"),
          plot.margin  = margin(2, 3, 2, 2, "mm")) +
    xlab("-log10(adj. p-value)") + ylab("") +
    ggtitle("")
}, error = function(e) {
  message("ORA failed: ", conditionMessage(e))
  ggplot() + theme_void() +
    annotate("text", x = 0.5, y = 0.5,
             label = paste("ORA: no significant pathways\n(n =", length(ora_genes), "genes)"),
             size = 8 / .pt)
})

# ── Assemble ──────────────────────────────────────────────────────────────────
top_row <- plot_grid(p_bar, p_ct, nrow = 1, rel_widths = c(1, 1.5),
                     labels = c("A", "B"), label_size = 9)
plot    <- plot_grid(top_row, p_ora, ncol = 1, rel_heights = c(1, 1.3),
                     labels = c("", "C"), label_size = 9)

save_plot(snakemake@output[[1]], plot, width = W_CM, height = H_CM, unit = "cm")
