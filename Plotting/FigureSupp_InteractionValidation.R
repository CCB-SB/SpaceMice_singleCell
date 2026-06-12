library(ggplot2)
library(ggrepel)
library(cowplot)
library(stringr)
source("Unknown_Rscripts/Plots_theme.R")

wilcox_age  <- read.csv("Analysis/Age_Specific.csv",                 stringsAsFactors = FALSE)
interaction <- read.csv("Analysis/Condition_Age_MixedModel.csv",     stringsAsFactors = FALSE)

if (nrow(interaction) == 0) stop("Interaction model output is empty — rerun get_interaction_model_age")

# Significant in wilcox approach (already filtered upstream)
wilcox_sig <- unique(wilcox_age$gene)

# Significant in interaction model (padj < 0.05 & |FC| > 0.5)
int_sig <- interaction[interaction$category %in% c("Sig. upregulated", "Sig. downregulated"), ]
int_sig_genes <- unique(int_sig$gene)

# ── Panel A: overlap bar ───────────────────────────────────────────────────────
n_both   <- length(intersect(wilcox_sig, int_sig_genes))
n_wilcox <- length(setdiff(wilcox_sig, int_sig_genes))
n_int    <- length(setdiff(int_sig_genes, wilcox_sig))

bar_df <- data.frame(
  Set   = c("Both", "Wilcox only", "Interaction only"),
  Count = c(n_both, n_wilcox, n_int)
)
bar_df$Set <- factor(bar_df$Set, levels = c("Both", "Wilcox only", "Interaction only"))

p_overlap <- ggplot(bar_df, aes(x = Set, y = Count, fill = Set)) +
  geom_bar(stat = "identity", width = 0.6) +
  scale_fill_manual(values = c("Both" = "#2166ac", "Wilcox only" = "#74a9cf",
                                "Interaction only" = "#fc8d59")) +
  geom_text(aes(label = Count), vjust = -0.3, size = 7 / .pt) +
  theme_mouseonaut() +
  theme(legend.position = "none") +
  xlab("") + ylab("No. genes") +
  ggtitle("Gene overlap")

# ── Panel B: FC concordance scatter ───────────────────────────────────────────
# Merge on gene × Tissue × celltype (use LAR direction from wilcox = avg_log2FC.y)
wilcox_fc <- wilcox_age[, c("gene", "Tissue", "celltype", "avg_log2FC.y")]
colnames(wilcox_fc)[4] <- "FC_wilcox"

int_fc <- interaction[, c("gene", "Tissue", "celltype", "avg_log2FC")]
colnames(int_fc)[4] <- "FC_interaction"

merged <- merge(wilcox_fc, int_fc, by = c("gene", "Tissue", "celltype"))
merged$validated <- merged$gene %in% int_sig_genes

# Label top validated genes
merged <- merged[order(abs(merged$FC_wilcox), decreasing = TRUE), ]
label_genes <- merged$gene[merged$validated][1:min(10, sum(merged$validated))]

p_scatter <- ggplot(merged, aes(x = FC_wilcox, y = FC_interaction, color = validated)) +
  geom_point(size = 0.8, alpha = 0.5) +
  geom_hline(yintercept = 0, linewidth = 0.3, color = "gray50") +
  geom_vline(xintercept = 0, linewidth = 0.3, color = "gray50") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.4, color = "gray40") +
  geom_label_repel(
    data = merged[merged$gene %in% label_genes, ],
    aes(label = gene), size = 6 / .pt, max.overlaps = 15, fontface = "italic", show.legend = FALSE
  ) +
  scale_color_manual(values = c("TRUE" = "#2166ac", "FALSE" = "#bdbdbd"),
                     labels = c("TRUE" = "Significant in both", "FALSE" = "Wilcox only"),
                     name = "") +
  theme_mouseonaut() +
  theme(legend.position = "bottom") +
  xlab("log2(fold-change) (wilcox age approach)") +
  ylab("log2(fold-change) (interaction model)") +
  ggtitle(sprintf("Effect size concordance  (r = %.2f)",
                  cor(merged$FC_wilcox, merged$FC_interaction, use = "complete.obs")))

# ── Panel C: validation rate per tissue ───────────────────────────────────────
wilcox_by_tissue <- tapply(wilcox_age$gene, wilcox_age$Tissue, function(g) unique(g))
val_rate <- do.call(rbind, lapply(names(wilcox_by_tissue), function(tis) {
  g <- wilcox_by_tissue[[tis]]
  data.frame(
    Tissue        = str_replace_all(tis, "_", " "),
    n_wilcox      = length(g),
    n_validated   = sum(g %in% int_sig_genes),
    pct_validated = 100 * sum(g %in% int_sig_genes) / max(length(g), 1)
  )
}))
val_rate <- val_rate[order(val_rate$pct_validated, decreasing = TRUE), ]
val_rate$Tissue <- factor(val_rate$Tissue, levels = rev(val_rate$Tissue))

p_tissue <- ggplot(val_rate, aes(x = pct_validated, y = Tissue, size = n_wilcox)) +
  geom_point(color = "#2166ac", alpha = 0.7) +
  scale_size_continuous(name = "No. wilcox\ngenes", range = c(1, 5)) +
  theme_mouseonaut() +
  xlab("% validated by interaction model") + ylab("") +
  ggtitle("Validation rate per tissue")

# ── Combine and save ──────────────────────────────────────────────────────────
top_row <- plot_grid(p_overlap, p_tissue, nrow = 1, rel_widths = c(1, 1.8), labels = c("A", "B"))
plot    <- plot_grid(top_row, p_scatter, ncol = 1, rel_heights = c(1, 1.4), labels = c("", "C"))

save_plot(snakemake@output[[1]], plot, width = 18, height = 19.8, unit = "cm")
