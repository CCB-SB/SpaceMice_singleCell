library(ggplot2)
library(ggrepel)
library(cowplot)
library(stringr)
source("Scripts/Functions/Plots_theme.R")
source("Scripts/Functions/correlation.R")

ags_specific <- read.csv("Analysis/Age_Specific.csv",                 stringsAsFactors = FALSE)
interaction  <- read.csv("Analysis/Condition_Age_MixedModel.csv",     stringsAsFactors = FALSE)

if (nrow(interaction) == 0) stop("Interaction model output is empty — rerun get_interaction_model_age")

ags_sig <- unique(ags_specific$gene)

int_sig <- interaction[interaction$category %in% c("Sig. upregulated", "Sig. downregulated"), ]
int_sig_genes <- unique(int_sig$gene)

n_both <- length(intersect(ags_sig, int_sig_genes))
n_ags  <- length(setdiff(ags_sig, int_sig_genes))
n_int  <- length(setdiff(int_sig_genes, ags_sig))

SET_LEVELS <- str_wrap(c("Both", "AGS contrast only", "Interaction only"),
                       width = 12)
SET_FILL   <- setNames(c("#2166ac", "#74a9cf", "#fc8d59"), SET_LEVELS)

bar_df <- data.frame(
  Set   = factor(SET_LEVELS, levels = SET_LEVELS),
  Count = c(n_both, n_ags, n_int)
)

p_overlap <- ggplot(bar_df, aes(x = Set, y = Count, fill = Set)) +
  geom_bar(stat = "identity", width = 0.6) +
  scale_fill_manual(values = SET_FILL) +
  geom_text(aes(label = Count), vjust = -0.3, size = 7 / .pt) +
  theme_mouseonaut() +
  theme(legend.position = "none") +
  xlab("") + ylab("No. genes")

ags_fc <- ags_specific[, c("gene", "Tissue", "celltype", "avg_log2FC.y")]
colnames(ags_fc)[4] <- "FC_ags"

int_fc <- interaction[, c("gene", "Tissue", "celltype", "avg_log2FC")]
colnames(int_fc)[4] <- "FC_interaction"

merged <- merge(ags_fc, int_fc, by = c("gene", "Tissue", "celltype"))
merged$validated <- merged$gene %in% int_sig_genes

merged <- merged[order(abs(merged$FC_ags), decreasing = TRUE), ]
label_genes <- merged$gene[merged$validated][1:min(10, sum(merged$validated))]

p_scatter <- ggplot(merged, aes(x = FC_ags, y = FC_interaction, color = validated)) +
  geom_point(size = 0.8, alpha = 0.5) +
  geom_hline(yintercept = 0, linewidth = 0.3, color = "gray50") +
  geom_vline(xintercept = 0, linewidth = 0.3, color = "gray50") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.4, color = "gray40") +
  geom_label_repel(
    data = merged[merged$gene %in% label_genes, ],
    aes(label = gene), size = 6 / .pt, max.overlaps = 15, fontface = "italic", show.legend = FALSE
  ) +
  scale_color_manual(values = c("TRUE" = "#2166ac", "FALSE" = "#bdbdbd"),
                     labels = c("TRUE" = "Significant in both",
                                "FALSE" = "AGS contrast only"),
                     name = "") +
  theme_mouseonaut() +
  theme(legend.position = "bottom") +
  xlab("log2(fold-change), stratified AGS contrast") +
  ylab("log2(fold-change),\ninteraction model") +
  annotate("text", x = -Inf, y = Inf, hjust = -0.06, vjust = 1.8,
           size = 6 / .pt, colour = "grey20",
           label = sprintf("Effect size concordance, %s",
                           cor_both(merged$FC_ags, merged$FC_interaction)$label))

ags_by_tissue <- tapply(ags_specific$gene, ags_specific$Tissue, function(g) unique(g))
val_rate <- do.call(rbind, lapply(names(ags_by_tissue), function(tis) {
  g <- ags_by_tissue[[tis]]
  data.frame(
    Tissue        = str_replace_all(tis, "_", " "),
    n_ags         = length(g),
    n_validated   = sum(g %in% int_sig_genes),
    pct_validated = 100 * sum(g %in% int_sig_genes) / max(length(g), 1)
  )
}))
val_rate <- val_rate[order(val_rate$pct_validated, decreasing = TRUE), ]
val_rate$Tissue <- factor(val_rate$Tissue, levels = rev(val_rate$Tissue))

message("Validation rate per tissue (dropped as a panel, kept as a number):")
print(val_rate, row.names = FALSE)

.letters <- panel_letters(first_panel_label("A"), 2L)

plot <- plot_grid(p_overlap, p_scatter, nrow = 1, rel_widths = c(1, 2),
                  labels = .letters, label_size = 9)

save_plot(snakemake@output[[1]], plot, width = 18.4, height = 7.0, unit = "cm")
