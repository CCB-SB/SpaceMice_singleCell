library(ggplot2)
library(dplyr)
library(tidyr)
library(stringr)
library(cowplot)

source("Unknown_Rscripts/Plots_theme.R")

Tissues         <- snakemake@params$tissues
deg_method      <- snakemake@params$deg_method      # method to validate (e.g. limma-voom)
ref_method      <- snakemake@params$ref_method       # reference method (wilcox, same as Fig 2C)
celltype_column <- snakemake@params$celltype_column
n_threshold     <- snakemake@params$n_threshold      # recurrence threshold used in Fig 2C (default 40)

load_degs <- function(method) {
  collected <- NA
  for (tissue in Tissues) {
    f <- paste0("Results/", tissue, "/DEGs/de_", method, "_for_", celltype_column, "_FCandP_filtered.csv")
    if (!file.exists(f)) next
    d <- read.csv(f)
    if (nrow(d) < 1) next
    d$Tissue <- tissue
    if (is.na(collected)[1]) collected <- d else collected <- rbind(collected, d)
  }
  collected
}

# ── Step 1: identify the Fig 2C gene set from the reference method ────────────

ref_degs <- load_degs(ref_method)
if (is.na(ref_degs)[1]) {
  message("No DEG files found for reference method — writing placeholder")
  for (f in unlist(snakemake@output)) { pdf(f); plot.new(); title("No data available"); dev.off() }
  quit(save = "no", status = 0)
}
ref_degs$comparison <- paste(ref_degs$contrast, ref_degs$subset_group, sep = "_")
ref_filt <- ref_degs[ref_degs$comparison %in% c("HCvsLAR_4", "HCvsLAR_9"), ]

freq_ref <- ref_filt %>%
  group_by(gene, comparison) %>%
  summarise(n = n(), .groups = "drop")

int_genes <- freq_ref[freq_ref$n >= n_threshold, ]
nrib_genes <- int_genes[!grepl("^Rp", int_genes$gene), ]

fig2c_genes <- intersect(
  nrib_genes$gene[nrib_genes$comparison == "HCvsLAR_4"],
  nrib_genes$gene[nrib_genes$comparison == "HCvsLAR_9"]
)

if (length(fig2c_genes) == 0) {
  message("No Fig2C genes found above threshold — writing placeholder")
  for (f in unlist(snakemake@output)) { pdf(f); plot.new(); title("No genes above threshold"); dev.off() }
  quit(save = "no", status = 0)
}

# ── Step 2: load the validation method and subset to Fig 2C genes ─────────────

val_degs <- load_degs(deg_method)
if (is.na(val_degs)[1]) {
  message("No DEG files found for validation method — writing placeholder")
  for (f in unlist(snakemake@output)) { pdf(f); plot.new(); title("No data available"); dev.off() }
  quit(save = "no", status = 0)
}
val_degs$comparison <- paste(val_degs$contrast, val_degs$subset_group, sep = "_")
val_filt <- val_degs[val_degs$comparison %in% c("HCvsLAR_4", "HCvsLAR_9"), ]

plot_data <- val_filt %>%
  filter(gene %in% fig2c_genes) %>%
  mutate(row_label = paste(Tissue, celltype, sep = " | ")) %>%
  select(row_label, gene, avg_log2FC, comparison) %>%
  distinct()

all_rows <- union(
  plot_data %>% filter(comparison == "HCvsLAR_4") %>% pull(row_label) %>% unique(),
  plot_data %>% filter(comparison == "HCvsLAR_9") %>% pull(row_label) %>% unique()
)

if (length(all_rows) == 0) {
  message("None of the Fig2C genes found in validation method data — writing placeholder")
  for (f in unlist(snakemake@output)) { pdf(f); plot.new(); title("No data available"); dev.off() }
  quit(save = "no", status = 0)
}

# ── Step 3: build ggplot heatmap ─────────────────────────────────────────────

# Aggregate and fill missing combinations with NA
heatmap_data <- plot_data %>%
  filter(!is.na(gene)) %>%
  group_by(row_label, gene, comparison) %>%
  summarise(avg_log2FC = mean(avg_log2FC, na.rm = TRUE), .groups = "drop") %>%
  complete(row_label  = all_rows,
           gene       = fig2c_genes,
           comparison = c("HCvsLAR_4", "HCvsLAR_9"),
           fill = list(avg_log2FC = NA))

# Order genes: regulatory | mt- | Rp
gene_order <- c(
  sort(fig2c_genes[!grepl("^mt-|^Rp", fig2c_genes)]),
  sort(fig2c_genes[grepl("^mt-",       fig2c_genes)]),
  sort(fig2c_genes[grepl("^Rp",        fig2c_genes)])
)
heatmap_data$gene      <- factor(heatmap_data$gene,      levels = gene_order)
heatmap_data$row_label <- factor(heatmap_data$row_label, levels = rev(all_rows))

comp_labels <- c("HCvsLAR_4" = "SPY", "HCvsLAR_9" = "SPO")

lim <- max(abs(heatmap_data$avg_log2FC), na.rm = TRUE)
lim <- min(lim, 2)

plot <- ggplot(heatmap_data, aes(x = gene, y = row_label, fill = avg_log2FC)) +
  geom_tile(color = "white", linewidth = 0.1) +
  facet_wrap(~ comparison, labeller = as_labeller(comp_labels), ncol = 2) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#d6604d",
                       midpoint = 0, limits = c(-lim, lim), na.value = "grey90",
                       name = "log2(fold-change)") +
  xlab("") + ylab("") +
  theme_mouseonaut() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6),
        axis.text.y = element_text(size = 6),
        strip.background = element_rect(color = "black", fill = "white"))

n_rows  <- length(all_rows)
n_genes <- length(fig2c_genes)

save_plot(snakemake@output[[1]], plot,
          width  = max(9, n_genes * 0.5 + 4),
          height = max(6, n_rows * 0.25 + 2),
          unit = "cm")

# ── Panel: # DEGs per tissue and avg FC per tissue ────────────────────────────

tissue_summary <- val_filt %>%
  filter(gene %in% fig2c_genes) %>%
  group_by(Tissue, comparison) %>%
  summarise(n_degs = n_distinct(gene), .groups = "drop") %>%
  mutate(
    Tissue     = str_replace(Tissue, "_", " "),
    comparison = recode(comparison, "HCvsLAR_4" = "SPY", "HCvsLAR_9" = "SPO")
  )

tissue_order <- tissue_summary %>%
  group_by(Tissue) %>%
  summarise(total = sum(n_degs), .groups = "drop") %>%
  arrange(total) %>%
  pull(Tissue)
tissue_summary$Tissue <- factor(tissue_summary$Tissue, levels = tissue_order)

p_ndegs <- ggplot(tissue_summary, aes(x = n_degs, y = Tissue, fill = comparison)) +
  geom_bar(stat = "identity", position = position_dodge(0.7), width = 0.6) +
  scale_fill_manual(values = c("SPY" = "#4575b4", "SPO" = "#d73027")) +
  xlab("No. of DEGs") + ylab("") +
  labs(fill = "") +
  theme_mouseonaut()

gene_summary <- val_filt %>%
  filter(gene %in% fig2c_genes) %>%
  group_by(gene, comparison) %>%
  summarise(avg_fc = mean(avg_log2FC, na.rm = TRUE), .groups = "drop") %>%
  mutate(comparison = recode(comparison, "HCvsLAR_4" = "SPY", "HCvsLAR_9" = "SPO"))

gene_order <- gene_summary %>%
  group_by(gene) %>%
  summarise(mean_fc = mean(avg_fc), .groups = "drop") %>%
  arrange(mean_fc) %>%
  pull(gene)
gene_summary$gene <- factor(gene_summary$gene, levels = gene_order)

p_gene_fc <- ggplot(gene_summary, aes(x = avg_fc, y = gene, fill = comparison)) +
  geom_bar(stat = "identity", position = position_dodge(0.7), width = 0.6) +
  geom_vline(xintercept = 0, color = "gray40", linewidth = 0.3) +
  scale_fill_manual(values = c("SPY" = "#4575b4", "SPO" = "#d73027")) +
  xlab("Mean log2(fold-change)") + ylab("") +
  labs(fill = "") +
  theme_mouseonaut()

save_plot(snakemake@output[[2]], p_ndegs,  width = 3, height = 6, unit = "cm")
save_plot(snakemake@output[[3]], p_gene_fc, width = 3, height = 6, unit = "cm")
