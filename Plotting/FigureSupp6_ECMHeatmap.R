library(ggplot2)
library(dplyr)
library(tidyr)
library(stringr)
library(cowplot)
source("Unknown_Rscripts/Plots_theme.R")

W_IN <- 4.0   # ~10 cm
H_IN <- 4.0   # ~10 cm

Tissues         <- snakemake@params$tissues
deg_method      <- snakemake@params$deg_method
celltype_column <- snakemake@params$celltype_column


# Ensure output directories exist
for (out in snakemake@output) dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)

# ── Curated ECM gene list by category ────────────────────────────────────────
ecm_genes <- list(
  "Structural ECM" = c("Col1a2","Col3a1","Fn1","Col1a1","Ccn2"),
  "Pro-fibrotic"   = c("Acta2","Col4a1","Postn"),
  "Remodelling"    = c("Mmp14","Timp3"),
  "Systemic"       = c("Ahnak","Tpt1")
)
all_ecm <- unlist(ecm_genes, use.names = FALSE)

# ── Restrict to ECM tissues ───────────────────────────────────────────────────
ECM_TISSUES <- c("Aorta", "Heart_Atria", "Heart_Ventricles",
                 "Kidney",
                 "BAT", "GAT", "MAT", "SCAT",
                 "Thymus", "Mammary")
tissue_system <- c(
  Aorta            = "Cardio-\nvascular",
  Heart_Atria      = "Cardio-\nvascular",
  Heart_Ventricles = "Cardio-\nvascular",
  Kidney           = "Kidney",
  BAT              = "Adipose",
  GAT              = "Adipose",
  MAT              = "Adipose",
  SCAT             = "Adipose",
  Thymus           = "Lymphoid / Mammary",
  Mammary          = "Lymphoid / Mammary"
)
system_order   <- c("Cardio-\nvascular", "Kidney", "Adipose", "Lymphoid / Mammary")
system_cols    <- c(
  "Cardio-\nvascular"    = "#d73027",
  "Kidney"            = "#fdae61",
  "Adipose"           = "#fc8d59",
  "Lymphoid / Mammary" = "#9e9ac8"
)

tissues_avail <- intersect(ECM_TISSUES, Tissues)

# ── Load DEGs ─────────────────────────────────────────────────────────────────
load_fc <- function(comparison_val, sig_only = FALSE) {
  do.call(rbind, lapply(tissues_avail, function(t) {
    f <- file.path("Results", t, "DEGs",
                   sprintf("de_%s_for_%s.csv", deg_method, celltype_column))
    if (!file.exists(f)) return(NULL)
    d <- tryCatch(read.csv(f, stringsAsFactors = FALSE), error = function(e) NULL)
    if (is.null(d) || nrow(d) == 0) return(NULL)
    d$comparison <- paste(d$contrast, d$subset_group, sep = "_")
    d <- d[d$comparison == comparison_val & d$gene %in% all_ecm, ]
    if (nrow(d) == 0) return(NULL)
    if (sig_only) d <- d[!is.na(d$p_val_adj) & d$p_val_adj < 0.05 &
                         abs(d$avg_log2FC) > 0.5, ]
    if (nrow(d) == 0) return(NULL)
    d %>%
      group_by(gene) %>%
      summarise(mean_fc = mean(avg_log2FC, na.rm = TRUE), .groups = "drop") %>%
      mutate(Tissue = t)
  }))
}

# ── Build long-format plot data frame ─────────────────────────────────────────
make_plot_df <- function(fc_df) {
  if (is.null(fc_df) || nrow(fc_df) == 0) return(NULL)

  gene_cat_map <- unlist(lapply(names(ecm_genes), function(cat)
    setNames(rep(cat, length(ecm_genes[[cat]])), ecm_genes[[cat]])))

  fc_df$gene_category <- gene_cat_map[fc_df$gene]
  fc_df$gene_category[is.na(fc_df$gene_category)] <- "Other"
  fc_df$tissue_system <- tissue_system[fc_df$Tissue]
  fc_df$tissue_system[is.na(fc_df$tissue_system)] <- "Other"

  # Ordered factors
  fc_df$gene <- factor(fc_df$gene,
                        levels = rev(unlist(ecm_genes)))
  fc_df$gene_category <- factor(fc_df$gene_category,
                                 levels = names(ecm_genes))
  tissue_levels <- intersect(
    unlist(lapply(system_order, function(s) names(tissue_system)[tissue_system == s])),
    fc_df$Tissue
  )
  fc_df$Tissue <- factor(gsub("_", " ", fc_df$Tissue),
                         levels = gsub("_", " ", tissue_levels))
  fc_df$tissue_system <- factor(fc_df$tissue_system, levels = system_order)

  fc_df[!is.na(fc_df$Tissue), ]
}

# ── ggplot heatmap with facets ────────────────────────────────────────────────
plot_ecm <- function(plot_df, fill_lim = 2) {
  if (is.null(plot_df) || nrow(plot_df) == 0) return(NULL)
  ggplot(plot_df, aes(x = Tissue, y = gene, fill = mean_fc)) +
    geom_tile(color = "white", linewidth = 0.3) +
    facet_grid(gene_category ~ tissue_system,
               scales = "free", space = "free") +
    scale_fill_gradient2(low = "#4575b4", mid = "white", high = "#d73027",
                         midpoint = 0, name = "Mean\nlog2(fold-change)",
                         limits = c(-fill_lim, fill_lim),
                         oob = scales::squish) +
    theme_mouseonaut() +
    theme(
      plot.title      = element_blank(),
      axis.text.x     = element_text(angle = 45, hjust = 1, size = 6),
      axis.text.y     = element_text(size = 6),
      axis.title      = element_blank(),
      strip.text.x    = element_text(size = 7, face = "bold"),
      strip.text.y    = element_text(size = 7, angle = 0),
      strip.background = element_rect(fill = "gray95", color = "gray70"),
      legend.text     = element_text(size = 6),
      legend.title    = element_text(size = 7),
      legend.key.size = unit(3, "mm"),
      plot.margin     = margin(2, 3, 2, 2, "mm")
    ) +
    xlab("") + ylab("")
}

# ── Build all data ────────────────────────────────────────────────────────────
if (length(tissues_avail) == 0) {
  for (out in snakemake@output) { pdf(out); plot.new(); title("No ECM tissues available"); dev.off() }
  quit(save = "no", status = 0)
}

df_spy     <- make_plot_df(load_fc("HCvsLAR_4", sig_only = FALSE))
df_spo     <- make_plot_df(load_fc("HCvsLAR_9", sig_only = FALSE))
df_spy_sig <- make_plot_df(load_fc("HCvsLAR_4", sig_only = TRUE))
df_spo_sig <- make_plot_df(load_fc("HCvsLAR_9", sig_only = TRUE))

# Compute shared fill limit from all non-sig data
all_fc <- c(df_spy$mean_fc, df_spo$mean_fc)
fill_lim <- if (length(all_fc) > 0) ceiling(quantile(abs(all_fc), 0.95, na.rm = TRUE)) else 2
fill_lim <- max(1, fill_lim)

placeholder <- function(path, msg = "No data available") {
  pdf(path); plot.new(); title(msg); dev.off()
}

# ── Output 1: SPY (all DEGs) ──────────────────────────────────────────────────
p_spy <- plot_ecm(df_spy, fill_lim)
if (is.null(p_spy)) placeholder(snakemake@output[[1]]) else
  save_plot(snakemake@output[[1]], p_spy, width = W_IN, height = H_IN)

# ── Output 2: SPO (all DEGs) ──────────────────────────────────────────────────
p_spo <- plot_ecm(df_spo, fill_lim)
if (is.null(p_spo)) placeholder(snakemake@output[[2]]) else
  save_plot(snakemake@output[[2]], p_spo, width = W_IN, height = H_IN)

# ── Output 3: significant only — SPY and SPO side by side ────────────────────
p_spy_sig <- plot_ecm(df_spy_sig, fill_lim)
p_spo_sig <- plot_ecm(df_spo_sig, fill_lim)

if (is.null(p_spy_sig) && is.null(p_spo_sig)) {
  placeholder(snakemake@output[[3]], "No significant ECM changes")
} else {
  plots <- Filter(Negate(is.null), list(
    if (!is.null(p_spy_sig)) p_spy_sig + ggtitle("SPY (young adult)") +
      theme(plot.title = element_text(size = 8, hjust = 0.5)),
    if (!is.null(p_spo_sig)) p_spo_sig + ggtitle("SPO (mature adult)") +
      theme(plot.title = element_text(size = 8, hjust = 0.5))
  ))
  p_sig <- plot_grid(plotlist = plots, ncol = length(plots),
                     labels = LETTERS[seq_along(plots)], label_size = 9)
  save_plot(snakemake@output[[3]], p_sig,
            width = W_IN * length(plots), height = H_IN)
}

system("sync")
