library(ggplot2)
library(dplyr)
library(stringr)
library(tidyr)
library(cowplot)

source("Unknown_Rscripts/Plots_theme.R")

Tissues         <- snakemake@params$tissues
gene_sets       <- snakemake@params$gene_sets
direction       <- snakemake@params$direction
deg_method      <- snakemake@params$deg_method
celltype_column <- snakemake@params$celltype_column
rank_methods    <- snakemake@params$rank_methods

# Load raw pathway data (with celltype) and summarised data for each ranking method
pw_raw_all  <- list()
pw_summ_all <- list()

for (rm in rank_methods) {
  pw_collected <- NA
  for (tissue in Tissues) {
    f <- paste("Results/", tissue, "/Pathways/pathways_", deg_method, "_for_", celltype_column,
               "_preranked_", rm, "_", gene_sets, "_", direction, ".csv", sep = "")
    if (!file.exists(f)) next
    pw <- read.csv(f)
    if (nrow(pw) < 1) next
    pw <- pw[pw$fdr.q.val < 0.05,]
    if (nrow(pw) < 1) next
    pw$Tissue <- tissue
    if (is.na(pw_collected)[1]) {pw_collected <- pw} else {pw_collected <- rbind(pw_collected, pw)}
  }
  if (is.na(pw_collected)[1]) next

  pw_collected$contrast     <- str_replace(pw_collected$comparison, "__.*", "")
  pw_collected$subset_group <- str_replace(pw_collected$comparison, ".*__", "")
  pw_raw_all[[rm]] <- pw_collected

  pw_summ_all[[rm]] <- pw_collected %>%
    mutate(signed_p = -log10(pmax(fdr.q.val, 1e-20)) * ifelse(direction == "up", 1, -1)) %>%
    group_by(term, contrast, subset_group) %>%
    summarise(mean_signed_p = mean(signed_p, na.rm = TRUE),
              n_celltypes   = n(),
              .groups = "drop") %>%
    mutate(rank_method = rm)
}

if (length(pw_summ_all) < 2) {
  pdf(snakemake@output[[1]]); plot.new(); title("Insufficient data for ranking comparison"); dev.off()
  quit(save = "no", status = 0)
}

pw_df   <- bind_rows(pw_summ_all)
pairs   <- combn(rank_methods, 2, simplify = FALSE)

# ── Panel A: pairwise scatter of mean signed-p across tissues/celltypes ──────

pw_sp <- pw_df %>%
  filter(contrast == "HCvsLAR", as.character(subset_group) %in% c("4", "9")) %>%
  mutate(group_label = ifelse(as.character(subset_group) == "4", "SPY", "SPO"))

pw_wide <- pw_sp %>%
  select(term, group_label, rank_method, mean_signed_p) %>%
  pivot_wider(names_from = rank_method, values_from = mean_signed_p, values_fn = mean)

scatter_panels <- lapply(pairs, function(pair) {
  m1 <- pair[1]; m2 <- pair[2]
  dtp <- pw_wide %>%
    select(term, group_label, all_of(c(m1, m2))) %>%
    rename(x = all_of(m1), y = all_of(m2)) %>%
    filter(!is.na(x), !is.na(y))
  if (nrow(dtp) == 0) return(NULL)

  label_df <- dtp %>%
    group_by(group_label) %>%
    summarise(r = round(cor(x, y, method = "spearman", use = "complete.obs"), 2),
              .groups = "drop") %>%
    mutate(label = paste0("r[s] == ", r))

  ggplot(dtp, aes(x = x, y = y)) +
    geom_point(color = "gray40", size = 0.5, alpha = 0.5) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray") +
    geom_text(data = label_df, aes(label = label), parse = TRUE,
              x = -Inf, y = Inf, hjust = -0.1, vjust = 1.5,
              size = 6 / .pt, inherit.aes = FALSE) +
    facet_wrap(~group_label) +
    xlab(paste0("Mean signed -log10(q)\n[", m1, "]")) +
    ylab(paste0("Mean signed -log10(q)\n[", m2, "]")) +
    theme_mouseonaut()
})
scatter_panels <- Filter(Negate(is.null), scatter_panels)

# ── Panel B: per-celltype Spearman rank correlation distribution ──────────────

# For each celltype × comparison, rank pathways by signed_p under each method
pw_raw_sp <- bind_rows(lapply(names(pw_raw_all), function(rm) {
  pw_raw_all[[rm]] %>%
    filter(contrast == "HCvsLAR", as.character(subset_group) %in% c("4", "9")) %>%
    mutate(
      group_label = ifelse(as.character(subset_group) == "4", "SPY", "SPO"),
      signed_p    = -log10(pmax(fdr.q.val, 1e-20)) * ifelse(direction == "up", 1, -1)
    ) %>%
    group_by(celltype, group_label, term) %>%
    summarise(signed_p = mean(signed_p, na.rm = TRUE), .groups = "drop") %>%
    mutate(rank_method = rm)
}))

# Compute Spearman r between each pair of methods per celltype × group
celltype_corr <- bind_rows(lapply(pairs, function(pair) {
  m1 <- pair[1]; m2 <- pair[2]
  pw_pair <- pw_raw_sp %>%
    filter(rank_method %in% c(m1, m2)) %>%
    pivot_wider(names_from = rank_method, values_from = signed_p, values_fn = mean) %>%
    rename(x = all_of(m1), y = all_of(m2)) %>%
    filter(!is.na(x), !is.na(y))

  pw_pair %>%
    group_by(celltype, group_label) %>%
    filter(n() >= 5) %>%
    summarise(r = tryCatch(cor(x, y, method = "spearman", use = "complete.obs"),
                           error = function(e) NA_real_),
              .groups = "drop") %>%
    filter(!is.na(r)) %>%
    mutate(pair = paste0(m1, "\nvs\n", m2))
}))

corr_panel <- ggplot(celltype_corr, aes(x = pair, y = r, fill = group_label)) +
  geom_boxplot(outlier.size = 0.5, width = 0.5, position = position_dodge(0.6)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "gray") +
  scale_fill_manual(values = c("SPY" = "#4575b4", "SPO" = "#d73027")) +
  xlab("") + ylab("Spearman r (per cell type)") +
  labs(fill = "") +
  theme_mouseonaut() +
  theme(axis.text.x = element_text(size = 6))

# ── Combine and save plot ─────────────────────────────────────────────────────

all_panels <- c(scatter_panels, list(corr_panel))
combined <- plot_grid(plotlist = all_panels, ncol = 1,
                      rel_heights = c(rep(1, length(scatter_panels)), 1.2))

save_plot(snakemake@output[[1]], combined,
          width = 9, height = (length(scatter_panels) + 1.2) * 4.5, unit = "cm")

# ── Save correlation summary table ───────────────────────────────────────────
# Summary: median Spearman r per ranking-method pair and condition
corr_summary <- celltype_corr %>%
  group_by(pair, group_label) %>%
  summarise(
    median_r  = round(median(r, na.rm = TRUE), 3),
    mean_r    = round(mean(r, na.rm = TRUE), 3),
    n_celltypes = n(),
    .groups = "drop"
  ) %>%
  dplyr::rename(
    Ranking_pair    = pair,
    Condition       = group_label,
    Median_Spearman_r = median_r,
    Mean_Spearman_r   = mean_r,
    N_celltypes       = n_celltypes
  ) %>%
  mutate(gene_sets = snakemake@params$gene_sets,
         direction = snakemake@params$direction,
         deg_method = snakemake@params$deg_method)

# Also include the pathway-level pairwise correlation (from pw_wide)
pw_corr_summary <- bind_rows(lapply(pairs, function(pair) {
  m1 <- pair[1]; m2 <- pair[2]
  dtp <- pw_wide %>%
    select(term, group_label, all_of(c(m1, m2))) %>%
    rename(x = all_of(m1), y = all_of(m2)) %>%
    filter(!is.na(x), !is.na(y))
  dtp %>%
    group_by(group_label) %>%
    summarise(
      Pathway_Spearman_r = round(cor(x, y, method = "spearman", use = "complete.obs"), 3),
      N_pathways = n(),
      .groups = "drop"
    ) %>%
    mutate(Ranking_pair = paste0(m1, " vs ", m2),
           gene_sets = snakemake@params$gene_sets,
           direction = snakemake@params$direction,
           deg_method = snakemake@params$deg_method)
}))

write.csv(pw_corr_summary, snakemake@output[[2]], row.names = FALSE)
