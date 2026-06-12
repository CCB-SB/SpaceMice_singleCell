library(ggplot2)
library(dplyr)
library(stringr)
library(tidyr)
library(cowplot)

source("Unknown_Rscripts/Plots_theme.R")

Tissues         <- snakemake@params$tissues
rank_method     <- snakemake@params$rank_method
gene_sets       <- snakemake@params$gene_sets
direction       <- snakemake@params$direction
deg_methods     <- snakemake@params$deg_methods
celltype_column <- snakemake@params$celltype_column

# Load raw pathway data (with celltype) and summarised data for each DEG method
pw_raw_all  <- list()
pw_summ_all <- list()

for (dm in deg_methods) {
  pw_collected <- NA
  for (tissue in Tissues) {
    f <- paste("Results/", tissue, "/Pathways/pathways_", dm, "_for_", celltype_column,
               "_preranked_", rank_method, "_", gene_sets, "_", direction, ".csv", sep = "")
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
  pw_raw_all[[dm]] <- pw_collected

  pw_summ_all[[dm]] <- pw_collected %>%
    mutate(signed_p = -log10(pmax(fdr.q.val, 1e-20)) * ifelse(direction == "up", 1, -1)) %>%
    group_by(term, contrast, subset_group) %>%
    summarise(mean_signed_p = mean(signed_p, na.rm = TRUE),
              n_celltypes   = n(),
              .groups = "drop") %>%
    mutate(deg_method = dm)
}

if (length(pw_summ_all) < 2) {
  pdf(snakemake@output[[1]]); plot.new(); title("Insufficient data for DEG method comparison"); dev.off()
  quit(save = "no", status = 0)
}

pw_df <- bind_rows(pw_summ_all)
pairs <- combn(deg_methods, 2, simplify = FALSE)

# ── Panel A: pairwise scatter of mean signed-p ────────────────────────────────

pw_sp <- pw_df %>%
  filter(contrast == "HCvsLAR", as.character(subset_group) %in% c("4", "9")) %>%
  mutate(group_label = ifelse(as.character(subset_group) == "4", "SPY", "SPO"))

pw_wide <- pw_sp %>%
  select(term, group_label, deg_method, mean_signed_p) %>%
  pivot_wider(names_from = deg_method, values_from = mean_signed_p, values_fn = mean)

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

pw_raw_sp <- bind_rows(lapply(names(pw_raw_all), function(dm) {
  pw_raw_all[[dm]] %>%
    filter(contrast == "HCvsLAR", as.character(subset_group) %in% c("4", "9")) %>%
    mutate(
      group_label = ifelse(as.character(subset_group) == "4", "SPY", "SPO"),
      signed_p    = -log10(pmax(fdr.q.val, 1e-20)) * ifelse(direction == "up", 1, -1)
    ) %>%
    group_by(celltype, group_label, term) %>%
    summarise(signed_p = mean(signed_p, na.rm = TRUE), .groups = "drop") %>%
    mutate(deg_method = dm)
}))

celltype_corr <- bind_rows(lapply(pairs, function(pair) {
  m1 <- pair[1]; m2 <- pair[2]
  pw_pair <- pw_raw_sp %>%
    filter(deg_method %in% c(m1, m2)) %>%
    pivot_wider(names_from = deg_method, values_from = signed_p, values_fn = mean) %>%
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

# ── Combine and save ──────────────────────────────────────────────────────────

all_panels <- c(scatter_panels, list(corr_panel))
combined <- plot_grid(plotlist = all_panels, ncol = 1,
                      rel_heights = c(rep(1, length(scatter_panels)), 1.2))

save_plot(snakemake@output[[1]], combined,
          width = 9, height = (length(scatter_panels) + 1.2) * 4.5, unit = "cm")
