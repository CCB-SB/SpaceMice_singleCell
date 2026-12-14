library(ggplot2)
library(dplyr)
library(stringr)
library(tidyr)
library(cowplot)

source("Scripts/Functions/Plots_theme.R")
source("Scripts/Functions/correlation.R")

PT_MIN <- 6

Tissues         <- snakemake@params$tissues
rank_method     <- snakemake@params$rank_method
gene_sets       <- snakemake@params$gene_sets
direction       <- snakemake@params$direction
deg_methods     <- snakemake@params$deg_methods
celltype_column <- snakemake@params$celltype_column

pw_summ_all <- list()

for (dm in deg_methods) {
  pw_collected <- NA
  for (tissue in Tissues) {
    f <- paste("Results/", tissue, "/Pathways/pathways_", dm, "_for_", celltype_column,
               "_preranked_", rank_method, "_", gene_sets, "_", direction, ".csv", sep = "")
    if (!file.exists(f)) {
        stop("Expected input not found: ", f)
      }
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

  label_df <- do.call(rbind, lapply(split(dtp, dtp$group_label), function(d) {
    cb <- cor_both(d$x, d$y)
    data.frame(group_label = d$group_label[1],
               label = sprintf("r = %.2f, rho = %.2f\nn = %d pathways",
                               cb$r, cb$rho, cb$n),
               stringsAsFactors = FALSE)
  }))

  ggplot(dtp, aes(x = x, y = y)) +
    geom_point(color = "gray40", size = 0.5, alpha = 0.5) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray") +
    geom_text(data = label_df, aes(label = label),
              x = -Inf, y = Inf, hjust = -0.05, vjust = 1.3,
              size = PT_MIN / .pt, lineheight = 0.95,
              inherit.aes = FALSE) +
    facet_wrap(~group_label) +
    xlab(paste0("Mean signed -log10(q) [", m1, "]")) +
    ylab(paste0("Mean signed -log10(q) [", m2, "]")) +
    theme_mouseonaut() +
    theme(axis.title = element_text(size = PT_MIN),
          axis.text  = element_text(size = PT_MIN),
          strip.text = element_text(size = PT_MIN))
})
scatter_panels <- Filter(Negate(is.null), scatter_panels)

combined <- if (length(scatter_panels) == 1) {
  scatter_panels[[1]]
} else {
  plot_grid(plotlist = scatter_panels, ncol = 1)
}

save_plot(snakemake@output[[1]], combined,
          width = 9, height = 5.5 * length(scatter_panels), unit = "cm")
