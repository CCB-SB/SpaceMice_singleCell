suppressPackageStartupMessages({
  library(ggplot2)
})
source("Scripts/Functions/Plots_theme.R")

aucc_csv <- snakemake@input$aucc
k_main   <- snakemake@params$k

POOLED_COMPARISON <- "method: wilcox vs limma-voom (HCvsLAR_)"

PT_MIN <- 6

cc <- read.csv(aucc_csv, stringsAsFactors = FALSE, check.names = FALSE)

pooled <- cc[cc$comparison == POOLED_COMPARISON & cc$k == k_main, ]
if (!nrow(pooled)) {
  stop("No rows for '", POOLED_COMPARISON, "' at k = ", k_main, " in ", aucc_csv,
       "\nAvailable comparisons: ",
       paste(unique(cc$comparison), collapse = " | "),
       "\nRe-run Scripts/analysis_aucc_concordance.R if the DEG tables changed.")
}

n_cells  <- nrow(pooled)
n_above  <- sum(pooled$aucc > pooled$aucc_null, na.rm = TRUE)
med_aucc <- median(pooled$aucc, na.rm = TRUE)
med_null <- median(pooled$aucc_null, na.rm = TRUE)
med_rho  <- median(pooled$spearman_signed, na.rm = TRUE)

message(sprintf(paste0("AUCC panel (pooled, k = %d): %d cell types; median AUCC ",
                       "%.3f, median null %.3f; %d above own null; median ",
                       "signed-score rho %.3f"),
                k_main, n_cells, med_aucc, med_null, n_above, med_rho))

ax_max <- max(c(pooled$aucc, pooled$aucc_null), na.rm = TRUE) * 1.05

p_aucc <- ggplot(pooled, aes(x = aucc_null, y = aucc)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50",
              linewidth = 0.4) +
  geom_point(colour = "grey35", size = 0.7, alpha = 0.7) +
  annotate("text", x = Inf, y = -Inf,
           label = "no better than chance",
           hjust = 1.05, vjust = -0.8, size = PT_MIN / .pt, colour = "grey50") +
  annotate("text", x = -Inf, y = Inf,
           label = sprintf(paste0("%d of %d cell types above\ntheir own chance ",
                                  "level\nmedian AUCC %.2f (chance %.2f)\n",
                                  "signed-score rho %.2f"),
                           n_above, n_cells, med_aucc, med_null, med_rho),
           hjust = -0.06, vjust = 1.3, size = PT_MIN / .pt,
           lineheight = 0.95, colour = "grey20") +
  scale_x_continuous(limits = c(0, ax_max), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, ax_max), expand = c(0, 0)) +
  labs(x = sprintf("AUCC expected under independence (k = %d)", k_main),
       y = sprintf("AUCC, donor-level vs\ncell-level ranking (k = %d)", k_main)) +
  theme_mouseonaut() +
  theme(axis.title = element_text(size = PT_MIN),
        axis.text  = element_text(size = PT_MIN))

save_plot(snakemake@output$pdf, p_aucc, width = 9, height = 5.5, unit = "cm")
message("Fig. S5 D (AUCC concordance) written")
