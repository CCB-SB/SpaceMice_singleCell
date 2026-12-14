suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(stringr)
})

OUT_DIR <- "Plots_For_Paper/Supplementary/Hallmark"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

DEG_METHOD  <- "limma-voom"
RANK        <- "stat"
CT_COL      <- "CellOntology_Name"
FDR_CUT     <- 0.05
POOLED_LABELS <- c("POOLED", "nan", "")

tissues <- list.dirs("Results", recursive = FALSE, full.names = FALSE)
pw <- NULL
for (t in tissues) {
  f <- sprintf("Results/%s/Pathways/pathways_%s_for_%s_preranked_%s_hallmark_all.csv",
               t, DEG_METHOD, CT_COL, RANK)
  if (!file.exists(f)) next
  x <- read.csv(f, stringsAsFactors = FALSE)
  if (!nrow(x)) next
  x$Tissue <- t
  pw <- if (is.null(pw)) x else rbind(pw, x)
}
if (is.null(pw)) stop("No hallmark tables found - run from the pipeline root.")

pw$contrast     <- sub("__.*", "", pw$comparison)
pw$subset_group <- sub(".*__", "", pw$comparison)
pooled_all <- pw[pw$contrast == "HCvsLAR" & pw$subset_group %in% POOLED_LABELS, ]

tested_cts <- unique(paste(pooled_all$celltype, pooled_all$Tissue, sep = "|"))
n_tested   <- length(tested_cts)

sig <- pooled_all[pooled_all$`fdr.q.val` < FDR_CUT, ]
sig$key <- paste(sig$celltype, sig$Tissue, sep = "|")

cat(sprintf("\n%d hallmark sets tested across %d cell types; %d significant calls\n",
            length(unique(pooled_all$term)), n_tested, nrow(sig)))

breadth <- sig %>%
  group_by(term) %>%
  summarise(n_celltypes = n_distinct(key),
            n_up        = n_distinct(key[direction == "up"]),
            n_down      = n_distinct(key[direction == "down"]),
            mean_nes    = mean(nes, na.rm = TRUE),
            .groups = "drop") %>%
  mutate(pct_down = round(100 * n_down / (n_up + n_down)),
         label    = str_to_sentence(gsub("_", " ", sub("^HALLMARK_", "", term)))) %>%
  arrange(desc(n_celltypes))

cat("\n=== Hallmark breadth, pooled flight-versus-ground contrast ===\n")
print(as.data.frame(breadth[, c("label", "n_celltypes", "n_up", "n_down", "pct_down")]),
      row.names = FALSE)

write.csv(breadth, file.path(OUT_DIR, "Hallmark_breadth_pooled.csv"), row.names = FALSE)

THEMES <- list(
  "Oxidative phosphorylation" = "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
  "Translation (MYC targets, proxy)" = c("HALLMARK_MYC_TARGETS_V1", "HALLMARK_MYC_TARGETS_V2"),
  "ECM (EMT, proxy)" = "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
  "Immune" = c("HALLMARK_INFLAMMATORY_RESPONSE", "HALLMARK_INTERFERON_ALPHA_RESPONSE",
               "HALLMARK_INTERFERON_GAMMA_RESPONSE", "HALLMARK_ALLOGRAFT_REJECTION",
               "HALLMARK_TNFA_SIGNALING_VIA_NFKB", "HALLMARK_IL6_JAK_STAT3_SIGNALING",
               "HALLMARK_COMPLEMENT")
)
cat("\n=== The themes the reviewer named ===\n")
for (nm in names(THEMES)) {
  b <- breadth[breadth$term %in% THEMES[[nm]], ]
  if (!nrow(b)) { cat(sprintf("  %-34s not enriched in any cell type\n", nm)); next }
  cat(sprintf("  %-34s max %3d / %d cell types (%.0f%%), %d%% depleted\n",
              nm, max(b$n_celltypes), n_tested,
              100 * max(b$n_celltypes) / n_tested,
              round(sum(b$n_down) / sum(b$n_up + b$n_down) * 100)))
  for (i in seq_len(nrow(b)))
    cat(sprintf("        %-46s %3d  (%d up/%d down)\n",
                substr(b$label[i], 1, 44), b$n_celltypes[i], b$n_up[i], b$n_down[i]))
}

plot_df <- breadth %>%
  mutate(label = factor(label, levels = rev(label)))

pA <- ggplot(plot_df, aes(x = n_celltypes, y = label, fill = pct_down)) +
  geom_col(width = 0.72) +
  scale_fill_gradient2(low = "#d73027", mid = "grey85", high = "#4575b4",
                       midpoint = 50, limits = c(0, 100),
                       name = "% of occurrences\ndepleted") +
  labs(x = sprintf("No. of cell types in which the set is enriched or depleted (of %d tested)",
                   n_tested),
       y = NULL) +
  theme_bw(base_size = 7) +
  theme(panel.grid.major.y = element_blank(),
        axis.text.y = element_text(size = 5.5),
        legend.key.size = unit(3, "mm"),
        legend.title = element_text(size = 5.5),
        legend.text  = element_text(size = 5.5))

ggsave(file.path(OUT_DIR, "Hallmark_breadth.pdf"), pA,
       width = 18.4, height = max(8, 0.33 * nrow(plot_df) + 3), units = "cm")

hm <- sig %>%
  mutate(signed = -log10(pmax(`fdr.q.val`, 1e-10)) * ifelse(direction == "up", 1, -1),
         label  = str_to_sentence(gsub("_", " ", sub("^HALLMARK_", "", term)))) %>%
  group_by(label, key) %>%
  summarise(signed = mean(signed), .groups = "drop")

keep_sets <- breadth$label[breadth$n_celltypes >= 3]
hm <- hm[hm$label %in% keep_sets, ]
hm$label <- factor(hm$label, levels = rev(breadth$label[breadth$label %in% keep_sets]))

pB <- ggplot(hm, aes(x = key, y = label, fill = signed)) +
  geom_tile() +
  scale_fill_gradient2(low = "#4575b4", mid = "white", high = "#d73027",
                       midpoint = 0, name = "signed\n-log10(FDR)") +
  labs(x = sprintf("cell type x tissue (%d with >=1 enriched hallmark)",
                   length(unique(hm$key))), y = NULL) +
  theme_bw(base_size = 7) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.text.y = element_text(size = 5.5),
        panel.grid = element_blank(),
        legend.key.size = unit(3, "mm"),
        legend.title = element_text(size = 5.5),
        legend.text  = element_text(size = 5.5))

ggsave(file.path(OUT_DIR, "Hallmark_heatmap.pdf"), pB,
       width = 18.4, height = max(7, 0.33 * length(keep_sets) + 3), units = "cm")

cat(sprintf("\nWritten to %s/\n  Hallmark_breadth.pdf\n  Hallmark_heatmap.pdf\n  Hallmark_breadth_pooled.csv\n\n",
            OUT_DIR))
