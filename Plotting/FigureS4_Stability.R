suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(stringr); library(patchwork)
})
source("Scripts/Functions/Plots_theme.R")
source("Scripts/Functions/pathway_clusters.R")

rank_csv    <- snakemake@input$ranking
tissues     <- snakemake@params$tissues
ct_col      <- snakemake@params$celltype_column
rank_method <- snakemake@params$rank_method
POOLED      <- c("POOLED", "nan", "")

PT_MIN <- 6

rk <- read.csv(rank_csv, stringsAsFactors = FALSE)
rk <- rk[rk$deg_method == "limma-voom", ]

MIN_PATHWAYS <- 10
n_before <- nrow(rk)
rk <- rk[!grepl("pval", rk$Ranking_pair), ]
n_signed <- nrow(rk)
rk <- rk[rk$N_pathways >= MIN_PATHWAYS, ]
message(sprintf(paste0("Ranking panel: %d comparisons -> %d after dropping pairs ",
                       "with the unsigned `pval` ranking -> %d with >= %d pathways"),
                n_before, n_signed, nrow(rk), MIN_PATHWAYS))

rk$pair <- str_replace_all(rk$Ranking_pair, " vs ", " vs\n")

ylim_lo <- min(0.5, floor(min(rk$Pathway_cor, na.rm = TRUE) * 20) / 20)

p_ranking <- ggplot(rk, aes(x = pair, y = Pathway_cor)) +
  geom_hline(yintercept = c(0.8, 0.9), linetype = "dotted",
             colour = "grey70", linewidth = 0.3) +
  geom_boxplot(outlier.shape = NA, fill = "grey90", linewidth = 0.3,
               width = 0.55) +
  geom_jitter(aes(colour = gene_sets), width = 0.12, size = 0.7, alpha = 0.8) +
  coord_cartesian(ylim = c(ylim_lo, 1)) +
  scale_colour_brewer(palette = "Dark2", name = NULL,
                      labels = c(go = "Gene Ontology", hallmark = "Hallmark")) +
  labs(x = NULL,
       y = "Pathway enrichment correlation\nbetween rankings") +
  theme_mouseonaut() +
  theme(axis.title  = element_text(size = PT_MIN),
        axis.text.x = element_text(size = PT_MIN),
        axis.text.y = element_text(size = PT_MIN),
        legend.position = "bottom",
        legend.key.size = unit(2.5, "mm"),
        legend.text = element_text(size = PT_MIN))

load_breadth <- function(sets) {
  pw <- NULL
  for (t in tissues) {
    f <- sprintf("Results/%s/Pathways/pathways_limma-voom_for_%s_preranked_%s_%s_all.csv",
                 t, ct_col, rank_method, sets)
    if (!file.exists(f)) next
    x <- read.csv(f, stringsAsFactors = FALSE)
    if (!nrow(x)) next
    x$Tissue <- t
    pw <- if (is.null(pw)) x else rbind(pw, x)
  }
  if (is.null(pw)) return(NULL)
  pw$contrast     <- sub("__.*", "", pw$comparison)
  pw$subset_group <- sub(".*__", "", pw$comparison)
  po <- pw[pw$contrast == "HCvsLAR" & pw$subset_group %in% POOLED, ]
  n_tested <- length(unique(paste(po$celltype, po$Tissue)))
  sig <- po[po$`fdr.q.val` < 0.05, ]
  sig$key <- paste(sig$celltype, sig$Tissue)
  br <- tapply(sig$key, sig$term, function(k) length(unique(k)))
  list(breadth = br, n_tested = n_tested)
}

PROGRAMMES <- list(
  "Oxidative phosphorylation" = c(go = "GOBP_OXIDATIVE_PHOSPHORYLATION",
                                  hallmark = "HALLMARK_OXIDATIVE_PHOSPHORYLATION"),
  "Translation / ribosome"    = c(go = "GOMF_STRUCTURAL_CONSTITUENT_OF_RIBOSOME",
                                  hallmark = "HALLMARK_MYC_TARGETS_V1"),
  "Immune"                    = c(go = "GOMF_MHC_PROTEIN_BINDING",
                                  hallmark = "HALLMARK_INFLAMMATORY_RESPONSE"),
  "Extracellular matrix"      = c(go = "GOMF_EXTRACELLULAR_MATRIX_STRUCTURAL_CONSTITUENT",
                                  hallmark = "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION")
)

bg <- load_breadth("go"); bh <- load_breadth("hallmark")
rows <- list()
for (nm in names(PROGRAMMES)) {
  for (coll in c("go", "hallmark")) {
    b <- if (coll == "go") bg else bh
    if (is.null(b)) next
    term <- PROGRAMMES[[nm]][[coll]]
    cells <- if (term %in% names(b$breadth)) as.integer(b$breadth[[term]]) else 0L
    rows[[length(rows) + 1]] <- data.frame(
      programme = nm,
      collection = if (coll == "go") "Gene Ontology" else "Hallmark",
      pct = 100 * cells / b$n_tested, cells = cells,
      stringsAsFactors = FALSE)
  }
}
cmp <- do.call(rbind, rows)
cmp$programme <- factor(cmp$programme, levels = rev(names(PROGRAMMES)))

message(sprintf("Collection panel: %d cell types tested under GO, %d under hallmark",
                if (is.null(bg)) NA_integer_ else bg$n_tested,
                if (is.null(bh)) NA_integer_ else bh$n_tested))

p_collection <- ggplot(cmp, aes(x = pct, y = programme, fill = collection)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.62) +
  geom_text(aes(label = cells), position = position_dodge(width = 0.7),
            hjust = -0.25, size = PT_MIN / .pt, colour = "grey25") +
  scale_x_continuous(limits = c(0, 85), expand = c(0, 0)) +
  scale_fill_manual(values = c("Gene Ontology" = "#8c6bb1",
                               "Hallmark" = "#41ab5d"), name = NULL) +
  labs(x = "Cell types in which the programme is enriched (%)", y = NULL) +
  theme_mouseonaut() +
  theme(axis.title  = element_text(size = PT_MIN),
        axis.text   = element_text(size = PT_MIN),
        legend.position = "bottom",
        legend.key.size = unit(2.5, "mm"),
        legend.text = element_text(size = PT_MIN),
        panel.grid.major.y = element_blank())

fig <- (p_ranking | p_collection) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 9, face = "bold"))

save_plot(snakemake@output$pdf, fig, width = 18.4, height = 8.5, unit = "cm")
saveRDS(fig, snakemake@output$rds)
message("Fig. S5 A-B (stability) written")
