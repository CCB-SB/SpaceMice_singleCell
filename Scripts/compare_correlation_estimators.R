suppressPackageStartupMessages({
  library(dplyr)
  library(data.table)
})

DEG_METHOD      <- "limma-voom"
CELLTYPE_COLUMN <- "CellOntology_Name"
STAT_CUT        <- 2
MIN_GENES       <- 200

RESULTS <- "Results"

tissues <- list.dirs(RESULTS, full.names = FALSE, recursive = FALSE)
tissues <- tissues[nzchar(tissues)]

collected <- rbindlist(lapply(tissues, function(tissue) {
  f <- file.path(RESULTS, tissue, "DEGs",
                 sprintf("de_%s_for_%s.csv", DEG_METHOD, CELLTYPE_COLUMN))
  if (!file.exists(f)) return(NULL)
  d <- fread(f)
  if (nrow(d) == 0) return(NULL)
  d$Tissue <- tissue
  d
}), fill = TRUE)

if (nrow(collected) == 0) stop("No DEG tables found under ", RESULTS)

collected$comparison <- paste(collected$contrast, collected$subset_group, sep = "_")
collected$ID         <- paste(collected$celltype, collected$Tissue, sep = " ")

compare_pair <- function(comparison_x, comparison_y, panel) {
  dx <- collected[collected$comparison == comparison_x, ]
  dy <- collected[collected$comparison == comparison_y, ]
  if (nrow(dx) == 0 || nrow(dy) == 0) {
    message("  no rows for ", comparison_x, " / ", comparison_y)
    return(NULL)
  }

  paired <- inner_join(
    dx[, .(gene, ID, Tissue, celltype, fc_x = avg_log2FC, t_x = stat)],
    dy[, .(gene, ID, fc_y = avg_log2FC, t_y = stat)],
    by = c("gene", "ID"))

  rbindlist(lapply(unique(paired$ID), function(id) {
    sub <- paired[paired$ID == id, ]
    if (nrow(sub) < MIN_GENES) return(NULL)

    strong <- sub[abs(sub$t_x) >= STAT_CUT | abs(sub$t_y) >= STAT_CUT, ]

    data.table(
      panel    = panel,
      ID       = id,
      Tissue   = sub$Tissue[1],
      n_genes  = nrow(sub),
      n_strong = nrow(strong),
      r        = cor(sub$fc_x, sub$fc_y, method = "pearson"),
      rho      = cor(sub$fc_x, sub$fc_y, method = "spearman"),
      r_strong = if (nrow(strong) >= 50)
                   cor(strong$fc_x, strong$fc_y, method = "pearson") else NA_real_
    )
  }), fill = TRUE)
}

PAIRS <- list(
  list(x = "HCvsLAR_4",               y = "HCvsLAR_9",               panel = "Fig 1G x-axis: SPY vs SPO"),
  list(x = "group_4vsgroup_9_HC",     y = "group_4vsgroup_9_LAR",    panel = "Fig 1G y-axis / Fig 4C: AGE vs AGS")
)

res <- rbindlist(lapply(PAIRS, function(p) compare_pair(p$x, p$y, p$panel)), fill = TRUE)

if (nrow(res) == 0) stop("No cell type reached ", MIN_GENES, " shared genes.")

res$gap <- res$r - res$rho

cat("\n================ SUMMARY BY PANEL ================\n")
summary_tbl <- res %>%
  group_by(panel) %>%
  summarise(
    n_celltypes  = n(),
    median_r     = round(median(r,        na.rm = TRUE), 3),
    median_rho   = round(median(rho,      na.rm = TRUE), 3),
    median_gap   = round(median(gap,      na.rm = TRUE), 3),
    median_rstr  = round(median(r_strong, na.rm = TRUE), 3),
    .groups = "drop")
print(as.data.frame(summary_tbl))

cat("\n  median_gap  = median(r - rho). Large positive -> the estimators disagree.\n")
cat("  median_rstr = Pearson on well-determined genes only (|t| >=", STAT_CUT, ").\n")
cat("                Close to median_r  -> dilution, Pearson is the better choice.\n")
cat("                Close to median_rho -> tail-driven, Spearman is the better choice.\n")

cat("\n================ THE CELL TYPES QUOTED IN THE PAPER ================\n")
cat("Submitted values, all Pearson: microglial cell / Myeloid Forebrain 0.96,\n")
cat("mesenchymal stem cell / SCAT 0.92, endothelial cell / BAT 0.89,\n")
cat("erythroblast / Marrow 0.57, proerythroblast / Marrow 0.42.\n\n")
quoted <- c("microglial cell", "mesenchymal stem cell", "endothelial cell",
            "erythroblast", "proerythroblast")
hits <- res[grepl(paste(quoted, collapse = "|"), res$ID), ]
hits <- hits[order(-hits$r), ]
print(as.data.frame(hits[, .(panel, ID, n_genes, n_strong,
                             r = round(r, 3), rho = round(rho, 3),
                             r_strong = round(r_strong, 3))]))

cat("\n================ WHERE THEY DISAGREE MOST ================\n")
worst <- res[order(-abs(res$gap)), ][seq_len(min(15, nrow(res))), ]
print(as.data.frame(worst[, .(panel, ID, n_genes,
                              r = round(r, 3), rho = round(rho, 3),
                              gap = round(gap, 3), r_strong = round(r_strong, 3))]))

out <- "Paper_Numbers/correlation_estimator_comparison.csv"
dir.create("Paper_Numbers", showWarnings = FALSE)
fwrite(res, out)
cat("\nFull table written to", out, "\n")
