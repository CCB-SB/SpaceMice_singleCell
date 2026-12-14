suppressPackageStartupMessages({
  library(dplyr)
  library(data.table)
  library(stringr)
  library(tidyr)
})

dir.create("Paper_Numbers", showWarnings = FALSE)
OUT_MD <- "Paper_Numbers/paper_numbers.md"
con    <- file(OUT_MD, open = "wt")

.args     <- commandArgs(trailingOnly = TRUE)
DEG_METHOD <- if (length(.args) >= 1 && nzchar(.args[1])) .args[1] else "limma-voom"

RESULTS  <- "Results"

source("Scripts/Functions/paths.R")
source("Scripts/Functions/paper_values.R")
OUT_VALUES <- "Paper_Numbers/values/stats.tsv"
source("Scripts/Functions/tissue_eligibility.R")
source("Scripts/Functions/correlation.R")

DATA_DIR <- get_data_root()

Tissues_SP <- c("BAT","Blood","Bone","Diaphragm","Eye","GAT",
                "Heart_Atria","Heart_Ventricles","Large_Intestine",
                "Limb_Muscle","Lung","Marrow","MAT",
                "Myeloid_Cerebellum","Myeloid_Forebrain","Myeloid_Hippocampus",
                "Non-myeloid_Hippocampus","Non-myeloid_Cerebellum",
                "Non-myeloid_Forebrain","Pancreas","SCAT",
                "Skeletal_Stem_Cells","Liver")

Tissues_AG <- c("Aorta","BAT","Blood","Bone","Diaphragm","Eye","GAT",
                "Heart_Atria","Heart_Ventricles","Large_Intestine",
                "Limb_Muscle","Liver","Lung","Mammary","Marrow","MAT",
                "Myeloid_Cerebellum","Myeloid_Forebrain","Myeloid_Hippocampus",
                "Non-myeloid_Hippocampus","Non-myeloid_Cerebellum",
                "Non-myeloid_Forebrain","Pancreas","SCAT","Spleen","Thymus",
                "Kidney","Skeletal_Stem_Cells")

p <- function(...) {
  msg <- paste0(...)
  cat(msg, "\n")
  writeLines(msg, con)
}
ph <- function(title, level = 2) {
  prefix <- paste(rep("#", level), collapse = "")
  p(sprintf("\n%s %s\n", prefix, title))
}
pfmt_corr <- function(r, padj) {
  p_str <- if (padj < 5e-324) "< 5×10⁻³²⁴" else sprintf("%.2e", padj)
  sprintf("r = %.2f, adj-p %s", r, p_str)
}

load_tissue_csv <- function(tissues, sub_path) {
  out <- lapply(tissues, function(t) {
    f <- file.path(RESULTS, t, sub_path)
    if (!file.exists(f)) return(NULL)
    d <- tryCatch(fread(f, data.table = FALSE), error = function(e) NULL)
    if (!is.null(d) && nrow(d) > 0) d$Tissue <- t
    d
  })
  rbindlist(out[!sapply(out, is.null)], fill = TRUE)
}

normalise_subset_group <- function(d) {
  if (!"subset_group" %in% colnames(d)) d$subset_group <- ""
  d$subset_group <- as.character(d$subset_group)
  d$subset_group[is.na(d$subset_group)] <- ""
  d
}

load_degs_unfiltered <- function(tissues, method = "wilcox") {
  d <- load_tissue_csv(tissues,
         sprintf("DEGs/de_%s_for_CellOntology_Name.csv", method))
  if (nrow(d) == 0) return(d)
  d <- normalise_subset_group(d)
  d$comparison <- paste(d$contrast, d$subset_group, sep = "_")
  d$ID         <- paste(d$celltype, d$Tissue, sep = " ")
  d
}

load_pseudobulk_logfc <- function(tissues, celltype_column = "CellOntology_Name") {
  d <- load_tissue_csv(tissues,
         sprintf("DEGs/pseudobulk_logfc_for_%s.csv", celltype_column))
  if (nrow(d) == 0) return(d)
  d <- normalise_subset_group(d)
  d$comparison <- paste(d$contrast, d$subset_group, sep = "_")
  d$ID         <- paste(d$celltype, d$Tissue, sep = " ")
  d
}

load_degs_filtered <- function(tissues, method = "wilcox") {
  d <- load_tissue_csv(tissues,
         sprintf("DEGs/de_%s_for_CellOntology_Name_FCandP_filtered.csv", method))
  if (nrow(d) == 0) return(d)
  d <- normalise_subset_group(d)
  d$comparison <- paste(d$contrast, d$subset_group, sep = "_")
  d$ID         <- paste(d$celltype, d$Tissue, sep = " ")
  d
}

calculate_corr <- function(degs1, degs2) {
  degs1 <- degs1[degs1$gene %in% degs2$gene, ]
  degs2 <- degs2[degs2$gene %in% degs1$gene, ]
  degs <- degs1 %>% dplyr::right_join(degs2, by = c("gene", "ID"))
  n_ids <- length(unique(degs$ID))
  result <- NULL
  for (cellt in unique(degs$ID)) {
    sub <- degs[degs$ID == cellt, ]
    if (nrow(sub) < 5) next
    {
      corr <- cor_test_safe(sub$avg_log2FC.x, sub$avg_log2FC.y, method = COR_METHOD)
      if (is.null(corr)) next
      res  <- data.frame(
        Value      = corr$estimate,
        p_val      = corr$p.value,
        n_genes    = nrow(sub),
        Celltype   = cellt,
        CelltypeShort = sub$celltype.y[1],
        Tissue     = sub$Tissue.y[1]
      )
      result <- if (is.null(result)) res else rbind(result, res)
    }
  }
  if (is.null(result)) return(NULL)
  result$p_val_adj <- p.adjust(result$p_val, method = "BH", n = n_ids)
  result[order(result$Value, decreasing = TRUE), ]
}

p(sprintf("# Paper Numbers — Space Mice SingleCell"))
p(sprintf("_Generated: %s_\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))

ph("SECTION 1 — Dataset Overview (cell counts)")

ct_info <- read.csv("data/celltype_info_updated.csv")

SAMPLE_COUNTS_CSV <- "Analysis/cell_counts_per_sample.csv"
CT_COUNTS_CSV     <- "Analysis/cell_counts_per_celltype.csv"

if (file.exists(SAMPLE_COUNTS_CSV) && file.exists(CT_COUNTS_CSV)) {
  sample_df    <- read.csv(SAMPLE_COUNTS_CSV)
  ct_sample_df <- read.csv(CT_COUNTS_CSV)
  colnames(sample_df)[colnames(sample_df) == "tissue"] <- "Tissue"

  total_cells <- sum(sample_df$n_cells)
  CELL_COUNT_SRC <- "Analysis/cell_counts_per_sample.csv"
  pv("cells_total", total_cells, CELL_COUNT_SRC)
  pv("samples_retained", nrow(sample_df), CELL_COUNT_SRC)
  pv("tissues_sp_n", length(unique(sample_df$Tissue)), CELL_COUNT_SRC)
  pv("cells_per_sample_min", min(sample_df$n_cells), CELL_COUNT_SRC)
  pv("cells_per_sample_max", max(sample_df$n_cells), CELL_COUNT_SRC)
  p(sprintf("**Total cells across all included SP tissues: %s**",
            format(total_cells, big.mark = ",")))
  p(sprintf("Cells per sample: min = %s, max = %s",
            format(min(sample_df$n_cells), big.mark = ","),
            format(max(sample_df$n_cells), big.mark = ",")))

  tissue_stats <- sample_df %>%
    group_by(Tissue) %>%
    summarise(total_cells  = sum(n_cells),
              median_cells = median(n_cells),
              sd_cells     = sd(n_cells),
              n_samples    = n(),
              .groups = "drop") %>%
    arrange(desc(median_cells))

  .hi <- tissue_stats[1, ]; .lo <- tissue_stats[nrow(tissue_stats), ]
  pv("tissue_cells_min", min(tissue_stats$total_cells), CELL_COUNT_SRC)
  pv("tissue_cells_max", max(tissue_stats$total_cells), CELL_COUNT_SRC)
  pv("tissue_median_top_name",   .hi$Tissue,       CELL_COUNT_SRC)
  pv("tissue_median_top_med",    .hi$median_cells, CELL_COUNT_SRC)
  pv("tissue_median_top_sd",     .hi$sd_cells,     CELL_COUNT_SRC)
  pv("tissue_median_bot_name",   .lo$Tissue,       CELL_COUNT_SRC)
  pv("tissue_median_bot_med",    .lo$median_cells, CELL_COUNT_SRC)
  pv("tissue_median_bot_sd",     .lo$sd_cells,     CELL_COUNT_SRC)

  p("\n### Cells per sample — per tissue (sorted by median)")
  p("| Tissue | n_samples | total_cells | median | SD |")
  p("|--------|-----------|-------------|--------|----|")
  for (i in seq_len(nrow(tissue_stats))) {
    p(sprintf("| %-30s | %d | %s | %s | %.1f |",
              tissue_stats$Tissue[i], tissue_stats$n_samples[i],
              format(tissue_stats$total_cells[i], big.mark = ","),
              format(round(tissue_stats$median_cells[i]), big.mark = ","),
              tissue_stats$sd_cells[i]))
  }

  if (all(c("group","age") %in% colnames(sample_df))) {
    G <- 4L
    balance_df <- sample_df %>%
      group_by(Tissue, group, age) %>%
      summarise(g_cells = sum(n_cells), .groups = "drop") %>%
      group_by(Tissue) %>%
      summarise(
        B = {
          total <- sum(g_cells)
          all4  <- expand.grid(group = c("HC","LAR"), age = c(4L, 9L))
          obs   <- data.frame(group = group, age = age, g_cells = g_cells)
          merged <- merge(all4, obs, by = c("group","age"), all.x = TRUE)
          merged$g_cells[is.na(merged$g_cells)] <- 0
          p_g <- merged$g_cells / total
          sum((p_g - 1/G)^2)
        },
        .groups = "drop"
      ) %>%
      arrange(desc(B))

    n_unbal <- sum(balance_df$B > 0.125)
    .unbal <- balance_df$Tissue[balance_df$B > 0.125]
    pv("balance_unbalanced_n",       n_unbal,         CELL_COUNT_SRC)
    pv("balance_tissues_tested_n",   nrow(balance_df), CELL_COUNT_SRC)
    pv("balance_unbalanced_tissues", .unbal,          CELL_COUNT_SRC,
       "B(t) = sum((p_g - 1/4)^2) over the four design cells, threshold 0.125")
    .lar_share <- sample_df %>%
      group_by(Tissue) %>%
      summarise(lar = sum(n_cells[group == "LAR"]) / sum(n_cells), .groups = "drop")
    pv("balance_lar_share_tissues", .lar_share$Tissue, CELL_COUNT_SRC)
    pv("balance_lar_share_values",  .lar_share$lar,    CELL_COUNT_SRC,
       "fraction of a tissue's cells contributed by flight (LAR) samples")

    .design <- sample_df %>%
      group_by(Tissue, group, age) %>%
      summarise(n_animals = n(), .groups = "drop")
    .cells_per_tissue <- .design %>%
      group_by(Tissue) %>%
      summarise(n_design_cells = n(),
                min_animals    = min(n_animals),
                .groups = "drop")
    .thin  <- .cells_per_tissue$Tissue[.cells_per_tissue$n_design_cells == 4 &
                                       .cells_per_tissue$min_animals == 1]
    .empty <- .cells_per_tissue$Tissue[.cells_per_tissue$n_design_cells < 4]
    pv("design_thin_tissues_n", length(.thin), CELL_COUNT_SRC)
    pv("design_thin_tissues",   .thin,         CELL_COUNT_SRC,
       "all four condition x age cells occupied, but one holds a single animal")
    pv("design_empty_tissues_n", length(.empty), CELL_COUNT_SRC)
    pv("design_empty_tissues",   .empty,         CELL_COUNT_SRC,
       "at least one condition x age cell has no animals at all")
    p("\n### Design occupancy")
    p(sprintf("Tissues with a single animal in one design cell: %d (%s)",
              length(.thin), paste(.thin, collapse = ", ")))
    p(sprintf("Tissues with an empty design cell: %d (%s)",
              length(.empty), paste(.empty, collapse = ", ")))

    p(sprintf("\n### Group balance  B(t) = Σ( p_g - 1/4 )²  [threshold > 0.125]"))
    p(sprintf("**Unbalanced tissues (B > 0.125): %d / %d**", n_unbal, nrow(balance_df)))
    p("| Tissue | B(t) | balanced? |")
    p("|--------|------|-----------|")
    for (i in seq_len(nrow(balance_df))) {
      flag <- if (balance_df$B[i] > 0.125) "NO" else "yes"
      p(sprintf("| %-30s | %.4f | %-3s |",
                balance_df$Tissue[i], balance_df$B[i], flag))
    }
  } else {
    p("\n> **Balance calculation skipped** — re-run export_cell_counts.R to add 'group' and 'age' columns.")
  }

  ct_totals <- ct_sample_df %>%
    group_by(celltype) %>%
    summarise(n_cells = sum(Freq), .groups = "drop") %>%
    left_join(unique(ct_info[, c("CellOntology_Name","Overview2")]),
              by = c("celltype" = "CellOntology_Name")) %>%
    arrange(desc(n_cells))

  ov2_totals <- ct_totals %>%
    group_by(Overview2) %>%
    summarise(n_cells = sum(n_cells), .groups = "drop") %>%
    mutate(pct = n_cells / total_cells * 100) %>%
    arrange(desc(n_cells))

  .ov2 <- function(label) {
    row <- ov2_totals[ov2_totals$Overview2 == label & !is.na(ov2_totals$Overview2), ]
    if (nrow(row) != 1) stop(sprintf("Overview2 category '%s' not unique", label))
    row
  }
  for (.l in c("Glia cell", "Immune Cell", "Endothelial cell")) {
    .k <- tolower(gsub("[^a-z]", "", tolower(.l)))
    pv(paste0("ov2_", .k, "_pct"),   .ov2(.l)$pct,     CELL_COUNT_SRC)
    pv(paste0("ov2_", .k, "_cells"), .ov2(.l)$n_cells, CELL_COUNT_SRC)
  }

  .ct_n <- function(name) {
    row <- ct_totals[ct_totals$celltype == name, ]
    if (nrow(row) != 1) stop(sprintf("cell type '%s' not unique in ct_totals", name))
    row$n_cells
  }
  pv("ct_microglia_cells", .ct_n("microglial cell"),       CELL_COUNT_SRC)
  pv("ct_tcell_cells",     .ct_n("T cell"),                CELL_COUNT_SRC)
  pv("ct_bcell_cells",     .ct_n("B cell"),                CELL_COUNT_SRC)
  pv("ct_macmono_cells",   .ct_n("Macrophages/Monocytes"), CELL_COUNT_SRC)

  p("\n### Cell type composition by Overview2 category")
  p("| Cell type cluster | n_cells | % of total |")
  p("|------------------|---------|------------|")
  for (i in seq_len(nrow(ov2_totals))) {
    p(sprintf("| %-30s | %10s | %5.1f%% |",
              ov2_totals$Overview2[i],
              format(ov2_totals$n_cells[i], big.mark = ","),
              ov2_totals$pct[i]))
  }

  p("\n### Cell counts per CellOntology_Name (top 30)")
  p("| Celltype | n_cells | Overview2 |")
  p("|----------|---------|-----------|")
  for (i in seq_len(min(30, nrow(ct_totals)))) {
    p(sprintf("| %-40s | %8s | %-25s |",
              ct_totals$celltype[i],
              format(ct_totals$n_cells[i], big.mark = ","),
              ct_totals$Overview2[i]))
  }

} else {
  p("> **Cell counts not available** — pre-computed CSVs not found.")
  p("> Run once with the Seurat environment to generate them:")
  p(">   conda run -n test_project Rscript export_cell_counts.R")
  sample_df    <- data.frame()
  ct_sample_df <- data.frame()
}

comp_list <- lapply(Tissues_SP, function(t) {
  f <- file.path(RESULTS, t, "CelltypeComposition_Overview_CellID.csv")
  if (!file.exists(f)) return(NULL)
  d <- tryCatch(fread(f, data.table = FALSE), error = function(e) NULL)
  if (is.null(d) || nrow(d) == 0) return(NULL)
  colnames(d)[1] <- "row_idx"
  colnames(d) <- make.unique(colnames(d))
  d$Tissue <- t
  d
})
comp_all <- rbindlist(comp_list[!sapply(comp_list, is.null)], fill = TRUE)

p("\n> NOTE: UMAP joint-embedding cluster compositions (e.g. '85.8% endothelial")
p("> in cluster 1') require the integrated joint object and cannot be derived")
p("> from per-tissue Seurat objects. Run plot_cluster_composition_pie.R / Figure1D.R manually.")

ph("SECTION 2 — PVCA (variance decomposition)")

eligible_SP <- tissues_with_complete_design(Tissues_SP)
eligible_AG <- tissues_with_complete_design(Tissues_AG)
eligible_tissues_pvca <- union(eligible_SP, eligible_AG)

qpca_list <- lapply(eligible_SP, function(t) {
  f <- file.path(RESULTS, t, "QPCA_values.csv")
  if (!file.exists(f)) return(NULL)
  d <- fread(f, data.table = FALSE)
  d$tissue <- t
  d
})
qpca_tis <- rbindlist(qpca_list[!sapply(qpca_list, is.null)])

qpca_ag_list <- lapply(setdiff(eligible_AG, Tissues_SP), function(t) {
  f <- file.path(RESULTS, t, "QPCA_values.csv")
  if (!file.exists(f)) return(NULL)
  d <- fread(f, data.table = FALSE)
  d$tissue <- t
  d
})
qpca_ag_extra <- rbindlist(qpca_ag_list[!sapply(qpca_ag_list, is.null)], fill = TRUE)
qpca_all_tis  <- rbindlist(list(qpca_tis, qpca_ag_extra), fill = TRUE)

PVCA_TIS_SRC <- "Results/<tissue>/QPCA_values.csv"

pv("pvca_tissue_n", nrow(qpca_all_tis), PVCA_TIS_SRC)
pv("pvca_tissue_cond_gt_age_n",
   sum(qpca_all_tis$group > qpca_all_tis$age, na.rm = TRUE), PVCA_TIS_SRC,
   "tissues where condition explains a larger variance fraction than age group")

p("### Tissue-level PVCA — top 10 by spaceflight (condition) variance")
p("| Rank | Tissue | condition % | age % |")
p("|------|--------|-------------|-------|")
top_grp <- qpca_all_tis[order(qpca_all_tis$group, decreasing = TRUE), ]
pv("pvca_tissue_cond_top3_names",  top_grp$tissue[1:3],      PVCA_TIS_SRC)
pv("pvca_tissue_cond_top3_values", top_grp$group[1:3] * 100, PVCA_TIS_SRC,
   "percent of variance attributed to condition (spaceflight)")
for (i in seq_len(min(10, nrow(top_grp)))) {
  p(sprintf("| %2d | %-35s | %5.1f%% | %5.1f%% |",
            i, top_grp$tissue[i],
            top_grp$group[i] * 100, top_grp$age[i] * 100))
}

p("\n### Tissue-level PVCA — top 10 by age variance")
p("| Rank | Tissue | condition % | age % |")
p("|------|--------|-------------|-------|")
top_age <- qpca_all_tis[order(qpca_all_tis$age, decreasing = TRUE), ]
pv("pvca_tissue_age_top3_names",  top_age$tissue[1:3],    PVCA_TIS_SRC)
pv("pvca_tissue_age_top3_values", top_age$age[1:3] * 100, PVCA_TIS_SRC,
   "percent of variance attributed to age group")
for (i in seq_len(min(10, nrow(top_age)))) {
  p(sprintf("| %2d | %-35s | %5.1f%% | %5.1f%% |",
            i, top_age$tissue[i],
            top_age$group[i] * 100, top_age$age[i] * 100))
}

qpca_ct_f <- file.path(RESULTS, "QPCA_Celltype_Tissue.csv")
if (file.exists(qpca_ct_f)) {
  qpca_ct <- fread(qpca_ct_f, data.table = FALSE)
  n_ct_before <- nrow(qpca_ct)
  qpca_ct <- qpca_ct[qpca_ct$tissue %in% eligible_tissues_pvca, , drop = FALSE]
  n_ct_dropped <- n_ct_before - nrow(qpca_ct)
  n_total   <- nrow(qpca_ct)
  n_cond_gt <- sum(qpca_ct$group > qpca_ct$age, na.rm = TRUE)
  PVCA_CT_SRC <- "Results/QPCA_Celltype_Tissue.csv"
  pv("pvca_ct_design_complete_n", n_total,      PVCA_CT_SRC,
     "cell types whose tissue has all four condition x age design cells filled")
  pv("pvca_ct_all_n",             n_ct_before,  PVCA_CT_SRC)
  pv("pvca_ct_dropped_n",         n_ct_dropped, PVCA_CT_SRC,
     "dropped by the complete-design filter")
  pv("pvca_ct_cond_gt_age_n",     n_cond_gt,    PVCA_CT_SRC,
     "condition explains a larger variance fraction than age group")
  pv("pvca_ct_cond_gt_age_frac",  n_cond_gt / n_total, PVCA_CT_SRC)
  p(sprintf("\n**Cell types with a complete condition x age design: %d** (%d of %d dropped)",
            n_total, n_ct_dropped, n_ct_before))
  p(sprintf("**Spaceflight > age in: %d / %d (%d%%)**",
            n_cond_gt, n_total, round(100 * n_cond_gt / n_total)))

  p("\n### Cell-type PVCA — top 15 by spaceflight variance")
  p("| Rank | Celltype | Tissue | condition % | age % |")
  p("|------|----------|--------|-------------|-------|")
  top_ct <- qpca_ct[order(qpca_ct$group, decreasing = TRUE), ]
  pv("pvca_ct_cond_top3_celltypes", top_ct$celltype[1:3],      PVCA_CT_SRC)
  pv("pvca_ct_cond_top3_tissues",   top_ct$tissue[1:3],        PVCA_CT_SRC)
  pv("pvca_ct_cond_top3_values",    top_ct$group[1:3] * 100,   PVCA_CT_SRC)
  for (i in seq_len(min(15, nrow(top_ct)))) {
    p(sprintf("| %2d | %-38s | %-25s | %5.1f%% | %5.1f%% |",
              i, top_ct$celltype[i], top_ct$tissue[i],
              top_ct$group[i] * 100, top_ct$age[i] * 100))
  }
}

ph("SECTION 3 — SPY/SPO and AGE/AGS Correlations (Fig 1G)")

cat("Loading pseudobulk log fold-changes for correlation analysis...\n")
degs_uf    <- load_pseudobulk_logfc(Tissues_SP)
degs_uf_ag <- load_pseudobulk_logfc(tissues_with_complete_design(Tissues_AG))

if (nrow(degs_uf) > 0) {
  degs_SPY <- degs_uf[degs_uf$comparison == "HCvsLAR_4", ]
  degs_SPO <- degs_uf[degs_uf$comparison == "HCvsLAR_9", ]
  degs_AGE <- degs_uf_ag[degs_uf_ag$comparison == "group_4vsgroup_9_HC", ]
  degs_AGS <- degs_uf_ag[degs_uf_ag$comparison == "group_4vsgroup_9_LAR", ]

  cat("Computing SPY vs SPO correlations...\n")
  Corr_SP <- calculate_corr(degs_SPY, degs_SPO)

  cat("Computing AGE vs AGS correlations...\n")
  Corr_AG <- calculate_corr(degs_AGE, degs_AGS)

  p("_Correlations computed on descriptive pseudobulk log fold-changes",
    " (pseudobulk_logfc, >=1 animal per arm), matching plot_logfc_correlation_age_vs_space.R._")
  p("_Units of observation are genes within a cell type, not animals._\n")

  cat("Computing AGE vs AGS correlations from wilcox DEGs (for Fig 4C)...\n")
  degs_uf_ag_deg <- load_degs_unfiltered(tissues_with_complete_design(Tissues_AG))
  Corr_AG_deg <- calculate_corr(
    degs_uf_ag_deg[degs_uf_ag_deg$comparison == "group_4vsgroup_9_HC", ],
    degs_uf_ag_deg[degs_uf_ag_deg$comparison == "group_4vsgroup_9_LAR", ])

  if (!is.null(Corr_SP) && !is.null(Corr_AG)) {
    bad_SP <- is.na(Corr_SP$Value) | is.nan(Corr_SP$Value) | is.infinite(Corr_SP$Value)
    bad_AG <- is.na(Corr_AG$Value) | is.nan(Corr_AG$Value) | is.infinite(Corr_AG$Value)
    cat(sprintf("SP: %d total, %d bad (NA/NaN/Inf) → %d valid\n",
                nrow(Corr_SP), sum(bad_SP), sum(!bad_SP)))
    cat(sprintf("AG: %d total, %d bad (NA/NaN/Inf) → %d valid\n",
                nrow(Corr_AG), sum(bad_AG), sum(!bad_AG)))
    Corr_SP_clean <- Corr_SP[!bad_SP, ]
    Corr_AG_clean <- Corr_AG[!bad_AG, ]
    Corr_merged <- merge(Corr_SP_clean, Corr_AG_clean,
                         by = "Celltype", suffixes = c(".SP", ".AG"))
    n_ct_merged <- nrow(Corr_merged)
    write.csv(Corr_SP_clean, "Paper_Numbers/correlations_SP.csv", row.names = FALSE)
    write.csv(Corr_AG_clean, "Paper_Numbers/correlations_AG.csv", row.names = FALSE)
    write.csv(Corr_merged,   "Paper_Numbers/correlations_merged.csv", row.names = FALSE)
    n_sp_only   <- nrow(Corr_SP_clean) - n_ct_merged
    n_ag_only   <- nrow(Corr_AG_clean) - n_ct_merged
    p(sprintf("**Fig 1G — cell types in merged plot (present in BOTH SP and AG, valid): %d**",
              n_ct_merged))
    p(sprintf("  SP-only (not in AG): %d  |  AG-only (not in SP): %d",
              n_sp_only, n_ag_only))
    p(sprintf("  SPY/SPO sig. positive: %d  |  SPY/SPO sig. negative: %d  |  SPY/SPO sig. total: %d",
              sum(Corr_merged$p_val_adj.SP < 0.05 & Corr_merged$Value.SP > 0, na.rm = TRUE),
              sum(Corr_merged$p_val_adj.SP < 0.05 & Corr_merged$Value.SP < 0, na.rm = TRUE),
              sum(Corr_merged$p_val_adj.SP < 0.05, na.rm = TRUE)))
    p(sprintf("  AGE/AGS sig. positive: %d  |  AGE/AGS sig. negative: %d  |  AGE/AGS sig. total: %d",
              sum(Corr_merged$p_val_adj.AG < 0.05 & Corr_merged$Value.AG > 0, na.rm = TRUE),
              sum(Corr_merged$p_val_adj.AG < 0.05 & Corr_merged$Value.AG < 0, na.rm = TRUE),
              sum(Corr_merged$p_val_adj.AG < 0.05, na.rm = TRUE)))
  }

  if (!is.null(Corr_SP)) {
    n_ct_SP     <- nrow(Corr_SP[!is.na(Corr_SP$Value), ])
    sig_pos_SP  <- sum(Corr_SP$p_val_adj < 0.05 & Corr_SP$Value > 0, na.rm = TRUE)
    sig_neg_SP  <- sum(Corr_SP$p_val_adj < 0.05 & Corr_SP$Value < 0, na.rm = TRUE)
    sig_tot_SP  <- sum(Corr_SP$p_val_adj < 0.05, na.rm = TRUE)
    p(sprintf("**SPY vs SPO — cell types tested (non-NA): %d | sig. positive: %d | sig. negative: %d | sig. total: %d**",
              n_ct_SP, sig_pos_SP, sig_neg_SP, sig_tot_SP))
    p(sprintf("Median r = %.3f, SD = %.3f",
              median(Corr_SP$Value, na.rm = TRUE), sd(Corr_SP$Value, na.rm = TRUE)))

    CORR_SRC <- "Paper_Numbers/correlations_SP.csv (pseudobulk_logfc, plot_logfc_correlation_age_vs_space.R)"
    pv("corr_sp_n_tested",  n_ct_SP,    CORR_SRC,
       "cell type x tissue units with all four age-stratified contrasts defined")
    pv("corr_sp_sig_pos",   sig_pos_SP, CORR_SRC)
    pv("corr_sp_sig_neg",   sig_neg_SP, CORR_SRC)
    pv("corr_sp_median_r",  median(Corr_SP$Value, na.rm = TRUE), CORR_SRC,
       paste0("Pearson r between SPY and SPO fold-changes; genes within a ",
              "cell type are the unit, NOT animals"))
    pv("corr_sp_top4_labels", Corr_SP$Celltype[1:4],   CORR_SRC)
    pv("corr_sp_top4_r",      Corr_SP$Value[1:4],      CORR_SRC)
    pv("corr_sp_top4_padj",   Corr_SP$p_val_adj[1:4],  CORR_SRC)

    p("\n### SPY vs SPO — top 25 by correlation")
    p("| Rank | Celltype+Tissue | Corr | adj-p |")
    p("|------|-----------------|------|-------|")
    for (i in seq_len(min(25, nrow(Corr_SP)))) {
      p(sprintf("| %2d | %-52s | %.2f | %s |",
                i, Corr_SP$Celltype[i], Corr_SP$Value[i],
                if (Corr_SP$p_val_adj[i] < 5e-324) "< 5e-324"
                else sprintf("%.2e", Corr_SP$p_val_adj[i])))
    }

    ct_info2    <- unique(ct_info[, c("CellOntology_Name","Overview2")])
    top20_SP    <- Corr_SP[seq_len(min(20, nrow(Corr_SP))), ]
    top20_SP$ct <- sapply(strsplit(top20_SP$Celltype, " (?=[^ ]+$)", perl = TRUE), `[`, 1)
    top20_SP$Overview2 <- ct_info2$Overview2[match(top20_SP$ct, ct_info2$CellOntology_Name)]
    ov2_top20 <- table(top20_SP$Overview2)
    p("\n**Overview2 breakdown of top-20 SPY/SPO correlated cell types:**")
    for (nm in names(sort(ov2_top20, decreasing = TRUE))) {
      p(sprintf("  %s: %d", nm, ov2_top20[nm]))
    }

    pv("corr_sp_top20_ov2_names",  names(ov2_top20),         CORR_SRC)
    pv("corr_sp_top20_ov2_counts", as.integer(ov2_top20),    CORR_SRC)

    tis_top20 <- table(top20_SP$Tissue)
    pv("corr_sp_top20_tissue_names",  names(tis_top20),      CORR_SRC)
    pv("corr_sp_top20_tissue_counts", as.integer(tis_top20), CORR_SRC)
    p("\n**Tissues in top-20 SPY/SPO:**")
    for (nm in names(sort(tis_top20, decreasing = TRUE))) {
      p(sprintf("  %s: %d", nm, tis_top20[nm]))
    }
  }

  if (!is.null(Corr_AG)) {
    n_ct_AG    <- nrow(Corr_AG[!is.na(Corr_AG$Value), ])
    sig_pos_AG <- sum(Corr_AG$p_val_adj < 0.05 & Corr_AG$Value > 0, na.rm = TRUE)
    sig_neg_AG <- sum(Corr_AG$p_val_adj < 0.05 & Corr_AG$Value < 0, na.rm = TRUE)
    sig_tot_AG <- sum(Corr_AG$p_val_adj < 0.05, na.rm = TRUE)
    p(sprintf("\n**AGE vs AGS — cell types tested (non-NA): %d | sig. positive: %d | sig. negative: %d | sig. total: %d**",
              n_ct_AG, sig_pos_AG, sig_neg_AG, sig_tot_AG))
    p(sprintf("Median r = %.3f, SD = %.3f",
              median(Corr_AG$Value, na.rm = TRUE), sd(Corr_AG$Value, na.rm = TRUE)))
    CORR_AG_SRC <- "Paper_Numbers/correlations_AG.csv (pseudobulk_logfc, plot_logfc_correlation_age_vs_space.R)"
    pv("corr_ag_n_tested", n_ct_AG,    CORR_AG_SRC)
    pv("corr_ag_sig_total", sig_tot_AG, CORR_AG_SRC)
    pv("corr_ag_sig_pos",  sig_pos_AG, CORR_AG_SRC)
    pv("corr_ag_sig_neg",  sig_neg_AG, CORR_AG_SRC)
    .ag_ord <- Corr_AG[order(Corr_AG$Value, decreasing = TRUE), ]
    .ag_ord <- .ag_ord[!is.na(.ag_ord$Value), ]
    pv("corr_ag_top3_labels", .ag_ord$Celltype[1:3],  CORR_AG_SRC)
    pv("corr_ag_top3_r",      .ag_ord$Value[1:3],     CORR_AG_SRC)
    pv("corr_ag_top3_padj",   .ag_ord$p_val_adj[1:3], CORR_AG_SRC)
    .k <- nrow(.ag_ord)
    pv("corr_ag_bot2_labels", rev(.ag_ord$Celltype[(.k-1):.k]),  CORR_AG_SRC)
    pv("corr_ag_bot2_r",      rev(.ag_ord$Value[(.k-1):.k]),     CORR_AG_SRC)
    pv("corr_ag_bot2_padj",   rev(.ag_ord$p_val_adj[(.k-1):.k]), CORR_AG_SRC)
    sig_AG <- Corr_AG[!is.na(Corr_AG$p_val_adj) & Corr_AG$p_val_adj < 0.05, ]
    if (nrow(sig_AG) > 0) {
      p(sprintf("Among the significant cell types |r| ranges %.3f to %.3f (median %.3f); median genes tested: %.0f significant vs %.0f non-significant",
                min(abs(sig_AG$Value)), max(abs(sig_AG$Value)), median(abs(sig_AG$Value)),
                median(sig_AG$n_genes),
                median(Corr_AG$n_genes[is.na(Corr_AG$p_val_adj) | Corr_AG$p_val_adj >= 0.05])))
    }

    p("\n### AGE vs AGS — top 15 by correlation")
    p("| Rank | Celltype+Tissue | Corr | adj-p |")
    p("|------|-----------------|------|-------|")
    for (i in seq_len(min(15, nrow(Corr_AG)))) {
      p(sprintf("| %2d | %-52s | %.2f | %s |",
                i, Corr_AG$Celltype[i], Corr_AG$Value[i],
                if (Corr_AG$p_val_adj[i] < 5e-324) "< 5e-324"
                else sprintf("%.2e", Corr_AG$p_val_adj[i])))
    }

    p("\n### AGE vs AGS — bottom 10 (most negative correlation)")
    bot_AG <- Corr_AG[order(Corr_AG$Value), ][seq_len(min(10, nrow(Corr_AG))), ]
    p("| Rank | Celltype+Tissue | Corr | adj-p |")
    p("|------|-----------------|------|-------|")
    for (i in seq_len(nrow(bot_AG))) {
      p(sprintf("| %2d | %-52s | %.2f | %s |",
                i, bot_AG$Celltype[i], bot_AG$Value[i],
                sprintf("%.2e", bot_AG$p_val_adj[i])))
    }
  }

  if (!is.null(Corr_SP) && !is.null(Corr_AG)) {
    merged <- merge(Corr_SP[, c("Celltype","Value","p_val_adj")],
                    Corr_AG[, c("Celltype","Value","p_val_adj")],
                    by = "Celltype", suffixes = c("_SP","_AG"))
    sig_both <- merged[merged$p_val_adj_SP < 0.05 & merged$p_val_adj_AG < 0.05 &
                       merged$Value_SP > 0        & merged$Value_AG > 0, ]
    p(sprintf("\n**Cell types sig. positive in BOTH SP and AG: %d**", nrow(sig_both)))
    if (nrow(sig_both) > 0) {
      sig_both <- sig_both[order(sig_both$Value_AG, decreasing = TRUE), ]
      p("| Celltype | r_SP | r_AG |")
      p("|----------|------|------|")
      for (i in seq_len(min(15, nrow(sig_both)))) {
        p(sprintf("| %-50s | %.2f | %.2f |",
                  sig_both$Celltype[i], sig_both$Value_SP[i], sig_both$Value_AG[i]))
      }
    }
  }
} else {
  p("**WARNING: No unfiltered wilcox DEG files found for Tissues_SP.**")
}

ph(sprintf("SECTION 4A — DEG Counts by Tissue, pooled contrast (Fig 2A, PRIMARY — %s)",
           DEG_METHOD))

COMP_POOLED <- "HCvsLAR_"
COMP_SPY    <- "HCvsLAR_4"
COMP_SPO    <- "HCvsLAR_9"

cat(sprintf("Loading filtered %s DEGs (pooled contrast)...\n", DEG_METHOD))
degs_pb <- load_degs_filtered(Tissues_SP, method = DEG_METHOD)

p(sprintf(paste0("_Donor-level pseudobulk %s, flight versus ground pooled across age with age ",
                 "as a blocking factor (|log2FC| > 0.5, adj. p < 0.05). Counts are gene x ",
                 "cell-type calls, the unit used in Fig. 2A and Table 1._\n"), DEG_METHOD))

if (nrow(degs_pb) == 0) {
  p(sprintf("**WARNING: no filtered %s DEG tables found for Tissues_SP.**", DEG_METHOD))
} else {
  pooled <- degs_pb[degs_pb$comparison == COMP_POOLED, ]

  if (nrow(pooled) == 0) {
    p(sprintf(paste0("**WARNING: %s tables contain no rows for the pooled contrast ",
                     "(comparison == \"%s\"). Present: %s.**"),
              DEG_METHOD, COMP_POOLED,
              paste(sort(unique(degs_pb$comparison)), collapse = ", ")))
  } else {
    n_calls <- vapply(Tissues_SP, function(t) sum(pooled$Tissue == t), integer(1))
    n_cts   <- vapply(Tissues_SP, function(t)
                        length(unique(pooled$celltype[pooled$Tissue == t])), integer(1))
    n_genes <- vapply(Tissues_SP, function(t)
                        length(unique(pooled$gene[pooled$Tissue == t])), integer(1))
    pooled_sum <- data.frame(Tissue = Tissues_SP, calls = n_calls,
                             celltypes = n_cts, genes = n_genes,
                             stringsAsFactors = FALSE)
    pooled_sum <- pooled_sum[order(pooled_sum$calls, decreasing = TRUE), ]

    p("### Pooled spaceflight DEGs per tissue")
    p("| Tissue | gene x cell-type calls | cell types with >=1 DEG | unique genes |")
    p("|--------|------------------------|-------------------------|--------------|")
    for (i in seq_len(nrow(pooled_sum))) {
      p(sprintf("| %-35s | %10d | %6d | %8d |",
                pooled_sum$Tissue[i], pooled_sum$calls[i],
                pooled_sum$celltypes[i], pooled_sum$genes[i]))
    }
    p(sprintf("\n**Total pooled calls: %d across %d tissues | cell types with >=1 DEG: %d | unique genes: %d**",
              sum(pooled_sum$calls), sum(pooled_sum$calls > 0),
              sum(pooled_sum$celltypes), length(unique(pooled$gene))))
    p("_Cross-check against the `Pooled DEG calls` and `Cell types with >= 1 DEG` columns of Table 1._")

    DEG_SRC <- sprintf("Results/*/DEGs/de_%s_for_CellOntology_Name_FCandP_filtered.csv",
                       DEG_METHOD)
    pv("deg_pooled_total_calls",   sum(pooled_sum$calls),        DEG_SRC,
       "gene x cell-type calls, pooled flight-vs-ground with age blocked")
    pv("deg_pooled_unique_genes",  length(unique(pooled$gene)),  DEG_SRC)
    pv("deg_pooled_celltypes_with_deg", sum(pooled_sum$celltypes), DEG_SRC)
    pv("deg_pooled_top5_tissues", pooled_sum$Tissue[1:5], DEG_SRC)
    pv("deg_pooled_top5_calls",   pooled_sum$calls[1:5],  DEG_SRC)

    pooled_ct <- pooled %>%
      group_by(celltype, Tissue) %>%
      summarise(n = n(), .groups = "drop") %>%
      arrange(desc(n)) %>%
      as.data.frame()
    pv("deg_pooled_top10_celltypes", pooled_ct$celltype[1:10], DEG_SRC)
    pv("deg_pooled_top10_tissues",   pooled_ct$Tissue[1:10],   DEG_SRC)
    pv("deg_pooled_top10_calls",     pooled_ct$n[1:10],        DEG_SRC)

    p("\n### Top 15 cell-type/tissue combinations, pooled contrast")
    p("| Rank | Celltype | Tissue | DEGs |")
    p("|------|----------|--------|------|")
    for (i in seq_len(min(15, nrow(pooled_ct)))) {
      p(sprintf("| %2d | %-35s | %-25s | %d |",
                i, pooled_ct$celltype[i], pooled_ct$Tissue[i], pooled_ct$n[i]))
    }

    rank_in <- function(tbl, celltype, tissue) {
      hit <- which(tbl$celltype == celltype & tbl$Tissue == tissue)
      if (length(hit) == 0) return(NA_integer_)
      hit[1]
    }
    strata <- list(SPY = COMP_SPY, SPO = COMP_SPO)
    strat_ct <- lapply(strata, function(cmp) {
      degs_pb[degs_pb$comparison == cmp, ] %>%
        group_by(celltype, Tissue) %>%
        summarise(n = n(), .groups = "drop") %>%
        arrange(desc(n)) %>%
        as.data.frame()
    })
    for (lab in names(strata)) {
      this <- strat_ct[[lab]]
      other_lab <- setdiff(names(strata), lab)
      other <- strat_ct[[other_lab]]
      p(sprintf("\n### Top 10 cell types in %s (%s), with their rank in %s",
                lab, strata[[lab]], other_lab))
      p(sprintf("| Rank | Celltype | Tissue | DEGs | rank in %s | DEGs in %s |",
                other_lab, other_lab))
      p("|------|----------|--------|------|------------|------------|")
      for (i in seq_len(min(10, nrow(this)))) {
        r_other <- rank_in(other, this$celltype[i], this$Tissue[i])
        n_other <- if (is.na(r_other)) 0L else other$n[r_other]
        p(sprintf("| %2d | %-35s | %-25s | %6d | %10s | %6d |",
                  i, this$celltype[i], this$Tissue[i], this$n[i],
                  ifelse(is.na(r_other), "not called", as.character(r_other)),
                  n_other))
      }
    }

    age_pb <- degs_pb[degs_pb$comparison %in%
                        c("group_4vsgroup_9_HC", "group_4vsgroup_9_LAR"), ]
    n_age_hc  <- sum(age_pb$comparison == "group_4vsgroup_9_HC")
    n_age_lar <- sum(age_pb$comparison == "group_4vsgroup_9_LAR")
    p(sprintf("\n**Age contrasts under %s: AGE (HC 3vs8) = %d calls, AGS (LAR 3vs8) = %d calls, total %d, in %d cell types.**",
              DEG_METHOD, n_age_hc, n_age_lar, n_age_hc + n_age_lar,
              length(unique(paste(age_pb$celltype, age_pb$Tissue)))))
    p(sprintf("_Against %d calls for the pooled contrast. Quoted in the response letter, major comment 1._",
              sum(pooled_sum$calls)))
  }
}

ph("SECTION 4B — DEG Counts by Tissue — cell-level Wilcoxon, age-stratified (SECONDARY, not Fig 2A)")

cat("Loading filtered wilcox DEGs...\n")
degs_f    <- load_degs_filtered(Tissues_SP)
degs_f_ag <- load_degs_filtered(tissues_with_complete_design(Tissues_AG))

if (nrow(degs_f) > 0) {
  sp_degs <- degs_f[degs_f$comparison %in% c("HCvsLAR_4","HCvsLAR_9"), ]
  sp_sum  <- sp_degs %>%
    group_by(Tissue, comparison) %>%
    summarise(n = n(), .groups = "drop") %>%
    pivot_wider(names_from = comparison, values_from = n, values_fill = 0L) %>%
    as.data.frame()
  for (col in c("HCvsLAR_4","HCvsLAR_9")) {
    if (!col %in% colnames(sp_sum)) sp_sum[[col]] <- 0L
  }
  sp_sum$total <- sp_sum$HCvsLAR_4 + sp_sum$HCvsLAR_9
  sp_sum <- sp_sum[order(sp_sum$total, decreasing = TRUE), ]

  sp_ct_n <- sp_degs %>%
    group_by(Tissue, celltype, comparison) %>%
    summarise(n = n(), .groups = "drop")
  p(sprintf("**Median DEGs per cell-type/tissue/comparison (SPY+SPO): %.1f  SD=%.1f**",
            median(sp_ct_n$n), sd(sp_ct_n$n)))

  p("\n### Spaceflight DEGs per tissue — cell-level Wilcoxon (secondary)")
  p("| Tissue | SPY (HCvsLAR_4) | SPO (HCvsLAR_9) | Total |")
  p("|--------|-----------------|-----------------|-------|")
  for (i in seq_len(nrow(sp_sum))) {
    p(sprintf("| %-35s | %8d | %8d | %8d |",
              sp_sum$Tissue[i], sp_sum$HCvsLAR_4[i], sp_sum$HCvsLAR_9[i], sp_sum$total[i]))
  }

  sp_top_ct <- sp_degs %>%
    group_by(celltype, Tissue, comparison) %>%
    summarise(n = n(), .groups = "drop") %>%
    group_by(celltype, Tissue) %>%
    summarise(total = sum(n), .groups = "drop") %>%
    arrange(desc(total))
  p("\n### Top 15 cell-type/tissue combinations by total SP DEGs")
  p("| Rank | Celltype | Tissue | total DEGs |")
  p("|------|----------|--------|------------|")
  for (i in seq_len(min(15, nrow(sp_top_ct)))) {
    p(sprintf("| %2d | %-35s | %-25s | %d |",
              i, sp_top_ct$celltype[i], sp_top_ct$Tissue[i], sp_top_ct$total[i]))
  }
}

ph("SECTION 5 — DEG Counts by Tissue — Age comparisons (Fig 4A)")

if (nrow(degs_f_ag) > 0) {
  ag_degs <- degs_f_ag[degs_f_ag$comparison %in%
                         c("group_4vsgroup_9_HC","group_4vsgroup_9_LAR"), ]
  ag_sum  <- ag_degs %>%
    group_by(Tissue, comparison) %>%
    summarise(n = n(), .groups = "drop") %>%
    pivot_wider(names_from = comparison, values_from = n, values_fill = 0L) %>%
    as.data.frame()
  for (col in c("group_4vsgroup_9_HC","group_4vsgroup_9_LAR")) {
    if (!col %in% colnames(ag_sum)) ag_sum[[col]] <- 0L
  }
  ag_sum$total <- ag_sum$group_4vsgroup_9_HC + ag_sum$group_4vsgroup_9_LAR
  ag_sum <- ag_sum[order(ag_sum$total, decreasing = TRUE), ]

  ag_ct_n <- ag_degs %>%
    group_by(Tissue, celltype, comparison) %>%
    summarise(n = n(), .groups = "drop")
  p(sprintf("**Median DEGs per cell-type/tissue/comparison (AGE+AGS): %.1f  SD=%.1f**",
            median(ag_ct_n$n), sd(ag_ct_n$n)))

  p("\n### Age DEGs per tissue")
  p("| Tissue | AGE (HC 4vs9) | AGS (LAR 4vs9) | Total |")
  p("|--------|---------------|----------------|-------|")
  for (i in seq_len(nrow(ag_sum))) {
    p(sprintf("| %-35s | %8d | %8d | %8d |",
              ag_sum$Tissue[i],
              ag_sum$group_4vsgroup_9_HC[i],
              ag_sum$group_4vsgroup_9_LAR[i],
              ag_sum$total[i]))
  }

  ags_top <- ag_degs[ag_degs$comparison == "group_4vsgroup_9_LAR", ] %>%
    group_by(celltype, Tissue) %>%
    summarise(n = n(), .groups = "drop") %>%
    arrange(desc(n))
  p("\n### Top 10 cell-type/tissue combos in AGS")
  p("| Rank | Celltype | Tissue | DEGs |")
  p("|------|----------|--------|------|")
  for (i in seq_len(min(10, nrow(ags_top)))) {
    p(sprintf("| %2d | %-35s | %-25s | %d |",
              i, ags_top$celltype[i], ags_top$Tissue[i], ags_top$n[i]))
  }
}

ph("SECTION 6 — Systemic Genes (≥40 cell types; Fig 2C/2D)")

THRESH_SYSTEMIC <- 40
THRESH_RIBOS    <- 15

if (nrow(degs_f) > 0) {
  for (cmp in c("HCvsLAR_4","HCvsLAR_9")) {
    label <- if (cmp == "HCvsLAR_4") "SPY" else "SPO"
    sub   <- degs_f[degs_f$comparison == cmp, ]
    freq  <- sub %>%
      group_by(gene) %>%
      summarise(n_ct  = n(),
                n_tis = n_distinct(Tissue),
                .groups = "drop") %>%
      arrange(desc(n_ct))

    n_syst <- sum(freq$n_ct >= THRESH_SYSTEMIC)
    n_ribo <- sum(freq$n_ct >= THRESH_RIBOS & grepl("^Rp",  freq$gene))
    n_mt   <- sum(freq$n_ct >= THRESH_RIBOS & grepl("^mt-", freq$gene))
    n_oth  <- sum(freq$n_ct >= THRESH_RIBOS & !grepl("^Rp|^mt-", freq$gene))
    p(sprintf("\n**%s — genes in ≥%d cell types: %d**", label, THRESH_SYSTEMIC, n_syst))
    p(sprintf("  Ribosomal (Rp*) in ≥%d ct: %d", THRESH_RIBOS, n_ribo))
    p(sprintf("  Mitochondrial (mt-*) in ≥%d ct: %d", THRESH_RIBOS, n_mt))
    p(sprintf("  Other non-ribosomal in ≥%d ct: %d", THRESH_RIBOS, n_oth))
    p(sprintf("  Total in ≥%d ct: %d", THRESH_RIBOS, n_ribo + n_mt + n_oth))

    top_syst <- freq[freq$n_ct >= THRESH_SYSTEMIC, ]
    if (nrow(top_syst) > 0) {
      p(sprintf("\n  Genes in ≥%d cell types (%s):", THRESH_SYSTEMIC, label))
      p("  | Gene | n_cell_types | n_tissues |")
      p("  |------|-------------|-----------|")
      for (i in seq_len(nrow(top_syst))) {
        p(sprintf("  | %-15s | %d | %d |",
                  top_syst$gene[i], top_syst$n_ct[i], top_syst$n_tis[i]))
      }
    }
  }
}

ph("SECTION 7 — Spaceflight Gene Specificity (Space_Overlap, Fig 3)")

so_f <- "Analysis/Space_Overlap.csv"
if (file.exists(so_f)) {
  so <- fread(so_f, data.table = FALSE)
  p(sprintf("**Space_Overlap.csv — total rows: %d, unique genes: %d**",
            nrow(so), length(unique(so$gene))))
  p(sprintf("  Tissues covered: %s", paste(sort(unique(so$Tissue)), collapse = ", ")))
  p(sprintf("  Method: limma-voom (comparison column: %s)",
            paste(unique(so$comparison), collapse = ",")))
}

SPEC_SRC <- "Analysis/{Celltype,Cellcluster,Tissue}_Specific_Space.csv"

ct_sp_f <- "Analysis/Celltype_Specific_Space.csv"
if (file.exists(ct_sp_f)) {
  ct_sp <- fread(ct_sp_f, data.table = FALSE)
  pv("spec_celltype_genes", length(unique(ct_sp$gene)), SPEC_SRC,
     "DE in exactly one cell type x tissue across the dataset")
  p(sprintf("\n**Celltype_Specific_Space (limma-voom): unique genes: %d**",
            length(unique(ct_sp$gene))))

  ct_by_pop <- ct_sp %>%
    group_by(celltype, Tissue) %>%
    summarise(n = n_distinct(gene), .groups = "drop") %>%
    arrange(desc(n)) %>%
    as.data.frame()
  pv("spec_ct_pop_celltypes", ct_by_pop$celltype, SPEC_SRC)
  pv("spec_ct_pop_tissues",   ct_by_pop$Tissue,   SPEC_SRC)
  pv("spec_ct_pop_counts",    ct_by_pop$n,        SPEC_SRC)

  .pop_genes <- function(cell, tissue, key) {
    rows <- ct_sp[ct_sp$celltype == cell & ct_sp$Tissue == tissue, ]
    if (nrow(rows) == 0) return(invisible(NULL))
    pv(paste0("spec_ct_", key, "_genes"), sort(unique(rows$gene)), SPEC_SRC)
    pv(paste0("spec_ct_", key, "_n"),     length(unique(rows$gene)), SPEC_SRC)
    pv(paste0("spec_ct_", key, "_up"),
       length(unique(rows$gene[grepl("up", rows$category, ignore.case = TRUE)])),
       SPEC_SRC)
  }
  .pop_genes("cardiac muscle cell", "Heart_Atria",            "atria_cardiac")
  .pop_genes("fast muscle cell",    "Limb_Muscle",            "limb_fastmuscle")
  .pop_genes("granule cell",        "Non-myeloid_Cerebellum", "cerebellar_granule")
}

cc_sp_f <- "Analysis/Cellcluster_Specific_Space.csv"
if (file.exists(cc_sp_f)) {
  cc_sp <- fread(cc_sp_f, data.table = FALSE)
  cc_sp <- cc_sp[!is.na(cc_sp$celltype_overview2), ]
  p(sprintf("\n**Cellcluster_Specific_Space (limma-voom): unique genes: %d**",
            length(unique(cc_sp$gene))))
  cc_by_cl <- cc_sp %>%
    group_by(celltype_overview2) %>%
    summarise(n = n_distinct(gene), .groups = "drop") %>%
    arrange(desc(n))
  pv("spec_cluster_genes", length(unique(cc_sp$gene)), SPEC_SRC)
  pv("spec_cluster_names",  cc_by_cl$celltype_overview2, SPEC_SRC)
  pv("spec_cluster_counts", cc_by_cl$n,                  SPEC_SRC)

  .ecm_terms <- c("extracellular matrix", "external encapsulating structure",
                  "collagen-containing extracellular matrix", "collagen trimer")
  .ecm_genes <- function(path) {
    if (!file.exists(path)) return(character(0))
    d <- fread(path, data.table = FALSE)
    if (!nrow(d)) return(character(0))
    d <- d[d$tissue == "Stem/Progenitor cell" & d$Description %in% .ecm_terms, ]
    unique(unlist(strsplit(paste(d$geneID, collapse = "/"), "/", fixed = TRUE)))
  }
  .ecm_up   <- .ecm_genes("Analysis/ORA_cellCluster_up_Space.csv")
  .ecm_down <- .ecm_genes("Analysis/ORA_cellCluster_down_Space.csv")
  .ecm_both <- sort(intersect(.ecm_up, .ecm_down))
  pv("spec_ecm_bidir_genes", .ecm_both,
     "Analysis/ORA_cellCluster_{up,down}_Space.csv",
     paste0("stem/progenitor ECM-term genes enriched in both directions. ",
            "Check with Scripts/check_ora_consistency.py: a stale ORA table ",
            "inflates this set"))
  pv("spec_ecm_bidir_n", length(.ecm_both),
     "Analysis/ORA_cellCluster_{up,down}_Space.csv")

  .per_cluster_top <- function(cluster, key) {
    sub <- cc_sp[cc_sp$celltype_overview2 == cluster, ]
    if (!nrow(sub)) return(invisible(NULL))
    tab <- sort(table(sub$gene), decreasing = TRUE)
    top <- names(tab)[tab == max(tab)]
    pv(paste0("spec_cluster_", key, "_top_genes"), sort(top), SPEC_SRC)
    pv(paste0("spec_cluster_", key, "_top_n"),     as.integer(max(tab)), SPEC_SRC,
       "number of cell types these genes are called in")
  }
  .per_cluster_top("Endothelial cell",     "endo")
  .per_cluster_top("Stem/Progenitor cell", "stem")

  p("| Cell-type cluster | n_genes |")
  p("|------------------|---------|")
  for (i in seq_len(nrow(cc_by_cl))) {
    p(sprintf("| %-30s | %d |", cc_by_cl$celltype_overview2[i], cc_by_cl$n[i]))
  }
}

ts_sp_f <- "Analysis/Tissue_Specific_Space.csv"
if (file.exists(ts_sp_f)) {
  ts_sp <- fread(ts_sp_f, data.table = FALSE)
  p(sprintf("\n**Tissue_Specific_Space (limma-voom): unique genes: %d**",
            length(unique(ts_sp$gene))))
  ts_by_tis <- ts_sp %>%
    group_by(Tissue) %>%
    summarise(n = n_distinct(gene), .groups = "drop") %>%
    arrange(desc(n))
  pv("spec_tissue_genes",  length(unique(ts_sp$gene)), SPEC_SRC)
  pv("spec_tissue_names",  ts_by_tis$Tissue,           SPEC_SRC)
  pv("spec_tissue_counts", ts_by_tis$n,                SPEC_SRC)

  .coh <- ts_sp %>%
    group_by(gene, Tissue) %>%
    summarise(n_dir = n_distinct(category), .groups = "drop")
  pv("spec_tissue_coherent_n", sum(.coh$n_dir == 1), SPEC_SRC,
     "tissue-specific genes with a single direction across all cell types of their tissue")
  pv("spec_tissue_coherent_frac", mean(.coh$n_dir == 1), SPEC_SRC)

  p("| Tissue | n_genes |")
  p("|--------|---------|")
  for (i in seq_len(nrow(ts_by_tis))) {
    p(sprintf("| %-35s | %d |", ts_by_tis$Tissue[i], ts_by_tis$n[i]))
  }
}

if (exists("ct_sp") && exists("cc_sp") && exists("ts_sp") && exists("so")) {
  .g_ct <- unique(ct_sp$gene); .g_cc <- unique(cc_sp$gene); .g_ts <- unique(ts_sp$gene)
  .union <- union(union(.g_ct, .g_cc), .g_ts)
  pv("spec_cluster_tissue_overlap", length(intersect(.g_cc, .g_ts)), SPEC_SRC)
  pv("spec_any_specific_genes",     length(.union),                  SPEC_SRC)
  pv("spec_nonspecific_genes",
     length(setdiff(unique(so$gene), .union)), SPEC_SRC,
     "pooled DEGs in none of the three specific classes")
  p(sprintf("\n**Cross-class overlap: cluster & tissue = %d | any specific = %d | non-specific = %d**",
            length(intersect(.g_cc, .g_ts)), length(.union),
            length(setdiff(unique(so$gene), .union))))
}

p("\n### Spaceflight gene specificity — wilcox DEGs (broader tissue set)")
if (nrow(degs_f) > 0) {
  sp_filt <- degs_f[degs_f$comparison %in% c("HCvsLAR_4","HCvsLAR_9"), ]

  sp4 <- sp_filt[sp_filt$comparison == "HCvsLAR_4",
                 c("gene","Tissue","celltype","category","ID")]
  sp9 <- sp_filt[sp_filt$comparison == "HCvsLAR_9",
                 c("gene","Tissue","celltype","category","ID")]
  overlap_wil <- merge(sp4, sp9, by = c("gene","Tissue","celltype","category"))
  p(sprintf("Wilcox overlap (same direction SPY+SPO): %d rows, %d unique genes",
            nrow(overlap_wil), length(unique(overlap_wil$gene))))

  freq_wil  <- as.data.frame(table(overlap_wil$gene))
  ct_wil    <- overlap_wil[overlap_wil$gene %in% freq_wil$Var1[freq_wil$Freq == 1], ]
  p(sprintf("  → Celltype-specific genes: %d", length(unique(ct_wil$gene))))

  ov_multi  <- overlap_wil[overlap_wil$gene %in% freq_wil$Var1[freq_wil$Freq > 1], ]
  tis_freq  <- as.data.frame(table(sapply(
    split(ov_multi$Tissue, ov_multi$gene), function(x) length(unique(x)))))
  n_tis_spec <- sum(overlap_wil$gene %in%
    names(which(sapply(split(ov_multi$Tissue, ov_multi$gene),
                       function(x) length(unique(x))) == 1)))
  ts_wil <- ov_multi[sapply(split(ov_multi$Tissue, ov_multi$gene),
                             function(x) length(unique(x)))[ov_multi$gene] == 1, ]
  p(sprintf("  → Tissue-specific genes: %d", length(unique(ts_wil$gene))))
  ts_wil_tis <- ts_wil %>%
    group_by(Tissue) %>%
    summarise(n = n_distinct(gene), .groups = "drop") %>%
    arrange(desc(n))
  p("  | Tissue | n_genes |")
  p("  |--------|---------|")
  for (i in seq_len(nrow(ts_wil_tis))) {
    p(sprintf("  | %-35s | %d |", ts_wil_tis$Tissue[i], ts_wil_tis$n[i]))
  }
}

ph("SECTION 8 — AGS-Specific Genes (Age_Specific.csv; Fig 4H/4I)")

as_f  <- "Analysis/Age_Specific.csv"
ts_af <- "Analysis/Tissue_Specific_Age.csv"
cc_af <- "Analysis/Cellcluster_Specific_Age.csv"
ct_af <- "Analysis/Celltype_Specific_Age.csv"

if (file.exists(as_f)) {
  as_dat <- fread(as_f, data.table = FALSE)
  n_genes_ags <- length(unique(as_dat$gene))
  n_tis_ags   <- length(unique(as_dat$Tissue))
  n_ct_ags    <- length(unique(as_dat$celltype))
  p(sprintf("**Age_Specific.csv — %d unique genes, %d tissues, %d cell types**",
            n_genes_ags, n_tis_ags, n_ct_ags))
}

has_rows <- function(d, cols) {
  !is.null(d) && nrow(d) > 0 && all(cols %in% names(d))
}

if (file.exists(ts_af)) {
  ts_age <- fread(ts_af, data.table = FALSE)
  p(sprintf("\n**Tissue_Specific_Age.csv — unique genes: %d**",
            if (has_rows(ts_age, "gene")) length(unique(ts_age$gene)) else 0L))
  if (!has_rows(ts_age, c("gene", "Tissue"))) {
    p("\n_No tissue-specific age genes._")
  } else {
    ts_age_tis <- ts_age %>%
      group_by(Tissue) %>%
      summarise(n = n_distinct(gene), .groups = "drop") %>%
      arrange(desc(n))
    p("| Tissue | n_genes |")
    p("|--------|---------|")
    for (i in seq_len(nrow(ts_age_tis))) {
      p(sprintf("| %-35s | %d |", ts_age_tis$Tissue[i], ts_age_tis$n[i]))
    }
  }
}

if (file.exists(cc_af)) {
  cc_age <- fread(cc_af, data.table = FALSE)
  if (has_rows(cc_age, "celltype_overview2")) {
    cc_age <- cc_age[!is.na(cc_age$celltype_overview2), ]
  }
  p(sprintf("\n**Cellcluster_Specific_Age.csv — unique genes: %d**",
            if (has_rows(cc_age, "gene")) length(unique(cc_age$gene)) else 0L))
  if (!has_rows(cc_age, c("gene", "celltype_overview2"))) {
    p("\n_No cell-cluster-specific age genes._")
  } else {
    cc_age_cl <- cc_age %>%
      group_by(celltype_overview2) %>%
      summarise(n = n_distinct(gene), .groups = "drop") %>%
      arrange(desc(n))
    p("| Cell-type cluster | n_genes |")
    p("|------------------|---------|")
    for (i in seq_len(nrow(cc_age_cl))) {
      p(sprintf("| %-30s | %d |", cc_age_cl$celltype_overview2[i], cc_age_cl$n[i]))
    }
  }
}

if (file.exists(ct_af)) {
  ct_age <- fread(ct_af, data.table = FALSE)
  p(sprintf("\n**Celltype_Specific_Age.csv — unique genes: %d**",
            if (has_rows(ct_age, "gene")) length(unique(ct_age$gene)) else 0L))
}

ph("SECTION 9 — Correlation: DEG count vs. cell count per tissue")

if (nrow(degs_f) > 0 && exists("sample_df") && nrow(sample_df) > 0) {
  sp_degs_per_tis <- degs_f[degs_f$comparison %in% c("HCvsLAR_4","HCvsLAR_9"), ] %>%
    group_by(Tissue) %>%
    summarise(n_degs = n(), .groups = "drop")

  med_cells_per_tis <- sample_df %>%
    group_by(Tissue) %>%
    summarise(med_cells = median(n_cells), .groups = "drop")

  both_tis <- merge(sp_degs_per_tis, med_cells_per_tis, by = "Tissue")
  if (nrow(both_tis) >= 3) {
    cr_rank <- cor_test_safe(both_tis$n_degs, both_tis$med_cells, method = COR_METHOD)
    if (!is.null(cr_rank)) {
      p(sprintf("**%s, DEG count vs. median cells per tissue:**", cor_label_text()))
      p(sprintf("  %s = %.3f, p = %.3e  (n = %d tissues)",
                cor_symbol_text(), cr_rank$estimate, cr_rank$p.value, nrow(both_tis)))
    }
    cr_raw <- cor.test(both_tis$n_degs, both_tis$med_cells, method = "pearson")
    p(sprintf("  Pearson r (raw scale, as previously published) = %.3f, p = %.3e",
              cr_raw$estimate, cr_raw$p.value))
    keep <- both_tis$n_degs > 0 & both_tis$med_cells > 0
    if (sum(keep) >= 3) {
      cr_log <- cor.test(log10(both_tis$n_degs[keep]), log10(both_tis$med_cells[keep]),
                         method = "pearson")
      p(sprintf("  Pearson r (log10-log10, comparable to the donor-level figure) = %.3f, p = %.3e  (n = %d)",
                cr_log$estimate, cr_log$p.value, sum(keep)))
    }
  }
} else if (!exists("sample_df") || nrow(sample_df) == 0) {
  p("> Cell-count correlation skipped — run export_cell_counts.R first.")
}

ph("SECTION 10 — Figure 3E: labeled cell types (quot > 0.22 & N.x < 30)")

ct_sp_f2 <- "Analysis/Celltype_Specific_Space.csv"
so_f2    <- "Analysis/Space_Overlap.csv"

if (file.exists(ct_sp_f2) && file.exists(so_f2)) {
  ct_sp2 <- fread(ct_sp_f2, data.table = FALSE)
  so2    <- fread(so_f2,    data.table = FALSE)

  freq_ct  <- as.data.frame(table(ct_sp2$celltype, ct_sp2$Tissue))
  freq_all <- as.data.frame(table(so2$celltype,    so2$Tissue))
  freq     <- merge(freq_ct, freq_all, by = c("Var1","Var2"))
  freq$quot <- freq$Freq.x / freq$Freq.y
  freq      <- freq[freq$Freq.y > 0, ]
  freq      <- freq[order(freq$quot, decreasing = TRUE), ]
  colnames(freq)[1:2] <- c("celltype","Tissue")

  labeled <- freq[freq$quot > 0.22 & freq$Freq.x < 30, ]
  p(sprintf("**Cell types meeting labeling criterion (quot > 0.22, N.x < 30): %d**",
            nrow(labeled)))
  p("| Celltype | Tissue | N.x (specific) | N.y (all) | quot (%) | Specific genes |")
  p("|----------|--------|----------------|-----------|----------|----------------|")
  for (i in seq_len(nrow(labeled))) {
    genes <- ct_sp2$gene[ct_sp2$celltype == labeled$celltype[i] &
                         ct_sp2$Tissue   == labeled$Tissue[i]]
    p(sprintf("| %-35s | %-25s | %d | %d | %.1f%% | %s |",
              labeled$celltype[i], labeled$Tissue[i],
              labeled$Freq.x[i], labeled$Freq.y[i],
              labeled$quot[i] * 100,
              paste(sort(genes), collapse = ", ")))
  }
} else {
  p("> Celltype_Specific_Space.csv or Space_Overlap.csv not found.")
}

ph("SECTION 11 — Figure 4C: AGS vs AGE correlated cell types")

if (exists("Corr_AG_deg") && !is.null(Corr_AG_deg)) {
  Corr_AG_fig4c <- Corr_AG_deg
  p("_Source: wilcox DEG tables (as in plot_logfc_correlation_volcano_age.R), not the pseudobulk fold-changes used for Fig. 1G._\n")
  sig_ags <- Corr_AG_fig4c[Corr_AG_fig4c$p_val_adj < 0.05 & Corr_AG_fig4c$Value > 0, ]
  p(sprintf("**Cell types with significant positive AGE/AGS correlation: %d**", nrow(sig_ags)))
  p(sprintf("  (out of %d tested)", nrow(Corr_AG_fig4c)))

  n_tissues_sig <- length(unique(sig_ags$Tissue))
  p(sprintf("  Tissues represented: %d  (%s)",
            n_tissues_sig, paste(sort(unique(sig_ags$Tissue)), collapse = ", ")))

  p("\n### All significantly correlated AGE/AGS cell types")
  p("| Rank | Celltype | Tissue | Corr | adj-p |")
  p("|------|----------|--------|------|-------|")
  for (i in seq_len(nrow(sig_ags))) {
    p(sprintf("| %2d | %-40s | %-20s | %.2f | %s |",
              i, sig_ags$CelltypeShort[i], sig_ags$Tissue[i], sig_ags$Value[i],
              sprintf("%.2e", sig_ags$p_val_adj[i])))
  }
} else {
  p("> AGE/AGS correlation not computed in this run.")
}

ph("SECTION 12 — Figure 2C: int_genes table (≥35 cell types, non-ribosomal/non-mt)")

THRESH_INT <- 35

if (nrow(degs_f) > 0) {
  for (cmp in c("HCvsLAR_4","HCvsLAR_9")) {
    label <- if (cmp == "HCvsLAR_4") "SPY" else "SPO"
    sub   <- degs_f[degs_f$comparison == cmp, ]
    freq  <- sub %>%
      group_by(gene) %>%
      summarise(n = n(), .groups = "drop") %>%
      arrange(desc(n))

    int_genes <- freq[freq$n >= THRESH_INT & !grepl("^Rp[sl]|^mt-", freq$gene), ]
    p(sprintf("\n**%s — non-ribosomal/non-mt genes in ≥%d cell types: %d**",
              label, THRESH_INT, nrow(int_genes)))
    if (nrow(int_genes) > 0) {
      p("```")
      p(sprintf("  %-15s  n_cell_types", "gene"))
      for (i in seq_len(nrow(int_genes))) {
        p(sprintf("  %-15s  %d", int_genes$gene[i], int_genes$n[i]))
      }
      p("```")
      p(sprintf("  Common to SPY ∩ SPO: checked against other comparison separately."))
    }
  }

  spy_int <- degs_f[degs_f$comparison == "HCvsLAR_4", ] %>%
    group_by(gene) %>% summarise(n_spy = n(), .groups = "drop") %>%
    filter(n_spy >= THRESH_INT, !grepl("^Rp[sl]|^mt-", gene))
  spo_int <- degs_f[degs_f$comparison == "HCvsLAR_9", ] %>%
    group_by(gene) %>% summarise(n_spo = n(), .groups = "drop") %>%
    filter(n_spo >= THRESH_INT, !grepl("^Rp[sl]|^mt-", gene))
  common_int <- merge(spy_int, spo_int, by = "gene")
  p(sprintf("\n**Common non-ribosomal/non-mt int_genes (SPY ∩ SPO, ≥%d ct each): %d**",
            THRESH_INT, nrow(common_int)))
  if (nrow(common_int) > 0) {
    p("```")
    p(sprintf("  %-15s  SPY_n  SPO_n", "gene"))
    for (i in seq_len(nrow(common_int))) {
      p(sprintf("  %-15s  %5d  %5d",
                common_int$gene[i], common_int$n_spy[i], common_int$n_spo[i]))
    }
    p("```")
  }
}

ph("SECTION 13 — Interaction model validation (Condition_Age_MixedModel.csv)")

int_f  <- "Analysis/Condition_Age_MixedModel.csv"
age_f2 <- "Analysis/Age_Specific.csv"

if (file.exists(int_f) && file.exists(age_f2)) {
  int_dat  <- fread(int_f, data.table = FALSE)
  age_dat2 <- fread(age_f2, data.table = FALSE)

  int_sig  <- int_dat[!is.na(int_dat$p_val_adj) &
                        int_dat$p_val_adj < 0.05  &
                        abs(int_dat$avg_log2FC) > 0.5, ]
  p(sprintf("**Interaction model — significant genes (padj<0.05, |FC|>0.5): %d unique**",
            length(unique(int_sig$gene))))
  p(sprintf("  Tissues covered: %d", length(unique(int_sig$Tissue))))
  p(sprintf("  Cell types covered: %d", length(unique(int_sig$celltype))))

  INT_SRC <- "Analysis/Condition_Age_MixedModel.csv"
  pv("interaction_sig_genes",     length(unique(int_sig$gene)),     INT_SRC,
     "condition x age interaction, BH within each tissue and cell type")
  pv("interaction_sig_tissues",   length(unique(int_sig$Tissue)),   INT_SRC)
  pv("interaction_sig_celltypes", length(unique(int_sig$celltype)), INT_SRC)

  wilcox_genes <- unique(age_dat2$gene)
  int_genes2   <- unique(int_sig$gene)
  n_overlap    <- length(intersect(wilcox_genes, int_genes2))
  pv("age_specific_genes", length(wilcox_genes), "Analysis/Age_Specific.csv",
     "space-dependent age-difference set. NOTE: derived from the CELL-LEVEL wilcox age contrasts, not the donor-level model used elsewhere")
  pv("interaction_overlap_n", n_overlap, INT_SRC)
  pv("interaction_overlap_frac", n_overlap / max(length(int_genes2), 1), INT_SRC,
     "fraction of INTERACTION genes also in the age-specific set (the Results quote this denominator, not the age-specific one)")
  p(sprintf("\n**Overlap with wilcox age-specific genes:**"))
  p(sprintf("  Wilcox age-specific: %d unique genes", length(wilcox_genes)))
  p(sprintf("  Interaction model sig: %d unique genes", length(int_genes2)))
  p(sprintf("  Overlap: %d (%d%% of wilcox genes validated)",
            n_overlap, round(100 * n_overlap / max(length(wilcox_genes), 1))))
  p(sprintf("  Wilcox-only: %d  |  Interaction-only: %d",
            length(setdiff(wilcox_genes, int_genes2)),
            length(setdiff(int_genes2, wilcox_genes))))

  wil_by_tis <- split(age_dat2$gene, age_dat2$Tissue)
  val_df <- do.call(rbind, lapply(names(wil_by_tis), function(tis) {
    g   <- unique(wil_by_tis[[tis]])
    val <- sum(g %in% int_genes2)
    data.frame(Tissue = tis, n_wilcox = length(g),
               n_validated = val, pct = round(100 * val / max(length(g), 1), 1))
  }))
  val_df <- val_df[order(val_df$pct, decreasing = TRUE), ]
  p("\n### Validation rate per tissue")
  p("| Tissue | n_wilcox | n_validated | % validated |")
  p("|--------|----------|-------------|-------------|")
  for (i in seq_len(nrow(val_df))) {
    p(sprintf("| %-30s | %d | %d | %.1f%% |",
              val_df$Tissue[i], val_df$n_wilcox[i],
              val_df$n_validated[i], val_df$pct[i]))
  }
} else {
  p(sprintf("> %s", if (!file.exists(int_f))
    "Condition_Age_MixedModel.csv not yet generated — run get_interaction_model_age first."
    else "Age_Specific.csv not found."))
}

ph("SECTION 14 — Pseudobulk limma-voom vs wilcox (Fig 2, supplement)")

cat("Loading limma-voom filtered DEGs...\n")
degs_lv    <- load_degs_filtered(Tissues_SP, method = "limma-voom")
degs_lv_ag <- load_degs_filtered(tissues_with_complete_design(Tissues_AG),
                                  method = "limma-voom")

if (nrow(degs_lv) > 0) {
  sp_lv <- degs_lv[degs_lv$comparison %in% c("HCvsLAR_4","HCvsLAR_9"), ]

  lv_sum <- sp_lv %>%
    group_by(Tissue, comparison) %>%
    summarise(n = n(), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = comparison, values_from = n, values_fill = 0L) %>%
    as.data.frame()
  for (col in c("HCvsLAR_4","HCvsLAR_9")) {
    if (!col %in% colnames(lv_sum)) lv_sum[[col]] <- 0L
  }
  lv_sum$total <- lv_sum$HCvsLAR_4 + lv_sum$HCvsLAR_9
  lv_sum <- lv_sum[order(lv_sum$total, decreasing = TRUE), ]

  p(sprintf("**limma-voom: total SP DEG rows across all tissues: %d**", nrow(sp_lv)))
  p(sprintf("  Unique genes: %d", length(unique(sp_lv$gene))))
  p(sprintf("  Unique cell-type × tissue combinations: %d", length(unique(sp_lv$ID))))

  p("\n### limma-voom SP DEGs per tissue")
  p("| Tissue | SPY (lv) | SPO (lv) | Total |")
  p("|--------|----------|----------|-------|")
  for (i in seq_len(nrow(lv_sum))) {
    p(sprintf("| %-35s | %8d | %8d | %8d |",
              lv_sum$Tissue[i], lv_sum$HCvsLAR_4[i],
              lv_sum$HCvsLAR_9[i], lv_sum$total[i]))
  }

  if (nrow(degs_f) > 0) {
    sp_wil <- degs_f[degs_f$comparison %in% c("HCvsLAR_4","HCvsLAR_9"), ]
    wil_genes <- unique(sp_wil$gene)
    lv_genes  <- unique(sp_lv$gene)
    n_both    <- length(intersect(wil_genes, lv_genes))
    p(sprintf("\n**Gene-level overlap (any SP comparison):**"))
    p(sprintf("  Wilcox only: %d  |  limma-voom only: %d  |  Both: %d",
              length(setdiff(wil_genes, lv_genes)),
              length(setdiff(lv_genes, wil_genes)),
              n_both))
    p(sprintf("  %d%% of limma-voom genes are also wilcox-significant",
              round(100 * n_both / max(length(lv_genes), 1))))
    p(sprintf("  %d%% of wilcox genes are also limma-voom-significant",
              round(100 * n_both / max(length(wil_genes), 1))))

    for (cmp in c("HCvsLAR_4","HCvsLAR_9")) {
      label <- if (cmp == "HCvsLAR_4") "SPY" else "SPO"
      wil_sub <- sp_wil[sp_wil$comparison == cmp, c("gene","celltype","Tissue","avg_log2FC")]
      lv_sub  <- sp_lv[sp_lv$comparison  == cmp, c("gene","celltype","Tissue","avg_log2FC")]
      colnames(wil_sub)[4] <- "FC_wil"
      colnames(lv_sub)[4]  <- "FC_lv"
      merged_fc <- merge(wil_sub, lv_sub, by = c("gene","celltype","Tissue"))
      if (nrow(merged_fc) > 5) {
        cb <- cor_both(merged_fc$FC_wil, merged_fc$FC_lv)
        p(sprintf("\n  **%s FC concordance (wilcox vs limma-voom, %d shared genes):** %s",
                  label, nrow(merged_fc), cb$label))
      }
    }
  }

  p("\n### limma-voom systemic genes (≥20 cell types)")
  for (cmp in c("HCvsLAR_4","HCvsLAR_9")) {
    label <- if (cmp == "HCvsLAR_4") "SPY" else "SPO"
    freq_lv <- sp_lv[sp_lv$comparison == cmp, ] %>%
      group_by(gene) %>%
      summarise(n_ct = n(), n_tis = n_distinct(Tissue), .groups = "drop") %>%
      filter(n_ct >= 20) %>%
      arrange(desc(n_ct))
    p(sprintf("  **%s — genes in ≥20 cell types: %d**", label, nrow(freq_lv)))
    if (nrow(freq_lv) > 0) {
      p("  ```")
      p(sprintf("  %-15s  n_ct  n_tis  ribosomal?", "gene"))
      for (i in seq_len(nrow(freq_lv))) {
        is_ribo <- grepl("^Rp[sl]", freq_lv$gene[i])
        p(sprintf("  %-15s  %4d  %5d  %s",
                  freq_lv$gene[i], freq_lv$n_ct[i], freq_lv$n_tis[i],
                  if (is_ribo) "yes" else "no"))
      }
      p("  ```")
    }
  }

  if (nrow(degs_lv_ag) > 0) {
    ag_lv <- degs_lv_ag[degs_lv_ag$comparison %in%
                           c("group_4vsgroup_9_HC","group_4vsgroup_9_LAR"), ]
    p(sprintf("\n**limma-voom age DEGs (AGE+AGS total rows): %d, unique genes: %d**",
              nrow(ag_lv), length(unique(ag_lv$gene))))
    ag_lv_sum <- ag_lv %>%
      group_by(Tissue, comparison) %>%
      summarise(n = n(), .groups = "drop") %>%
      tidyr::pivot_wider(names_from = comparison, values_from = n, values_fill = 0L) %>%
      as.data.frame()
    for (col in c("group_4vsgroup_9_HC","group_4vsgroup_9_LAR")) {
      if (!col %in% colnames(ag_lv_sum)) ag_lv_sum[[col]] <- 0L
    }
    ag_lv_sum$total <- ag_lv_sum$group_4vsgroup_9_HC + ag_lv_sum$group_4vsgroup_9_LAR
    ag_lv_sum <- ag_lv_sum[order(ag_lv_sum$total, decreasing = TRUE), ]
    p("\n### limma-voom age DEGs per tissue (top 15)")
    p("| Tissue | AGE | AGS | Total |")
    p("|--------|-----|-----|-------|")
    for (i in seq_len(min(15, nrow(ag_lv_sum)))) {
      p(sprintf("| %-35s | %6d | %6d | %6d |",
                ag_lv_sum$Tissue[i],
                ag_lv_sum$group_4vsgroup_9_HC[i],
                ag_lv_sum$group_4vsgroup_9_LAR[i],
                ag_lv_sum$total[i]))
    }
  }
} else {
  p("> No limma-voom filtered DEG files found. Run the limma-voom pipeline first.")
}

ph("SECTION 15 — Directional ORA: top pathways up vs down (Space & Age)")

read_ora_safe <- function(path) {
  if (!file.exists(path)) return(NULL)
  d <- tryCatch(read.csv(path, stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.null(d) || nrow(d) == 0 || !"tissue" %in% names(d)) return(NULL)
  d[!is.na(d$p.adjust) & d$p.adjust < 0.05, ]
}

summarise_ora <- function(dat, label, n_top = 15) {
  if (is.null(dat) || nrow(dat) == 0) {
    p(sprintf("> %s — no significant pathways found.", label))
    return(invisible(NULL))
  }

  pw_freq <- sort(table(dat$Description), decreasing = TRUE)
  p(sprintf("\n**%s — total significant pathway×group rows: %d**", label, nrow(dat)))
  p(sprintf("  Unique pathways: %d  |  Groups covered: %d",
            length(pw_freq), length(unique(dat$tissue))))

  p(sprintf("\n### %s — top %d most frequent pathways", label, n_top))
  p("| Pathway | n_groups | median -log10(p.adj) |")
  p("|---------|----------|----------------------|")
  top_pw <- names(pw_freq)[seq_len(min(n_top, length(pw_freq)))]
  for (pw in top_pw) {
    sub <- dat[dat$Description == pw, ]
    p(sprintf("| %-55s | %d | %.2f |",
              substr(pw, 1, 55), nrow(sub),
              median(-log10(sub$p.adjust), na.rm = TRUE)))
  }
}

compare_directions <- function(up_dat, down_dat, entity = "tissue") {
  if (is.null(up_dat) && is.null(down_dat)) return(invisible(NULL))
  up_pw   <- if (!is.null(up_dat))   unique(up_dat$Description)   else character(0)
  down_pw <- if (!is.null(down_dat)) unique(down_dat$Description) else character(0)
  shared  <- intersect(up_pw, down_pw)
  only_up   <- setdiff(up_pw, down_pw)
  only_down <- setdiff(down_pw, up_pw)

  p(sprintf("\n### %s — pathway direction comparison", entity))
  p(sprintf("  Enriched only in upregulated DEGs: %d pathways", length(only_up)))
  p(sprintf("  Enriched only in downregulated DEGs: %d pathways", length(only_down)))
  p(sprintf("  Shared (enriched in both directions): %d pathways", length(shared)))

  if (length(only_up) > 0) {
    p(sprintf("\n  **Top upregulated-only pathways (by frequency across groups):**"))
    up_freq <- sort(table(up_dat$Description[up_dat$Description %in% only_up]),
                   decreasing = TRUE)
    for (pw in names(up_freq)[seq_len(min(10, length(up_freq)))]) {
      p(sprintf("    ↑ %-55s  (n=%d groups)", substr(pw,1,55), up_freq[pw]))
    }
  }
  if (length(only_down) > 0) {
    p(sprintf("\n  **Top downregulated-only pathways (by frequency across groups):**"))
    down_freq <- sort(table(down_dat$Description[down_dat$Description %in% only_down]),
                     decreasing = TRUE)
    for (pw in names(down_freq)[seq_len(min(10, length(down_freq)))]) {
      p(sprintf("    ↓ %-55s  (n=%d groups)", substr(pw,1,55), down_freq[pw]))
    }
  }
}

ph("Space: tissue-specific ORA", level = 3)
ora_tis_all  <- read_ora_safe("Analysis/ORA_tissue_Space.csv")
ora_tis_up   <- read_ora_safe("Analysis/ORA_tissue_up_Space.csv")
ora_tis_down <- read_ora_safe("Analysis/ORA_tissue_down_Space.csv")
summarise_ora(ora_tis_all,  "Tissue ORA — all genes (Space)")
summarise_ora(ora_tis_up,   "Tissue ORA — upregulated genes (Space)")
summarise_ora(ora_tis_down, "Tissue ORA — downregulated genes (Space)")
compare_directions(ora_tis_up, ora_tis_down, entity = "Space tissue")

ph("Space: cell-cluster-specific ORA", level = 3)
ora_cc_all  <- read_ora_safe("Analysis/ORA_cellCluster_Space.csv")
ora_cc_up   <- read_ora_safe("Analysis/ORA_cellCluster_up_Space.csv")
ora_cc_down <- read_ora_safe("Analysis/ORA_cellCluster_down_Space.csv")
summarise_ora(ora_cc_all,  "CellCluster ORA — all genes (Space)")
summarise_ora(ora_cc_up,   "CellCluster ORA — upregulated genes (Space)")
summarise_ora(ora_cc_down, "CellCluster ORA — downregulated genes (Space)")
compare_directions(ora_cc_up, ora_cc_down, entity = "Space cell cluster")

ph("Age: tissue-specific ORA", level = 3)
ora_tis_age_all  <- read_ora_safe("Analysis/ORA_tissue_Age.csv")
ora_tis_age_up   <- read_ora_safe("Analysis/ORA_tissue_up_Age.csv")
ora_tis_age_down <- read_ora_safe("Analysis/ORA_tissue_down_Age.csv")
summarise_ora(ora_tis_age_all,  "Tissue ORA — all genes (Age)")
summarise_ora(ora_tis_age_up,   "Tissue ORA — upregulated in LAR (Age)")
summarise_ora(ora_tis_age_down, "Tissue ORA — downregulated in LAR (Age)")
compare_directions(ora_tis_age_up, ora_tis_age_down, entity = "Age tissue")

ph("Age: cell-cluster-specific ORA", level = 3)
ora_cc_age_all  <- read_ora_safe("Analysis/ORA_cellCluster_Age.csv")
ora_cc_age_up   <- read_ora_safe("Analysis/ORA_cellCluster_up_Age.csv")
ora_cc_age_down <- read_ora_safe("Analysis/ORA_cellCluster_down_Age.csv")
summarise_ora(ora_cc_age_all,  "CellCluster ORA — all genes (Age)")
summarise_ora(ora_cc_age_up,   "CellCluster ORA — upregulated in LAR (Age)")
summarise_ora(ora_cc_age_down, "CellCluster ORA — downregulated in LAR (Age)")
compare_directions(ora_cc_age_up, ora_cc_age_down, entity = "Age cell cluster")

p(sprintf("\n---\n_Script finished: %s_", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))

close(con)
cat(sprintf("\nReport written to: %s\n", OUT_MD))

write_paper_values(OUT_VALUES, deg_method = DEG_METHOD)
