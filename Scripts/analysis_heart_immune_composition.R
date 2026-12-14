suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
})

source("Scripts/Functions/paths.R")
source("Scripts/Functions/DEG_analysis.R")
source("Scripts/Functions/paper_values.R")

TISSUE          <- "Heart_Ventricles"
CELLTYPE        <- "Immune Cell"
CELLTYPE_COLUMN <- "CellOntology_Name"
OUT_DIR         <- "Analysis"
VALUES_TSV      <- "Paper_Numbers/values/heart_immune.tsv"

INTERACTION_TABLE <- "Analysis/Condition_Age_MixedModel.csv"

MARKER_PANELS <- list(
  neutrophil = c("Csf3r", "Cxcr2", "Il1r2", "Trem1", "Slpi", "Hdc",
                 "Ltf", "Fcnb", "Msrb1", "Stfa2l1", "Wfdc21"),
  neutrophil_immature = c("Mpo", "Elane", "Prtn3"),
  monocyte_macrophage = c("Csf1r", "Adgre1", "Lyz2", "C1qa", "C1qb", "C1qc",
                          "Mrc1", "Cd68", "Fcgr1"),
  t_nk = c("Cd3e", "Cd3d", "Cd3g", "Lck", "Thy1", "Nkg7", "Gzma",
           "Klrb1c", "Ncr1"),
  b = c("Cd79a", "Cd79b", "Ms4a1", "Ighm")
)

CALLING_PANELS <- c("neutrophil", "monocyte_macrophage", "t_nk", "b")

MIN_PANEL_UMIS <- 2L

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
report_lines <- character(0)
say <- function(...) {
  line <- sprintf(...)
  message(line)
  report_lines <<- c(report_lines, line)
}

get_interaction_genes <- function(path, tissue, celltype, alpha = 0.05) {
  if (!file.exists(path)) {
    warning("Interaction table not found: ", path, call. = FALSE)
    return(character(0))
  }
  tab <- read.csv(path)
  hits <- tab %>%
    dplyr::filter(Tissue == tissue,
                  celltype == !!celltype,
                  !is.na(p_adj.loc__interaction),
                  p_adj.loc__interaction < alpha)
  unique(hits$gene)
}

interaction_genes <- get_interaction_genes(INTERACTION_TABLE, TISSUE, CELLTYPE)
say("Interaction hits in %s / %s (p_adj.loc < 0.05): %d genes",
    TISSUE, CELLTYPE, length(interaction_genes))
if (length(interaction_genes) > 0) {
  say("  %s", paste(sort(interaction_genes), collapse = ", "))
}

overlap <- intersect(interaction_genes, MARKER_PANELS$neutrophil)
if (length(overlap) > 0) {
  stop("Neutrophil classification panel overlaps the interaction hits (",
       paste(overlap, collapse = ", "), "). The composition argument would be ",
       "circular. Remove these genes from the panel.")
}
say("Neutrophil panel shares no gene with the interaction hits, as intended.")

rds <- file.path(get_data_root(), TISSUE, "AnnotatedObject_cleaned_wAgeGroup.rds")
say("Reading %s", rds)
obj <- readRDS(rds)
DefaultAssay(obj) <- "RNA"

if (!CELLTYPE_COLUMN %in% colnames(obj@meta.data)) {
  stop("Cell type column '", CELLTYPE_COLUMN, "' not in the object metadata.")
}

immune <- obj[, obj@meta.data[[CELLTYPE_COLUMN]] == CELLTYPE]
say("%d cells annotated '%s' in %s", ncol(immune), CELLTYPE, TISSUE)

rm(obj); invisible(gc(verbose = FALSE))

design_cols <- c("orig.ident", "group", "age")
missing_cols <- setdiff(design_cols, colnames(immune@meta.data))
if (length(missing_cols) > 0) {
  stop("Missing design columns: ", paste(missing_cols, collapse = ", "))
}

counts_mat <- GetAssayData(immune, assay = "RNA", layer = "counts")

all_markers <- unique(unlist(MARKER_PANELS))
present     <- intersect(all_markers, rownames(counts_mat))
absent      <- setdiff(all_markers, rownames(counts_mat))

say("Markers present in the object: %d of %d", length(present), length(all_markers))
if (length(absent) > 0) {
  say("  Not in the object (skipped): %s", paste(sort(absent), collapse = ", "))
}

panel_of <- stack(lapply(MARKER_PANELS, function(g) g))
names(panel_of) <- c("gene", "panel")

detection <- data.frame(
  gene      = present,
  n_cells_detected = Matrix::rowSums(counts_mat[present, , drop = FALSE] > 0),
  total_umis       = Matrix::rowSums(counts_mat[present, , drop = FALSE]),
  row.names = NULL
) %>%
  dplyr::mutate(frac_cells_detected = n_cells_detected / ncol(counts_mat)) %>%
  dplyr::left_join(panel_of, by = "gene") %>%
  dplyr::arrange(panel, dplyr::desc(n_cells_detected))

write.csv(detection, file.path(OUT_DIR, "heart_immune_marker_detection.csv"),
          row.names = FALSE)

panel_umis <- function(mat, genes) {
  genes <- intersect(genes, rownames(mat))
  if (length(genes) == 0) return(rep(0, ncol(mat)))
  Matrix::colSums(mat[genes, , drop = FALSE])
}

panel_scores <- sapply(MARKER_PANELS, function(g) panel_umis(counts_mat, g))
panel_scores <- as.data.frame(panel_scores)
rownames(panel_scores) <- colnames(counts_mat)

calling <- as.matrix(panel_scores[, CALLING_PANELS, drop = FALSE])
best_score <- apply(calling, 1, max)
n_at_best  <- apply(calling, 1, function(x) sum(x == max(x)))
best_panel <- CALLING_PANELS[apply(calling, 1, which.max)]

lineage_call <- ifelse(best_score < MIN_PANEL_UMIS, "unassigned",
                       ifelse(n_at_best > 1, "ambiguous", best_panel))

per_cell <- data.frame(
  cell        = colnames(counts_mat),
  sample_id   = as.character(immune$orig.ident),
  group       = as.character(immune$group),
  age         = as.character(immune$age),
  n_umi_total = Matrix::colSums(counts_mat),
  panel_scores,
  lineage_call = lineage_call,
  row.names = NULL,
  check.names = FALSE
)

write.csv(per_cell, file.path(OUT_DIR, "heart_immune_per_cell_calls.csv"),
          row.names = FALSE)

say("")
say("Lineage calls across all %d cells:", nrow(per_cell))
for (lab in names(sort(table(per_cell$lineage_call), decreasing = TRUE))) {
  n <- sum(per_cell$lineage_call == lab)
  say("  %-20s %4d  (%5.1f%%)", lab, n, 100 * n / nrow(per_cell))
}

composition <- per_cell %>%
  dplyr::group_by(sample_id, group, age) %>%
  dplyr::summarise(
    n_cells          = dplyr::n(),
    n_neutrophil     = sum(lineage_call == "neutrophil"),
    n_mono_mac       = sum(lineage_call == "monocyte_macrophage"),
    n_t_nk           = sum(lineage_call == "t_nk"),
    n_b              = sum(lineage_call == "b"),
    n_ambiguous      = sum(lineage_call == "ambiguous"),
    n_unassigned     = sum(lineage_call == "unassigned"),
    .groups = "drop") %>%
  dplyr::mutate(
    frac_neutrophil = n_neutrophil / n_cells,
    frac_mono_mac   = n_mono_mac / n_cells,
    arm             = paste(group, age, sep = "_")) %>%
  dplyr::arrange(group, age, sample_id)

write.csv(composition,
          file.path(OUT_DIR, "heart_immune_composition_per_mouse.csv"),
          row.names = FALSE)

say("")
say("Composition per animal:")
say("  %-46s %-6s %6s %7s %7s %7s",
    "sample", "arm", "cells", "neut", "mono", "T/NK")
for (i in seq_len(nrow(composition))) {
  r <- composition[i, ]
  say("  %-46s %-6s %6d %7d %7d %7d",
      r$sample_id, r$arm, r$n_cells, r$n_neutrophil, r$n_mono_mac, r$n_t_nk)
}

say("")
say("Neutrophil fraction by arm (mean across that arm's animals):")
arm_summary <- composition %>%
  dplyr::group_by(arm) %>%
  dplyr::summarise(mean_frac = mean(frac_neutrophil),
                   n_mice = dplyr::n(), .groups = "drop")
for (i in seq_len(nrow(arm_summary))) {
  say("  %-8s %5.1f%%  (n = %d mice)", arm_summary$arm[i],
      100 * arm_summary$mean_frac[i], arm_summary$n_mice[i])
}
say("")
say("With two animals per arm no test of this difference is meaningful; the")
say("fractions are reported descriptively, which is the same limitation the")
say("reviewer raises about the interaction model itself.")

arm_pooled <- per_cell %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(n_cells = dplyr::n(),
                   n_neutrophil = sum(lineage_call == "neutrophil"),
                   .groups = "drop") %>%
  dplyr::mutate(frac_neutrophil = n_neutrophil / n_cells)

say("")
say("Neutrophil fraction by condition (pooling the cells of each arm):")
for (i in seq_len(nrow(arm_pooled))) {
  say("  %-8s %5.1f%%  (%d of %d cells)", arm_pooled$group[i],
      100 * arm_pooled$frac_neutrophil[i], arm_pooled$n_neutrophil[i],
      arm_pooled$n_cells[i])
}
arm_animal_mean <- composition %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(mean_frac = mean(frac_neutrophil), .groups = "drop")
say("  Means of the animals instead: %s",
    paste(sprintf("%s %.1f%%", arm_animal_mean$group,
                  100 * arm_animal_mean$mean_frac),
          collapse = ", "))

if (length(interaction_genes) > 0) {
  hit_genes <- intersect(interaction_genes, rownames(counts_mat))

  per_sample_umis <- tapply(Matrix::colSums(counts_mat),
                            per_cell$sample_id, sum)
  hit_umis <- tapply(panel_umis(counts_mat, hit_genes),
                     per_cell$sample_id, sum)

  tracking <- data.frame(
    sample_id      = names(per_sample_umis),
    hit_gene_cpm   = 1e6 * hit_umis[names(per_sample_umis)] /
                     per_sample_umis,
    row.names = NULL) %>%
    dplyr::left_join(composition[, c("sample_id", "arm", "n_cells",
                                     "frac_neutrophil")],
                     by = "sample_id")

  rho_test <- suppressWarnings(
    stats::cor.test(tracking$frac_neutrophil, tracking$hit_gene_cpm,
                    method = "spearman", exact = TRUE))
  rho   <- unname(rho_test$estimate)
  rho_p <- unname(rho_test$p.value)

  say("")
  say("Do the %d interaction genes track neutrophil content?", length(hit_genes))
  say("  %-46s %-6s %6s %9s %12s",
      "sample", "arm", "cells", "neut_frac", "hits_CPM")
  for (i in seq_len(nrow(tracking))) {
    r <- tracking[i, ]
    say("  %-46s %-6s %6d %8.1f%% %12.0f",
        r$sample_id, r$arm, r$n_cells, 100 * r$frac_neutrophil, r$hit_gene_cpm)
  }
  say("  Spearman rho (n = %d animals): %.3f, exact two-sided p = %.3f",
      nrow(tracking), rho, rho_p)
  say("")
  say("A high rho would mean the interaction signal is carried by how many")
  say("neutrophils an animal contributed, not by a shift within a stable")
  say("subtype. At this n the estimate settles nothing either way: do not")
  say("report it as evidence that composition does, or does not, explain the")
  say("signal. It is quoted with its p so that its imprecision travels with it.")

  write.csv(tracking,
            file.path(OUT_DIR, "heart_immune_interaction_per_mouse.csv"),
            row.names = FALSE)

  hit_per_cell <- panel_umis(counts_mat, hit_genes)
  umi_per_cell <- Matrix::colSums(counts_mat)

  by_lineage <- data.frame(
    sample_id = per_cell$sample_id,
    lineage   = per_cell$lineage_call,
    hit_umis  = hit_per_cell,
    tot_umis  = umi_per_cell) %>%
    dplyr::filter(lineage %in% c("neutrophil", "monocyte_macrophage")) %>%
    dplyr::group_by(sample_id, lineage) %>%
    dplyr::summarise(n_cells  = dplyr::n(),
                     hit_cpm  = 1e6 * sum(hit_umis) / sum(tot_umis),
                     .groups  = "drop") %>%
    dplyr::left_join(composition[, c("sample_id", "arm")], by = "sample_id")

  wide <- by_lineage %>%
    tidyr::pivot_wider(id_cols = c(sample_id, arm),
                       names_from = lineage,
                       values_from = c(n_cells, hit_cpm)) %>%
    dplyr::mutate(ratio_mono_over_neut =
                    hit_cpm_monocyte_macrophage / hit_cpm_neutrophil)

  say("")
  say("Are the hit genes confined to neutrophils, or in the mononuclear cells too?")
  say("  %-46s %-6s %6s %10s %6s %10s %7s",
      "sample", "arm", "n_neut", "neut_CPM", "n_mon", "mono_CPM", "ratio")
  for (i in seq_len(nrow(wide))) {
    r <- wide[i, ]
    say("  %-46s %-6s %6s %10s %6s %10s %7s",
        r$sample_id, r$arm,
        ifelse(is.na(r$n_cells_neutrophil), "-", r$n_cells_neutrophil),
        ifelse(is.na(r$hit_cpm_neutrophil), "-",
               sprintf("%.0f", r$hit_cpm_neutrophil)),
        ifelse(is.na(r$n_cells_monocyte_macrophage), "-",
               r$n_cells_monocyte_macrophage),
        ifelse(is.na(r$hit_cpm_monocyte_macrophage), "-",
               sprintf("%.0f", r$hit_cpm_monocyte_macrophage)),
        ifelse(is.na(r$ratio_mono_over_neut), "-",
               sprintf("%.2f", r$ratio_mono_over_neut)))
  }
  say("")
  say("Ratio near 0    -> hit genes confined to neutrophils: genuine content.")
  say("Ratio near 1    -> mononuclear cells carry them equally: residual soup,")
  say("                   and the interaction is a contamination artefact.")
  say("Ratio in between-> both contribute; report the cluster as unusable for")
  say("                   this contrast rather than attributing a cause.")

  write.csv(wide,
            file.path(OUT_DIR, "heart_immune_hitgenes_by_lineage.csv"),
            row.names = FALSE)
}

writeLines(report_lines, file.path(OUT_DIR, "heart_immune_composition_report.txt"))
message("\nWrote outputs to ", OUT_DIR, "/heart_immune_*")

if (!exists("rho") || is.na(rho)) {
  stop("The composition-vs-signal block did not run, so the manuscript's ",
       "correlation has no value. Check that the interaction table at ",
       INTERACTION_TABLE, " still carries calls for ", TISSUE, " / ", CELLTYPE,
       "; the paper quotes this number and will not render without it.")
}

SRC <- "Scripts/analysis_heart_immune_composition.R"

pv("hv_immune_cells_n", nrow(per_cell), SRC,
   "cells in the Heart_Ventricles 'Immune Cell' cluster, all animals")
pv("hv_immune_cells_per_mouse_min", min(composition$n_cells), SRC,
   "fewest cells any animal contributed to the cluster")
pv("hv_immune_cells_per_mouse_max", max(composition$n_cells), SRC,
   "most cells any animal contributed to the cluster")
pv("hv_immune_neutrophil_pct",
   100 * sum(per_cell$lineage_call == "neutrophil") / nrow(per_cell), SRC,
   "percent of cluster cells carrying the neutrophil panel")
pv("hv_immune_monocyte_pct",
   100 * sum(per_cell$lineage_call == "monocyte_macrophage") / nrow(per_cell), SRC,
   "percent of cluster cells carrying the monocyte/macrophage panel")

.pooled <- function(g) {
  100 * arm_pooled$frac_neutrophil[arm_pooled$group == g]
}
.animal_mean <- function(g) {
  100 * arm_animal_mean$mean_frac[arm_animal_mean$group == g]
}
pv("hv_immune_neut_pct_hc", .pooled("HC"), SRC,
   "neutrophil-positive percent in ground control, pooling that arm's cells")
pv("hv_immune_neut_pct_lar", .pooled("LAR"), SRC,
   "neutrophil-positive percent after flight, pooling that arm's cells")
pv("hv_immune_neut_pct_hc_animal_mean", .animal_mean("HC"), SRC,
   "the same quantity as the mean of the four animals of that arm, not the pooled cells")
pv("hv_immune_neut_pct_lar_animal_mean", .animal_mean("LAR"), SRC,
   "the same quantity as the mean of the four animals of that arm, not the pooled cells")

pv("hv_immune_hits_neut_rho", rho, SRC,
   paste("Spearman correlation across the", nrow(tracking),
         "animals between neutrophil fraction and the summed CPM of the",
         "interaction genes; descriptive, not a test"))
pv("hv_immune_hits_neut_rho_p", rho_p, SRC,
   "exact two-sided p for that correlation; quoted so its imprecision travels with it")
pv("hv_immune_hits_neut_n_animals", nrow(tracking), SRC,
   "animals behind the correlation")

dir.create(dirname(VALUES_TSV), recursive = TRUE, showWarnings = FALSE)
write_paper_values(VALUES_TSV, meta = FALSE)
message("Wrote ", VALUES_TSV)
