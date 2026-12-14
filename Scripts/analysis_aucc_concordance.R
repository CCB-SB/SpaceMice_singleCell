suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
})

K               <- 500
K_SWEEP         <- c(100, 250, 500, 1000)
CELLTYPE_COLUMN <- "CellOntology_Name"
PRIMARY_METHOD  <- "limma-voom"
SECONDARY_METHOD <- "wilcox"
MIN_SHARED      <- 1000
RESULTS         <- "Results"
OUT_DIR         <- "data/precomputed"

load_method <- function(method) {
  tissues <- list.dirs(RESULTS, full.names = FALSE, recursive = FALSE)
  tissues <- tissues[nzchar(tissues)]
  out <- rbindlist(lapply(tissues, function(tissue) {
    f <- file.path(RESULTS, tissue, "DEGs",
                   sprintf("de_%s_for_%s.csv", method, CELLTYPE_COLUMN))
    if (!file.exists(f)) return(NULL)
    d <- fread(f)
    if (nrow(d) == 0) return(NULL)
    d$Tissue <- tissue
    d
  }), fill = TRUE)
  if (nrow(out) == 0) stop("No results found for method '", method, "'")
  out$comparison <- paste(out$contrast, out$subset_group, sep = "_")
  out$ID         <- paste(out$celltype, out$Tissue, sep = " ")
  out
}

signed_score <- function(d) {
  if ("stat" %in% names(d) && any(is.finite(d$stat))) {
    return(abs(d$stat) * sign(d$avg_log2FC))
  }
  p <- pmax(d$p_val, .Machine$double.xmin)
  -log10(p) * sign(d$avg_log2FC)
}

significance_rank <- function(d) {
  order_idx <- order(d$p_val, -abs(d$avg_log2FC))
  r <- integer(nrow(d))
  r[order_idx] <- seq_len(nrow(d))
  r
}

aucc <- function(rank1, rank2, k) {
  m <- pmax(rank1, rank2)
  m <- m[m <= k]
  if (length(m) == 0) return(0)
  sum(k - m + 1) / (k * (k + 1) / 2)
}

expected_aucc <- function(n, k) (2 * k + 1) / (3 * n)

top_sign_agreement <- function(rank1, rank2, fc1, fc2, k) {
  shared <- pmax(rank1, rank2) <= k
  if (sum(shared) == 0) return(c(n = 0, pct = NA_real_))
  agree <- sign(fc1[shared]) == sign(fc2[shared])
  c(n = sum(shared), pct = 100 * mean(agree))
}

concordance_pair <- function(a, b, label, id, tissue) {
  m <- merge(
    data.frame(gene = a$gene, p_a = a$p_val, fc_a = a$avg_log2FC, s_a = signed_score(a)),
    data.frame(gene = b$gene, p_b = b$p_val, fc_b = b$avg_log2FC, s_b = signed_score(b)),
    by = "gene")
  if (nrow(m) < MIN_SHARED) return(NULL)

  r_a <- significance_rank(data.frame(p_val = m$p_a, avg_log2FC = m$fc_a))
  r_b <- significance_rank(data.frame(p_val = m$p_b, avg_log2FC = m$fc_b))

  sweep <- vapply(K_SWEEP, function(kk) aucc(r_a, r_b, min(kk, nrow(m))), numeric(1))
  names(sweep) <- paste0("aucc_k", K_SWEEP)

  k_eff <- min(K, nrow(m))
  sg    <- top_sign_agreement(r_a, r_b, m$fc_a, m$fc_b, k_eff)

  base <- data.table(
    comparison      = label,
    ID              = id,
    Tissue          = tissue,
    n_shared_genes  = nrow(m),
    k               = k_eff,
    aucc            = aucc(r_a, r_b, k_eff),
    aucc_null       = expected_aucc(nrow(m), k_eff),
    n_shared_topk   = sg[["n"]],
    pct_same_sign_topk = sg[["pct"]],
    spearman_signed = suppressWarnings(
      cor(m$s_a, m$s_b, method = "spearman", use = "complete.obs"))
  )
  base$aucc_ratio <- base$aucc / base$aucc_null
  cbind(base, as.data.table(as.list(sweep)))
}

concordance_over_celltypes <- function(da, db, label) {
  ids <- intersect(unique(da$ID), unique(db$ID))
  dropped <- length(union(unique(da$ID), unique(db$ID))) - length(ids)
  if (dropped > 0) {
    message(sprintf("  %s: %d cell type(s) present in only one set, excluded",
                    label, dropped))
  }
  rbindlist(lapply(ids, function(id) {
    a <- da[da$ID == id, ]
    b <- db[db$ID == id, ]
    concordance_pair(a, b, label, id, a$Tissue[1])
  }), fill = TRUE)
}

message("Loading DE results ...")
primary   <- load_method(PRIMARY_METHOD)
secondary <- load_method(SECONDARY_METHOD)

results <- list()

message("\nA. Method concordance: ", SECONDARY_METHOD, " vs ", PRIMARY_METHOD)
METHOD_CONTRASTS <- c("HCvsLAR_4", "HCvsLAR_9", "HCvsLAR_")
for (cmp in METHOD_CONTRASTS) {
  pa <- primary[primary$comparison == cmp, ]
  sa <- secondary[secondary$comparison == cmp, ]
  if (nrow(pa) == 0 || nrow(sa) == 0) next
  lab <- sprintf("method: %s vs %s (%s)", SECONDARY_METHOD, PRIMARY_METHOD, cmp)
  results[[lab]] <- concordance_over_celltypes(sa, pa, lab)
}

message("\nB. Contrast concordance under ", PRIMARY_METHOD)
CONTRAST_PAIRS <- list(
  list(x = "HCvsLAR_4",           y = "HCvsLAR_9",           lab = "contrast: SPY vs SPO"),
  list(x = "group_4vsgroup_9_HC", y = "group_4vsgroup_9_LAR", lab = "contrast: AGE vs AGS")
)
for (p in CONTRAST_PAIRS) {
  dx <- primary[primary$comparison == p$x, ]
  dy <- primary[primary$comparison == p$y, ]
  if (nrow(dx) == 0 || nrow(dy) == 0) {
    message("  no rows for ", p$x, " / ", p$y); next
  }
  results[[p$lab]] <- concordance_over_celltypes(dx, dy, p$lab)
}

all_res <- rbindlist(results, fill = TRUE)
if (nrow(all_res) == 0) stop("No cell type reached ", MIN_SHARED, " shared genes.")

dir.create(OUT_DIR, showWarnings = FALSE)
out <- file.path(OUT_DIR, "aucc_concordance.csv")
fwrite(all_res, out)
message("Per-cell-type table written to ", out)

cat("\n================ SUMMARY ================\n")
summ <- all_res %>%
  group_by(comparison) %>%
  summarise(
    n_celltypes   = n(),
    median_aucc   = round(median(aucc, na.rm = TRUE), 3),
    iqr_aucc      = sprintf("%.3f-%.3f",
                            quantile(aucc, 0.25, na.rm = TRUE),
                            quantile(aucc, 0.75, na.rm = TRUE)),
    median_null   = round(median(aucc_null, na.rm = TRUE), 4),
    median_ratio  = round(median(aucc_ratio, na.rm = TRUE), 2),
    median_spear  = round(median(spearman_signed, na.rm = TRUE), 3),
    median_sign   = round(median(pct_same_sign_topk, na.rm = TRUE), 1),
    .groups = "drop")
print(as.data.frame(summ))

cat("\n  median_aucc  AUCC at k =", K, ", median over cell types\n")
cat("  median_null  AUCC expected for independent rankings -- the floor\n")
cat("  median_ratio aucc / aucc_null. Better than raw AUCC for ranking, but NOT a\n")
cat("               correction: raw AUCC falls with gene count, the ratio rises\n")
cat("               with it. Compare cell types only on a common gene set.\n")
cat("  median_spear Spearman of the signed significance score, transcriptome-wide\n")
cat("  median_sign  % of the shared top-k genes moving in the same direction\n")

cat("\n================ SENSITIVITY TO k ================\n")
sweep_cols <- intersect(paste0("aucc_k", K_SWEEP), names(all_res))
if (length(sweep_cols) == 0) {
  cat("  (no aucc_k* columns present -- sweep skipped)\n")
} else {
sweep_tbl <- all_res %>%
  group_by(comparison) %>%
  summarise(across(all_of(sweep_cols), ~ round(median(.x, na.rm = TRUE), 3)),
            .groups = "drop")
print(as.data.frame(sweep_tbl))
}
cat("\n  Squair et al. report AUCC insensitive to k. If these columns move a lot,\n")
cat("  say so rather than quoting the k = 500 value alone.\n")

cat("\n================ HIGHEST AND LOWEST CELL TYPES ================\n")
for (cmp in unique(all_res$comparison)) {
  sub <- all_res[all_res$comparison == cmp, ][order(-aucc_ratio)]
  cat("\n", cmp, "\n", sep = "")
  show <- rbind(utils::head(sub, 5), utils::tail(sub, 5))
  print(as.data.frame(show[, .(ID, n_shared_genes,
                               aucc = round(aucc, 3),
                               null = round(aucc_null, 4),
                               ratio = round(aucc_ratio, 2),
                               same_sign = round(pct_same_sign_topk, 1),
                               spearman = round(spearman_signed, 3))]))
}

cat("\nFull per-cell-type table:", out, "\n")
