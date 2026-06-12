library(Seurat)
library(SoupX)
library(ggplot2)
library(cowplot)
library(Matrix)
library(stringr)

# ── Parameters ────────────────────────────────────────────────────────────────
sample_dir  <- snakemake@params$sample_dir   # path to CellRanger outs/ folder
tissue      <- snakemake@params$tissue
sample_name <- snakemake@params$sample_name

out_plot    <- snakemake@output$qc_plot      # PDF with QC violins
out_rds     <- snakemake@output$rds          # SoupX-corrected Seurat object
out_stats   <- snakemake@output$stats        # CSV with per-sample QC summary

# ── SoupX tissue-specific settings ────────────────────────────────────────────
# Returns list(genes, use_cluster) or NULL for automatic estimation
soupx_settings <- function(tissue) {
  switch(tissue,
    "Myeloid_Forebrain" = list(
      genes       = c("Cd74", "Jaml", "Mgl2"),
      use_cluster = FALSE
    ),
    "Skin" = list(
      genes       = c("Cd4", "Cd3d", "Cd3e", "Cd8a"),
      use_cluster = TRUE
    ),
    "Skeletal_Stem_Cells" = list(
      genes       = c("Igha","Ighg1","Ighg2b","Ighg3","Ighd","Ighe","Ighm",
                      "Iglc1","Iglc2","Iglc3","Iglc4","Igkc"),
      use_cluster = FALSE
    ),
    NULL   # all other tissues: automatic estimation
  )
}

# ── Load CellRanger matrices ───────────────────────────────────────────────────
filt_path <- file.path(sample_dir, "outs", "filtered_feature_bc_matrix")
raw_path  <- file.path(sample_dir, "outs", "raw_feature_bc_matrix")

if (!dir.exists(filt_path)) stop("filtered_feature_bc_matrix not found: ", filt_path)
if (!dir.exists(raw_path))  stop("raw_feature_bc_matrix not found: ", raw_path)

filt_mat <- Read10X(filt_path)
raw_mat  <- Read10X(raw_path)

# ── Run SoupX ─────────────────────────────────────────────────────────────────
sc <- SoupChannel(raw_mat, filt_mat)

settings <- soupx_settings(tissue)

if (is.null(settings)) {
  # Automatic: need cluster labels → run quick Seurat clustering
  message(sample_name, ": running automatic SoupX estimation")
  seurat_tmp <- CreateSeuratObject(filt_mat) %>%
    NormalizeData(verbose = FALSE) %>%
    FindVariableFeatures(verbose = FALSE) %>%
    ScaleData(verbose = FALSE) %>%
    RunPCA(verbose = FALSE) %>%
    FindNeighbors(verbose = FALSE) %>%
    FindClusters(resolution = 0.5, verbose = FALSE)

  clusters <- setNames(Idents(seurat_tmp), colnames(seurat_tmp))
  sc <- setClusters(sc, clusters)
  sc <- autoEstCont(sc, tfidfMin = 0.5, verbose = FALSE)

} else {
  message(sample_name, ": using marker genes for SoupX estimation")
  if (settings$use_cluster) {
    # Need clusters for useToEst
    seurat_tmp <- CreateSeuratObject(filt_mat) %>%
      NormalizeData(verbose = FALSE) %>%
      FindVariableFeatures(verbose = FALSE) %>%
      ScaleData(verbose = FALSE) %>%
      RunPCA(verbose = FALSE) %>%
      FindNeighbors(verbose = FALSE) %>%
      FindClusters(resolution = 0.5, verbose = FALSE)

    clusters <- setNames(Idents(seurat_tmp), colnames(seurat_tmp))
    sc <- setClusters(sc, clusters)
  }
  sc <- setContaminationFraction(
    sc,
    contFrac = tryCatch(
      estimateNonExpressingCells(sc, nonExpressedGeneList = list(SOUP = settings$genes),
                                  clusters = settings$use_cluster),
      error = function(e) {
        warning("estimateNonExpressingCells failed; using autoEstCont: ", conditionMessage(e))
        NULL
      }
    ) %||% {
      sc <- autoEstCont(sc, tfidfMin = 0.5, verbose = FALSE)
      sc$fit$rhoEst
    }
  )
}

contamination_frac <- sc$metaData$rho[1]
message(sprintf("%s: estimated contamination = %.1f%%", sample_name, contamination_frac * 100))

# Remove samples with >10% contamination
if (contamination_frac > 0.10) {
  message(sprintf("EXCLUDED: %s — contamination %.1f%% > 10%%", sample_name, contamination_frac * 100))
  write.csv(
    data.frame(sample = sample_name, tissue = tissue,
               contamination_pct = round(contamination_frac * 100, 2),
               excluded = TRUE, n_cells_before = ncol(filt_mat),
               n_cells_after = NA, n_features_median = NA,
               pct_mt_median = NA, note = "excluded: contamination > 10%"),
    out_stats, row.names = FALSE
  )
  # Write empty RDS so Snakemake output is satisfied
  saveRDS(NULL, out_rds)
  # Write minimal plot
  pdf(out_plot)
  plot(0, type = "n", axes = FALSE, xlab = "", ylab = "")
  text(0, 0, sprintf("EXCLUDED\n%s\ncontamination = %.1f%%", sample_name, contamination_frac * 100),
       cex = 1.5, col = "red")
  dev.off()
  quit(save = "no", status = 0)
}

# Adjust counts
adj_mat <- adjustCounts(sc, roundToInt = TRUE, verbose = FALSE)

# ── Build Seurat object & compute QC metrics ───────────────────────────────────
seurat <- CreateSeuratObject(adj_mat, project = sample_name, min.cells = 0, min.features = 0)
seurat[["percent.mt"]] <- PercentageFeatureSet(seurat, pattern = "^mt-")

n_before <- ncol(seurat)

# ── QC Violin plots (BEFORE filtering, with threshold lines) ──────────────────
plot_df <- seurat@meta.data
plot_df$sample <- sample_name

make_vln <- function(y, ylab, threshold_lo = NULL, threshold_hi = NULL,
                     log_scale = FALSE) {
  p <- ggplot(plot_df, aes(x = sample, y = .data[[y]])) +
    geom_violin(fill = "#a6bddb", color = NA, alpha = 0.8) +
    geom_jitter(width = 0.2, size = 0.3, alpha = 0.15, color = "gray30") +
    theme_classic(base_size = 8) +
    xlab("") + ylab(ylab) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  if (!is.null(threshold_lo))
    p <- p + geom_hline(yintercept = threshold_lo, linetype = "dashed",
                        color = "#d73027", linewidth = 0.5)
  if (!is.null(threshold_hi))
    p <- p + geom_hline(yintercept = threshold_hi, linetype = "dashed",
                        color = "#d73027", linewidth = 0.5)
  if (log_scale) p <- p + scale_y_log10()
  p
}

p_ncount  <- make_vln("nCount_RNA",   "nCount (UMIs)",     log_scale = TRUE)
p_nfeat   <- make_vln("nFeature_RNA", "nFeature (genes)",  threshold_lo = 200,
                       threshold_hi = 2500)
p_mt      <- make_vln("percent.mt",   "% mitochondrial RNA", threshold_hi = 5)

title_str <- sprintf("%s | %s\ncontamination: %.1f%%  |  cells before QC: %s",
                     sample_name, tissue, contamination_frac * 100,
                     format(n_before, big.mark = ","))

plot_out <- plot_grid(
  ggdraw() + draw_label(title_str, size = 9, hjust = 0, x = 0.02),
  plot_grid(p_ncount, p_nfeat, p_mt, nrow = 1),
  ncol = 1, rel_heights = c(0.12, 1)
)

ggsave(out_plot, plot_out, width = 10, height = 5, units = "cm")

# ── Apply QC filters ──────────────────────────────────────────────────────────
seurat <- subset(seurat,
                 subset = nFeature_RNA >= 200 &
                          nFeature_RNA <= 2500 &
                          percent.mt   <  5)

n_after <- ncol(seurat)
message(sprintf("%s: %d → %d cells after QC filters", sample_name, n_before, n_after))

# Remove samples with fewer than 50 cells
if (n_after < 50) {
  message(sprintf("EXCLUDED: %s — only %d cells after QC", sample_name, n_after))
  saveRDS(NULL, out_rds)
  write.csv(
    data.frame(sample = sample_name, tissue = tissue,
               contamination_pct = round(contamination_frac * 100, 2),
               excluded = TRUE, n_cells_before = n_before,
               n_cells_after = n_after, n_features_median = NA,
               pct_mt_median = NA, note = "excluded: <50 cells after QC"),
    out_stats, row.names = FALSE
  )
  quit(save = "no", status = 0)
}

# ── Save ───────────────────────────────────────────────────────────────────────
saveRDS(seurat, out_rds)

write.csv(
  data.frame(
    sample             = sample_name,
    tissue             = tissue,
    contamination_pct  = round(contamination_frac * 100, 2),
    excluded           = FALSE,
    n_cells_before     = n_before,
    n_cells_after      = n_after,
    pct_removed        = round(100 * (1 - n_after / n_before), 1),
    n_features_median  = round(median(seurat$nFeature_RNA)),
    n_count_median     = round(median(seurat$nCount_RNA)),
    pct_mt_median      = round(median(seurat$percent.mt), 2),
    note               = "passed QC"
  ),
  out_stats, row.names = FALSE
)
