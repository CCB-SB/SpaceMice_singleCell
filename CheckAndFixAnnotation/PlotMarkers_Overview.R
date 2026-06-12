# ============================================================
# Marker validation dot plots — condensed to main cell types
# 1-2 markers per cell type, major populations only
# ============================================================

library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)

SEURAT_DIR <- "/local/s8frgran/Space_Mice_SingleCell/data/data/"
OUT_DIR    <- paste0(snakemake@output[[1]], "/")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Load abbreviation lookup
ct_info <- tryCatch(
  read.csv("/local/s8frgran/Space_Mice_SingleCell/Revision_Pipeline/Space_Mice_SingleCell/celltype_info_updated.csv",
           stringsAsFactors = FALSE),
  error = function(e) data.frame()
)
abbr_map <- if (nrow(ct_info) > 0 && "abbreviation" %in% names(ct_info))
  setNames(ct_info$abbreviation, ct_info$CellOntology_Name) else character(0)

abbrev <- function(x) ifelse(x %in% names(abbr_map), abbr_map[x], x)

# Returns list(plot = ggplot, df = data) so global limits can be computed
get_marker_dotplot <- function(marker_list, seurat,
                               column = "CellOntology_Name",
                               title = "",
                               scale_expr = FALSE,
                               exp_limits = NULL,   # shared color scale limits
                               pct_limits = c(0, 1) # shared size scale limits
                               ) {
  markers <- unique(unlist(marker_list))
  markers <- markers[markers %in% rownames(seurat)]

  data <- FetchData(seurat, vars = c(column, markers))
  data$cluster <- data[[column]]

  df <- data %>%
    pivot_longer(cols = all_of(markers), names_to = "gene", values_to = "expr") %>%
    group_by(cluster, gene) %>%
    summarise(avg.exp = mean(expr), pct.exp = mean(expr > 0), .groups = "drop")

  if (scale_expr) {
    df <- df %>%
      group_by(gene) %>%
      mutate(avg.exp = scale(avg.exp)[, 1]) %>%
      ungroup()
  }

  marker_df <- stack(marker_list)
  colnames(marker_df) <- c("gene", "marker_group")
  df <- merge(df, marker_df, by = "gene")

  cluster_top_group <- df %>%
    group_by(cluster, marker_group) %>%
    summarise(mean_exp = mean(avg.exp), .groups = "drop") %>%
    group_by(cluster) %>%
    slice_max(mean_exp, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    arrange(marker_group, desc(mean_exp))
  cluster_order <- cluster_top_group$cluster

  gene_top_cluster <- df %>%
    group_by(gene) %>%
    slice_max(avg.exp, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    mutate(cluster_rank = match(cluster, cluster_order)) %>%
    arrange(cluster_rank)
  gene_order <- unique(gene_top_cluster$gene)

  # Apply abbreviations — same abbreviation = same cell type (different spelling)
  df$cluster <- abbrev(as.character(df$cluster))

  # Re-aggregate: multiple spellings with the same abbreviation get merged
  df <- df %>%
    group_by(cluster, gene, marker_group) %>%
    summarise(avg.exp = mean(avg.exp), pct.exp = mean(pct.exp), .groups = "drop")

  cluster_order_abbr <- unique(abbrev(cluster_order))
  df$cluster <- factor(df$cluster, levels = cluster_order_abbr)
  df$gene    <- factor(df$gene, levels = gene_order)

  color_name <- if (scale_expr) "Avg. expr.\n(scaled)" else "Avg. expr."

  p <- ggplot(df, aes(x = cluster, y = gene)) +
    geom_point(aes(size = pct.exp, color = avg.exp)) +
    scale_color_gradient2(low = "lightblue", mid = "white",
                          high = "darkred", midpoint = 0,
                          name = color_name,
                          limits = exp_limits,
                          oob = scales::squish) +
    scale_size_continuous(name = "% expr.", range = c(0.1, 1.5),
                          limits = pct_limits) +
    theme_bw(base_size = 9) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
          axis.text.y = element_text(size = 7, face = "italic")) +
    labs(title = title, x = NULL, y = NULL)

  list(plot = p, df = df)
}

W_IN <- 7.25
H_IN <- 9.00

all_tissue_plots <- list()   # collect plots for combined S2 figure
all_tissue_dfs   <- list()   # collect data for global scale computation

save_plot <- function(result, name) {
  # result is list(plot, df) from get_marker_dotplot
  p  <- result$plot
  df <- result$df
  n_genes <- length(unique(df$gene))
  h <- min(H_IN, max(3, 1.0 + n_genes * 0.28))

  p_styled <- p + theme(
    plot.title       = element_blank(),
    axis.title       = element_text(size = 7),
    legend.text      = element_text(size = 6),
    legend.key.size  = unit(2.5, "mm"),
    plot.margin      = margin(2, 3, 2, 2, "mm")
  )
  ggsave(file.path(OUT_DIR, paste0(name, "_Dotplot.pdf")),
         p_styled, width = W_IN, height = h, limitsize = FALSE)
  message("Saved: ", name, " (", round(W_IN, 1), " x ", round(h, 1), " in)")

  # Store for combined figure (applied after global limits are known)
  all_tissue_plots[[name]] <<- p
  all_tissue_dfs[[name]]   <<- df
  invisible(p_styled)
}

save_umap <- function(seu, name, column = "CellOntology_Name") {
  # Remove cells with NA or empty labels before plotting
  keep <- !is.na(seu[[column]][, 1]) & seu[[column]][, 1] != "" &
    seu[[column]][, 1] != "to_delete"
  if (sum(keep) < ncol(seu)) {
    message("  Dropping ", sum(!keep), " unlabelled cells from UMAP: ", name)
    seu <- subset(seu, cells = colnames(seu)[keep])
  }
  p <- DimPlot(seu, reduction = "umap", group.by = column,
               label = TRUE, label.size = 2.5, repel = TRUE) +
    NoLegend() +
    theme(aspect.ratio = 1,
          plot.title = element_text(size = 9)) +
    labs(title = name)
  ggsave(file.path(OUT_DIR, paste0(name, "_UMAP.pdf")),
         p, width = 5, height = 5)
  message("Saved UMAP: ", name)
}

# ============================================================
# Adipose (BAT, GAT, MAT, SCAT)
# ============================================================
ml_adipose <- list(
  `Endothelial`  = c("Pecam1", "Cdh5"),
  `Macrophage`   = c("Adgre1", "C1qa"),
  `Pericyte`     = c("Rgs5", "Pdgfrb"),
  `Schwann`      = c("Mbp", "Sox10"),
  `Stem/Stroma`  = c("Pdgfra", "Cd34"),
  `T cell`       = c("Cd3e", "Cd8a"),
  `B cell`       = c("Cd79a", "Ms4a1"),
  `NK cell`      = c("Nkg7", "Klrb1c")
)
# Load and merge all four adipose depots
fat_tissues <- lapply(c("BAT", "GAT", "MAT", "SCAT"), function(t) {
  seu <- readRDS(file.path(SEURAT_DIR, t, "AnnotatedObject_cleaned_wAgeGroup.rds"))
  seu$depot <- t
  seu
})
seu_fat <- merge(fat_tissues[[1]], fat_tissues[-1])
rm(fat_tissues); gc()

p <- get_marker_dotplot(ml_adipose, seu_fat, title = "Adipose (BAT/GAT/MAT/SCAT)", scale_expr = TRUE)
save_plot(p, "Adipose_combined")
# UMAP plotted per depot (merged object has no UMAP)
for (depot in c("BAT", "GAT", "MAT", "SCAT")) {
  seu_depot <- readRDS(file.path(SEURAT_DIR, depot,
                                 "AnnotatedObject_cleaned_wAgeGroup.rds"))
  save_umap(seu_depot, paste0("Adipose_", depot))
  rm(seu_depot); gc()
}
rm(seu_fat); gc()

# ============================================================
# Blood
# ============================================================
ml_blood <- list(
  `B cell`      = c("Cd79a", "Ms4a1"),
  `Erythrocyte` = c("Hba-a1", "Gypa"),
  `Macrophage`  = c("Adgre1", "C1qa"),
  `Monocyte`    = c("Ly6c2", "Csf1r"),
  `Platelet`    = c("Pf4", "Gp1ba"),
  `T cell`      = c("Cd3e", "Cd8a")
)
seu <- readRDS(file.path(SEURAT_DIR, "Blood",
                         "AnnotatedObject_cleaned_wAgeGroup.rds"))
p <- get_marker_dotplot(ml_blood, seu, title = "Blood", scale_expr = TRUE)
save_plot(p, "Blood")
save_umap(seu, "Blood")
rm(seu); gc()

# ============================================================
# Bone + Skeletal Stem Cells
# ============================================================
ml_bone <- list(
  `B cell`           = c("Cd79a", "Ms4a1"),
  `Erythrocyte`      = c("Hba-a1", "Gypa"),
  `Granulocyte`      = c("S100a8", "Ly6g"),
  `Granulopoietic`   = c("Elane", "Mpo"),
  `Macrophage`       = c("Adgre1", "C1qa"),
  `Monocyte`         = c("Ly6c2", "Csf1r"),
  `Osteoblast`       = c("Runx2", "Sp7"),
  `Stem/Stroma`      = c("Lepr", "Pdgfra"),
  `Endothelial`      = c("Pecam1", "Cdh5"),
  `Pericyte`         = c("Rgs5", "Pdgfrb")
)
bone <- readRDS(file.path(SEURAT_DIR, "Bone",
                          "AnnotatedObject_cleaned_wAgeGroup.rds"))
ssc  <- readRDS(file.path(SEURAT_DIR, "Skeletal_Stem_Cells",
                          "AnnotatedObject_cleaned_wAgeGroup.rds"))
save_umap(bone, "Bone")
save_umap(ssc,  "Skeletal_Stem_Cells")
seu  <- merge(bone, ssc)
p <- get_marker_dotplot(ml_bone, seu, title = "Bone + Skeletal Stem Cells", scale_expr = TRUE)
save_plot(p, "Bone")
rm(bone, ssc, seu); gc()

# ============================================================
# Diaphragm
# ============================================================
ml_diaphragm <- list(
  `Endothelial`  = c("Pecam1", "Cdh5"),
  `Fast muscle`  = c("Myh2", "Tpm1"),
  `Slow muscle`  = c("Myh7", "Tpm3"),
  `Macrophage`   = c("Adgre1", "Cd163"),
  `Pericyte`     = c("Rgs5", "Notch3"),
  `Satellite`    = c("Pax7", "Myf5"),
  `Schwann`      = c("Mbp", "Prx"),
  `T cell`       = c("Cd3e", "Nkg7")
)
seu <- readRDS(file.path(SEURAT_DIR, "Diaphragm",
                         "AnnotatedObject_cleaned_wAgeGroup.rds"))
p <- get_marker_dotplot(ml_diaphragm, seu, title = "Diaphragm", scale_expr = TRUE)
save_plot(p, "Diaphragm")
save_umap(seu, "Diaphragm")
rm(seu); gc()

# ============================================================
# Eye
# ============================================================
ml_eye <- list(
  `Endothelial`   = c("Pecam1", "Prox1"),
  `Immune`        = c("Ptprc", "C1qa"),
  `Photoreceptor` = c("Rho", "Opn1sw"),
  `Bipolar`       = c("Vsx1", "Prkca"),
  `Ganglion`      = c("Rbpms", "Pou4f1"),
  `Mueller/Glia`  = c("Rlbp1", "Aqp4"),
  `RPE`           = c("Rpe65"),
  `Fibroblast`    = c("Col1a1", "Dcn"),
  `Lens`          = c("Cryaa", "Mip")
)
seu <- readRDS(file.path(SEURAT_DIR, "Eye",
                         "AnnotatedObject_cleaned_wAgeGroup.rds"))
p <- get_marker_dotplot(ml_eye, seu, title = "Eye", scale_expr = TRUE)
save_plot(p, "Eye")
save_umap(seu, "Eye")
rm(seu); gc()

# ============================================================
# Heart (Atria + Ventricles, same markers)
# ============================================================
ml_heart <- list(
  `Cardiomyocyte` = c("Tnni3", "Myh7"),
  `Endothelial`   = c("Pecam1", "Cdh5"),
  `Fibroblast`    = c("Dcn", "Col1a1"),
  `Immune`        = c("C1qa", "Ptprc"),
  `Smooth muscle` = c("Myh11", "Acta2")
)
for (tissue in c("Heart_Atria", "Heart_Ventricles")) {
  seu <- readRDS(file.path(SEURAT_DIR, tissue,
                           "AnnotatedObject_cleaned_wAgeGroup.rds"))
  p <- get_marker_dotplot(ml_heart, seu, title = tissue, scale_expr = TRUE)
  save_plot(p, tissue)
  save_umap(seu, tissue)
  rm(seu); gc()
}

# ============================================================
# Large Intestine
# ============================================================
ml_intestine <- list(
  `B cell`       = c("Cd79a", "Ms4a1"),
  `T cell`       = c("Cd3e", "Trac"),
  `NK cell`      = c("Nkg7", "Klrb1c"),
  `Enterocyte`   = c("Slc26a3", "Car1"),  # colon-specific; Fabp1 is small intestine
  `Goblet`       = c("Muc2", "Tff3"),
  `Stem/TA`      = c("Lgr5", "Mki67"),
  `Fibroblast`   = c("Col1a1", "Dcn"),
  `Enteroendo.`  = c("Chga", "Neurod1"),
  `Tuft`         = c("Dclk1", "Trpm5")
)
seu <- readRDS(file.path(SEURAT_DIR, "Large_Intestine",
                         "AnnotatedObject_cleaned_wAgeGroup.rds"))
p <- get_marker_dotplot(ml_intestine, seu, title = "Large Intestine", scale_expr = TRUE)
save_plot(p, "Large_Intestine")
save_umap(seu, "Large_Intestine")
rm(seu); gc()

# ============================================================
# Limb Muscle
# ============================================================
ml_muscle <- list(
  `Endothelial`  = c("Pecam1", "Cdh5"),
  `Fast muscle`  = c("Myh2", "Tpm1"),
  `Slow muscle`  = c("Myh7"),
  `Macrophage`   = c("Cd163", "Adgre1"),
  `Monocyte`     = c("Ly6c2", "Itgam"),
  `Pericyte`     = c("Rgs5", "Notch3"),
  `Satellite`    = c("Pax7", "Myf5"),
  `Schwann`      = c("Mbp", "Prx"),
  `T cell`       = c("Cd3e", "Cd8a"),
  `Treg`         = c("Foxp3", "Il2ra"),
  `NK cell`      = c("Nkg7", "Klrb1c"),
  `Tenocyte`     = c("Tnmd", "Scx")
)
seu <- readRDS(file.path(SEURAT_DIR, "Limb_Muscle",
                         "AnnotatedObject_cleaned_wAgeGroup.rds"))
p <- get_marker_dotplot(ml_muscle, seu, title = "Limb Muscle", scale_expr = TRUE)
save_plot(p, "Limb_Muscle")
save_umap(seu, "Limb_Muscle")
rm(seu); gc()

# ============================================================
# Lung
# ============================================================
ml_lung <- list(
  `AT1`           = c("Ager", "Pdpn"),
  `AT2`           = c("Sftpc", "Sftpb"),
  `Ciliated`      = c("Foxj1", "Ccdc153"),
  `Club`          = c("Scgb1a1", "Cyp2f2"),
  `Endothelial`   = c("Pecam1", "Cdh5"),
  `Fibroblast`    = c("Dcn", "Col1a1"),
  `Macrophage`    = c("Siglecf", "C1qa"),
  `Monocyte`      = c("Ly6c2", "Ccr2"),
  `Smooth muscle` = c("Myh11", "Acta2"),
  `T cell`        = c("Cd3e", "Trac"),
  `NK cell`       = c("Nkg7", "Klrb1c"),
  `B cell`        = c("Cd79a", "Ms4a1"),
  `Neutrophil`    = c("S100a8", "Ly6g"),
  `Pericyte`      = c("Notch3", "Pdgfrb")
)
seu <- readRDS(file.path(SEURAT_DIR, "Lung",
                         "AnnotatedObject_cleaned_wAgeGroup.rds"))
p <- get_marker_dotplot(ml_lung, seu, title = "Lung", scale_expr = TRUE)
save_plot(p, "Lung")
save_umap(seu, "Lung")
rm(seu); gc()

# ============================================================
# Liver
# ============================================================
ml_liver <- list(
  `Hepatocyte`        = c("Alb"),
  `Endothelial`       = c("Pecam1", "Cdh5"),
  `T cell`            = c("Cd3e", "Trac"),
  `T cell (prolif.)`  = c("Mki67", "Top2a"),
  `NKT-like`          = c("Nkg7", "Cd3e"),
  `Kupffer cell`      = c("Adgre1", "C1qa"),
  `Stellate`          = c("Rgs5"),
  `Plasma cell`       = c("Jchain", "Ighg1"),
  `Neutrophil`        = c("S100a8", "Ly6g"),
  `Monocyte`          = c("Ly6c2", "Csf1r"),
  `B cell`            = c("Cd79a", "Ms4a1"),
  `Erythrocyte`       = c("Hba-a1", "Gypa"),
  `pDC`               = c("Siglech", "Bst2"),
  `Inflammatory Mac`  = c("Il1b", "Ccl3"),
  `NK cell`           = c("Klrb1c", "Ncr1"),
  `BECs`              = c("Krt7", "Krt19")
)
seu <- readRDS(file.path(SEURAT_DIR, "Liver",
                         "AnnotatedObject_cleaned_wAgeGroup.rds"))
p <- get_marker_dotplot(ml_liver, seu, title = "Liver", scale_expr = TRUE)
save_plot(p, "Liver")
save_umap(seu, "Liver")
rm(seu); gc()

# ============================================================
# Bone Marrow
# ============================================================
ml_marrow <- list(
  `B cell`         = c("Cd79a", "Ms4a1"),
  `T/NK cell`      = c("Cd3e", "Nkg7"),
  `Erythroblast`   = c("Hba-a1", "Gypa"),
  `Granulocyte`    = c("S100a8", "Ly6g"),
  `Granulopoietic` = c("Elane", "Mpo"),
  `HPC`            = c("Cd34", "Kit"),
  `Monocyte`       = c("Ly6c2", "Csf1r")
)
seu <- readRDS(file.path(SEURAT_DIR, "Marrow",
                         "AnnotatedObject_cleaned_wAgeGroup.rds"))
p <- get_marker_dotplot(ml_marrow, seu, title = "Bone Marrow", scale_expr = TRUE)
save_plot(p, "Marrow")
save_umap(seu, "Marrow")
rm(seu); gc()

# ============================================================
# Myeloid Brain (Forebrain, Hippocampus, Cerebellum)
# ============================================================
ml_myeloid_brain <- list(
  `Microglia (homeo.)`    = c("P2ry12", "Tmem119"),
  `Microglia (act./DAM)`  = c("Trem2", "Apoe")
)
for (tissue in c("Myeloid_Forebrain", "Myeloid_Hippocampus",
                 "Myeloid_Cerebellum")) {
  seu <- readRDS(file.path(SEURAT_DIR, tissue,
                           "AnnotatedObject_cleaned_wAgeGroup.rds"))
  p <- get_marker_dotplot(ml_myeloid_brain, seu, title = tissue, scale_expr = TRUE)
  save_plot(p, tissue)
  save_umap(seu, tissue)
  rm(seu); gc()
}

# ============================================================
# Non-myeloid Forebrain
# ============================================================
ml_forebrain <- list(
  `Endothelial`      = c("Pecam1", "Cldn5"),
  `Excitatory`       = c("Slc17a7", "Camk2a"),
  `Choroid plexus`   = c("Ttr", "Folr1"),   # formerly mislabelled inhibitory interneuron
  `Astrocyte`        = c("Gfap", "Aqp4"),
  `Oligodendrocyte`  = c("Mbp", "Plp1"),
  `OPC`              = c("Pdgfra", "Olig2"),
  `Microglia`        = c("P2ry12", "Tmem119"),
  `Pericyte`         = c("Rgs5", "Notch3")
)
seu <- readRDS(file.path(SEURAT_DIR, "Non-myeloid_Forebrain",
                         "AnnotatedObject_cleaned_wAgeGroup.rds"))
p <- get_marker_dotplot(ml_forebrain, seu, title = "Non-myeloid Forebrain", scale_expr = TRUE)
save_plot(p, "Non-myeloid_Forebrain")
save_umap(seu, "Non-myeloid_Forebrain")
rm(seu); gc()

# ============================================================
# Non-myeloid Hippocampus
# ============================================================
ml_hippocampus <- list(
  `Endothelial`    = c("Pecam1", "Cldn5"),
  `Excitatory`     = c("Slc17a7", "Camk2a"),  # coarse — CA pyramidal + DG not resolved
  `Inhibitory`     = c("Gad1", "Gad2"),
  `Astrocyte`      = c("Gfap", "Aqp4"),
  `Oligodendrocyte`= c("Mbp", "Plp1"),
  `OPC`            = c("Pdgfra", "Olig2"),
  `Microglia`      = c("P2ry12", "Tmem119"),
  `Pericyte`       = c("Rgs5", "Notch3")
)
seu <- readRDS(file.path(SEURAT_DIR, "Non-myeloid_Hippocampus",
                         "AnnotatedObject_cleaned_wAgeGroup.rds"))
p <- get_marker_dotplot(ml_hippocampus, seu, title = "Non-myeloid Hippocampus", scale_expr = TRUE)
save_plot(p, "Non-myeloid_Hippocampus")
save_umap(seu, "Non-myeloid_Hippocampus")
rm(seu); gc()

# ============================================================
# Non-myeloid Cerebellum
# ============================================================
ml_cerebellum <- list(
  `Endothelial`    = c("Pecam1", "Cldn5"),
  `Granule`        = c("Gabra6", "Cbln3"),  # CL ID corrected from granulocyte
  `Bergmann`       = c("Gdf10", "Fabp7"),
  `Astrocyte`      = c("Gfap", "Aqp4"),
  `Oligodendrocyte`= c("Mbp", "Plp1"),
  `OPC`            = c("Pdgfra", "Olig2"),
  `Microglia`      = c("P2ry12", "Tmem119"),
  `Pericyte`       = c("Rgs5", "Notch3"),
  `MLI`            = c("Pvalb", "Sorcs3")
)
seu <- readRDS(file.path(SEURAT_DIR, "Non-myeloid_Cerebellum",
                         "AnnotatedObject_cleaned_wAgeGroup.rds"))
p <- get_marker_dotplot(ml_cerebellum, seu, title = "Non-myeloid Cerebellum", scale_expr = TRUE)
save_plot(p, "Non-myeloid_Cerebellum")
save_umap(seu, "Non-myeloid_Cerebellum")
rm(seu); gc()

# ============================================================
# Pancreas
# ============================================================
ml_pancreas <- list(
  `Acinar`       = c("Amy2b", "Cpa1"),
  `Alpha`        = c("Gcg", "Arx"),
  `Beta`         = c("Ins1", "Pdx1"),
  `Delta`        = c("Sst", "Hhex"),
  `PP cell`      = c("Ppy", "Cartpt"),
  `Ductal`       = c("Krt19", "Sox9"),
  `Stellate`     = c("Acta2", "Rgs5"),
  `Endothelial`  = c("Pecam1", "Cdh5"),
  `Macrophage`   = c("Adgre1", "C1qa"),
  `T cell`       = c("Cd3e", "Trac")
)
seu <- readRDS(file.path(SEURAT_DIR, "Pancreas",
                         "AnnotatedObject_cleaned_wAgeGroup.rds"))
p <- get_marker_dotplot(ml_pancreas, seu, title = "Pancreas", scale_expr = TRUE)
save_plot(p, "Pancreas")
save_umap(seu, "Pancreas")
rm(seu); gc()

message("\nAll dot plots saved to: ", normalizePath(OUT_DIR))

# ── Combined single-page figure (S2) with shared scale ────────────────────────
if (length(all_tissue_dfs) > 0) {
  library(patchwork)

  # Compute global expression limits across all tissues
  all_exp <- do.call(c, lapply(all_tissue_dfs, function(d) d$avg.exp))
  global_exp_lim <- c(
    max(-3, quantile(all_exp, 0.01, na.rm = TRUE)),
    min( 3, quantile(all_exp, 0.99, na.rm = TRUE))
  )
  # Make symmetric around 0
  global_exp_lim <- c(-max(abs(global_exp_lim)), max(abs(global_exp_lim)))
  message("Global expression limits: ", paste(round(global_exp_lim, 2), collapse = " to "))

  # Sort tissues by gene count descending so rows with most genes come first
  n_genes_per <- sapply(names(all_tissue_dfs), function(nm)
    length(unique(all_tissue_dfs[[nm]]$gene)))
  sorted_names <- names(sort(n_genes_per, decreasing = TRUE))

  # Rebuild plots with shared limits and compact styling for combined figure
  compact_plots <- lapply(sorted_names, function(nm) {
    p <- all_tissue_plots[[nm]]
    p + ggtitle(gsub("_", " ", nm)) +
      scale_color_gradient2(low = "lightblue", mid = "white", high = "darkred",
                            midpoint = 0, limits = global_exp_lim,
                            oob = scales::squish,
                            name = "Avg. expr.\n(scaled)") +
      scale_size_continuous(name = "% expr.", range = c(0.1, 1.5),
                            limits = c(0, 1)) +
      theme(plot.title      = element_text(size = 6, face = "bold", hjust = 0.5),
            axis.text.x     = element_text(angle = 45, hjust = 1, size = 4),
            axis.text.y     = element_text(size = 6, face = "italic"),
            legend.position = "none",
            plot.margin     = margin(1, 1, 1, 1, "mm"))
  })

  # Per-row heights proportional to max gene count in that row
  ncol_grid  <- 4
  n_panels   <- length(compact_plots)
  n_rows     <- ceiling(n_panels / ncol_grid)
  sorted_ng  <- n_genes_per[sorted_names]
  row_heights <- sapply(seq_len(n_rows), function(r) {
    idx <- seq((r - 1) * ncol_grid + 1, min(r * ncol_grid, n_panels))
    max(sorted_ng[idx])
  })

  combined <- wrap_plots(compact_plots, ncol = ncol_grid, guides = "collect") +
    plot_layout(heights = row_heights) &
    theme(legend.position = "bottom",
          legend.text     = element_text(size = 6),
          legend.key.size = unit(2.5, "mm"))

  combined_path <- file.path(OUT_DIR, "All_Tissues_Combined_Dotplot.pdf")
  ggsave(combined_path, combined, width = W_IN, height = H_IN, limitsize = FALSE)
  message("Combined figure saved to: ", combined_path)
}