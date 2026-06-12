library(dplyr)
library(ggplot2)
library(lsa)
library(data.table)
library(stringr)

source("Unknown_Rscripts/Plots_theme.R")

Tissues         <- snakemake@params$tissues
deg_method      <- snakemake@params$deg_method
celltype_column <- snakemake@params$celltype_column

celltype_overview <- read.csv("data/Celltypes_Tissues.csv")

# Load all DEGs — both AGE (HC) and AGS (LAR) aging comparisons
degs_collected <- NULL
for (tissue in Tissues) {
  f <- paste0("Results/", tissue, "/DEGs/de_", deg_method, "_for_", celltype_column, ".csv")
  if (!file.exists(f)) next
  degs <- read.csv(f)
  if (nrow(degs) == 0) next
  degs$Tissue <- tissue
  degs_collected <- rbind(degs_collected, degs)
}

if (is.null(degs_collected) || nrow(degs_collected) == 0) {
  message("No DEG files found for Figure4G — writing placeholder")
  pdf(snakemake@output[[1]]); plot.new(); title("No data available"); dev.off()
  quit(save = "no", status = 0)
}

# Use AGS only (group_4vsgroup_9, LAR)
degs_collected <- degs_collected[degs_collected$contrast == "group_4vsgroup_9" &
                                   degs_collected$subset_group == "LAR", ]

if (nrow(degs_collected) == 0) {
  message("No group_4vsgroup_9 LAR data — writing placeholder")
  pdf(snakemake@output[[1]]); plot.new(); title("No AGS data available"); dev.off()
  quit(save = "no", status = 0)
}

degs_collected$celltype_overview1 <- unlist(sapply(
  seq_len(nrow(degs_collected)),
  function(x) celltype_overview$Overview[
    celltype_overview$CellOntology_Name == degs_collected$celltype[x] &
    celltype_overview$tissue            == degs_collected$Tissue[x]][1]
))
degs_collected$celltype_overview2 <- unlist(sapply(
  seq_len(nrow(degs_collected)),
  function(x) celltype_overview$Overview2[
    celltype_overview$CellOntology_Name == degs_collected$celltype[x] &
    celltype_overview$tissue            == degs_collected$Tissue[x]][1]
))

# Collapse CD4+/CD8+ T cell subtypes into "T cell" for grouping
degs_collected$celltype_overview1 <- ifelse(
  degs_collected$celltype_overview1 %in% c("CD4+ T cell", "CD8+ T cell", "CD8+ T cell/NK cell"),
  "T cell",
  degs_collected$celltype_overview1
)
# Skeletal muscle satellite cell maps to OV1='Stem cell' in some tissues but OV2='Muscle cell'
degs_collected$celltype_overview1 <- ifelse(
  degs_collected$celltype_overview1 == "Stem cell" & degs_collected$celltype_overview2 == "Muscle cell",
  "Muscle cell",
  degs_collected$celltype_overview1
)

degs_collected$Celltype_tissue <- paste(degs_collected$celltype, degs_collected$Tissue, sep = "~")

# Build gene-rank matrix from all aging DEGs
degs_matrix <- NULL
for (ct in unique(degs_collected$Celltype_tissue)) {
  sub <- degs_collected[degs_collected$Celltype_tissue == ct,
                        colnames(degs_collected) %in% c("avg_log2FC", "gene")]
  sub <- sub[!duplicated(sub$gene), ]
  if (nrow(sub) == 0) next
  sub$rank <- NA
  sub$rank[order(sub$avg_log2FC, decreasing = TRUE)] <- seq_len(nrow(sub))
  sub <- sub[, c("gene", "rank")]
  if (is.null(degs_matrix)) {
    degs_matrix <- sub; colnames(degs_matrix)[2] <- ct
  } else {
    degs_matrix <- merge(degs_matrix, sub, by = "gene", all = TRUE)
    colnames(degs_matrix)[ncol(degs_matrix)] <- ct
  }
}
degs_matrix[is.na(degs_matrix)] <- 0
degs_matrix <- as.matrix(degs_matrix[, -1])

if (ncol(degs_matrix) < 2) {
  message("Too few clusters for similarity — writing placeholder")
  pdf(snakemake@output[[1]]); plot.new(); title("Insufficient data"); dev.off()
  quit(save = "no", status = 0)
}

similarity <- cosine(degs_matrix)
message("Total clusters: ", ncol(similarity))

cell_info <- data.frame(
  celltype  = colnames(similarity),
  ct        = sapply(colnames(similarity), function(x) degs_collected$celltype[degs_collected$Celltype_tissue == x][1]),
  tissue    = sapply(colnames(similarity), function(x) degs_collected$Tissue[degs_collected$Celltype_tissue == x][1]),
  overview1 = sapply(colnames(similarity), function(x) degs_collected$celltype_overview1[degs_collected$Celltype_tissue == x][1]),
  overview2 = sapply(colnames(similarity), function(x) degs_collected$celltype_overview2[degs_collected$Celltype_tissue == x][1]),
  stringsAsFactors = FALSE
)

# Compute specificity score per cluster (methods eq. 2-5)
# similar(a,b) = 1 if cosine > 0.6, else 0  (eq. 2)
# CellSim  = mean(similar) to same overview1 group in other tissues   (eq. 3)
# TissueSim = mean(similar) to other overview1 groups in same tissue  (eq. 4)
# score = +CellSim if CellSim > TissueSim; -TissueSim if CellSim < TissueSim; 0 else (eq. 5)
similar_mat <- (similarity > 0.6) * 1
diag(similar_mat) <- NA

sim_no_diag <- similarity
diag(sim_no_diag) <- NA

spec_df <- do.call(rbind, lapply(seq_len(nrow(cell_info)), function(i) {
  ct_name   <- cell_info$ct[i]
  overview1 <- cell_info$overview1[i]
  tissue_i  <- cell_info$tissue[i]

  same_ct_idx  <- which(cell_info$overview1 == overview1 & cell_info$tissue != tissue_i)
  same_tis_idx <- which(cell_info$tissue == tissue_i & cell_info$overview1 != overview1)

  cell_sim   <- if (length(same_ct_idx)  > 0) mean(similar_mat[i, same_ct_idx], na.rm = TRUE) else NA_real_
  tissue_sim <- if (length(same_tis_idx) > 0) mean(similar_mat[i, same_tis_idx], na.rm = TRUE) else NA_real_
  max_spec   <- if (length(same_ct_idx)  > 0) max(sim_no_diag[i, same_ct_idx],  na.rm = TRUE) else NA_real_

  spec_score <- if (!is.na(cell_sim) && !is.na(tissue_sim)) {
    if      (cell_sim > tissue_sim) cell_sim
    else if (cell_sim < tissue_sim) -tissue_sim
    else 0
  } else NA_real_

  data.frame(
    celltype          = cell_info$celltype[i],
    ct                = ct_name,
    tissue            = tissue_i,
    overview1         = cell_info$overview1[i],
    overview2         = cell_info$overview2[i],
    cell_sim          = cell_sim,
    tissue_sim        = tissue_sim,
    specificity_score = spec_score,
    max_specificity   = max_spec,
    stringsAsFactors  = FALSE
  )
}))

spec_df <- spec_df[!is.na(spec_df$overview1) & spec_df$overview1 != "" &
                   !is.na(spec_df$overview2) & spec_df$overview2 != "", ]
spec_df <- spec_df[!is.na(spec_df$specificity_score) & !is.na(spec_df$max_specificity), ]

message("=== Similarity diagnostics (", nrow(spec_df), " clusters) ===")
message("CellSim  range: ", round(min(spec_df$cell_sim,   na.rm=TRUE),3), " – ",
        round(max(spec_df$cell_sim,   na.rm=TRUE),3),
        "  mean=", round(mean(spec_df$cell_sim,   na.rm=TRUE),3))
message("TissueSim range: ", round(min(spec_df$tissue_sim, na.rm=TRUE),3), " – ",
        round(max(spec_df$tissue_sim, na.rm=TRUE),3),
        "  mean=", round(mean(spec_df$tissue_sim, na.rm=TRUE),3))
message("Score positive (cell-type): ", sum(spec_df$specificity_score > 0, na.rm=TRUE),
        "  negative (tissue): ",         sum(spec_df$specificity_score < 0, na.rm=TRUE),
        "  zero: ",                       sum(spec_df$specificity_score == 0, na.rm=TRUE))
message("Per ct: CellSim vs TissueSim")
agg <- aggregate(cbind(cell_sim, tissue_sim) ~ ct, data=spec_df, FUN=mean, na.rm=TRUE)
print(agg[order(agg$cell_sim - agg$tissue_sim), ])

if (nrow(spec_df) == 0) {
  message("No specificity scores computed — writing placeholder")
  pdf(snakemake@output[[1]]); plot.new(); title("No specificity data available"); dev.off()
  quit(save = "no", status = 0)
}

# Cell types shown in original figure
KEEP_OVERVIEW1 <- c("T cell", "NK cell", "Macrophage", "Microglial cell",
                    "Endothelial cell", "Pericyte", "Pericyte/Stromal cell",
                    "Fibroblast", "Progenitor/Stem cell", "Stem cell",
                    "Epithelial cell", "Schwann cell", "Oligodendrocyte",
                    "Muscle cell", "Neuron")

# Keep individual clusters per overview1 × tissue (overlaid), larger dots drawn first (behind)
plot_df <- spec_df %>%
  filter(overview1 %in% KEEP_OVERVIEW1) %>%
  arrange(desc(max_specificity))

ov1_order <- plot_df %>%
  group_by(overview1) %>%
  summarise(mean_spec = mean(specificity_score, na.rm = TRUE), .groups = "drop") %>%
  arrange(mean_spec)
plot_df$overview1 <- factor(plot_df$overview1, levels = ov1_order$overview1)

ov2_order <- plot_df %>%
  group_by(overview2) %>%
  summarise(mean_spec = mean(specificity_score, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(mean_spec))
plot_df$overview2 <- factor(plot_df$overview2, levels = ov2_order$overview2)

plot_df$tissue <- str_replace_all(plot_df$tissue, "_", " ")
plot_df$tissue <- str_replace(plot_df$tissue, "Non-myeloid", "Nm.")
plot_df$tissue <- str_replace(plot_df$tissue, "Myeloid", "M.")

tis_order <- plot_df %>%
  group_by(tissue) %>%
  summarise(mean_spec = mean(specificity_score, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(mean_spec))
plot_df$tissue <- factor(plot_df$tissue, levels = tis_order$tissue)

lim <- max(abs(plot_df$specificity_score), na.rm = TRUE)
lim <- round(lim, 2)

plot <- ggplot(plot_df, aes(x = tissue, y = overview1,
                             size = max_specificity, fill = specificity_score)) +
  geom_point(shape = 21, stroke = 0.2, color = "gray40") +
  facet_grid(overview2 ~ ., scales = "free", space = "free") +
  scale_fill_gradientn(
    colours = c("#d73027", "white", "#4575b4"),
    limits  = c(-lim, lim),
    oob     = scales::squish
  ) +
  scale_size_continuous(range = c(0.5, 3)) +
  labs(x = "", y = "",
       fill = "Specificity-\nScore",
       size = "Max.\nSpecificity") +
  theme_mouseonaut() +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, size = 6),
    axis.text.y      = element_text(size = 6),
    strip.text       = element_blank(),
    strip.background = element_blank(),
    legend.text      = element_text(size = 6),
    legend.title     = element_text(size = 7),
    legend.key.size  = unit(2.5, "mm"),
    legend.position  = "right"
  )

save_plot(snakemake@output[[1]], plot, width = 10, height = 6, units = "cm")
