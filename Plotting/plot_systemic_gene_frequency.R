library(ggplot2)
library(cowplot)
library(ggrepel)
library(dplyr)
library(tidyr)
library(tibble)
library(stringr)

source("Scripts/Functions/Plots_theme.R")

Tissues <- snakemake@params$tissues
deg_method <- snakemake@params$deg_method
celltype_column <- snakemake@params$celltype_column

celltype_overview <- read.csv("data/celltype_info_updated.csv")

degs_unfiltered <- NA
for (tissue in Tissues){
  degs <- read.csv(paste("Results/", tissue, "/DEGs/de_", deg_method, "_for_", celltype_column, "_FCandP_filtered.csv", sep = ""))
  if (nrow(degs) < 1) next
  degs$Tissue <- tissue
  if (is.na(degs_unfiltered)[1]) {degs_unfiltered <- degs} else {degs_unfiltered <- rbind(degs_unfiltered, degs)}
}
degs_unfiltered$comparison <- paste(degs_unfiltered$contrast, degs_unfiltered$subset_group, sep = "_")
degs_unfiltered$ID <- paste(degs_unfiltered$celltype, degs_unfiltered$Tissue, sep = " ")

is_pooled_spaceflight <- degs_unfiltered$contrast == "HCvsLAR" &
  (is.na(degs_unfiltered$subset_group) | degs_unfiltered$subset_group == "")
degs_filtered <- degs_unfiltered[is_pooled_spaceflight, ]

n_tissues_pooled <- length(unique(degs_filtered$Tissue))
message(sprintf("Pooled contrast: %d rows across %d tissues, %d cell types",
                nrow(degs_filtered), n_tissues_pooled,
                length(unique(paste(degs_filtered$celltype, degs_filtered$Tissue)))))
if (nrow(degs_filtered) == 0) {
  stop("No rows for the pooled contrast - check the subset_group column")
}

degs_filtered$celltype_overview1 <- NA
degs_filtered$celltype_overview2 <- NA
for (name in unique(degs_filtered$celltype)){
  for (tissue in unique(degs_filtered$Tissue[degs_filtered$celltype == name])){
    degs_filtered$celltype_overview1[degs_filtered$celltype == name & degs_filtered$Tissue == tissue] <- celltype_overview$Overview_CellID[celltype_overview$CellOntology_Name == name & celltype_overview$tissue == tissue][1]
    degs_filtered$celltype_overview2[degs_filtered$celltype == name & degs_filtered$Tissue == tissue] <- celltype_overview$Overview2[celltype_overview$CellOntology_Name == name & celltype_overview$tissue == tissue][1]
  }
}
degs_filtered$celltype_overview2[is.na(degs_filtered$celltype_overview2) | degs_filtered$celltype_overview2 == ""] <- "Others"
degs_filtered$celltype_overview1[is.na(degs_filtered$celltype_overview1) | degs_filtered$celltype_overview1 == ""] <- "Others"

TIE_LABEL <- "No single cluster"

colors <- c("#fde0dd","#fcbba1","#fb6a4a","#ece7f2","#d0d1e6","#a6bddb","#74a9cf","#3690c0","#0570b0","#045a8d","#023858","#fa9fb5","#dd3497","#7a0177","#80cdc1","#636363","#969696")
names(colors) <- c("Skeletal muscle","Smooth muscle","Cardiac muscle cell","Connective tissue cell","Stem/Progenitor cell","Erythrocyte","Platelet","Epithelial cell","Dendritic cell","Plasma cell","Neuron","Endothelial cell","Glia cell","Immune Cell","Ciliated cell","Mixed Cluster","Others")
colors[TIE_LABEL] <- "#d9d9d9"

RIB_PAT <- "^Rp[sl][[:digit:]]|^Rplp[[:digit:]]|^Rpsa"

freq_genes_all_early <- as.data.frame(degs_filtered %>%
  group_by(gene) %>% summarise(n = n(), .groups = "drop"))

dominant_cluster <- degs_filtered %>%
  count(gene, celltype_overview2, name = "n_cl") %>%
  group_by(gene) %>%
  arrange(desc(n_cl), .by_group = TRUE) %>%
  summarise(cluster = if (dplyr::n() > 1 && n_cl[1] == n_cl[2]) TIE_LABEL
                      else celltype_overview2[1],
            .groups = "drop")

HIST_FLOOR <- 6

freq_genes <- freq_genes_all_early %>%
  left_join(dominant_cluster, by = "gene") %>%
  mutate(celltype_overview2 = ifelse(is.na(cluster), "Others", cluster)) %>%
  filter(n >= HIST_FLOOR)
message(sprintf("histogram: %d genes with n >= %d, of %d DE genes overall",
                nrow(freq_genes), HIST_FLOOR, nrow(freq_genes_all_early)))

PER_GROUP_THRESH <- 10
SYSTEMIC_THRESH  <- 25

systemic_early <- freq_genes_all_early[freq_genes_all_early$n >= SYSTEMIC_THRESH, ]
n_rib_sys <- sum(grepl(RIB_PAT, systemic_early$gene))
n_mt_sys  <- sum(grepl("^mt-", systemic_early$gene))
n_oth_sys <- nrow(systemic_early) - n_rib_sys - n_mt_sys

annot_hist <- data.frame(
  label = sprintf("%d ribosomal genes\n %d mt- genes\n %d other genes",
                  nrow(systemic_early), SYSTEMIC_THRESH,
                  n_rib_sys, n_mt_sys, n_oth_sys),
  stringsAsFactors = FALSE)

high_nonrib <- sort(systemic_early$gene[!grepl(RIB_PAT, systemic_early$gene) &
                                        !grepl("^mt-", systemic_early$gene)])

plot <- ggplot(freq_genes, aes(x = n, fill = celltype_overview2, color = celltype_overview2))+
  geom_histogram(binwidth = 2, alpha = .3, width = .7)+ theme_mouseonaut()+
  geom_vline(xintercept = SYSTEMIC_THRESH - 0.5, linetype = "dashed", color = "gray")+
  geom_text(data = annot_hist, aes(x = Inf, y = Inf, label = label),
            hjust = 1.1, vjust = 1.2, size = 6 / .pt, inherit.aes = FALSE) +
  xlab("No. of cell types a gene is\ndifferentially expressed in")+ylab("Frequency")+
  labs(color = "Cell type\ncluster",fill = "Cell type\ncluster")+ scale_color_manual(values = colors)+
  scale_fill_manual(values = colors)+
  scale_x_continuous(breaks = seq(HIST_FLOOR, 30, by = 4))

gene_str <- if (length(high_nonrib) > 0) {
  paste(high_nonrib, collapse = "\n")
} else {
  "(none)"
}

genes_vec <- strsplit(gene_str, "\n")[[1]]
n_genes   <- length(genes_vec)
line_step <- 0.06
header_y  <- 0.80
nonrib_y  <- header_y - line_step
gene_ys   <- nonrib_y - line_step * seq_len(n_genes)

bx   <- 0.12
tick <- 0.08
top  <- 0.93; bot <- 0.07; mid <- 0.5
lw   <- 0.4

ann_panel <- ggplot() +
  annotate("segment", x=bx, xend=bx, y=mid, yend=top, linewidth=lw, color="gray40") +
  annotate("segment", x=bx, xend=bx, y=bot, yend=mid, linewidth=lw, color="gray40") +
  annotate("segment", x=bx, xend=bx-tick, y=top, yend=top, linewidth=lw, color="gray40") +
  annotate("segment", x=bx, xend=bx-tick, y=bot, yend=bot, linewidth=lw, color="gray40") +
  annotate("segment", x=bx, xend=bx+tick, y=mid, yend=mid, linewidth=lw, color="gray40") +
  annotate("text", x = 0.35, y = header_y, label = "Non-ribosomal",
           hjust = 0, vjust = 0.5, size = 6 / .pt) +
  annotate("text", x = 0.35, y = nonrib_y, label = "genes:",
           hjust = 0, vjust = 0.5, size = 6 / .pt) +
  annotate("text", x = 0.35, y = gene_ys,
           label = genes_vec,
           hjust = 0, vjust = 0.5, size = 5 / .pt, fontface = "italic") +
  theme_void() + xlim(0, 1) + ylim(0, 1)

save_plot(snakemake@output[[1]], plot, width = 7.5, height = 6, unit = "cm")
save_plot(snakemake@output$annot, ann_panel, width = 2.8, height = 6, unit = "cm")

int_genes <- freq_genes_all_early[freq_genes_all_early$n >= SYSTEMIC_THRESH,]

sys_rib   <- int_genes[grepl(RIB_PAT, int_genes$gene),]
sys_mt    <- int_genes[grepl("^mt-", int_genes$gene),]
sys_other <- int_genes[!grepl(RIB_PAT, int_genes$gene) & !grepl("^mt-", int_genes$gene),]

tissue_counts <- degs_filtered %>%
  filter(gene %in% int_genes$gene) %>%
  group_by(gene) %>%
  summarise(n_tissues = n_distinct(Tissue), .groups = "drop")

fmt_genes <- function(df) paste(df %>% arrange(desc(n)) %>% pull(gene), collapse = ", ")

if (nrow(int_genes) == 0) {
  message(sprintf(
    "No gene reaches %d cell types for this DEG method — skipping summary and heatmap",
    SYSTEMIC_THRESH))
  for (f in snakemake@output[2:length(snakemake@output)]) { pdf(f); plot.new(); title("No data available"); dev.off() }
  quit(save = "no", status = 0)
}

cat(sprintf("\n=== Fig. 2C/2D numbers (%s, pooled age-blocked contrast) ===\n",
            deg_method))
cat(sprintf("Recurrence threshold: gene DE in >= %d cell types\n", SYSTEMIC_THRESH))
cat(sprintf("  recurrently DE genes      : %d\n", nrow(int_genes)))
cat(sprintf("    ribosomal protein genes : %d\n", nrow(sys_rib)))
cat(sprintf("    mitochondrial (mt-)     : %d\n", nrow(sys_mt)))
cat(sprintf("    other                   : %d\n", nrow(sys_other)))
cat(sprintf("  tissue span               : %d to %d tissues\n",
            min(tissue_counts$n_tissues), max(tissue_counts$n_tissues)))
cat(sprintf("\n  ribosomal : %s\n", fmt_genes(sys_rib)))
cat(sprintf("  mt-       : %s\n", fmt_genes(sys_mt)))
cat(sprintf("  other     : %s\n", fmt_genes(sys_other)))

cat(sprintf("  non-ribosomal, non-mt     : %s\n",
            if (length(high_nonrib)) paste(high_nonrib, collapse = ", ") else "(none)"))

per_cluster <- degs_filtered %>%
  count(gene, celltype_overview2, name = "n_cl")
pc_high <- unique(per_cluster$gene[per_cluster$n_cl >= PER_GROUP_THRESH])
cat(sprintf("\n[diagnostic] per-cluster threshold >= %d cell types in one cluster\n",
            PER_GROUP_THRESH))
cat(sprintf("  genes selected            : %d (%d ribosomal, %d non-ribosomal)\n",
            length(pc_high), sum(grepl(RIB_PAT, pc_high)),
            sum(!grepl(RIB_PAT, pc_high))))
cat(sprintf("  overlap with the %d plotted: %d genes\n",
            nrow(systemic_early),
            length(intersect(pc_high, systemic_early$gene))))

cluster_tally <- degs_filtered %>%
  filter(gene %in% int_genes$gene) %>%
  group_by(celltype_overview2) %>%
  summarise(n_gene_celltype = n(),
            n_genes = n_distinct(gene), .groups = "drop") %>%
  arrange(desc(n_gene_celltype))
cat("\n  recurrent genes by Cell Ontology cluster:\n")
for (i in seq_len(nrow(cluster_tally))) {
  cat(sprintf("    %-28s %5d gene x cell-type pairs, %3d distinct genes\n",
              cluster_tally$celltype_overview2[i],
              cluster_tally$n_gene_celltype[i],
              cluster_tally$n_genes[i]))
}
cat("\n")

library(ComplexHeatmap)
library(circlize)

systemic_genes <- int_genes$gene

plot_data <- degs_filtered %>%
  filter(gene %in% systemic_genes) %>%
  mutate(row_label = paste(Tissue, celltype, sep = " | ")) %>%
  select(row_label, gene, avg_log2FC) %>%
  distinct()

PANEL_W  <- 7.25
PANEL_H  <- 6.04
FONT_PT  <- 6

make_heatmap <- function(data, all_rows) {

  mat <- data %>%
    group_by(row_label, gene) %>%
    summarise(avg_log2FC = mean(avg_log2FC, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = gene, values_from = avg_log2FC) %>%
    as.data.frame()
  
  rownames(mat) <- mat$row_label
  mat$row_label <- NULL
  mat <- as.matrix(mat)
  
  missing_rows <- setdiff(all_rows, rownames(mat))
  if (length(missing_rows) > 0) {
    na_mat <- matrix(NA, nrow = length(missing_rows), ncol = ncol(mat),
                     dimnames = list(missing_rows, colnames(mat)))
    mat <- rbind(mat, na_mat)
  }
  mat <- mat[all_rows, , drop = FALSE]
  
  col_order <- c(
    colnames(mat)[!grepl("^mt-|^Rp", colnames(mat))],
    colnames(mat)[grepl("^mt-", colnames(mat))],
    colnames(mat)[grepl("^Rp", colnames(mat))]
  )
  mat <- mat[, intersect(col_order, colnames(mat))]
  
  col_fun <- colorRamp2(c(-2, 0, 2), c("#2166ac", "white", "#d6604d"))
  
  gene_cat <- ifelse(grepl("^Rp", colnames(mat)), "Ribosomal",
                     ifelse(grepl("^mt-", colnames(mat)), "Mitochondrial", "Regulatory"))
  col_anno <- HeatmapAnnotation(
    Category = gene_cat,
    col = list(Category = c(
      "Ribosomal"     = "#8da0cb",
      "Mitochondrial" = "#fc8d62",
      "Regulatory"    = "#66c2a5"
    )),
    annotation_name_gp = gpar(fontsize = FONT_PT),
    annotation_legend_param = list(
      Category = list(title_gp  = gpar(fontsize = FONT_PT, fontface = "bold"),
                      labels_gp = gpar(fontsize = FONT_PT))
    )
  )

  Heatmap(
    mat,
    name            = "Mean log2FC",
    col             = col_fun,
    top_annotation  = col_anno,
    na_col          = "grey90",
    row_names_gp    = gpar(fontsize = FONT_PT),
    column_names_gp = gpar(fontsize = FONT_PT),
    heatmap_legend_param = list(
      title_gp  = gpar(fontsize = FONT_PT, fontface = "bold"),
      labels_gp = gpar(fontsize = FONT_PT)
    ),
    cluster_rows    = TRUE,
    cluster_columns = FALSE,
    show_row_dend   = FALSE,
    clustering_distance_rows = function(m) {
      m[is.na(m)] <- 0
      dist(m)
    }
  )
}

all_rows <- unique(plot_data$row_label)

pooled_heat <- make_heatmap(plot_data, all_rows)

save_device_plot(snakemake@output[[2]],
                 function() draw(pooled_heat, merge_legend = TRUE),
                 width = PANEL_W, height = PANEL_H)

