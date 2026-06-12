library(ggplot2)
library(stringr)
library(cowplot)
library(dplyr)
source("Unknown_Rscripts/Plots_theme.R")

W_CM <- 14   # cm
H_CM <- 16   # cm

dir.create(dirname(snakemake@output[[1]]), recursive = TRUE, showWarnings = FALSE)
tissue_specific <- read.csv("Analysis/Tissue_Specific_Space.csv")

# Top 5 most-recurring genes per tissue (genes appearing in ≥2 cell types)
top_genes_per_tissue <- lapply(unique(tissue_specific$Tissue), function(tis) {
  t <- as.data.frame(table(tissue_specific$gene[tissue_specific$Tissue == tis]))
  t <- t[order(t$Freq, decreasing = TRUE), ]
  t <- t[1:min(5, nrow(t)), ]
  unique(as.character(t$Var1[t$Freq > 1]))
})
names(top_genes_per_tissue) <- unique(tissue_specific$Tissue)

data_to_plot <- tissue_specific[
  tissue_specific$gene %in% unlist(top_genes_per_tissue)[!is.na(unlist(top_genes_per_tissue))], ]
data_to_plot <- data_to_plot[!is.na(data_to_plot$Tissue), ]

# ── Gene category annotation ──────────────────────────────────────────────────
# Based on known biology, not random: ECM/remodeling, immune regulation,
# metabolism, other. Uses gene-name patterns + a curated override list.
ecm_override   <- c("Adamtsl1","Adamtsl2","Adamtsl4","Adamts1","Adamts4",
                     "Adamts5","Col1a1","Col1a2","Col3a1","Col4a1","Col4a2",
                     "Col6a1","Col6a2","Col6a3","Fn1","Lama2","Lama4",
                     "Lamb1","Lamc1","Mmp2","Mmp3","Mmp9","Mmp14",
                     "Timp1","Timp2","Timp3","Lox","Loxl2","Postn",
                     "Thbs1","Thbs2","Vtn","Spp1","Sparc","Ecm1","Fbn1",
                     "Acp5","Apbb1ip")
immune_override <- c("Ccr7","Cd24a","C1s1","S100a8","Icam1","Il1b","Il6",
                     "Ccl2","Ccl3","Ccl4","Cxcl10","Cd68","Ptprc","Fcgr1",
                     "Cd163","Adgre1","C1qa","C1qb","C1qc")
metab_override  <- c("Adh1","Akr1c12","Atp10b","Atp2a3","Gcg","Mcr1",
                     "Fasn","Acaca","Dgat1","Dgat2","Lpl","Fabp4","Cpt1a",
                     "Acsl1","Acsl4","Hadha","Hadhb")

assign_category <- function(gene) {
  dplyr::case_when(
    gene %in% ecm_override                                     ~ "ECM /\nRemodeling",
    gene %in% immune_override                                  ~ "Immune\nregulation",
    gene %in% metab_override                                   ~ "Metabolism",
    grepl("^Col[0-9]|^Mmp|^Adamts|^Timp|^Lam[ab]", gene)     ~ "ECM /\nRemodeling",
    grepl("^Cd[0-9]|^Il[0-9]|^Ccl|^Ccr|^Cxcl|^S100", gene)  ~ "Immune\nregulation",
    grepl("^Atp[0-9]|^Slc[0-9]|^Adh|^Akr|^Fasn|Gcg", gene)  ~ "Metabolism",
    TRUE                                                       ~ "Other"
  )
}

data_to_plot$category <- assign_category(data_to_plot$gene)

# ── Ordering ──────────────────────────────────────────────────────────────────
cat_order <- c("ECM /\nRemodeling", "Immune\nregulation", "Metabolism", "Other")
data_to_plot$category <- factor(data_to_plot$category, levels = cat_order)

# Canonical tissue order grouped by biological system (matches S1)
TISSUE_ORDER <- c(
  "Heart_Atria", "Heart_Ventricles",
  "BAT", "GAT", "MAT", "SCAT",
  "Diaphragm", "Limb_Muscle",
  "Blood", "Marrow", "Bone", "Skeletal_Stem_Cells",
  "Myeloid_Forebrain", "Myeloid_Hippocampus", "Myeloid_Cerebellum",
  "Non-myeloid_Forebrain", "Non-myeloid_Hippocampus", "Non-myeloid_Cerebellum",
  "Large_Intestine", "Liver", "Pancreas",
  "Lung", "Eye"
)
present_tissues <- unique(data_to_plot$Tissue)
tissue_order    <- c(intersect(TISSUE_ORDER, present_tissues),
                     setdiff(present_tissues, TISSUE_ORDER))
data_to_plot$Tissue <- factor(data_to_plot$Tissue, levels = tissue_order)

data_to_plot <- data_to_plot %>%
  arrange(Tissue, category, gene)
data_to_plot$gene <- factor(data_to_plot$gene,
                             levels = unique(data_to_plot$gene))

data_to_plot$Tissue_label <- str_replace_all(as.character(data_to_plot$Tissue), "_", "\n")
data_to_plot$Tissue_label <- str_replace(data_to_plot$Tissue_label, "Myeloid",    "M.")
data_to_plot$Tissue_label <- str_replace(data_to_plot$Tissue_label, "Non-myeloid","Nm.")
data_to_plot$Tissue_label <- factor(data_to_plot$Tissue_label,
                                     levels = unique(data_to_plot$Tissue_label))
data_to_plot$Tissue_col  <- data_to_plot$Tissue_label
data_to_plot$Tissue_row  <- data_to_plot$Tissue_label  # copy for y-direction facet

# Category strip colors
cat_fill <- c("ECM /\nRemodeling" = "#fc8d59",
              "Immune\nregulation" = "#74c476",
              "Metabolism"         = "#9ecae1",
              "Other"              = "#bdbdbd")

# ── Plot ──────────────────────────────────────────────────────────────────────
plot <- ggplot(data_to_plot,
               aes(x = celltype, y = gene, fill = avg_log2FC.x)) +
  geom_tile(color = "white", linewidth = 0.2) +
  facet_grid(Tissue_row ~ Tissue_label,
             scales = "free", space = "free") +
  theme_mouseonaut() +
  theme(
    plot.title        = element_blank(),
    axis.title = element_text(size = 8),
    axis.text.x       = element_text(angle = 45, hjust = 1, size = 6),
    axis.text.y = element_text(size = 6, face = "italic"),
    strip.text.y      = element_text(angle = 0, size = 6),
    strip.text.x      = element_text(angle = 0, hjust = 0.5, size = 6),
    strip.background  = element_rect(fill = "gray95", color = "gray70"),
    legend.text       = element_text(size = 6),
    legend.key.size   = unit(2.5, "mm"),
    plot.margin       = margin(2, 3, 2, 2, "mm"),
    legend.position   = "bottom"
  ) +
  scale_fill_gradient2(low = "#4575b4", mid = "white", high = "#d73027",
                       midpoint = 0, name = "Mean log2(fold-change) (SPY)") +
  xlab("") + ylab("")

save_plot(snakemake@output[[1]], plot, width = W_CM, height = H_CM, units = "cm")
