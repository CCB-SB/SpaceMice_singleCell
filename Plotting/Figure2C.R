library(ggplot2)
library(cowplot)
library(ggrepel)
library(dplyr)
library(tidyr)
library(tibble)
library(stringr)

source("Unknown_Rscripts/Plots_theme.R")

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

degs_filtered <- degs_unfiltered[degs_unfiltered$comparison %in% c("HCvsLAR_4", "HCvsLAR_9"),]
#degs_filtered <- degs_filtered[abs(degs_filtered$avg_log2FC)>0.5,] #  &abs(degs_filtered$avg_log2FC)>0.5

degs_filtered$celltype_overview1 <- NA
degs_filtered$celltype_overview2 <- NA
for (name in unique(degs_filtered$celltype)){
  for (tissue in unique(degs_filtered$Tissue[degs_filtered$celltype == name])){
    degs_filtered$celltype_overview1[degs_filtered$celltype == name & degs_filtered$Tissue == tissue] <- celltype_overview$Overview_CellID[celltype_overview$CellOntology_Name == name & celltype_overview$tissue == tissue][1]
    degs_filtered$celltype_overview2[degs_filtered$celltype == name & degs_filtered$Tissue == tissue] <- celltype_overview$Overview2[celltype_overview$CellOntology_Name == name & celltype_overview$tissue == tissue][1]
  }
}
# Cell types not found in celltype_info_updated.csv → assign to "Others"
degs_filtered$celltype_overview2[is.na(degs_filtered$celltype_overview2) | degs_filtered$celltype_overview2 == ""] <- "Others"
degs_filtered$celltype_overview1[is.na(degs_filtered$celltype_overview1) | degs_filtered$celltype_overview1 == ""] <- "Others"

colors <- c("#fde0dd","#fcbba1","#fb6a4a","#ece7f2","#d0d1e6","#a6bddb","#74a9cf","#3690c0","#0570b0","#045a8d","#023858","#fa9fb5","#dd3497","#7a0177","#80cdc1","#636363","#969696")
names(colors) <- c("Skeletal muscle","Smooth muscle","Cardiac muscle cell","Connective tissue cell","Stem/Progenitor cell","Erythrocyte","Platelet","Epithelial cell","Dendritic cell","Plasma cell","Neuron","Endothelial cell","Glia cell","Immune Cell","Ciliated cell","Mixed Cluster","Others")

labels_names <- c(
  `HCvsLAR_4` = "SPY",
  `HCvsLAR_9` = "SPO"
)

freq_genes <- as.data.frame(degs_filtered %>% group_by(gene, celltype_overview2, comparison) %>% summarise(n= n()))
freq_genes <- freq_genes[freq_genes$n>5,]

# Counts of ribosomal / non-ribosomal genes to the right of the dashed line
# Threshold: more than N cell types per Cell Ontology group (per-category count)
PER_GROUP_THRESH <- 12
RIB_PAT <- "^Rp[sl][[:digit:]]|^Rplp[[:digit:]]|^Rpsa"

high_by_comp <- lapply(c("HCvsLAR_4", "HCvsLAR_9"), function(comp)
  unique(freq_genes$gene[freq_genes$comparison == comp & freq_genes$n > PER_GROUP_THRESH]))
names(high_by_comp) <- c("HCvsLAR_4", "HCvsLAR_9")

annot_hist <- do.call(rbind, lapply(names(high_by_comp), function(comp) {
  high   <- high_by_comp[[comp]]
  n_rib  <- sum(grepl(RIB_PAT, high))
  n_nrib <- length(high) - n_rib
  data.frame(comparison = comp,
             label = paste0(n_rib, " ribosomal", "\n", n_nrib, " non-ribosomal"),
             stringsAsFactors = FALSE)
}))

# Common non-ribosomal genes in BOTH SPY and SPO (for bracket annotation)
common_nonrib <- setdiff(
  intersect(high_by_comp[["HCvsLAR_4"]], high_by_comp[["HCvsLAR_9"]]),
  grep(RIB_PAT, union(high_by_comp[["HCvsLAR_4"]], high_by_comp[["HCvsLAR_9"]]), value = TRUE)
)
common_label <- if (length(common_nonrib) > 0) {
  paste0("Common\nnon-ribosomal:\n", paste(sort(common_nonrib), collapse = ", "))
} else {
  "Common\nnon-ribosomal:\n(none)"
}

# Also compute total counts for downstream text generation
freq_genes_all_early <- as.data.frame(degs_filtered %>% group_by(gene, comparison) %>% summarise(n = n(), .groups = "drop"))

plot <- ggplot(freq_genes, aes(x = n, fill = celltype_overview2, color = celltype_overview2))+
  geom_histogram(binwidth = 2, alpha = .3, width = .7)+ theme_mouseonaut()+
  geom_vline(xintercept = PER_GROUP_THRESH + 0.5, linetype = "dashed", color = "gray")+
  geom_text(data = annot_hist, aes(x = Inf, y = Inf, label = label),
            hjust = 1.1, vjust = 1.2, size = 6 / .pt, inherit.aes = FALSE) +
  xlab("No. of cell types\na gene is deregulated in")+ylab("Frequency")+
  labs(color = "Cell type\ncluster",fill = "Cell type\ncluster")+ scale_color_manual(values = colors)+
  scale_fill_manual(values = colors)+ scale_x_continuous(breaks= c(5, 10, 20, 40, 60))+
  facet_grid(comparison~., labeller = as_labeller(labels_names))+
  theme(strip.background = element_rect(color="black", fill="white" ))

# ── Right-side annotation panel: brace + common non-ribosomal gene list ────────
gene_str <- if (length(common_nonrib) > 0) {
  paste(sort(common_nonrib), collapse = "\n")
} else {
  "(none)"
}

genes_vec <- strsplit(gene_str, "\n")[[1]]
n_genes   <- length(genes_vec)
line_step <- 0.06   # tighter line spacing
# stack: header at top, then gene names below
header_y  <- 0.80
nonrib_y  <- header_y - line_step
gene_ys   <- nonrib_y - line_step * seq_len(n_genes)

# Draw thin } bracket with segments for precise height + thickness control
bx   <- 0.12   # x position of bracket vertical line
tick <- 0.08   # horizontal tick length
top  <- 0.93; bot <- 0.07; mid <- 0.5
lw   <- 0.4    # thin line weight

ann_panel <- ggplot() +
  # Vertical top half
  annotate("segment", x=bx, xend=bx, y=mid, yend=top, linewidth=lw, color="gray40") +
  # Vertical bottom half
  annotate("segment", x=bx, xend=bx, y=bot, yend=mid, linewidth=lw, color="gray40") +
  # Top tick ← (toward plot)
  annotate("segment", x=bx, xend=bx-tick, y=top, yend=top, linewidth=lw, color="gray40") +
  # Bottom tick ← (toward plot)
  annotate("segment", x=bx, xend=bx-tick, y=bot, yend=bot, linewidth=lw, color="gray40") +
  # Middle point → (toward text)
  annotate("segment", x=bx, xend=bx+tick, y=mid, yend=mid, linewidth=lw, color="gray40") +
  annotate("text", x = 0.35, y = header_y, label = "Common",
           hjust = 0, vjust = 0.5, size = 6 / .pt) +
  annotate("text", x = 0.35, y = nonrib_y, label = "non-ribosomal:",
           hjust = 0, vjust = 0.5, size = 6 / .pt) +
  annotate("text", x = 0.35, y = gene_ys,
           label = genes_vec,
           hjust = 0, vjust = 0.5, size = 5 / .pt, fontface = "italic") +
  theme_void() + xlim(0, 1) + ylim(0, 1)

combined <- plot_grid(plot, ann_panel, ncol = 2, rel_widths = c(1, 0.28))
save_plot(snakemake@output[[1]], combined, width = 10, height = 6, unit = "cm")

int_genes <- freq_genes[freq_genes$n >= 35,]
# Ribosomal 
rib_genes <-  int_genes[grep("Rp", int_genes$gene, fixed = T),]
length(rib_genes$gene[rib_genes$comparison == "HCvsLAR_4"])
length(rib_genes$gene[rib_genes$comparison == "HCvsLAR_9"])

nrib_genes <-  int_genes[!int_genes$gene %in% rib_genes$gene,]
length(nrib_genes$gene[nrib_genes$comparison == "HCvsLAR_4"])
length(nrib_genes$gene[nrib_genes$comparison == "HCvsLAR_9"])

intersect(nrib_genes$gene[nrib_genes$comparison == "HCvsLAR_4"],nrib_genes$gene[nrib_genes$comparison == "HCvsLAR_9"])

# For text
freq_genes_all <- as.data.frame(degs_filtered %>% group_by(gene, comparison) %>% summarise(n = n(), .groups = "drop"))
int_genes <- freq_genes_all[freq_genes_all$n >= 35,]

# young (SPY = HCvsLAR_4)
spy_genes    <- int_genes[int_genes$comparison == "HCvsLAR_4",]
spy_rib      <- spy_genes[grepl("^Rp", spy_genes$gene),]
spy_mt       <- spy_genes[grepl("^mt-", spy_genes$gene),]
spy_other    <- spy_genes[!grepl("^Rp", spy_genes$gene) & !grepl("^mt-", spy_genes$gene),]

# mature (SPO = HCvsLAR_9)
spo_genes    <- int_genes[int_genes$comparison == "HCvsLAR_9",]
spo_rib      <- spo_genes[grepl("^Rp", spo_genes$gene),]
spo_mt       <- spo_genes[grepl("^mt-", spo_genes$gene),]
spo_other    <- spo_genes[!grepl("^Rp", spo_genes$gene) & !grepl("^mt-", spo_genes$gene),]

# tissue counts per gene
tissue_counts <- degs_filtered %>%
  filter(gene %in% int_genes$gene) %>%
  group_by(gene, comparison) %>%
  summarise(n_tissues = n_distinct(Tissue), .groups = "drop")

spy_tissue <- tissue_counts[tissue_counts$comparison == "HCvsLAR_4",]
spo_tissue <- tissue_counts[tissue_counts$comparison == "HCvsLAR_9",]

common_other <- intersect(spy_other$gene, spo_other$gene)
cat("Common non-ribosomal/non-mt genes ≥35 cell types (SPY ∩ SPO):\n",
    paste(sort(common_other), collapse = ", "), "\n",
    "(n =", length(common_other), ")\n\n")

# sorted gene lists
fmt_genes <- function(df) paste(df %>% arrange(desc(n)) %>% pull(gene), collapse = ", ")

if (nrow(int_genes) == 0) {
  message("No genes deregulated in >=40 cell types for this DEG method — skipping text paragraph and heatmap")
  for (f in snakemake@output[2:length(snakemake@output)]) { pdf(f); plot.new(); title("No data available"); dev.off() }
  quit(save = "no", status = 0)
}

# ── print updated paragraph ──────────────────────────────────────────────────
cat(sprintf(
  "Spaceflight induced systemic gene expression changes. In young adult mice, %d genes (%s) were
deregulated across more than 40 cell types in %d to %d tissues. In mature adults, %s were also
deregulated in more than 40 cell types. These changes affected three gene categories: ribosomal
protein genes, mitochondrial respiratory chain genes, and non-ribosomal regulatory genes. Among
cell types grouped by Cell Ontology, immune cells and endothelial cells displayed most of these
systematically deregulated genes (Fig. 2C, Supplementary Fig. ...).
The most frequently deregulated non-ribosomal regulatory genes included %s. AY036118 and TPT1
regulate cell growth and proliferation(25, 26), Lars2 encodes a tRNA synthetase and Malat1 plays
a role in gene regulation(27). Mitochondrial respiratory chain genes deregulated in more than 40
cell types included %s in young adult mice and %s in mature mice, encoding subunits of ATP
synthase (mt-Atp8, mt-Atp6) and Complex I (mt-Nd3), suggesting spaceflight-induced mitochondrial
metabolic reprogramming. Ribosomal protein genes accounted for %d of %d recurrently deregulated
genes in young mice and %d out of %d in mature mice. The most frequently deregulated ribosomal
protein genes included %s in young adult mice and %s in mature mice (Fig. 2D). The systemic
deregulation of ribosomal protein and mitochondrial genes suggests stress responses, metabolic
shifts, and altered cellular signaling, possibly triggered by microgravity or increased radiation
exposure.\n",
  nrow(spy_genes),
  fmt_genes(spy_genes),
  min(spy_tissue$n_tissues),
  max(spy_tissue$n_tissues),
  fmt_genes(spo_other),
  fmt_genes(spy_other),
  fmt_genes(spy_mt),
  fmt_genes(spo_mt),
  nrow(spy_rib),
  nrow(spy_genes),
  nrow(spo_rib),
  nrow(spo_genes),
  fmt_genes(spy_rib),
  fmt_genes(spo_rib)
))


################################################################################

library(ComplexHeatmap)
library(circlize)

# get pseudobulk log2FC for the systemic genes (wilcox)
# Use the same per-group threshold as the histogram to include mixed up/down genes
systemic_genes_heatmap <- unique(c(
  high_by_comp[["HCvsLAR_4"]],
  high_by_comp[["HCvsLAR_9"]]
))
systemic_genes <- systemic_genes_heatmap

plot_data <- degs_filtered %>%
  filter(gene %in% systemic_genes) %>%
  mutate(row_label = paste(Tissue, celltype, sep = " | ")) %>%
  select(row_label, gene, avg_log2FC, comparison) %>%
  distinct()

make_heatmap <- function(data, all_rows, title = "") {
  
  # average duplicates before pivoting
  mat <- data %>%
    group_by(row_label, gene) %>%
    summarise(avg_log2FC = mean(avg_log2FC, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = gene, values_from = avg_log2FC) %>%
    as.data.frame()
  
  rownames(mat) <- mat$row_label
  mat$row_label <- NULL
  mat <- as.matrix(mat)
  
  # ensure all rows present
  missing_rows <- setdiff(all_rows, rownames(mat))
  if (length(missing_rows) > 0) {
    na_mat <- matrix(NA, nrow = length(missing_rows), ncol = ncol(mat),
                     dimnames = list(missing_rows, colnames(mat)))
    mat <- rbind(mat, na_mat)
  }
  mat <- mat[all_rows, , drop = FALSE]
  
  # order columns: regulatory | mt- | Rp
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
    ))
  )
  
  Heatmap(
    mat,
    col             = col_fun,
    top_annotation  = col_anno,
    na_col          = "grey90",
    row_names_gp    = gpar(fontsize = 7),
    column_names_gp = gpar(fontsize = 8),
    column_title    = title,
    cluster_rows    = TRUE,
    cluster_columns = FALSE,
    show_row_dend   = FALSE,
    clustering_distance_rows = function(m) {
      m[is.na(m)] <- 0
      dist(m)
    }
  )
}

# get union of all row labels across both comparisons
all_rows <- union(
  plot_data %>% filter(comparison == "HCvsLAR_4") %>% pull(row_label) %>% unique(),
  plot_data %>% filter(comparison == "HCvsLAR_9") %>% pull(row_label) %>% unique()
)

# expand each comparison to the full row set, filling missing with NA
expand_rows <- function(data, all_rows) {
  complete_rows <- data.frame(row_label = all_rows)
  data %>%
    right_join(complete_rows, by = "row_label")
}


spy_data <- plot_data %>% filter(comparison == "HCvsLAR_4") %>% 
  select(-comparison) %>% expand_rows(all_rows)
spo_data <- plot_data %>% filter(comparison == "HCvsLAR_9") %>% 
  select(-comparison) %>% expand_rows(all_rows)

spy_heat <- make_heatmap(spy_data, "Young adult (SPY)")
spo_heat <- make_heatmap(spo_data, "Mature adult (SPO)")
save_device_plot(snakemake@output[[2]], function() draw(spy_heat + spo_heat,
     column_title = "Systemic gene deregulation across tissues and cell types"), width = 12, height = 10)



