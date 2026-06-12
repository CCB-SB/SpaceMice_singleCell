### Pathway Heatmaps for Aging in Space/Earth (AGE & AGS)
# Fig 4b and Supp Fig 4

library(ComplexHeatmap)
library(circlize)
library(viridis)
library(dplyr)
library(data.table)
library(stringr)

source("Unknown_Rscripts/Plots_theme.R")

# Match Figure 2E viridis(4): Ribosome, Immune, Migration/Membrane, Extracellular
v4 <- viridis::viridis(4)
pw_cat_colors <- c(
  "Ribosome/Translation" = v4[1],
  "Immune"               = v4[2],
  "Membrane/Vesicle"     = v4[3],
  "Extracellular/Matrix" = v4[4],
  "Metabolism"           = "grey60",
  "Other"                = "grey85"
)

cat_legend <- Legend(
  labels    = str_wrap(names(pw_cat_colors), 12),
  legend_gp = gpar(fill = pw_cat_colors),
  title     = "Category",
  type      = "points",
  pch       = 21,
  size      = unit(2, "mm"),
  labels_gp = gpar(fontsize = 6)
)

colors_df <- read.csv("data/colors.csv")
color_v <- colors_df$Color
names(color_v) <- colors_df$ID

df_to_matrix <- function(df, x_col, y_col, data_col){
  data <- sapply(unique(df[[x_col]]), function(x) sapply(unique(df[[y_col]]), function(y) {
    ret <- as.numeric(as.character(df[[data_col]][df[[x_col]]==x & df[[y_col]]==y][1]))
    if(is.na(ret)[1]){ret = 0}
    ret
  }
  ))
  return(data)
}

W_CM      <- 14   # compact version (Figure 2)
W_CM_FULL <- 18.4 # full-width S5 supplement figure

# Broad cell type group assignment (for compact color bar)
ct_group_colors <- c(
  "Immune"       = "#7a0177",
  "Endothelial"  = "#fa9fb5",
  "Epithelial"   = "#3690c0",
  "Stem/Prog."   = "#d0d1e6",
  "Muscle"       = "#fb6a4a",
  "Glia"         = "#dd3497",
  "Other"        = "grey80"
)

assign_ct_group <- function(ct_names) {
  dplyr::case_when(
    grepl("T cell|B cell|macrophage|monocyte|neutrophil|NK|dendritic|plasma|granulocyte|immune|lymphocyte|mast",
          ct_names, ignore.case = TRUE) ~ "Immune",
    grepl("endothel", ct_names, ignore.case = TRUE) ~ "Endothelial",
    grepl("epithelial|pneumocyte|hepatocyte|keratinocyte", ct_names, ignore.case = TRUE) ~ "Epithelial",
    grepl("fibroblast|stromal|mesenchymal|stem|progenitor", ct_names, ignore.case = TRUE) ~ "Stem/Prog.",
    grepl("muscle|cardiomyocyte|myocyte", ct_names, ignore.case = TRUE) ~ "Muscle",
    grepl("neuron|astrocyte|microglia|oligodendro|glia|schwann", ct_names, ignore.case = TRUE) ~ "Glia",
    TRUE ~ "Other"
  )
}

plot_heatmap <- function(dtp, lim, title = "", row_keep = NULL, compact = FALSE, show_col_names = FALSE){
  df <- df_to_matrix(dtp, "term", "celltypeTissue", "color")
  mat <- t(as.matrix(df))
  if (is.null(row_keep)) {
    mat <- mat[rowSums(mat != 0) > 10, colSums(mat != 0) > 20, drop = FALSE]
  } else {
    # pad/align to a given row universe
    missing_rows <- setdiff(row_keep, rownames(mat))
    if (length(missing_rows) > 0) {
      pad <- matrix(0, nrow = length(missing_rows), ncol = ncol(mat),
                    dimnames = list(missing_rows, colnames(mat)))
      mat <- rbind(mat, pad)
    }
    mat <- mat[row_keep, colSums(mat != 0) > 20, drop = FALSE]
  }
  if (nrow(mat) < 2 || ncol(mat) < 2) return(NULL)

  a <- color_v[unique(sub('.*~', '', colnames(mat)))]
  ht_col <- colorRamp2(c(-lim, 0, lim), c("#4575b4", "white", "#d73027"))
  colors_tissue <- structure(as.data.frame(a)$a, names = rownames(as.data.frame(a)))

  # Clean pathway labels: remove GO prefix in all formats, fix underscores/case
  rownames(mat) <- gsub("^GO[A-Z]+_", "", rownames(mat))              # GOBP_, GOCC_, GOMF_
  rownames(mat) <- gsub("^G[po][a-zA-Z]+[_ ]+", "", rownames(mat))    # Gpbp_, Gocc_, etc.
  rownames(mat) <- gsub("^GO:[0-9]+\\s*", "", rownames(mat))           # GO:0000123
  rownames(mat) <- gsub("_", " ", rownames(mat))
  rownames(mat) <- paste0(toupper(substr(rownames(mat), 1, 1)),
                           tolower(substr(rownames(mat), 2, nchar(rownames(mat)))))
  rownames(mat) <- sub('Nonsense Mediated Decay \\(NMD\\)', 'NMD', rownames(mat))
  rownames(mat) <- sub('Exon Junction Complex \\(EJC\\)', 'EJC', rownames(mat))
  rownames(mat) <- sub("SRP-dependent cotranslational", "SRP-dep. cotransl.", rownames(mat))
  rownames(mat) <- sub("L13a-mediated translational silencing of Ceruloplasmin expression", "Silencing of Ceruloplasmin expr. (L13a-med)", rownames(mat))
  rownames(mat) <- sub("Major pathway of rRNA processing in the nucleolus and cytosol", "rRNA processing in the nucleolus and cytosol", rownames(mat))
  rownames(mat) <- sub("GTP hydrolysis and joining of the 60S ribosomal subunit", "GTP hydrolysis & joining of 60S ribosomal subunit", rownames(mat))
  rownames(mat) <- sub("Formation of the ternary complex, and subsequently, the 43S complex", "Formation of ternary complex and 43S complex", rownames(mat))

  pw_cat <- rep("Other", nrow(mat))
  pw_cat[grepl("ribosom|translation|SRP-dep|NMD|EJC|43S|60S|rRNA|eIF|tRNA|ceruloplasmin|ternary complex", rownames(mat), ignore.case = TRUE)] <- "Ribosome/Translation"
  pw_cat[grepl("extracellular|matrix|collagen|fibronectin|basement", rownames(mat), ignore.case = TRUE)] <- "Extracellular/Matrix"
  pw_cat[grepl("membrane|vesicle|lysosom|endosom|trafficking|golgi", rownames(mat), ignore.case = TRUE)] <- "Membrane/Vesicle"
  pw_cat[grepl("immune|cytokine|interleukin|interferon|complement|innate|adaptive", rownames(mat), ignore.case = TRUE)] <- "Immune"
  pw_cat[grepl("metabol|glycolysis|OXPHOS|mitochondri|TCA|fatty acid|lipid", rownames(mat), ignore.case = TRUE)] <- "Metabolism"

  column_ha <- HeatmapAnnotation(
    Category = anno_simple(
      pw_cat,
      col     = setNames(rep("white", length(pw_cat_colors)), names(pw_cat_colors)),
      gp      = gpar(col = NA),
      pch     = 21,
      pt_size = unit(2, "mm"),
      pt_gp   = gpar(fill = pw_cat_colors[pw_cat], col = pw_cat_colors[pw_cat])
    ),
    annotation_name_side = "left",
    show_legend = FALSE
  )

  n_uniq_col <- nrow(unique(mat))
  n_uniq_row <- nrow(unique(t(mat)))
  col_k <- max(1, min(3, n_uniq_col - 1))
  row_k <- max(1, min(4, n_uniq_row - 1))

  ct_names  <- sub('~.*', '', colnames(mat))
  ct_groups <- assign_ct_group(ct_names)

  left_annot <- if (compact) {
    rowAnnotation(
      Tissue    = sub('.*~', '', colnames(mat)),
      CellGroup = ct_groups,
      col = list(
        Tissue    = colors_tissue,
        CellGroup = ct_group_colors
      ),
      show_legend          = FALSE,
      annotation_name_side = "top",
      annotation_name_gp   = gpar(fontsize = 6)
    )
  } else {
    rowAnnotation(
      Tissue = sub('.*~', '', colnames(mat)),
      col    = list(Tissue = colors_tissue),
      show_legend          = FALSE,
      annotation_name_side = "top",
      annotation_name_gp   = gpar(fontsize = 7)
    )
  }

  set.seed(20)
  plot <- ComplexHeatmap::Heatmap(
    t(mat),
    name              = "Signed\n-log10(q)",
    column_title      = rep("", col_k),
    row_title         = rep("", row_k),
    row_names_side    = "left",
    col               = ht_col,
    bottom_annotation = column_ha,
    show_column_names = show_col_names,
    column_names_rot  = 45,
    column_names_gp   = gpar(fontsize = if (show_col_names) 5 else 7),
    show_row_names    = !compact,
    left_annotation   = left_annot,
    row_labels        = sub("\n", "", ct_names),
    column_km         = col_k,
    row_km            = row_k,
    show_row_dend     = FALSE,
    show_column_dend  = FALSE,
    row_names_gp      = gpar(fontsize = 6),
    row_title_gp      = gpar(fontsize = 7),
    column_title_gp   = gpar(fontsize = 7),
    heatmap_legend_param = list(
      title_gp  = gpar(fontsize = 7),
      labels_gp = gpar(fontsize = 7)
    )
  )
  plot
}


Tissues <- snakemake@params$tissues
gene_sets <- snakemake@params$gene_sets
direction <- snakemake@params$direction
rank_method <- snakemake@params$rank_method
deg_method <- snakemake@params$deg_method
celltype_column <- snakemake@params$celltype_column
pw_collected <- NA

for (tissue in Tissues){
  f <- paste("Results/", tissue, "/Pathways/pathways_", deg_method, "_for_", celltype_column, "_preranked_", rank_method, "_", gene_sets, "_", direction, ".csv", sep = "")
  if (!file.exists(f)) next
  pw <- read.csv(f)
  if (nrow(pw) < 1) next
  pw$Tissue <- tissue
  if (is.na(pw_collected)[1]) {pw_collected <- pw} else {pw_collected <- rbind(pw_collected, pw)}
}
if (is.na(pw_collected)[1]) {
  message("No pathway files found for FigureS2_2F — writing placeholder outputs")
  for (f in unlist(snakemake@output)) { pdf(f); plot.new(); title("No data available"); dev.off() }
  quit(save = "no", status = 0)
}
pw_collected$contrast <- str_replace(pw_collected$comparison, "__.*", "")
pw_collected$subset_group <- str_replace(pw_collected$comparison, ".*__", "")

pw_collected <- pw_collected[pw_collected$fdr.q.val < 0.05,]

# Match original: select pathways by frequency (count of cell types across both conditions)
pw_count <- pw_collected %>%
  group_by(term, contrast, subset_group) %>%
  summarise(PW_count = n(), .groups = "drop")

pw_count_gr1 <- pw_count[pw_count$contrast == "HCvsLAR" & pw_count$subset_group == "4", ]
pw_count_gr2 <- pw_count[pw_count$contrast == "HCvsLAR" & pw_count$subset_group == "9", ]

# Greedy gene-overlap deduplication: drop a pathway if Jaccard with any already-kept
# pathway exceeds max_jaccard. Input must be sorted by descending priority.
remove_redundant <- function(pathway_names, pw_df, name_col = "term", max_jaccard = 0.5) {
  gene_sets <- lapply(pathway_names, function(pw) {
    genes_str <- pw_df$lead_genes[pw_df[[name_col]] == pw]
    unique(unlist(strsplit(genes_str[!is.na(genes_str) & genes_str != ""], ";")))
  })
  names(gene_sets) <- pathway_names
  kept <- character(0)
  for (pw in pathway_names) {
    gs <- gene_sets[[pw]]
    if (length(gs) == 0) { kept <- c(kept, pw); next }
    redundant <- any(sapply(kept, function(k) {
      gk <- gene_sets[[k]]
      if (length(gk) == 0) return(FALSE)
      length(intersect(gs, gk)) / length(union(gs, gk)) > max_jaccard
    }))
    if (!redundant) kept <- c(kept, pw)
  }
  kept
}

# Top pathways selected independently per condition, then deduplicated by gene overlap
spy_sorted <- pw_count_gr1[order(-pw_count_gr1$PW_count), ]
top_spy <- remove_redundant(spy_sorted$term[spy_sorted$PW_count > 30], pw_collected, "term")

spo_sorted <- pw_count_gr2[order(-pw_count_gr2$PW_count), ]
top_spo <- remove_redundant(spo_sorted$term[spo_sorted$PW_count > 30], pw_collected, "term")

prep_dtp <- function(subset_grp, pathway_names) {
  d <- pw_collected[pw_collected$term %in% pathway_names &
                    pw_collected$contrast == "HCvsLAR" &
                    pw_collected$subset_group == subset_grp, ]
  d$celltypeTissue <- paste(d$celltype, d$Tissue, sep = "~")
  d$fdr.q.val[d$fdr.q.val < 10^-20] <- 10^-20
  d$color <- -log10(d$fdr.q.val) * ifelse(d$direction == "up", 1, -1)
  d
}

dtp_spy <- prep_dtp("4", top_spy)
dtp_spo <- prep_dtp("9", top_spo)

# Shared adaptive color limit from actual data (95th percentile, min 3)
lim <- ceiling(max(3, quantile(abs(c(dtp_spy$color, dtp_spo$color)), 0.95, na.rm = TRUE)))

res1      <- plot_heatmap(dtp_spy, lim, compact = FALSE)                          # SPY: supplement
res2      <- plot_heatmap(dtp_spo, lim, compact = FALSE)                          # SPO: with row labels for Figure 2
res2_full <- plot_heatmap(dtp_spo, lim, compact = FALSE)                          # SPO: full labels (supplement)
res1_s5   <- plot_heatmap(dtp_spy, lim, compact = FALSE, show_col_names = TRUE)   # S5: full pathway x-labels
res2_s5   <- plot_heatmap(dtp_spo, lim, compact = FALSE, show_col_names = TRUE)   # S5: full pathway x-labels

# Output 1: SPY heatmap — full labels, supplement
if (is.null(res1)) {
  pdf(snakemake@output[[1]]); plot.new(); title("No data available"); dev.off()
} else {
  save_device_plot(snakemake@output[[1]], function() {
    draw(res1, padding = unit(c(4, 4, 2, 2), "mm"),
         annotation_legend_list = list(cat_legend), merge_legend = TRUE)
  }, width = W_CM / 2.54, height = W_CM / 2.54)
}

# Output 2: SPO heatmap — compact (color bar only), Figure 2
if (is.null(res2)) {
  pdf(snakemake@output[[2]]); plot.new(); title("No data available"); dev.off()
} else {
  save_device_plot(snakemake@output[[2]], function() {
    draw(res2, padding = unit(c(4, 4, 2, 2), "mm"),
         annotation_legend_list = list(cat_legend), merge_legend = TRUE)
  }, width = W_CM_FULL * 0.8 / 2.54, height = W_CM*0.8 / 2.54)
}


# Output 4: SPY + SPO side-by-side, full width, all labels — separate supplement figure
if (length(snakemake@output) >= 4) {
  if (is.null(res1_s5) || is.null(res2_s5)) {
    pdf(snakemake@output[[4]]); plot.new(); title("No data available"); dev.off()
  } else {
    save_device_plot(snakemake@output[[4]], function() {
      # Panel A label (9pt, top-left)
      grid::grid.text("A", x = unit(2, "mm"), y = unit(1, "npc") - unit(2, "mm"),
                      just = c("left","top"),
                      gp = grid::gpar(fontsize = 9, fontface = "bold"))
      pushViewport(viewport(y = 1, height = 0.5, just = "top"))
      draw(res1_s5, newpage = FALSE, padding = unit(c(5, 4, 0, 2), "mm"),
           annotation_legend_list = list(cat_legend), merge_legend = TRUE)
      popViewport()
      # Panel B label (9pt, mid-left)
      grid::grid.text("B", x = unit(2, "mm"), y = unit(0.5, "npc") - unit(2, "mm"),
                      just = c("left","top"),
                      gp = grid::gpar(fontsize = 9, fontface = "bold"))
      pushViewport(viewport(y = 0, height = 0.5, just = "bottom"))
      draw(res2_s5, newpage = FALSE, padding = unit(c(0, 4, 5, 2), "mm"),
           annotation_legend_list = list(cat_legend), merge_legend = TRUE)
      popViewport()
    }, width = W_CM_FULL / 2.54, height = W_CM_FULL / 2.54 * 1.8)  # extra height for rotated labels
  }
}

# Output 3: Combined SPY + SPO heatmap
# pre-compute mat_comb to get dimensions before the save call
if (nrow(dtp_spy) == 0 || nrow(dtp_spo) == 0 ||
    !"celltypeTissue" %in% names(dtp_spy) ||
    !"celltypeTissue" %in% names(dtp_spo)) {
  pdf(snakemake@output[[3]]); plot.new(); title("Insufficient data"); dev.off()
} else {
  dtp_spy_c <- dtp_spy; dtp_spy_c$ct_cond <- paste0("SPY | ", dtp_spy_c$celltypeTissue)
  dtp_spo_c <- dtp_spo; dtp_spo_c$ct_cond <- paste0("SPO | ", dtp_spo_c$celltypeTissue)

  m_spy <- as.matrix(df_to_matrix(dtp_spy_c, "term", "ct_cond", "color"))
  m_spo <- as.matrix(df_to_matrix(dtp_spo_c, "term", "ct_cond", "color"))

  all_terms <- union(colnames(m_spy), colnames(m_spo))
  pad_cols_fn <- function(m, all_cols) {
    miss <- setdiff(all_cols, colnames(m))
    if (length(miss) > 0)
      m <- cbind(m, matrix(0, nrow(m), length(miss),
                            dimnames = list(rownames(m), miss)))
    m[, all_cols, drop = FALSE]
  }
  m_spy <- pad_cols_fn(m_spy, all_terms)
  m_spo <- pad_cols_fn(m_spo, all_terms)
  mat_comb <- rbind(m_spy, m_spo)

  mat_comb <- mat_comb[, colSums(mat_comb != 0) > 20, drop = FALSE]
  mat_comb <- mat_comb[rowSums(mat_comb != 0) > 10, , drop = FALSE]

  if (ncol(mat_comb) < 2 || nrow(mat_comb) < 2) {
    pdf(snakemake@output[[3]]); plot.new(); title("Insufficient data"); dev.off()
  } else {

    condition_split <- factor(
      ifelse(grepl("^SPY \\|", rownames(mat_comb)), "SPY (young adult)", "SPO (mature adult)"),
      levels = c("SPY (young adult)", "SPO (mature adult)")
    )
    colors_comb <- colorRamp2(c(-lim, 0, lim), c("#4575b4", "white", "#d73027"))

    pw_cat_c <- rep("Other", ncol(mat_comb))
    pw_cat_c[grepl("ribosom|translation|SRP-dep|NMD|EJC|43S|60S|rRNA|eIF|tRNA|ceruloplasmin|ternary complex",
                    colnames(mat_comb), ignore.case = TRUE)] <- "Ribosome/Translation"
    pw_cat_c[grepl("extracellular|matrix|collagen|fibronectin|basement",
                    colnames(mat_comb), ignore.case = TRUE)] <- "Extracellular/Matrix"
    pw_cat_c[grepl("membrane|vesicle|lysosom|endosom|trafficking|golgi",
                    colnames(mat_comb), ignore.case = TRUE)] <- "Membrane/Vesicle"
    pw_cat_c[grepl("immune|cytokine|interleukin|interferon|complement|innate|adaptive",
                    colnames(mat_comb), ignore.case = TRUE)] <- "Immune"
    pw_cat_c[grepl("metabol|glycolysis|OXPHOS|mitochondri|TCA|fatty acid|lipid",
                    colnames(mat_comb), ignore.case = TRUE)] <- "Metabolism"

    row_ha_comb <- rowAnnotation(
      Condition = condition_split,
      col = list(Condition = c("SPY (young adult)" = "#4575b4",
                               "SPO (mature adult)" = "#d73027")),
      annotation_name_side = "top", show_legend = FALSE
    )
    hm_comb <- ComplexHeatmap::Heatmap(
      mat_comb, name = "Signed\n-log10(q)",
      column_title      = "",
      row_title         = "",
      col               = colors_comb,
      column_split      = pw_cat_c,
      row_split         = condition_split,
      right_annotation  = row_ha_comb,
      show_column_names = TRUE,
      column_names_rot  = 45,
      show_row_names    = FALSE,
      row_title_side    = "left",
      cluster_rows      = FALSE,
      cluster_columns   = FALSE,
      show_row_dend     = FALSE,
      show_column_dend  = FALSE,
      column_names_gp   = gpar(fontsize = 7),
      column_title_gp   = gpar(fontsize = 7),
      row_title_gp      = gpar(fontsize = 7),
      heatmap_legend_param = list(
        title_gp  = gpar(fontsize = 7),
        labels_gp = gpar(fontsize = 7)
      ),
    )
    save_device_plot(snakemake@output[[3]], function() {
      draw(hm_comb, padding = unit(c(4, 4, 2, 2), "mm"),
           annotation_legend_list = list(cat_legend), merge_legend = TRUE)
    }, width = W_CM * 2 / 2.54, height = W_CM / 2.54)
  }
}
