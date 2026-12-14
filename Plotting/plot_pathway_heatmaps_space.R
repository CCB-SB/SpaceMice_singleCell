library(ComplexHeatmap)
library(circlize)
library(viridis)
library(dplyr)
library(data.table)
library(stringr)

source("Scripts/Functions/Plots_theme.R")

source("Scripts/Functions/pathway_clusters.R")

pw_cat_colors <- NULL
cat_legend    <- NULL
assign_categories <- NULL

build_category_palette <- function(pooled_rows) {
  catmap <<- pw_build_category_map(pooled_rows)
  assign_categories <<- pw_make_assign_categories(catmap)
  lv <- catmap$levels
  pw_cat_colors <<- c(setNames(viridis::viridis(max(length(lv), 1))[seq_along(lv)], lv),
                      "Other" = "grey85")
  cat_legend <<- make_cat_legend(pw_cat_colors)
}

cat_legend_list <- function() {
  if (is.null(cat_legend) || length(pw_cat_colors) <= 1L) list() else list(cat_legend)
}

make_cat_legend <- function(pw_cat_colors) Legend(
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

W_CM      <- 14
W_CM_FULL <- 18.4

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

source("Scripts/Functions/celltype_labels.R")
.truncate_label <- ct_truncate

.truncate_plain <- function(x, n) {
  ifelse(!is.na(x) & nchar(x) > n, paste0(substr(x, 1, n - 1), "…"), x)
}

save_placeholder <- function(path, msg) {
  message(sprintf("PLACEHOLDER: %s -> %s", basename(path), msg))
  save_device_plot(path, function() { plot.new(); title(msg) },
                   width = 6, height = 4)
}

plot_heatmap <- function(dtp, lim, title = "", row_keep = NULL, compact = FALSE,
                         show_col_names = FALSE, transpose = FALSE,
                         col_max = Inf, col_label_chars = 20,
                         row_label_chars = Inf,
                         col_names_rot = 45,
                         col_min = NULL,
                         show_ct_names = TRUE,
                         label_pt = 5){
  df <- df_to_matrix(dtp, "term", "celltypeTissue", "color")
  mat <- t(as.matrix(df))

  .col_min <- function(m) {
    if (!is.null(col_min)) return(col_min)
    if (nrow(m) > 200) 21 else max(3, ceiling(0.15 * nrow(m)))
  }

  .resolve_col_min <- function(m) {
    thr <- .col_min(m)
    if (!is.finite(col_max)) return(thr)
    breadth <- colSums(m != 0)
    while (sum(breadth >= thr) > col_max && sum(breadth >= thr + 1L) > 0)
      thr <- thr + 1L
    if (sum(breadth >= thr) > col_max)
      message(sprintf(paste0("heatmap: breadth threshold %d cannot thin to ",
                             "col_max = %d (%d cell types tied at or above ",
                             "it); keeping them all"),
                      thr, col_max, sum(breadth >= thr)))
    thr
  }

  if (is.null(row_keep)) {
    mat <- mat[rowSums(mat != 0) > PW_HEATMAP_MIN_BREADTH, , drop = FALSE]
    col_cut <- .resolve_col_min(mat)
    mat <- mat[, colSums(mat != 0) >= col_cut, drop = FALSE]
    message(sprintf("heatmap: %d sets x %d cell types retained (column cut-off %d)",
                    nrow(mat), ncol(mat), col_cut))
  } else {
    missing_rows <- setdiff(row_keep, rownames(mat))
    if (length(missing_rows) > 0) {
      pad <- matrix(0, nrow = length(missing_rows), ncol = ncol(mat),
                    dimnames = list(missing_rows, colnames(mat)))
      mat <- rbind(mat, pad)
    }
    mat <- mat[row_keep, , drop = FALSE]
    mat <- mat[, colSums(mat != 0) >= .resolve_col_min(mat), drop = FALSE]
  }
  if (nrow(mat) < 2 || ncol(mat) < 10) {
    message(sprintf("heatmap: too little retained (%d x %d) - skipping",
                    nrow(mat), ncol(mat)))
    return(NULL)
  }

  a <- color_v[unique(sub('.*~', '', colnames(mat)))]
  ht_col <- colorRamp2(c(-lim, 0, lim), c("#4575b4", "white", "#d73027"))
  colors_tissue <- structure(as.data.frame(a)$a, names = rownames(as.data.frame(a)))

  orig_terms <- rownames(mat)

  rownames(mat) <- pw_clean_term_label(rownames(mat))
  rownames(mat) <- gsub("^G[po][a-zA-Z]+[_ ]+", "", rownames(mat))
  rownames(mat) <- gsub("^GO:[0-9]+\\s*", "", rownames(mat))
  rownames(mat) <- sub('Nonsense Mediated Decay \\(NMD\\)', 'NMD', rownames(mat))
  rownames(mat) <- sub('Exon Junction Complex \\(EJC\\)', 'EJC', rownames(mat))
  rownames(mat) <- sub("SRP-dependent cotranslational", "SRP-dep. cotransl.", rownames(mat))
  rownames(mat) <- sub("L13a-mediated translational silencing of Ceruloplasmin expression", "Silencing of Ceruloplasmin expr. (L13a-med)", rownames(mat))
  rownames(mat) <- sub("Major pathway of rRNA processing in the nucleolus and cytosol", "rRNA processing in the nucleolus and cytosol", rownames(mat))
  rownames(mat) <- sub("GTP hydrolysis and joining of the 60S ribosomal subunit", "GTP hydrolysis & joining of 60S ribosomal subunit", rownames(mat))
  rownames(mat) <- sub("Formation of the ternary complex, and subsequently, the 43S complex", "Formation of ternary complex and 43S complex", rownames(mat))

  has_categories <- length(catmap$levels) > 0
  if (has_categories) {
    pw_cat <- as.character(assign_categories(orig_terms))
    pw_cat[is.na(pw_cat) | !nzchar(pw_cat)] <- "Other"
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
  } else {
    column_ha <- NULL
    message("heatmap: no clusters, category annotation omitted; ",
            "row labels carry the identification")
  }

  term_breadth <- rowSums(mat != 0)
  top_annot <- HeatmapAnnotation(
    `Cell types` = anno_barplot(
      term_breadth,
      bar_width = 0.8,
      gp        = gpar(fill = "grey35", col = NA),
      height    = unit(10, "mm"),
      axis_param = list(gp = gpar(fontsize = 5))
    ),
    show_annotation_name = FALSE,
    annotation_name_side = "left",
    annotation_name_gp   = gpar(fontsize = 6),
    show_legend = FALSE
  )

  label_cols <- show_col_names || nrow(mat) <= 60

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

  if (transpose) {
    breadth_annot <- rowAnnotation(
      `Cell types` = anno_barplot(
        term_breadth,
        bar_width  = 0.8,
        gp         = gpar(fill = "grey35", col = NA),
        width      = unit(8, "mm"),
        axis_param = list(gp = gpar(fontsize = 5))
      ),
      show_annotation_name = FALSE,
      annotation_name_side = "top",
      annotation_name_gp   = gpar(fontsize = 6),
      show_legend = FALSE
    )

    ct_annot <- HeatmapAnnotation(
      Tissue = sub('.*~', '', colnames(mat)),
      col    = list(Tissue = colors_tissue),
      show_legend          = FALSE,
      annotation_name_side = "left",
      annotation_name_gp   = gpar(fontsize = 6)
    )

    cat_annot <- if (has_categories) {
      rowAnnotation(
        Category = anno_simple(
          pw_cat,
          col     = setNames(rep("white", length(pw_cat_colors)), names(pw_cat_colors)),
          gp      = gpar(col = NA),
          pch     = 21,
          pt_size = unit(2, "mm"),
          pt_gp   = gpar(fill = pw_cat_colors[pw_cat], col = pw_cat_colors[pw_cat])
        ),
        annotation_name_side = "top",
        annotation_name_gp   = gpar(fontsize = 6),
        show_legend = FALSE
      )
    } else NULL

    return(ComplexHeatmap::Heatmap(
      mat,
      name              = "Signed\n-log10(q)",
      col               = ht_col,
      row_title         = NULL,
      column_title      = NULL,
      left_annotation   = breadth_annot,
      right_annotation  = cat_annot,
      top_annotation    = ct_annot,
      show_row_names    = TRUE,
      row_names_side    = "left",
      row_labels        = .truncate_plain(rownames(mat), row_label_chars),
      row_names_gp      = gpar(fontsize = 6),
      show_column_names = show_ct_names,
      column_labels     = .truncate_label(sub("\n", "", ct_names), col_label_chars),
      column_names_gp   = gpar(fontsize = 6),
      column_names_rot  = col_names_rot,
      row_km            = col_k,
      column_km         = row_k,
      show_row_dend     = FALSE,
      show_column_dend  = FALSE,
      row_title_gp      = gpar(fontsize = 7),
      column_title_gp   = gpar(fontsize = 7),
      heatmap_legend_param = list(
        title_gp  = gpar(fontsize = 7),
        labels_gp = gpar(fontsize = 7)
      )
    ))
  }

  plot <- ComplexHeatmap::Heatmap(
    t(mat),
    name              = "Signed\n-log10(q)",
    column_title      = rep("", col_k),
    row_title         = rep("", row_k),
    row_names_side    = "left",
    col               = ht_col,
    bottom_annotation = column_ha,
    top_annotation    = top_annot,
    show_column_names = label_cols,
    column_names_rot  = 45,
    column_names_gp   = gpar(fontsize = if (label_cols) label_pt else 7),
    show_row_names    = !compact,
    left_annotation   = left_annot,
    row_labels        = sub("\n", "", ct_names),
    column_km         = col_k,
    row_km            = row_k,
    show_row_dend     = FALSE,
    show_column_dend  = FALSE,
    row_names_gp      = gpar(fontsize = label_pt),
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
  if (!file.exists(f)) {
    stop("Expected input not found: ", f)
  }
  pw <- read.csv(f)
  if (nrow(pw) < 1) next
  pw$Tissue <- tissue
  if (is.na(pw_collected)[1]) {pw_collected <- pw} else {pw_collected <- rbind(pw_collected, pw)}
}
if (is.na(pw_collected)[1]) {
  message("No pathway files found for plot_pathway_heatmaps_space — writing placeholder outputs")
  for (f in unlist(snakemake@output)) save_placeholder(f, "No data available")
  quit(save = "no", status = 0)
}
pw_collected$contrast <- str_replace(pw_collected$comparison, "__.*", "")
pw_collected$subset_group <- str_replace(pw_collected$comparison, ".*__", "")

pw_collected <- pw_collected[pw_collected$fdr.q.val < 0.05,]

pw_count <- pw_collected %>%
  group_by(term, contrast, subset_group) %>%
  summarise(PW_count = n(), .groups = "drop")

pw_count_gr1 <- pw_count[pw_count$contrast == "HCvsLAR" & pw_count$subset_group == "4", ]
pw_count_gr2 <- pw_count[pw_count$contrast == "HCvsLAR" & pw_count$subset_group == "9", ]

REDUNDANT_COLLECTION_MIN_SETS <- 200

is_redundant_collection <- function(pw_df, name_col = "term") {
  length(unique(pw_df[[name_col]])) > REDUNDANT_COLLECTION_MIN_SETS
}

heatmap_term_min <- function(pw_df, name_col = "term") {
  PW_HEATMAP_MIN_BREADTH
}

maybe_remove_redundant <- function(pathway_names, pw_df, name_col = "term") {
  if (!is_redundant_collection(pw_df, name_col)) {
    message(sprintf("heatmap: %d sets, collection treated as non-redundant; ",
                    length(unique(pw_df[[name_col]]))),
            "leading-edge deduplication skipped")
    return(pathway_names)
  }
  kept <- remove_redundant(pathway_names, pw_df, name_col)
  if (length(kept) < length(pathway_names))
    message(sprintf("heatmap: deduplication dropped %d of %d terms",
                    length(pathway_names) - length(kept), length(pathway_names)))
  kept
}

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

GO_HEATMAP_TOP_N <- 10

select_heatmap_terms <- function(sorted_counts, pw_df, name_col = "term") {
  if (is_redundant_collection(pw_df, name_col)) {
    terms <- utils::head(sorted_counts[[name_col]], GO_HEATMAP_TOP_N)
    message(sprintf(paste0("heatmap: redundant collection (%d sets); ",
                           "showing the %d broadest terms, breadth %d-%d, ",
                           "not deduplicated"),
                    length(unique(pw_df[[name_col]])), length(terms),
                    min(sorted_counts$PW_count[seq_along(terms)]),
                    max(sorted_counts$PW_count[seq_along(terms)])))
    return(terms)
  }
  maybe_remove_redundant(
    sorted_counts[[name_col]][sorted_counts$PW_count >
                                heatmap_term_min(pw_df, name_col)],
    pw_df, name_col)
}

spy_sorted <- pw_count_gr1[order(-pw_count_gr1$PW_count), ]
top_spy <- select_heatmap_terms(spy_sorted, pw_collected, "term")

spo_sorted <- pw_count_gr2[order(-pw_count_gr2$PW_count), ]
top_spo <- select_heatmap_terms(spo_sorted, pw_collected, "term")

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

POOLED_LABELS <- c("POOLED", "nan", "")

pw_pooled_rows <- pw_collected[pw_collected$contrast == "HCvsLAR" &
                               pw_collected$subset_group %in% POOLED_LABELS, ]
if (!nrow(pw_pooled_rows)) {
  warning("No pooled rows available; clustering on all enriched rows instead. ",
          "Categories are NOT comparable with Figure 2E.", call. = FALSE)
  pw_pooled_rows <- pw_collected
}
build_category_palette(pw_pooled_rows)

pw_count_pooled <- pw_count[pw_count$contrast == "HCvsLAR" &
                            pw_count$subset_group %in% POOLED_LABELS, ]
pooled_sorted <- pw_count_pooled[order(-pw_count_pooled$PW_count), ]
top_pooled <- select_heatmap_terms(pooled_sorted, pw_collected, "term")
dtp_pooled <- pw_collected[pw_collected$term %in% top_pooled &
                           pw_collected$contrast == "HCvsLAR" &
                           pw_collected$subset_group %in% POOLED_LABELS, ]
if (nrow(dtp_pooled) > 0) {
  dtp_pooled$celltypeTissue <- paste(dtp_pooled$celltype, dtp_pooled$Tissue, sep = "~")
  dtp_pooled$fdr.q.val[dtp_pooled$fdr.q.val < 10^-20] <- 10^-20
  dtp_pooled$color <- -log10(dtp_pooled$fdr.q.val) *
    ifelse(dtp_pooled$direction == "up", 1, -1)
}

lim <- ceiling(max(3, quantile(abs(c(dtp_spy$color, dtp_spo$color, dtp_pooled$color)),
                                0.95, na.rm = TRUE)))

res1      <- plot_heatmap(dtp_spy, lim, compact = FALSE, label_pt = 6)
res2      <- plot_heatmap(dtp_spo, lim, compact = FALSE, label_pt = 6)
res2_full <- plot_heatmap(dtp_spo, lim, compact = FALSE)
res1_s5   <- plot_heatmap(dtp_spy, lim, compact = FALSE, show_col_names = TRUE)
res2_s5   <- plot_heatmap(dtp_spo, lim, compact = FALSE, show_col_names = TRUE)

S7_PANEL_CM <- c(9.2, 10.67)

if (is.null(res1)) {
  save_placeholder(snakemake@output[[1]], "No data available")
} else {
  save_device_plot(snakemake@output[[1]], function() {
    draw(res1, padding = unit(c(4, 3.5, 1, 1), "mm"),
         annotation_legend_list = cat_legend_list(), merge_legend = TRUE)
  }, width = S7_PANEL_CM[1] / 2.54, height = S7_PANEL_CM[2] / 2.54)
}

if (is.null(res2)) {
  save_placeholder(snakemake@output[[2]], "No data available")
} else {
  save_device_plot(snakemake@output[[2]], function() {
    draw(res2, padding = unit(c(4, 3.5, 1, 1), "mm"),
         annotation_legend_list = cat_legend_list(), merge_legend = TRUE)
  }, width = S7_PANEL_CM[1] / 2.54, height = S7_PANEL_CM[2] / 2.54)
}

if (!is.null(snakemake@output$spy_spo)) {
  if (is.null(res1_s5) || is.null(res2_s5)) {
    save_placeholder(snakemake@output$spy_spo, "No data available")
  } else {
    save_device_plot(snakemake@output$spy_spo, function() {
      grid::grid.text("A", x = unit(2, "mm"), y = unit(1, "npc") - unit(2, "mm"),
                      just = c("left","top"),
                      gp = grid::gpar(fontsize = 9, fontface = "bold"))
      pushViewport(viewport(y = 1, height = 0.5, just = "top"))
      draw(res1_s5, newpage = FALSE, padding = unit(c(5, 4, 0, 2), "mm"),
           annotation_legend_list = cat_legend_list(), merge_legend = TRUE)
      popViewport()
      grid::grid.text("B", x = unit(2, "mm"), y = unit(0.5, "npc") - unit(2, "mm"),
                      just = c("left","top"),
                      gp = grid::gpar(fontsize = 9, fontface = "bold"))
      pushViewport(viewport(y = 0, height = 0.5, just = "bottom"))
      draw(res2_s5, newpage = FALSE, padding = unit(c(0, 4, 5, 2), "mm"),
           annotation_legend_list = cat_legend_list(), merge_legend = TRUE)
      popViewport()
    }, width = W_CM_FULL / 2.54, height = W_CM_FULL / 2.54 * 1.8)
  }
}

if (!is.null(snakemake@output$pooled)) {
  .pooled_go    <- is_redundant_collection(pw_collected)
  .pooled_rot   <- 45
  .pooled_chars <- 45

  res_pooled <- if (nrow(dtp_pooled) == 0) NULL else
    plot_heatmap(dtp_pooled, lim, compact = FALSE, transpose = TRUE,
                 col_max        = if (.pooled_go) Inf else 26,
                 col_min        = if (.pooled_go) 1 else NULL,
                 show_ct_names  = !.pooled_go,
                 col_label_chars = .pooled_chars,
                 row_label_chars = 40, col_names_rot = .pooled_rot)
  if (is.null(res_pooled)) {
    save_placeholder(snakemake@output$pooled, "No pooled pathway data available")
  } else {
    pooled_cm <- if (is_redundant_collection(pw_collected)) c(18.4, 6.0)
                 else c(12.6, 7.8)
    message(sprintf("pooled heatmap: saving at %.1f x %.1f cm (%s collection)",
                    pooled_cm[1], pooled_cm[2],
                    if (is_redundant_collection(pw_collected)) "redundant/GO"
                    else "curated/hallmark"))

    save_device_plot(snakemake@output$pooled, function() {
      draw(res_pooled,
           padding = unit(c(1.5, if (.pooled_go) 3 else 1.5,
                            if (.pooled_go) 2 else 0, 4), "mm"),
           annotation_legend_list = if (.pooled_go) list() else cat_legend_list(),
           merge_legend = TRUE)
    }, width = pooled_cm[1] / 2.54, height = pooled_cm[2] / 2.54)
  }
}

if (nrow(dtp_spy) == 0 || nrow(dtp_spo) == 0 ||
    !"celltypeTissue" %in% names(dtp_spy) ||
    !"celltypeTissue" %in% names(dtp_spo)) {
  save_placeholder(snakemake@output[[3]], "Insufficient data")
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
    save_placeholder(snakemake@output[[3]], "Insufficient data")
  } else {

    condition_split <- factor(
      ifelse(grepl("^SPY \\|", rownames(mat_comb)), "SPY (young adult)", "SPO (mature adult)"),
      levels = c("SPY (young adult)", "SPO (mature adult)")
    )
    colors_comb <- colorRamp2(c(-lim, 0, lim), c("#4575b4", "white", "#d73027"))

    pw_cat_c <- as.character(assign_categories(colnames(mat_comb)))
    pw_cat_c[is.na(pw_cat_c) | !nzchar(pw_cat_c)] <- "Other"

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
           annotation_legend_list = cat_legend_list(), merge_legend = TRUE)
    }, width = W_CM * 2 / 2.54, height = W_CM / 2.54)
  }
}
