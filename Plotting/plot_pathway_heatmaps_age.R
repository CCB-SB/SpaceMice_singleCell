library(ComplexHeatmap)
library(circlize)
library(viridis)
library(dplyr)
library(stringr)
library(data.table)

source("Scripts/Functions/Plots_theme.R")

placeholder <- function(path, msg = "No data available") {
  save_device_plot(path, function() { plot.new(); title(msg) }, width = 4, height = 3)
}

source("Scripts/Functions/pathway_clusters.R")

pw_cat_colors_mod <- NULL
cat_legend        <- NULL
assign_categories <- NULL

cat_legend_list <- function() {
  if (is.null(cat_legend) || length(pw_cat_colors_mod) <= 1L) list() else list(cat_legend)
}

build_category_palette <- function(pooled_rows) {
  catmap <<- pw_build_category_map(pooled_rows)
  assign_categories <<- pw_make_assign_categories(catmap)
  lv <- catmap$levels
  pw_cat_colors_mod <<- c(
    setNames(viridis::viridis(max(length(lv), 1))[seq_along(lv)], lv),
    "Other" = "grey85")
  cat_legend <<- Legend(
    labels    = stringr::str_wrap(names(pw_cat_colors_mod), 12),
    legend_gp = gpar(fill = pw_cat_colors_mod),
    title     = "Category",
    type      = "points",
    pch       = 21,
    size      = unit(2, "mm"),
    labels_gp = gpar(fontsize = 6)
  )
}

CELL_MM <- 2.6

HEATMAP_FONT_PT <- 6

row_label_width_in <- function(labels, fontsize = HEATMAP_FONT_PT) {
  if (!length(labels)) return(0)
  max(nchar(labels)) * 0.55 * fontsize / 72
}

col_label_depth_in <- function(labels, fontsize = HEATMAP_FONT_PT) {
  if (!length(labels)) return(0)
  max(nchar(labels)) * 0.55 * fontsize / 72 * sin(pi / 4)
}

OVERHEAD_W_BASE_IN <- 1.2

OVERHEAD_H_BASE_IN <- 0.6

df_to_matrix <- function(df, x_col, y_col, data_col){
  data <- sapply(unique(df[[x_col]]), function(x) sapply(unique(df[[y_col]]), function(y) {
    ret <- as.numeric(as.character(df[[data_col]][df[[x_col]]==x & df[[y_col]]==y][1]))
    if(is.na(ret)[1]){ret = 0}
    ret
  }
  ))
  return(data)
}

ht_dims_in <- function(n_pw, n_ct,
                       col_labels = character(0), row_labels = character(0)) {
  w <- min(max(n_pw * CELL_MM / 25.4 + OVERHEAD_W_BASE_IN +
                 row_label_width_in(row_labels), 3), 18)
  h <- min(max(n_ct * CELL_MM / 25.4 + OVERHEAD_H_BASE_IN +
                 col_label_depth_in(col_labels), 2), 28)
  list(w = w, h = h)
}

plot_heatmap <- function(dtp, lim = 20){
  df <- df_to_matrix(dtp, "X.Name", "celltypeTissue", "color")
  mat <- t(as.matrix(df))

  col_min <- min(2L, nrow(mat))
  mat <- mat[rowSums(mat != 0) > 5, colSums(mat != 0) >= col_min, drop = FALSE]
  if (nrow(mat) < 2 || ncol(mat) < 2) return(NULL)

  n_ct <- ncol(mat)
  n_pw <- nrow(mat)

  a <- color_v[unique(sub('.*~', '', colnames(mat)))]
  ht_col <- colorRamp2(c(-lim, 0, lim), c("#4575b4", "white", "#d73027"))
  colors_tissue <- structure(as.data.frame(a)$a, names = rownames(as.data.frame(a)))

  orig_terms <- rownames(mat)

  rownames(mat) <- pw_clean_term_label(rownames(mat), wrap = NULL)
  rownames(mat) <- gsub("^G[po][a-zA-Z]+[_ ]+", "", rownames(mat))
  rownames(mat) <- gsub("^GO:[0-9]+\\s*", "", rownames(mat))
  rownames(mat) <- sub('Nonsense Mediated Decay \\(NMD\\)', 'NMD', rownames(mat))
  rownames(mat) <- sub('Exon Junction Complex \\(EJC\\)', 'EJC', rownames(mat))
  rownames(mat) <- sub("SRP-dependent cotranslational", "SRP-dep. cotransl.", rownames(mat))
  rownames(mat) <- sub("L13a-mediated translational silencing of Ceruloplasmin expression", "Silencing of Ceruloplasmin expr. (L13a-med)", rownames(mat))
  rownames(mat) <- sub("Major pathway of rRNA processing in the nucleolus and cytosol", "rRNA processing in the nucleolus and cytosol", rownames(mat))
  rownames(mat) <- sub("GTP hydrolysis and joining of the 60S ribosomal subunit", "GTP hydrolysis & joining of 60S ribosomal subunit", rownames(mat))
  rownames(mat) <- sub("Formation of the ternary complex, and subsequently, the 43S complex", "Formation of ternary complex and 43S complex", rownames(mat))

  pw_cat_colors <- pw_cat_colors_mod
  pw_cat <- as.character(assign_categories(orig_terms))
  pw_cat[is.na(pw_cat) | !nzchar(pw_cat)] <- "Other"

  circle_fill <- pw_cat_colors[pw_cat]
  column_ha <- HeatmapAnnotation(
    Category = anno_simple(
      pw_cat,
      col     = setNames(rep("white", length(pw_cat_colors)), names(pw_cat_colors)),
      gp      = gpar(col = NA),
      pch     = 21,
      pt_size = unit(3, "mm"),
      pt_gp   = gpar(fill = circle_fill, col = circle_fill)
    ),
    annotation_name_side = "left",
    annotation_name_gp   = gpar(fontsize = 6)
  )

  n_uniq_col <- nrow(unique(mat))
  n_uniq_row <- nrow(unique(t(mat)))
  col_k <- max(1, min(3, n_uniq_col - 1))
  row_k <- max(1, min(3, n_uniq_row - 1))

  row_labels_drawn <- sub("\n", "", sub('~.*', '', colnames(mat)))

  plot <- ComplexHeatmap::Heatmap(
    t(mat), name = "Signed\n-log10(q)",
    row_names_side    = "left",
    col               = ht_col,
    column_names_rot  = 45,
    bottom_annotation = column_ha,
    show_column_names = TRUE,
    column_names_gp   = gpar(fontsize = HEATMAP_FONT_PT),
    row_names_gp      = gpar(fontsize = HEATMAP_FONT_PT),
    row_title_gp      = gpar(fontsize = 7),
    column_title      = rep("", col_k),
    row_title         = rep("", row_k),
    left_annotation   = rowAnnotation(
      Tissue = sub('.*~', '', colnames(mat)),
      col    = list(Tissue = colors_tissue),
      show_legend          = FALSE,
      annotation_name_side = "top",
      annotation_name_gp   = gpar(fontsize = 6),
      width                = unit(3, "mm")
    ),
    row_labels        = row_labels_drawn,
    column_km         = col_k,
    row_km            = row_k,
    show_row_dend     = FALSE,
    show_column_dend  = FALSE,
    heatmap_legend_param = list(
      title_gp  = gpar(fontsize = 7),
      labels_gp = gpar(fontsize = 7)
    ),
    width  = unit(n_pw * CELL_MM, "mm"),
    height = unit(n_ct * CELL_MM, "mm")
  )
  list(plot = plot, n_pw = n_pw, n_ct = n_ct,
       col_labels = rownames(mat), row_labels = row_labels_drawn)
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
  pw$X.Name        <- pw$term
  pw$contrast      <- sub("__.*", "", pw$comparison)
  pw$subset_group  <- sub(".*__", "", pw$comparison)
  pw$Regulation_direction <- ifelse(pw$direction == "up", 1, -1)
  pw$P.value       <- pw$fdr.q.val
  pw$Tissue <- tissue
  if (is.na(pw_collected)[1]) {pw_collected <- pw} else {pw_collected <- rbind(pw_collected, pw)}
}

if (is.na(pw_collected)[1]) {
  message("No pathway files found for plot_pathway_heatmaps_age — writing placeholder outputs")
  for (f in unlist(snakemake@output)) placeholder(f)
  quit(save = "no", status = 0)
}
pw_collected <- pw_collected[pw_collected$P.value < 0.05,]

POOLED_LABELS <- c("POOLED", "nan", "")
pw_pooled_rows <- pw_collected[pw_collected$contrast == "HCvsLAR" &
                               pw_collected$subset_group %in% POOLED_LABELS, ]
if (!nrow(pw_pooled_rows)) {
  warning("No pooled rows available; clustering on the plotted AGE/AGS rows ",
          "instead. Categories are NOT comparable with Figure 2E.", call. = FALSE)
  pw_pooled_rows <- pw_collected
}
build_category_palette(pw_pooled_rows)

colors_df <- fread("data/colors.csv", strip.white = FALSE)
color_v <- colors_df$Color
names(color_v) <- colors_df$ID

remove_redundant <- function(pathway_names, pw_df, name_col = "X.Name", max_jaccard = 0.5) {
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

pw_count <- pw_collected %>%
  group_by(X.Name, contrast, subset_group) %>%
  summarise(PW_count = n(), .groups = "drop")

pw_count_gr1 <- pw_count[pw_count$contrast == "group_4vsgroup_9" & pw_count$subset_group == "HC",]
pw_count_gr2 <- pw_count[pw_count$contrast == "group_4vsgroup_9" & pw_count$subset_group == "LAR",]

MIN_CELLTYPES <- 10

lar_sorted <- pw_count_gr2[order(-pw_count_gr2$PW_count), ]
top_lar <- remove_redundant(lar_sorted$X.Name[lar_sorted$PW_count > MIN_CELLTYPES], pw_collected, "X.Name")

hc_sorted <- pw_count_gr1[order(-pw_count_gr1$PW_count), ]
top_hc  <- remove_redundant(hc_sorted$X.Name[hc_sorted$PW_count > MIN_CELLTYPES], pw_collected, "X.Name")

message(sprintf("Gene sets with PW_count > %d: AGS %d, AGE %d (after dedup)",
                MIN_CELLTYPES, length(top_lar), length(top_hc)))

make_dtp <- function(subset_group_val, pathway_names) {
  d <- pw_collected[pw_collected$X.Name %in% pathway_names &
                    pw_collected$contrast == "group_4vsgroup_9" &
                    pw_collected$subset_group == subset_group_val, ]
  d$celltypeTissue <- paste(d$celltype, d$Tissue, sep = "~")
  d$Regulation_direction[d$Regulation_direction == 0] <- -1
  d$P.value[d$P.value < 10^-10] <- 10^-10
  d$color <- -log10(d$P.value) * as.numeric(d$Regulation_direction)
  d
}

dtp_lar <- make_dtp("LAR", top_lar)
dtp_hc  <- make_dtp("HC",  top_hc)

auto_lim <- function(d) max(3, quantile(abs(d$color[is.finite(d$color)]), 0.95, na.rm = TRUE))
lim_lar  <- auto_lim(dtp_lar)
lim_hc   <- auto_lim(dtp_hc)
shared_lim <- max(lim_lar, lim_hc)
message(sprintf("Color scale limit: %.2f", shared_lim))

res1 <- plot_heatmap(dtp_lar, shared_lim)
res2 <- plot_heatmap(dtp_hc,  shared_lim)

if (is.null(res1)) {
  placeholder(snakemake@output[[1]])
} else {
  d <- ht_dims_in(res1$n_pw, res1$n_ct, res1$col_labels, res1$row_labels)
  draw_ags <- function() {
    draw(res1$plot, padding = unit(c(4, 1, 2, 2), "mm"),
         annotation_legend_list = cat_legend_list(), merge_legend = TRUE)
  }
  save_device_plot(snakemake@output[[1]], draw_ags, width = d$w, height = d$h)
}

if (is.null(res2)) {
  placeholder(snakemake@output[[2]])
} else {
  d <- ht_dims_in(res2$n_pw, res2$n_ct, res2$col_labels, res2$row_labels)
  save_device_plot(snakemake@output[[2]], function() {
    draw(res2$plot, padding = unit(c(4, 1, 2, 2), "mm"),
         annotation_legend_list = cat_legend_list(), merge_legend = TRUE)
  }, width = d$w, height = d$h)
}

out3 <- snakemake@output[[3]]
dir.create(dirname(out3), recursive = TRUE, showWarnings = FALSE)
if (!is.null(res1) && !is.null(res2)) {
  d1 <- ht_dims_in(res1$n_pw, res1$n_ct, res1$col_labels, res1$row_labels)
  d2 <- ht_dims_in(res2$n_pw, res2$n_ct, res2$col_labels, res2$row_labels)
  comb_w <- max(d1$w, d2$w)
  comb_h <- d1$h + d2$h + 0.4
  pdf(out3, width = comb_w, height = comb_h)
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(
    layout = grid::grid.layout(nrow = 2, heights = grid::unit(c(d1$h, d2$h + 0.4), "in"))))
  grid::pushViewport(grid::viewport(layout.pos.row = 1))
  grid::grid.text("A", x = grid::unit(2, "mm"), y = grid::unit(1, "npc") - grid::unit(2, "mm"),
                  just = c("left", "top"), gp = grid::gpar(fontsize = 9, fontface = "bold"))
  ComplexHeatmap::draw(res1$plot, padding = unit(c(4, 1, 2, 2), "mm"),
                       annotation_legend_list = cat_legend_list(), merge_legend = TRUE, newpage = FALSE)
  grid::popViewport()
  grid::pushViewport(grid::viewport(layout.pos.row = 2))
  grid::grid.text("B", x = grid::unit(2, "mm"), y = grid::unit(1, "npc") - grid::unit(2, "mm"),
                  just = c("left", "top"), gp = grid::gpar(fontsize = 9, fontface = "bold"))
  ComplexHeatmap::draw(res2$plot, padding = unit(c(4, 1, 2, 2), "mm"),
                       annotation_legend_list = cat_legend_list(), merge_legend = TRUE, newpage = FALSE)
  grid::popViewport()
  grid::popViewport()
  dev.off()
} else if (!is.null(res1)) {
  d1 <- ht_dims_in(res1$n_pw, res1$n_ct, res1$col_labels, res1$row_labels)
  pdf(out3, width = d1$w, height = d1$h)
  ComplexHeatmap::draw(res1$plot, padding = unit(c(4, 1, 2, 2), "mm"),
                       annotation_legend_list = cat_legend_list(), merge_legend = TRUE)
  dev.off()
} else if (!is.null(res2)) {
  d2 <- ht_dims_in(res2$n_pw, res2$n_ct, res2$col_labels, res2$row_labels)
  pdf(out3, width = d2$w, height = d2$h)
  ComplexHeatmap::draw(res2$plot, padding = unit(c(4, 1, 2, 2), "mm"),
                       annotation_legend_list = cat_legend_list(), merge_legend = TRUE)
  dev.off()
} else {
  pdf(out3); plot.new(); title("No pathway data available"); dev.off()
}
