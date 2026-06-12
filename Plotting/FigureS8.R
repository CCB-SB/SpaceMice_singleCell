### Pathway Heatmaps for Aging in Space/Earth (AGE & AGS)
# Fig 4b and Supp Fig 4

library(ComplexHeatmap)
library(circlize)
library(viridis)
library(dplyr)
library(stringr)
library(data.table)

source("Unknown_Rscripts/Plots_theme.R")

# Module-level category colors and legend — same as S5
v4_mod <- viridis::viridis(4)
pw_cat_colors_mod <- c(
  "Ribosome/Translation" = v4_mod[1],
  "Immune"               = v4_mod[2],
  "Membrane/Vesicle"     = v4_mod[3],
  "Extracellular/Matrix" = v4_mod[4],
  "Metabolism"           = "grey60",
  "Other"                = "grey85"
)
cat_legend <- Legend(
  labels    = stringr::str_wrap(names(pw_cat_colors_mod), 12),
  legend_gp = gpar(fill = pw_cat_colors_mod),
  title     = "Category",
  type      = "points",
  pch       = 21,
  size      = unit(2, "mm"),
  labels_gp = gpar(fontsize = 6)
)

CELL_MM     <- 2    # mm per cell
OVERHEAD_W_IN <- 3.5  # inches: row labels + left annotation + legend + padding
OVERHEAD_H_IN <- 0.8  # inches: bottom annotation + padding (no rotated column labels)

df_to_matrix <- function(df, x_col, y_col, data_col){
  data <- sapply(unique(df[[x_col]]), function(x) sapply(unique(df[[y_col]]), function(y) {
    ret <- as.numeric(as.character(df[[data_col]][df[[x_col]]==x & df[[y_col]]==y][1]))
    if(is.na(ret)[1]){ret = 0}
    ret
  }
  ))
  return(data)
}

ht_dims_in <- function(n_pw, n_ct) {
  w <- min(max(n_pw * CELL_MM / 25.4 + OVERHEAD_W_IN, 4), 18)
  h <- min(max(n_ct * CELL_MM / 25.4 + OVERHEAD_H_IN, 3), 18)
  list(w = w, h = h)
}

plot_heatmap <- function(dtp, lim = 20){
  df <- df_to_matrix(dtp, "X.Name", "celltypeTissue", "color")
  mat <- t(as.matrix(df))
  col_thresh <- max(2, ceiling(nrow(mat) * 0.6))
  mat <- mat[rowSums(mat != 0) > 5, colSums(mat != 0) > col_thresh, drop = FALSE]
  if (nrow(mat) < 2 || ncol(mat) < 2) return(NULL)

  # Heatmap(t(mat)): rows = celltypeTissue, cols = pathways
  n_ct <- ncol(mat)   # cell types  = rows of drawn heatmap
  n_pw <- nrow(mat)   # pathways    = cols of drawn heatmap

  a <- color_v[unique(sub('.*~', '', colnames(mat)))]
  ht_col <- colorRamp2(c(-lim, 0, lim), c("#4575b4", "white", "#d73027"))
  colors_tissue <- structure(as.data.frame(a)$a, names = rownames(as.data.frame(a)))

  # Clean pathway labels: remove GO prefix (GOBP_, GOCC_, GOMF_, or Gpbp/space variants)
  rownames(mat) <- gsub("^GO[A-Z]+_", "", rownames(mat))           # GOBP_, GOCC_, GOMF_
  rownames(mat) <- gsub("^G[po][a-zA-Z]+[_ ]+", "", rownames(mat)) # Gpbp_, Gocc_, etc.
  rownames(mat) <- gsub("^GO:[0-9]+\\s*", "", rownames(mat))        # GO:0001234
  rownames(mat) <- gsub("_", " ", rownames(mat))                    # underscores → spaces
  # Sentence case: lowercase everything then capitalize first letter
  rownames(mat) <- paste0(toupper(substr(rownames(mat), 1, 1)),
                           tolower(substr(rownames(mat), 2, nchar(rownames(mat)))))
  rownames(mat) <- sub('Nonsense Mediated Decay \\(NMD\\)', 'NMD', rownames(mat))
  rownames(mat) <- sub('Exon Junction Complex \\(EJC\\)', 'EJC', rownames(mat))
  rownames(mat) <- sub("SRP-dependent cotranslational", "SRP-dep. cotransl.", rownames(mat))
  rownames(mat) <- sub("L13a-mediated translational silencing of Ceruloplasmin expression", "Silencing of Ceruloplasmin expr. (L13a-med)", rownames(mat))
  rownames(mat) <- sub("Major pathway of rRNA processing in the nucleolus and cytosol", "rRNA processing in the nucleolus and cytosol", rownames(mat))
  rownames(mat) <- sub("GTP hydrolysis and joining of the 60S ribosomal subunit", "GTP hydrolysis & joining of 60S ribosomal subunit", rownames(mat))
  rownames(mat) <- sub("Formation of the ternary complex, and subsequently, the 43S complex", "Formation of ternary complex and 43S complex", rownames(mat))

  v4 <- viridis::viridis(4)
  pw_cat_colors <- c(
    "Ribosome/Translation" = v4[1],
    "Immune"               = v4[2],
    "Membrane/Vesicle"     = v4[3],
    "Extracellular/Matrix" = v4[4],
    "Metabolism"           = "grey60",
    "Other"                = "grey85"
  )
  pw_cat <- rep("Other", nrow(mat))
  pw_cat[grepl("ribosom|translation|SRP-dep|NMD|EJC|43S|60S|rRNA|eIF|tRNA|ceruloplasmin|ternary complex", rownames(mat), ignore.case = TRUE)] <- "Ribosome/Translation"
  pw_cat[grepl("extracellular|matrix|collagen|fibronectin|basement", rownames(mat), ignore.case = TRUE)] <- "Extracellular/Matrix"
  pw_cat[grepl("membrane|vesicle|lysosom|endosom|trafficking|golgi", rownames(mat), ignore.case = TRUE)] <- "Membrane/Vesicle"
  pw_cat[grepl("immune|cytokine|interleukin|interferon|complement|innate|adaptive", rownames(mat), ignore.case = TRUE)] <- "Immune"
  pw_cat[grepl("metabol|glycolysis|OXPHOS|mitochondri|TCA|fatty acid|lipid", rownames(mat), ignore.case = TRUE)] <- "Metabolism"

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
    annotation_name_side = "left"
  )

  n_uniq_col <- nrow(unique(mat))
  n_uniq_row <- nrow(unique(t(mat)))
  col_k <- max(1, min(3, n_uniq_col - 1))
  row_k <- max(1, min(3, n_uniq_row - 1))

  plot <- ComplexHeatmap::Heatmap(
    t(mat), name = "Signed\n-log10(q)",
    row_names_side    = "left",
    col               = ht_col,
    column_names_rot  = 45,
    bottom_annotation = column_ha,
    show_column_names = FALSE,
    column_names_gp   = gpar(fontsize = 5),
    row_names_gp      = gpar(fontsize = 6),
    row_title_gp      = gpar(fontsize = 7),
    column_title      = rep("", col_k),
    row_title         = rep("", row_k),
    left_annotation   = rowAnnotation(
      Tissue = sub('.*~', '', colnames(mat)),
      col    = list(Tissue = colors_tissue),
      show_legend          = FALSE,
      annotation_name_side = "top",
      width                = unit(3, "mm")
    ),
    row_labels        = sub("\n", "", sub('~.*', '', colnames(mat))),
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
  list(plot = plot, n_pw = n_pw, n_ct = n_ct)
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
  pw$X.Name        <- pw$term
  pw$contrast      <- sub("__.*", "", pw$comparison)
  pw$subset_group  <- sub(".*__", "", pw$comparison)
  pw$Regulation_direction <- ifelse(pw$direction == "up", 1, -1)
  pw$P.value       <- pw$fdr.q.val
  pw$Tissue <- tissue
  if (is.na(pw_collected)[1]) {pw_collected <- pw} else {pw_collected <- rbind(pw_collected, pw)}
}

if (is.na(pw_collected)[1]) {
  message("No pathway files found for FigureS8 — writing placeholder outputs")
  for (f in unlist(snakemake@output)) { pdf(f); plot.new(); title("No data available"); dev.off() }
  quit(save = "no", status = 0)
}
pw_collected <- pw_collected[pw_collected$P.value < 0.05,]
colors_df <- fread("data/colors.csv", strip.white = FALSE)
color_v <- colors_df$Color
names(color_v) <- colors_df$ID

# Greedy gene-overlap deduplication: drop a pathway if Jaccard with any already-kept
# pathway exceeds max_jaccard. Input must be sorted by descending priority.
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

# Select top pathways by occurrence count per condition (same approach as S5)
pw_count <- pw_collected %>%
  group_by(X.Name, contrast, subset_group) %>%
  summarise(PW_count = n(), .groups = "drop")

pw_count_gr1 <- pw_count[pw_count$contrast == "group_4vsgroup_9" & pw_count$subset_group == "HC",]
pw_count_gr2 <- pw_count[pw_count$contrast == "group_4vsgroup_9" & pw_count$subset_group == "LAR",]

# Top pathways selected independently per condition, then deduplicated by gene overlap
lar_sorted <- pw_count_gr2[order(-pw_count_gr2$PW_count), ]
top_lar <- remove_redundant(lar_sorted$X.Name[lar_sorted$PW_count > 30], pw_collected, "X.Name")

hc_sorted <- pw_count_gr1[order(-pw_count_gr1$PW_count), ]
top_hc  <- remove_redundant(hc_sorted$X.Name[hc_sorted$PW_count > 30], pw_collected, "X.Name")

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
  pdf(snakemake@output[[1]]); plot.new(); title("No data available"); dev.off()
} else {
  d <- ht_dims_in(res1$n_pw, res1$n_ct)
  draw_ags <- function() {
    draw(res1$plot, padding = unit(c(4, 1, 2, 2), "mm"),
         annotation_legend_list = list(cat_legend), merge_legend = TRUE)
  }
  save_device_plot(snakemake@output[[1]], draw_ags, width = d$w, height = d$h)
}

if (is.null(res2)) {
  pdf(snakemake@output[[2]]); plot.new(); title("No data available"); dev.off()
} else {
  d <- ht_dims_in(res2$n_pw, res2$n_ct)
  save_device_plot(snakemake@output[[2]], function() {
    draw(res2$plot, padding = unit(c(4, 1, 2, 2), "mm"),
         annotation_legend_list = list(cat_legend), merge_legend = TRUE)
  }, width = d$w, height = d$h)
}
