suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(ComplexHeatmap)
  library(circlize)
})

source("Scripts/Functions/Plots_theme.R")
source("Scripts/Functions/pathway_clusters.R")

Tissues         <- snakemake@params$tissues
gene_sets       <- snakemake@params$gene_sets
direction       <- snakemake@params$direction
rank_method     <- snakemake@params$rank_method
deg_method      <- snakemake@params$deg_method
celltype_column <- snakemake@params$celltype_column
n_terms         <- as.integer(snakemake@params$n_terms)

POOLED_LABELS <- c("POOLED", "nan", "")

pw_collected <- NULL
for (tissue in Tissues) {
  f <- paste0("Results/", tissue, "/Pathways/pathways_", deg_method,
              "_for_", celltype_column, "_preranked_", rank_method,
              "_", gene_sets, "_", direction, ".csv")
  if (!file.exists(f)) stop("Expected input not found: ", f)
  pw <- read.csv(f)
  if (nrow(pw) < 1) next
  if (!"fdr.q.val" %in% names(pw)) next
  pw$Tissue <- tissue
  pw_collected <- if (is.null(pw_collected)) pw else rbind(pw_collected, pw)
}
if (is.null(pw_collected)) stop("No pathway results could be read.")

pw_collected <- pw_collected[pw_collected$fdr.q.val < 0.05, ]
pw_collected$contrast     <- str_replace(pw_collected$comparison, "__.*", "")
pw_collected$subset_group <- str_replace(pw_collected$comparison, ".*__", "")
rows <- pw_collected[pw_collected$contrast == "HCvsLAR" &
                     pw_collected$subset_group %in% POOLED_LABELS, ]
if (nrow(rows) == 0) stop("No pooled pathway rows.")

catmap <- pw_build_category_map(rows)
core    <- catmap$core
breadth <- catmap$breadth

usable <- intersect(names(core)[lengths(core) >= LEAD_MIN_GENES],
                    names(catmap$clusters))
sel <- usable[order(-breadth[usable])][seq_len(min(n_terms, length(usable)))]
message(sprintf("heatmap over the %d broadest clustered terms (of %d clustered)",
                length(sel), length(usable)))

if (length(sel) < 2) {
  msg <- sprintf(paste("Pathway cluster heatmap not drawn:\n%d clusterable terms.",
                       "\nThis figure requires a redundant gene-set collection",
                       "\n(it exists to show GO's redundancy structure)."),
                 length(usable))
  message(gsub("\n", " ", msg))
  pdf(snakemake@output[[1]], width = 7, height = 5)
  plot.new(); text(0.5, 0.5, msg, cex = 0.9, col = "grey30")
  dev.off()
  quit(save = "no", status = 0)
}

m <- pw_similarity_matrix(core, sel)

name_theme <- function(terms) {
  flat <- tolower(gsub("_", " ", terms))
  out <- rep("other", length(flat))
  out[grepl("extracellular|matrix", flat)]            <- "ECM (by name)"
  out[grepl("immune|antigen|interferon", flat)]       <- "Immune (by name)"
  out[grepl("muscle|myoblast|myotube|syncytium", flat)] <- "Muscle (by name)"
  out[grepl("ribosom|translation|rrna", flat)]        <- "Ribosome (by name)"
  out[grepl("mitochond|oxidative phosphoryl|respiratory chain|electron transport",
            flat)]                                     <- "Mitochondrial (by name)"
  out
}

assigned <- unname(catmap$map[sel]); assigned[is.na(assigned) | assigned == ""] <- "(uncoloured)"
by_name  <- name_theme(sel)

cluster_levels <- c(catmap$levels, "(uncoloured)")
cluster_cols <- setNames(
  c(viridis::viridis(length(catmap$levels)), "grey85"), cluster_levels)
name_levels <- c("Ribosome (by name)", "Mitochondrial (by name)",
                 "Muscle (by name)", "ECM (by name)", "Immune (by name)", "other")
name_cols <- setNames(c("#7a0177", "#fc8d62", "#d73027", "#4575b4",
                        "#1b9e77", "grey90"), name_levels)

frac_up <- vapply(sel, function(t) {
  v <- rows$nes[rows$term == t]
  v <- v[is.finite(v)]
  if (!length(v)) NA_real_ else sum(v > 0) / length(v)
}, numeric(1))

row_anno <- rowAnnotation(
  `Content cluster` = factor(assigned, levels = cluster_levels),
  `Name suggests`   = factor(by_name,  levels = name_levels),
  `Fraction up`     = unname(frac_up),
  col = list(`Content cluster` = cluster_cols,
             `Name suggests`   = name_cols,
             `Fraction up`     = colorRamp2(c(0, 0.5, 1),
                                            c("#2166ac", "grey92", "#b2182b"))),
  annotation_name_gp = gpar(fontsize = 6),
  simple_anno_size = unit(0.3, "cm")
)

LABEL_CHARS <- 58
LABEL_WIDTH <- 29

short <- function(x) {
  x <- str_to_title(gsub("_", " ", sub("^GO(BP|CC|MF)_", "", x)))
  str_wrap(str_trunc(x, LABEL_CHARS), width = LABEL_WIDTH)
}

ht <- Heatmap(
  m,
  name            = "Leading-edge\noverlap",
  col             = colorRamp2(c(0, 0.4, 1), c("white", "#fdbb84", "#b30000")),
  left_annotation = row_anno,
  row_labels      = short(rownames(m)),
  show_column_names = FALSE,
  row_names_gp    = gpar(fontsize = 4.5),
  clustering_distance_rows    = function(x) as.dist(1 - x),
  clustering_distance_columns = function(x) as.dist(1 - x),
  clustering_method_rows      = "average",
  clustering_method_columns   = "average",
  show_row_dend    = TRUE,
  show_column_dend = FALSE,
  row_dend_width   = unit(0.8, "cm"),
  heatmap_legend_param = list(labels_gp = gpar(fontsize = 6),
                              title_gp  = gpar(fontsize = 6))
)

save_device_plot(snakemake@output[[1]],
                 function() draw(ht, merge_legend = TRUE),
                 width = 18, height = 22)

cat("\n=== pathway cluster heatmap ===\n")
cat(sprintf("terms shown                 : %d\n", length(sel)))
cat(sprintf("overlap threshold           : %.2f\n", SIM_THRESH))
disagree <- sel[by_name == "Muscle (by name)" &
                grepl("ribosom", assigned, ignore.case = TRUE)]
cat(sprintf("muscle-named terms assigned to a ribosomal cluster: %d\n",
            length(disagree)))
for (t in disagree) cat(sprintf("    %s\n", t))
