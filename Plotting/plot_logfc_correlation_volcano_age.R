library(ggplot2)
library(dplyr)
library(ggrepel)

source("Scripts/Functions/Plots_theme.R")
source("Scripts/Functions/correlation.R")

LABEL_THRESH <- 0.25

colors <- read.csv("data/colors.csv")
color_v <- colors$Color
names(color_v) <- colors$ID

Tissues <- snakemake@params$tissues
deg_method <- snakemake@params$deg_method
celltype_column <- snakemake@params$celltype_column
degs_collected <- NA

for (tissue in Tissues){
  degs <- read.csv(paste("Results/", tissue, "/DEGs/de_", deg_method, "_for_", celltype_column, ".csv", sep = ""))
  if (nrow(degs) == 0) next
  degs$Tissue <- tissue
  if (is.na(degs_collected)[1]) {degs_collected <- degs} else {degs_collected <- rbind(degs_collected, degs)}
}

degs_collected$comparison <- paste(degs_collected$contrast, degs_collected$subset_group, sep = "_")
degs_collected$ID <- paste(degs_collected$celltype, degs_collected$Tissue, sep = " ")

correlate_contrasts <- function(comparison_x, comparison_y) {
  dx <- degs_collected[degs_collected$comparison == comparison_x, ]
  dy <- degs_collected[degs_collected$comparison == comparison_y, ]

  only_x <- setdiff(unique(dx$ID), unique(dy$ID))
  only_y <- setdiff(unique(dy$ID), unique(dx$ID))
  if (length(only_x) + length(only_y) > 0) {
    message(sprintf("%s vs %s: %d cell type(s) fitted in only one contrast, excluded",
                    comparison_x, comparison_y, length(only_x) + length(only_y)))
    for (id in sort(c(only_x, only_y))) {
      message(sprintf("  %-45s only in %s", id,
                      if (id %in% only_x) comparison_x else comparison_y))
    }
  }

  paired <- dplyr::inner_join(dx, dy, by = c("gene", "ID"))

  res <- lapply(unique(paired$ID), function(id) {
    sub <- paired[paired$ID == id, ]
    corr <- tryCatch(
      stats::cor.test(sub$avg_log2FC.x, sub$avg_log2FC.y,
                      method = COR_METHOD, exact = FALSE),
      error = function(e) {
        message(sprintf("  cor.test failed for %s: %s", id, conditionMessage(e)))
        NULL
      })
    if (is.null(corr)) return(NULL)
    data.frame(Value         = unname(corr$estimate),
               p_val         = corr$p.value,
               n_genes       = nrow(sub),
               Celltype      = id,
               Celltype_plot = sub$celltype.y[1],
               Tissue        = sub$Tissue.y[1],
               stringsAsFactors = FALSE)
  })
  res <- do.call(rbind, res)
  if (is.null(res) || nrow(res) == 0) {
    stop("No cell type yielded a correlation for ", comparison_x,
         " vs ", comparison_y)
  }

  res$p_val_adj <- p.adjust(res$p_val, method = "BH")
  message(sprintf("%s vs %s: %d cell types, median %s %.3f, median n genes %.1f",
                  comparison_x, comparison_y, nrow(res), cor_symbol_text(),
                  stats::median(res$Value), stats::median(res$n_genes)))
  res
}

corr <- correlate_contrasts("group_4vsgroup_9_HC", "group_4vsgroup_9_LAR")

plot <- ggplot(corr, aes(x = Value, y = -log10(p_val_adj), color = Tissue)) +
  geom_point(alpha = ifelse(abs(corr$Value) > LABEL_THRESH, 1, 0.3)) +
  geom_text_repel(label = ifelse(abs(corr$Value) > LABEL_THRESH,
                                 paste(corr$Celltype_plot, corr$Tissue, sep = "\n"), ""),
                  lineheight = .7, size = 6 / .pt) +
  theme_mouseonaut() + theme(legend.position = "none") +
  ylab("-log10(adj. p-value)") +
  xlab(cor_label_expr(suffix = " of log2(fold-changes)")) +
  scale_color_manual(values = color_v) +
  geom_vline(xintercept =  LABEL_THRESH, linetype = "dashed", color = "gray") +
  geom_vline(xintercept = -LABEL_THRESH, linetype = "dashed", color = "gray") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray")

save_plot(snakemake@output[[1]], plot, width = 6, height = 6, unit = "cm")
