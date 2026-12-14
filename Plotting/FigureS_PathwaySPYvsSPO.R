suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(stringr)
  library(viridis)
})

source("Scripts/Functions/Plots_theme.R")
source("Scripts/Functions/pathway_clusters.R")
source("Scripts/Functions/correlation.R")

Tissues         <- snakemake@params$tissues
gene_sets       <- snakemake@params$gene_sets
direction       <- snakemake@params$direction
rank_method     <- snakemake@params$rank_method
deg_method      <- snakemake@params$deg_method
celltype_column <- snakemake@params$celltype_column

SPY_LABEL <- "4"
SPO_LABEL <- "9"
POOLED_LABELS <- c("POOLED", "nan", "")

pw <- NULL
for (tissue in Tissues) {
  f <- paste0("Results/", tissue, "/Pathways/pathways_", deg_method,
              "_for_", celltype_column, "_preranked_", rank_method,
              "_", gene_sets, "_", direction, ".csv")
  if (!file.exists(f)) stop("Expected input not found: ", f)
  d <- read.csv(f)
  if (nrow(d) < 1) next
  if (!"fdr.q.val" %in% names(d)) next
  d$Tissue <- tissue
  pw <- if (is.null(pw)) d else rbind(pw, d)
}
if (is.null(pw)) stop("No pathway results could be read.")

pw <- pw[pw$fdr.q.val < 0.05, ]
pw$contrast     <- str_replace(pw$comparison, "__.*", "")
pw$subset_group <- str_replace(pw$comparison, ".*__", "")
pw <- pw[pw$contrast == "HCvsLAR", ]

pooled_rows <- pw[pw$subset_group %in% POOLED_LABELS, ]
catmap <- pw_build_category_map(pooled_rows)
assign_categories <- pw_make_assign_categories(catmap)

counts <- pw %>%
  filter(subset_group %in% c(SPY_LABEL, SPO_LABEL)) %>%
  mutate(stratum = ifelse(subset_group == SPY_LABEL, "SPY", "SPO")) %>%
  count(term, stratum, name = "n_celltypes") %>%
  tidyr::pivot_wider(names_from = stratum, values_from = n_celltypes,
                     values_fill = 0)
if (!all(c("SPY", "SPO") %in% names(counts))) {
  stop("One age stratum has no enriched pathways; cannot draw the comparison.")
}

counts$text <- assign_categories(counts$term)
r <- cor_value(counts$SPY, counts$SPO)
message(sprintf("%d terms enriched in at least one stratum; %s = %.3f",
                nrow(counts), cor_label_text(), r))
message(sprintf("  SPY only %d, SPO only %d, both %d",
                sum(counts$SPO == 0), sum(counts$SPY == 0),
                sum(counts$SPY > 0 & counts$SPO > 0)))

colors <- viridis(n = max(length(catmap$levels), 1))
names(colors) <- if (length(catmap$levels)) catmap$levels else ""

lim <- max(counts$SPY, counts$SPO)

plot <- ggplot() +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              colour = "grey70", linewidth = 0.3) +
  geom_point(data = counts[counts$text == "", ],
             aes(x = SPY, y = SPO),
             colour = "grey70", size = 0.7, alpha = 0.5,
             position = position_jitter(width = 0.25, height = 0.25, seed = 42)) +
  geom_point(data = counts[counts$text != "", ],
             aes(x = SPY, y = SPO, colour = text), size = 1.1, alpha = 0.9,
             position = position_jitter(width = 0.25, height = 0.25, seed = 42)) +
  annotate("text", x = 0, y = lim, label = sprintf("r = %.2f", r),
           hjust = 0, vjust = 1, size = 6 / .pt, colour = "grey30") +
  scale_colour_manual(values = colors, drop = FALSE, name = "") +
  coord_equal(xlim = c(0, lim), ylim = c(0, lim)) +
  xlab("No. of cell types enriched\nyoung adult (SPY)") +
  ylab("No. of cell types enriched\nmature (SPO)") +
  theme_mouseonaut() +
  theme(legend.position = "bottom",
        legend.text     = element_text(size = 6),
        legend.key.size = unit(0.3, "cm"))

save_plot(snakemake@output[[1]], plot, width = 9, height = 10, unit = "cm")
