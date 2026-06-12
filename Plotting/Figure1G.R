library(ggplot2)
library(dplyr)
library(data.table)
library(ggpubr)
library(ggplotify)
library(ggrepel)

source("Unknown_Rscripts/Plots_theme.R")

colors = fread("data/colors.csv", strip.white = F)
color_v = colors$Color
names(color_v) = colors$ID

Tissues <- snakemake@params$tissues
deg_method <- snakemake@params$deg_method
celltype_column <- snakemake@params$celltype_column

calculate_corr <- function(degs1, degs2){
  degs1 <- degs1[degs1$gene %in% degs2$gene,]
  degs2 <- degs2[degs2$gene %in% degs1$gene,]
  
  degs <- degs1 %>% right_join(degs2, by= c("gene", "ID"))
  
  Correlation <- NA
  for (cellt in unique(degs$ID)){
    tryCatch(
      {
        corr <- cor.test(degs$avg_log2FC.x[degs$ID == cellt], degs$avg_log2FC.y[degs$ID == cellt], method=c("pearson", "kendall", "spearman"))
        res <- data.frame(Value = corr$estimate, p_val = corr$p.value, Celltype = cellt, Celltype_plot = degs$celltype.y[degs$ID == cellt][1], Tissue = degs$Tissue.y[degs$ID == cellt][1])
        if (any(is.na(Correlation))) {Correlation <- res} else {Correlation <- rbind(Correlation, res)}
      },
      error=function(cond) {
        print(cond)
      })
  }
  
  Correlation$p_val_adj <- p.adjust(Correlation$p_val, method = "BH", n = length(unique(degs$ID)))
  return(Correlation)
}

degs_unfiltered <- NA
for (tissue in Tissues){
  degs <- read.csv(paste("Results/", tissue, "/DEGs/de_", deg_method, "_for_", celltype_column, ".csv", sep = ""))
  if (nrow(degs) == 0) next
  degs$Tissue <- tissue
  if (is.na(degs_unfiltered)[1]) {degs_unfiltered <- degs} else {degs_unfiltered <- rbind(degs_unfiltered, degs)}
}
degs_unfiltered$comparison <- paste(degs_unfiltered$contrast, degs_unfiltered$subset_group, sep = "_")
degs_unfiltered$ID <- paste(degs_unfiltered$celltype, degs_unfiltered$Tissue, sep = " ")

# Calculate correlations between SPY and SPO
degs_gr1 <- degs_unfiltered[degs_unfiltered$comparison == "HCvsLAR_4",]
degs_gr2 <- degs_unfiltered[degs_unfiltered$comparison == "HCvsLAR_9",]
Correlation_SP <- calculate_corr(degs_gr1, degs_gr2)

# Calculate Correlations between AGS and AGE
degs_gr1 <- degs_unfiltered[degs_unfiltered$comparison == "group_4vsgroup_9_HC",]
degs_gr2 <- degs_unfiltered[degs_unfiltered$comparison == "group_4vsgroup_9_LAR",]
Correlation_AG <- calculate_corr(degs_gr1, degs_gr2)

Correlation <- merge(Correlation_SP, Correlation_AG, by = "Celltype")

med_x <- median(Correlation$Value.x, na.rm = TRUE)
sd_x  <- sd(Correlation$Value.x,     na.rm = TRUE)
med_y <- median(Correlation$Value.y, na.rm = TRUE)
sd_y  <- sd(Correlation$Value.y,     na.rm = TRUE)

# Data-driven axis limits with 10% padding
pad_x <- diff(range(Correlation$Value.x, na.rm = TRUE)) * 0.12
pad_y <- diff(range(Correlation$Value.y, na.rm = TRUE)) * 0.12
x_lim <- c(floor((min(Correlation$Value.x, na.rm = TRUE) - pad_x) * 10) / 10,
           ceiling((max(Correlation$Value.x, na.rm = TRUE) + pad_x) * 10) / 10)
y_lim <- c(floor((min(Correlation$Value.y, na.rm = TRUE) - pad_y) * 10) / 10,
           ceiling((max(Correlation$Value.y, na.rm = TRUE) + pad_y) * 10) / 10)

# Clamp arrow extents to axis limits so they never overdraw
arr_x0 <- max(med_x - sd_x, x_lim[1])
arr_x1 <- min(med_x + sd_x, x_lim[2])
arr_y0 <- max(med_y - sd_y, y_lim[1])
arr_y1 <- min(med_y + sd_y, y_lim[2])

# Fixed positions for the summary arrows (just inside the axis limits)
arrow_y_pos <- y_lim[1] + diff(y_lim) * 0.03   # horizontal arrow sits near bottom
arrow_x_pos <- x_lim[2] - diff(x_lim) * 0.04   # vertical arrow sits near right edge

plot <- ggplot(Correlation, aes(x = Value.x, y = Value.y, color = Tissue.x, alpha = 0.9 + (p_val_adj.x< 0.05 & p_val_adj.y < 0.05)*0.1, label = Celltype)) +
  geom_point()+
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray") + geom_vline(xintercept = 0, linetype = "dashed", color = "gray")+
  # Horizontal arrow — SPY/SPO median ± SD
  annotate("segment",
           x = arr_x0, xend = arr_x1, y = arrow_y_pos, yend = arrow_y_pos,
           arrow = arrow(ends = "both", length = unit(0.04, "inches"), type = "closed"),
           color = "black", linewidth = 0.4) +
  annotate("point", x = med_x, y = arrow_y_pos, size = 1.5, color = "black") +
  annotate("text",
           x = med_x, y = arrow_y_pos + 0.04,
           label = sprintf("r = %.2f ± %.2f", med_x, sd_x),
           size = 6 / .pt, hjust = 0.5, color = "black") +
  # Vertical arrow — AGE/AGS median ± SD
  annotate("segment",
           x = arrow_x_pos, xend = arrow_x_pos, y = arr_y0, yend = arr_y1,
           arrow = arrow(ends = "both", length = unit(0.04, "inches"), type = "closed"),
           color = "black", linewidth = 0.4) +
  annotate("point", x = arrow_x_pos, y = med_y, size = 1.5, color = "black") +
  annotate("text",
           x = arrow_x_pos - 0.04, y = med_y,
           label = sprintf("r = %.2f ± %.2f", med_y, sd_y),
           size = 6 / .pt, hjust = 0.5, angle = 90, color = "black") +
  scale_x_continuous(limits = x_lim) + scale_y_continuous(limits = y_lim) +
  theme_mouseonaut() + xlab("Correlation FCs in SPY and SPO") + ylab("Correlation FCs in AGE and AGS") +
  guides(alpha = FALSE, color = guide_legend(ncol = 1)) +
  scale_color_manual(values = color_v) + labs(color = "Tissue") +
  geom_text_repel(
    data = subset(Correlation,
                  (p_val_adj.x < 0.05 & Value.x > quantile(Value.x, 0.92, na.rm = TRUE)) |
                  (p_val_adj.y < 0.05 & Value.y < quantile(Value.y, 0.08, na.rm = TRUE)) |
                  (p_val_adj.x < 0.05 & Value.x < quantile(Value.x, 0.05, na.rm = TRUE))),
    aes(label = Celltype_plot.x),
    size = 5 / .pt,
    max.overlaps = 12,
    segment.size = 0.2,
    segment.color = "grey60",
    inherit.aes = TRUE
  )

my_legend <- get_legend(plot)
legend = as.ggplot(my_legend)

plot <- plot + theme(legend.position = "none")

save_plot(snakemake@output[[1]], plot, width = 7, height = 7, unit = "cm")

save_plot(snakemake@output[[2]], legend, width = 60, height = 180, unit="mm")
