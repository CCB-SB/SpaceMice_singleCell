library(ggplot2)
library(dplyr)
library(ggrepel)

source("Unknown_Rscripts/Plots_theme.R")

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

degs_gr1 <- degs_collected[degs_collected$comparison == "HCvsLAR_4",]
degs_gr2 <- degs_collected[degs_collected$comparison == "HCvsLAR_9",]

degs_gr1 <- degs_gr1[degs_gr1$gene %in% degs_gr2$gene,]
degs_gr2 <- degs_gr2[degs_gr2$gene %in% degs_gr1$gene,]


degs <- degs_gr1 %>% right_join(degs_gr2, by= c("gene", "ID"))

Correlation <- NA
for (cellt in unique(degs$ID)){
  #for (cont in unique(degs$comparison[degs$ID == cellt])){
  tryCatch(
    {
      corr <- cor.test(degs$avg_log2FC.x[degs$ID == cellt], degs$avg_log2FC.y[degs$ID == cellt], method=c("pearson", "kendall", "spearman"))
      res <- data.frame(Value = corr$estimate, p_val = corr$p.value, Celltype = cellt, Celltype_plot = degs$celltype.y[degs$ID == cellt][1], Tissue = degs$Tissue.y[degs$ID == cellt][1])
      if (any(is.na(Correlation))) {Correlation <- res} else {Correlation <- rbind(Correlation, res)}
    },
    error=function(cond) {
      print(cond)
    })
  # }
}

Correlation$p_val_adj <- p.adjust(Correlation$p_val, method = "BH", n = length(unique(degs$ID)))
Correlation_SP <- Correlation


degs_gr1 <- degs_collected[degs_collected$comparison == "group_4vsgroup_9_HC",]
degs_gr2 <- degs_collected[degs_collected$comparison == "group_4vsgroup_9_LAR",]

degs_gr1 <- degs_gr1[degs_gr1$gene %in% degs_gr2$gene,]
degs_gr2 <- degs_gr2[degs_gr2$gene %in% degs_gr1$gene,]

degs <- degs_gr1 %>% right_join(degs_gr2, by= c("gene", "ID"))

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
Correlation_AG <- Correlation

Correlation <- merge(Correlation_SP, Correlation_AG, by = "Celltype")


### Figure 4 c

corr <- Correlation_AG
plot <- ggplot(corr, aes(x = Value, y = -log10(p_val_adj), color = Tissue)) +
  geom_point(alpha = ifelse(abs(corr$Value) > 0.25, 1, 0.3)) +
  geom_text_repel(label = ifelse(abs(corr$Value) > 0.25, paste(corr$Celltype_plot, corr$Tissue, sep = "\n"), ""),
                  lineheight = .7, size = 6 / .pt) +
  theme_mouseonaut() + theme(legend.position = "none") +
  ylab("-log10(adj. p-value)") + xlab("Correlation of log2(fold-changes)") +
  scale_color_manual(values = color_v) +
  geom_vline(xintercept =  0.25, linetype = "dashed", color = "gray") +
  geom_vline(xintercept = -0.25, linetype = "dashed", color = "gray") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray")

save_plot(snakemake@output[[1]], plot, width = 6, height = 6, unit = "cm")
