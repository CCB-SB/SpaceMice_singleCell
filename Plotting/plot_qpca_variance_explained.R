library(ggplot2)
library(dplyr)
library(data.table)
library(ggrepel)
library(cowplot)
library(patchwork)

source("Scripts/Functions/Plots_theme.R")

dataset <- read.csv("Results/QPCA_Celltype_Tissue.csv")

Tissues <- snakemake@params$tissues
colors = fread("data/colors.csv", strip.white = F)
color_v = colors$Color
names(color_v) = colors$ID

qpca_collected <- NA

source("Scripts/Functions/tissue_eligibility.R")
eligible_tissues <- tissues_with_complete_design(Tissues)

n_celltypes_before <- nrow(dataset)
dataset <- dataset[dataset$tissue %in% eligible_tissues, , drop = FALSE]
if (nrow(dataset) == 0) {
  stop("No cell types left after the complete-design filter. Do the tissue names in ",
       "Results/QPCA_Celltype_Tissue.csv match the tissue names used by the pipeline?")
}
message(sprintf(
  "Cell-type PVCA: %d of %d cell types retained, %d dropped for an incomplete condition x age design",
  nrow(dataset), n_celltypes_before, n_celltypes_before - nrow(dataset)))

for (tissue in eligible_tissues){
  qpca <- read.csv(paste("Results/", tissue, "/QPCA_values.csv", sep = ""))
  if (is.na(qpca_collected)[1]) {qpca_collected <- qpca} else {qpca_collected <- rbind(qpca_collected, qpca)}
}

plot1 <- ggplot(qpca_collected, aes(x= age*100, y = group*100, color = tissue, size = group/age)) + geom_point() + theme_mouseonaut() + 
  scale_y_continuous(limits = c(0,50))+scale_x_continuous(limits = c(0,25), breaks = c(0, 10, 20, 30,40))+
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray")+ 
  geom_text_repel(data=subset(qpca_collected, group>0.30), aes(label = tissue), size = 2.5) + theme(legend.position = "None")+
  scale_size_continuous(range = c(0.5, 2.5)) + scale_color_manual(values=color_v) + xlab("") +
  ylab("% Variance explained\nby condition") + ggtitle("Tissue") +
  theme(aspect.ratio = 1.4, plot.title = element_text(size = 8), plot.margin = margin(0.5, 1, 0.5, 1, "mm"))

plot2 <- ggplot(dataset, aes(x = age*100, y = group*100, color = tissue, label = celltype))+
  geom_point(size = 1)+ geom_text_repel(size = 2.5)+ 
  scale_color_manual(values = color_v)+ 
  theme_mouseonaut()+ theme(legend.position = "none")+ 
  xlab("% Variance explained by age")+ 
  ylab("% Variance explained by condition")+ geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray")+ 
  scale_x_continuous(limits = c(0,75))+ scale_y_continuous(limits = c(0,75))+ ggtitle("Celltype") +
  theme(aspect.ratio = 1, plot.title = element_text(size = 8), plot.margin = margin(0.5, 1, 0.5, 1, "mm"))+ ylab("")+ theme(legend.position = "None")

plot <- plot1 + plot2 + plot_layout(widths = c(.7, 1))
save_plot(snakemake@output[[1]], plot, width = 11, height = 7, unit = "cm")
