library(ggplot2)
library(dplyr)
library(data.table)
library(ggrepel)
library(cowplot)
library(patchwork)

source("Unknown_Rscripts/Plots_theme.R")

dataset <- read.csv("Results/QPCA_Celltype_Tissue.csv")


Tissues <- snakemake@params$tissues
colors = fread("data/colors.csv", strip.white = F)
color_v = colors$Color
names(color_v) = colors$ID

qpca_collected <- NA

for (tissue in Tissues[!Tissues %in% c("Kidney", "Skeletal_Stem_Cells")]){
  qpca <- read.csv(paste("Results/", tissue, "/QPCA_values.csv", sep = ""))
  if (is.na(qpca_collected)[1]) {qpca_collected <- qpca} else {qpca_collected <- rbind(qpca_collected, qpca)}
}

plot1 <- ggplot(qpca_collected, aes(x= age*100, y = group*100, color = tissue, size = group/age)) + geom_point() + theme_mouseonaut() + 
  scale_y_continuous(limits = c(0,50))+scale_x_continuous(limits = c(0,25), breaks = c(0, 10, 20, 30,40))+
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray")+ 
  geom_text_repel(data=subset(qpca_collected, group>0.30), aes(label = tissue), size = 2.5) + theme(legend.position = "None")+#+ xlim(0, 0.6)+ ylim(0, 0.6)
  scale_size_continuous(range = c(0.5, 2.5)) + scale_color_manual(values=color_v) + xlab("") + ylab("% Variance explained by condition")+ ggtitle("Tissue") + theme(plot.title = element_text(size = 8))




plot2 <- ggplot(dataset, aes(x = age*100, y = group*100, color = tissue, label = celltype))+
  geom_point(size = 1)+ geom_text_repel(size = 2.5)+ 
  scale_color_manual(values = color_v)+ 
  theme_mouseonaut()+ theme(legend.position = "none")+ 
  xlab("% Variance explained by age")+ 
  ylab("% Variance explained by condition")+ geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray")+ 
  scale_x_continuous(limits = c(0,75))+ scale_y_continuous(limits = c(0,75))+ ggtitle("Celltype") + theme(plot.title = element_text(size = 8))+ ylab("")+ theme(legend.position = "None")

plot <- plot1 + plot2 + plot_layout(widths = c(1, 2))
save_plot(snakemake@output[[1]], plot, width = 11, height = 7, unit = "cm")
