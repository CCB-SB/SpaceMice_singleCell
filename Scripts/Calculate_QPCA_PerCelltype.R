library(ggpubr)
library(Seurat)
library(Biobase)
library(ggplot2)
library(yaml)
library(cowplot)
library(ggrepel)
library(data.table)
set.seed(42)
Tissues <- c("BAT", "Blood", "Bone", "Diaphragm","Eye", "GAT", "Heart_Atria", "Heart_Ventricles",  "Large_Intestine", "Limb_Muscle",  "Lung", "Marrow", "MAT","Myeloid_Cerebellum", "Myeloid_Forebrain", "Myeloid_Hippocampus", "Non-myeloid_Hippocampus", "Non-myeloid_Cerebellum", "Non-myeloid_Forebrain", "Pancreas", "SCAT", "Skeletal_Stem_Cells","Liver")

dataset <- read.csv("Results/QPCA_Celltype_Tissue.csv")
colors = fread("colors.csv", strip.white = F)
color_v = colors$Color
names(color_v) = colors$ID

plot <- ggplot(dataset, aes(x = age, y = group, color = tissue, label = celltype))+
  geom_point()+ geom_text_repel()+ 
  scale_color_manual(values = color_v)+ 
  theme_classic()+ theme(legend.position = "none")+ 
  xlab("% Variance explained by age")+ 
  ylab("% Variance explained by group")+ geom_abline(intercept = 0, slope = 1)+ 
  scale_x_continuous(limits = c(0,0.75))+ scale_y_continuous(limits = c(0,0.75))

ggsave("Plots_For_Paper/QPCA_Celltype_Tissue.pdf", plot, width = 3.5, height = 3.5)

qpca_collected <- NA

for (tissue in Tissues){
  qpca <- read.csv(paste("Results/", tissue, "/QPCA_values.csv", sep = ""))
  if (is.na(qpca_collected)[1]) {qpca_collected <- qpca} else {qpca_collected <- rbind(qpca_collected, qpca)}
}

plot1 <- ggplot(qpca_collected, aes(x= age*100, y = group*100, color = tissue, size = group/age)) + geom_point() + theme_classic() + 
  scale_y_continuous(limits = c(0,75))+scale_x_continuous(limits = c(0,20), breaks = c(0, 10, 20))+
  geom_abline(intercept = 0, slope = 1)+ 
  geom_text_repel(data=subset(qpca_collected, group>0.35), aes(label = tissue), size = 4) + theme(legend.position = "None")+
  scale_color_manual(values=color_v) + xlab("") + ylab("% Variance explained by condition")+ ggtitle("Tissue")

plot2 <- ggplot(dataset, aes(x = age*100, y = group*100, color = tissue, label = celltype))+
  geom_point()+ geom_text_repel()+ 
  scale_color_manual(values = color_v)+ 
  theme_classic()+ theme(legend.position = "none")+ 
  xlab("% Variance explained by age")+ 
  ylab("% Variance explained by condition")+ geom_abline(intercept = 0, slope = 1)+ 
  scale_x_continuous(limits = c(0,75))+ scale_y_continuous(limits = c(0,75))+ ggtitle("Celltype")+ ylab("")

plot <- ggarrange(plot1, plot2, nrow = 1, widths = c(1, 2), height = c(1,1))
ggsave("Plots_For_Paper/QPCA_compariative.pdf", plot, width = 8, height = 4)

