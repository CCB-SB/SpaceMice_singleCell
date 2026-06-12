library(ggplot2)
library(ggrepel)
library(stringr)

source("Unknown_Rscripts/Plots_theme.R")

colors <- read.csv("data/colors.csv")
color_v <- colors$Color
names(color_v) <- colors$ID

Tissues <- snakemake@params$tissues
deg_method <- snakemake@params$deg_method
celltype_column <- snakemake@params$celltype_column


degs_collected <- NA
for (tissue in Tissues){
  degs <- read.csv(paste("Results/", tissue, "/DEGs/de_", deg_method, "_for_", celltype_column, "_FCandP_filtered.csv", sep = ""))
  if (nrow(degs) < 1) next
  degs$Tissue <- tissue
  if (is.na(degs_collected)[1]) {degs_collected <- degs} else {degs_collected <- rbind(degs_collected, degs)}
}
degs_collected$comparison <- paste(degs_collected$contrast, degs_collected$subset_group, sep = "_")


degs_collected$ID <- paste(degs_collected$celltype, degs_collected$Tissue, sep = " ")
deg_list1 <- degs_collected[degs_collected$comparison == "HCvsLAR_4",]
deg_list2 <- degs_collected[degs_collected$comparison == "HCvsLAR_9",]

#merged_data <- merge(deg_list1, deg_list2, by = "celltype", suffixes = c("_List1", "_List2"))



celltypes <- unique(degs_collected$celltype)
ids <- unique(degs_collected$ID)
deg_counts <- data.frame(
  Zelltyp = sapply(ids, function(z) degs_collected$celltype[degs_collected$ID == z][1]),
  Tissue = sapply(ids, function(z) degs_collected$Tissue[degs_collected$ID == z][1]),
  Anzahl_DEGs_List1 = sapply(ids, function(z) length(deg_list1$gene[deg_list1$ID == z])),
  Anzahl_DEGs_List2 = sapply(ids, function(z) length(deg_list2$gene[deg_list2$ID == z]))
)

# Scatter-Plot erstellen
library(ggplot2)

plot <- ggplot(deg_counts, aes(y = Anzahl_DEGs_List1, x = Anzahl_DEGs_List2, color = Tissue)) +
  geom_point() +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray") +
  labs(y = "No. DEGs in SPY",
       x = "No. DEGs in SPO",
       color = "Zelltyp") + scale_x_continuous(limits = c(0,max(c(deg_counts$Anzahl_DEGs_List1, deg_counts$Anzahl_DEGs_List2))+1))+ scale_y_continuous(limits = c(0,max(c(deg_counts$Anzahl_DEGs_List1, deg_counts$Anzahl_DEGs_List2))+1))+
  scale_color_manual(values = color_v)+ 
  theme_mouseonaut()+ geom_text_repel(data = deg_counts, aes(label = paste(str_replace(Zelltyp, " cell", ""), Tissue, sep ="\n")),lineheight = .7 , size = 6 / .pt)+ theme(legend.position = "none")

save_plot(snakemake@output[[1]], plot, width = 6, height = 6, unit = "cm")
