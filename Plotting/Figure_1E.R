library(ggplot2)
library(dplyr)
library(stringr)
library(data.table)
library(cowplot)
library(aplot)

source("Unknown_Rscripts/Plots_theme.R")

colors <- read.csv("data/colors.csv")
color_v <- colors$Color
names(color_v) <- colors$ID

celltype_overview <- read.csv("data/celltype_info_updated.csv")

sample_list <- NA
Tissues <- snakemake@params$tissues
sample_list <- lapply(Tissues, function(tissue) readRDS(paste("/local/s8frgran/Space_Mice_SingleCell/data/data/", tissue, "/AnnotatedObject_cleaned_wAgeGroup.rds", sep = "")))

sample_list_meta <- lapply(sample_list, function(x) x@meta.data)
sample_list_meta <- rbindlist(sample_list_meta, fill = T)

ct_map <- celltype_overview[, c("CellOntology_Name", "tissue", "Overview_CellID", "Overview2")]
sample_list_meta <- merge(as.data.frame(sample_list_meta), ct_map,
                          by = c("CellOntology_Name", "tissue"), all.x = TRUE)
names(sample_list_meta)[names(sample_list_meta) == "Overview_CellID"] <- "celltype_overview1"
names(sample_list_meta)[names(sample_list_meta) == "Overview2"]       <- "celltype_overview2"

#DimPlot(space_mice, group.by = "celltype_overview1")
meta <- sample_list_meta #space_mice@meta.data
data_to_plot <- meta %>% group_by(celltype_overview2, tissue) %>% summarise(n = n())
data_to_plot <- as.data.frame(data_to_plot)

ag_count <- meta %>% group_by(celltype_overview2, tissue, group) %>% summarise(n = n())
ag_count <- as.data.frame(ag_count)
ag_count_total <- meta %>% group_by(celltype_overview2, tissue) %>% summarise(ratio = n())
ag_count <- merge(ag_count, ag_count_total, by = c("celltype_overview2", "tissue"))
ag_count$ratio <- ag_count$n / ag_count$ratio
ag_count <- ag_count[ag_count$group == "LAR", colnames(ag_count) %in% c("celltype_overview2","tissue","ratio")]
data_to_plot <- merge(data_to_plot, ag_count, by = c("celltype_overview2","tissue"))

order <- meta %>% group_by(celltype_overview2) %>% summarise(n = n())
order_ct <- order$celltype_overview2[order(order$n, decreasing = T)]
order <- meta %>% group_by(tissue) %>% summarise(n = n())
order_ti <- order$tissue[order(order$n, decreasing = T)]
data_to_plot$celltype_overview2 <- factor(
  ifelse(as.character(data_to_plot$celltype_overview2) %in% order_ct[1:8],
         as.character(data_to_plot$celltype_overview2), "Others"),
  levels = c(as.character(order_ct[1:8]), "Others"))

data_to_plot$tissue <- str_replace_all(data_to_plot$tissue, "_", " ")
order_ti <- str_replace_all(order_ti, "_", " ")
data_to_plot$tissue <- factor(data_to_plot$tissue, levels = order_ti)
names(color_v) <- str_replace_all(names(color_v), "_", " ")
plot <- ggplot(data_to_plot[!is.na(data_to_plot$celltype_overview2),], # & data_to_plot$celltype_overview2 %in% order_ct[1:8]
               aes(x = celltype_overview2, y = tissue, size = n, color = tissue, fill = tissue), alpha = .5)+ 
  geom_point(shape = 21)+ ylab("")+ xlab("")+theme_mouseonaut()+ theme(axis.text.x = element_text(angle = 45, hjust = 1))+ 
  scale_color_manual(values = color_v)+scale_fill_manual(values = color_v)+ labs(size = "No. of cells")+ guides(color = "none", fill = "none")+ 
  scale_size_continuous(range = c(.1,2.5), breaks = c(100,500, 1000,5000, 10000, 50000))

print(data_to_plot$celltype_overview2)
colors <- c("#fde0dd","#fcbba1","#fb6a4a","#ece7f2","#d0d1e6","#a6bddb","#74a9cf","#3690c0","#0570b0","#045a8d","#023858","#fa9fb5", "#dd3497","#7a0177","#969696")
names(colors) <- c("Skeletal muscle","Smooth muscle","Cardiac muscle cell", "Connective tissue cell","Stem/Progenitor cell","Erythrocyte","Platelet","Epithelial cell","Dendritic cell","Plasma cell","Neuron","Endothelial cell","Glia cell","Immune Cell","Others")

bar <- ggplot(data_to_plot[!is.na(data_to_plot$celltype_overview2),], #  & data_to_plot$celltype_overview2 %in% order_ct[1:8]
               aes(x = celltype_overview2, y = 1, fill = celltype_overview2))+ 
  geom_tile()+ ylab("")+ xlab("")+theme_mouseonaut()+ 
  theme(axis.text = element_blank(), axis.title = element_blank(), axis.ticks = element_blank(), axis.line = element_blank())+ 
  scale_fill_manual(values = colors)+  guides(color = "none", fill = "none")

p <- plot %>% insert_top(bar, height = 0.05)
save_plot(snakemake@output[[1]], p, width = 9, height = 8, unit = "cm")
