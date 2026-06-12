
library(data.table)
#library(ggimage)
library(Seurat)
library(ggplot2)
library(dplyr)
library(viridis)
source("Unknown_Rscripts/Plots_theme.R")
space_mice <- readRDS(snakemake@input[[1]])

#space_mice <-  ScaleData(space_mice, vars.to.regress = "tissue")
#space_mice <- RunPCA(space_mice)

#space_mice <- FindNeighbors(space_mice, dims = 1:15)
#space_mice <- FindClusters(space_mice, resolution = 0.3)

space_mice <- RunUMAP(space_mice, dims = 1:15, n.neighbors = 5, n.epochs = 3000, min.dist =  0.1, spread = 0.1)
space_mice$age[space_mice$age == 4] <- 3
space_mice$age[space_mice$age == 9] <- 8
colors = fread("data/colors.csv", strip.white = F)
color_v = colors$Color
names(color_v) = colors$ID

info <- data.frame(clusters = space_mice$seurat_clusters, age = factor(space_mice$age), group = space_mice$group, celltype = space_mice$Overview_CellID, tissue = space_mice$tissue)

info_gr <- info %>% group_by(clusters, celltype) %>% summarise(n = n())
p1 <- ggplot(info_gr, aes(x = clusters, fill =celltype, y = n) )+ 
  geom_bar(stat = "identity")+ 
  scale_fill_viridis_d()+
  theme_mouseonaut()+ ylab("Number of cells")+ xlab("Cluster")+ theme(legend.position = "bottom", plot.title = element_blank())

info_gr <- info %>% group_by(clusters, tissue) %>% summarise(n = n())
p2 <- ggplot(info_gr, aes(x = clusters, fill =tissue, y = n) )+ 
  geom_bar(stat = "identity")+ 
  scale_fill_manual(values = color_v)+
  theme_mouseonaut()+ ylab("Number of cells")+ xlab("Cluster")+ theme(legend.position = "none", plot.title = element_blank())

info_gr <- info %>% group_by(clusters, age) %>% summarise(n = n())
p3 <- ggplot(info_gr, aes(x = clusters, fill =age, y = n) )+ 
  geom_bar(stat = "identity")+ 
  scale_fill_viridis_d()+
  theme_mouseonaut()+ ylab("Number of cells")+ xlab("Cluster")+ theme(legend.position = "bottom", plot.title = element_blank())

info_gr <- info %>% group_by(clusters, group) %>% summarise(n = n())
p4 <- ggplot(info_gr, aes(x = clusters, fill =group, y = n) )+ 
  geom_bar(stat = "identity")+ 
  scale_fill_manual(values = c("red", "blue"))+
  theme_mouseonaut()+ ylab("Number of cells")+ xlab("Cluster")+ theme(legend.position = "bottom", plot.title = element_blank())

plot <- p2 + p3 + p4
save_plot(snakemake@output[[1]], plot, width = 18.4, height = 12.7, unit = "cm")
