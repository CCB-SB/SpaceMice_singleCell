
library(data.table)
#library(ggimage)
library(Seurat)
library(ggplot2)
library(dplyr)
library(viridis)
source("Unknown_Rscripts/Plots_theme.R")
#space_mice <- readRDS("/local/s8frgran/Space_Mice_SingleCell/data/data/Complete_Dataset/AnnotatedObject_cleaned_union_new.rds")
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

data_cl9 <- as.data.frame(table(space_mice$group[space_mice$seurat_clusters== 9]))

data_cl3 <- as.data.frame(table(space_mice$group[space_mice$seurat_clusters== 3]))
data_cl1 <- as.data.frame(table(space_mice$group[space_mice$seurat_clusters== 1]))

plotCirclePlot <- function(data, threshold, cluster) {
  data$prop <- data$Freq / sum(data$Freq)
  data$Var1 <- factor(data$Var1, levels = data$Var1[order(data$prop, decreasing = T)])
  
  data <- data %>%
    arrange(desc(Var1)) %>%
    mutate(lab.ypos = cumsum(prop) - 0.5*prop)
  
  plot <- ggplot(data, aes(x = "", y = prop, fill = Var1)) +
    geom_bar(width = 1, stat = "identity", color = "black", alpha = 0.5) +
    coord_polar("y", start = 0)+
    geom_text(data = data[data$prop > threshold,], aes(y = lab.ypos, label = Var1), color = "black")+ 
    scale_fill_manual(values = c(viridis(10, direction = -1), viridis(30, direction = -1)))+#discrete=TRUE, direction = 1, alpha = 0.8) + #grey(start = 0.2, end = 0.8) +
    theme_void()+ theme(legend.position ="none", plot.title = element_blank())
  return(plot)
}
plot <- plotCirclePlot(data_cl9, threshold = 0.09, "9")
save_plot(snakemake@output[[1]], plot, width = 3, height = 3)
plot <- plotCirclePlot(data_cl3, threshold = 0.1, "3")
save_plot(snakemake@output[[2]], plot, width = 3, height = 3)
plot <- plotCirclePlot(data_cl1, threshold = 0.1, "1")
save_plot(snakemake@output[[3]], plot, width = 3, height = 3)
