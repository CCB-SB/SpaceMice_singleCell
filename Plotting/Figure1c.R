library(ggplot2)
library(data.table)
library(stringr)
source("Unknown_Rscripts/Plots_theme.R")
library(Seurat)
library(dplyr)
library(viridis)
library(rsvg)
library(grid)
library(png)


colors = fread("data/colors.csv", strip.white = F)
color_v = colors$Color
names(color_v) = colors$ID

sample_list <- NA
#test <- readRDS(paste("/local/s8frgran/Space_Mice_SingleCell/data/data/", "Skeletal_Stem_Cells", "/AnnotatedObject_cleaned.rds", sep = ""))

Tissues <- snakemake@params$tissues

sample_list <- lapply(Tissues, function(tissue) readRDS(paste("/local/s8frgran/Space_Mice_SingleCell/data/data/", tissue, "/AnnotatedObject_cleaned_wAgeGroup.rds", sep = "")))

sample_list_HC_Y <- sapply(sample_list, function(tissue) ncol(subset(tissue, subset = group == "HC" & age == 4)))
sample_list_HC_O <- sapply(sample_list, function(tissue) ncol(subset(tissue, subset = group == "HC" & age == 9)))
sample_list_LAR_Y <- sapply(sample_list, function(tissue) tryCatch({ncol(subset(tissue, subset = group == "LAR" & age == 4))}, error = function(e) {0}))
sample_list_LAR_O <- sapply(sample_list, function(tissue) ncol(subset(tissue, subset = group == "LAR" & age == 9)))
#sample_list <- NA

Overall_Number <- sample_list_HC_Y + sample_list_HC_O + sample_list_LAR_Y + sample_list_LAR_O
Expected_Number <- Overall_Number/4
Deviation <- (sample_list_HC_Y/Overall_Number - 0.25)^2 + abs(sample_list_HC_O/Overall_Number - 0.25)^2+ abs(sample_list_LAR_Y/Overall_Number - 0.25)^2+ abs(sample_list_LAR_O/Overall_Number - 0.25)^2
#Deviation <- Deviation / Overall_Number
names(Deviation) <- Tissues
Deviation <- Deviation[order(Deviation, decreasing = T)]

data_to_plot <- data.frame(Tissue = rep(Tissues, 4) , NumCells = c(sample_list_HC_Y,sample_list_HC_O, -sample_list_LAR_Y, -sample_list_LAR_O), group = c(rep("HC_Y", length(sample_list_HC_Y)), rep("HC_O", length(sample_list_HC_O)), rep("LAR_Y", length(sample_list_LAR_Y)), rep("LAR_O", length(sample_list_LAR_O))), 
                           age = c(rep("Y", length(sample_list_HC_Y)), rep("O", length(sample_list_HC_O)), rep("Y", length(sample_list_LAR_Y)), rep("O",length(sample_list_LAR_O))))

data_to_plot$Tissue <- str_replace_all(data_to_plot$Tissue, "_", " ")
data_to_plot$Tissue <- factor(data_to_plot$Tissue, levels = str_replace_all(names(Deviation), "_", " "))

# Align color_v names to the space-separated tissue names used in the plot
names(color_v) <- str_replace_all(names(color_v), "_", " ")

# Tissues with Deviation > threshold are considered unbalanced → shown in gray
unbalanced_thresh <- 0.125
unbalanced_tissues <- str_replace_all(names(Deviation)[Deviation > unbalanced_thresh], "_", " ")
n_unbalanced <- length(unbalanced_tissues)

color_v_plot <- color_v
#color_v_plot[unbalanced_tissues] <- "gray70"

# Separator y-position: between the last unbalanced (bottom) and first balanced tissue
sep_y <- n_unbalanced + 0.5

# Load icons for HC (earth) and LAR (ISS) side labels
earth_tmp <- tempfile(fileext = ".png")
iss_tmp   <- tempfile(fileext = ".png")
rsvg::rsvg_png("Plots_For_Paper/earth.svg", earth_tmp, width = 120, height = 120)
rsvg::rsvg_png("Plots_For_Paper/iss.svg",   iss_tmp,   width = 120, height = 120)
earth_img <- png::readPNG(earth_tmp)
iss_img   <- png::readPNG(iss_tmp)

plot <- ggplot(data_to_plot) +
  geom_bar(stat = "identity", aes(y = Tissue, x = NumCells, alpha = age, fill = Tissue), colour = "darkgray") +
  geom_vline(xintercept = 0) +
  geom_hline(yintercept = sep_y, colour = "black", linewidth = 0.5) +
  theme_mouseonaut() +
  scale_fill_manual(values = color_v_plot, guide = "none") +
  scale_alpha_manual(values = c("Y" = 0.5, "O" = 1),
                     labels = c("Y" = "3 month", "O" = "8 month"),
                     name = "Age") +
  xlab("Number of Cells") + ylab("") +
  scale_x_continuous(breaks = c(-20000, -10000, 0, 10000, 20000),
                     labels = c(20000, 10000, 0, 10000, 20000),
                     limits = c(-25000, 25000)) +
  annotation_custom(grid::rasterGrob(earth_img, interpolate = TRUE),
                    xmin = 18000, xmax = 25000, ymin = -Inf, ymax = Inf) +
  annotation_custom(grid::rasterGrob(iss_img,   interpolate = TRUE),
                    xmin = -25000, xmax = -18000, ymin = -Inf, ymax = Inf)

save_plot(snakemake@output[[1]], plot, width = 11, height = 8, units = "cm")

plot_no_legend <- plot + theme(legend.position = "none")
save_plot(snakemake@output[[2]], plot_no_legend, width = 6, height = 6)
