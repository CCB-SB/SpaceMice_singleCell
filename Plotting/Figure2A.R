library(ggplot2)
library(dplyr)
library(stringr)
library(data.table)

source("Unknown_Rscripts/Plots_theme.R")

colors = fread("data/colors.csv", strip.white = F)
color_v = colors$Color
names(color_v) = colors$ID

Tissues <- snakemake@params$tissues
deg_method <- snakemake@params$deg_method
celltype_column <- snakemake@params$celltype_column


degs_filtered <- NA
for (tissue in Tissues){
  degs <- read.csv(paste("Results/", tissue, "/DEGs/de_", deg_method, "_for_", celltype_column, "_FCandP_filtered.csv", sep = ""))
  if (nrow(degs) < 1) next
  degs$Tissue <- tissue
  if (is.na(degs_filtered)[1]) {degs_filtered <- degs} else {degs_filtered <- rbind(degs_filtered, degs)}
}
degs_filtered$comparison <- paste(degs_filtered$contrast, degs_filtered$subset_group, sep = "_")


# Zusammenfassen der Daten nach Zelltyp und Vergleich
summary_data <- degs_filtered %>%
  group_by(Tissue, comparison, category) %>%
  summarise(DEG_count = n())

summary_data <- summary_data[summary_data$Tissue != "",]
summary_data$DEG_count[summary_data$category == "Sig. downregulated"] <- (- summary_data$DEG_count[summary_data$category == "Sig. downregulated"])

data_to_plot <- summary_data[summary_data$comparison %in% c("HCvsLAR_4", "HCvsLAR_9"),]

order_data <- data_to_plot %>%
  group_by(Tissue) %>%
  summarise(DEG_count = sum(abs(DEG_count)))

#data_to_plot$Tissue <- factor(data_to_plot$Tissue, levels = order_data$Tissue[order(order_data$DEG_count,decreasing = F)])
data_to_plot$Tissue <- factor(str_replace(data_to_plot$Tissue, "_", " "), levels = str_replace(order_data$Tissue[order(order_data$DEG_count,decreasing = F)], "_", " "))


supp.labs <- c("SPY", "SPO")
names(supp.labs) <- c("HCvsLAR_4", "HCvsLAR_9")

x_max <- ceiling(max(abs(data_to_plot$DEG_count), na.rm = TRUE) / 500) * 500

plot <- ggplot(data_to_plot, aes( y = factor(Tissue), x = DEG_count, fill =  category)) +
  geom_bar(stat = "identity") + facet_grid(.~comparison, labeller = labeller(comparison = supp.labs)) +
  scale_fill_manual(values = c("#4575b4", "#d73027")) +
  scale_x_continuous(limits = c(-x_max, x_max),
                     breaks = c(-x_max, -x_max/2, 0, x_max/2, x_max),
                     labels = function(x) paste0(abs(x) / 1000, "k")) +
  annotate("text", x =  x_max / 2, y = -Inf, label = "Upregulated",
           angle = 90, hjust = -0.1, vjust = 0.5, color = "#d73027", size = 6 / .pt) +
  annotate("text", x = -x_max / 2, y = -Inf, label = "Downregulated",
           angle = 90, hjust = -0.1, vjust = 0.5, color = "#4575b4", size = 6 / .pt) +
  labs(title = "",
       x = "No. of DEGs",
       y = "") +
  theme_mouseonaut()+ theme(legend.position = "none")
#plot
save_plot(snakemake@output[[1]], plot, width = 7, height = 7, unit = "cm")
