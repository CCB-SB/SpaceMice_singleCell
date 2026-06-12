library(ggplot2)
library(stringr)
source("Unknown_Rscripts/Plots_theme.R")
ccl_specific <- read.csv("Analysis/Cellcluster_Specific_Age.csv")
ccl_specific <- ccl_specific[!is.na(ccl_specific$celltype_overview2) & ccl_specific$celltype_overview2 != "", ]

# Classify genes: LAR-specific (no HC aging effect) vs reversed direction (opposite in HC vs LAR)
ccl_specific$age_type <- ifelse(ccl_specific$category.x == "",
                                "LAR-specific", "Reversed direction")

groups <- unique(ccl_specific$celltype_overview2)
freq <- do.call(rbind, lapply(groups, function(ct) {
  sub <- ccl_specific[ccl_specific$celltype_overview2 == ct, ]
  lar  <- length(unique(sub$gene[sub$age_type == "LAR-specific"]))
  rev  <- length(unique(sub$gene[sub$age_type == "Reversed direction"]))
  data.frame(Group    = ct,
             age_type = c("LAR-specific", "Reversed direction"),
             freq     = c(lar, rev),
             stringsAsFactors = FALSE)
}))

# Order x-axis by total gene count descending
total <- tapply(freq$freq, freq$Group, sum)
freq$Group <- str_replace_all(freq$Group, "_", " ")
total <- setNames(total, str_replace_all(names(total), "_", " "))
freq$Group <- factor(freq$Group, levels = names(sort(total, decreasing = TRUE)))
freq$age_type <- factor(freq$age_type, levels = c("LAR-specific", "Reversed direction"))

colors <- c("#fde0dd","#fcbba1","#fb6a4a","#fc8d59","#ece7f2","#d0d1e6","#a6bddb","#74a9cf","#3690c0","#0570b0","#045a8d","#023858","#fa9fb5","#dd3497","#7a0177","#80cdc1","#636363","#969696")
names(colors) <- c("Skeletal muscle","Smooth muscle","Cardiac muscle cell","Muscle cell","Connective tissue cell","Stem/Progenitor cell","Erythrocyte","Platelet","Epithelial cell","Dendritic cell","Plasma cell","Neuron","Endothelial cell","Glia cell","Immune Cell","Ciliated cell","Mixed Cluster","Others")

plot <- ggplot(freq, aes(x = Group, y = freq, fill = Group, color = Group, alpha = age_type)) +
  geom_bar(stat = "identity", width = 0.7) +
  scale_alpha_manual(values = c("LAR-specific" = 1, "Reversed direction" = 0.35),
                     name = "Age effect") +
  theme_mouseonaut() +
  scale_fill_manual(values = colors) +
  scale_color_manual(values = colors) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  xlab("") +
  ylab("No. cell cluster\nSpecific DEGs") +
  guides(fill = "none", color = "none")

save_plot(snakemake@output[[1]], plot, height = 5, width = 8, unit = "cm")
