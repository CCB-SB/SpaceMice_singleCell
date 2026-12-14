library(ggplot2)
library(stringr)
source("Scripts/Functions/Plots_theme.R")
ccl_specific <- read.csv("Analysis/Cellcluster_Specific_Space.csv")
ccl_specific <- ccl_specific[!is.na(ccl_specific$celltype_overview2) & ccl_specific$celltype_overview2 != "", ]

groups <- unique(ccl_specific$celltype_overview2)
freq <- do.call(rbind, lapply(groups, function(ct) {
  sub      <- ccl_specific[ccl_specific$celltype_overview2 == ct, ]
  gene_dir <- tapply(sub$category, sub$gene, function(cats) {
    u <- unique(cats)
    if (length(u) == 1 && u == "Sig. upregulated")   "Up"
    else if (length(u) == 1 && u == "Sig. downregulated") "Down"
    else "Mixed"
  })
  data.frame(Group     = ct,
             direction = c("Up", "Down", "Mixed"),
             freq      = c(sum(gene_dir == "Up"),
                           sum(gene_dir == "Down"),
                           sum(gene_dir == "Mixed")),
             stringsAsFactors = FALSE)
}))

total <- tapply(freq$freq, freq$Group, sum)
freq$Group <- str_replace_all(freq$Group, "_", " ")
total <- setNames(total, str_replace_all(names(total), "_", " "))
freq$Group <- factor(freq$Group, levels = names(sort(total, decreasing = TRUE)))
freq$direction <- factor(freq$direction, levels = c("Up", "Mixed", "Down"))

colors <- c("#fde0dd","#fcbba1","#fb6a4a","#ece7f2","#d0d1e6","#a6bddb","#74a9cf","#3690c0","#0570b0","#045a8d","#023858","#fa9fb5","#dd3497","#7a0177","#80cdc1","#636363","#969696")
names(colors) <- c("Skeletal muscle","Smooth muscle","Cardiac muscle cell","Connective tissue cell","Stem/Progenitor cell","Erythrocyte","Platelet","Epithelial cell","Dendritic cell","Plasma cell","Neuron","Endothelial cell","Glia cell","Immune Cell","Ciliated cell","Mixed Cluster","Others")

plot <- ggplot(freq, aes(x = Group, y = freq, fill = Group, color = Group, alpha = direction)) +
  geom_bar(stat = "identity", width = 0.7) +
  scale_alpha_manual(values = c("Up" = 1, "Mixed" = 0.6, "Down" = 0.25),
                     name = "Direction") +
  theme_mouseonaut() +
  scale_fill_manual(values = colors) +
  scale_color_manual(values = colors) +
  theme(axis.text.x           = element_text(angle = 45, hjust = 1),
        legend.position       = "inside",
        legend.position.inside = c(0.99, 1.02),
        legend.justification  = c(1, 1),
        legend.background     = element_rect(fill = alpha("white", 0.7),
                                             colour = NA),
        legend.key.size       = unit(2.5, "mm"),
        legend.text           = element_text(size = 6),
        legend.title          = element_text(size = 6),
        legend.margin         = margin(1, 1, 1, 1)) +
  xlab("") +
  ylab("No. Cell type cluster\nSpecific DEGs") +
  guides(fill = "none", color = "none")

save_plot(snakemake@output[[1]], plot, height = 5, width = 6, unit = "cm")
mean 