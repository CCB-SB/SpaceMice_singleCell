library(Seurat)
library(ggplot2)
source("Unknown_Rscripts/Plots_theme.R")
space_mice_2 <- readRDS("/local/s8frgran/Space_Mice_SingleCell/data/data/SCAT/AnnotatedObject_cleaned_wAgeGroup.rds")

DefaultAssay(space_mice_2) <- "RNA"
RPS.genes <- grep(pattern = "^Rp[sl][[:digit:]]|^Rplp[[:digit:]]|^Rpsa", x = rownames(space_mice_2[["RNA"]]), value = TRUE)


space_mice_2$age_group <- paste(space_mice_2$age, space_mice_2$group, sep = "_")
features_to_use =  c("Rps2", "Rpl9", "Rps18", "Rps7", "Rpl19", "Rplp0", "Rps10", "Rps27", "Rps28")
#DotPlot(space_mice_2, features =features_to_use, group.by = "age_group") 

tissue_sel = "SCAT"
p2 <- DotPlot(space_mice_2, features = features_to_use, group.by = "age_group") +
  coord_flip() +
  scale_y_discrete(breaks = c("4_HC", "9_HC", "4_LAR", "9_LAR"), labels = c("Earth 3M", "Earth 8M", "Space 3M", "Space 8M")) +
  scale_size_continuous(limits = c(50, 95), range = c(0.5, 3)) +
  scale_color_continuous(limits = c(-1.5, 1.5), low = "white", high = "blue") +
  xlab("") + ylab("") +
  theme_mouseonaut() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6),
        axis.text.y = element_text(size = 6),
        legend.title = element_text(size = 8),
        legend.text = element_text(size = 6))

#legend = get_legend(p1)
#p1 <- p1 + theme(legend.position = "none")
#p2 <- p2 + theme(legend.position = "none")
#plot <- ggarrange(p1, p2, ncol = 2)
save_plot(snakemake@output[[1]], p2, width = 6, height = 6, unit = "cm")
#ggsave("Plots_For_Paper/DotPlotRibosomal_Legend.svg", as_ggplot(legend), width = 2, height = 3)
