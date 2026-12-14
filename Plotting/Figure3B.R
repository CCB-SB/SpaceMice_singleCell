library(ggplot2)
library(cowplot)
library(stringr)

source("Scripts/Functions/Plots_theme.R")

colors <- read.csv("data/colors.csv")
color_v <- colors$Color
names(color_v) <- colors$ID

tissue_specific <- read.csv("Analysis/Tissue_Specific_Space.csv")
tissue_specific <- tissue_specific[!is.na(tissue_specific$Tissue) & tissue_specific$Tissue != "", ]

tissues <- unique(tissue_specific$Tissue)
freq <- do.call(rbind, lapply(tissues, function(tis) {
  sub      <- tissue_specific[tissue_specific$Tissue == tis, ]
  gene_dir <- tapply(sub$category, sub$gene, function(cats) {
    u <- unique(cats)
    if (length(u) == 1 && u == "Sig. upregulated")        "Up"
    else if (length(u) == 1 && u == "Sig. downregulated") "Down"
    else "Mixed"
  })
  data.frame(Group     = tis,
             direction = c("Up", "Down", "Mixed"),
             freq      = c(sum(gene_dir == "Up"),
                           sum(gene_dir == "Down"),
                           sum(gene_dir == "Mixed")),
             stringsAsFactors = FALSE)
}))

all_tissues <- snakemake@params$tissues
omitted <- setdiff(all_tissues, tissues)
message(sprintf("Fig. 3B omits %d of %d tissues with no tissue-specific genes: %s",
                length(omitted), length(all_tissues),
                paste(sort(omitted), collapse = ", ")))

total <- tapply(freq$freq, freq$Group, sum)
freq$Group <- str_replace_all(freq$Group, "_", " ")
total <- setNames(total, str_replace_all(names(total), "_", " "))
freq$Group <- factor(freq$Group, levels = names(sort(total, decreasing = TRUE)))
freq$direction <- factor(freq$direction, levels = c("Up", "Mixed", "Down"))

plot <- ggplot(freq, aes(x = Group, y = freq, fill = Group, color = Group, alpha = direction)) +
  geom_bar(stat = "identity", width = 0.7) +
  scale_alpha_manual(values = c("Up" = 1, "Mixed" = 0.6, "Down" = 0.25),
                     name = "Direction") +
  theme_mouseonaut() +
  scale_fill_manual(values = color_v) +
  scale_color_manual(values = color_v) +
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
  ylab("No. Tissue\nSpecific DEGs") +
  guides(fill = "none", color = "none")
save_plot(snakemake@output[[1]], plot, height = 5, width = 6, unit = "cm")

