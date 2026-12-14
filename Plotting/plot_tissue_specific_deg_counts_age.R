library(ggplot2)
library(cowplot)
library(stringr)

source("Scripts/Functions/Plots_theme.R")

colors <- read.csv("data/colors.csv")
color_v <- colors$Color
names(color_v) <- colors$ID

tissue_specific <- read.csv("Analysis/Tissue_Specific_Age.csv")
tissue_specific <- tissue_specific[!is.na(tissue_specific$Tissue) & tissue_specific$Tissue != "", ]

if (nrow(tissue_specific) == 0) {
  message("Analysis/Tissue_Specific_Age.csv has no rows: no tissue-specific ",
          "aging genes under the donor-level analysis. Writing a placeholder.")
  pdf(snakemake@output[[1]])
  plot.new()
  title("No tissue-specific aging genes\nunder the donor-level analysis")
  dev.off()
  quit(save = "no", status = 0)
}

tissue_specific$age_type <- ifelse(tissue_specific$category.y == "Sig. upregulated",
                                   "LAR-specific", "Reversed direction")

tissues <- unique(tissue_specific$Tissue)
freq <- do.call(rbind, lapply(tissues, function(tis) {
  sub <- tissue_specific[tissue_specific$Tissue == tis, ]
  lar <- length(unique(sub$gene[sub$age_type == "LAR-specific"]))
  rev <- length(unique(sub$gene[sub$age_type == "Reversed direction"]))
  data.frame(Group    = tis,
             age_type = c("LAR-specific", "Reversed direction"),
             freq     = c(lar, rev),
             stringsAsFactors = FALSE)
}))

total <- tapply(freq$freq, freq$Group, sum)
freq$Group <- str_replace_all(freq$Group, "_", " ")
total <- setNames(total, str_replace_all(names(total), "_", " "))
freq$Group <- factor(freq$Group, levels = names(sort(total, decreasing = TRUE)))
freq$age_type <- factor(freq$age_type, levels = c("LAR-specific", "Reversed direction"))

plot <- ggplot(freq, aes(x = Group, y = freq, fill = Group, color = Group, alpha = age_type)) +
  geom_bar(stat = "identity", width = 0.7) +
  scale_alpha_manual(values = c("LAR-specific" = 1, "Reversed direction" = 0.35),
                     name = "Age effect") +
  theme_mouseonaut() +
  scale_fill_manual(values = color_v) +
  scale_color_manual(values = color_v) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  xlab("") +
  ylab("No. Tissue\nSpecific DEGs") +
  guides(fill = "none", color = "none")
save_plot(snakemake@output[[1]], plot, height = 5, width = 8, unit = "cm")

