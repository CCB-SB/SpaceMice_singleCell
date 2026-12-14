library(ggplot2)
library(dplyr)
library(stringr)
library(data.table)

source("Scripts/Functions/Plots_theme.R")

colors = fread("data/colors.csv", strip.white = F)
color_v = colors$Color
names(color_v) = colors$ID

Tissues <- snakemake@params$tissues
deg_method <- snakemake@params$deg_method
celltype_column <- snakemake@params$celltype_column

source("Scripts/Functions/tissue_eligibility.R")

degs_filtered <- NA
for (tissue in Tissues){
  degs <- read.csv(paste("Results/", tissue, "/DEGs/de_", deg_method, "_for_", celltype_column, "_FCandP_filtered.csv", sep = ""))
  if (nrow(degs) < 1) next
  degs$Tissue <- tissue
  if (is.na(degs_filtered)[1]) {degs_filtered <- degs} else {degs_filtered <- rbind(degs_filtered, degs)}
}

degs_filtered$subset_group[is.na(degs_filtered$subset_group)] <- ""
degs_filtered$comparison <- paste(degs_filtered$contrast, degs_filtered$subset_group, sep = "_")

summary_data <- degs_filtered %>%
  group_by(Tissue, comparison, category) %>%
  summarise(DEG_count = n())

summary_data <- summary_data[summary_data$Tissue != "",]
summary_data$DEG_count[summary_data$category == "Sig. downregulated"] <- (- summary_data$DEG_count[summary_data$category == "Sig. downregulated"])

COMP_POOLED <- "HCvsLAR_"
COMP_STRATA <- c("HCvsLAR_4", "HCvsLAR_9")
COMPARISONS <- c(COMP_POOLED, COMP_STRATA)

FACET_LABS <- c("HCvsLAR_"  = "Post-spaceflight",
                "HCvsLAR_4" = "SPY",
                "HCvsLAR_9" = "SPO")
data_to_plot <- summary_data[summary_data$comparison %in% COMPARISONS,]

grid <- expand.grid(Tissue = Tissues,
                    comparison = COMPARISONS,
                    stringsAsFactors = FALSE)
data_to_plot <- merge(grid, data_to_plot, by = c("Tissue", "comparison"), all.x = TRUE)
data_to_plot$DEG_count[is.na(data_to_plot$DEG_count)] <- 0
data_to_plot$category[is.na(data_to_plot$category)] <- "Sig. upregulated"

arms_for <- list("HCvsLAR_"  = list(c("HC_4", "HC_9"), c("LAR_4", "LAR_9")),
                 "HCvsLAR_4" = list("HC_4", "LAR_4"),
                 "HCvsLAR_9" = list("HC_9", "LAR_9"))
evaluable <- do.call(rbind, lapply(names(arms_for), function(cmp) {
  data.frame(comparison = cmp, Tissue = Tissues,
             evaluable = unname(evaluable_for_arms(Tissues, arms_for[[cmp]])),
             stringsAsFactors = FALSE)
}))
data_to_plot <- merge(data_to_plot, evaluable, by = c("Tissue", "comparison"), all.x = TRUE)
not_evaluable <- data_to_plot[!data_to_plot$evaluable, ]
data_to_plot$DEG_count[!data_to_plot$evaluable] <- 0

tissue_label <- mark_incomplete_design(Tissues)

order_data <- data_to_plot %>%
  group_by(Tissue) %>%
  summarise(pooled_count = sum(abs(DEG_count[comparison == "HCvsLAR_"])),
            strat_count  = sum(abs(DEG_count[comparison != "HCvsLAR_"])),
            .groups = "drop") %>%
  arrange(pooled_count, strat_count)

lvl <- str_replace_all(tissue_label[order_data$Tissue], "_", " ")
data_to_plot$Tissue   <- factor(str_replace_all(tissue_label[data_to_plot$Tissue], "_", " "), levels = lvl)
not_evaluable$Tissue  <- factor(str_replace_all(tissue_label[not_evaluable$Tissue], "_", " "), levels = lvl)

data_to_plot$comparison  <- factor(data_to_plot$comparison,  levels = COMPARISONS)
not_evaluable$comparison <- factor(not_evaluable$comparison, levels = COMPARISONS)

x_max <- ceiling(max(abs(data_to_plot$DEG_count), na.rm = TRUE) / 500) * 500

make_barplot <- function(comps) {
  d  <- data_to_plot[data_to_plot$comparison %in% comps, ]
  ne <- not_evaluable[not_evaluable$comparison %in% comps, ]

  dir_labels <- data.frame(
    comparison = factor(comps[1], levels = COMPARISONS),
    x     = c(x_max / 2, -x_max / 2),
    label = c("Upregulated", "Downregulated"),
    colour = c("#d73027", "#4575b4"),
    stringsAsFactors = FALSE)

  ggplot(d, aes(y = factor(Tissue), x = DEG_count, fill = category)) +
    geom_bar(stat = "identity") +
    facet_grid(. ~ comparison, labeller = labeller(comparison = FACET_LABS)) +
    geom_text(data = ne, aes(y = factor(Tissue), x = 0, label = "n.e."),
              inherit.aes = FALSE, size = 5 / .pt, colour = "grey40", hjust = 0.5) +
    geom_text(data = dir_labels, aes(x = x, y = -Inf, label = label, colour = colour),
              inherit.aes = FALSE, angle = 90, hjust = -0.1, vjust = 0.5,
              size = 6 / .pt, show.legend = FALSE) +
    scale_colour_identity() +
    scale_fill_manual(values = c("#4575b4", "#d73027")) +
    scale_x_continuous(limits = c(-x_max, x_max),
                       breaks = c(-x_max, -x_max/2, 0, x_max/2, x_max),
                       labels = function(x) ifelse(x == 0, "0", paste0(abs(x) / 1000, "k"))) +
    labs(title = NULL, x = "No. of DEGs", y = "") +
    theme_mouseonaut() +
    theme(legend.position = "none",
          plot.margin = margin(0.5, 1, 0.5, 1, "mm"))
}

save_plot(snakemake@output[[1]], make_barplot(COMP_POOLED),
          width = 9, height = 7, unit = "cm")

save_plot(snakemake@output[[2]], make_barplot(COMP_STRATA),
          width = 12, height = 7, unit = "cm")
