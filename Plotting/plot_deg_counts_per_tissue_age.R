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

degs_filtered <- NA
source("Scripts/Functions/tissue_eligibility.R")

for (tissue in Tissues){
  degs <- read.csv(paste("Results/", tissue, "/DEGs/de_", deg_method, "_for_", celltype_column, "_FCandP_filtered.csv", sep = ""))
  if (nrow(degs) == 0) next
  degs$Tissue <- tissue
  if (is.na(degs_filtered)[1]) {degs_filtered <- degs} else {degs_filtered <- rbind(degs_filtered, degs)}
}
degs_filtered$comparison <- paste(degs_filtered$contrast, degs_filtered$subset_group, sep = "_")

summary_data <- degs_filtered %>%
  group_by(Tissue, comparison, category) %>%
  summarise(DEG_count = n())

summary_data <- summary_data[summary_data$Tissue != "",]
summary_data$DEG_count[summary_data$category == "Sig. downregulated"] <- (- summary_data$DEG_count[summary_data$category == "Sig. downregulated"])

INTERACTION_FILE <- "Analysis/Condition_Age_MixedModel.csv"
INT_COMPARISON   <- "interaction"

int_dat <- tryCatch(read.csv(INTERACTION_FILE, stringsAsFactors = FALSE),
                    error = function(e) data.frame())
if (nrow(int_dat) == 0) {
  warning("Interaction model table is empty or missing: ", INTERACTION_FILE,
          " - the interaction facet will be drawn as not evaluable throughout.")
  int_counts    <- data.frame(Tissue = character(0), comparison = character(0),
                              category = character(0), DEG_count = numeric(0))
  int_fitted    <- character(0)
} else {
  int_fitted <- unique(int_dat$Tissue)
  int_sig <- int_dat[!is.na(int_dat$p_val_adj) & int_dat$p_val_adj < 0.05 &
                     !is.na(int_dat$avg_log2FC) & abs(int_dat$avg_log2FC) > 0.5, ]
  int_sig$avg_log2FC <- -int_sig$avg_log2FC
  int_sig$category <- ifelse(int_sig$avg_log2FC > 0,
                             "Sig. upregulated", "Sig. downregulated")
  int_counts <- int_sig %>%
    group_by(Tissue, category) %>%
    summarise(DEG_count = n(), .groups = "drop") %>%
    mutate(comparison = INT_COMPARISON)
  int_counts$DEG_count[int_counts$category == "Sig. downregulated"] <-
    -int_counts$DEG_count[int_counts$category == "Sig. downregulated"]
}

int_design_ok <- apply(design_cell_counts(Tissues)[, c("HC_4", "HC_9", "LAR_4", "LAR_9"),
                                                   drop = FALSE],
                       1, function(r) all(r >= 2))
int_design_ok <- stats::setNames(int_design_ok, Tissues)
no_celltype <- Tissues[int_design_ok[Tissues] & !Tissues %in% int_fitted]
if (length(no_celltype) > 0) {
  message("Interaction model: design complete but no cell type had >=2 animals ",
          "in all four cells: ", paste(no_celltype, collapse = ", "))
}

COMPARISONS <- c("group_4vsgroup_9_HC", "group_4vsgroup_9_LAR", INT_COMPARISON)

data_to_plot <- summary_data[summary_data$comparison %in% COMPARISONS,]
data_to_plot <- rbind(as.data.frame(data_to_plot)[, c("Tissue", "comparison", "category", "DEG_count")],
                      as.data.frame(int_counts)[, c("Tissue", "comparison", "category", "DEG_count")])

grid <- expand.grid(Tissue = Tissues,
                    comparison = COMPARISONS,
                    stringsAsFactors = FALSE)
data_to_plot <- merge(grid, data_to_plot, by = c("Tissue", "comparison"), all.x = TRUE)
data_to_plot$DEG_count[is.na(data_to_plot$DEG_count)] <- 0
data_to_plot$category[is.na(data_to_plot$category)] <- "Sig. upregulated"

cells_for <- list("group_4vsgroup_9_HC"  = c("HC_4",  "HC_9"),
                  "group_4vsgroup_9_LAR" = c("LAR_4", "LAR_9"))
evaluable <- do.call(rbind, lapply(names(cells_for), function(cmp) {
  data.frame(comparison = cmp, Tissue = Tissues,
             evaluable = unname(evaluable_for_cells(Tissues, cells_for[[cmp]])),
             stringsAsFactors = FALSE)
}))
evaluable <- rbind(evaluable,
                   data.frame(comparison = INT_COMPARISON, Tissue = Tissues,
                              evaluable = Tissues %in% int_fitted,
                              stringsAsFactors = FALSE))
data_to_plot <- merge(data_to_plot, evaluable, by = c("Tissue", "comparison"), all.x = TRUE)
not_evaluable <- data_to_plot[!data_to_plot$evaluable, ]
data_to_plot$DEG_count[!data_to_plot$evaluable] <- 0

tissue_label <- mark_incomplete_design(Tissues)

order_data <- data_to_plot %>%
  group_by(Tissue) %>%
  summarise(DEG_count = sum(abs(DEG_count[comparison != INT_COMPARISON])),
            .groups = "drop")

lvl <- str_replace_all(tissue_label[order_data$Tissue[order(order_data$DEG_count, decreasing = F)]], "_", " ")
data_to_plot$Tissue  <- factor(str_replace_all(tissue_label[data_to_plot$Tissue], "_", " "), levels = lvl)
not_evaluable$Tissue <- factor(str_replace_all(tissue_label[not_evaluable$Tissue], "_", " "), levels = lvl)

supp.labs <- c("AGE", "AGS", "Age x spaceflight")
names(supp.labs) <- COMPARISONS
data_to_plot$comparison  <- factor(data_to_plot$comparison,  levels = COMPARISONS)
not_evaluable$comparison <- factor(not_evaluable$comparison, levels = COMPARISONS)

nice_axis_max <- function(x) {
  if (!is.finite(x) || x <= 0) return(1)
  mag <- 10^floor(log10(x))
  candidates <- mag * c(1, 1.2, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10)
  candidates[which(candidates >= x)[1]]
}
x_max <- nice_axis_max(max(abs(data_to_plot$DEG_count), na.rm = TRUE))

int_labels <- data_to_plot %>%
  filter(comparison == INT_COMPARISON, evaluable) %>%
  group_by(Tissue) %>%
  summarise(n = sum(abs(DEG_count)), .groups = "drop") %>%
  filter(n > 0) %>%
  mutate(comparison = factor(INT_COMPARISON, levels = COMPARISONS))

dir_labels <- data.frame(
  comparison = factor(COMPARISONS[1], levels = COMPARISONS),
  x      = c(x_max / 2, -x_max / 2),
  label  = c("Higher at 3 M", "Higher at 8 M"),
  colour = c("#d73027", "#4575b4"),
  stringsAsFactors = FALSE)

plot <- ggplot(data_to_plot, aes(y = factor(Tissue), x = DEG_count, fill = category)) +
  geom_bar(stat = "identity") + facet_grid(.~comparison, labeller = labeller(comparison = supp.labs)) +
  geom_text(data = not_evaluable, aes(y = factor(Tissue), x = 0, label = "n.e."),
            inherit.aes = FALSE, size = 5 / .pt, colour = "grey40", hjust = 0.5) +
  scale_fill_manual(values = c("#4575b4", "#d73027")) +
  scale_x_continuous(limits = c(-x_max, x_max),
                     breaks = c(-x_max, -x_max/2, 0, x_max/2, x_max),
                     labels = local({
                       limit <- x_max
                       function(x) ifelse(x == 0, "0",
                                   ifelse(x == -limit, "",
                                   ifelse(abs(x) >= 1000,
                                          paste0(abs(x) / 1000, "k"),
                                          format(abs(x), trim = TRUE,
                                                 scientific = FALSE))))
                     })) +
  geom_text(data = dir_labels, aes(x = x, y = -Inf, label = label, colour = colour),
            inherit.aes = FALSE, angle = 90, hjust = -0.1, vjust = 0.5,
            size = 6 / .pt, show.legend = FALSE) +
  scale_colour_identity() +
  labs(title = NULL, x = "No. of DEGs", y = "") +
  theme_mouseonaut() + theme(legend.position = "none")

if (nrow(int_labels) > 0) {
  plot <- plot +
    geom_text(data = int_labels, aes(y = factor(Tissue), x = 0, label = n),
              inherit.aes = FALSE, size = 5 / .pt, colour = "grey20", hjust = -0.3)
} else {
  message("No significant interaction genes in any tissue; no counts printed ",
          "in the age x spaceflight facet.")
}

if (nrow(int_dat) > 0) {
  message(sprintf(
    "Interaction model: %d significant gene x cell-type calls in %d/%d tissues (fitted in %d).",
    sum(abs(int_labels$n)), nrow(int_labels), length(Tissues), length(int_fitted)))
}

save_plot(snakemake@output[[1]], plot, width = 9, height = 7, unit = "cm")
