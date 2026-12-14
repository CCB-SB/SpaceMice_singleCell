library(ggplot2)
library(data.table)
library(stringr)
source("Scripts/Functions/Plots_theme.R")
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

Tissues <- snakemake@params$tissues

sample_list <- lapply(Tissues, function(tissue) readRDS(paste("/local/s8frgran/Space_Mice_SingleCell/data/data/", tissue, "/AnnotatedObject_cleaned_wAgeGroup.rds", sep = "")))

sample_list_HC_Y <- sapply(sample_list, function(tissue) ncol(subset(tissue, subset = group == "HC" & age == 4)))
sample_list_HC_O <- sapply(sample_list, function(tissue) ncol(subset(tissue, subset = group == "HC" & age == 9)))
sample_list_LAR_Y <- sapply(sample_list, function(tissue) tryCatch({ncol(subset(tissue, subset = group == "LAR" & age == 4))}, error = function(e) {0}))
sample_list_LAR_O <- sapply(sample_list, function(tissue) ncol(subset(tissue, subset = group == "LAR" & age == 9)))

Overall_Number <- sample_list_HC_Y + sample_list_HC_O + sample_list_LAR_Y + sample_list_LAR_O
Expected_Number <- Overall_Number/4
Deviation <- (sample_list_HC_Y/Overall_Number - 0.25)^2 + abs(sample_list_HC_O/Overall_Number - 0.25)^2+ abs(sample_list_LAR_Y/Overall_Number - 0.25)^2+ abs(sample_list_LAR_O/Overall_Number - 0.25)^2
names(Deviation) <- Tissues
Deviation <- Deviation[order(Deviation, decreasing = T)]

data_to_plot <- data.frame(Tissue = rep(Tissues, 4) , NumCells = c(sample_list_HC_Y,sample_list_HC_O, -sample_list_LAR_Y, -sample_list_LAR_O), group = c(rep("HC_Y", length(sample_list_HC_Y)), rep("HC_O", length(sample_list_HC_O)), rep("LAR_Y", length(sample_list_LAR_Y)), rep("LAR_O", length(sample_list_LAR_O))), 
                           age = c(rep("Y", length(sample_list_HC_Y)), rep("O", length(sample_list_HC_O)), rep("Y", length(sample_list_LAR_Y)), rep("O",length(sample_list_LAR_O))))

data_to_plot$Tissue <- str_replace_all(data_to_plot$Tissue, "_", " ")
data_to_plot$Tissue <- factor(data_to_plot$Tissue, levels = str_replace_all(names(Deviation), "_", " "))

names(color_v) <- str_replace_all(names(color_v), "_", " ")

unbalanced_thresh <- 0.125
unbalanced_tissues <- str_replace_all(names(Deviation)[Deviation > unbalanced_thresh], "_", " ")
n_unbalanced <- length(unbalanced_tissues)

color_v_plot <- color_v

sep_y <- n_unbalanced + 0.5

earth_tmp <- tempfile(fileext = ".png")
iss_tmp   <- tempfile(fileext = ".png")
rsvg::rsvg_png("Plots_For_Paper/earth.svg", earth_tmp, width = 300, height = 300)
rsvg::rsvg_png("Plots_For_Paper/iss.svg",   iss_tmp,   width = 300, height = 300)
earth_img <- png::readPNG(earth_tmp)
iss_img   <- png::readPNG(iss_tmp)

meta_cols <- c("sample", "group", "age")
animals <- do.call(rbind, lapply(seq_along(Tissues), function(i) {
  md <- sample_list[[i]]@meta.data
  missing <- setdiff(meta_cols, colnames(md))
  if (length(missing) > 0)
    stop(Tissues[i], " has no ", paste(missing, collapse = "/"), " column.")
  s <- unique(md[, meta_cols, drop = FALSE])
  s$Tissue <- Tissues[i]
  s
}))

animals$mouse_no <- sub(".*Mouse_([0-9]+).*", "\\1", animals$sample)
if (any(!grepl("^[0-9]+$", animals$mouse_no))) {
  stop("Could not parse a mouse number from every sample name, e.g. ",
       paste(head(animals$sample[!grepl("^[0-9]+$", animals$mouse_no)], 3),
             collapse = ", "))
}
animals$animal     <- paste(animals$group, animals$mouse_no)
animals$Tissue_lab <- str_replace_all(animals$Tissue, "_", " ")

age_by_animal <- unique(animals[, c("animal", "group", "mouse_no", "age")])
if (anyDuplicated(age_by_animal$animal) > 0) {
  stop("The same animal appears with more than one age; group + mouse number ",
       "does not identify an animal across tissues.")
}

age_by_animal$age_num <- as.numeric(as.character(age_by_animal$age))
age_by_animal <- age_by_animal[order(age_by_animal$group != "LAR",
                                     age_by_animal$age_num,
                                     as.integer(age_by_animal$mouse_no)), ]

tissue_levels <- levels(data_to_plot$Tissue)
n_tissues     <- length(tissue_levels)
grid_df <- expand.grid(animal = age_by_animal$animal,
                       Tissue = tissue_levels,
                       KEEP.OUT.ATTRS = FALSE,
                       stringsAsFactors = FALSE)
grid_df$present <- paste(grid_df$animal, grid_df$Tissue) %in%
                   paste(animals$animal, animals$Tissue_lab)
grid_df$Tissue  <- factor(grid_df$Tissue, levels = tissue_levels)

message(sprintf(
  "Per-animal dots: %d of %d animal x tissue combinations present (%d missing: %s)",
  sum(grid_df$present), nrow(grid_df), sum(!grid_df$present),
  paste(paste(grid_df$Tissue[!grid_df$present], grid_df$animal[!grid_df$present]),
        collapse = "; ")))

BARS_X_MAX <-  25000
BARS_X_MIN <- -BARS_X_MAX
MATRIX_GAP <-   2500
DOT_PITCH  <-   1900
MARK_SIZE  <-    1.2

n_per_group <- 4
offsets     <- (seq_len(n_per_group) - 1) * DOT_PITCH
flight_x    <- BARS_X_MIN - MATRIX_GAP - offsets
ground_x    <- BARS_X_MAX + MATRIX_GAP + offsets

is_flight <- age_by_animal$group == "LAR"
dot_x <- setNames(rep(NA_real_, nrow(age_by_animal)), age_by_animal$animal)
dot_x[is_flight]  <- flight_x
dot_x[!is_flight] <- ground_x
grid_df$x <- dot_x[grid_df$animal]

grid_df$age <- ifelse(age_by_animal$age_num[match(grid_df$animal,
                                                  age_by_animal$animal)] < 9,
                      "Y", "O")

X_MIN <- min(flight_x) - DOT_PITCH
X_MAX <- max(ground_x) + DOT_PITCH

HEADER_Y  <- n_tissues + 1.9
ICON_SIZE <- unit(4.5, "mm")

MOUSE_ICON_SVG <- "Plots_For_Paper/mouse.svg"
has_mouse_icon <- file.exists(MOUSE_ICON_SVG)
if (has_mouse_icon) {
  mouse_tmp <- tempfile(fileext = ".png")
  rsvg::rsvg_png(MOUSE_ICON_SVG, mouse_tmp, width = 300)
  mouse_img <- png::readPNG(mouse_tmp)
} else {
  message("Plots_For_Paper/mouse.svg not found - labelling the animal columns ",
          "with the word \"mice\" instead of an icon.")
}

MATRIX_LABEL_Y <- if (has_mouse_icon) -0.9 else 0.15
BOTTOM_EXPAND  <- if (has_mouse_icon) 3.2 else 1.5

matrix_label <- if (has_mouse_icon) {
  mouse_grob <- grid::rasterGrob(mouse_img, interpolate = TRUE,
                                 width = unit(4, "mm"))
  list(
    annotation_custom(mouse_grob,
                      xmin = mean(flight_x), xmax = mean(flight_x),
                      ymin = MATRIX_LABEL_Y, ymax = MATRIX_LABEL_Y),
    annotation_custom(mouse_grob,
                      xmin = mean(ground_x), xmax = mean(ground_x),
                      ymin = MATRIX_LABEL_Y, ymax = MATRIX_LABEL_Y)
  )
} else {
  list(annotate("text", x = c(mean(flight_x), mean(ground_x)),
                y = MATRIX_LABEL_Y, label = "mice",
                size = 6 / .pt, colour = "grey30"))
}

.npc_x <- function(x) (x - X_MIN) / (X_MAX - X_MIN)

XLAB_HJUST <- .npc_x(mean(c(BARS_X_MIN, BARS_X_MAX)))

LEGEND_X <- .npc_x(mean(c(14000, BARS_X_MAX)))

plot <- ggplot(data_to_plot) +
  geom_bar(stat = "identity", aes(y = Tissue, x = NumCells, alpha = age, fill = Tissue),
           colour = "grey70", linewidth = 0.15) +
  geom_vline(xintercept = 0) +
  geom_point(data = grid_df, aes(x = x, y = Tissue), inherit.aes = FALSE,
             shape = 16, size = MARK_SIZE, colour = "grey92") +
  geom_point(data = grid_df[grid_df$present, ],
             aes(x = x, y = Tissue, fill = Tissue, alpha = age),
             inherit.aes = FALSE,
             shape = 21, size = MARK_SIZE, colour = "grey60", stroke = 0.15,
             show.legend = FALSE) +
  matrix_label +
  geom_hline(yintercept = sep_y, colour = "black", linewidth = 0.5) +
  theme_mouseonaut() +
  theme(plot.margin = margin(0.5, 1, 0.5, 1, "mm"),
        axis.title.x           = element_text(hjust = XLAB_HJUST),
        legend.key.size        = unit(3, "mm"),
        legend.title           = element_text(size = 6),
        legend.text            = element_text(size = 6),
        legend.margin          = margin(0, 1, 0, 1)) +
  scale_fill_manual(values = color_v_plot, guide = "none") +
  scale_alpha_manual(values = c("Y" = 0.5, "O" = 1),
                     labels = c("Y" = "3 month", "O" = "8 month"),
                     name = "Age") +
  xlab("Number of Cells") + ylab("") +
  scale_x_continuous(breaks = c(-20000, -10000, 0, 10000, 20000),
                     labels = c(20000, 10000, 0, 10000, 20000),
                     limits = c(X_MIN, X_MAX)) +
  scale_y_discrete(expand = expansion(add = c(BOTTOM_EXPAND, 3.6))) +
  annotation_custom(grid::rasterGrob(iss_img, interpolate = TRUE,
                                     width = ICON_SIZE, height = ICON_SIZE),
                    xmin = mean(flight_x), xmax = mean(flight_x),
                    ymin = HEADER_Y, ymax = HEADER_Y) +
  annotation_custom(grid::rasterGrob(earth_img, interpolate = TRUE,
                                     width = ICON_SIZE, height = ICON_SIZE),
                    xmin = mean(ground_x), xmax = mean(ground_x),
                    ymin = HEADER_Y, ymax = HEADER_Y)

save_plot(snakemake@output[[1]], plot, width = 11, height = 8, units = "cm")

plot_no_legend <- plot + theme(legend.position = "none")
save_plot(snakemake@output[[2]], plot_no_legend, width = 6, height = 6)

idx            <- match(grid_df$animal, age_by_animal$animal)
grid_df$group  <- factor(age_by_animal$group[idx], levels = c("LAR", "HC"))
grid_df$animal <- factor(grid_df$animal, levels = age_by_animal$animal)

animal_age_label <- setNames(ifelse(age_by_animal$age_num < 9, "3", "8"),
                             age_by_animal$animal)

mouse_grid <- ggplot(grid_df, aes(x = animal, y = Tissue)) +
  geom_point(data = grid_df[grid_df$present, ], size = 0.6, colour = "grey30") +
  facet_grid(~ group, scales = "free_x") +
  geom_hline(yintercept = sep_y, colour = "black", linewidth = 0.5) +
  scale_x_discrete(labels = animal_age_label) +
  scale_y_discrete(limits = tissue_levels) +
  theme_mouseonaut() +
  theme(plot.margin      = margin(0.5, 1, 0.5, 0, "mm"),
        panel.grid.major = element_line(colour = "grey93", linewidth = 0.2),
        panel.spacing.x  = unit(1.5, "mm"),
        axis.line        = element_blank(),
        axis.ticks       = element_blank(),
        strip.background = element_blank()) +
  xlab("Age (months)") + ylab("")

save_plot(snakemake@output[[3]], mouse_grid, width = 5, height = 8, units = "cm")

mouse_grid_bare <- mouse_grid + theme(axis.text.y = element_blank())
save_plot(snakemake@output[[4]], mouse_grid_bare, width = 3, height = 8, units = "cm")
