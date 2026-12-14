suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(stringr)
  library(data.table)
})

source("Scripts/Functions/Plots_theme.R")

celltype_column <- snakemake@params$celltype_column
primary_method  <- snakemake@params$primary_deg_method

PT <- 6

LAB_FLIGHT <- "Flight"
LAB_GROUND <- "Ground"
ARM_COLS   <- c(Ground = "#4575b4", Flight = "#d73027")

P_LOC <- 0.05
LFC   <- 0.5

N_COL <- 4

fit <- fread(snakemake@input$interaction,
             select = c("gene", "celltype", "Tissue", "logFC__interaction",
                        "p_adj.loc__interaction"))

calls <- fit[!is.na(fit$`p_adj.loc__interaction`) &
               fit$`p_adj.loc__interaction` < P_LOC &
               abs(fit$logFC__interaction) > LFC, ]
if (nrow(calls) == 0) stop("The interaction fit makes no call at the reported thresholds.")

drawn <- copy(calls)

message(sprintf("Fig. S15: %d calls at p_adj.loc < %.2f and |logFC| > %.1f, all drawn.",
                nrow(drawn), P_LOC, LFC))

exported <- snakemake@params$interaction_genes
missing_from_config <- setdiff(unique(calls$gene), exported)
if (length(missing_from_config) > 0) {
  stop("PerMouse.interaction_export_genes is stale: the fit calls ",
       paste(missing_from_config, collapse = ", "),
       ", which the per-mouse export does not carry. Update the key in ",
       "analysis.config.yaml and force the affected per-mouse exports.")
}

pm <- rbindlist(lapply(unique(drawn$Tissue), function(tissue) {
  f <- file.path("Results", tissue, "DEGs",
                 sprintf("per_mouse_pseudobulk_%s_for_%s.csv",
                         primary_method, celltype_column))
  if (!file.exists(f)) stop("Expected input not found: ", f)
  d <- fread(f, select = c("gene", "celltype", "sample_id", "logcpm",
                           "group", "n_cells", "covariate"))
  want <- drawn[drawn$Tissue == tissue, ]
  d <- d[d$gene %in% want$gene & d$celltype %in% want$celltype, ]
  if (nrow(d) == 0) return(NULL)
  d$Tissue <- tissue
  d
}), use.names = TRUE, fill = TRUE)

if (nrow(pm) == 0) {
  stop("No per-mouse rows for any drawn call. The exports predate ",
       "PerMouse.interaction_export_genes: force rule per_mouse_pseudobulk ",
       "for ", paste(unique(drawn$Tissue), collapse = ", "), ".")
}

pm$combo    <- paste(pm$Tissue, pm$celltype, pm$gene, sep = "||")
drawn$combo <- paste(drawn$Tissue, drawn$celltype, drawn$gene, sep = "||")
pm <- pm[pm$combo %in% drawn$combo, ]

absent <- setdiff(drawn$combo, unique(pm$combo))
if (length(absent) > 0) {
  message(sprintf("Fig. S15: %d of %d drawn calls have no per-mouse rows (failed min_cells / min_total_count): %s",
                  length(absent), nrow(drawn), paste(absent, collapse = "; ")))
}

pm$arm <- factor(ifelse(pm$group == "LAR", LAB_FLIGHT, LAB_GROUND),
                 levels = c(LAB_GROUND, LAB_FLIGHT))
pm$age_lab <- factor(ifelse(as.character(pm$covariate) == "4", "3 M", "8 M"),
                     levels = c("3 M", "8 M"))

pm$facet_lab <- str_wrap(sprintf("%s — %s, %s", pm$gene,
                                 str_replace_all(pm$Tissue, "_", " "),
                                 pm$celltype),
                         width = 22)

n_animals <- pm %>% count(facet_lab, arm, age_lab)
message(sprintf("Fig. S15: %d rows, %d facets, %d-%d animals per group",
                nrow(pm), length(unique(pm$facet_lab)),
                min(n_animals$n), max(n_animals$n)))

pm_mean <- pm %>%
  group_by(facet_lab, arm, age_lab) %>%
  summarise(logcpm = mean(logcpm), .groups = "drop")

dodge <- position_dodge(width = 0.3)

p <- ggplot(pm, aes(x = age_lab, y = logcpm, colour = arm, group = arm)) +
  geom_line(data = pm_mean, linewidth = 0.4, position = dodge) +
  geom_point(aes(size = n_cells), position = dodge, alpha = 0.9) +
  facet_wrap(~ facet_lab, scales = "free_y", ncol = N_COL) +
  scale_colour_manual(values = ARM_COLS, name = NULL) +
  scale_size_continuous(range = c(0.5, 2.2), name = "Cells per mouse") +
  scale_y_continuous(
    breaks = function(lims) {
      b <- scales::breaks_pretty(n = 2)(lims)
      b[b >= lims[1] & b <= lims[2]]
    },
    expand = expansion(mult = 0.12)) +
  labs(x = NULL, y = expression(log[2]*"CPM per mouse")) +
  theme_mouseonaut() +
  theme(
        strip.text       = element_text(size = PT, lineheight = 0.9,
                                        margin = margin(1, 1, 1, 1)),
        axis.text        = element_text(size = PT),
        axis.title       = element_text(size = PT + 1),
        legend.position  = "bottom",
        legend.text      = element_text(size = PT),
        legend.title     = element_text(size = PT),
        legend.key.size  = unit(2.5, "mm"),
        legend.box.spacing = unit(1, "mm"),
        panel.border     = element_rect(colour = "grey80", fill = NA,
                                        linewidth = 0.2),
        panel.spacing.x  = unit(0.12, "cm"),
        panel.spacing.y  = unit(0.15, "cm"))

n_rows <- ceiling(length(unique(pm$facet_lab)) / N_COL)
height <- min(22.0, 3.0 + 3.6 * n_rows)
if (height >= 22.0 && (22.0 - 3.0) / n_rows < 1.8) {
  warning(sprintf(paste("Fig. S15: %d facets in %d rows leaves %.1f cm per row;",
                        "check the strip labels and axis text are legible at",
                        "the 6 pt floor."),
                  length(unique(pm$facet_lab)), n_rows, (22.0 - 3.0) / n_rows))
}

save_plot(snakemake@output[[1]], p, width = 18.4, height = height, units = "cm")
