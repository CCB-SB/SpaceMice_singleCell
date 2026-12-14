suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(stringr)
  library(data.table)
  library(patchwork)
})

source("Scripts/Functions/Plots_theme.R")

Tissues         <- snakemake@params$tissues
celltype_column <- snakemake@params$celltype_column
primary_method  <- snakemake@params$primary_deg_method
secondary_method <- snakemake@params$secondary_deg_method

PT          <- 6
AGE_CONTRAST <- "group_4vsgroup_9"

CORE_GENES  <- snakemake@params$core_genes
if (is.null(CORE_GENES) || length(CORE_GENES) == 0)
  stop("params$core_genes is empty: set PerMouse.always_export_genes in analysis.config.yaml.")

LAB_AGS  <- "Flight"
LAB_AGE  <- "Ground"
ARM_COLS <- c(Ground = "#4575b4", Flight = "#d73027")

read_calls <- function(method) {
  rows <- lapply(Tissues, function(tissue) {
    f <- file.path("Results", tissue, "DEGs",
                   sprintf("de_%s_for_%s_FCandP_filtered.csv", method, celltype_column))
    if (!file.exists(f)) {
      stop("Expected input not found: ", f)
    }
    d <- fread(f, select = c("gene", "celltype", "avg_log2FC",
                             "contrast", "subset_group"))
    if (nrow(d) == 0) return(NULL)
    d <- d[d$contrast == AGE_CONTRAST, ]
    if (nrow(d) == 0) return(NULL)
    d$Tissue <- tissue
    d
  })
  out <- rbindlist(rows, use.names = TRUE, fill = TRUE)
  if (nrow(out) == 0) stop("No ", AGE_CONTRAST, " calls for method ", method)
  out$call_id <- paste(out$Tissue, out$celltype, out$gene, out$subset_group,
                       sep = "||")
  out$arm_label <- factor(ifelse(out$subset_group == "LAR", LAB_AGS, LAB_AGE),
                          levels = c(LAB_AGE, LAB_AGS))
  out
}

primary   <- read_calls(primary_method)
secondary <- read_calls(secondary_method)

yield <- bind_rows(
  primary   %>% mutate(method = primary_method),
  secondary %>% mutate(method = secondary_method)
) %>%
  group_by(method, arm_label) %>%
  summarise(n_calls = n(),
            n_cts   = n_distinct(paste(Tissue, celltype)),
            .groups = "drop") %>%
  mutate(method_lab = factor(
    ifelse(method == primary_method,
           sprintf("%s\n(donor-level, primary)", method),
           sprintf("%s\n(cell-level, secondary)", method)),
    levels = c(sprintf("%s\n(donor-level, primary)", primary_method),
               sprintf("%s\n(cell-level, secondary)", secondary_method))))

for (i in seq_len(nrow(yield))) {
  message(sprintf("FOR THE TEXT: %-12s %-8s %5d age calls in %3d cell types.",
                  yield$method[i], as.character(yield$arm_label[i]),
                  yield$n_calls[i], yield$n_cts[i]))
}
message(sprintf(
  "FOR THE TEXT: the cell-level test makes %.0fx as many age calls as the donor-level one (%d vs %d).",
  sum(yield$n_calls[yield$method == secondary_method]) /
    max(sum(yield$n_calls[yield$method == primary_method]), 1),
  sum(yield$n_calls[yield$method == secondary_method]),
  sum(yield$n_calls[yield$method == primary_method])))

p_a <- ggplot(yield, aes(x = method_lab, y = n_calls, fill = arm_label)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.68) +
  geom_text(aes(label = sprintf("%d\n(%d cell types)", n_calls, n_cts)),
            position = position_dodge(width = 0.75),
            vjust = -0.25, size = PT / .pt, lineheight = 0.85) +
  scale_y_log10(expand = expansion(mult = c(0, 0.28))) +
  scale_fill_manual(values = ARM_COLS, name = NULL) +
  labs(x = NULL, y = "Age calls (gene × cell type)") +
  theme_mouseonaut() +
  theme(axis.text          = element_text(size = PT),
        axis.title         = element_text(size = PT + 1),
        legend.position    = "bottom",
        legend.text        = element_text(size = PT),
        legend.key.size    = unit(2.5, "mm"),
        legend.box.spacing = unit(1, "mm"),
        panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.2))

shared <- merge(
  primary[, .(call_id, Tissue, celltype, arm_label, fc_primary = avg_log2FC)],
  secondary[, .(call_id, fc_secondary = avg_log2FC)],
  by = "call_id")

n_primary_only   <- length(setdiff(primary$call_id, secondary$call_id))
n_secondary_only <- length(setdiff(secondary$call_id, primary$call_id))

if (nrow(shared) < 3) {
  message("Fewer than 3 shared calls -- panel B replaced by a statement.")
  p_b <- ggplot() + theme_void() +
    annotate("text", x = 0, y = 0, size = PT / .pt,
             label = sprintf("Only %d calls made by both methods", nrow(shared)))
} else {
  agree <- sum(sign(shared$fc_primary) == sign(shared$fc_secondary))
  r_shared <- cor(shared$fc_primary, shared$fc_secondary, use = "complete.obs")
  message(sprintf(
    "FOR THE TEXT: %d calls are made by both methods -- %.1f%% of the %d donor-level calls. Direction agrees in %d of %d (%.1f%%); r = %+.3f.",
    nrow(shared), 100 * nrow(shared) / nrow(primary), nrow(primary),
    agree, nrow(shared), 100 * agree / nrow(shared), r_shared))
  message(sprintf(
    "FOR THE TEXT: %d donor-level calls are MISSED by the cell-level test, and %d cell-level calls have no donor-level support.",
    n_primary_only, n_secondary_only))

  p_b <- ggplot(shared, aes(x = fc_primary, y = fc_secondary, colour = arm_label)) +
    geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey80") +
    geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey80") +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                linewidth = 0.2, colour = "grey60") +
    geom_point(size = 0.8, alpha = 0.8) +
    scale_colour_manual(values = ARM_COLS, name = NULL) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.12, vjust = 1.3,
             size = PT / .pt, lineheight = 0.95, fontface = "bold",
             label = sprintf("%d of %d calls shared\ndirection agrees %d/%d",
                             nrow(shared), nrow(primary), agree, nrow(shared))) +
    labs(x = sprintf("log2FC, %s (donor-level)", primary_method),
         y = sprintf("log2FC, %s (cell-level)", secondary_method)) +
    theme_mouseonaut() +
    theme(axis.text          = element_text(size = PT),
          axis.title         = element_text(size = PT + 1),
          legend.position    = "bottom",
          legend.text        = element_text(size = PT),
          legend.key.size    = unit(2.5, "mm"),
          legend.box.spacing = unit(1, "mm"))
}

core_calls <- secondary[secondary$gene %in% CORE_GENES, ]
core_calls <- unique(core_calls[, .(Tissue, celltype, gene, subset_group, arm_label)])

if (nrow(core_calls) == 0) {
  stop("The cell-level test makes no age call on any of: ",
       paste(CORE_GENES, collapse = ", "),
       ". Panel C has nothing to audit -- decide how the supplement reports ",
       "that before rerunning.")
}

MAX_FACETS <- 12
core_calls <- core_calls[order(core_calls$gene, core_calls$Tissue,
                               core_calls$celltype), ]
if (nrow(core_calls) > MAX_FACETS) {
  message(sprintf("panel C: %d core-gene calls, showing the first %d by gene and tissue.",
                  nrow(core_calls), MAX_FACETS))
  core_calls <- core_calls[seq_len(MAX_FACETS), ]
}

message(sprintf("panel C: auditing %d gene x cell-type candidates in %d tissues.",
                nrow(core_calls), n_distinct(core_calls$Tissue)))
for (i in seq_len(nrow(core_calls))) {
  message(sprintf("panel C: %-8s %-22s %-34s called in %s",
                  core_calls$gene[i], core_calls$Tissue[i],
                  core_calls$celltype[i], as.character(core_calls$arm_label[i])))
}

pm <- rbindlist(lapply(unique(core_calls$Tissue), function(tissue) {
  f <- file.path("Results", tissue, "DEGs",
                 sprintf("per_mouse_pseudobulk_%s_for_%s.csv",
                         primary_method, celltype_column))
  if (!file.exists(f)) stop("Expected input not found: ", f)
  d <- fread(f, select = c("gene", "celltype", "sample_id", "logcpm",
                           "group", "n_cells", "covariate"))
  wanted <- core_calls[core_calls$Tissue == tissue, ]
  d <- d[d$gene %in% wanted$gene & d$celltype %in% wanted$celltype, ]
  if (nrow(d) == 0) return(NULL)
  d$Tissue <- tissue
  d
}), use.names = TRUE, fill = TRUE)

if (nrow(pm) == 0) stop("No per-mouse rows for any panel C candidate.")

pm$combo <- paste(pm$Tissue, pm$celltype, pm$gene, sep = "||")
core_calls$combo <- paste(core_calls$Tissue, core_calls$celltype,
                          core_calls$gene, sep = "||")
pm <- pm[pm$combo %in% core_calls$combo, ]

pm$arm <- factor(ifelse(pm$group == "LAR", LAB_AGS, LAB_AGE),
                 levels = c(LAB_AGE, LAB_AGS))
pm$age_lab <- factor(ifelse(as.character(pm$covariate) == "4", "3 M", "8 M"),
                     levels = c("3 M", "8 M"))
pm$facet_lab <- str_wrap(sprintf("%s — %s, %s", pm$gene,
                                 str_replace_all(pm$Tissue, "_", " "),
                                 pm$celltype),
                         width = 26)

n_animals <- pm %>% count(facet_lab, arm, age_lab)
message(sprintf("panel C: %d rows, %d-%d animals per group",
                nrow(pm), min(n_animals$n), max(n_animals$n)))

pm_mean <- pm %>%
  group_by(facet_lab, arm, age_lab) %>%
  summarise(logcpm = mean(logcpm), .groups = "drop")

dodge <- position_dodge(width = 0.3)

p_c <- ggplot(pm, aes(x = age_lab, y = logcpm, colour = arm, group = arm)) +
  geom_line(data = pm_mean, linewidth = 0.4, position = dodge) +
  geom_point(aes(size = n_cells), position = dodge, alpha = 0.9) +
  facet_wrap(~ facet_lab, scales = "free_y", ncol = 3) +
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

fig <- (p_a | p_b) / p_c +
  plot_layout(heights = c(1, 1.45)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = PT + 2, face = "bold"))

save_plot(snakemake@output[[1]], fig, width = 18.4, height = 17, units = "cm")

message("Supplementary wilcox-age figure: three panels written.")
