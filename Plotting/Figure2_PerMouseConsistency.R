suppressPackageStartupMessages({
  library(ggplot2)
  library(ggh4x)
  library(dplyr)
  library(data.table)
})

source("Scripts/Functions/Plots_theme.R")

tissues         <- snakemake@params$tissues
deg_method      <- snakemake@params$deg_method
celltype_column <- snakemake@params$celltype_column
min_group_cts   <- as.integer(snakemake@params$min_group_celltypes)
genes_per_group <- as.integer(snakemake@params$genes_per_group)
min_per_group   <- as.integer(snakemake@params$min_per_group)
min_cts_shown   <- as.integer(snakemake@params$min_celltypes_shown)
max_genes       <- suppressWarnings(as.integer(snakemake@params$max_genes))
focus_cells     <- snakemake@params$focus_cells
taxonomy_file   <- snakemake@input$taxonomy

is_separated <- function(value, arm) {
  min(value[arm == "LAR"]) > max(value[arm == "HC"]) ||
    max(value[arm == "LAR"]) < min(value[arm == "HC"])
}

GROUP_COLORS <- c("HC" = "#4575b4", "LAR" = "#d73027", "ns" = "grey70")
GROUP_LABELS <- c("HC" = "HC", "LAR" = "Fl", "ns" = "n.s.")
DODGE <- 0.70

focus <- do.call(rbind, lapply(strsplit(focus_cells, "::", fixed = TRUE),
                               function(x) {
  if (length(x) != 2) stop("focus_cells entries must be 'Tissue::Cell type'")
  data.frame(tissue = x[1], celltype = x[2], stringsAsFactors = FALSE)
}))
focus_tissues <- unique(focus$tissue)

read_pooled_degs <- function(tissue) {
  f <- file.path("Results", tissue, "DEGs",
                 paste0("de_", deg_method, "_for_", celltype_column,
                        "_FCandP_filtered.csv"))
  if (!file.exists(f)) return(NULL)
  d <- read.csv(f)
  if (nrow(d) == 0) return(NULL)
  keep <- d$contrast == "HCvsLAR" &
    (is.na(d$subset_group) | d$subset_group == "")
  if (!any(keep)) return(NULL)
  data.frame(tissue = tissue, gene = d$gene[keep],
             celltype = d$celltype[keep], stringsAsFactors = FALSE)
}

de_calls <- do.call(rbind, lapply(tissues, read_pooled_degs))
if (is.null(de_calls) || nrow(de_calls) == 0) stop("No pooled DE calls found.")

tax_raw <- read.csv(taxonomy_file)

tax_group <- unique(tax_raw[nzchar(tax_raw$CellOntology_Name) &
                            nzchar(tax_raw$Overview2),
                            c("tissue", "CellOntology_Name", "Overview2")])
names(tax_group) <- c("tissue", "celltype", "cellgroup")

de_grouped <- merge(de_calls, tax_group, by = c("tissue", "celltype"),
                    all.x = TRUE)
n_unmapped <- sum(is.na(de_grouped$cellgroup))
if (n_unmapped > 0) {
  message(sprintf("%d DE calls in cell types absent from the taxonomy (dropped)",
                  n_unmapped))
}
de_grouped <- de_grouped[!is.na(de_grouped$cellgroup), ]

group_size <- de_grouped %>%
  distinct(cellgroup, tissue, celltype) %>%
  count(cellgroup, name = "n_celltypes")
eligible <- group_size$cellgroup[group_size$n_celltypes >= min_group_cts]
eligible <- eligible[order(-group_size$n_celltypes[
  match(eligible, group_size$cellgroup)])]
if (length(eligible) == 0) stop("No cell group reaches ", min_group_cts,
                                " cell types.")
message("cell groups used: ",
        paste(sprintf("%s (%d)", eligible, group_size$n_celltypes[
          match(eligible, group_size$cellgroup)]), collapse = ", "))

recurrence <- de_grouped %>%
  count(cellgroup, gene, name = "n_celltypes") %>%
  arrange(cellgroup, desc(n_celltypes), gene)

taken <- character(0)
selection <- list()
for (g in eligible) {
  cand <- recurrence[recurrence$cellgroup == g & !recurrence$gene %in% taken, ]
  cand <- head(cand, genes_per_group)
  if (nrow(cand) == 0) next
  taken <- c(taken, cand$gene)
  selection[[g]] <- cand
}
selection <- do.call(rbind, selection)
if (is.null(selection) || nrow(selection) == 0) stop("Gene selection is empty.")
message(sprintf("%d genes selected, %d per group", nrow(selection),
                genes_per_group))

read_per_mouse <- function(tissue) {
  f <- file.path("Results", tissue, "DEGs",
                 paste0("per_mouse_pseudobulk_", deg_method, "_for_",
                        celltype_column, ".csv"))
  if (!file.exists(f)) stop("Missing ", f)
  d <- fread(f, select = c("gene", "celltype", "sample_id", "logcpm",
                           "group", "covariate", "n_cells"))
  if (nrow(d) == 0) stop(tissue, " has an empty per-mouse export.")
  d$tissue <- tissue
  as.data.frame(d)
}

pm <- do.call(rbind, lapply(focus_tissues, read_per_mouse))
pm <- merge(pm, focus, by = c("tissue", "celltype"))
if (nrow(pm) == 0) {
  stop("None of focus_cells matched an exported tissue x cell type. Check the ",
       "spelling against Results/<Tissue>/DEGs/per_mouse_pseudobulk_*.csv.")
}
missing_pairs <- setdiff(paste(focus$tissue, focus$celltype, sep = "::"),
                         unique(paste(pm$tissue, pm$celltype, sep = "::")))
if (length(missing_pairs) > 0) {
  stop("focus_cells not present in the exports: ",
       paste(missing_pairs, collapse = "; "))
}

cell_totals <- pm %>%
  distinct(tissue, celltype, sample_id, n_cells) %>%
  group_by(tissue, celltype) %>%
  summarise(cells = sum(n_cells), .groups = "drop")

de_key <- paste(de_calls$tissue, de_calls$gene, de_calls$celltype, sep = "\r")
dots <- pm[pm$gene %in% selection$gene &
           paste(pm$tissue, pm$gene, pm$celltype, sep = "\r") %in% de_key, ]
if (nrow(dots) == 0) stop("No selected gene is DE in the chosen cell types.")

dots$mouse_no <- sub(".*Mouse_(\\d+).*", "\\1", dots$sample_id)
if (any(!grepl("^[0-9]+$", dots$mouse_no))) {
  stop("Could not parse a mouse number from every sample_id.")
}

dots <- dots %>%
  group_by(tissue, celltype, gene) %>%
  filter(sum(group == "HC")  >= min_per_group,
         sum(group == "LAR") >= min_per_group) %>%
  ungroup()

study_recurrence <- de_calls %>% count(gene, name = "n_study")
keep_genes <- dots %>%
  distinct(gene, tissue, celltype) %>%
  count(gene, name = "n_shown") %>%
  filter(n_shown >= min_cts_shown) %>%
  left_join(study_recurrence, by = "gene") %>%
  arrange(desc(n_shown), desc(n_study), gene)

dropped_sparse <- setdiff(unique(dots$gene), keep_genes$gene)
if (length(dropped_sparse) > 0) {
  message(sprintf("dropped (DE in < %d of the chosen cell types): %s",
                  min_cts_shown, paste(sort(dropped_sparse), collapse = ", ")))
}
if (!is.na(max_genes) && max_genes > 0 && nrow(keep_genes) > max_genes) {
  message(sprintf("dropped (beyond max_genes = %d): %s", max_genes,
                  paste(keep_genes$gene[(max_genes + 1):nrow(keep_genes)],
                        collapse = ", ")))
  keep_genes <- head(keep_genes, max_genes)
}

dots <- dots[dots$gene %in% keep_genes$gene, ]
if (nrow(dots) == 0) stop("No gene is DE in >= ", min_cts_shown,
                          " of the chosen cell types.")

de_only <- dots

dots <- pm %>%
  filter(gene %in% keep_genes$gene) %>%
  mutate(is_de = paste(tissue, gene, celltype, sep = "\r") %in% de_key,
         mouse_no = sub(".*Mouse_(\\d+).*", "\\1", sample_id)) %>%
  group_by(tissue, celltype, gene) %>%
  filter(sum(group == "HC")  >= min_per_group,
         sum(group == "LAR") >= min_per_group) %>%
  ungroup()
if (any(!grepl("^[0-9]+$", dots$mouse_no))) {
  stop("Could not parse a mouse number from every sample_id.")
}
message(sprintf("%d dots drawn, %d of them in non-significant (grey) panels",
                nrow(dots), sum(!dots$is_de)))

sep <- de_only %>%
  group_by(tissue, celltype, gene) %>%
  summarise(complete = is_separated(logcpm, group), .groups = "drop")
message(sprintf(paste("%d genes; complete separation in %d/%d DE panels",
                      "(%.0f%%), grey panels excluded"),
                n_distinct(de_only$gene), sum(sep$complete), nrow(sep),
                100 * sum(sep$complete) / nrow(sep)))
sep_ct <- sep %>% left_join(cell_totals, by = c("tissue", "celltype")) %>%
  group_by(tissue, celltype, cells) %>%
  summarise(k = sum(complete), n = n(), .groups = "drop") %>%
  arrange(desc(cells))
for (i in seq_len(nrow(sep_ct))) {
  message(sprintf("  %-14s %-32s %6d cells  %2d/%2d separated",
                  sep_ct$tissue[i], sep_ct$celltype[i], sep_ct$cells[i],
                  sep_ct$k[i], sep_ct$n[i]))
}

tax_abbrev <- unique(tax_raw[nzchar(tax_raw$CellOntology_Name) &
                             nzchar(tax_raw$abbreviation),
                             c("tissue", "CellOntology_Name", "abbreviation")])
names(tax_abbrev) <- c("tissue", "celltype", "abbrev")
dots <- merge(dots, tax_abbrev, by = c("tissue", "celltype"), all.x = TRUE)
no_abbrev <- is.na(dots$abbrev) | !nzchar(dots$abbrev)
if (any(no_abbrev)) dots$abbrev[no_abbrev] <-
  substr(dots$celltype[no_abbrev], 1, 14)

dots <- merge(dots, cell_totals, by = c("tissue", "celltype"), all.x = TRUE)

dots$ct_label <- dots$abbrev

message("FOR THE LEGEND (panel D) -- cells contributed by each cell type:")
invisible(apply(
  dots %>% distinct(tissue, celltype, abbrev, cells) %>% arrange(tissue, desc(cells)),
  1, function(r) message(sprintf("   %s / %s (%s): %s cells",
                                 r[["tissue"]], r[["celltype"]], r[["abbrev"]],
                                 format(as.integer(r[["cells"]]), big.mark = ",")))))

ct_levels <- dots %>% distinct(tissue, ct_label, cells) %>%
  arrange(tissue, desc(cells)) %>% pull(ct_label)
dup <- ct_levels[duplicated(ct_levels)]
if (length(dup) > 0)
  warning("Fig. 2D: cell-type abbreviation(s) shared across tissues (",
          paste(unique(dup), collapse = ", "),
          "); column order within a tissue may not follow cell number.",
          call. = FALSE)
dots$ct_label <- factor(dots$ct_label, levels = unique(ct_levels))

gene_levels <- keep_genes$gene[keep_genes$gene %in% unique(dots$gene)]
dots$gene   <- factor(dots$gene, levels = gene_levels)
dots$tissue <- factor(gsub("_", " ", dots$tissue),
                      levels = gsub("_", " ", focus_tissues))
dots$group  <- factor(dots$group, levels = c("HC", "LAR"))

dots$col_key <- factor(ifelse(dots$is_de, as.character(dots$group), "ns"),
                       levels = c("HC", "LAR", "ns"))

overlap <- dots %>%
  filter(is_de) %>%
  group_by(tissue, ct_label, gene) %>%
  summarise(complete = is_separated(logcpm, group), .groups = "drop") %>%
  filter(!complete)
message(sprintf("%d of %d panels marked as overlapping", nrow(overlap),
                nrow(sep)))

plot <- ggplot(dots, aes(x = group, y = logcpm, colour = col_key)) +
  stat_summary(fun = median, geom = "crossbar", width = 0.55,
               linewidth = 0.18, fatten = 0, show.legend = FALSE) +
  geom_point(aes(shape = factor(covariate)),
             position = position_jitter(width = 0.17, height = 0, seed = 42),
             size = 0.7, alpha = 0.9) +
  facet_nested(gene ~ tissue + ct_label, scales = "free_y",
               nest_line = element_line(linewidth = 0.2, colour = "grey60"),
               strip = strip_nested(size = "variable")) +
  scale_colour_manual(values = GROUP_COLORS, labels = GROUP_LABELS,
                      name = NULL) +
  scale_shape_manual(values = c("4" = 16, "9" = 17), name = "Age") +
  guides(colour = guide_legend(override.aes = list(size = 1)),
         shape  = guide_legend(override.aes = list(size = 1))) +
  labs(x = NULL, y = expression(log[2]*"CPM per mouse")) +
  theme_mouseonaut() +
  theme(
        legend.margin    = margin(0, 0, 0, 0),
        legend.key.size  = unit(0.3, "cm"),
        legend.text      = element_text(size = 6),
        legend.title     = element_text(size = 6),
        strip.text.y     = element_text(size = 6, angle = 0, face = "italic",
                                        margin = margin(1, 1, 1, 1)),
        strip.text.x     = element_text(size = 6,
                                        margin = margin(1, 1, 1, 1)),
        panel.border     = element_rect(colour = "grey80", fill = NA,
                                        linewidth = 0.2),
        panel.spacing.x  = unit(0.12, "cm"),
        panel.spacing.y  = unit(0.05, "cm"),
        axis.text.x      = element_text(size = 6, lineheight = 0.9),
        axis.text.y      = element_text(size = 6),
        axis.title.y     = element_text(size = 7)) +
  scale_y_continuous(
    breaks = function(lims) {
      b <- scales::breaks_pretty(n = 2)(lims)
      b[b >= lims[1] & b <= lims[2]]
    },
    expand = expansion(mult = 0.12))

if (nrow(overlap) > 0) {
  plot <- plot +
    geom_text(data = overlap, aes(x = -Inf, y = Inf, label = "†"),
              inherit.aes = FALSE, hjust = -0.5, vjust = 1.3, size = 6 / .pt,
              colour = "grey35")
} else {
  message("every panel separates completely; no † markers drawn")
}

save_plot(snakemake@output[[1]], plot, width = 8, height = 7, unit = "cm")
