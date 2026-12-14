suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(stringr)
})

source("Scripts/Functions/Plots_theme.R")

Tissues         <- snakemake@params$tissues
deg_method      <- snakemake@params$deg_method
celltype_column <- snakemake@params$celltype_column
rank_method     <- snakemake@params$rank_method
gene_sets       <- snakemake@params$gene_sets
direction       <- snakemake@params$direction

Q_CUT    <- 0.05
TOP_SETS <- 8
PT       <- 6

LAB_AGS <- "AGS"
LAB_AGE <- "AGE"
DIR_COLS <- c(down = "#4575b4", up = "#d73027")

read_pw <- function(tissue) {
  f <- file.path("Results", tissue, "Pathways",
                 sprintf("pathways_%s_for_%s_preranked_%s_%s_%s.csv",
                         deg_method, celltype_column, rank_method,
                         gene_sets, direction))
  if (!file.exists(f)) stop("Expected input not found: ", f)
  d <- read.csv(f)
  if (nrow(d) == 0) return(NULL)
  d$Tissue <- tissue
  d
}

pw <- bind_rows(lapply(Tissues, read_pw))
if (is.null(pw) || nrow(pw) == 0) stop("No pathway rows read for Figure 4.")

pw$arm      <- sub(".*__", "", pw$comparison)
pw$contrast <- sub("__.*", "", pw$comparison)
pw$set_id   <- paste(pw$Tissue, pw$celltype, pw$term, sep = "||")
pw$ct_key   <- paste(pw$Tissue, pw$celltype, sep = " / ")

sig <- pw %>%
  filter(contrast == "group_4vsgroup_9", !is.na(fdr.q.val), fdr.q.val < Q_CUT) %>%
  mutate(arm_label = factor(ifelse(arm == "LAR", LAB_AGS, LAB_AGE),
                            levels = c(LAB_AGE, LAB_AGS)),
         dir = ifelse(nes > 0, "up", "down"))
if (nrow(sig) == 0) stop("No enriched age sets at q < ", Q_CUT)

for (a in levels(sig$arm_label)) {
  s <- sig[sig$arm_label == a, ]
  message(sprintf(
    "FOR THE TEXT: %s -- %d enriched set x cell-type calls across %d tissues and %d cell types; %d up / %d down, median NES %+.2f.",
    a, nrow(s), n_distinct(s$Tissue), n_distinct(paste(s$Tissue, s$celltype)),
    sum(s$nes > 0), sum(s$nes < 0), median(s$nes)))
}

set_counts  <- sig %>% count(term, sort = TRUE)
breadth_cut <- set_counts$n[min(TOP_SETS, nrow(set_counts))]
top_terms   <- set_counts$term[set_counts$n >= breadth_cut]

if (length(top_terms) > TOP_SETS) {
  message(sprintf(
    "panel A: showing %d sets rather than %d -- %d sets tie at %d enriched set x cell-type calls and all are kept.",
    length(top_terms), TOP_SETS, sum(set_counts$n == breadth_cut), breadth_cut))
}

pretty_set <- function(x) {
  x <- sub("^HALLMARK_", "", x)
  x <- str_to_sentence(gsub("_", " ", x))
  x <- sub("^Tnfa signaling via nfkb$",    "TNFα signalling via NF-κB", x)
  x <- sub("^Il2 stat5 signaling$",        "IL2–STAT5 signalling",      x)
  x <- sub("^Il6 jak stat3 signaling$",    "IL6–JAK–STAT3 signalling",  x)
  sub("^Myc targets v1$", "MYC targets V1", x)
}

bars <- sig %>%
  filter(term %in% top_terms) %>%
  count(term, arm_label, dir, name = "n_ct") %>%
  mutate(signed = ifelse(dir == "down", -n_ct, n_ct),
         term_lab = factor(pretty_set(term),
                           levels = rev(pretty_set(top_terms))))

for (i in seq_len(nrow(bars))) {
  message(sprintf("panel A: %-32s %-16s %-4s %2d cell types",
                  bars$term_lab[i], bars$arm_label[i], bars$dir[i], bars$n_ct[i]))
}

dir_test <- lapply(top_terms, function(tm) {
  s <- sig[sig$term == tm, ]
  tab <- table(factor(s$arm_label, levels = levels(sig$arm_label)),
               factor(s$dir, levels = c("up", "down")))
  if (any(rowSums(tab) == 0)) return(NULL)
  data.frame(term = tm,
             ground_up = tab[LAB_AGE, "up"], ground_down = tab[LAB_AGE, "down"],
             flight_up = tab[LAB_AGS, "up"], flight_down = tab[LAB_AGS, "down"],
             p = fisher.test(tab)$p.value)
})
dir_test <- bind_rows(dir_test)
if (nrow(dir_test) > 0) {
  dir_test$q <- p.adjust(dir_test$p, method = "BH")
  for (i in seq_len(nrow(dir_test))) {
    message(sprintf("direction test: %-34s ground %2d/%-2d flight %2d/%-2d  p = %.3f  q = %.3f",
                    sub("^HALLMARK_", "", dir_test$term[i]),
                    dir_test$ground_up[i], dir_test$ground_down[i],
                    dir_test$flight_up[i], dir_test$flight_down[i],
                    dir_test$p[i], dir_test$q[i]))
  }
  message(sprintf(
    "FOR THE TEXT: of the %d sets shown, %d show a direction difference between arms at BH q < 0.05 (smallest raw p = %.3f, %s).",
    nrow(dir_test), sum(dir_test$q < 0.05), min(dir_test$p),
    sub("^HALLMARK_", "", dir_test$term[which.min(dir_test$p)])))
}

IMMUNE_SETS <- c("INTERFERON_ALPHA_RESPONSE", "INTERFERON_GAMMA_RESPONSE",
                 "INFLAMMATORY_RESPONSE", "TNFA_SIGNALING_VIA_NFKB",
                 "IL6_JAK_STAT3_SIGNALING", "IL2_STAT5_SIGNALING",
                 "COMPLEMENT", "ALLOGRAFT_REJECTION")
LIPID_SETS  <- c("CHOLESTEROL_HOMEOSTASIS", "FATTY_ACID_METABOLISM",
                 "BILE_ACID_METABOLISM", "ADIPOGENESIS")
for (a in levels(sig$arm_label)) {
  s <- sig[sig$arm_label == a, ]
  bare <- sub("^HALLMARK_", "", s$term)
  message(sprintf("FOR THE TEXT: %s -- immune sets %d/%d (%.1f%%), lipid/sterol %d/%d (%.1f%%).",
                  a, sum(bare %in% IMMUNE_SETS), nrow(s),
                  100 * mean(bare %in% IMMUNE_SETS),
                  sum(bare %in% LIPID_SETS), nrow(s),
                  100 * mean(bare %in% LIPID_SETS)))
}

map_df <- pw %>%
  filter(comparison %in% c("group_4vsgroup_9__HC", "group_4vsgroup_9__LAR")) %>%
  mutate(arm_label = factor(ifelse(arm == "LAR", LAB_AGS, LAB_AGE),
                            levels = c(LAB_AGE, LAB_AGS)),
         is_sig = !is.na(fdr.q.val) & fdr.q.val < Q_CUT,
         ct_id  = paste(Tissue, celltype, sep = " / "))

shared_cts <- intersect(
  unique(map_df$ct_id[map_df$arm_label == LAB_AGE]),
  unique(map_df$ct_id[map_df$arm_label == LAB_AGS]))
map_df <- map_df[map_df$ct_id %in% shared_cts & map_df$term %in% top_terms, ]
if (nrow(map_df) == 0) stop("Nothing left for the pathway map.")

.order_by_cluster <- function(df, row_var, col_var) {
  wide <- df %>%
    mutate(.r = .data[[row_var]],
           .c = paste(.data[[col_var]], .data$arm_label)) %>%
    group_by(.r, .c) %>%
    summarise(nes = mean(nes, na.rm = TRUE), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = .c, values_from = nes)
  m <- as.matrix(wide[, -1, drop = FALSE])
  rownames(m) <- wide$.r
  m[!is.finite(m)] <- 0
  if (nrow(m) < 3) return(rownames(m))
  rownames(m)[stats::hclust(stats::dist(m), method = "average")$order]
}

term_levels <- .order_by_cluster(map_df, "term",  "ct_id")
ct_levels   <- .order_by_cluster(map_df, "ct_id", "term")

map_df$term_lab <- factor(pretty_set(map_df$term),
                          levels = rev(pretty_set(term_levels)))
map_df$ct_id    <- factor(map_df$ct_id, levels = ct_levels)

message(sprintf("panel A: %d cell types shared by both arms, %d sets, %d of %d tiles significant",
                length(shared_cts), length(top_terms), sum(map_df$is_sig), nrow(map_df)))

nes_lim <- max(abs(map_df$nes), na.rm = TRUE)

suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(circlize)
})

.to_matrix <- function(df, arm) {
  d <- df[df$arm_label == arm, ]
  m <- matrix(NA_real_,
              nrow = length(term_levels), ncol = length(ct_levels),
              dimnames = list(pretty_set(term_levels), ct_levels))
  m[cbind(match(pretty_set(d$term), rownames(m)),
          match(as.character(d$ct_id), colnames(m)))] <- d$nes
  m
}
.sig_matrix <- function(df, arm) {
  d <- df[df$arm_label == arm & df$is_sig, ]
  m <- matrix(FALSE,
              nrow = length(term_levels), ncol = length(ct_levels),
              dimnames = list(pretty_set(term_levels), ct_levels))
  m[cbind(match(pretty_set(d$term), rownames(m)),
          match(as.character(d$ct_id), colnames(m)))] <- TRUE
  m
}

mat_g <- .to_matrix(map_df, LAB_AGE);  sig_g <- .sig_matrix(map_df, LAB_AGE)
mat_f <- .to_matrix(map_df, LAB_AGS);  sig_f <- .sig_matrix(map_df, LAB_AGS)

ht_col <- colorRamp2(c(-nes_lim, 0, nes_lim), c("#4575b4", "white", "#d73027"))

tissue_of_col <- sub(" / .*", "", ct_levels)
tissue_pal <- read.csv("data/colors.csv", strip.white = FALSE)
colors_tissue <- setNames(tissue_pal$Color, tissue_pal$ID)
colors_tissue <- colors_tissue[names(colors_tissue) %in% tissue_of_col]

.top_annot <- function(show_name) HeatmapAnnotation(
  Tissue = tissue_of_col,
  col = list(Tissue = colors_tissue),
  show_legend = FALSE,
  show_annotation_name = show_name,
  annotation_name_side = "left",
  annotation_name_gp = gpar(fontsize = PT),
  simple_anno_size = unit(2, "mm")
)

source("Scripts/Functions/celltype_labels.R")
col_labels <- ct_truncate(sub("^[^/]+ / ", "", ct_levels), 32)

.dot_fun <- function(sig) function(j, i, x, y, w, h, fill) {
  if (isTRUE(sig[i, j]))
    grid.points(x, y, pch = 16, size = unit(0.6, "mm"),
                gp = gpar(col = "grey10"))
}

.ht <- function(m, sig, title, annot, legend, row_names) {
  Heatmap(
    m, name = "NES", col = ht_col, na_col = "grey96",
    top_annotation = annot,
    cell_fun = .dot_fun(sig),
    cluster_rows = FALSE, cluster_columns = FALSE,
    show_row_names = row_names, row_names_side = "left",
    row_names_gp = gpar(fontsize = PT),
    column_labels = col_labels,
    column_names_gp = gpar(fontsize = PT),
    column_names_rot = 45,
    column_title = title,
    column_title_gp = gpar(fontsize = PT + 1, fontface = "bold"),
    show_heatmap_legend = legend,
    heatmap_legend_param = list(
      title_gp = gpar(fontsize = PT + 1), labels_gp = gpar(fontsize = PT + 1),
      direction = "horizontal",
      grid_height = unit(2, "mm"), legend_width = unit(20, "mm")
    )
  )
}

HEATMAP_OVERHEAD_CM <- 3.8
HEATMAP_ROW_CM      <- 0.28
heatmap_height_cm   <- HEATMAP_OVERHEAD_CM +
                       HEATMAP_ROW_CM * length(top_terms)

message(sprintf("panel A: %d sets x 2 arms side by side -> %.1f cm tall",
                length(top_terms), heatmap_height_cm))

save_device_plot(snakemake@output$recurrent, function() {
  draw(.ht(mat_g, sig_g, LAB_AGE, .top_annot(TRUE),  TRUE,  TRUE) +
       .ht(mat_f, sig_f, LAB_AGS, .top_annot(FALSE), FALSE, FALSE),
       ht_gap = unit(2.5, "mm"),
       padding = unit(c(4, 2, 2, 2), "mm"),
       heatmap_legend_side = "bottom",
       merge_legend = TRUE)
}, width = 18 / 2.54, height = heatmap_height_cm / 2.54)

pair_nes <- function(comp_x, comp_y, label) {
  dx <- pw[pw$comparison == comp_x, c("set_id", "Tissue", "celltype", "nes")]
  dy <- pw[pw$comparison == comp_y, c("set_id", "nes")]
  names(dx)[names(dx) == "nes"] <- "nes_x"
  names(dy)[names(dy) == "nes"] <- "nes_y"
  d <- merge(dx, dy, by = "set_id")
  if (nrow(d) < 10) {
    warning("Fewer than 10 paired sets for ", label, call. = FALSE)
    return(NULL)
  }
  d$panel <- label
  d
}

pairs_df <- bind_rows(
  pair_nes("group_4vsgroup_9__HC", "group_4vsgroup_9__LAR",
           "Aging: ground vs flight"),
  pair_nes("HCvsLAR__4", "HCvsLAR__9",
           "Flight: young vs mature")
)
if (nrow(pairs_df) == 0) stop("Panel B has no paired sets.")

ov_tested <- pw %>%
  filter(comparison %in% c("group_4vsgroup_9__HC", "group_4vsgroup_9__LAR")) %>%
  mutate(arm2 = ifelse(arm == "LAR", "flight", "ground"),
         is_sig = !is.na(fdr.q.val) & fdr.q.val < Q_CUT) %>%
  select(set_id, arm2, is_sig, nes) %>%
  tidyr::pivot_wider(names_from = arm2, values_from = c(is_sig, nes)) %>%
  filter(!is.na(is_sig_flight), !is.na(is_sig_ground))
if (nrow(ov_tested) > 0) {
  both_sig <- ov_tested %>% filter(is_sig_flight, is_sig_ground)
  message(sprintf(
    "FOR THE TEXT: of %d set x cell-type combinations tested in both arms, %d were enriched in flight only, %d on the ground only, and %d in both -- of which %d agreed in direction (%.0f%%; chance is 50%%).",
    nrow(ov_tested),
    sum(ov_tested$is_sig_flight & !ov_tested$is_sig_ground),
    sum(ov_tested$is_sig_ground & !ov_tested$is_sig_flight),
    nrow(both_sig),
    sum(sign(both_sig$nes_flight) == sign(both_sig$nes_ground)),
    100 * mean(sign(both_sig$nes_flight) == sign(both_sig$nes_ground))))
}

stats <- pairs_df %>%
  group_by(panel) %>%
  summarise(r = cor(nes_x, nes_y, use = "complete.obs"),
            n_pairs = n(),
            n_cts = n_distinct(paste(Tissue, celltype)),
            .groups = "drop")
for (i in seq_len(nrow(stats))) {
  message(sprintf("FOR THE LEGEND (panel B): %s -- r = %+.3f over %d set x cell-type pairs in %d cell types.",
                  stats$panel[i], stats$r[i], stats$n_pairs[i], stats$n_cts[i]))
}

tax_raw <- read.csv(snakemake@input$taxonomy)
tax <- unique(tax_raw[nzchar(tax_raw$CellOntology_Name) &
                      nzchar(tax_raw$Overview2),
                      c("tissue", "CellOntology_Name", "Overview2")])
names(tax) <- c("Tissue", "celltype", "lineage")

paired_cts <- intersect(
  unique(pw$ct_key[pw$comparison == "group_4vsgroup_9__HC"]),
  unique(pw$ct_key[pw$comparison == "group_4vsgroup_9__LAR"]))

lin <- pw %>%
  filter(comparison %in% c("group_4vsgroup_9__HC", "group_4vsgroup_9__LAR"),
         ct_key %in% paired_cts) %>%
  left_join(tax, by = c("Tissue", "celltype")) %>%
  filter(!is.na(lineage))

lin_n <- lin %>% distinct(lineage, ct_key) %>% count(lineage, name = "n_ct")
lin_sig <- lin %>%
  filter(!is.na(fdr.q.val), fdr.q.val < Q_CUT) %>%
  mutate(arm_label = factor(ifelse(arm == "LAR", LAB_AGS, LAB_AGE),
                            levels = c(LAB_AGE, LAB_AGS))) %>%
  count(lineage, arm_label, name = "n_sets") %>%
  right_join(tidyr::expand_grid(lineage = lin_n$lineage,
                                arm_label = factor(c(LAB_AGE, LAB_AGS),
                                                   levels = c(LAB_AGE, LAB_AGS))),
             by = c("lineage", "arm_label")) %>%
  mutate(n_sets = ifelse(is.na(n_sets), 0L, n_sets)) %>%
  left_join(lin_n, by = "lineage")

for (i in seq_len(nrow(lin_sig))) {
  message(sprintf("panel B: %-24s %-16s %2d enriched sets over %d cell types",
                  lin_sig$lineage[i], lin_sig$arm_label[i],
                  lin_sig$n_sets[i], lin_sig$n_ct[i]))
}
message(sprintf(
  "FOR THE LEGEND (panel B): counts are over the %d cell types tested in BOTH arms, in %d tissues.",
  length(paired_cts), n_distinct(sub(" / .*", "", paired_cts))))

lin_sig$lineage_lab <- sprintf("%s (%d)", lin_sig$lineage, lin_sig$n_ct)
ord <- lin_sig %>% group_by(lineage_lab) %>%
  summarise(tot = sum(n_sets), .groups = "drop") %>% arrange(tot)
lin_sig$lineage_lab <- factor(lin_sig$lineage_lab, levels = ord$lineage_lab)

p_b <- ggplot(lin_sig, aes(x = n_sets, y = lineage_lab, fill = arm_label)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.68) +
  scale_fill_manual(values = setNames(c("#4575b4", "#d73027"),
                                      c(LAB_AGE, LAB_AGS)), name = NULL) +
  labs(x = "Enriched gene sets", y = NULL) +
  theme_mouseonaut() +
  theme(axis.text        = element_text(size = PT),
        axis.title       = element_text(size = PT + 1),
        legend.position  = "bottom",
        legend.text      = element_text(size = PT),
        legend.key.size  = unit(2.5, "mm"),
        legend.box.spacing = unit(1, "mm"),
        panel.grid.major.x = element_line(colour = "grey93", linewidth = 0.2))

save_plot(snakemake@output$concordance, p_b, width = 9, height = 6.5, unit = "cm")

CORE_GENES   <- snakemake@params$core_genes
PM_CELLTYPES <- snakemake@params$per_mouse_celltypes
if (is.null(CORE_GENES) || length(CORE_GENES) == 0)
  stop("params$core_genes is empty: set PerMouse.always_export_genes in analysis.config.yaml.")

pm <- read.csv(snakemake@input$per_mouse)
pm <- pm[pm$gene %in% CORE_GENES & pm$celltype %in% PM_CELLTYPES, , drop = FALSE]

found   <- intersect(CORE_GENES, unique(pm$gene))
missing <- setdiff(CORE_GENES, found)
message(sprintf("FOR THE LEGEND: panel draws %d of the %d core genes (%s).",
                length(found), length(CORE_GENES), paste(found, collapse = ", ")))
if (length(missing) > 0) {
  message(sprintf("NOT DETECTED, do not name in the caption: %s.",
                  paste(missing, collapse = ", ")))
}
if (nrow(pm) == 0) {
  stop("No per-mouse rows for ", paste(CORE_GENES, collapse = "/"), " in ",
       paste(PM_CELLTYPES, collapse = "/"))
}
pm$arm <- factor(ifelse(pm$group == "LAR", "Flight", "Ground"),
                 levels = c("Ground", "Flight"))
pm$age_lab <- factor(ifelse(as.character(pm$covariate) == "4", "3 M", "8 M"),
                     levels = c("3 M", "8 M"))
pm$gene <- factor(pm$gene, levels = found)

n_per_cell <- pm %>% count(gene, celltype, arm, age_lab)
message(sprintf("panel: per-mouse inflammation -- %d rows, %d-%d animals per group",
                nrow(pm), min(n_per_cell$n), max(n_per_cell$n)))

pm_mean <- pm %>%
  group_by(gene, celltype, arm, age_lab) %>%
  summarise(logcpm = mean(logcpm), .groups = "drop")

dodge <- position_dodge(width = 0.3)

p_pm <- ggplot(pm, aes(x = age_lab, y = logcpm, colour = arm, group = arm)) +
  geom_line(data = pm_mean, linewidth = 0.4, position = dodge) +
  geom_point(size = 0.7, position = dodge) +
  facet_grid(gene ~ celltype, scales = "free_y") +
  scale_colour_manual(values = c(Ground = "#4575b4", Flight = "#d73027"),
                      name = NULL) +
  scale_y_continuous(
    breaks = function(lims) {
      b <- scales::breaks_pretty(n = 2)(lims)
      b[b >= lims[1] & b <= lims[2]]
    },
    expand = expansion(mult = 0.12)) +
  labs(x = NULL, y = expression(log[2]*"CPM per mouse")) +
  theme_mouseonaut() +
  theme(
        strip.text.x     = element_text(size = PT,
                                        margin = margin(1, 1, 1, 1)),
        strip.text.y     = element_text(size = PT, face = "italic", angle = 0,
                                        margin = margin(1, 1, 1, 1)),
        axis.text        = element_text(size = PT),
        axis.title       = element_text(size = PT + 1),
        legend.position  = "bottom",
        legend.margin    = margin(0, 0, 0, 0),
        legend.text      = element_text(size = PT),
        legend.key.size  = unit(0.3, "cm"),
        legend.box.spacing = unit(1, "mm"),
        panel.border     = element_rect(colour = "grey80", fill = NA,
                                        linewidth = 0.2),
        panel.spacing.x  = unit(0.12, "cm"),
        panel.spacing.y  = unit(0.05, "cm"))

save_plot(snakemake@output$per_mouse_genes, p_pm, width = 9, height = 6.5, unit = "cm")

inter <- read.csv(snakemake@input$interaction)
pv <- inter[["p_val__interaction"]]
pv <- pv[!is.na(pv)]
if (length(pv) == 0) stop("Interaction table has no usable p-values.")
q_all <- p.adjust(pv, method = "BH")
message(sprintf(
  "FOR THE TEXT: BH across all %s interaction tests gives %d results at q < 0.05 and %d at q < 0.10; the minimum q is %.3f.",
  format(length(pv), big.mark = ","), sum(q_all < 0.05), sum(q_all < 0.10), min(q_all)))

message("Figure 4: two panels written.")
