library(ggplot2)
library(dplyr)
library(tidyr)
library(stringr)
library(cowplot)
source("Unknown_Rscripts/Plots_theme.R")

TOP_N      <- 4
TOP_GROUPS <- c("Endothelial cell", "Glia cell", "Immune Cell")

# ── tissue colors (for panel E: stacked by tissue) ───────────────────────────
tissue_colors <- read.csv("data/colors.csv")
tissue_col_v  <- setNames(tissue_colors$Color, tissue_colors$ID)

# ── cell-cluster overview colors (for panel E group strips) ──────────────────
group_colors <- c(
  "Endothelial cell"   = "#fa9fb5",
  "Glia cell"          = "#dd3497",
  "Immune Cell"        = "#7a0177",
  "Stem/Progenitor cell" = "#d0d1e6"
)

# ──────────────────────────────────────────────────────────────────────────────
# Panel E: Cell cluster-specific ORA, stacked by tissue
# ──────────────────────────────────────────────────────────────────────────────
ora_ccl_up   <- read.csv("Analysis/ORA_cellCluster_up_Space.csv")
ora_ccl_down <- read.csv("Analysis/ORA_cellCluster_down_Space.csv")
genes_ccl    <- read.csv("Analysis/Cellcluster_Specific_Space.csv")

gene_tissue <- genes_ccl %>%
  select(gene, Tissue, celltype_overview2) %>%
  distinct(gene, celltype_overview2, .keep_all = TRUE)

prep_ccl <- function(ora, dir_label) {
  ora %>%
    filter(tissue %in% TOP_GROUPS) %>%
    group_by(tissue) %>%
    slice_head(n = TOP_N) %>%
    ungroup() %>%
    mutate(direction  = dir_label,
           term_short = str_wrap(str_to_title(Description), width = 60),
           gene_list  = str_split(geneID, "/")) %>%
    unnest(gene_list) %>%
    rename(gene = gene_list) %>%
    left_join(gene_tissue %>% select(gene, Tissue) %>% distinct(), by = "gene") %>%
    filter(!is.na(Tissue)) %>%
    count(tissue, term_short, direction, Tissue, name = "n") %>%
    mutate(tissue    = factor(tissue,    levels = TOP_GROUPS),
           direction = factor(direction, levels = c("UP", "DOWN")))
}

df_e <- bind_rows(prep_ccl(ora_ccl_up, "UP"),
                  prep_ccl(ora_ccl_down, "DOWN"))

# order terms within each facet
term_order_e <- df_e %>%
  group_by(tissue, direction, term_short) %>%
  summarise(tot = sum(n), .groups = "drop") %>%
  arrange(tissue, direction, tot) %>%
  pull(term_short) %>% unique()
df_e$term_short <- factor(df_e$term_short, levels = term_order_e)

p_e <- ggplot(df_e, aes(x = n, y = term_short, fill = Tissue)) +
  geom_bar(stat = "identity", width = 0.7) +
  facet_grid(tissue ~ direction, scales = "free_y", space = "free_y") +
  scale_fill_manual(values = tissue_col_v, na.value = "grey70", name = "Tissue") +
  theme_mouseonaut() +
  theme(strip.text      = element_text(size = 7, face = "bold"),
        strip.background = element_rect(fill = "grey92", color = NA),
        axis.text.y     = element_text(size = 6, lineheight = 0.85),
        axis.text.x     = element_text(size = 6),
        axis.title      = element_text(size = 7),
        legend.text      = element_text(size = 6),
        legend.title     = element_text(size = 7),
        legend.key.size  = unit(2.5, "mm"),
        legend.position      = "bottom",
        legend.justification = "left",
        legend.box.just      = "left",
        legend.direction     = "horizontal") +
  guides(fill = guide_legend(ncol = 3, title.position = "top")) +
  scale_x_continuous(breaks = function(x) unique(floor(pretty(x)))) +
  xlab("No. genes") + ylab("")

# ──────────────────────────────────────────────────────────────────────────────
# Panel F: Tissue-specific ORA, stacked by broad cell type
# ──────────────────────────────────────────────────────────────────────────────
ora_tis_up   <- read.csv("Analysis/ORA_tissue_up_Space.csv")
ora_tis_down <- read.csv("Analysis/ORA_tissue_down_Space.csv")
genes_tis    <- read.csv("Analysis/Tissue_Specific_Space.csv")

# top tissues by gene count
top_tissues <- genes_tis %>%
  count(Tissue, sort = TRUE) %>%
  slice_head(n = 3) %>%
  pull(Tissue)

gene_celltype <- genes_tis %>%
  select(gene, Tissue, celltype_overview2) %>%
  distinct(gene, Tissue, .keep_all = TRUE)

prep_tis <- function(ora, dir_label) {
  ora %>%
    filter(tissue %in% top_tissues) %>%
    group_by(tissue) %>%
    slice_head(n = TOP_N) %>%
    ungroup() %>%
    mutate(direction  = dir_label,
           term_short = str_to_title(Description),
           gene_list  = str_split(geneID, "/")) %>%
    unnest(gene_list) %>%
    rename(gene = gene_list) %>%
    left_join(gene_celltype %>% select(gene, Tissue, celltype_overview2) %>% distinct(),
              by = c("gene", "tissue" = "Tissue")) %>%
    filter(!is.na(celltype_overview2)) %>%
    count(tissue, term_short, direction, celltype_overview2, name = "n") %>%
    mutate(tissue    = factor(tissue,    levels = top_tissues),
           direction = factor(direction, levels = c("UP", "DOWN")))
}

df_f_up   <- prep_tis(ora_tis_up,   "UP")
df_f_down <- prep_tis(ora_tis_down, "DOWN")
df_f      <- bind_rows(df_f_up, df_f_down)

celltype_colors <- c(
  "Immune Cell"          = "#7a0177",
  "Endothelial cell"     = "#fa9fb5",
  "Epithelial cell"      = "#3690c0",
  "Stem/Progenitor cell" = "#d0d1e6",
  "Glia cell"            = "#dd3497",
  "Connective tissue cell" = "#a6bddb",
  "Others"               = "grey70"
)
df_f <- df_f %>%
  mutate(ct_group = ifelse(celltype_overview2 %in% names(celltype_colors),
                           celltype_overview2, "Others"))

term_order_f <- df_f %>%
  group_by(tissue, direction, term_short) %>%
  summarise(tot = sum(n), .groups = "drop") %>%
  arrange(tissue, direction, tot) %>%
  pull(term_short) %>% unique()
df_f$term_short <- factor(df_f$term_short, levels = term_order_f)

p_f <- ggplot(df_f, aes(x = n, y = term_short, fill = ct_group)) +
  geom_bar(stat = "identity", width = 0.7) +
  facet_grid(tissue ~ direction, scales = "free_y", space = "free_y") +
  scale_fill_manual(values = celltype_colors, name = "Cell type") +
  theme_mouseonaut() +
  theme(strip.text       = element_text(size = 7, face = "bold"),
        strip.background = element_rect(fill = "grey92", color = NA),
        axis.text.y      = element_text(size = 6),
        axis.text.x      = element_text(size = 6),
        axis.title       = element_text(size = 7),
        legend.text      = element_text(size = 6),
        legend.title     = element_text(size = 7),
        legend.key.size  = unit(2.5, "mm"),
        legend.position      = "bottom",
        legend.justification = "left",
        legend.box.just      = "left",
        legend.direction     = "horizontal") +
  guides(fill = guide_legend(ncol = 3, title.position = "top")) +
  scale_x_continuous(breaks = function(x) unique(floor(pretty(x)))) +
  xlab("No. genes") + ylab("")

# ── Save ──────────────────────────────────────────────────────────────────────
save_plot(snakemake@output[[1]], p_e, width = 10, height = 10, unit = "cm")
save_plot(snakemake@output[[2]], p_f, width = 8,  height = 10, unit = "cm")
