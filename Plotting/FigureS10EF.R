library(ggplot2)
library(dplyr)
library(tidyr)
library(stringr)
library(cowplot)
source("Unknown_Rscripts/Plots_theme.R")

TOP_N <- 4

tissue_colors <- read.csv("data/colors.csv")
tissue_col_v  <- setNames(tissue_colors$Color, tissue_colors$ID)

celltype_colors <- c(
  "Immune Cell"            = "#7a0177",
  "Endothelial cell"       = "#fa9fb5",
  "Epithelial cell"        = "#3690c0",
  "Stem/Progenitor cell"   = "#d0d1e6",
  "Glia cell"              = "#dd3497",
  "Connective tissue cell" = "#a6bddb",
  "Others"                 = "grey70"
)

# ── Panel E: Immune cell cluster-specific ORA, stacked by tissue ──────────────
ora_ccl_lar <- tryCatch(read.csv("Analysis/ORA_cellCluster_up_Age.csv"),   error = function(e) data.frame())
ora_ccl_rev <- tryCatch(read.csv("Analysis/ORA_cellCluster_down_Age.csv"), error = function(e) data.frame())
genes_ccl   <- tryCatch(read.csv("Analysis/Cellcluster_Specific_Age.csv"), error = function(e) data.frame())

if ((nrow(ora_ccl_lar) > 0 || nrow(ora_ccl_rev) > 0) && nrow(genes_ccl) > 0) {
  gene_tissue_ccl <- genes_ccl %>%
    filter(!is.na(celltype_overview2)) %>%
    select(gene, Tissue, celltype_overview2) %>%
    distinct(gene, celltype_overview2, .keep_all = TRUE)

  prep_ccl <- function(ora, dir_label) {
    if (nrow(ora) == 0) return(data.frame())
    ora %>%
      filter(group == "Immune Cell") %>%
      slice_head(n = TOP_N * 2) %>%
      mutate(direction  = dir_label,
             term_short = str_to_title(Description),
             gene_list  = str_split(geneID, "/")) %>%
      unnest(gene_list) %>%
      rename(gene = gene_list) %>%
      left_join(gene_tissue_ccl %>% select(gene, Tissue) %>% distinct(), by = "gene") %>%
      filter(!is.na(Tissue)) %>%
      count(term_short, direction, Tissue, name = "n") %>%
      mutate(direction = factor(direction, levels = c("LAR-specific", "Reversed direction")))
  }

  df_e <- bind_rows(prep_ccl(ora_ccl_lar, "LAR-specific"),
                    prep_ccl(ora_ccl_rev, "Reversed direction"))

  term_order_e <- df_e %>%
    group_by(term_short) %>%
    summarise(tot = sum(n), .groups = "drop") %>%
    arrange(tot) %>%
    pull(term_short)
  df_e$term_short <- factor(df_e$term_short, levels = term_order_e)

  dir_present <- unique(as.character(df_e$direction))
  if (length(dir_present) > 1) {
    p_e <- ggplot(df_e, aes(x = n, y = term_short, fill = Tissue)) +
      geom_bar(stat = "identity", width = 0.7) +
      facet_grid(. ~ direction, scales = "free_x") +
      scale_fill_manual(values = tissue_col_v, na.value = "grey70", name = "Tissue")
  } else {
    p_e <- ggplot(df_e, aes(x = n, y = term_short, fill = Tissue)) +
      geom_bar(stat = "identity", width = 0.7) +
      scale_fill_manual(values = tissue_col_v, na.value = "grey70", name = "Tissue")
  }
  p_e <- p_e +
    scale_x_continuous(breaks = function(x) unique(floor(pretty(x)))) +
    theme_mouseonaut() +
    theme(strip.text       = element_text(size = 7, face = "bold"),
          strip.background = element_rect(fill = "grey92", color = NA),
          axis.text.y      = element_text(size = 6, lineheight = 0.85),
          axis.text.x      = element_text(size = 6),
          axis.title       = element_text(size = 7),
          legend.text      = element_text(size = 6),
          legend.title     = element_text(size = 7),
          legend.key.size  = unit(2.5, "mm"),
          legend.position      = "bottom",
          legend.justification = "left",
          legend.direction     = "horizontal") +
    guides(fill = guide_legend(ncol = 3, title.position = "top")) +
    xlab("No. genes") + ylab("")
} else {
  p_e <- ggplot() + theme_void() +
    annotate("text", x = 0.5, y = 0.5, label = "No Immune Cell cluster ORA data")
}

# ── Panel F: Tissue-specific ORA barplot with gene direction labels ────────────
ora_tis   <- tryCatch(read.csv("Analysis/ORA_tissue_Age.csv"),      error = function(e) data.frame())
genes_tis <- tryCatch(read.csv("Analysis/Tissue_Specific_Age.csv"), error = function(e) data.frame())

if (nrow(ora_tis) > 0 && nrow(genes_tis) > 0) {
  ora_sig <- ora_tis[!is.na(ora_tis$p.adjust) & ora_tis$p.adjust < 0.05, ]

  # Top tissues: most pathways with >=2 driving genes
  multi_gene <- ora_sig[sapply(strsplit(ora_sig$geneID, "/"), length) >= 2, ]
  pw_per_tis <- sort(table(multi_gene$tissue), decreasing = TRUE)
  top_tis    <- head(names(pw_per_tis)[pw_per_tis >= 1], 4)

  # Top 2 pathways per tissue (by p.adjust), limited to multi-gene hits
  ora_top <- do.call(rbind, lapply(top_tis, function(t) {
    sub <- multi_gene[multi_gene$tissue == t, ]
    sub[order(sub$p.adjust), ][seq_len(min(2, nrow(sub))), ]
  }))

  # Gene direction lookup from Tissue_Specific_Age
  gene_dir <- unique(genes_tis[, c("gene", "Tissue", "category.y")])

  gene_label <- function(gene_str, tis) {
    genes <- unlist(strsplit(gene_str, "/"))
    labels <- sapply(genes, function(g) {
      rows <- gene_dir[gene_dir$gene == g & gene_dir$Tissue == tis, ]
      arrow <- if (nrow(rows) == 0) "" else
               if (grepl("upregulated",   rows$category.y[1])) "+" else
               if (grepl("downregulated", rows$category.y[1])) "-" else ""
      paste0(g, arrow)
    })
    paste(labels, collapse = "  ")
  }

  ora_top$gene_label  <- mapply(gene_label, ora_top$geneID, ora_top$tissue)
  ora_top$log_padj    <- -log10(ora_top$p.adjust)
  ora_top$term_short  <- str_wrap(str_to_title(ora_top$Description), 36)
  ora_top$tis_label   <- str_replace_all(ora_top$tissue, "_", " ")

  # Order: within each tissue, ascending log_padj so most significant is at top
  ora_top <- ora_top[order(match(ora_top$tissue, top_tis), ora_top$log_padj), ]
  ora_top$term_uid <- factor(paste(ora_top$tissue, ora_top$term_short),
                             levels = unique(paste(ora_top$tissue, ora_top$term_short)))

  p_f <- ggplot(ora_top, aes(x = log_padj, y = term_uid, fill = tissue)) +
    geom_bar(stat = "identity", width = 0.65) +
    geom_text(aes(x = log_padj * 0.5, label = gene_label),
              hjust = 0.5, size = 1.8, color = "white", fontface = "italic") +
    geom_vline(xintercept = -log10(0.05), linetype = "dashed",
               color = "grey50", linewidth = 0.3) +
    scale_fill_manual(values = tissue_col_v, na.value = "grey70") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
    scale_y_discrete(labels = setNames(ora_top$term_short, as.character(ora_top$term_uid))) +
    facet_grid(tis_label ~ ., scales = "free_y", space = "free_y") +
    theme_mouseonaut() +
    theme(strip.text       = element_text(size = 6, face = "bold"),
          strip.background = element_rect(fill = "grey92", color = NA),
          strip.text.y     = element_text(size = 6, angle = 0, hjust = 0),
          axis.text.y      = element_text(size = 6, lineheight = 0.9),
          axis.text.x      = element_text(size = 6),
          axis.title.x     = element_text(size = 7),
          plot.margin      = margin(1, 2, 1, 1, "mm"),
          panel.spacing    = unit(0.5, "mm"),
          legend.position  = "none") +
    xlab("-log10(adj. p)") + ylab("")
} else {
  p_f <- ggplot() + theme_void() +
    annotate("text", x = 0.5, y = 0.5, label = "No tissue ORA data")
}

# ── Save ──────────────────────────────────────────────────────────────────────
save_plot(snakemake@output[[1]], p_e, width = 8,  height = 8,  units = "cm")
save_plot(snakemake@output[[2]], p_f, width = 12, height = 4,  units = "cm")
