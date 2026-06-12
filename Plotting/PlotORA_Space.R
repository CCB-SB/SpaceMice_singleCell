library(ggplot2)
library(stringr)
library(cowplot)
source("Unknown_Rscripts/Plots_theme.R")

# ── Helpers ───────────────────────────────────────────────────────────────────

read_ora <- function(path) {
  d <- tryCatch(read.csv(path, stringsAsFactors = FALSE), error = function(e) data.frame())
  if (nrow(d) == 0 || !"tissue" %in% names(d)) return(NULL)
  d <- d[!is.na(d$p.adjust) & d$p.adjust < 0.05, ]
  if (nrow(d) == 0) return(NULL)
  d
}

barplot_group <- function(data, group_name, n_top = 10) {
  sub <- data[data$tissue == group_name, ]
  if (nrow(sub) == 0) return(NULL)
  sub <- sub[order(sub$p.adjust), ][seq_len(min(n_top, nrow(sub))), ]
  sub$log_padj <- -log10(sub$p.adjust)
  sub$Description <- factor(str_wrap(sub$Description, 45),
                             levels = rev(str_wrap(sub$Description, 45)))
  ggplot(sub, aes(x = log_padj, y = Description)) +
    geom_bar(stat = "identity", fill = "#a6bddb", width = 0.7) +
    geom_vline(xintercept = -log10(0.05), linetype = "dashed",
               color = "gray50", linewidth = 0.3) +
    theme_mouseonaut() +
    xlab("-log10(adj. p-value)") + ylab("") +
    ggtitle(str_replace_all(group_name, "_", " "))
}

overview_bubble <- function(data, n_pw = 20, title = "") {
  if (is.null(data) || nrow(data) == 0) return(NULL)
  top_per <- do.call(rbind, lapply(unique(data$tissue), function(g) {
    sub <- data[data$tissue == g, ]
    sub[order(sub$p.adjust), ][seq_len(min(5, nrow(sub))), ]
  }))
  keep <- names(sort(table(top_per$Description), decreasing = TRUE))[seq_len(min(n_pw, length(unique(top_per$Description))))]
  d <- data[data$Description %in% keep, ]
  d$log_padj    <- -log10(d$p.adjust)
  d$Description <- str_wrap(d$Description, 50)
  d$tissue      <- str_replace_all(d$tissue, "_", " ")
  ggplot(d, aes(x = tissue, y = Description, size = log_padj, color = log_padj)) +
    geom_point() +
    scale_color_gradient(low = "#d0d1e6", high = "#023858", name = "-log10\n(p.adj)") +
    scale_size_continuous(name = "-log10\n(p.adj)", range = c(0.5, 4)) +
    theme_mouseonaut() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "right") +
    xlab("") + ylab("") + ggtitle(title) +
    guides(color = guide_colorbar(), size = "none")
}

directional_plot <- function(ora_up, ora_down, title = "") {
  get_top <- function(dat, dir, n = 2) {
    if (is.null(dat)) return(NULL)
    do.call(rbind, lapply(unique(dat$tissue), function(g) {
      sub <- dat[dat$tissue == g, ]
      sub <- sub[order(sub$p.adjust), ][seq_len(min(n, nrow(sub))), ]
      if (nrow(sub) == 0) return(NULL)
      sub$direction <- dir
      sub
    }))
  }
  d <- rbind(get_top(ora_up, "Upregulated"), get_top(ora_down, "Downregulated"))
  if (is.null(d) || nrow(d) == 0) return(NULL)

  d$log_padj    <- -log10(d$p.adjust)
  d$group_label <- str_replace_all(d$tissue, "_", " ")
  d$pw_label    <- str_trunc(d$Description, 45)
  d$direction   <- factor(d$direction, levels = c("Upregulated", "Downregulated"))
  # triangle up = 24, triangle down = 25
  d$shape_code  <- ifelse(d$direction == "Upregulated", 24, 25)

  ggplot(d, aes(x = group_label, y = pw_label,
                size = log_padj, fill = direction, shape = direction)) +
    geom_point(stroke = 0.3, color = "white") +
    scale_shape_manual(values = c("Upregulated" = 24, "Downregulated" = 25),
                       labels = c("Upregulated" = "↑ in upregulated DEGs",
                                  "Downregulated" = "↓ in downregulated DEGs"),
                       name = "Enriched in") +
    scale_fill_manual(values = c("Upregulated" = "#d73027", "Downregulated" = "#4575b4"),
                      labels = c("Upregulated" = "↑ in upregulated DEGs",
                                 "Downregulated" = "↓ in downregulated DEGs"),
                      name = "Enriched in") +
    scale_size_continuous(name = "-log10(p.adj)", range = c(1, 5)) +
    theme_mouseonaut() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "right") +
    xlab("") + ylab("") + ggtitle(title)
}

# ── Read data ─────────────────────────────────────────────────────────────────

out_dir    <- snakemake@output[[1]]
deg_method <- if (!is.null(snakemake@params$deg_method)) snakemake@params$deg_method else "wilcox"
database   <- if (!is.null(snakemake@params$database))   snakemake@params$database   else "GO_BP"
sort_by    <- if (!is.null(snakemake@params$sort_by))    snakemake@params$sort_by    else "padj"

base_dir <- file.path(out_dir, deg_method, database, sort_by)

ora_tissue_all  <- read_ora("Analysis/ORA_tissue_Space.csv")
ora_tissue_up   <- read_ora("Analysis/ORA_tissue_up_Space.csv")
ora_tissue_down <- read_ora("Analysis/ORA_tissue_down_Space.csv")
ora_clust_all   <- read_ora("Analysis/ORA_cellCluster_Space.csv")
ora_clust_up    <- read_ora("Analysis/ORA_cellCluster_up_Space.csv")
ora_clust_down  <- read_ora("Analysis/ORA_cellCluster_down_Space.csv")

# ── Individual barplots per direction ─────────────────────────────────────────

make_individual_barplots <- function(ora_tissue, ora_clust, direction) {
  dir_tissue <- file.path(base_dir, direction, "Individual_Tissue")
  dir_clust  <- file.path(base_dir, direction, "Individual_CellCluster")
  dir.create(dir_tissue, recursive = TRUE, showWarnings = FALSE)
  dir.create(dir_clust,  recursive = TRUE, showWarnings = FALSE)

  if (!is.null(ora_tissue)) {
    for (g in unique(ora_tissue$tissue)) {
      p <- barplot_group(ora_tissue, g)
      if (!is.null(p))
        save_plot(file.path(dir_tissue, paste0(g, ".pdf")),
                  p, width = 12, height = 8, unit = "cm")
    }
  }
  if (!is.null(ora_clust)) {
    for (g in unique(ora_clust$tissue)) {
      p <- barplot_group(ora_clust, g)
      safe_name <- gsub("[/ ]", "_", g)
      if (!is.null(p))
        save_plot(file.path(dir_clust, paste0(safe_name, ".pdf")),
                  p, width = 12, height = 8, unit = "cm")
    }
  }
}

make_individual_barplots(ora_tissue_all,  ora_clust_all,  "all")
make_individual_barplots(ora_tissue_up,   ora_clust_up,   "up")
make_individual_barplots(ora_tissue_down, ora_clust_down, "down")

# ── Overview bubble plots (all DEGs) ─────────────────────────────────────────

dir.create(file.path(base_dir, "all"), recursive = TRUE, showWarnings = FALSE)

p_ov_tissue <- overview_bubble(ora_tissue_all, n_pw = 20, title = "Tissue-specific DEGs — pathway overview")
if (!is.null(p_ov_tissue))
  save_plot(file.path(base_dir, "all", "Overview_Tissue.pdf"),
            p_ov_tissue, width = 24, height = 18, unit = "cm")

p_ov_clust <- overview_bubble(ora_clust_all, n_pw = 20, title = "Cell-cluster-specific DEGs — pathway overview")
if (!is.null(p_ov_clust))
  save_plot(file.path(base_dir, "all", "Overview_CellCluster.pdf"),
            p_ov_clust, width = 20, height = 18, unit = "cm")

# ── Directional plots (▲ up / ▼ down) ────────────────────────────────────────

p_dir_tissue <- directional_plot(ora_tissue_up, ora_tissue_down,
                                  title = "Top 2 pathways per tissue — direction of DEGs")
if (!is.null(p_dir_tissue))
  save_plot(file.path(base_dir, "all", "Directional_Tissue.pdf"),
            p_dir_tissue, width = 24, height = 16, unit = "cm")

p_dir_clust <- directional_plot(ora_clust_up, ora_clust_down,
                                 title = "Top 2 pathways per cell cluster — direction of DEGs")
if (!is.null(p_dir_clust))
  save_plot(file.path(base_dir, "all", "Directional_CellCluster.pdf"),
            p_dir_clust, width = 20, height = 14, unit = "cm")
