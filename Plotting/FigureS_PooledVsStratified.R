library(ggplot2)
library(dplyr)
library(cowplot)
library(stringr)
library(ggrepel)

source("Scripts/Functions/Plots_theme.R")
source("Scripts/Functions/correlation.R")

Tissues         <- snakemake@params$tissues
deg_method      <- snakemake@params$deg_method
celltype_column <- snakemake@params$celltype_column

FC_THRESH  <- 0.5
P_THRESH   <- 0.05
MIN_PAIRS  <- 200

DEG_KEEP <- c(gene = "character", contrast = "character", celltype = "character",
              avg_log2FC = "numeric", p_val_adj = "numeric",
              subset_group = "character")
LFC_KEEP <- c(gene = "character", celltype = "character", avg_log2FC = "numeric",
              contrast = "character", subset_group = "character")

classes_for <- function(path, keep) {
  hdr <- names(read.csv(path, nrows = 1))
  cls <- rep("NULL", length(hdr))
  idx <- match(names(keep), hdr)
  if (anyNA(idx)) {
    stop("Columns missing from ", path, ": ",
         paste(names(keep)[is.na(idx)], collapse = ", "))
  }
  cls[idx] <- unname(keep)
  cls
}

read_stacked <- function(path_for, keep) {
  out <- NULL
  for (tissue in Tissues) {
    f <- path_for(tissue)
    if (!file.exists(f)) next
    d <- read.csv(f, colClasses = classes_for(f, keep))
    if (nrow(d) < 1) next
    d$Tissue <- tissue
    out <- if (is.null(out)) d else rbind(out, d)
  }
  out
}

degs <- read_stacked(function(t)
  sprintf("Results/%s/DEGs/de_%s_for_%s.csv", t, deg_method, celltype_column),
  DEG_KEEP)
lfc <- read_stacked(function(t)
  sprintf("Results/%s/DEGs/pseudobulk_logfc_for_%s.csv", t, celltype_column),
  LFC_KEEP)

if (is.null(degs)) stop("No unfiltered DEG tables found")
if (is.null(lfc))  stop("No pseudobulk logFC tables found")

degs <- degs[degs$contrast == "HCvsLAR", ]
lfc  <- lfc[lfc$contrast == "HCvsLAR", ]

norm_subset <- function(x) ifelse(is.na(x) | x == "", "POOLED", x)
degs$arm <- norm_subset(degs$subset_group)
lfc$arm  <- norm_subset(lfc$subset_group)

ARM_LABS <- c(POOLED = "Pooled\n(age-blocked)", `4` = "SPY\n(3 M)", `9` = "SPO\n(8 M)")
ARM_COLS <- c(POOLED = "#4575b4", `4` = "#fc8d59", `9` = "#d73027")

degs$id <- paste(degs$gene, degs$celltype, degs$Tissue, sep = "|")
degs$sig <- abs(degs$avg_log2FC) > FC_THRESH & degs$p_val_adj < P_THRESH

tested <- degs %>%
  filter(arm %in% names(ARM_LABS)) %>%
  group_by(arm) %>%
  summarise(n_celltypes = n_distinct(paste(celltype, Tissue)),
            n_tissues   = n_distinct(Tissue), .groups = "drop") %>%
  mutate(arm = factor(arm, levels = names(ARM_LABS)))

pA <- ggplot(tested, aes(x = arm, y = n_celltypes, fill = arm)) +
  geom_col(width = 0.65) +
  geom_text(aes(label = n_celltypes), vjust = -0.4, size = 6 / .pt) +
  scale_fill_manual(values = ARM_COLS, guide = "none") +
  scale_x_discrete(labels = ARM_LABS) +
  expand_limits(y = max(tested$n_celltypes) * 1.12) +
  xlab("") + ylab("Cell types with a fitted model") +
  theme_mouseonaut()

lfc$key <- paste(lfc$gene, lfc$celltype, lfc$Tissue, sep = "|")
spy <- lfc[lfc$arm == "4", c("key", "Tissue", "avg_log2FC")]
spo <- lfc[lfc$arm == "9", c("key", "avg_log2FC")]
names(spy)[3] <- "lfc_spy"; names(spo)[2] <- "lfc_spo"
paired <- merge(spy, spo, by = "key")
paired <- paired[is.finite(paired$lfc_spy) & is.finite(paired$lfc_spo), ]

concordance_curve <- function(x, y, label) {
  brk <- c(0, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, Inf)
  bin <- cut(abs(x), breaks = brk, right = FALSE)
  ok  <- !is.na(bin)
  data.frame(bin = bin[ok], same = sign(x[ok]) == sign(y[ok])) %>%
    group_by(bin) %>%
    summarise(pct = mean(same) * 100, n = n(), .groups = "drop") %>%
    mutate(direction = label)
}

if (nrow(paired) > 2) {
  r_all    <- cor_value(paired$lfc_spy, paired$lfc_spo)
  same_dir <- mean(sign(paired$lfc_spy) == sign(paired$lfc_spo)) * 100

  conc <- rbind(
    concordance_curve(paired$lfc_spy, paired$lfc_spo, "SPY effect, agreement in SPO"),
    concordance_curve(paired$lfc_spo, paired$lfc_spy, "SPO effect, agreement in SPY"))
  conc <- conc[conc$n >= 50, ]
  conc$facet <- "Binned by |log2FC|"

  pb_arm <- function(a) {
    d <- degs[degs$arm == a, c("id", "avg_log2FC", "p_val_adj")]
    names(d)[2:3] <- c(paste0("lfc_", a), paste0("padj_", a))
    d
  }
  pq <- merge(pb_arm("4"), pb_arm("9"), by = "id")
  pq <- pq[is.finite(pq$lfc_4) & is.finite(pq$lfc_9) &
           is.finite(pq$padj_4) & is.finite(pq$padj_9), ]

  p_curve <- function(padj, x, y, label) {
    brk <- c(0, 1e-10, 1e-5, 1e-3, 0.01, 0.05, 0.2, 1.0000001)
    labs <- c("<1e-10", "1e-10-1e-5", "1e-5-1e-3", "1e-3-0.01",
              "0.01-0.05", "0.05-0.2", ">0.2")
    bin <- cut(padj, breaks = brk, labels = labs, right = FALSE)
    ok <- !is.na(bin)
    data.frame(bin = bin[ok], same = sign(x[ok]) == sign(y[ok])) %>%
      group_by(bin) %>%
      summarise(pct = mean(same) * 100, n = n(), .groups = "drop") %>%
      mutate(direction = label)
  }

  if (nrow(pq) > 50) {
    conc_p <- rbind(
      p_curve(pq$padj_4, pq$lfc_4, pq$lfc_9, "SPY effect, agreement in SPO"),
      p_curve(pq$padj_9, pq$lfc_9, pq$lfc_4, "SPO effect, agreement in SPY"))
    conc_p <- conc_p[conc_p$n >= 50, ]
    conc_p$facet <- "Binned by adj. p in reference stratum"
    conc <- rbind(conc, conc_p)
  }
  conc$facet <- factor(conc$facet,
    levels = c("Binned by |log2FC|", "Binned by adj. p in reference stratum"))
}

pooled_sig <- degs[degs$arm == "POOLED" & degs$sig, c("id", "avg_log2FC")]
names(pooled_sig)[2] <- "lfc_pooled"

classify_for <- function(arm_code, arm_label) {
  sub <- degs[degs$arm == arm_code, c("id", "sig")]
  m <- merge(pooled_sig, sub, by = "id", all.x = TRUE)
  m$status <- ifelse(is.na(m$sig), "Not tested in stratum",
              ifelse(m$sig, "Significant in both", "Tested, not significant"))
  m$stratum <- arm_label
  m
}

cls <- rbind(classify_for("4", "SPY (3 M)"), classify_for("9", "SPO (8 M)"))
cls$status <- factor(cls$status,
  levels = c("Significant in both", "Tested, not significant", "Not tested in stratum"))

STATUS_COLS <- c("Significant in both"     = "#1a9850",
                 "Tested, not significant" = "#fdae61",
                 "Not tested in stratum"   = "#999999")

cls_n <- cls %>% group_by(stratum, status) %>% summarise(n = n(), .groups = "drop")
cls_lab <- cls_n %>% group_by(stratum) %>%
  summarise(label = paste(sprintf("%s: %s", status, format(n, big.mark = ",")),
                          collapse = "\n"), .groups = "drop")

per_tissue <- paired %>%
  group_by(Tissue) %>%
  summarise(n = n(),
            r = if (n() >= 3) cor_value(lfc_spy, lfc_spo) else NA_real_,
            .groups = "drop") %>%
  filter(n >= MIN_PAIRS, !is.na(r)) %>%
  arrange(r) %>%
  mutate(Tissue_lab = factor(str_replace_all(Tissue, "_", " "),
                             levels = str_replace_all(Tissue, "_", " ")))

pooled_per_tissue <- degs %>%
  filter(arm == "POOLED", sig) %>%
  group_by(Tissue) %>%
  summarise(n_degs = n(), .groups = "drop")

per_tissue <- merge(per_tissue, pooled_per_tissue, by = "Tissue", all.x = TRUE)
per_tissue$n_degs[is.na(per_tissue$n_degs)] <- 0

if (nrow(per_tissue) > 0) {
  fit_lab <- ""
  if (sum(per_tissue$n_degs > 0) >= 3) {
    rr <- cor_value(log10(pmax(per_tissue$n_degs, 1)), per_tissue$r)
    fit_lab <- sprintf("%s = %.2f", cor_label_text(), rr)
  }
  per_tissue$tissue_label <- str_replace_all(per_tissue$Tissue, "_", " ")

  pB <- ggplot(per_tissue[per_tissue$n_degs > 0, ],
               aes(x = n_degs, y = r)) +
    geom_smooth(method = "lm", se = FALSE, linewidth = 0.3,
                colour = "grey65", formula = y ~ x) +
    geom_point(aes(size = n), colour = "#4575b4", alpha = 0.85) +
    ggrepel::geom_text_repel(aes(label = tissue_label),
                             size = 6 / .pt, max.overlaps = 20,
                             segment.size = 0.2, segment.colour = "grey70") +
    scale_x_log10(labels = function(x) format(x, big.mark = "", scientific = FALSE)) +
    scale_size_continuous(range = c(0.7, 2.6), guide = "none") +
    annotate("text", x = Inf, y = -Inf, label = fit_lab,
             hjust = 1.1, vjust = -0.8, size = 6 / .pt, colour = "grey30") +
    xlab("DEGs in the pooled contrast (log scale)") +
    ylab(sprintf("%s,\nSPY vs SPO log2(fold-change)", cor_label_text())) +
    theme_mouseonaut()
} else {
  pB <- ggplot() + theme_void() +
    annotate("text", x = 0, y = 0,
             label = sprintf("No tissue reached %d paired values", MIN_PAIRS),
             size = 7 / .pt)
}

fig <- plot_grid(pA, pB, ncol = 2, labels = c("A", "B"),
                 label_size = 9, label_fontface = "bold",
                 rel_widths = c(1, 2.3))

save_plot(snakemake@output[[1]], fig, width = 18.4, height = 8.5, unit = "cm")

cat("\n=== Pooled vs age-stratified ===\n")
cat(sprintf("Cell types with a fitted model: %s\n",
            paste(sprintf("%s=%d", tested$arm, tested$n_celltypes), collapse = ", ")))
if (nrow(paired) > 2) {
  cat(sprintf("SPY vs SPO fold-change: r = %.3f, %.1f%% same direction, n = %d\n",
              r_all, same_dir, nrow(paired)))
}
cat("\nGenes significant in the pooled contrast, by fate in each stratum:\n")
print(as.data.frame(cls_n))
cat("\nPer-tissue SPY/SPO concordance vs pooled DEG yield:\n")
print(as.data.frame(per_tissue[order(per_tissue$r), c("Tissue", "n", "r", "n_degs")]))
if (exists("conc")) {
  cat("\nDirectional agreement by effect size (was panel B):\n")
  print(as.data.frame(conc))
}
cat("\n")
