suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(stringr)
  library(data.table)
})

source("Scripts/Functions/Plots_theme.R")
source("Scripts/Functions/correlation.R")

Tissues         <- snakemake@params$tissues
gene_sets       <- snakemake@params$gene_sets
direction       <- snakemake@params$direction
rank_method     <- snakemake@params$rank_method
deg_method      <- snakemake@params$deg_method
celltype_column <- snakemake@params$celltype_column

SPY_LABEL <- "4"
SPO_LABEL <- "9"

read_one <- function(tissue) {
  f <- paste0("Results/", tissue, "/Pathways/pathways_", deg_method,
              "_for_", celltype_column, "_preranked_", rank_method,
              "_", gene_sets, "_", direction, ".csv")
  if (!file.exists(f)) stop("Expected input not found: ", f)
  hdr <- names(fread(f, nrows = 1))
  if (!"fdr q-val" %in% hdr) return(NULL)
  d <- fread(f, select = c("celltype", "comparison", "term", "nes", "fdr q-val"))
  setnames(d, "fdr q-val", "fdr")
  d$Tissue <- tissue
  d
}

pw <- rbindlist(lapply(Tissues, read_one), use.names = TRUE)
if (!nrow(pw)) stop("No pathway results could be read.")

pw <- pw[grepl("^HCvsLAR", comparison)]
pw[, stratum := sub(".*__", "", comparison)]
pw <- pw[stratum %in% c(SPY_LABEL, SPO_LABEL)]
pw <- pw[is.finite(nes)]
pw[, stratum := ifelse(stratum == SPY_LABEL, "SPY", "SPO")]

wide <- dcast(pw, Tissue + celltype + term ~ stratum,
              value.var = c("nes", "fdr"), fun.aggregate = mean)
wide <- wide[is.finite(nes_SPY) & is.finite(nes_SPO)]
if (!nrow(wide)) stop("No gene set was tested in both age strata.")

SETS <- list(
  list(key = "all",  lab = "All tested pairs",
       keep = rep(TRUE, nrow(wide))),
  list(key = "one",  lab = "Significant in at least one",
       keep = wide$fdr_SPY < 0.05 | wide$fdr_SPO < 0.05),
  list(key = "both", lab = "Significant in both",
       keep = wide$fdr_SPY < 0.05 & wide$fdr_SPO < 0.05)
)

frames <- list(); labs <- character(0)
for (s in SETS) {
  sub <- wide[s$keep]
  if (nrow(sub) < 3) next
  r  <- cor_value(sub$nes_SPY, sub$nes_SPO)
  ag <- mean((sub$nes_SPY > 0) == (sub$nes_SPO > 0)) * 100
  lab <- sprintf("%s\nn = %s,  %s = %.2f,  %.0f%% same sign",
                 s$lab, format(nrow(sub), big.mark = ","), cor_symbol_text(), r, ag)
  message(sprintf("%-30s n=%7d  %s=%+.3f  same sign %.1f%%",
                  s$lab, nrow(sub), cor_symbol_text(), r, ag))
  sub$panel <- lab
  frames[[s$key]] <- sub
  labs <- c(labs, lab)
}
dat <- rbindlist(frames, use.names = TRUE)
dat$panel <- factor(dat$panel, levels = labs)

lim <- max(abs(c(dat$nes_SPY, dat$nes_SPO)))

plot <- ggplot(dat, aes(x = nes_SPY, y = nes_SPO)) +
  geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.25) +
  geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.25) +
  geom_bin2d(bins = 70) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              colour = "grey40", linewidth = 0.3) +
  facet_wrap(~ panel, nrow = 1) +
  scale_fill_viridis_c(trans = "log10", name = "pairs",
                       labels = function(x) format(x, big.mark = ",")) +
  coord_equal(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
  labs(x = "NES, young adult (SPY)", y = "NES, mature (SPO)") +
  theme_mouseonaut() +
  theme(legend.position  = "right",
        legend.key.width = unit(0.25, "cm"),
        legend.text      = element_text(size = 5),
        legend.title     = element_text(size = 6),
        strip.text       = element_text(size = 6, lineheight = 1.0),
        axis.text        = element_text(size = 6),
        axis.title       = element_text(size = 7))

save_plot(snakemake@output[[1]], plot, width = 18.4, height = 8, unit = "cm")
