#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggh4x)
})

cat("ggplot2 ", as.character(packageVersion("ggplot2")),
    "   ggh4x ", as.character(packageVersion("ggh4x")),
    "   R ", as.character(getRversion()), "\n\n", sep = "")

set.seed(1)
d <- expand.grid(tissue   = c("SCAT", "Diaphragm"),
                 ct       = c("big", "small"),
                 gene     = paste0("Gene", 1:6),
                 mouse    = 1:8,
                 stringsAsFactors = FALSE)
d$group    <- ifelse(d$mouse <= 4, "HC", "LAR")
d$age      <- ifelse(d$mouse %% 2 == 0, "4", "9")
d$logcpm   <- rnorm(nrow(d))
d$ct_label <- paste0(d$ct, "\n1,234 cells")

empty    <- d[0, c("tissue", "ct_label", "gene")]
nonempty <- unique(d[1, c("tissue", "ct_label", "gene")])

NEST  <- element_line(linewidth = 0.2, colour = "grey60")
STRIP <- strip_nested(size = "variable")

check <- function(label, p) {
  res <- tryCatch({
    invisible(ggplot_gtable(ggplot_build(p)))
    "PASS"
  }, error = function(e) paste("FAIL --", conditionMessage(e)))
  cat(sprintf("%-46s %s\n", label, res))
}

base <- ggplot(d, aes(x = group, y = logcpm, colour = group)) + geom_point()

cat("-- facet machinery -------------------------------------------\n")
check("facet_grid, no nesting",
      base + facet_grid(tissue + ct_label ~ gene))
check("facet_nested, bare",
      base + facet_nested(tissue + ct_label ~ gene))
check("facet_nested + nest_line",
      base + facet_nested(tissue + ct_label ~ gene, nest_line = NEST))
check("facet_nested + strip_nested(variable)",
      base + facet_nested(tissue + ct_label ~ gene, strip = STRIP))
check("facet_nested + nest_line + strip_nested",
      base + facet_nested(tissue + ct_label ~ gene, nest_line = NEST,
                          strip = STRIP))
check("... + scales = free_y",
      base + facet_nested(tissue + ct_label ~ gene, scales = "free_y",
                          nest_line = NEST, strip = STRIP))
check("... + independent = y",
      base + facet_nested(tissue + ct_label ~ gene, scales = "free_y",
                          independent = "y", nest_line = NEST, strip = STRIP))

cat("\n-- annotation layer ------------------------------------------\n")
full <- function(...) {
  base + ... + facet_nested(tissue + ct_label ~ gene, nest_line = NEST,
                            strip = STRIP)
}
check("ZERO-ROW geom_text layer",
      base +
        geom_text(data = empty, aes(x = -Inf, y = Inf, label = "x"),
                  inherit.aes = FALSE, hjust = -0.5, vjust = 1.3) +
        facet_nested(tissue + ct_label ~ gene, nest_line = NEST, strip = STRIP))
check("one-row geom_text layer",
      base +
        geom_text(data = nonempty, aes(x = -Inf, y = Inf, label = "x"),
                  inherit.aes = FALSE, hjust = -0.5, vjust = 1.3) +
        facet_nested(tissue + ct_label ~ gene, nest_line = NEST, strip = STRIP))
check("zero-row layer under plain facet_grid",
      base +
        geom_text(data = empty, aes(x = -Inf, y = Inf, label = "x"),
                  inherit.aes = FALSE) +
        facet_grid(tissue + ct_label ~ gene))

cat("\n-- incomplete grid ------------------------------------------\n")
gappy <- d[!(d$gene == "Gene1" & d$ct == "small"), ]
gbase <- ggplot(gappy, aes(x = group, y = logcpm, colour = group)) +
  geom_point()
check("gap + free_y",
      gbase + facet_nested(tissue + ct_label ~ gene, scales = "free_y",
                           nest_line = NEST, strip = STRIP))
check("gap + free_y + independent = y",
      gbase + facet_nested(tissue + ct_label ~ gene, scales = "free_y",
                           independent = "y", nest_line = NEST, strip = STRIP))

cat("\n-- other layers in the real plot -----------------------------\n")
check("stat_summary crossbar",
      base + stat_summary(fun = median, geom = "crossbar", width = 0.55,
                          linewidth = 0.18, fatten = 0, show.legend = FALSE) +
        facet_nested(tissue + ct_label ~ gene, nest_line = NEST, strip = STRIP))
check("dagger glyph in a one-row layer",
      base +
        geom_text(data = nonempty, aes(x = -Inf, y = Inf, label = "†"),
                  inherit.aes = FALSE) +
        facet_nested(tissue + ct_label ~ gene, nest_line = NEST, strip = STRIP))

cat("\nPASS means the gtable built; the figure's own save step is not tested.\n")
