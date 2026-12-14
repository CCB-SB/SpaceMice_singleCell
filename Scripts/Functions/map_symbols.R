suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Mm.eg.db)
})

map_symbols_to_entrez <- function(symbols, label = "gene set") {
  symbols <- unique(as.character(symbols))
  symbols <- symbols[!is.na(symbols) & nzchar(symbols)]
  if (length(symbols) == 0) {
    return(data.frame(SYMBOL = character(0), ENTREZID = character(0),
                      stringsAsFactors = FALSE))
  }

  quiet_bitr <- function(x, from) {
    if (length(x) == 0) return(NULL)
    suppressWarnings(suppressMessages(tryCatch(
      bitr(x, fromType = from, toType = "ENTREZID", OrgDb = "org.Mm.eg.db"),
      error = function(e) NULL)))
  }

  by_symbol <- quiet_bitr(symbols, "SYMBOL")
  hit_symbol <- if (is.null(by_symbol)) character(0) else by_symbol$SYMBOL
  out <- if (is.null(by_symbol)) NULL else
    data.frame(SYMBOL = by_symbol$SYMBOL, ENTREZID = by_symbol$ENTREZID,
               stringsAsFactors = FALSE)

  if (!is.null(out)) {
    dup <- out$SYMBOL[duplicated(out$SYMBOL)]
    if (length(dup)) {
      message(sprintf("map_symbols [%s]: %d symbol(s) map to >1 Entrez ID, dropped: %s",
                      label, length(unique(dup)),
                      paste(sort(unique(dup)), collapse = ", ")))
      out <- out[!out$SYMBOL %in% dup, , drop = FALSE]
    }
  }

  leftover <- setdiff(symbols, hit_symbol)
  by_alias <- quiet_bitr(leftover, "ALIAS")
  if (!is.null(by_alias) && nrow(by_alias) > 0) {
    tab <- table(by_alias$ALIAS)
    ambiguous <- names(tab)[tab > 1]
    if (length(ambiguous)) {
      message(sprintf("map_symbols [%s]: %d alias(es) match >1 gene, dropped: %s",
                      label, length(ambiguous),
                      paste(sort(ambiguous), collapse = ", ")))
      by_alias <- by_alias[!by_alias$ALIAS %in% ambiguous, , drop = FALSE]
    }
    if (nrow(by_alias) > 0) {
      out <- rbind(out, data.frame(SYMBOL = by_alias$ALIAS,
                                   ENTREZID = by_alias$ENTREZID,
                                   stringsAsFactors = FALSE))
    }
  }

  if (is.null(out)) {
    out <- data.frame(SYMBOL = character(0), ENTREZID = character(0),
                      stringsAsFactors = FALSE)
  }
  out <- out[!duplicated(out$SYMBOL), , drop = FALSE]

  unresolved <- setdiff(symbols, out$SYMBOL)
  message(sprintf("map_symbols [%s]: %d symbols -> %d Entrez IDs (%d by symbol, %d by alias, %d unresolved)",
                  label, length(symbols), nrow(out),
                  sum(out$SYMBOL %in% hit_symbol),
                  sum(!out$SYMBOL %in% hit_symbol), length(unresolved)))
  out
}
