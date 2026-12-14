COR_METHOD <- "pearson"

cor_label_text <- function(method = COR_METHOD) {
  switch(method,
         spearman = "Spearman rho",
         pearson  = "Pearson r",
         kendall  = "Kendall tau",
         stop("Unknown correlation method: ", method))
}

cor_symbol_text <- function(method = COR_METHOD) {
  switch(method,
         spearman = "rho",
         pearson  = "r",
         kendall  = "tau",
         stop("Unknown correlation method: ", method))
}

cor_label_expr <- function(method = COR_METHOD, suffix = "", second_line = NULL) {
  sym <- switch(method,
                spearman = quote(rho),
                pearson  = quote(r),
                kendall  = quote(tau),
                stop("Unknown correlation method: ", method))
  prefix <- switch(method,
                   spearman = "Spearman ", pearson = "Pearson ", kendall = "Kendall ")
  label <- bquote(paste(.(prefix), .(sym), .(suffix)))
  if (is.null(second_line)) return(label)
  bquote(atop(.(label), .(second_line)))
}

cor_value <- function(x, y, method = COR_METHOD) {
  stats::cor(x, y, method = method, use = "complete.obs")
}

cor_test_safe <- function(x, y, method = COR_METHOD, ...) {
  args <- list(x = x, y = y, method = method, ...)
  if (method %in% c("spearman", "kendall") && is.null(args$exact)) {
    args$exact <- FALSE
  }
  tryCatch(do.call(stats::cor.test, args),
           error   = function(e) NULL,
           warning = function(w) suppressWarnings(do.call(stats::cor.test, args)))
}

cor_both <- function(x, y) {
  ok <- stats::complete.cases(x, y)
  x <- x[ok]; y <- y[ok]
  r   <- stats::cor(x, y, method = "pearson")
  rho <- stats::cor(x, y, method = "spearman")
  list(r     = r,
       rho   = rho,
       n     = length(x),
       label = sprintf("r = %.2f, Spearman rho = %.2f", r, rho))
}
