args <- commandArgs(trailingOnly = TRUE)
arg_of <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) default else args[i + 1L]
}

QMD        <- arg_of("--qmd", "PaperDraft/paper.qmd")
VALUES_DIR <- arg_of("--values", "Paper_Numbers/values")
PREVIEW    <- arg_of("--preview", NULL)
SETUP      <- file.path(dirname(QMD), "_paper_setup.R")

if (!file.exists(QMD)) stop("not found: ", QMD, " — run from the pipeline root")

src <- paste(readLines(QMD, warn = FALSE), collapse = "\n")

src <- gsub("(?s)<!--.*?-->", "", src, perl = TRUE)

pieces <- list()
rest <- src
chunk_re <- "(?s)```\\{r[^}]*\\}(.*?)```"

repeat {
  m <- regexpr(chunk_re, rest, perl = TRUE)
  if (m == -1L) { pieces[[length(pieces) + 1L]] <- list(kind = "text", text = rest); break }
  before <- substr(rest, 1L, m - 1L)
  whole  <- substr(rest, m, m + attr(m, "match.length") - 1L)
  code   <- sub(chunk_re, "\\1", whole, perl = TRUE)
  pieces[[length(pieces) + 1L]] <- list(kind = "text",  text = before)
  pieces[[length(pieces) + 1L]] <- list(kind = "chunk", code = code)
  rest <- substr(rest, m + attr(m, "match.length"), nchar(rest))
}

expand_inline <- function(piece) {
  if (piece$kind != "text") return(list(piece))
  out <- list()
  txt <- piece$text
  repeat {
    m <- regexpr("(?s)`r ([^`]+)`", txt, perl = TRUE)
    if (m == -1L) { out[[length(out) + 1L]] <- list(kind = "text", text = txt); break }
    out[[length(out) + 1L]] <- list(kind = "text",
                                    text = substr(txt, 1L, m - 1L))
    whole <- substr(txt, m, m + attr(m, "match.length") - 1L)
    out[[length(out) + 1L]] <- list(kind = "inline",
                                    code = sub("(?s)`r (.*)`", "\\1", whole, perl = TRUE))
    txt <- substr(txt, m + attr(m, "match.length"), nchar(txt))
  }
  out
}
pieces <- unlist(lapply(pieces, expand_inline), recursive = FALSE)

n_chunk  <- sum(vapply(pieces, function(p) p$kind == "chunk",  TRUE))
n_inline <- sum(vapply(pieces, function(p) p$kind == "inline", TRUE))
cat(sprintf("%s: %d chunks, %d inline expressions\n", QMD, n_chunk, n_inline))

VALUES_DIR <- normalizePath(VALUES_DIR, mustWork = FALSE)
SETUP      <- normalizePath(SETUP, mustWork = TRUE)
if (!is.null(PREVIEW)) PREVIEW <- normalizePath(PREVIEW, mustWork = FALSE)

old_wd <- setwd(dirname(normalizePath(QMD)))
on.exit(setwd(old_wd), add = TRUE)

Sys.setenv(PAPER_VALUES_DIR = VALUES_DIR)
env <- new.env(parent = globalenv())
sys.source(SETUP, envir = env)

rendered <- character(0)
failures <- 0L

for (i in seq_along(pieces)) {
  p <- pieces[[i]]
  if (p$kind == "text") { rendered <- c(rendered, p$text); next }

  res <- tryCatch({
    if (p$kind == "inline") {
      paste(as.character(eval(parse(text = p$code), envir = env)), collapse = "")
    } else {
      hidden <- grepl("#\\|\\s*include:\\s*false", p$code)
      out <- capture.output(eval(parse(text = p$code), envir = env))
      if (hidden) "" else paste(out, collapse = "\n")
    }
  }, error = function(e) {
    failures <<- failures + 1L
    cat(sprintf("\nFAIL [%s] %s\n  %s\n", p$kind,
                gsub("\\s+", " ", substr(p$code, 1, 90)),
                conditionMessage(e)))
    "<<ERROR>>"
  })
  rendered <- c(rendered, res)
}

if (!is.null(PREVIEW)) {
  writeLines(paste(rendered, collapse = ""), PREVIEW)
  cat(sprintf("preview written to: %s\n", PREVIEW))
}

if (failures) {
  cat(sprintf("\n%d failure(s). The quarto render would stop on these.\n", failures))
  quit(status = 1L)
}
cat("OK — every chunk and inline expression evaluated, every claim() held.\n")
