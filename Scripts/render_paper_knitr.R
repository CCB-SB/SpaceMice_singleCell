#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
arg_of <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i)) return(default)
  if (i == length(args)) stop(sprintf("%s needs a value", flag))
  args[[i + 1L]]
}

qmd <- arg_of("--qmd", "PaperDraft/paper.qmd")
out <- arg_of("--out", "PaperDraft/paper.md")

if (!file.exists(qmd)) stop("no such file: ", qmd)

qmd_dir  <- dirname(normalizePath(qmd))
qmd_file <- basename(qmd)
out_path <- file.path(normalizePath(dirname(out), mustWork = TRUE), basename(out))

lines <- readLines(qmd, warn = FALSE)
title <- NA_character_
if (length(lines) && grepl("^---\\s*$", lines[[1]])) {
  close_at <- which(grepl("^---\\s*$", lines))[2]
  if (!is.na(close_at)) {
    hdr <- lines[2:(close_at - 1L)]
    hit <- grep('^title:\\s*', hdr)
    if (length(hit)) {
      title <- sub('^title:\\s*', '', hdr[[hit[[1]]]])
      title <- gsub('^"|"$', '', trimws(title))
    }
  }
}

owd <- setwd(qmd_dir)
on.exit(setwd(owd), add = TRUE)

knitr::opts_chunk$set(echo = FALSE, warning = FALSE, message = FALSE)
knitted <- tempfile(fileext = ".md")
knitr::knit(qmd_file, output = knitted, quiet = FALSE)

body <- readLines(knitted, warn = FALSE)

if (length(body) && grepl("^---\\s*$", body[[1]])) {
  close_at <- which(grepl("^---\\s*$", body))[2]
  if (!is.na(close_at)) body <- body[-(1:close_at)]
}

drop <- logical(length(body))
inside <- FALSE
for (i in seq_along(body)) {
  if (!inside && grepl("<!--", body[[i]], fixed = TRUE)) inside <- TRUE
  if (inside) {
    drop[[i]] <- TRUE
    if (grepl("-->", body[[i]], fixed = TRUE)) inside <- FALSE
  }
}
if (inside) stop("unterminated HTML comment in ", qmd)
body <- body[!drop]

is_blank <- !nzchar(trimws(body))
body <- body[!(is_blank & c(FALSE, head(is_blank, -1)))]
while (length(body) && !nzchar(trimws(body[[1]]))) body <- body[-1]

if (!is.na(title)) body <- c(paste("#", title), "", body)

writeLines(body, out_path)
message(sprintf("wrote %s (%d lines)", out_path, length(body)))
