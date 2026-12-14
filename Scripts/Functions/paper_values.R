.PAPER_VALUES <- new.env(parent = emptyenv())

.PV_SEP <- "|"

pv <- function(key, value, source = NA_character_, note = NA_character_) {
  if (!is.character(key) || length(key) != 1L || !nzchar(key)) {
    stop("pv(): key must be a single non-empty string", call. = FALSE)
  }
  if (!grepl("^[a-z0-9_]+$", key)) {
    stop(sprintf("pv(): key '%s' must be lower snake case ([a-z0-9_]+)", key),
         call. = FALSE)
  }
  if (exists(key, envir = .PAPER_VALUES, inherits = FALSE)) {
    stop(sprintf("pv(): key '%s' is already set. Keys are written once.", key),
         call. = FALSE)
  }
  if (!is.atomic(value) || length(value) == 0L) {
    stop(sprintf("pv('%s'): value must be a non-empty atomic vector", key),
         call. = FALSE)
  }
  if (is.character(value) && any(grepl("[\t\n\r]", value))) {
    stop(sprintf("pv('%s'): character values must not contain tabs or newlines",
                 key), call. = FALSE)
  }
  if (is.character(value) && length(value) > 1L &&
      any(grepl(.PV_SEP, value, fixed = TRUE))) {
    stop(sprintf("pv('%s'): vector elements must not contain '%s'",
                 key, .PV_SEP), call. = FALSE)
  }

  assign(key, list(value = value, source = source, note = note),
         envir = .PAPER_VALUES)
  invisible(value)
}

pv_get <- function(key) {
  if (!exists(key, envir = .PAPER_VALUES, inherits = FALSE)) {
    stop(sprintf("pv_get(): no value recorded under '%s'", key), call. = FALSE)
  }
  get(key, envir = .PAPER_VALUES)$value
}

.pv_type <- function(value) {
  base <- if (is.logical(value)) "lgl"
          else if (is.integer(value)) "int"
          else if (is.numeric(value)) "num"
          else "chr"
  if (length(value) > 1L) paste0(base, "[]") else base
}

write_paper_values <- function(path, deg_method = NA_character_, meta = TRUE) {
  keys <- sort(ls(envir = .PAPER_VALUES))
  if (!length(keys)) {
    warning("write_paper_values(): registry is empty — nothing tagged with pv()")
  }

  rows <- lapply(keys, function(k) {
    entry <- get(k, envir = .PAPER_VALUES)
    v <- entry$value
    data.frame(
      key    = k,
      type   = .pv_type(v),
      value  = paste(if (is.numeric(v) && !is.integer(v))
                       vapply(v, function(x) format(x, digits = 17), "")
                     else as.character(v),
                     collapse = .PV_SEP),
      source = if (is.na(entry$source)) "" else entry$source,
      note   = if (is.na(entry$note))   "" else entry$note,
      stringsAsFactors = FALSE
    )
  })

  out <- do.call(rbind, rows)
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)

  meta_rows <- if (meta) data.frame(
    key    = c("meta_generated", "meta_deg_method"),
    type   = c("chr", "chr"),
    value  = c(format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
               if (is.na(deg_method)) "" else deg_method),
    source = c("generate_results_stats.R", "analysis.config.yaml: Figures.primary_deg_method"),
    note   = c("", ""),
    stringsAsFactors = FALSE
  ) else out[0, , drop = FALSE]

  write.table(rbind(meta_rows, out), path, sep = "\t", quote = FALSE,
              row.names = FALSE, na = "")
  cat(sprintf("Paper values written to: %s (%d values)\n", path, length(keys)))
}
