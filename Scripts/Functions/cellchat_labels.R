.cc_rename_dims <- function(x, map) {
  if (is.null(x)) return(x)
  d <- dim(x)
  if (is.null(d)) return(x)
  dn <- dimnames(x)
  if (is.null(dn)) return(x)
  for (i in seq_len(min(2L, length(dn)))) {
    if (!is.null(dn[[i]])) {
      hit <- dn[[i]] %in% names(map)
      dn[[i]][hit] <- map[dn[[i]][hit]]
    }
  }
  dimnames(x) <- dn
  x
}

.cc_wrappable <- function(x, width) {
  spaced  <- gsub("([/_-])(?=\\S)", "\\1 ", x, perl = TRUE)
  wrapped <- stringr::str_wrap(spaced, width = width)
  gsub("([/_-]) ", "\\1", wrapped)
}

cc_wrap_labels <- function(obj, width = 14) {
  old <- levels(obj@idents)
  new <- .cc_wrappable(old, width)
  map <- setNames(new, old)

  if (anyDuplicated(new)) {
    dup <- new[duplicated(new)]
    stop("Wrapping at width ", width, " makes these labels ambiguous: ",
         paste(unique(dup), collapse = "; "),
         ". Increase width or shorten the cell type names.")
  }

  levels(obj@idents) <- new

  for (s in c("prob", "pval", "count", "weight")) {
    if (!is.null(obj@net[[s]])) obj@net[[s]] <- .cc_rename_dims(obj@net[[s]], map)
  }
  for (s in c("prob", "pval")) {
    if (!is.null(obj@netP[[s]])) obj@netP[[s]] <- .cc_rename_dims(obj@netP[[s]], map)
  }
  obj
}

cc_check_labels_wrapped <- function(obj, label = "") {
  src <- if (!is.null(obj@netP$prob)) dimnames(obj@netP$prob)[[1]]
         else if (!is.null(obj@net$count)) rownames(obj@net$count)
         else NULL
  if (is.null(src)) {
    warning("cc_check_labels_wrapped(", label, "): no network matrix to check",
            call. = FALSE)
    return(invisible(FALSE))
  }
  long <- src[!grepl("\n", src) & nchar(src) > 20]
  if (length(long)) {
    warning("cc_check_labels_wrapped(", label, "): these drawn labels are long ",
            "and unwrapped: ", paste(long, collapse = "; "), call. = FALSE)
    return(invisible(FALSE))
  }
  idl <- levels(obj@idents)
  if (!setequal(idl, src)) {
    warning("cc_check_labels_wrapped(", label, "): ident levels and network ",
            "dimnames disagree; vertex sizes may be matched to the wrong ",
            "labels.", call. = FALSE)
    return(invisible(FALSE))
  }
  message("cc_check_labels_wrapped(", label, "): OK, ", length(src),
          " labels, longest line ",
          max(nchar(unlist(strsplit(src, "\n", fixed = TRUE)))), " chars")
  invisible(TRUE)
}
