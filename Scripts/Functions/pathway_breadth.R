pw_breadth_pairs <- function(pw, q_cut = 0.05,
                             contrast = "group_4vsgroup_9",
                             arm_x = "HC", arm_y = "LAR") {
  needed <- c("term", "comparison", "fdr.q.val")
  missing <- setdiff(needed, names(pw))
  if (length(missing)) {
    stop("pw_breadth_pairs(): missing column(s): ",
         paste(missing, collapse = ", "), call. = FALSE)
  }

  keep <- !is.na(pw$fdr.q.val) & pw$fdr.q.val < q_cut
  sig  <- pw[keep, , drop = FALSE]
  if (!nrow(sig)) {
    return(data.frame(term = character(0), n_x = integer(0), n_y = integer(0),
                      stringsAsFactors = FALSE))
  }

  sig$.contrast <- sub("__.*", "", sig$comparison)
  sig$.arm      <- sub(".*__", "", sig$comparison)
  sig <- sig[sig$.contrast == contrast, , drop = FALSE]

  breadth <- function(arm) {
    d <- sig[sig$.arm == arm, , drop = FALSE]
    tab <- table(d$term)
    data.frame(term = names(tab), n = as.integer(tab),
               stringsAsFactors = FALSE)
  }

  bx <- breadth(arm_x)
  by <- breadth(arm_y)
  names(bx)[2] <- "n_x"
  names(by)[2] <- "n_y"
  merge(bx, by, by = "term")
}

pw_breadth_r <- function(pairs) {
  if (nrow(pairs) < 3) {
    stop("pw_breadth_r(): fewer than 3 paired sets; a correlation over this ",
         "many sets should not be quoted.", call. = FALSE)
  }
  stats::cor(pairs$n_x, pairs$n_y, use = "complete.obs")
}
