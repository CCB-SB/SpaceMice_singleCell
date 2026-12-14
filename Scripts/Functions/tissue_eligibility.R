design_cell_counts <- function(tissues,
                               counts_file = "Analysis/cell_counts_per_sample.csv") {
  if (!file.exists(counts_file)) {
    stop("Sample counts not found: ", counts_file,
         "\nGenerate them with: snakemake ", counts_file)
  }
  counts <- read.csv(counts_file, stringsAsFactors = FALSE)
  counts <- counts[counts$tissue %in% tissues, , drop = FALSE]
  counts$design_cell <- paste(counts$group, counts$age, sep = "_")
  tab <- table(factor(counts$tissue, levels = tissues), counts$design_cell)
  matrix(as.integer(tab), nrow = nrow(tab),
         dimnames = list(rownames(tab), colnames(tab)))
}

evaluable_for_arms <- function(tissues, arms,
                               counts_file = "Analysis/cell_counts_per_sample.csv",
                               min_mice = 1) {
  if (length(arms) != 2) stop("`arms` must have exactly two elements")
  mice <- design_cell_counts(tissues, counts_file)
  missing_cells <- setdiff(unlist(arms), colnames(mice))
  if (length(missing_cells) > 0) {
    stop("Design cell(s) not present in ", counts_file, ": ",
         paste(missing_cells, collapse = ", "))
  }
  per_arm <- vapply(arms, function(cells) {
    rowSums(mice[, cells, drop = FALSE])
  }, numeric(nrow(mice)))
  stats::setNames(apply(per_arm, 1, function(r) all(r >= min_mice)), tissues)
}

evaluable_for_cells <- function(tissues, cells,
                                counts_file = "Analysis/cell_counts_per_sample.csv",
                                min_mice = 1) {
  if (length(cells) != 2) stop("`cells` must have exactly two elements")
  evaluable_for_arms(tissues, as.list(cells), counts_file, min_mice)
}

mark_incomplete_design <- function(tissues, marker = "†",
                                   counts_file = "Analysis/cell_counts_per_sample.csv",
                                   min_mice = 1) {
  mice <- design_cell_counts(tissues, counts_file)
  complete <- apply(mice, 1, function(r) all(r >= min_mice))
  stats::setNames(ifelse(complete, tissues, paste0(tissues, " ", marker)), tissues)
}

tissues_with_complete_design <- function(tissues,
                                         counts_file = "Analysis/cell_counts_per_sample.csv",
                                         min_mice = 1,
                                         verbose = TRUE) {
  if (!file.exists(counts_file)) {
    stop("Sample counts not found: ", counts_file,
         "\nGenerate them with: snakemake ", counts_file)
  }
  counts <- read.csv(counts_file, stringsAsFactors = FALSE)

  required <- c("sample", "group", "age", "tissue")
  missing_cols <- setdiff(required, colnames(counts))
  if (length(missing_cols) > 0) {
    stop("Columns missing from ", counts_file, ": ",
         paste(missing_cols, collapse = ", "))
  }

  counts <- counts[counts$tissue %in% tissues, , drop = FALSE]
  counts$design_cell <- paste(counts$group, counts$age, sep = "_")

  all_cells <- sort(unique(counts$design_cell))
  mice <- table(counts$tissue, counts$design_cell)

  complete <- vapply(tissues, function(t) {
    if (!t %in% rownames(mice)) return(FALSE)
    present <- mice[t, all_cells, drop = TRUE]
    all(present >= min_mice)
  }, logical(1))

  if (verbose) {
    dropped <- tissues[!complete]
    if (length(dropped) > 0) {
      message(sprintf(
        "Excluding %d tissue(s) with an incomplete condition x age design: %s",
        length(dropped), paste(dropped, collapse = ", ")))
      for (t in dropped) {
        if (!t %in% rownames(mice)) {
          message(sprintf("  %s: no samples in %s", t, basename(counts_file)))
        } else {
          empty <- all_cells[mice[t, all_cells, drop = TRUE] < min_mice]
          message(sprintf("  %s: no animals in %s", t, paste(empty, collapse = ", ")))
        }
      }
    }
  }

  tissues[complete]
}
