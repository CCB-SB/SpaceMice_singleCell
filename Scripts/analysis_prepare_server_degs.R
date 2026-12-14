suppressPackageStartupMessages({
  library(dplyr)
})

if (length(snakemake@log) > 0) {
  .log_con <- file(snakemake@log[[1]], open = "wt")
  sink(.log_con, type = "output")
  sink(.log_con, type = "message")
}

deg_file   <- snakemake@input[["degs"]]
out_file   <- snakemake@output[[1]]
tissue     <- snakemake@wildcards[["Tissue"]]
deg_method <- snakemake@wildcards[["deg_method"]]

message("== ", tissue, " (", deg_method, ") ==")
message("Input : ", deg_file)

degs <- read.csv(deg_file, check.names = FALSE)

degs <- degs[, colnames(degs) != "", drop = FALSE]
degs[["Unnamed: 0"]] <- NULL
degs[["X"]]          <- NULL
message("Read  : ", nrow(degs), " rows, ", ncol(degs), " columns")

if (nrow(degs) == 0) {
  warning("Empty DEG table for ", tissue, " (", deg_method, ")",
          call. = FALSE, immediate. = TRUE)
}

degs$contrast     <- dplyr::recode(as.character(degs$contrast),
                                   "group_4vsgroup_9" = "Age3vsAge8")
degs$subset_group <- dplyr::recode(as.character(degs$subset_group),
                                   "4" = "3", "9" = "8")

classify_comparison <- function(contrast, subset_group) {
  sg <- as.character(subset_group)
  if (is.na(sg) || sg %in% c("NA", "")) return("SP_All")
  if (grepl("HCvsLAR", contrast, fixed = TRUE) && sg == "3") return("SPY")
  if (grepl("HCvsLAR", contrast, fixed = TRUE) && sg == "8") return("SPO")
  if (contrast == "Age3vsAge8" && sg == "HC")  return("AGE")
  if (contrast == "Age3vsAge8" && sg == "LAR") return("AGS")
  NA_character_
}

classify_age_group <- function(contrast, subset_group) {
  sg <- as.character(subset_group)
  if (is.na(sg) || sg %in% c("NA", "")) return("all")
  if (grepl("HCvsLAR", contrast, fixed = TRUE) && sg == "3") return("young")
  if (grepl("HCvsLAR", contrast, fixed = TRUE) && sg == "8") return("mature")
  NA_character_
}

degs$comparison <- vapply(
  seq_len(nrow(degs)),
  function(i) classify_comparison(degs$contrast[i], degs$subset_group[i]),
  character(1))
degs$age_group <- vapply(
  seq_len(nrow(degs)),
  function(i) classify_age_group(degs$contrast[i], degs$subset_group[i]),
  character(1))

unmapped <- unique(degs[is.na(degs$comparison), c("contrast", "subset_group")])
if (nrow(unmapped) > 0) {
  stop("Unmapped (contrast, subset_group) pairs in ", tissue, ":\n",
       paste(sprintf("  %s / %s", unmapped$contrast, unmapped$subset_group),
             collapse = "\n"),
       "\nAdd them to classify_comparison() in ", "analysis_prepare_server_degs.R")
}

wanted <- c("gene", "celltype", "contrast", "subset_group",
            "comparison", "age_group",
            "avg_log2FC", "p_val", "p_val_adj",
            "stat", "stat_name",
            "pct.1", "pct.2", "category")
keep <- intersect(wanted, colnames(degs))

dropped <- setdiff(wanted, keep)
if (length(dropped) > 0) {
  message("Note  : not available for ", deg_method, ": ",
          paste(dropped, collapse = ", "))
}

dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
write.csv(degs[, keep, drop = FALSE], out_file, row.names = FALSE)

message("Wrote : ", nrow(degs), " rows, ", length(keep), " columns -> ",
        basename(out_file))
if (nrow(degs) == 0) {
  message("        no calls survive filtering in this tissue")
} else {
  counts <- table(degs$comparison, useNA = "ifany")
  message("        ", paste(sprintf("%s=%d", names(counts), as.integer(counts)),
                            collapse = "  "))
}
