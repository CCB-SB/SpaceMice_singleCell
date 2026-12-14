under_snakemake <- exists("snakemake")

if (under_snakemake) {
  in_files <- unlist(snakemake@input)
  out_file <- snakemake@output[[1]]
} else {
  in_files <- Sys.glob(file.path("Results", "*", "QPCA_celltype_values.csv"))
  out_file <- file.path("Results", "QPCA_Celltype_Tissue.csv")
  if (!length(in_files))
    stop("no Results/*/QPCA_celltype_values.csv found; run ",
         "Scripts/analysis_CalculateQPCA_celltype.R per tissue first")
}

message("inputs: ", length(in_files), " per-tissue tables")

parts <- lapply(in_files, function(f) {
  d <- read.csv(f, stringsAsFactors = FALSE)
  if (!nrow(d)) return(NULL)
  d[, c("tissue", "celltype", "age", "group"), drop = FALSE]
})
parts <- Filter(Negate(is.null), parts)
if (!length(parts)) stop("every per-tissue table was empty; refusing to write an empty result")

combined <- do.call(rbind, parts)
combined <- combined[order(combined$tissue, combined$celltype), , drop = FALSE]

write.csv(combined, out_file, row.names = TRUE)

message("wrote ", out_file, " (", nrow(combined), " cell types across ",
        length(unique(combined$tissue)), " tissues)")
message("condition > age in ", sum(combined$group > combined$age), " of ", nrow(combined),
        " (before the design filter applied downstream)")
