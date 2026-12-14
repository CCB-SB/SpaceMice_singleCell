source("Scripts/Functions/pathway_breadth.R")
source("Scripts/Functions/paper_values.R")

args <- commandArgs(TRUE)
getopt <- function(flag, default) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) default else args[i + 1]
}

deg_method      <- getopt("--deg-method", "limma-voom")
rank_method     <- getopt("--rank", "stat")
gene_sets       <- getopt("--sets", "hallmark")
direction       <- getopt("--direction", "all")
celltype_column <- getopt("--celltype-column", "CellOntology_Name")
fdr_cut         <- as.numeric(getopt("--fdr", "0.05"))
values_tsv      <- getopt("--values-tsv", NA_character_)

tissues <- list.dirs("Results", recursive = FALSE, full.names = FALSE)
tissues <- tissues[!tissues %in% c("Pathways")]

pw <- NULL
missing <- character(0)
for (t in tissues) {
  f <- sprintf("Results/%s/Pathways/pathways_%s_for_%s_preranked_%s_%s_%s.csv",
               t, deg_method, celltype_column, rank_method, gene_sets, direction)
  if (!file.exists(f)) { missing <- c(missing, t); next }
  x <- read.csv(f, stringsAsFactors = FALSE)
  if (!nrow(x)) next
  x$Tissue <- t
  pw <- if (is.null(pw)) x else rbind(pw, x)
}
if (length(missing)) {
  message("No pathway table for: ", paste(missing, collapse = ", "))
}
if (is.null(pw)) stop("No pathway tables found - run from the pipeline root.")

pairs <- pw_breadth_pairs(pw, q_cut = fdr_cut,
                          contrast = "group_4vsgroup_9",
                          arm_x = "HC", arm_y = "LAR")
r <- pw_breadth_r(pairs)

SRC <- sprintf("Results/*/Pathways/pathways_%s_for_%s_preranked_%s_%s_%s.csv",
               deg_method, celltype_column, rank_method, gene_sets, direction)

pv("fig4a_breadth_r", r, source = SRC,
   note = paste("Pearson r of per-set breadth (cell types enriched) in AGE",
                "against AGS, over the sets enriched in both arms;",
                "descriptive, not a test of reproducibility"))
pv("fig4a_breadth_sets", nrow(pairs), source = SRC,
   note = "hallmark sets enriched in both age arms, i.e. points in Fig. 4A")

message(sprintf("Fig. 4A: r = %+.3f over %d sets enriched in both arms.",
                r, nrow(pairs)))

if (!is.na(values_tsv)) {
  write_paper_values(values_tsv, deg_method = deg_method, meta = FALSE)
}
