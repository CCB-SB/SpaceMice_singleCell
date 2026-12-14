source("Scripts/Functions/pathway_clusters.R")
source("Scripts/Functions/paper_values.R")

args <- commandArgs(TRUE)
getopt <- function(flag, default) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) default else args[i + 1]
}
deg_method      <- getopt("--deg-method", "limma-voom")
rank_method     <- getopt("--rank", "stat")
gene_sets       <- getopt("--sets", "go")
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
if (is.null(pw)) stop("No pathway tables found — run from the pipeline root.")

pw <- pw[pw$fdr.q.val < fdr_cut, ]
pw$contrast     <- sub("__.*", "", pw$comparison)
pw$subset_group <- sub(".*__", "", pw$comparison)

POOLED_LABELS <- c("POOLED", "nan", "")
pooled <- pw[pw$contrast == "HCvsLAR" & pw$subset_group %in% POOLED_LABELS, ]
if (!nrow(pooled)) stop("No pooled rows found. Check the comparison labels.")

cat(sprintf("\ndeg_method=%s rank=%s sets=%s direction=%s FDR<%g\n",
            deg_method, rank_method, gene_sets, direction, fdr_cut))
cat(sprintf("%d tissues; %d pooled enriched rows; %d distinct terms; %d cell types\n\n",
            length(unique(pooled$Tissue)), nrow(pooled),
            length(unique(pooled$term)),
            length(unique(paste(pooled$celltype, pooled$Tissue)))))

catmap <- pw_build_category_map(pooled)
assign_categories <- pw_make_assign_categories(catmap)

key <- paste(pooled$celltype, pooled$Tissue, sep = "|")
breadth <- tapply(key, pooled$term, function(k) length(unique(k)))
up      <- tapply(pooled$direction == "up", pooled$term, sum)
dn      <- tapply(pooled$direction == "down", pooled$term, sum)

cat_of <- as.character(assign_categories(names(breadth)))
df <- data.frame(term = names(breadth), breadth = as.integer(breadth),
                 up = as.integer(up), down = as.integer(dn),
                 category = cat_of, stringsAsFactors = FALSE)

cat("=== Breadth per category ===\n")
named <- df[nzchar(df$category), ]
agg <- do.call(rbind, lapply(split(named, named$category), function(g) {
  data.frame(category    = g$category[1],
             terms       = nrow(g),
             enrichments = sum(g$breadth),
             max_breadth = max(g$breadth),
             mean_breadth = round(sum(g$breadth) / nrow(g), 1),
             pct_down    = round(100 * sum(g$down) / sum(g$up + g$down)),
             stringsAsFactors = FALSE)
}))
agg <- agg[order(-agg$enrichments), ]
print(agg, row.names = FALSE)

cat(sprintf("\nUncategorised: %d terms, %d cell-type enrichments (%.0f%% of terms)\n",
            sum(!nzchar(df$category)), sum(df$breadth[!nzchar(df$category)]),
            100 * sum(!nzchar(df$category)) / nrow(df)))

cat("\n=== Broadest terms per category ===\n")
for (cname in agg$category) {
  g <- named[named$category == cname, ]
  g <- g[order(-g$breadth), ]
  cat(sprintf("\n%s (%d terms, max %d cell types, %d%% down)\n",
              cname, nrow(g), max(g$breadth), agg$pct_down[agg$category == cname]))
  for (i in seq_len(min(6, nrow(g)))) {
    cat(sprintf("  %-58s %4d  (%d up / %d down)\n",
                substr(g$term[i], 1, 56), g$breadth[i], g$up[i], g$down[i]))
  }
}

cat("\n=== Regression check: terms whose name contains MATRIX ===\n")
cat("(the keyword matcher assigned all of these to the extracellular category)\n")
mt <- df[grepl("MATRIX", df$term), ]
mt <- mt[order(-mt$breadth), ]
for (i in seq_len(nrow(mt))) {
  cat(sprintf("  %-58s %4d  -> %s\n", substr(mt$term[i], 1, 56), mt$breadth[i],
              ifelse(nzchar(mt$category[i]), mt$category[i], "(uncategorised)")))
}
cat("\n")

if (!is.na(values_tsv)) {
  SRC <- "Scripts/report_pathway_categories.R"

  chrom <- agg[grepl("chromatin|histone", agg$category, ignore.case = TRUE), ,
               drop = FALSE]
  if (nrow(chrom) != 1L) {
    stop(sprintf(paste0("expected one chromatin category, found %d%s.\n",
                        "  The leading-edge clustering changed under the ",
                        "abstract's chromatin sentence. Read the category ",
                        "table above and re-tag deliberately."),
                 nrow(chrom),
                 if (nrow(chrom)) paste0(" (", paste(chrom$category, collapse = ", "), ")")
                 else ""),
         call. = FALSE)
  }

  chrom_terms <- named[named$category == chrom$category, , drop = FALSE]

  pv("pathcat_chromatin_name", chrom$category, SRC,
     "leading-edge category, named after its broadest member")
  pv("pathcat_chromatin_terms_n", as.integer(chrom$terms), SRC,
     "gene sets clustered into the chromatin category")
  pv("pathcat_chromatin_breadth", as.integer(chrom$max_breadth), SRC,
     "cell types reached by its broadest term")
  pv("pathcat_chromatin_up_n", as.integer(sum(chrom_terms$up)), SRC,
     "cell-type enrichments of the chromatin category called upward")
  pv("pathcat_chromatin_down_n", as.integer(sum(chrom_terms$down)), SRC,
     "cell-type enrichments called downward; 0 = uniformly up")
  pv("pathcat_chromatin_pct_down", as.numeric(chrom$pct_down), SRC,
     "percent depleted as printed in the category table (rounded for display)")

  write_paper_values(values_tsv, meta = FALSE)
}
