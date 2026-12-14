#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(CellChat)
})

CACHE_FILE <- "Results/SCAT/CellChat/cellchat_objects.rds"
OUT_FILE   <- "Paper_Numbers/cellchat_scat_ranknet.csv"

if (!file.exists(CACHE_FILE)) {
  stop("No cached CellChat objects at ", CACHE_FILE,
       " — run the plot_figure2g rule first.")
}

message("Loading ", CACHE_FILE, " ...")
object.list <- readRDS(CACHE_FILE)

cellchat <- mergeCellChat(object.list, add.names = names(object.list),
                          cell.prefix = TRUE)

ranked <- rankNet(cellchat, mode = "comparison", measure = "weight",
                  sources.use = NULL, targets.use = NULL,
                  stacked = FALSE, do.stat = TRUE,
                  return.data = TRUE)

flow <- if (is.data.frame(ranked)) ranked else ranked$signaling.contribution
if (is.null(flow)) {
  stop("rankNet did not return a contribution table; inspect str(ranked).")
}

groups <- unique(as.character(flow$group))
message("Groups in the table: ", paste(groups, collapse = ", "))

wide <- reshape(flow[, c("name", "group", "contribution")],
                idvar = "name", timevar = "group", direction = "wide")
names(wide) <- sub("^contribution\\.", "flow_", names(wide))

pvals <- unique(flow[, c("name", "pvalues")])
wide <- merge(wide, pvals, by = "name", all.x = TRUE)

hc_col  <- grep("HC$",  names(wide), value = TRUE)[1]
lar_col <- grep("LAR$", names(wide), value = TRUE)[1]
if (is.na(hc_col) || is.na(lar_col)) {
  stop("Could not identify the HC and LAR columns in: ",
       paste(names(wide), collapse = ", "))
}

wide$difference <- wide[[lar_col]] - wide[[hc_col]]
wide$direction  <- ifelse(wide$difference > 0, "higher in flight (LAR)",
                   ifelse(wide$difference < 0, "higher in ground (HC)", "equal"))
wide <- wide[order(-abs(wide$difference)), ]

dir.create("Paper_Numbers", showWarnings = FALSE)
write.csv(wide, OUT_FILE, row.names = FALSE)
message("Wrote ", OUT_FILE, " — ", nrow(wide), " pathways")

QUERY <- c("KLK", "PLAU", "CLDN", "Cholesterol", "TGFb", "TGFB",
           "PECAM", "PECAM1", "PROS", "CDH", "PSAP")
message("\nPathways named in the Results text:")
for (p in QUERY) {
  hit <- wide[wide$name == p, ]
  if (nrow(hit) == 0) {
    message(sprintf("  %-12s absent from the merged object", p))
  } else {
    message(sprintf("  %-12s HC %.4f  LAR %.4f  p = %.4g  %s",
                    p, hit[[hc_col]], hit[[lar_col]], hit$pvalues,
                    hit$direction))
  }
}
