suppressPackageStartupMessages({
  library(CellChat)
})

NAMED_INFERRED   <- c("PECAM1", "PECAM", "COLLAGEN", "LAMININ", "ICAM", "THBS")
NAMED_FIBROTIC   <- c("TGFb", "TGFB", "VEGF", "COLLAGEN", "LAMININ", "THBS")

NAMED_AGE <- c("MHC-II", "SEMA4", "BTLA", "VISFATIN", "CD6", "ALCAM",
               "LCK", "CD48", "ICAM", "CLEC", "PARs", "IL2", "IL4",
               "ITGAL-ITGB2")

rds <- Sys.glob("Results/*/CellChat/*.rds")
if (!length(rds)) stop("no CellChat objects found under Results/*/CellChat/")

cat("=== CellChat objects present ===\n")
for (f in rds) cat(sprintf("  %s\n", f))
cat(sprintf("\n%d object(s) in %d tissue(s): %s\n\n",
            length(rds),
            length(unique(basename(dirname(dirname(rds))))),
            paste(unique(basename(dirname(dirname(rds)))), collapse = ", ")))

as_object_list <- function(x, label) {
  if (inherits(x, "CellChat")) return(setNames(list(x), label))
  if (is.list(x)) {
    keep <- vapply(x, inherits, logical(1), "CellChat")
    if (any(keep)) {
      nm <- names(x)[keep]
      if (is.null(nm) || any(!nzchar(nm))) nm <- paste0(label, "_", seq_len(sum(keep)))
      return(setNames(x[keep], nm))
    }
  }
  warning(sprintf("%s: no CellChat object inside; skipped", label))
  list()
}

pathways_of <- function(cc) {
  p <- tryCatch(cc@netP$pathways, error = function(e) NULL)
  if (is.null(p)) p <- character(0)
  unique(as.character(p))
}

strength_of <- function(cc, pw) {
  prob <- tryCatch(cc@netP$prob, error = function(e) NULL)
  if (is.null(prob)) return(NA_real_)
  dn <- dimnames(prob)[[3]]
  if (is.null(dn) || !(pw %in% dn)) return(NA_real_)
  sum(prob[, , pw], na.rm = TRUE)
}

ncells_of <- function(cc) {
  n <- tryCatch(length(cc@idents), error = function(e) NA_integer_)
  if (is.na(n) || !n) n <- tryCatch(ncol(cc@data), error = function(e) NA_integer_)
  n
}

all_pathways <- list()
flow         <- list()
ncells       <- list()

for (f in rds) {
  tissue <- basename(dirname(dirname(f)))
  label  <- sub("\\.rds$", "", basename(f))
  obj    <- readRDS(f)
  lst    <- as_object_list(obj, label)
  rm(obj); invisible(gc(verbose = FALSE))

  for (nm in names(lst)) {
    key <- paste(tissue, sub("^cellchat_", "", label), nm, sep = " / ")
    pw  <- pathways_of(lst[[nm]])
    all_pathways[[key]] <- pw
    ncells[[key]] <- ncells_of(lst[[nm]])
    cat(sprintf("--- %s: %d pathways, %s cells ---\n",
                key, length(pw), format(ncells[[key]], big.mark = ",")))
    if (length(pw)) cat(sprintf("    %s\n", paste(sort(pw), collapse = ", ")))

    st <- vapply(pw, strength_of, numeric(1), cc = lst[[nm]])
    flow[[key]] <- st
    named_here <- intersect(union(NAMED_INFERRED, NAMED_FIBROTIC), pw)
    if (length(named_here)) {
      cat("    named in the Discussion, with total interaction strength:\n")
      for (p in named_here)
        cat(sprintf("      %-12s %.4g\n", p, st[[p]]))
    }
    cat("\n")
  }
  rm(lst); invisible(gc(verbose = FALSE))
}

cat("=== Are the pathways named in the Discussion present anywhere? ===\n")
present <- unique(unlist(all_pathways, use.names = FALSE))
report <- function(set, what) {
  cat(sprintf("\n%s\n", what))
  for (p in set) {
    where <- names(all_pathways)[vapply(all_pathways, function(z) p %in% z, logical(1))]
    cat(sprintf("  %-12s %s\n", p,
                if (length(where)) paste(where, collapse = "; ") else "NOT FOUND"))
  }
}
report(NAMED_INFERRED, "Named as inferred signalling (PECAM/COLLAGEN/LAMININ/ICAM/THBS):")
report(NAMED_FIBROTIC, "Named as pro-fibrotic and upregulated (TGFB/VEGF/COLLAGEN/LAMININ/THBS):")

cat("\n=== Information flow for the pathways named in the age paragraph ===\n")
cat("Rows are pathways; columns are objects. NA means the pathway is absent\n")
cat("from that object, which is not the same as zero flow.\n\n")

keys <- names(flow)
cat(sprintf("%-14s %s\n", "cells",
            paste(sprintf("%12s", format(unlist(ncells[keys]), big.mark = ",")),
                  collapse = "")))
cat(sprintf("%-14s %s\n", "pathway",
            paste(sprintf("%12s", substr(keys, 1, 12)), collapse = "")))
for (p in NAMED_AGE) {
  vals <- vapply(keys, function(k) {
    v <- flow[[k]][p]
    if (is.null(v) || is.na(v)) NA_real_ else as.numeric(v)
  }, numeric(1))
  cat(sprintf("%-14s %s\n", p,
              paste(sprintf("%12s",
                            ifelse(is.na(vals), "-", sprintf("%.4g", vals))),
                    collapse = "")))
}

cat("\n--- young vs old within each condition, where both exist ---\n")
marrow <- grep("^Marrow", keys, value = TRUE)
for (cond in c("HC", "LAR")) {
  yo <- grep(paste0("young / ", cond, "$"), marrow, value = TRUE)
  ol <- grep(paste0("old / ", cond, "$"), marrow, value = TRUE)
  if (!length(yo) || !length(ol)) next
  cat(sprintf("\n%s: young=%s cells, old=%s cells\n", cond,
              format(ncells[[yo]], big.mark = ","),
              format(ncells[[ol]], big.mark = ",")))
  for (p in NAMED_AGE) {
    a <- flow[[yo]][p]; b <- flow[[ol]][p]
    a <- if (is.null(a) || is.na(a)) NA_real_ else as.numeric(a)
    b <- if (is.null(b) || is.na(b)) NA_real_ else as.numeric(b)
    verdict <-
      if (is.na(a) && is.na(b)) "absent from both"
      else if (is.na(b))        "YOUNG only"
      else if (is.na(a))        "OLD only"
      else if (a > b)           sprintf("young higher (%.2fx)", a / b)
      else                      sprintf("old higher (%.2fx)", b / a)
    cat(sprintf("  %-14s young %-10s old %-10s %s\n", p,
                ifelse(is.na(a), "-", sprintf("%.4g", a)),
                ifelse(is.na(b), "-", sprintf("%.4g", b)), verdict))
  }
}
cat("\nNOTE: raw flow totals scale with cell number. Compare the cell counts\n")
cat("above before reading any ratio as a difference in signalling.\n")

cat("\n=== What to do with this ===\n")
cat("Any pathway reported NOT FOUND must come out of the Discussion.\n")
cat("Only two tissues have a CellChat object, so check that the Discussion\n")
cat("does not imply a wider cell-cell communication analysis than was run.\n")
cat("The strengths above are totals per condition object; comparing them is\n")
cat("what licenses the word 'upregulated', which is currently unverified.\n")
