CT_ABBREVIATIONS <- c(
  "positive"     = "pos.",
  "negative"     = "neg.",
  "endothelial"  = "endoth.",
  "epithelial"   = "epith.",
  "mesenchymal"  = "mesench.",
  "progenitor"   = "prog.",
  "precursor"    = "prec.",
  "lymphatic"    = "lymph.",
  "capillary"    = "cap.",
  "vascular"     = "vasc.",
  "skeletal"     = "skel.",
  "pancreatic"   = "pancr.",
  "peripheral"   = "periph.",
  "macrophages"  = "macroph.",
  "macrophage"   = "macroph.",
  "monocytes"    = "mono.",
  "monocyte"     = "mono.",
  "lymphocyte"   = "lymphoc.",
  "fibroblast"   = "fibrobl.",
  "satellite"    = "sat.",
  "associated"   = "assoc.",
  "differentiated" = "diff.",
  "intermediate" = "interm.",
  "ventricular"  = "ventr.",
  "muscle"       = "musc.",
  "stem cell"    = "SC",
  "natural killer" = "NK",
  "alpha-beta"   = "ab",
  "general"      = "gen."
)

ct_abbreviate <- function(x) {
  .cap <- function(s) paste0(toupper(substr(s, 1, 1)), substring(s, 2))
  for (full in names(CT_ABBREVIATIONS)) {
    short <- CT_ABBREVIATIONS[[full]]
    x <- gsub(paste0("\\b", .cap(full), "\\b"), .cap(short), x)
    x <- gsub(paste0("\\b", full,      "\\b"), short,        x)
  }
  x
}

ct_truncate <- function(x, n) {
  x <- ct_abbreviate(x)
  ifelse(!is.na(x) & nchar(x) > n, paste0(substr(x, 1, n - 1), "…"), x)
}
