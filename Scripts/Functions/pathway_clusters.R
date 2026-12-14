LEAD_CORE_FRAC <- 0.5
LEAD_MIN_GENES <- 5
MIN_BREADTH    <- 3

PW_HEATMAP_MIN_BREADTH <- 15

SIM_THRESH <- 0.5

CLUSTER_ALIASES <- c(
  "GOMF_STRUCTURAL_CONSTITUENT_OF_RIBOSOME" = "Cytosolic ribosome",
  "GOCC_CYTOSOLIC_RIBOSOME"                 = "Cytosolic ribosome",
  "GOCC_LARGE_RIBOSOMAL_SUBUNIT"            = "Cytosolic ribosome (60S)",
  "GOCC_SMALL_RIBOSOMAL_SUBUNIT"            = "Cytosolic ribosome (40S)",
  "GOCC_ORGANELLAR_RIBOSOME"                = "Mitochondrial ribosome",
  "GOBP_OXIDATIVE_PHOSPHORYLATION"          = "Oxidative phosphorylation",
  "GOCC_NADH_DEHYDROGENASE_COMPLEX"         = "Respiratory complex I",
  "GOCC_CYTOCHROME_COMPLEX"                 = "Respiratory complex IV",
  "GOMF_OXIDOREDUCTION_DRIVEN_ACTIVE_TRANSMEMBRANE_TRANSPORTER_ACTIVITY" =
    "Respiratory electron transport",
  "GOBP_DETOXIFICATION"                     = "Antioxidant / detoxification",
  "GOMF_PEPTIDE_ANTIGEN_BINDING"            = "MHC I antigen presentation",
  "GOCC_PROTEASOME_CORE_COMPLEX"            = "Proteasome",
  "GOCC_U11_U12_SNRNP"                      = "Spliceosome / snRNP",
  "GOMF_ELECTRON_TRANSFER_ACTIVITY"         = "Electron transfer (mt-encoded)",
  "GOMF_OXIDOREDUCTION_DRIVEN_ACTIVE_TRANSMEMBRANE_TRANSPORTER_ACTIVITY" =
    "Electron transfer (mt-encoded)",
  "GOMF_HISTONE_MODIFYING_ACTIVITY"         = "Chromatin / histone modification",
  "GOBP_CHROMATIN_REMODELING"               = "Chromatin / histone modification",
  "GOBP_PROTON_MOTIVE_FORCE_DRIVEN_ATP_SYNTHESIS" = "ATP synthesis",
  "GOCC_SMALL_RIBOSOMAL_SUBUNIT"            = "Cytosolic ribosome (40S)",
  "GOMF_MHC_PROTEIN_BINDING"                = "MHC I antigen presentation"
)

PRETTY_WORDS <- c(
  atp = "ATP", adp = "ADP", gtp = "GTP", nadh = "NADH", fad = "FAD",
  dna = "DNA", rna = "RNA", mrna = "mRNA", trna = "tRNA", rrna = "rRNA",
  ncrna = "ncRNA", snrna = "snRNA", snorna = "snoRNA", snrnp = "snRNP",
  mhc = "MHC", tca = "TCA", er = "ER", golgi = "Golgi",
  i = "I", ii = "II", iii = "III", iv = "IV", v = "V",
  tnfa = "TNFA", nfkb = "NF-kB", il2 = "IL2", il6 = "IL6", jak = "JAK",
  stat3 = "STAT3", stat5 = "STAT5", kras = "KRAS", pi3k = "PI3K",
  akt = "AKT", mtor = "mTOR", mtorc1 = "mTORC1", myc = "MYC", e2f = "E2F",
  g2m = "G2M", p53 = "p53", uv = "UV", ros = "ROS", tgf = "TGF",
  wnt = "WNT", v1 = "V1", v2 = "V2"
)

pw_clean_term_label <- function(terms, wrap = NULL) {
  x <- sub("^HALLMARK_|^GO(BP|CC|MF)_|^REACTOME_|^KEGG_|^WP_|^BIOCARTA_|^NABA_",
           "", terms)
  out <- vapply(x, function(v) {
    words <- strsplit(tolower(gsub("_", " ", v)), " ", fixed = TRUE)[[1]]
    mapped <- PRETTY_WORDS[words]
    special <- !is.na(mapped)
    words[special] <- mapped[special]
    if (length(words) && !special[1]) {
      words[1] <- paste0(toupper(substr(words[1], 1, 1)),
                         substr(words[1], 2, nchar(words[1])))
    }
    paste(words, collapse = " ")
  }, character(1))
  if (!is.null(wrap)) out <- stringr::str_wrap(out, width = wrap)
  unname(out)
}

pw_pretty_label <- function(seed) {
  alias <- CLUSTER_ALIASES[seed]
  generated <- vapply(seed, function(s) {
    x <- sub("^GO(BP|CC|MF)_", "", s)
    words <- strsplit(tolower(gsub("_", " ", x)), " ", fixed = TRUE)[[1]]
    mapped <- PRETTY_WORDS[words]
    is_special <- !is.na(mapped)
    words[is_special] <- mapped[is_special]
    if (length(words) && !is_special[1]) {
      words[1] <- paste0(toupper(substr(words[1], 1, 1)), substr(words[1], 2, nchar(words[1])))
    }
    paste(words, collapse = " ")
  }, character(1))
  out <- ifelse(is.na(alias), generated, alias)
  unname(out)
}

pw_core_leading_edge <- function(rows) {
  per_term <- split(rows$lead_genes, rows$term)
  lapply(per_term, function(v) {
    genes <- unlist(strsplit(v, "[;, \t]+"))
    genes <- genes[nzchar(genes)]
    if (!length(genes)) return(character(0))
    tab <- table(genes)
    names(tab)[tab >= LEAD_CORE_FRAC * length(v)]
  })
}

pw_similarity <- function(a, b) {
  inter <- length(intersect(a, b))
  if (!inter) return(0)
  inter / min(length(a), length(b))
}

pw_similarity_matrix <- function(core, terms) {
  genes <- unique(unlist(core[terms], use.names = FALSE))
  inc <- vapply(core[terms], function(s) as.integer(genes %in% s),
                integer(length(genes)))
  inter <- crossprod(inc)
  sizes <- colSums(inc)
  m <- inter / outer(sizes, sizes, pmin)
  m[!is.finite(m)] <- 0
  dimnames(m) <- list(terms, terms)
  diag(m) <- 1
  m
}

pw_cluster_terms <- function(core, breadth) {
  keep <- names(core)[lengths(core) >= LEAD_MIN_GENES &
                      breadth[names(core)] >= MIN_BREADTH]
  if (length(keep) < 2) return(setNames(keep, keep))
  ord <- keep[order(-breadth[keep])]
  m <- pw_similarity_matrix(core, ord)
  hc <- hclust(as.dist(1 - m), method = "average")

  if (is.unsorted(hc$height)) {
    worst <- max(c(0, -diff(hc$height)))
    if (worst > 1e-6) {
      warning("hclust produced inversions up to ", signif(worst, 3),
              " in merge height; the partition may not reflect the tree",
              call. = FALSE)
    }
    hc$height <- sort(hc$height)
  }

  k <- cutree(hc, h = 1 - SIM_THRESH)
  seeds <- tapply(names(k), k, function(ts) ts[which.max(breadth[ts])])
  setNames(unname(seeds[as.character(k)]), names(k))
}

pw_should_cluster <- function(rows, min_terms = 200) {
  n <- length(unique(rows$term))
  if (n < min_terms) {
    message(sprintf(
      "pathway categories: %d distinct terms (< %d); collection treated as ",
      n, min_terms),
      "non-redundant, leading-edge clustering skipped")
    return(FALSE)
  }
  TRUE
}

pw_build_category_map <- function(rows, n_categories = 10) {
  if (!"lead_genes" %in% names(rows)) {
    stop("lead_genes column missing from the pathway table; data-driven ",
         "categories cannot be built without the leading edge.")
  }
  if (!pw_should_cluster(rows)) {
    return(list(map = setNames(character(0), character(0)),
                levels = character(0),
                clusters = setNames(character(0), character(0)),
                core = list(), breadth = table(rows$term)))
  }
  breadth <- table(rows$term)
  core    <- pw_core_leading_edge(rows)
  cl      <- pw_cluster_terms(core, breadth)
  if (!length(cl)) {
    return(list(map = setNames(character(0), character(0)),
                levels = character(0), clusters = cl,
                core = core, breadth = breadth))
  }
  cluster_breadth <- tapply(breadth[names(cl)], cl, sum)
  top_seeds <- names(sort(cluster_breadth, decreasing = TRUE))[
    seq_len(min(n_categories, length(cluster_breadth)))]

  message(sprintf("pathway clusters: %d terms -> %d clusters (overlap >= %.2f); colouring top %d",
                  length(cl), length(unique(cl)), SIM_THRESH,
                  length(top_seeds)))
  for (s in top_seeds) {
    members <- names(cl)[cl == s]
    message(sprintf("  %-34s %3d terms, %5d cell types",
                    pw_pretty_label(s), length(members), sum(breadth[members])))
  }

  labels <- pw_pretty_label(top_seeds)
  map <- setNames(rep("", length(cl)), names(cl))
  for (i in seq_along(top_seeds)) map[cl == top_seeds[i]] <- labels[i]
  list(map = map, levels = unique(labels), clusters = cl,
       core = core, breadth = breadth, top_seeds = top_seeds)
}

pw_make_assign_categories <- function(catmap) {
  function(terms) {
    out <- unname(catmap$map[terms])
    out[is.na(out)] <- ""
    factor(out, levels = c("", catmap$levels))
  }
}
