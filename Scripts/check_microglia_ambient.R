suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

source("Scripts/Functions/paths.R")

DATA_ROOT  <- get_data_root()
OUT_DIR    <- file.path("Analysis", "ambient_check")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

CELLTYPE_COLUMN <- "CellOntology_Name"
GROUP_COLUMN    <- "group"
AGE_COLUMN      <- "age"
SAMPLE_COLUMN   <- "orig.ident"

REGIONS <- list(
  Cerebellum  = c(myeloid = "Myeloid_Cerebellum",  reference = "Non-myeloid_Cerebellum"),
  Forebrain   = c(myeloid = "Myeloid_Forebrain",   reference = "Non-myeloid_Forebrain"),
  Hippocampus = c(myeloid = "Myeloid_Hippocampus", reference = "Non-myeloid_Hippocampus")
)

CANDIDATES <- c("Kcnj10", "Kcnj13", "Kcnj16", "Kcnj2", "Kcnj9",
                "Atp1a3", "Chrnb2", "Trpm2", "Slc12a7")

PANELS <- list(
  astrocyte     = c("Aqp4", "Slc1a2", "Slc1a3", "Gja1", "Aldoc", "Clu",
                    "Ntsr2", "Gfap", "Slc6a11", "Mlc1"),
  neuron        = c("Snap25", "Syt1", "Rbfox3", "Meg3", "Nrgn", "Camk2a",
                    "Syp", "Stmn2", "Gabra6", "Cbln3"),
  oligodendro   = c("Plp1", "Mbp", "Mog", "Cnp", "Mal", "Mobp"),
  ependymal     = c("Ttr", "Folr1", "Prlr", "Enpp2", "Tmem212", "Hdc"),
  microglia     = c("Cx3cr1", "P2ry12", "Tmem119", "Hexb", "Csf1r", "Sall1",
                    "Ctss", "Siglech", "Olfml3", "C1qa", "C1qb", "Trem2")
)
AMBIENT_PANELS <- c("astrocyte", "neuron", "oligodendro", "ependymal")

get_counts <- function(obj) {
  DefaultAssay(obj) <- "RNA"
  if (inherits(obj[["RNA"]], "Assay5")) {
    obj[["RNA"]] <- tryCatch(JoinLayers(obj[["RNA"]]), error = function(e) obj[["RNA"]])
  }
  GetAssayData(obj, assay = "RNA", layer = "counts")
}

microglia_cells <- function(meta) {
  lab <- tolower(as.character(meta[[CELLTYPE_COLUMN]]))
  grepl("microglia", lab, fixed = TRUE)
}

load_tissue <- function(tissue) {
  path <- file.path(DATA_ROOT, tissue, "AnnotatedObject_cleaned_wAgeGroup.rds")
  if (!file.exists(path)) {
    message("  MISSING: ", path)
    return(NULL)
  }
  message("  reading ", path)
  obj <- readRDS(path)

  if (!"RNA" %in% Assays(obj)) {
    message("  no RNA assay in ", tissue, "; assays present: ",
            paste(Assays(obj), collapse = ", "))
    rm(obj); gc(verbose = FALSE)
    return(NULL)
  }
  if (DefaultAssay(obj) != "RNA") {
    message("  default assay was '", DefaultAssay(obj), "', switching to RNA")
  }
  DefaultAssay(obj) <- "RNA"

  obj <- DietSeurat(obj, assays = "RNA")
  out <- list(counts = get_counts(obj), meta = obj@meta.data)
  rm(obj); gc(verbose = FALSE)
  out
}

panel_cpm_per_sample <- function(counts, meta, genes, samples) {
  genes <- intersect(genes, rownames(counts))
  if (length(genes) == 0) return(setNames(rep(NA_real_, length(unique(samples))),
                                          unique(samples)))
  lib    <- Matrix::colSums(counts)
  panel  <- Matrix::colSums(counts[genes, , drop = FALSE])
  tapply(seq_along(samples), samples, function(idx) {
    1e6 * sum(panel[idx]) / sum(lib[idx])
  })
}

ambient_score_per_cell <- function(counts) {
  genes <- intersect(unlist(PANELS[AMBIENT_PANELS], use.names = FALSE),
                     rownames(counts))
  lib   <- Matrix::colSums(counts)
  amb   <- Matrix::colSums(counts[genes, , drop = FALSE])
  ifelse(lib > 0, 1e4 * amb / lib, NA_real_)
}

fmt <- function(x, d = 3) formatC(x, format = "f", digits = d)

report      <- character(0)
say <- function(...) {
  line <- paste0(...)
  message(line)
  report <<- c(report, line)
}

t1_rows <- list(); t2_rows <- list(); t3_rows <- list(); t4_rows <- list()

say("================================================================")
say("Ambient check for the Glia-cluster potassium result")
say("data root: ", DATA_ROOT)
say("run: ", format(Sys.time(), "%Y-%m-%d %H:%M"))
say("================================================================")

for (region in names(REGIONS)) {

  myeloid_tissue   <- REGIONS[[region]][["myeloid"]]
  reference_tissue <- REGIONS[[region]][["reference"]]

  say("")
  say("### ", region, "  (", myeloid_tissue, " vs ", reference_tissue, ")")

  mye <- load_tissue(myeloid_tissue)
  if (is.null(mye)) next

  keep <- microglia_cells(mye$meta)
  say("  microglia: ", sum(keep), " of ", nrow(mye$meta), " cells")
  if (sum(keep) == 0) { rm(mye); gc(verbose = FALSE); next }

  counts <- mye$counts[, keep, drop = FALSE]
  meta   <- mye$meta[keep, , drop = FALSE]
  rm(mye); gc(verbose = FALSE)

  samples <- as.character(meta[[SAMPLE_COLUMN]])

  design <- unique(data.frame(
    sample_id = samples,
    group     = as.character(meta[[GROUP_COLUMN]]),
    age       = as.character(meta[[AGE_COLUMN]]),
    stringsAsFactors = FALSE
  ))
  design <- design[order(design$group, design$sample_id), ]
  design$n_cells <- as.integer(table(samples)[design$sample_id])

  say("  animals: ", paste(sprintf("%s(%s,age %s,n=%d)", design$sample_id,
                                   design$group, design$age, design$n_cells),
                           collapse = "  "))

  for (panel in names(PANELS)) {
    cpm <- panel_cpm_per_sample(counts, meta, PANELS[[panel]], samples)
    t1_rows[[length(t1_rows) + 1]] <- data.frame(
      region    = region,
      tissue    = myeloid_tissue,
      panel     = panel,
      sample_id = design$sample_id,
      group     = design$group,
      age       = design$age,
      n_cells   = design$n_cells,
      cpm       = as.numeric(cpm[design$sample_id]),
      stringsAsFactors = FALSE
    )
  }

  say("")
  say("  T1  panel CPM within microglia, per animal (mean by arm)")
  for (panel in names(PANELS)) {
    cpm <- panel_cpm_per_sample(counts, meta, PANELS[[panel]], samples)
    v   <- as.numeric(cpm[design$sample_id])
    hc  <- mean(v[design$group == "HC"],  na.rm = TRUE)
    lar <- mean(v[design$group == "LAR"], na.rm = TRUE)
    tag <- if (panel %in% AMBIENT_PANELS) "ambient " else "microglia"
    say(sprintf("      %-12s %s  HC %9.1f   LAR %9.1f   LAR/HC %5.2f",
                panel, tag, hc, lar, lar / hc))
  }
  say("      -> under H2 the four ambient panels rise together in LAR while")
  say("         the microglia panel does not. Under H1 none of them moves.")

  amb_cell <- ambient_score_per_cell(counts)
  amb_samp <- tapply(amb_cell, samples, mean, na.rm = TRUE)
  design$ambient_score <- as.numeric(amb_samp[design$sample_id])

  lib <- Matrix::colSums(counts)
  present <- intersect(CANDIDATES, rownames(counts))
  missing <- setdiff(CANDIDATES, rownames(counts))
  if (length(missing)) say("  not in this object: ", paste(missing, collapse = ", "))

  say("")
  say("  T3  candidate logCPM ~ group (+ age) (+ ambient score)")
  say(sprintf("      %-9s %10s %10s %9s %9s", "gene", "beta_LAR", "beta_LAR", "p", "p"))
  say(sprintf("      %-9s %10s %10s %9s %9s", "",     "unadj",    "+ambient", "unadj", "+amb"))

  for (g in present) {
    gc_counts <- counts[g, ]
    cpm <- tapply(seq_along(samples), samples,
                  function(idx) 1e6 * sum(gc_counts[idx]) / sum(lib[idx]))
    design$logcpm <- log2(as.numeric(cpm[design$sample_id]) + 1)

    blockable <- length(unique(design$age)) > 1 &&
      all(table(design$group, design$age) > 0)
    f0 <- if (blockable) logcpm ~ group + age else logcpm ~ group
    f1 <- if (blockable) logcpm ~ group + age + ambient_score else logcpm ~ group + ambient_score

    grab <- function(fit) {
      co <- tryCatch(summary(fit)$coefficients, error = function(e) NULL)
      i  <- grep("^groupLAR", rownames(co))
      if (is.null(co) || length(i) == 0) return(c(NA_real_, NA_real_))
      c(co[i[1], 1], co[i[1], 4])
    }
    m0 <- tryCatch(lm(f0, data = design), error = function(e) NULL)
    m1 <- tryCatch(lm(f1, data = design), error = function(e) NULL)
    a <- if (is.null(m0)) c(NA, NA) else grab(m0)
    b <- if (is.null(m1)) c(NA, NA) else grab(m1)

    say(sprintf("      %-9s %10s %10s %9s %9s", g,
                fmt(a[1], 3), fmt(b[1], 3), fmt(a[2], 4), fmt(b[2], 4)))

    t3_rows[[length(t3_rows) + 1]] <- data.frame(
      region = region, tissue = myeloid_tissue, gene = g,
      age_blocked = blockable,
      beta_LAR_unadj = a[1], p_unadj = a[2],
      beta_LAR_ambadj = b[1], p_ambadj = b[2],
      residual_df_ambadj = if (is.null(m1)) NA_integer_ else df.residual(m1),
      stringsAsFactors = FALSE
    )
  }
  say("      residual df after the covariate is 3-4. The coefficient shrinking")
  say("      toward zero is the signal; the p-value is not worth much here.")

  say("")
  say("  T4  ambient score (per 10k UMI) in microglia where the gene is")
  say("      detected vs not, with median nCount as the depth control")
  say(sprintf("      %-9s %7s %9s %9s %9s %9s", "gene", "pct_det",
              "amb_det", "amb_not", "nC_det", "nC_not"))

  nCount <- if ("nCount_RNA" %in% colnames(meta)) meta$nCount_RNA else lib

  for (g in present) {
    det <- counts[g, ] > 0
    if (sum(det) < 10 || sum(!det) < 10) next
    row <- data.frame(
      region = region, tissue = myeloid_tissue, gene = g,
      n_cells = length(det), pct_detected = 100 * mean(det),
      ambient_detected = mean(amb_cell[det],  na.rm = TRUE),
      ambient_not      = mean(amb_cell[!det], na.rm = TRUE),
      ncount_detected  = median(nCount[det]),
      ncount_not       = median(nCount[!det]),
      stringsAsFactors = FALSE
    )
    t4_rows[[length(t4_rows) + 1]] <- row
    say(sprintf("      %-9s %6.1f%% %9.1f %9.1f %9.0f %9.0f", g,
                row$pct_detected, row$ambient_detected, row$ambient_not,
                row$ncount_detected, row$ncount_not))
  }
  say("      a gene detected preferentially in high-ambient cells, with the")
  say("      depth columns comparable, is the ambient signature.")

  rm(counts, meta, amb_cell, lib); gc(verbose = FALSE)

  ref <- load_tissue(reference_tissue)
  if (is.null(ref)) {
    say("  T2  skipped, no reference object for ", region)
    next
  }

  ref_counts <- ref$counts
  ref_meta   <- ref$meta
  rm(ref); gc(verbose = FALSE)

  ref_lib <- Matrix::colSums(ref_counts)
  ct      <- as.character(ref_meta[[CELLTYPE_COLUMN]])
  present_ref <- intersect(CANDIDATES, rownames(ref_counts))

  say("")
  say("  T2  candidate CPM by cell type in ", reference_tissue,
      "  (ratio = that cell type / microglia in the same object)")

  for (g in present_ref) {
    gv  <- ref_counts[g, ]
    cpm <- tapply(seq_along(ct), ct, function(idx) 1e6 * sum(gv[idx]) / sum(ref_lib[idx]))
    det <- tapply(seq_along(ct), ct, function(idx) 100 * mean(gv[idx] > 0))
    mg  <- names(cpm)[grepl("microglia", tolower(names(cpm)), fixed = TRUE)]
    mg_cpm <- if (length(mg)) mean(cpm[mg], na.rm = TRUE) else NA_real_

    for (k in names(cpm)) {
      t2_rows[[length(t2_rows) + 1]] <- data.frame(
        region = region, reference_tissue = reference_tissue, gene = g,
        celltype = k, n_cells = sum(ct == k),
        cpm = as.numeric(cpm[k]), pct_detected = as.numeric(det[k]),
        microglia_cpm = mg_cpm,
        ratio_to_microglia = as.numeric(cpm[k]) / mg_cpm,
        stringsAsFactors = FALSE
      )
    }
    top <- sort(cpm, decreasing = TRUE)
    top <- top[seq_len(min(3, length(top)))]
    say(sprintf("      %-9s microglia %8.1f  |  top: %s", g, mg_cpm,
                paste(sprintf("%s %.1f (x%.1f)", names(top), top, top / mg_cpm),
                      collapse = "   ")))
  }
  say("      a candidate many-fold higher in astrocytes, neurons or choroid")
  say("      plexus than in the microglia of the same region can reach the")
  say("      sorted microglia as ambient; one that peaks in microglia cannot.")

  rm(ref_counts, ref_meta, ref_lib); gc(verbose = FALSE)
}

write_rows <- function(rows, file) {
  if (length(rows) == 0) { message("  nothing to write for ", file); return(invisible()) }
  df <- do.call(rbind, rows)
  write.csv(df, file.path(OUT_DIR, file), row.names = FALSE)
  message("  wrote ", file.path(OUT_DIR, file), "  (", nrow(df), " rows)")
}

say("")
say("================================================================")
say("T5  the dissociation to look for")
say("  Kcnj2 (Kir2.1) IS a microglial channel; Kcnj10 (Kir4.1) is astrocytic,")
say("  Kcnj13 (Kir7.1) choroid plexus, Atp1a3 and Chrnb2 neuronal.")
say("  If Kcnj2 keeps its flight effect after the ambient covariate (T3) and")
say("  is not enriched in high-ambient cells (T4) while the others lose theirs,")
say("  the term is carried by contamination and should not be reported as a")
say("  microglial potassium programme.")
say("  If ALL of them hold up and the ambient panels (T1) are flat between")
say("  arms, the result stands and can be reported as it is.")
say("================================================================")

write_rows(t1_rows, "ambient_per_sample.csv")
write_rows(t2_rows, "candidate_reference.csv")
write_rows(t3_rows, "candidate_models.csv")
write_rows(t4_rows, "candidate_singlecell.csv")

writeLines(report, file.path(OUT_DIR, "ambient_check_report.txt"))
message("  wrote ", file.path(OUT_DIR, "ambient_check_report.txt"))
