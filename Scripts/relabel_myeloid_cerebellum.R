suppressPackageStartupMessages(library(Seurat))

TISSUE <- "Myeloid_Cerebellum"

DATA_ROOTS <- c(
  "/local/s8frgran/Space_Mice_SingleCell/data/data",
  "/home/friederike/Mounts/core4/local/s8frgran/Space_Mice_SingleCell/data/data"
)

TRUE_SAMPLE <- c(
  "1" = "Myeloid_Cerebellum-HC_1_10-Mouse_2-Pool_1",
  "2" = "Myeloid_Cerebellum-HC_1_10-Mouse_3-Pool_1",
  "3" = "Myeloid_Cerebellum-HC_1_10-Mouse_4-Pool_1",
  "4" = "Myeloid_Cerebellum-LAR_1_7-Mouse_1-Pool_1",
  "5" = "Myeloid_Cerebellum-LAR_1_7-Mouse_2-Pool_1",
  "6" = "Myeloid_Cerebellum-LAR_1_7-Mouse_3-Pool_1",
  "7" = "Myeloid_Cerebellum-LAR_1_7-Mouse_4-Pool_1"
)

EXPECTED_LABEL <- c(
  "1" = "Myeloid_Cerebellum-HC_1_10-Mouse_1-Pool_4",
  "2" = "Myeloid_Cerebellum-HC_1_10-Mouse_2-Pool_1",
  "3" = "Myeloid_Cerebellum-HC_1_10-Mouse_3-Pool_1",
  "4" = "Myeloid_Cerebellum-HC_1_10-Mouse_4-Pool_1",
  "5" = "Myeloid_Cerebellum-LAR_1_7-Mouse_1-Pool_1",
  "6" = "Myeloid_Cerebellum-LAR_1_7-Mouse_2-Pool_1",
  "7" = "Myeloid_Cerebellum-LAR_1_7-Mouse_3-Pool_1"
)

args  <- commandArgs(trailingOnly = TRUE)
apply_changes <- "--apply" %in% args
force <- "--force" %in% args

arm_of <- function(sample) ifelse(grepl("-LAR_", sample, fixed = TRUE), "LAR", "HC")

plate_of <- function(sample) sub("_([0-9]+)$", ".\\1", sub("^[^-]+-([^-]+)-.*$", "\\1", sample))
num_of   <- function(sample) sub("^.*-(Mouse_[0-9]+)-.*$", "\\1", sample)
pool_of  <- function(sample) sub("^.*-(Pool_[0-9]+)$", "\\1", sample)

path_of <- function(sample)
  file.path("/share/runs/space_mice_cellranger/results/cellranger", sample, "outs/")

age_of <- function(sample) {
  mouse <- as.integer(sub("^.*Mouse_(\\d+).*$", "\\1", sample))
  ifelse(mouse %% 2 == 1, 4L, 9L)
}

obj_file <- {
  cand <- file.path(DATA_ROOTS, TISSUE, "AnnotatedObject_cleaned_wAgeGroup.rds")
  hit  <- cand[file.exists(cand)]
  if (length(hit) == 0)
    stop("annotated object not found under: ", paste(DATA_ROOTS, collapse = ", "))
  hit[1]
}
backup_file <- file.path(dirname(obj_file),
                         "AnnotatedObject_cleaned_wAgeGroup.prerelabel.rds.bak")
tmp_file    <- file.path(dirname(obj_file), ".AnnotatedObject_relabel_tmp.rds")

message("object : ", obj_file)
message("backup : ", backup_file, if (apply_changes) "" else "   (dry run -- nothing written)")

seur <- readRDS(obj_file)
meta <- seur@meta.data

message("\nassays     : ", paste(names(seur@assays), collapse = ", "))
message("reductions : ", paste(names(seur@reductions), collapse = ", "))
if ("harmony" %in% tolower(names(seur@reductions)) && !force) {
  stop("this object carries a harmony reduction, so the embedding was computed with\n",
       "  `group` as a correction factor and one sample in the wrong arm. Relabelling\n",
       "  alone is not sufficient: re-integrate and re-annotate instead. Pass --force\n",
       "  only if you have decided the embedding does not need redoing.")
}

cells <- rownames(meta)
block <- ifelse(grepl("_[0-9]+$", cells), sub("^.*_([0-9]+)$", "\\1", cells), NA_character_)
if (any(is.na(block))) stop("some cell names carry no merge suffix; this map does not apply")

observed <- tapply(as.character(meta$orig.ident), block, function(x) unique(x))
if (any(lengths(observed) != 1))
  stop("at least one merge block carries more than one label; cells may be mixed.\n",
       "  Re-run Scripts/trace_cells_to_source_sample.R before relabelling.")
observed <- vapply(observed, identity, character(1))

if (!setequal(names(observed), names(EXPECTED_LABEL)))
  stop("expected blocks ", paste(names(EXPECTED_LABEL), collapse = ","),
       " but found ", paste(sort(names(observed)), collapse = ","))
mismatch <- names(EXPECTED_LABEL)[observed[names(EXPECTED_LABEL)] != EXPECTED_LABEL]
if (length(mismatch))
  stop("block(s) ", paste(mismatch, collapse = ", "), " do not carry the expected label.\n",
       "  This object has already been changed, or is not the one the map was built from.")

message("\nprecondition check passed: 7 blocks, labels as expected")

per_block_unique <- vapply(meta, function(col) {
  all(tapply(as.character(col), block, function(x) length(unique(x)) == 1))
}, logical(1))
varies <- vapply(meta, function(col) length(unique(as.character(col))) > 1, logical(1))
sample_level <- names(meta)[per_block_unique & varies]

DERIVED <- c("orig.ident", "sample", "group", "age",
             "plate", "pool", "num", "paths", "X")
age_group_cols <- grep("^age_group", names(meta), value = TRUE)
DERIVED <- c(DERIVED, age_group_cols)

df_cols <- grep("^DF\\.classifications", names(meta), value = TRUE)

undecided <- setdiff(sample_level, c(DERIVED, df_cols))

message("\nsample-level metadata columns (constant within a block, varying between):")
for (cl in sample_level)
  message("  ", cl,
          if (cl %in% DERIVED) "   [will be corrected]"
          else if (cl %in% df_cols) "   [left as is -- per-cell DoubletFinder result]"
          else "   [NOT handled -- see below]")
if (length(undecided)) {
  message("\n  The columns marked NOT handled also travel with the sample, and this script")
  message("  does not know how to derive them. Inspect them before applying:")
  for (cl in undecided) {
    vals <- tapply(as.character(meta[[cl]]), block, function(x) unique(x)[1])
    message("    ", cl, ": ", paste(sprintf("%s=%s", names(vals), vals), collapse = "  "))
  }
}

new_sample <- unname(TRUE_SAMPLE[block])
new_arm    <- arm_of(new_sample)
new_age    <- age_of(new_sample)

new_X <- NULL
if ("X" %in% names(meta)) {
  old_X <- as.integer(as.character(meta$X))
  per_block_X <- tapply(old_X, block, function(v) unique(v)[1])
  ordered_X <- per_block_X[as.character(sort(as.integer(names(per_block_X))))]
  if (!all(diff(ordered_X) == 1))
    stop("the `X` manifest indices are not contiguous in block order (",
         paste(ordered_X, collapse = ", "), ").\n",
         "  The off-by-one correction assumed below does not hold; inspect the manifest.")
  new_X <- old_X + 1L
}

message("\nproposed change, by block:")
message(sprintf("  %-6s %7s  %-42s -> %-42s", "block", "cells", "current label", "corrected label"))
for (b in names(TRUE_SAMPLE)) {
  n <- sum(block == b)
  message(sprintf("  %-6s %7d  %-42s -> %-42s", b, n,
                  sub("^Myeloid_Cerebellum-", "", EXPECTED_LABEL[[b]]),
                  sub("^Myeloid_Cerebellum-", "", TRUE_SAMPLE[[b]])))
}

design_table <- function(arm, age) {
  tb <- table(arm, age)
  paste(sprintf("%s/%s=%d", rep(rownames(tb), ncol(tb)),
                rep(colnames(tb), each = nrow(tb)), as.vector(tb)), collapse = "  ")
}
per_block_first <- !duplicated(block)
message("\nanimals per design cell")
message("  before: ", design_table(arm_of(as.character(meta$orig.ident))[per_block_first],
                                   age_of(as.character(meta$orig.ident))[per_block_first]))
message("  after : ", design_table(new_arm[per_block_first], new_age[per_block_first]))
message("\ncells per arm")
message("  before: HC ", sum(arm_of(as.character(meta$orig.ident)) == "HC"),
        " | LAR ", sum(arm_of(as.character(meta$orig.ident)) == "LAR"))
message("  after : HC ", sum(new_arm == "HC"), " | LAR ", sum(new_arm == "LAR"))

proposed <- list(orig.ident = new_sample, sample = new_sample, group = new_arm,
                 age = as.character(new_age), plate = plate_of(new_sample),
                 num = num_of(new_sample), pool = pool_of(new_sample),
                 paths = path_of(new_sample))
for (cl in age_group_cols) proposed[[cl]] <- paste0(new_arm, "_", new_age)
if (!is.null(new_X)) proposed$X <- as.character(new_X)

message("\ncorrected columns, by block (old -> new; '=' means unchanged):")
blocks_sorted <- as.character(sort(as.integer(names(TRUE_SAMPLE))))
for (cl in names(proposed)) {
  if (!cl %in% names(meta)) next
  old_b <- tapply(as.character(meta[[cl]]), block, function(x) unique(x)[1])
  new_b <- tapply(as.character(proposed[[cl]]), block, function(x) unique(x)[1])
  changed <- sum(old_b[blocks_sorted] != new_b[blocks_sorted])
  message(sprintf("\n  %s  (%d of %d blocks change)", cl, changed, length(blocks_sorted)))
  for (b in blocks_sorted) {
    o <- old_b[[b]]; n <- new_b[[b]]
    if (cl == "paths") { o <- basename(dirname(o)); n <- basename(dirname(n)) }
    message(sprintf("    %-3s %-44s %s", b, o, if (identical(o, n)) "=" else paste("->", n)))
  }
}

if (!apply_changes) {
  message("\nDry run. Nothing written.")
  message("Re-run with --apply to replace the object in place, keeping the original as")
  message("  ", basename(backup_file))
  quit(status = 0)
}

if (file.exists(backup_file))
  stop("a backup already exists:\n  ", backup_file,
       "\n  That means this object has been relabelled before. Refusing to overwrite\n",
       "  the original. Move or delete the backup deliberately if you mean to redo it.")

if (length(undecided))
  message("\nNOTE: applying anyway; the unhandled columns above are left as they are.")

set_like <- function(obj, column, value) {
  old <- obj@meta.data[[column]]
  value <- if (is.factor(old)) factor(as.character(value))
           else if (is.integer(old)) as.integer(value)
           else if (is.numeric(old)) as.numeric(value)
           else as.character(value)
  obj[[column]] <- value
  obj
}

seur$orig.ident <- new_sample
Idents(seur)    <- "orig.ident"
if ("sample" %in% names(meta)) seur <- set_like(seur, "sample", new_sample)
if ("group"  %in% names(meta)) seur <- set_like(seur, "group",  new_arm)
if ("age"    %in% names(meta)) seur <- set_like(seur, "age",    new_age)
if ("plate"  %in% names(meta)) seur <- set_like(seur, "plate",  plate_of(new_sample))
if ("num"    %in% names(meta)) seur <- set_like(seur, "num",    num_of(new_sample))
if ("pool"   %in% names(meta)) seur <- set_like(seur, "pool",   pool_of(new_sample))
if ("paths"  %in% names(meta)) seur <- set_like(seur, "paths",  path_of(new_sample))
if (!is.null(new_X))           seur <- set_like(seur, "X",      new_X)
for (cl in age_group_cols) seur <- set_like(seur, cl, paste0(new_arm, "_", new_age))

stopifnot(identical(rownames(seur@meta.data), cells))

saveRDS(seur, tmp_file)
if (!file.exists(tmp_file) || file.size(tmp_file) == 0)
  stop("writing the corrected object failed; the original is untouched")

if (!file.rename(obj_file, backup_file))
  stop("could not move the original to:\n  ", backup_file,
       "\n  The original is untouched and the corrected object is at\n  ", tmp_file)

if (!file.rename(tmp_file, obj_file)) {
  file.rename(backup_file, obj_file)
  stop("could not move the corrected object into place; the original was restored.\n",
       "  The corrected object is at ", tmp_file)
}

message("\nrelabelled in place: ", obj_file)
message("original kept as   : ", backup_file)
message("\nTo undo:")
message("  mv '", backup_file, "' '", obj_file, "'")
message("\nNow re-run the pipeline for ", TISSUE, ": DEG, pathways, and")
message("Analysis/cell_counts_per_sample.csv, which still carries the old labels")
message("and feeds Table 1.")
