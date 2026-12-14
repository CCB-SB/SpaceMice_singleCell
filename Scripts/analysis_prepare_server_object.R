suppressPackageStartupMessages({
  library(Seurat)
  library(reticulate)
  library(Matrix)
})

if (length(snakemake@log) > 0) {
  .log_con <- file(snakemake@log[[1]], open = "wt")
  sink(.log_con, type = "output")
  sink(.log_con, type = "message")
}

object_file   <- snakemake@input[["object"]]
out_h5ad      <- snakemake@output[["h5ad"]]
out_rds       <- snakemake@output[["rds"]]
out_metadata  <- snakemake@output[["metadata"]]
out_hvg       <- snakemake@output[["hvg"]]

tissue        <- snakemake@wildcards[["Tissue"]]
rds_compress  <- snakemake@params[["rds_compress"]]
meta_cols     <- unlist(snakemake@params[["meta_cols"]], use.names = FALSE)

python_bin <- local({
  prefix <- Sys.getenv("CONDA_PREFIX", unset = "")
  candidate <- if (nzchar(prefix)) file.path(prefix, "bin", "python") else ""
  if (nzchar(candidate) && file.exists(candidate)) candidate else Sys.which("python")
})
message("Python: ", python_bin)

local({
  prefix <- dirname(dirname(python_bin))
  if (!nzchar(prefix) || !dir.exists(file.path(prefix, "lib"))) return(invisible())
  if (length(Sys.glob(file.path(prefix, "lib", "libpython*.so*"))) == 0) {
    version <- basename(Sys.glob(file.path(prefix, "lib", "python3.*"))[1])
    stop("No shared libpython under ", file.path(prefix, "lib"),
         " (interpreter: ", if (is.na(version)) "unknown" else version, ").\n",
         "reticulate can only bind to a python built with --enable-shared.\n",
         "Pin a python build that ships libpython*.so in envs/server_export.yml ",
         "(3.14 does, 3.15 does not), then rebuild the environment:\n",
         "  snakemake --use-conda --conda-create-envs-only server_all",
         call. = FALSE)
  }
})

use_python(python_bin, required = TRUE)
anndata      <- import("anndata")
scipy_sparse <- import("scipy.sparse")

for (path in c(out_h5ad, out_rds, out_metadata, out_hvg)) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
}

message("== ", tissue, " ==")
message("Object: ", object_file)

seu <- readRDS(object_file)
DefaultAssay(seu) <- "RNA"
message("Loaded: ", ncol(seu), " cells x ", nrow(seu), " genes")

present <- intersect(meta_cols, colnames(seu@meta.data))
missing <- setdiff(meta_cols, colnames(seu@meta.data))
if (length(missing) > 0) {
  warning("Requested metadata columns absent from ", tissue, ": ",
          paste(missing, collapse = ", "), call. = FALSE, immediate. = TRUE)
}
seu@meta.data <- seu@meta.data[, present, drop = FALSE]

if ("age" %in% colnames(seu@meta.data)) {
  age <- seu@meta.data$age
  if (is.factor(age)) age <- as.character(age)
  before <- sort(unique(age))
  age[age == 4] <- if (is.character(age)) "3" else 3
  age[age == 9] <- if (is.character(age)) "8" else 8
  if (any(is.na(age)) && !any(is.na(seu@meta.data$age))) {
    stop("Age recoding introduced NAs in ", tissue,
         " -- unexpected age column type: ", class(seu@meta.data$age)[1])
  }
  seu@meta.data$age <- age
  message("Age   : ", paste(before, collapse = "/"), " -> ",
          paste(sort(unique(age)), collapse = "/"), " months")
}

norm_data  <- GetAssayData(seu, layer = "data")
gene_names <- rownames(norm_data)
cell_names <- colnames(norm_data)

norm_csc <- as(t(norm_data), "CsparseMatrix")
sp_X <- scipy_sparse$csc_matrix(
  tuple(norm_csc@x, norm_csc@i, norm_csc@p),
  shape = tuple(nrow(norm_csc), ncol(norm_csc))
)

umap_key <- Filter(function(n) grepl("umap", n, ignore.case = TRUE),
                   names(seu@reductions))[1]
if (!is.na(umap_key)) {
  obsm_list <- list(X_umap = unname(seu@reductions[[umap_key]]@cell.embeddings))
  message("UMAP  : reduction '", umap_key, "' -> obsm['X_umap']")
} else {
  obsm_list <- list()
  warning("No UMAP reduction in ", tissue, " -- obsm will be empty. Present: ",
          paste(names(seu@reductions), collapse = ", "),
          call. = FALSE, immediate. = TRUE)
}

ad <- anndata$AnnData(
  X    = sp_X,
  obs  = seu@meta.data,
  var  = data.frame(row.names = gene_names),
  obsm = if (length(obsm_list) > 0) obsm_list else NULL
)
ad$write_h5ad(out_h5ad)

verification <- tryCatch({
  reticulate::py$`_h5ad_path` <- out_h5ad
  reticulate::py_run_string(paste(
    "import h5py as _h5py",
    "with _h5py.File(_h5ad_path, 'r') as _f:",
    "    _obsm_keys = sorted(_f['obsm'].keys()) if 'obsm' in _f else []",
    "    _x_encoding = str(dict(_f['X'].attrs).get('encoding-type', 'array')) if 'X' in _f else 'missing'",
    sep = "\n"))
  list(keys     = as.character(reticulate::py$`_obsm_keys`),
       encoding = as.character(reticulate::py$`_x_encoding`))
}, error = function(e) {
  warning("Could not verify ", out_h5ad, ": ", conditionMessage(e),
          call. = FALSE, immediate. = TRUE)
  NULL
})

if (is.null(verification)) {
  message("h5ad  : ", length(cell_names), " cells x ", length(gene_names),
          " genes | NOT VERIFIED | ",
          round(file.info(out_h5ad)$size / 1024^2), " MB")
} else {
  if (length(obsm_list) > 0 && !("X_umap" %in% verification$keys)) {
    stop("obsm['X_umap'] is not in ", out_h5ad,
         " -- keys present: ",
         if (length(verification$keys) > 0)
           paste(verification$keys, collapse = ", ") else "none")
  }
  if (!grepl("matrix$", verification$encoding)) {
    warning("X in ", out_h5ad, " was written as '", verification$encoding,
            "', not sparse", call. = FALSE, immediate. = TRUE)
  }
  message("h5ad  : ", length(cell_names), " cells x ", length(gene_names), " genes",
          " | X=", verification$encoding,
          " | obsm=", if (length(verification$keys) > 0)
                        paste(verification$keys, collapse = ",") else "none",
          " | ", round(file.info(out_h5ad)$size / 1024^2), " MB")
}

rm(norm_data, norm_csc, sp_X, ad)
invisible(gc(verbose = FALSE))

seu_small <- DietSeurat(
  seu,
  assays    = DefaultAssay(seu),
  dimreducs = NULL,
  graphs    = NULL,
  misc      = FALSE
)

for (assay in Assays(seu_small)) {
  tryCatch({ seu_small[[assay]]@scale.data <- matrix() }, error = function(e) NULL)
  tryCatch({
    if ("scale.data" %in% SeuratObject::Layers(seu_small[[assay]])) {
      suppressWarnings(seu_small[[assay]]$scale.data <- NULL)
    }
  }, error = function(e) NULL)
}

message("rds   : ", round(as.numeric(object.size(seu)) / 1024^3, 2), " GB -> ",
        round(as.numeric(object.size(seu_small)) / 1024^3, 2), " GB in memory; ",
        "writing with compress=", rds_compress)
saveRDS(seu_small, out_rds, compress = rds_compress)
message("rds   : ", round(file.info(out_rds)$size / 1024^2), " MB on disk")
rm(seu_small)
invisible(gc(verbose = FALSE))

sample_level_meta <- function(meta, sample_col) {
  is_sample_level <- sapply(colnames(meta), function(col) {
    n_vals <- tapply(meta[[col]], meta[[sample_col]], function(x) length(unique(x)))
    all(n_vals == 1)
  })

  core <- c("sample", "orig.ident", "group", "age", "tissue", "plate", "pool", "num")

  drop_pat <- paste(
    c("seurat_clusters", "^UMAP", "^umap", "^PC_", "nCount_", "nFeature_",
      "percent\\.", "CellOntology", "prediction\\.score", "predicted\\.",
      "doublet", "S\\.Score", "G2M\\.Score", "Phase"),
    collapse = "|"
  )

  keep <- union(names(which(is_sample_level)), intersect(core, colnames(meta)))
  keep <- keep[!grepl(drop_pat, keep, perl = TRUE)]
  unique(meta[, keep, drop = FALSE])
}

meta       <- seu@meta.data
candidates <- c("sample", "orig.ident", "SampleID", "Sample",
                "sample_id", "sampleID", "SampleName")
sample_col <- Filter(function(c) c %in% colnames(meta), candidates)[1]
if (is.na(sample_col)) {
  stop("No sample column in ", tissue, ". Columns present: ",
       paste(colnames(meta), collapse = ", "))
}
smeta <- sample_level_meta(meta, sample_col)
smeta <- smeta[order(smeta[[sample_col]]), , drop = FALSE]
write.csv(smeta, out_metadata, row.names = FALSE)
message("meta  : ", nrow(smeta), " samples x ", ncol(smeta), " columns")

hvg_df <- tryCatch(HVFInfo(seu, method = "vst"),
          error = function(e) tryCatch(HVFInfo(seu, method = "disp"),
          error = function(e) tryCatch(HVFInfo(seu, method = "mvp"),
          error = function(e) {
            feat <- tryCatch(seu@assays[["RNA"]]@meta.features,
                     error = function(e) seu@assays[["RNA"]]@meta.data)
            if (is.null(feat) || nrow(feat) == 0) stop("no feature metadata")
            feat
          })))

variance_cols <- c("variance.standardized", "dispersion.scaled",
                   "variance", "dispersion")
has_stats <- any(variance_cols %in% colnames(hvg_df))
if (!has_stats || length(VariableFeatures(seu)) == 0) {
  message("HVG   : not stored in the object; running FindVariableFeatures")
  seu    <- FindVariableFeatures(seu, selection.method = "vst",
                                 nfeatures = 2000, verbose = FALSE)
  hvg_df <- HVFInfo(seu, method = "vst")
}

hvg_df$gene <- rownames(hvg_df)
vs_col <- Filter(function(c) c %in% colnames(hvg_df), variance_cols)[1]
vf     <- VariableFeatures(seu)

hvg_df$highly_variable      <- rownames(hvg_df) %in% vf
hvg_df$highly_variable_rank <- NA_integer_
if (!is.na(vs_col) && length(vf) > 0) {
  hvg_df$highly_variable_rank[hvg_df$highly_variable] <-
    rank(-hvg_df[[vs_col]][hvg_df$highly_variable])
}
write.csv(hvg_df, out_hvg)
message("HVG   : ", length(vf), " variable features, ranked on ", vs_col)

message("Done: ", tissue)
