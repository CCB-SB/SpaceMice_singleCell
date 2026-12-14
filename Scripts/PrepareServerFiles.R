suppressPackageStartupMessages({
  library(Seurat)
  library(reticulate)
  library(dplyr)
  library(Matrix)
})

source("Scripts/Functions/paths.R")

RAW_DIR     <- get_data_root()
RESULTS_DIR <- "Results"
OUT_DIR     <- Sys.getenv(
  "SPACE_MICE_SERVER_OUT",
  unset = "/local/s8frgran/Space_Mice_SingleCell/Revision_Pipeline/ServerFiles_Updated"
)

PYTHON_BIN <- local({
  has_anndata <- function(env_dir) {
    py  <- file.path(env_dir, "bin", "python")
    pkg <- Sys.glob(file.path(env_dir, "lib", "python*", "site-packages", "anndata"))
    file.exists(py) && length(pkg) > 0
  }
  cp <- Sys.getenv("CONDA_PREFIX")
  if (nchar(cp) > 0 && has_anndata(cp))
    return(file.path(cp, "bin", "python"))
  envs <- list.dirs(".snakemake/conda", recursive = FALSE, full.names = TRUE)
  for (env in envs) {
    if (has_anndata(env)) return(file.path(env, "bin", "python"))
  }
  Sys.which("python")
})
message("Python: ", PYTHON_BIN)

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
use_python(PYTHON_BIN, required = TRUE)
anndata       <- import("anndata")
scipy_sparse  <- import("scipy.sparse")

tissue_names <- c(
  "BAT", "Blood", "Bone", "Diaphragm", "Eye", "GAT",
  "Heart_Atria", "Heart_Ventricles", "Large_Intestine", "Limb_Muscle",
  "Lung", "Marrow", "MAT", "Myeloid_Cerebellum", "Myeloid_Forebrain",
  "Myeloid_Hippocampus", "Non-myeloid_Hippocampus", "Non-myeloid_Cerebellum",
  "Non-myeloid_Forebrain", "Pancreas", "SCAT", "Skeletal_Stem_Cells", "Liver"
)

META_COLS <- c("sample", "CellOntology_Name", "CellOntology_ID", "Overview_CellID",
               "percent.mt", "nCount_RNA", "nFeature_RNA",
               "group", "plate", "pool", "age", "num", "tissue")

message("Tissues: ", length(tissue_names))
message("Raw RDS: ", RAW_DIR)
message("Output:  ", OUT_DIR)
message()

sample_level_meta <- function(meta, sample_col) {
  n_samples <- length(unique(meta[[sample_col]]))
  is_sample_level <- sapply(colnames(meta), function(col) {
    n_vals <- tapply(meta[[col]], meta[[sample_col]], function(x) length(unique(x)))
    all(n_vals == 1)
  })
  core <- c("sample", "orig.ident", "group", "age", "tissue",
            "plate", "pool", "num")
  drop_pat <- "seurat_clusters|^UMAP|^umap|^PC_|nCount_|nFeature_|percent\\.|
               CellOntology|prediction\\.score|predicted\\.|doublet|S\\.Score|
               G2M\\.Score|Phase"
  keep <- union(names(which(is_sample_level)), intersect(core, colnames(meta)))
  keep <- keep[!grepl(drop_pat, keep, perl = TRUE)]
  unique(meta[, keep, drop = FALSE])
}

for (i in seq_along(tissue_names)) {
  tname <- tissue_names[i]
  rds   <- file.path(RAW_DIR, tname, "AnnotatedObject_cleaned_wAgeGroup.rds")
  message("── [", i, "/", length(tissue_names), "] ", tname)

  if (!file.exists(rds)) {
    message("  SKIP — RDS not found: ", rds); next }
  seu <- tryCatch(readRDS(rds), error = function(e) {
    message("  SKIP — could not read RDS: ", e$message); NULL })
  if (is.null(seu)) next
  DefaultAssay(seu) <- "RNA"

  seu@meta.data <- seu@meta.data[, intersect(META_COLS, colnames(seu@meta.data)), drop = FALSE]
  if ("age" %in% colnames(seu@meta.data)) {
    seu@meta.data$age[seu@meta.data$age == 4] <- 3
    seu@meta.data$age[seu@meta.data$age == 9] <- 8
  }

  out_h5ad <- file.path(OUT_DIR, paste0(tname, "__AnnotatedObject.h5ad"))
  if (!file.exists(out_h5ad)) {
    tryCatch({
      norm_data  <- GetAssayData(seu, layer = "data")
      gene_names <- rownames(norm_data)
      cell_names <- colnames(norm_data)

      norm_t   <- t(norm_data)
      norm_csc <- as(norm_t, "CsparseMatrix")
      sp_X <- scipy_sparse$csc_matrix(
        tuple(norm_csc@x, norm_csc@i, norm_csc@p),
        shape = tuple(nrow(norm_csc), ncol(norm_csc))
      )

      umap_key <- Filter(function(n) grepl("umap", n, ignore.case = TRUE),
                         names(seu@reductions))[1]
      if (!is.na(umap_key)) {
        umap_coords <- unname(seu@reductions[[umap_key]]@cell.embeddings)
        obsm_list   <- list(X_umap = umap_coords)
        message("  UMAP : reduction '", umap_key, "' → obsm['X_umap']")
      } else {
        obsm_list <- list()
        message("  UMAP : no UMAP reduction found (available: ",
                paste(names(seu@reductions), collapse = ", "), ")")
      }

      ad <- anndata$AnnData(
        X    = sp_X,
        obs  = seu@meta.data,
        var  = data.frame(row.names = gene_names),
        obsm = obsm_list
      )

      ad$write_h5ad(out_h5ad)
      check     <- anndata$read_h5ad(out_h5ad)
      has_umap  <- "X_umap" %in% names(check$obsm)
      is_sparse <- tryCatch(scipy_sparse$issparse(check$X), error = function(e) NA)
      fsize_mb  <- round(file.info(out_h5ad)$size / 1024^2)
      message("  h5ad : ", length(cell_names), " cells × ", length(gene_names), " genes",
              " | sparse=", is_sparse,
              " | X_umap=", has_umap,
              " | ", fsize_mb, " MB → ", basename(out_h5ad))
      rm(norm_data, ad, check)
    }, error = function(e) message("  ERROR h5ad: ", e$message))
  } else {
    message("  h5ad : exists, skipping")
  }

  deg_src <- file.path(RESULTS_DIR, tname, "DEGs",
                       "de_wilcox_for_CellOntology_Name_FCandP_filtered.csv")
  out_deg <- file.path(OUT_DIR,
                       paste0(tname, "__de_wilcox_for_CellOntology_Name_FCandP_filtered.csv"))
  if (file.exists(deg_src)) {
    tryCatch({
      degs <- read.csv(deg_src, check.names = FALSE)
      degs[["Unnamed: 0"]] <- NULL

      degs$contrast     <- dplyr::recode(as.character(degs$contrast),
                                         "group_4vsgroup_9" = "Age3vsAge8")
      degs$subset_group <- dplyr::recode(as.character(degs$subset_group),
                                         "4" = "3", "9" = "8")

      degs$comparison <- mapply(function(ct, sg) {
        sg <- as.character(sg)
        if (is.na(sg) || sg %in% c("NA", "")) return("SP_All")
        if (grepl("HCvsLAR",         ct, fixed = TRUE) && sg == "3")   return("SPY")
        if (grepl("HCvsLAR",         ct, fixed = TRUE) && sg == "8")   return("SPO")
        if (ct == "Age3vsAge8" && sg == "HC")  return("AGE")
        if (ct == "Age3vsAge8" && sg == "LAR") return("AGS")
        return(NA_character_)
      }, degs$contrast, degs$subset_group)

      degs$age_group <- mapply(function(ct, sg) {
        sg <- as.character(sg)
        if (is.na(sg) || sg %in% c("NA", "")) return("all")
        if (grepl("HCvsLAR", ct, fixed = TRUE) && sg == "3") return("young")
        if (grepl("HCvsLAR", ct, fixed = TRUE) && sg == "8") return("mature")
        return(NA_character_)
      }, degs$contrast, degs$subset_group)

      keep <- intersect(c("gene", "celltype", "contrast", "subset_group",
                          "comparison", "age_group",
                          "avg_log2FC", "p_val_adj", "pct.1", "pct.2", "category"),
                        colnames(degs))
      write.csv(degs[, keep], out_deg, row.names = FALSE)
      message("  DEGs : ", nrow(degs), " rows, comparison labels remapped")
    }, error = function(e) message("  ERROR DEGs: ", e$message))
  } else {
    message("  DEGs : NOT FOUND — ", deg_src)
  }

  out_meta <- file.path(OUT_DIR, paste0(tname, "_metadata.csv"))
  tryCatch({
    meta <- seu@meta.data
    candidates <- c("sample", "orig.ident", "SampleID", "Sample",
                    "sample_id", "sampleID", "SampleName")
    sample_col <- Filter(function(c) c %in% colnames(meta), candidates)[1]
    if (!is.na(sample_col)) {
      smeta <- sample_level_meta(meta, sample_col)
      smeta <- smeta[order(smeta[[sample_col]]), ]
      write.csv(smeta, out_meta, row.names = FALSE)
      message("  meta : ", nrow(smeta), " samples × ", ncol(smeta), " cols")
    } else {
      message("  meta : no sample column found. Available columns: ",
              paste(colnames(meta), collapse = ", "))
    }
  }, error = function(e) message("  ERROR meta: ", e$message))

  out_hvg <- file.path(OUT_DIR, paste0("highly_variable_genes__", tname, ".csv"))
  tryCatch({
    hvg_df <- tryCatch(HVFInfo(seu, method = "vst"),
               error = function(e) tryCatch(HVFInfo(seu, method = "disp"),
               error = function(e) tryCatch(HVFInfo(seu, method = "mvp"),
               error = function(e) {
                 feat <- tryCatch(seu@assays[["RNA"]]@meta.features,
                          error = function(e) seu@assays[["RNA"]]@meta.data)
                 if (is.null(feat) || nrow(feat) == 0) stop("no feature metadata")
                 feat
               })))
    has_stats <- any(c("variance.standardized", "dispersion.scaled",
                       "variance", "dispersion") %in% colnames(hvg_df))
    if (!has_stats || length(VariableFeatures(seu)) == 0) {
      message("  HVG  : running FindVariableFeatures (not stored in object)...")
      seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000,
                                  verbose = FALSE)
      hvg_df <- HVFInfo(seu, method = "vst")
    }
    hvg_df$gene <- rownames(hvg_df)
    vs_col <- Filter(function(c) c %in% colnames(hvg_df),
                     c("variance.standardized", "dispersion.scaled",
                       "variance", "dispersion"))[1]
    vf  <- VariableFeatures(seu)
    n_hv <- length(vf)
    hvg_df$highly_variable <- rownames(hvg_df) %in% vf
    hvg_df$highly_variable_rank <- NA_integer_
    if (!is.na(vs_col) && n_hv > 0)
      hvg_df$highly_variable_rank[hvg_df$highly_variable] <-
        rank(-hvg_df[[vs_col]][hvg_df$highly_variable])
    write.csv(hvg_df, out_hvg)
    message("  HVG  : ", n_hv, " variable features written")
  }, error = function(e) message("  ERROR HVG: ", e$message))

  rm(seu); invisible(gc(verbose = FALSE))
  message()
}

message("Done. Output in: ", OUT_DIR)
