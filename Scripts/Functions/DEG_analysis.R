# Function to calculate the DEGs between group1 and group2 (group defined by 
# the meta_data_column) for each celltype defined in the celltype_column with 
# regard to the given latent variables and with the given test and for all 
# genes with a FC above the given threshold
# This function allows the usage of methods implemented by the seurat-package
getDEGsCelltypeSeparated_Seurat <- function(pbmc, group1, group2, meta_data_column,celltype_column,  latent_vars = c(""), test.use = "MAST", logfc.threshold = 0){
  degs <- NULL
  Idents(pbmc) <- celltype_column
  for (cellt in unique(pbmc[[celltype_column]][,1])){
    # subset the seurat object for the current celltype
    if (length(pbmc[[celltype_column]][pbmc[[celltype_column]] == cellt])>1) {
      pbmc$split <- pbmc[[celltype_column]]
      pmbc_sub_tmp <- subset(pbmc, subset = split == cellt)
    } else {next}
    # If there are more than 3 cells in each of the groups, perform a DEG analysis
    print(meta_data_column)
    print(test.use)
    print(latent_vars)
    if ((sum(pmbc_sub_tmp[[meta_data_column]]==group1)>3) 
        & (sum(pmbc_sub_tmp[[meta_data_column]]==group2)>3)) {
      tryCatch( expr = {pbmc.markers <- FindMarkers(pmbc_sub_tmp, ident.1 = group1, ident.2 = group2, group.by = meta_data_column, logfc.threshold = 0.001,
                                  min.pct = 0.1,
                                  test.use = test.use, assay= "RNA", layer = "data", latent.vars = latent_vars)}, error = function(e) {pbmc.markers <- NA})#,
      print(head(pbmc.markers))
      if (nrow(pbmc.markers) == 0) next
      pbmc.markers$celltype <- cellt
      pbmc.markers$gene <- rownames(pbmc.markers)
    } else { next }
    # Add the found DEGs to the overall result
    degs <- rbind(degs, pbmc.markers)
  }
  return(degs)
}

# Function to calculate the DEGs between group1 and group2 (group defined by 
# the meta_data_column) for each celltype defined in the celltype_column with 
# regard to the given latent variables and with the given test and for all 
# genes with a FC above the given threshold
# This function allows the usage of pseudo-bulk methods
getDEGsCelltypeSeparated_muskat <- function(pbmc, group1, group2, meta_data_column, celltype_column, test.use = "limma-voom", logfc.threshold = 0){
  DefaultAssay(pbmc) = "RNA"
  pbmc = DietSeurat(pbmc, assays="RNA")
  print(pbmc)
  pbmc_sce = as.SingleCellExperiment(pbmc)
  
  sce <- prepSCE(pbmc_sce,
                 kid = celltype_column,
                 gid = meta_data_column,
                 sid = "orig.ident",
                 drop = TRUE)
  
  sce$cluster_id[sce$cluster_id == ""] <- NA
  sce <- sce[, !is.na(sce$cluster_id)]
  
  df_check <- as.data.frame(colData(sce))
  
  table_check <- df_check %>%
    dplyr::group_by(cluster_id, group_id) %>%
    dplyr::summarise(n_cells = dplyr::n(), .groups = "drop")
  
  print(table_check)
  
  if (ncol(sce) == 0) {
    warning("prepSCE returned empty SCE. Skipping.")
    return(NULL)
  }
  
  # Check colData has expected columns
  if (!"cluster_id" %in% names(colData(sce))) {
    warning("prepSCE did not create 'cluster_id'. Skipping.")
    return(NULL)
  }
  
  pb = aggregateData(sce, assay="counts", fun="sum")
  
  df_check <- as.data.frame(colData(sce))
  
  valid_clusters <- df_check %>%
    dplyr::group_by(cluster_id, group_id) %>%
    dplyr::summarise(n_samples = dplyr::n_distinct(sample_id), .groups = "drop") %>%
    dplyr::filter(n_samples >= 2) %>%   # require ≥2 mice per group
    dplyr::group_by(cluster_id) %>%
    dplyr::filter(n() == 2) %>%         # both groups pass
    dplyr::pull(cluster_id) %>%
    unique()
  
  if (length(valid_clusters) == 0) {
    warning("No clusters with both groups present. Skipping.")
    return(NULL)
  }
  
  sce <- sce[, sce$cluster_id %in% valid_clusters]
  pb = aggregateData(sce, assay="counts", fun="sum")
  
  ei <- metadata(pb)$experiment_info
  ei$group_id <- factor(ei$group_id)
  
  design <- model.matrix(~ 0 + group_id, data = ei)
  attr(design, "contrasts") <- NULL
  
  colnames(design) <- levels(ei$group_id)
  rownames(design) <- ei$sample_id
  
  contrast <- matrix(0, ncol = 1, nrow = ncol(design))
  rownames(contrast) <- colnames(design)
  colnames(contrast) <- "contrast"
  
  contrast[group1, 1] <- 1
  contrast[group2, 1] <- -1
  
  print(contrast)
  
  ds_pb <- tryCatch({
    pbDS(pb, method = test.use, design = design, contrast = contrast)
  }, error = function(e) {
    warning("pbDS() failed: ", conditionMessage(e))
    return(NULL)
  })
  
  if (is.null(ds_pb)) return(NULL)
  
  ds_pb.all_col = as.data.frame(resDS(sce, ds_pb, bind="col"))
  print(head(ds_pb.all_col))
  
  contrast_name <- paste0(group1, "-", group2)
  ds_pb.all_col$contrast   <- paste(group1, "vs", group2)
  ds_pb.all_col$avg_log2FC <- ds_pb.all_col$logFC__contrast
  ds_pb.all_col$p_val_adj  <- ds_pb.all_col$p_adj.loc__contrast
  ds_pb.all_col$p_val      <- ds_pb.all_col$p_val__contrast
  ds_pb.all_col$celltype   <- ds_pb.all_col$cluster_id
  
  ds_pb.all_col <- ds_pb.all_col[, c("gene", "contrast", "celltype", "avg_log2FC", "p_val_adj", "p_val")]
  
  return(ds_pb.all_col)
}



getInteractionDEGs_muskat <- function(pbmc, 
                                      condition_col,    # e.g. "Flight" vs "Ground"
                                      age_col,          # e.g. "Young" vs "Old"
                                      celltype_column,
                                      flight_label,
                                      ground_label,
                                      young_label,
                                      old_label) {
  
  DefaultAssay(pbmc) <- "RNA"
  pbmc <- DietSeurat(pbmc, assays = "RNA")
  
  # create combined group label
  pbmc$interaction_group <- paste(pbmc[[condition_col]][,1], 
                                  pbmc[[age_col]][,1], sep = "_")
  
  pbmc_sce <- as.SingleCellExperiment(pbmc)
  print(names(colData(pbmc_sce)))
  
  sce <- prepSCE(pbmc_sce,
                 kid = celltype_column,
                 gid = "interaction_group",
                 sid = "orig.ident",
                 drop = TRUE)
  
  # check which celltypes/tissues have all 4 groups with ≥2 samples
  df_check <- as.data.frame(colData(sce))
  
  valid_clusters <- df_check %>%
    dplyr::group_by(cluster_id, group_id) %>%
    dplyr::summarise(n_samples = dplyr::n_distinct(sample_id), .groups = "drop") %>%
    dplyr::filter(n_samples >= 2) %>%
    dplyr::group_by(cluster_id) %>%
    dplyr::filter(n() == 4) %>%           # all 4 group combinations present
    dplyr::pull(cluster_id) %>%
    unique()
  
  # report what's excluded
  all_clusters <- unique(df_check$cluster_id)
  excluded <- setdiff(all_clusters, valid_clusters)
  message(sprintf("Running interaction model in %d/%d celltypes", 
                  length(valid_clusters), length(all_clusters)))
  message("Excluded: ", paste(excluded, collapse = ", "))
  
  if (length(valid_clusters) == 0) {
    warning("No celltypes with sufficient replicates for interaction model.")
    return(NULL)
  }
  
  sce <- sce[, sce$cluster_id %in% valid_clusters]
  pb  <- aggregateData(sce, assay = "counts", fun = "sum")
  ei  <- metadata(pb)$experiment_info
  
  # build condition and age factors from combined label
  ei$condition <- factor(ifelse(grepl(flight_label, ei$group_id), 
                                flight_label, ground_label),
                         levels = c(ground_label, flight_label))  # ground = reference
  ei$age       <- factor(ifelse(grepl(young_label, ei$group_id), 
                                young_label, old_label),
                         levels = c(young_label, old_label))      # young = reference
  
  design <- model.matrix(~ condition * age, data = ei)
  rownames(design) <- ei$sample_id
  
  # interaction contrast is the last column
  contrast <- matrix(0, nrow = ncol(design), ncol = 1)
  rownames(contrast) <- colnames(design)
  colnames(contrast) <- "interaction"
  contrast[paste0("condition", flight_label, ":age", old_label), 1] <- 1
  
  ds_pb <- tryCatch({
    pbDS(pb, method = "limma-voom", design = design, contrast = contrast)
  }, error = function(e) {
    warning("pbDS() failed: ", conditionMessage(e))
    return(NULL)
  })
  
  if (is.null(ds_pb)) return(NULL)
  
  results <- as.data.frame(resDS(sce, ds_pb, bind = "col"))
  results$celltype <- results$cluster_id
  results$avg_log2FC <- results$logFC__interaction
  results$p_val_adj  <- results$p_adj.loc__interaction
  results$p_val      <- results$p_val__interaction
  results$n_celltypes_tested   <- length(valid_clusters)
  results$n_celltypes_excluded <- length(excluded)
  
  return(results)
}