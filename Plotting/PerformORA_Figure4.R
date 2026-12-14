library(org.Mm.eg.db)
library(clusterProfiler)
library(stringr)
library(simplifyEnrichment)
library(data.table)

source("Scripts/Functions/map_symbols.R")

local_tmp <- file.path(getwd(), ".ora_tmp")
dir.create(local_tmp, showWarnings = FALSE)
Sys.setenv(TMPDIR = local_tmp)

Tissues         <- snakemake@params$tissues
deg_method      <- snakemake@params$deg_method
celltype_column <- snakemake@params$celltype_column

universe_symbols <- unique(unlist(lapply(Tissues, function(tissue) {
  f <- file.path("Results", tissue, "DEGs",
                 paste0("de_", deg_method, "_for_", celltype_column, ".csv"))
  if (!file.exists(f)) return(character(0))
  as.character(fread(f, select = "gene")$gene)
})))
if (length(universe_symbols) == 0) {
  stop("Could not build an ORA background: no unfiltered DEG tables were read.")
}

universe_eg <- map_symbols_to_entrez(universe_symbols, "background")
universe_entrez <- unique(universe_eg$ENTREZID)
message(sprintf("ORA background: %d tested gene symbols -> %d Entrez IDs",
                length(universe_symbols), length(universe_entrez)))

performGOAnalysis <- function(candidate_list) {
  pw_collected <- NA
  for (tissue in names(candidate_list)) {
    tmp <- candidate_list[[tissue]]
    if (length(tmp) == 0) next
    eg <- map_symbols_to_entrez(tmp, tissue)
    if (nrow(eg) == 0) next
    ego <- enrichGO(gene          = eg$ENTREZID,
                    universe      = universe_entrez,
                    OrgDb         = org.Mm.eg.db,
                    ont           = "ALL",
                    pAdjustMethod = "BH",
                    pvalueCutoff  = 0.05,
                    minGSSize     = 10,
                    maxGSSize     = 500,
                    readable      = TRUE)
    if (is.null(ego)) next
    pw <- ego@result
    if (nrow(pw) == 0) next
    pw$tissue <- tissue
    if (is.na(pw_collected)[1]) pw_collected <- pw else pw_collected <- rbind(pw_collected, pw)
  }
  pw_collected
}

get_similarity_wordcloud <- function(goids, go_name) {
  list <- NA
  list_names <- NA
  mat <- GO_similarity(goids, db = "org.Mm.eg.db", ont = "BP")
  if (!is.null(ncol(mat)) && ncol(mat) > 1) {
    cl <- binary_cut(mat)
    list <- lapply(1:max(cl), function(i) rownames(mat)[cl == i])
    list_names <- lapply(list, function(l) go_name[goids %in% l])
  }
  mat <- GO_similarity(goids[!goids %in% unlist(list)], db = "org.Mm.eg.db", ont = "CC")
  if (!is.null(ncol(mat)) && ncol(mat) > 1) {
    cl <- binary_cut(mat)
    list_tmp  <- c(list, lapply(1:max(cl), function(i) rownames(mat)[cl == i]))
    list_names <- c(list_names, lapply(list_tmp, function(l) go_name[goids %in% l]))
    list <- c(list, list_tmp)
  }
  mat <- GO_similarity(goids[!goids %in% unlist(list)], db = "org.Mm.eg.db", ont = "MF")
  if (!is.null(ncol(mat)) && ncol(mat) > 1) {
    cl <- binary_cut(mat)
    list_tmp  <- c(list, lapply(1:max(cl), function(i) rownames(mat)[cl == i]))
    list_names <- c(list_names, lapply(list_tmp, function(l) go_name[goids %in% l]))
    list <- c(list, list_tmp)
  }
  Wordcloud <- sapply(list_names, function(l) {
    tryCatch({
      if (length(l) < 2) return("")
      count <- count_words(unique(l))
      if (!isTRUE(is.data.frame(count)) || !isTRUE(nrow(count) > 0)) return("")
      count <- count[!is.na(count$freq) & count$freq > 1, ]
      if (!isTRUE(nrow(count) > 0)) return("")
      if (isTRUE(nrow(count) > 10)) count <- count[order(count$freq, decreasing = TRUE)[seq_len(10)], ]
      paste(count$word, collapse = ",")
    }, error = function(e) "")
  })
  Wordcloud_pw <- sapply(goids, function(id)
    Wordcloud[sapply(seq_along(list), function(i) id %in% list[[i]])][1])
  data.frame(ID = goids, Description = go_name, wordcloud = Wordcloud_pw)
}

make_gene_list <- function(df, group_col, age_cat = NULL) {
  groups <- unique(df[[group_col]])
  groups <- groups[!is.na(groups) & groups != ""]
  l <- lapply(groups, function(g) {
    sub <- df[df[[group_col]] == g, ]
    if (!is.null(age_cat)) {
      if (age_cat == "LAR-specific")
        sub <- sub[!is.na(sub$category.x) & sub$category.x == "", ]
      else if (age_cat == "Reversed direction")
        sub <- sub[!is.na(sub$category.x) & sub$category.x != "", ]
    }
    unique(as.character(sub$gene[!is.na(sub$gene)]))
  })
  setNames(l, groups)
}

run_ora <- function(gene_list, output_path, min_genes = 5) {
  gene_list <- gene_list[!is.na(names(gene_list)) & names(gene_list) != ""]
  gene_list <- gene_list[sapply(gene_list, length) >= min_genes]
  if (length(gene_list) == 0) {
    write.csv(data.frame(), output_path)
    return(invisible(NULL))
  }
  pw <- performGOAnalysis(gene_list)
  if (is.null(pw) || (length(pw) == 1 && is.na(pw))) {
    write.csv(data.frame(), output_path)
    return(invisible(NULL))
  }
  pw_coll <- NA
  for (group in unique(pw$tissue)) {
    pw_sub <- pw[pw$tissue == group, ]
    pw_sub <- pw_sub[order(pw_sub$p.adjust), ][seq_len(min(10, nrow(pw_sub))), ]
    df <- tryCatch(
      get_similarity_wordcloud(pw_sub$ID, pw_sub$Description),
      error = function(e) {
        message("get_similarity_wordcloud failed for ", group, ": ", conditionMessage(e),
                " — writing results without wordcloud")
        data.frame(ID = pw_sub$ID, Description = pw_sub$Description,
                   wordcloud = NA_character_)
      }
    )
    df$group <- group
    if (is.na(pw_coll)[1]) pw_coll <- df else pw_coll <- rbind(pw_coll, df)
  }
  pw_coll$tissue <- pw_coll$group
  pw_merged <- merge(pw_coll, pw, by = c("ID", "Description", "tissue"))
  write.csv(pw_merged, output_path)
}

tissue_specific <- read.csv("Analysis/Tissue_Specific_Age.csv")
tissue_specific <- tissue_specific[tissue_specific$Tissue != "BAT", ]

run_ora(make_gene_list(tissue_specific, "Tissue"),                          snakemake@output[[1]])
run_ora(make_gene_list(tissue_specific, "Tissue", "LAR-specific"),         snakemake@output[[2]])
run_ora(make_gene_list(tissue_specific, "Tissue", "Reversed direction"),   snakemake@output[[3]])

cellgroup_specific <- read.csv("Analysis/Cellcluster_Specific_Age.csv")

run_ora(make_gene_list(cellgroup_specific, "celltype_overview2"),                          snakemake@output[[4]])
run_ora(make_gene_list(cellgroup_specific, "celltype_overview2", "LAR-specific"),         snakemake@output[[5]], min_genes = 3)
run_ora(make_gene_list(cellgroup_specific, "celltype_overview2", "Reversed direction"),   snakemake@output[[6]], min_genes = 3)
