suppressPackageStartupMessages(library(Seurat))

info <- read.csv("cellInformationCellOntology_Complete.csv")
pbmc_space <- readRDS(snakemake@input[[1]])

pbmc_space <- FindNeighbors(pbmc_space, dims = 1:15)
pbmc_space <- FindClusters(pbmc_space, resolution = 0.3)

pbmc_space$group1 <- "Not classified"
pbmc_space$group2 <- "Not classified"
pbmc_space$group3 <- "Not classified"
pbmc_space$group4 <- "Not classified"
pbmc_space$group5 <- "Not classified"
pbmc_space$group6 <- "Not classified"
pbmc_space$group7 <- "Not classified"
pbmc_space$Overview_CellID_new <- "Not classified"
for (ct in unique(pbmc_space$manual_annotation)){
  if (ct %in% info$celltype) {
    pbmc_space$group1[pbmc_space$manual_annotation == ct] <- info$Level1[info$celltype == ct]
    pbmc_space$group2[pbmc_space$manual_annotation == ct] <- info$Level2[info$celltype == ct]
    pbmc_space$group3[pbmc_space$manual_annotation == ct] <- info$Level3[info$celltype == ct]
    pbmc_space$group4[pbmc_space$manual_annotation == ct] <- info$Level4[info$celltype == ct]
    pbmc_space$group5[pbmc_space$manual_annotation == ct] <- info$Level5[info$celltype == ct]
    pbmc_space$group6[pbmc_space$manual_annotation == ct] <- info$Level6[info$celltype == ct]
    pbmc_space$group7[pbmc_space$manual_annotation == ct] <- info$Level7[info$celltype == ct]
    pbmc_space$CellOntology_Name[pbmc_space$manual_annotation == ct] <- info$CellOntology_Name[info$celltype == ct]
    pbmc_space$CellOntology_ID[pbmc_space$manual_annotation == ct]   <- info$CellOntology_ID[info$celltype == ct]
    pbmc_space$Overview_CellID_new[pbmc_space$manual_annotation == ct] <- info$Overview_CellID[info$celltype == ct]
  }
}
pbmc_space$group1[pbmc_space$group1 == ""] <- pbmc_space$CellOntology_Name[pbmc_space$group1 == ""]
pbmc_space$group2[pbmc_space$group2 == ""] <- pbmc_space$CellOntology_Name[pbmc_space$group2 == ""]
pbmc_space$group3[pbmc_space$group3 == ""] <- pbmc_space$CellOntology_Name[pbmc_space$group3 == ""]
pbmc_space$group4[pbmc_space$group4 == ""] <- pbmc_space$CellOntology_Name[pbmc_space$group4 == ""]
pbmc_space$group5[pbmc_space$group5 == ""] <- pbmc_space$CellOntology_Name[pbmc_space$group5 == ""]
pbmc_space$group6[pbmc_space$group6 == ""] <- pbmc_space$CellOntology_Name[pbmc_space$group6 == ""]
pbmc_space$group7[pbmc_space$group7 == ""] <- pbmc_space$CellOntology_Name[pbmc_space$group7 == ""]

saveRDS(pbmc_space, snakemake@output[[1]])
