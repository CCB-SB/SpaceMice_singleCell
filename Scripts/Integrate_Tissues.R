library(Seurat)
library(ggplot2)

celltype_info <- read.csv("data/celltype_info_updated.csv")

Tissues <- c("BAT", "Blood", "Bone", "Diaphragm", "Eye", "GAT", "Heart_Atria", "Heart_Ventricles",
             "Large_Intestine", "Limb_Muscle", "Lung", "Marrow", "MAT", "Myeloid_Cerebellum",
             "Myeloid_Forebrain", "Myeloid_Hippocampus", "Non-myeloid_Hippocampus",
             "Non-myeloid_Cerebellum", "Non-myeloid_Forebrain", "Pancreas", "SCAT",
             "Skeletal_Stem_Cells", "Liver")

sample_list <- lapply(Tissues, function(tissue) {
  readRDS(paste("/local/s8frgran/Space_Mice_SingleCell/data/data/", tissue,
                "/AnnotatedObject_cleaned_wAgeGroup.rds", sep = ""))
})

gene_list <- lapply(sample_list, function(x) {
  counts <- GetAssayData(x, slot = "counts", assay = "RNA")
  genes.percent.expression <- rowMeans(counts > 0) * 100
  names(genes.percent.expression[genes.percent.expression > 5])
})
common_features <- Reduce(union, gene_list)

sample_list <- lapply(sample_list, function(x) {
  Idents(x) <- "manual_annotation"
  subset(x = x, downsample = 2000)
})

features <- SelectIntegrationFeatures(object.list = sample_list)
sample_list <- lapply(X = sample_list, FUN = function(x) {
  x <- ScaleData(x, features = features, verbose = FALSE)
  x <- RunPCA(x, features = features, verbose = FALSE)
})

reference <- which(Tissues != "Skeletal_Stem_Cells")

anchors <- FindIntegrationAnchors(object.list = sample_list, reduction = "rpca",
                                  dims = 1:50, reference = reference)
integrated_obj <- IntegrateData(anchorset = anchors, dims = 1:50, new.assay.name = "INTE")
integrated_obj <- ScaleData(integrated_obj, verbose = FALSE)
integrated_obj <- RunPCA(integrated_obj, verbose = FALSE, npcs = 100)
integrated_obj <- RunUMAP(integrated_obj, dims = 1:15)

integrated_obj <- FindNeighbors(integrated_obj, reduction = "pca", dims = 1:15)
integrated_obj <- FindClusters(integrated_obj, resolution = 0.5)

saveRDS(integrated_obj, "/local/s8frgran/Space_Mice_SingleCell/data/data/Complete_Dataset/AnnotatedObject_cleaned_union_new_2.rds")