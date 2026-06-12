library(devtools)
library(BiocManager)

#devtools::install_github("jokergoo/ComplexHeatmap")

#BiocManager::install("BiocNeighbors")

devtools::install_github("sqjin/CellChat")


if ("CellChat" %in% rownames(installed.packages()))
  file.create("/local/s8frgran/Space_Mice_SingleCell/data/data/CellChat_installed.flag")
