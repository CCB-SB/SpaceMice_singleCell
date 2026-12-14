library(devtools)
library(BiocManager)

devtools::install_github("sqjin/CellChat")

if ("CellChat" %in% rownames(installed.packages()))
  file.create(snakemake@output[[1]])
