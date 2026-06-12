library(Seurat)
library(data.table)

pbmc = readRDS(snakemake@input[[1]])
metadata = fread(snakemake@input[[2]])
celltype <- unlist(snakemake@params$celltypes)

cellt_prop <- NA

for (sample in unique(pbmc$sample)){
  prop <- as.data.frame((table(pbmc[[celltype]][pbmc$sample == sample,])))
  prop$Freq <- prop$Freq / sum(prop$Freq)
  data <- data.frame(sample = sample)
  for (cellt in unique(unlist(pbmc[[celltype]]))){
  if (cellt == "") next
    if(cellt %in% prop$Var1) {data[cellt] <- prop$Freq[prop$Var1 == cellt]} else data[cellt] <- NA
  }
  if(length(cellt_prop)<2) {cellt_prop <- data} else {cellt_prop <- rbind(cellt_prop, data)}
}

metadata_new <- merge(metadata, cellt_prop, by = c("sample"))
write.csv(metadata_new, snakemake@output[[1]])
