library(Seurat)
library(data.table)
library(EWCE)
library(Matrix)
library(limma)
library(RhpcBLASctl)
library(pbapply)
library(parallel)
library(ggplot2)
library(ggridges) 
library(cowplot)

source("Scripts/Functions/EWCE_Helper_Functions.R")

blas_p = blas_get_num_procs()
blas_set_num_threads(1)
omp_p = omp_get_num_procs()
omp_set_num_threads(1)

set.seed(123458)


seur_obj = readRDS(snakemake@input[[1]])

category1_name <- snakemake@params$category1 
category2_name <- snakemake@params$category2 
savePath <- snakemake@params$path

category1 = as.vector(t(seur_obj[[category1_name]]))
category_2 <- as.vector(t(seur_obj[[category2_name]]))

exp_mat = seur_obj@assays$RNA@data


# calculate specificity of category1 for category2
exp_celltype_dropped = drop_uninformative_genes(expr=exp_mat, level2annot = category1)
annot_levels = list(level2class=category1)

celltype_fname = generate_celltype_data(exp=exp_celltype_dropped,
                                        annotLevels=annot_levels,
                                        groupName=category1_name,
                                        no_cores = 64,
                                        savePath = savePath)

pboptions(type="txt")

print(savePath)
# calculate specificity for each category in category1 for category2
pblapply(unique(category1), function(c){
  seu_sub = seur_obj[,seur_obj[[category1_name]] == c]
  exp_mat = seu_sub@assays$RNA@data
  exp_diag_dropped = drop_uninformative_genes(exp=exp_mat, level2annot = category_2[seur_obj[[category1_name]] == c])
  annot_levels = list(level1class=category_2[seur_obj[[category1_name]] == c])
  diag_fname = generate_celltype_data(exp=exp_diag_dropped,
                                      annotLevels=annot_levels,
                                      groupName=paste(category2_name, c, sep = "_"),
                                      no_cores = 2,
                                      savePath = savePath)
}, cl=10)


categories_to_get <- unique(category1)[file.exists(paste(savePath, "/ctd_", category2_name, "_", unique(category1), ".rda", sep = ""))]
print(categories_to_get)
# Read specificity scores from previously generated files and save an overview into the output
csi_p_gene = rbindlist(lapply(categories_to_get, function(x) extract_csi(x, category1_name, category2_name, savePath)))
csi_p_gene[SI <= 0.3, Category:="Broad"]
csi_p_gene[SI > 0.3 & SI <= 0.7, Category:="Medium"]
csi_p_gene[SI > 0.7, Category:="Specific"]
fwrite(csi_p_gene, snakemake@output[[1]], sep='\t')

# Plot the distribution of specificity-scores per category
csi_dist_p = ggplot(csi_p_gene, aes(x=SI, y=csi_p_gene[[category1_name]], fill=csi_p_gene[[category1_name]], color=csi_p_gene[[category1_name]])) +
  stat_density_ridges(quantile_lines = TRUE, position="points_sina", point_size=0.05, size=0.1, alpha=0.5, point_alpha=0.4, jittered_points = FALSE)+
  ylab("") + xlab(paste(category2_name, "Specificity Score", sep = " " )) +
  geom_vline(xintercept = 0.3, linetype=3, color="darkgrey")  +
  geom_vline(xintercept = 0.7, linetype=3, color="darkgrey")  +
  theme_ridges(10) + theme(legend.position = "none",
                           axis.title.x.bottom = element_text(hjust=0.5),
                           axis.line.x = element_line(),
                           axis.ticks.x = element_line(color="black"))
                           
save_plot(snakemake@output[[2]], csi_dist_p, base_width = 100, base_height = 60, unit="mm")

csi_stats = csi_p_gene[, .N, by=c("Category", category1_name)]
fwrite(csi_stats, snakemake@output[[3]], sep='\t')


