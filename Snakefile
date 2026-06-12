## Pipeline-Information: 
#
# This pipeline takes the prepared Seurat-Object and performs different analysis
#
##

from os.path import exists, join



if not exists("general.config.yaml"):
  raise Exception("Configfile General not found")
configfile: "general.config.yaml"


if not exists("annotation.config.yaml"):
  raise Exception("Configfile Annotation not found")
configfile: "annotation.config.yaml"

config_file_annotation = "annotation.config.yaml"

#if not exists(config["MetaData"]["File"]):
#  raise Exception("Meta-data File not found")
#metadatafile = config["MetaData"]["File"]

if not exists("analysis.config.yaml"):
  raise Exception("Configfile Analysis not found")
configfile: "analysis.config.yaml"

config_file_analysis = "analysis.config.yaml"


TISSUES = ["BAT", "Blood", "Bone", "Diaphragm","Eye", "GAT", "Heart_Atria", "Heart_Ventricles",  "Large_Intestine", "Limb_Muscle",  "Lung", "Marrow", "MAT","Myeloid_Cerebellum", "Myeloid_Forebrain", "Myeloid_Hippocampus", "Non-myeloid_Hippocampus", "Non-myeloid_Cerebellum", "Non-myeloid_Forebrain", "Pancreas", "SCAT", "Skeletal_Stem_Cells","Liver"]

#include: "rules/preprocessing.Snakefile"
#include: "rules/annotation.Snakefile"
include: "rules/analysis.Snakefile"
include: "rules/plotting.Snakefile"
# remove: "Aorta", "Kidney","Mammary",, "Thymus", "Spleen"

wildcard_constraints:
    deg_method     = "|".join(config["DEG"]["method"]),
    celltype_column = config["DEG"]["celltype_column"] + "|Overview_CellID",
    rank_method    = "|".join(config["GSEA"]["rank_method"]),
    gene_sets      = "|".join(config["GSEA"]["gene_sets"]),
    direction      = "|".join(config["GSEA"]["direction"])


#rule all: 
#  input:  
#    "Results/DEGs/de_MAST-manual_annotation.csv"


#################################################################################################################
############################ Pre-Processing #####################################################################



#rule preprocessing:
#  input: 
#    expand("Results/{Tissue}/Preprocessing/Preprocessing_Report.html", Tissue = TISSUES),
#    expand("data/{Tissue}/DataWithBatchCor.rds", Tissue = TISSUES),
#    expand("data/{Tissue}/DataMerged.rds", Tissue = TISSUES)


#rule finishAnnotation: 
#  input: 
#    expand("data/{Tissue}/AnnotatedObject.rds", Tissue = TISSUES)

#def get_TrajectoryInput(inp):
#  file_list = []
#  for comparison in config["Comparisons"]: 
#    cur_list = (expand("Results/{Tissue}/figures/trajectory_analysis/{comparison}/{group}_trajectory.pdf", group = [config["Comparisons"][comparison]["v1"], config["Comparisons"][comparison]["v2"]], comparison = comparison, Tissue = TISSUES))  
#    if (file_list== []): 
#      file_list = file_list.extend(cur_list) 
#    else : 
#      file_list = cur_list
#  return(file_list)



rule analysis_all:
  input:  
    expand("Results/{Tissue}/DEGs/de_{deg_method}_for_{celltype_column}.csv", deg_method = config["DEG"]["method"], celltype_column = config["DEG"]["celltype_column"], Tissue = TISSUES), 
    expand("Results/{Tissue}/DEGs/de_{deg_method}_for_{celltype_column}_FCandP_filtered.csv", deg_method = config["DEG"]["method"], celltype_column = config["DEG"]["celltype_column"], Tissue = TISSUES),
    expand("Results/{Tissue}/Pathways/pathways_{deg_method}_for_{celltype_column}_preranked_{rank_method}_{gene_sets}_{direction}.csv", deg_method = config["DEG"]["method"], celltype_column = config["DEG"]["celltype_column"], rank_method = config["GSEA"]["rank_method"], gene_sets = config["GSEA"]["gene_sets"], direction = config["GSEA"]["direction"], Tissue = TISSUES),
    expand("Results/{Tissue}/figures/CellChat/{comparison}/comparative_figures.pdf", comparison = config["Comparisons"], Tissue = TISSUES),
    expand("Results/{Tissue}/QPCA_values.csv", Tissue = TISSUES),
    expand("Results/{Tissue}/figures/QPCA_results.pdf", Tissue = TISSUES),
    expand("Results/{Tissue}/CelltypeComposition_{celltype_column}.csv", Tissue = TISSUES, celltype_column = "Overview_CellID"),
    expand("Results/{Tissue}/velocity/{Tissue}.h5ad", Tissue = TISSUES),
    #expand("Results/Marrow/figures/trajectory_analysis/{comparison}/{group}_trajectory.pdf", comparison = "group", group = ["HC", "LAR"])


rule all:
  input:
    rules.analysis_all.input,
    rules.plotting_all.input,
    expand("Plots_For_Paper/Figure4/velocity_{Tissue}_embedding_stream.svg", Tissue=["Marrow"]),
    expand("Plots_For_Paper/Figure4/velocity_{Tissue}_latent_time.svg", Tissue=["Marrow"])


# RNA velocity — currently only Marrow has loom files
rule velocity_all:
  input:
    expand("Plots_For_Paper/Figure4/velocity_{Tissue}_embedding_stream.svg", Tissue = ["Marrow"]),
    expand("Plots_For_Paper/Figure4/velocity_{Tissue}_latent_time.svg", Tissue = ["Marrow"])

