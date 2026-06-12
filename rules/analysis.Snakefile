from os.path import exists, join


def get_CellChat_comparative_analysis_input(wildcards):
  return expand(join("Results", "{Tissue}", "cellchat", wildcards.comparison, "{group}.rds"), group=[config["Comparisons"][wildcards.comparison]["v1"],config["Comparisons"][wildcards.comparison]["v2"]] , Tissue = wildcards.Tissue)


# Save the Celltype-Composition of each Sample in a csf-File
rule evaluateCellTypeComposition: 
  input: 
    "/local/s8frgran/Space_Mice_SingleCell/data/data/{Tissue}/AnnotatedObject_cleaned_wAgeGroup.rds", 
    "/local/s8frgran/Space_Mice_SingleCell/data/data/{Tissue}_sample_information.csv"
  params: 
    celltypes =  lambda wc: wc.get("celltype_column")
  output: 
    "Results/{Tissue}/CelltypeComposition_{celltype_column}.csv"
  conda: 
    "../envs/environment_single_cell_analysis.yml"
  script: 
    "../Scripts/analysis_getCellTypeComposition.R"

# DEG analysis
rule performDEGAnalysis: 
  input: 
    "/local/s8frgran/Space_Mice_SingleCell/data/data/{Tissue}/AnnotatedObject_cleaned_wAgeGroup.rds"
  params: 
    out_path = "Results/{Tissue}/DEGs/",
    config = config_file_analysis,
    celltypes =  lambda wc: wc.get("celltype_column"),
    latent_vars = "",
    deg_method = lambda wc: wc.get("deg_method")
  output: 
    "Results/{Tissue}/DEGs/de_{deg_method}_for_{celltype_column}.csv", 
    "Results/{Tissue}/DEGs/de_{deg_method}_for_{celltype_column}_FCandP_filtered.csv"
  conda: 
    "../envs/single_cell_R_diffexp.yml"
  script: 
    "../Scripts/analysis_performDEGAnalysis.R"

# Pathway analysis (preranked GSEA via gseapy, per tissue, per gene-set database, per direction)
rule pathway_analysis_python:
  input:
    "Results/{Tissue}/DEGs/de_{deg_method}_for_{celltype_column}.csv"
  output:
    "Results/{Tissue}/Pathways/pathways_{deg_method}_for_{celltype_column}_preranked_{rank_method}_{gene_sets}_{direction}.csv"
  params:
    trim_n   = config["GSEA"]["trim_n"],
    permut   = config["GSEA"]["permut"],
    threads  = config["GSEA"]["threads"],
    workers  = config["GSEA"]["workers"],
    min_size = config["GSEA"]["min_size"],
    max_size = config["GSEA"]["max_size"]
  log:
    "logs/{Tissue}/pathway_analysis_{deg_method}_for_{celltype_column}_{rank_method}_{gene_sets}_{direction}.log"
  conda:
    "gsea_py"
  shell:
    """
    GSEA_TISSUE={wildcards.Tissue} \
    GSEA_DEG_METHOD={wildcards.deg_method} \
    GSEA_CELLTYPE_COLUMN={wildcards.celltype_column} \
    GSEA_RANK_METHOD={wildcards.rank_method} \
    GSEA_GENE_SETS={wildcards.gene_sets} \
    GSEA_DIRECTION={wildcards.direction} \
    GSEA_TRIM_N={params.trim_n} \
    GSEA_PERMUT={params.permut} \
    GSEA_THREADS={params.threads} \
    GSEA_WORKERS={params.workers} \
    GSEA_MIN_SIZE={params.min_size} \
    GSEA_MAX_SIZE={params.max_size} \
    python Scripts/PathwayAnalysis_Python_New.py > {log} 2>&1
    """
    

# Export Seurat RDS -> h5ad (needed for velocity and server files)
rule export_to_h5ad:
  input:
    "/local/s8frgran/Space_Mice_SingleCell/data/data/{Tissue}/AnnotatedObject_cleaned_wAgeGroup.rds"
  output:
    "Results/{Tissue}/velocity/{Tissue}.h5ad"
  log:
    "logs/{Tissue}/export_to_h5ad.log"
  conda:
    "../envs/velocity_export.yml"
  script:
    "../Scripts/analysis_export_to_h5ad.R"


# RNA velocity (requires loom files from velocyto; currently available for Marrow)
rule rna_velocity:
  input:
    h5ad = "Results/{Tissue}/velocity/{Tissue}.h5ad"
  output:
    stream = "Plots_For_Paper/Figure4/velocity_{Tissue}_embedding_stream.svg",
    latent  = "Plots_For_Paper/Figure4/velocity_{Tissue}_latent_time.svg"
  params:
    loom_dir       = config["velocity"]["loom_dir"],
    annotation_slot = config["DEG"]["celltype_column"]
  log:
    "logs/{Tissue}/rna_velocity.log"
  conda:
    "../envs/scvelo.yml"
  script:
    "../Scripts/analysis_velocity.py"


rule Trajectory analysis:
  input:
    "/local/s8frgran/Space_Mice_SingleCell/data/data/{Tissue}/AnnotatedObject_cleaned_wAgeGroup.rds"
  output:
    temp(join("/local/s8frgran/Space_Mice_SingleCell/data/data", "{Tissue}", "subsetted_annotated_groups", "{comparison}", "{group}.rds"))
  params:
    "{comparison}",
    "{group}", 
    config = config_file_analysis
  conda:
    "../envs/seurat.yml"
  script:
    "../Scripts/analysis_subset_groups.R"

rule monocle_trajectory_analysis:
  input:
    join("/local/s8frgran/Space_Mice_SingleCell/data/data", "{Tissue}", "subsetted_annotated_groups", "{comparison}", "{group}.rds")
  output:
    join("Results", "{Tissue}", "figures", "trajectory_analysis", "{comparison}", "{group}_trajectory.pdf")
  params:
    config["Monocle"]["progenitor_cell_type"]
  conda:
    "../envs/monocle3.yml"
  script:
    "../Scripts/analysis_trajectory_analysis.R"


# Cell-Cell Chat
rule install_CellChat:
  output:
    "/local/s8frgran/Space_Mice_SingleCell/data/data/CellChat_installed.flag"
  conda:
    "../envs/cellchat.yml"
  script:
    "../Scripts/install_CellChat.R"

celltype_column = config["DEG"]["celltype_column"]

rule CellChat_prediction:
  input:
    join("/local/s8frgran/Space_Mice_SingleCell/data/data","{Tissue}",  "subsetted_annotated_groups", "{comparison}", "{group}.rds"),
    "/local/s8frgran/Space_Mice_SingleCell/data/data/CellChat_installed.flag"
  params: 
    celltypes =  celltype_column
  output:
    join("Results", "{Tissue}", "cellchat", "{comparison}", "{group}.rds")
  conda:
    "../envs/cellchat.yml"
  script:
    "../Scripts/analysis_CellChat_prediction.R"


rule CellChat_comparative_analysis:
  input:
    get_CellChat_comparative_analysis_input,
    "/local/s8frgran/Space_Mice_SingleCell/data/data/CellChat_installed.flag"
  params:
    comparison = "{comparison}"
  output:
    join("Results","{Tissue}", "figures", "CellChat", "{comparison}", "comparative_figures.pdf"),
    directory("Results/{Tissue}/figures/CellChat/{comparison}")
  log:
    "logs/{Tissue}/CellChat_Comparison__{comparison}.log"
  conda:
    "../envs/cellchat.yml"
  script:
    "../Scripts/analysis_CellChat_comparative_analysis.R"

#rule pathway_tissue_overview:


# calculates QPCA values for all variables given in the config under PVCA>Vars
rule getQPCA: 
  input: 
    "/local/s8frgran/Space_Mice_SingleCell/data/data/{Tissue}/AnnotatedObject_cleaned_wAgeGroup.rds"
  output: 
    ["Results/{Tissue}/QPCA_values.csv", 
    "Results/{Tissue}/figures/QPCA_results.pdf"]
  params: 
    config = config_file_analysis
  conda: 
    "../envs/environment_single_cell_analysis.yml"
  script: 
    "../Scripts/analysis_CalculateQPCA.R"
		
#Calculates celltype/disease/... specificity scores for all variables given in EWCE_category1 and EWCE_category2
rule perform_EWCE_Analysis: 
  input: 
    "/local/s8frgran/Space_Mice_SingleCell/data/data/{Tissue}/AnnotatedObject_cleaned_wAgeGroup.rds"
  params: 
    category1 = lambda wc: wc.get("EWCE_category1"),
    category2 = lambda wc: wc.get("EWCE_category2"), 
    path = "Results/{Tissue}/ewce"
  output: 
    ["Results/{Tissue}/ewce/{EWCE_category1}_si_per_{EWCE_category2}_gene.csv",
    "Results/{Tissue}/figures/Ewce_{EWCE_category1}_si_{EWCE_category2}_dist.pdf",
    "Results/{Tissue}/ewce/Ewce_{EWCE_category1}_si_{EWCE_category2}_dist_stats.csv"]
  conda: 
    "../envs/environment_ewce.yml"
  script: 
    "../Scripts/analysis_ewce_evaluation.R"
