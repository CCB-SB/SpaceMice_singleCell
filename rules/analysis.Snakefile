from os.path import exists, join

def get_CellChat_comparative_analysis_input(wildcards):
  return expand(join("Results", "{Tissue}", "cellchat", wildcards.comparison, "{group}.rds"), group=[config["Comparisons"][wildcards.comparison]["v1"],config["Comparisons"][wildcards.comparison]["v2"]] , Tissue = wildcards.Tissue)

rule evaluateCellTypeComposition: 
  input: 
    join(DATA_ROOT, "{Tissue}/AnnotatedObject_cleaned_wAgeGroup.rds"), 
    join(DATA_ROOT, "{Tissue}_sample_information.csv")
  params: 
    celltypes =  lambda wc: wc.get("celltype_column")
  output: 
    "Results/{Tissue}/CelltypeComposition_{celltype_column}.csv"
  conda: 
    "../envs/environment_single_cell_analysis.yml"
  script: 
    "../Scripts/analysis_getCellTypeComposition.R"

rule performDEGAnalysis:
  wildcard_constraints:
    deg_method = "|".join(config["DEG"]["method"])
  input:
    join(DATA_ROOT, "{Tissue}/AnnotatedObject_cleaned_wAgeGroup.rds"),
    "Scripts/Functions/DEG_analysis.R"
  params:
    out_path = "Results/{Tissue}/DEGs/",
    config = config_file_analysis,
    celltypes =  lambda wc: wc.get("celltype_column"),
    latent_vars = "",
    deg_method = lambda wc: wc.get("deg_method")
  output:
    "Results/{Tissue}/DEGs/de_{deg_method}_for_{celltype_column}.csv",
    "Results/{Tissue}/DEGs/de_{deg_method}_for_{celltype_column}_FCandP_filtered.csv"
  log:
    "logs/{Tissue}/deg_{deg_method}_for_{celltype_column}.log"
  conda:
    "../envs/single_cell_R_diffexp.yml"
  script:
    "../Scripts/analysis_performDEGAnalysis.R"

rule pseudobulk_logfc:
  input:
    join(DATA_ROOT, "{Tissue}/AnnotatedObject_cleaned_wAgeGroup.rds"),
    "Scripts/Functions/DEG_analysis.R"
  params:
    config = config_file_analysis,
    celltypes = lambda wc: wc.get("celltype_column")
  output:
    "Results/{Tissue}/DEGs/pseudobulk_logfc_for_{celltype_column}.csv"
  log:
    "logs/{Tissue}/pseudobulk_logfc_for_{celltype_column}.log"
  conda:
    "../envs/single_cell_R_diffexp.yml"
  script:
    "../Scripts/analysis_pseudobulk_logfc.R"

rule per_mouse_pseudobulk:
  input:
    object    = join(DATA_ROOT, "{Tissue}/AnnotatedObject_cleaned_wAgeGroup.rds"),
    degs      = "Results/{Tissue}/DEGs/de_{deg_method}_for_{celltype_column}_FCandP_filtered.csv",
    functions = "Scripts/Functions/DEG_analysis.R"
  params:
    config     = config_file_analysis,
    celltypes  = lambda wc: wc.get("celltype_column"),
    deg_method = lambda wc: wc.get("deg_method")
  output:
    "Results/{Tissue}/DEGs/per_mouse_pseudobulk_{deg_method}_for_{celltype_column}.csv"
  log:
    "logs/{Tissue}/per_mouse_pseudobulk_{deg_method}_for_{celltype_column}.log"
  conda:
    "../envs/single_cell_R_diffexp.yml"
  script:
    "../Scripts/analysis_per_mouse_pseudobulk.R"

rule interaction_rank_tables:
  input:
    "Analysis/Condition_Age_MixedModel.csv"
  output:
    expand("Results/{Tissue}/DEGs/de_interaction_for_" +
           config["DEG"]["celltype_column"] + ".csv", Tissue=TISSUES)
  log:
    "logs/interaction_rank_tables.log"
  conda:
    "gsea_py"
  script:
    "../Scripts/prepare_interaction_rank_tables.py"

rule interaction_gsea:
  input:
    expand("Results/{Tissue}/Pathways/pathways_interaction_for_"
           + config["DEG"]["celltype_column"]
           + "_preranked_stat_{gene_sets}_{direction}.csv",
           Tissue=TISSUES,
           gene_sets=config["Figures"]["primary_gene_sets"],
           direction=config["Figures"]["primary_direction"])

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
    

rule export_to_h5ad:
  input:
    join(DATA_ROOT, "{Tissue}/AnnotatedObject_cleaned_wAgeGroup.rds")
  output:
    "Results/{Tissue}/velocity/{Tissue}.h5ad"
  log:
    "logs/{Tissue}/export_to_h5ad.log"
  conda:
    "../envs/velocity_export.yml"
  script:
    "../Scripts/analysis_export_to_h5ad.R"

rule rna_velocity:
  input:
    h5ad = "Results/{Tissue}/velocity/{Tissue}.h5ad"
  output:
    stream = "Plots_For_Paper/AgeResponse/velocity_{Tissue}_embedding_stream.svg",
    latent  = "Plots_For_Paper/AgeResponse/velocity_{Tissue}_latent_time.svg",
    stream_by_group = "Plots_For_Paper/Supplementary/velocity_{Tissue}_by_arm.svg",
    cell_table = "Analysis/velocity_{Tissue}_per_cell.csv"
  params:
    loom_dir       = LOOM_DIR,
    annotation_slot = config["DEG"]["celltype_column"]
  log:
    "logs/{Tissue}/rna_velocity.log"
  conda:
    "../envs/scvelo.yml"
  script:
    "../Scripts/analysis_velocity.py"

rule Trajectory analysis:
  input:
    join(DATA_ROOT, "{Tissue}/AnnotatedObject_cleaned_wAgeGroup.rds")
  output:
    temp(join(DATA_ROOT, "{Tissue}", "subsetted_annotated_groups", "{comparison}", "{group}.rds"))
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
    join(DATA_ROOT, "{Tissue}", "subsetted_annotated_groups", "{comparison}", "{group}.rds")
  output:
    join("Results", "{Tissue}", "figures", "trajectory_analysis", "{comparison}", "{group}_trajectory.pdf")
  params:
    config["Monocle"]["progenitor_cell_type"]
  conda:
    "../envs/monocle3.yml"
  script:
    "../Scripts/analysis_trajectory_analysis.R"

rule install_CellChat:
  output:
    join(DATA_ROOT, "CellChat_installed.flag")
  conda:
    "../envs/cellchat.yml"
  script:
    "../Scripts/install_CellChat.R"

celltype_column = config["DEG"]["celltype_column"]

rule CellChat_prediction:
  input:
    join(DATA_ROOT,"{Tissue}",  "subsetted_annotated_groups", "{comparison}", "{group}.rds"),
    join(DATA_ROOT, "CellChat_installed.flag")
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
    join(DATA_ROOT, "CellChat_installed.flag")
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

rule getQPCA: 
  input: 
    join(DATA_ROOT, "{Tissue}/AnnotatedObject_cleaned_wAgeGroup.rds")
  output: 
    ["Results/{Tissue}/QPCA_values.csv", 
    "Results/{Tissue}/figures/QPCA_results.pdf"]
  params: 
    config = config_file_analysis
  conda: 
    "../envs/environment_single_cell_analysis.yml"
  script: 
    "../Scripts/analysis_CalculateQPCA.R"
		
rule getQPCA_celltype:
  input:
    join(DATA_ROOT, "{Tissue}/AnnotatedObject_cleaned_wAgeGroup.rds")
  output:
    "Results/{Tissue}/QPCA_celltype_values.csv"
  conda:
    "../envs/environment_single_cell_analysis.yml"
  script:
    "../Scripts/analysis_CalculateQPCA_celltype.R"

rule aggregate_QPCA_celltype:
  input:
    expand("Results/{Tissue}/QPCA_celltype_values.csv", Tissue=TISSUES)
  output:
    "Results/QPCA_Celltype_Tissue.csv"
  conda:
    "../envs/environment_single_cell_analysis.yml"
  script:
    "../Scripts/aggregate_celltype_qpca.R"

rule perform_EWCE_Analysis:
  input: 
    join(DATA_ROOT, "{Tissue}/AnnotatedObject_cleaned_wAgeGroup.rds")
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
