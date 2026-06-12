#
if config["Preprocessing"]["soupXandDoubletFinder"]: 
  if config["Conda"]["useExistingConda"]: 
    conda_pp = "scPipeline_preprocessing_withSXaDF"
  else: 
    conda_pp = "../envs/environment_single_cell_preprocessing_withSXaDF.yml"
  template = "../data/Template/Preprocessing_Report.Rmd"
else:
  if config["Conda"]["useExistingConda"]: 
    conda_pp = "scPipeline_preprocessing_woSXaDF"
  else: 
    conda_pp = "../envs/environment_single_cell_preprocessing_woSXaDF.yml"
  template = "../data/Template/Preprocessing_Report_Minimal.Rmd"
  
def get_Preprocessing_config(wildcards):
  if wildcards.Tissue in ["Myeloid_Forebrain", "Skin", "Skeletal_Stem_Cells"]:
    return("_".join([wildcards.Tissue, "preprocessing.config.yaml"]))
  else: 
    return("preprocessing.config.yaml")
  
  
  
  
# Pre-processing of the samples: 
#
# - Use SoupX to remove contamination (if not done already, see config)
# - Filtering to remove dead cells and outliers
# - Use doubletFinder to detect and remove doublets (if not done already, see config)
#
# Input: Cellranger-Output, Annotation-File and a Config-File
# Output: For each tissue one object containing a list of pre-processed seurat-objects
#
rule prepareData:
  input:
    metaData = "data/{Tissue}_sample_information.csv",
    config =  get_Preprocessing_config
  output:
    data          = "data/{Tissue}/Preprocessed.rds",
    doubletFinder = "Results/{Tissue}/figures/Preprocessing/DoubletFinder.pdf",
    qc_stats      = "Results/{Tissue}/Preprocessing/sample_qc_stats.csv"
  log: 
    "logs/{Tissue}/preprocessing.log"
  conda: 
    conda_pp
  threads: 8
  message: 
    "Performing preprocessing using the Preprocessing_SingleCell_PreProcessing.R script"
  script:
    "../Scripts/Preprocessing_SingleCell_PreProcessing.R"

# Combine all Samples into one Seurat-Object using either the Seurat Merging or the Seurat Data Integration function
# and performs Batch-Correction if defined in the config-file
#
rule DataMerging: 
  input: 
    path = "data/{Tissue}/Preprocessed.rds", # a file containing the pathways to each sample for the tissue
    config =  get_Preprocessing_config
  output: 
    "data/{Tissue}/DataMerged.rds", #a list containing all samples from one Tissue that are preprocessed
    "Results/{Tissue}/Preprocessing/Ellbowplot_noBC.png"
  conda: 
    conda_pp
  threads: 8
  message: 
    "Merging the samples using the Preprocessing_DataMerging.R script"
  script: 
    "../Scripts/Preprocessing_DataMerging.R"
    
# Combine all Samples into one Seurat-Object using either the Seurat Merging or the Seurat Data Integration function
# and performs Batch-Correction if defined in the config-file
#
rule DataIntegration: 
  input: 
    path = "data/{Tissue}/Preprocessed.rds", # a file containing the pathways to each sample for the tissue
    config =  get_Preprocessing_config
  output: 
    "data/{Tissue}/DataWithBatchCor.rds", #a list containing all samples from one Tissue that are preprocessed
    "Results/{Tissue}/Preprocessing/Ellbowplot_BC.png"
  conda: 
    conda_pp
  threads: 8
  message: 
    "Merging or integrating the samples with batch-correction using the Preprocessing_DataIntegration.R script"
  script: 
    "../Scripts/Preprocessing_DataIntegration.R"

# Generates a html file containing plots and information about the pre-processing
#
rule generateSummary: 
  input: 
    Preprocessed = "data/{Tissue}/Preprocessed.rds",
    BatchCor = "data/{Tissue}/DataWithBatchCor.rds",
    Merged= "data/{Tissue}/DataMerged.rds",
    MetaData = "data/{Tissue}_sample_information.csv",
    config =  get_Preprocessing_config
  output: 
    "Results/{Tissue}/Preprocessing/Preprocessing_Report.html"
  conda: 
    conda_pp
  threads: 8
  script: 
    template

