
  
def get_Preprocessing_config(wildcards):
  if wildcards.Tissue in ["Myeloid_Forebrain", "Skin", "Skeletal_Stem_Cells"]:
    return("_".join([wildcards.Tissue, "preprocessing.config.yaml"]))
  else: 
    return("preprocessing.config.yaml")
  
  

if config["BatchCorrection_Usage"]["UseBC"]: 
  input_data = "data/DataWithBatchCor.rds"
else: 
  input_data = "data/DataMerged.rds"

rule getAutomaticAnnotation: 
  input: 
    "data/{Tissue}/DataWithBatchCor.rds" # a file containing the pathways to each sample for the tissue
  output: 
    "data/{Tissue}/AutomaticAnnotation_{AnnotationMethod}_CelltypeMapping.csv", 
    "Results/{Tissue}/figures/AutomaticAnnotation_{AnnotationMethod}.pdf"
  params: 
    method = lambda wc: wc.get("AnnotationMethod"),
    config = get_Preprocessing_config
  conda: 
    "../envs/environment_single_cell_automatic_annotation.yml"
  message: 
    "Perform an automatic annotation"
  script: 
    "../Scripts/annotation_AutomaticAnnotation.R"
    
# Takes Mapping from Cells to Annotation and includes it into the Seurat Object
rule includeManualAnnotation: 
  input: 
    "data/{Tissue}/DataWithBatchCor.rds", # a file containing the pathways to each sample for the tissue
    "data/{Tissue}/ManualAnnotation_CelltypeMapping.csv"
  output: 
    ["data/{Tissue}/AnnotatedObject.rds", 
    "Results/{Tissue}/figures/ManualAnnotation_UMAP.jpg", 
    "data/{Tissue}/figures/annotation.csv"]
  params: 
    information = "data/{Tissue}_sample_information.csv" #"data/sample_information.csv" # the meta-data table
  conda: 
    "../envs/environment_single_cell_automatic_annotation.yml"
  message: 
    "Include the annoation information into the seurat object using the includeManualAnnotation file"
  script: 
    "../Scripts/annotation_includeManualAnnotation.R"
