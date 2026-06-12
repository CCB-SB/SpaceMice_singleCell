# Genetrail-based pathway analysis — replaced by pathway_analysis_python (PathwayAnalysis_Python_New.py)

rule pathway_analysis_with_genetrail_api:
  input:
    "Results/{Tissue}/DEGs/de_{deg_method}_for_{celltype_column}.csv"
  params:
    categories = config["enrichment"]["categories"],
    organism = config["enrichment"]["organism"]
  output:
    "Results/{Tissue}/genetrail3/Pathways_{deg_method}_for_{celltype_column}_UpregulatedGenes.csv",
    "Results/{Tissue}/genetrail3/Pathways_{deg_method}_for_{celltype_column}_DownregulatedGenes.csv",
    "Results/{Tissue}/genetrail3/Pathways_{deg_method}_for_{celltype_column}_DeregulatedGenes.csv"
  log:
    "logs/{Tissue}/Pathways__{deg_method}_{celltype_column}.log"
  conda:
    "../envs/pathway_analysis.yml"
  script:
    "../Scripts/analysis_pathway_analysis.py"
