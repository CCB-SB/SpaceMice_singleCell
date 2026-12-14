import re
from os.path import join

SERVER_DIR = config.get("server_dir", config["Paths"].get("server_dir", "ServerFiles"))
SERVER_DEG_METHOD      = config["Server"]["deg_method"]
SERVER_CELLTYPE_COLUMN = config["DEG"]["celltype_column"]

SERVER_TISSUE_CONSTRAINT = "|".join(re.escape(t) for t in TISSUES)

rule server_object_files:
  wildcard_constraints:
    Tissue = SERVER_TISSUE_CONSTRAINT
  input:
    object = join(DATA_ROOT, "{Tissue}/AnnotatedObject_cleaned_wAgeGroup.rds")
  output:
    h5ad     = join(SERVER_DIR, "{Tissue}__AnnotatedObject.h5ad"),
    rds      = join(SERVER_DIR, "{Tissue}.rds"),
    metadata = join(SERVER_DIR, "{Tissue}_metadata.csv"),
    hvg      = join(SERVER_DIR, "highly_variable_genes__{Tissue}.csv")
  params:
    rds_compress = config["Server"]["rds_compress"],
    meta_cols    = config["Server"]["meta_columns"]
  log:
    "logs/{Tissue}/server_object_files.log"
  conda:
    "../envs/server_export.yml"
  script:
    "../Scripts/analysis_prepare_server_object.R"

rule server_deg_table:
  wildcard_constraints:
    Tissue = SERVER_TISSUE_CONSTRAINT
  input:
    degs = "Results/{Tissue}/DEGs/de_{deg_method}_for_{celltype_column}_FCandP_filtered.csv"
  output:
    join(SERVER_DIR,
         "{Tissue}__de_{deg_method}_for_{celltype_column}_FCandP_filtered.csv")
  log:
    "logs/{Tissue}/server_deg_table_{deg_method}_for_{celltype_column}.log"
  conda:
    "../envs/server_export.yml"
  script:
    "../Scripts/analysis_prepare_server_degs.R"

rule server_all:
  input:
    expand(join(SERVER_DIR, "{Tissue}__AnnotatedObject.h5ad"), Tissue=TISSUES),
    expand(join(SERVER_DIR, "{Tissue}.rds"), Tissue=TISSUES),
    expand(join(SERVER_DIR, "{Tissue}_metadata.csv"), Tissue=TISSUES),
    expand(join(SERVER_DIR, "highly_variable_genes__{Tissue}.csv"), Tissue=TISSUES),
    expand(join(SERVER_DIR,
                "{Tissue}__de_{deg_method}_for_{celltype_column}_FCandP_filtered.csv"),
           Tissue=TISSUES,
           deg_method=SERVER_DEG_METHOD,
           celltype_column=SERVER_CELLTYPE_COLUMN)
