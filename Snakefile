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


# Machine-specific locations, resolved once here so that the rule files never
# contain absolute paths. Override on the command line with
#   snakemake --config data_root=... loom_dir=...
def resolve_path(key, required=True):
  """First existing candidate for a Paths entry (a string or a list of them)."""
  candidates = config.get(key, config["Paths"][key])
  if isinstance(candidates, str):
    candidates = [candidates]
  for candidate in candidates:
    if exists(candidate):
      return candidate
  if required:
    raise Exception(
      f"None of the configured {key} locations exist: {candidates}. "
      f"Set Paths.{key} in general.config.yaml or pass --config {key}=/path"
    )
  return candidates[0]

DATA_ROOT = resolve_path("data_root")
# The velocity rules are opt-in, so a missing loom directory must not stop the
# rest of the workflow from being planned.
LOOM_DIR  = resolve_path("loom_dir", required=False)


TISSUES =["BAT", "Blood", "Bone", "Diaphragm","Eye", "GAT", "Heart_Atria", "Heart_Ventricles",  "Large_Intestine", "Limb_Muscle",  "Lung", "Marrow", "MAT","Myeloid_Cerebellum", "Myeloid_Forebrain", "Myeloid_Hippocampus", "Non-myeloid_Hippocampus", "Non-myeloid_Cerebellum", "Non-myeloid_Forebrain", "Pancreas", "SCAT", "Skeletal_Stem_Cells","Liver"]

def rank_methods_for(deg_method):
    """GSEA rankings that are valid for a given DE method.

    "stat" ranks on the moderated test statistic from the donor-level
    pseudobulk fit. Seurat's Wilcoxon test produces no such statistic, so for
    deg_method="wilcox" the combination is not merely uninformative - it
    raises in compute_rank_score(). Filtering here keeps the DAG from
    requesting a job that cannot succeed.

    The interaction fit is limma-voom pseudobulk too and carries the same
    moderated statistic (as t__interaction), so "stat" is valid for it. It is
    listed here for correctness; the interaction's own target rule requests
    that one combination directly rather than going through expand_methods_ranks.
    """
    ranks = list(config["GSEA"]["rank_method"])
    if deg_method not in ("limma-voom", "interaction"):
        ranks = [r for r in ranks if r != "stat"]
    return ranks


def expand_methods_ranks(template, **kwargs):
    """expand() over the VALID (deg_method, rank_method) pairs only.

    Use instead of passing deg_method= and rank_method= to a single expand(),
    which takes their full product and so includes wilcox x stat.
    """
    out = []
    for dm in config["DEG"]["method"]:
        out += expand(template, deg_method=dm,
                      rank_method=rank_methods_for(dm), **kwargs)
    return out


#include: "rules/preprocessing.Snakefile"
#include: "rules/annotation.Snakefile"
include: "rules/analysis.Snakefile"
include: "rules/plotting.Snakefile"
include: "rules/provenance.Snakefile"
include: "rules/paper.Snakefile"
include: "rules/server.Snakefile"
# remove: "Aorta", "Kidney","Mammary",, "Thymus", "Spleen"

# The group x age interaction is carried through the pathway rules in the
# deg_method slot: PathwayAnalysis_Python_New.py keys both its input and its
# output path off that wildcard, so ranking the interaction statistic needs no
# change to the GSEA script or rule. It is a different MODEL, not a different
# DE test, so it is NOT in config["DEG"]["method"] -- rule performDEGAnalysis
# carries its own, narrower constraint, which is what keeps the two rules that
# can write de_*_for_*.csv from being ambiguous.
RANKABLE_METHODS = list(config["DEG"]["method"]) + ["interaction"]

wildcard_constraints:
    deg_method     = "|".join(RANKABLE_METHODS),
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
    # Valid (deg_method, rank_method) pairs only - "stat" is pseudobulk-only.
    expand_methods_ranks("Results/{Tissue}/Pathways/pathways_{deg_method}_for_{celltype_column}_preranked_{rank_method}_{gene_sets}_{direction}.csv", celltype_column = config["DEG"]["celltype_column"], gene_sets = config["GSEA"]["gene_sets"], direction = config["GSEA"]["direction"], Tissue = TISSUES),
    # Descriptive pseudobulk fold-changes (no inference) for the cell types
    # pbDS cannot fit. Never used for DEG counts, thresholds or enrichment.
    expand("Results/{Tissue}/DEGs/pseudobulk_logfc_for_{celltype_column}.csv", Tissue = TISSUES, celltype_column = config["DEG"]["celltype_column"]),
    # Per-animal log-CPM for the genes called DE in the pooled contrast, which
    # answers the reviewer's request for per-mouse consistency. limma-voom only:
    # this is donor-level validation of the pseudobulk calls, so a Wilcoxon gene
    # list would be the wrong input. The rule takes the FILTERED DEG table as an
    # input, so every DEG re-run invalidates it -- it has to be requested here,
    # or it silently keeps serving numbers derived from a superseded gene list.
    expand("Results/{Tissue}/DEGs/per_mouse_pseudobulk_limma-voom_for_{celltype_column}.csv", Tissue = TISSUES, celltype_column = config["DEG"]["celltype_column"]),
    expand("Results/{Tissue}/figures/CellChat/{comparison}/comparative_figures.pdf", comparison = config["Comparisons"], Tissue = TISSUES),
    expand("Results/{Tissue}/QPCA_values.csv", Tissue = TISSUES),
    expand("Results/{Tissue}/figures/QPCA_results.pdf", Tissue = TISSUES),
    # Cell-type level PVCA. Requested explicitly so the aggregate is rebuilt even
    # when no figure that reads it is being made; it used to be a hand-made file
    # outside the DAG and went stale unnoticed.
    "Results/QPCA_Celltype_Tissue.csv",
    expand("Results/{Tissue}/CelltypeComposition_{celltype_column}.csv", Tissue = TISSUES, celltype_column = "Overview_CellID"),
    # Results/{Tissue}/velocity/{Tissue}.h5ad is no longer requested here.
    # It had two readers: rna_velocity, which left the manuscript on
    # 2026-12-08 (see the note on `rule all`), and the server bundle, which
    # now writes its own sparse h5ad in rules/server.Snakefile. Building 23
    # DENSE h5ad files on every run -- analysis_export_to_h5ad.R does
    # t(as.matrix(.)) -- served nothing. `snakemake velocity_all` still builds
    # the ones velocity needs, through rna_velocity's input.
    # Supplementary data tables. Produced by generate_supplementary_tables in
    # rules/plotting.Snakefile, but they are analysis outputs rather than
    # figures, and they were previously reachable only as an explicit target.
    # Data S3 (marker genes) is deliberately absent: it has its own rule and is
    # run separately overnight.
    # The series was renumbered on 2026-12-13 to the order of first mention in
    # the manuscript, so the descriptive suffix and not the number says what a
    # file holds. The old numbers, for anyone reading a draft that predates it:
    # S5->S6, S6->S8, S7->S5, S8->S7, S11->S13, S12->S11, S13->S12.
    "SupplementaryTables/DataS1_SampleOverview.csv",
    "SupplementaryTables/DataS4_CellTypeTaxonomy.csv",
    "SupplementaryTables/DataS5_PseudobulkDEGs.csv.gz",
    "SupplementaryTables/DataS6_DEGResults.csv.gz",
    "SupplementaryTables/DataS7_ORAResults.csv.gz",
    "SupplementaryTables/DataS8_PathwayResults.csv.gz",
    "SupplementaryTables/DataS9_DonorCountsPerCellType.csv",
    "SupplementaryTables/DataS10_InteractionModelResults.csv.gz",
    # Data S11 is the exception to the comment above: it comes from
    # mirna_target_values in rules/paper.Snakefile, which writes it alongside
    # the Discussion's keyed numbers so the two cannot disagree.
    "SupplementaryTables/DataS11_miRNATargetCellTypes.csv",
    # Data S12 (the ranking-robustness table, called Table S2 until 2026-12-10
    # and Data S13 until the renumbering) comes from
    # combine_ranking_robustness_table. It was reachable only as an explicit
    # target, so a default build left the supplement one table short of what
    # the Methods cite.
    "SupplementaryTables/DataS12_GSEA_Ranking_Robustness.csv",
    "SupplementaryTables/DataS13_CellsPerMousePerCellType.csv",
    #expand("Results/Marrow/figures/trajectory_analysis/{comparison}/{group}_trajectory.pdf", comparison = "group", group = ["HC", "LAR"])


# default_target marks this as what a bare `snakemake` builds.
#
# Without it Snakemake takes the FIRST rule it encounters as the default, and
# the include: statements above run before this point, so the default target
# was rules/analysis.Snakefile's first rule (evaluateCellTypeComposition)
# rather than this one. A bare `snakemake` then rebuilt that single rule,
# found its output present and reported "Nothing to be done (all requested
# files are present and up to date)" - while figures were missing or stale.
# The message is accurate about the rule it was actually asked for, which is
# what made it so misleading.
#
# The includes cannot simply be moved below this rule: the `rules.*`
# references on the next lines require those files to have been included
# already.
rule all:
  default_target: True
  input:
    rules.analysis_all.input,
    rules.plotting_all.input,
    # Final multi-panel figures, previously assembled by hand outside the DAG.
    rules.assemble_figures.output,
    # The manuscript, rendered from paper.qmd with live numbers, and the
    # submission folder that carries it beside the figures and tables under
    # their manuscript numbers. Both were named targets until now, which is
    # how the figures and the text could be rebuilt out of step with each
    # other. submission_folder depends on paper.md, so naming it here is
    # strictly speaking enough; paper.md is listed as well because it is the
    # output a reader of this rule is looking for.
    rules.paper_all.input,
    rules.submission_folder.output,
    # Records the conda environments that produced everything above, so the
    # version numbers in the Methods can be checked against what actually ran.
    "provenance/software_versions.tsv",
    "provenance/software_versions.md",
    "provenance/env_lockfiles.done"
    # RNA velocity is no longer part of the manuscript. The bone-marrow
    # embedding was dropped on 2026-12-08 under Reviewer 1's major comment 2
    # (two mice per condition x age group, one in the 8-month ground arm, and
    # 83 velocity-eligible flight cells against 4,294 ground), so its four
    # targets are no longer requested here. The rules themselves are kept --
    # `snakemake velocity_all` still builds them -- because the analysis is
    # sound as a description and only its interpretation was unsupportable.


# RNA velocity — currently only Marrow has loom files
rule velocity_all:
  input:
    expand("Plots_For_Paper/AgeResponse/velocity_{Tissue}_embedding_stream.svg", Tissue = ["Marrow"]),
    expand("Plots_For_Paper/AgeResponse/velocity_{Tissue}_latent_time.svg", Tissue = ["Marrow"]),
    expand("Plots_For_Paper/Supplementary/velocity_{Tissue}_by_arm.svg", Tissue = ["Marrow"]),
    expand("Analysis/velocity_{Tissue}_per_cell.csv", Tissue = ["Marrow"])

