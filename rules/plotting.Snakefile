##############################################################################
# Plotting rules — all scripts run from the project root as CWD
# Prerequisites produce intermediate data; Figure rules produce paper figures
##############################################################################

SEURAT_DATA = "/local/s8frgran/Space_Mice_SingleCell/data/data"
INTEGRATED_RDS         = SEURAT_DATA + "/Complete_Dataset/AnnotatedObject_cleaned_union_new_2.rds"
INTEGRATED_DETAILS_RDS         = SEURAT_DATA + "/Complete_Dataset/AnnotatedObject_cleaned_union_new_2.rds"
#INTEGRATED_DETAILS_RDS = SEURAT_DATA + "/Complete_Dataset/AnnotatedObject_cleaned_union_all_Details.rds"


##############################################################################
# Prerequisites
##############################################################################

rule integrate_tissues:
    input:
        expand(SEURAT_DATA + "/{Tissue}/AnnotatedObject_cleaned_wAgeGroup.rds", Tissue=TISSUES)
    output:
        INTEGRATED_RDS
    conda:
        "../envs/environment_single_cell_analysis.yml"
    shell:
        "Rscript Unknown_Rscripts/Integrate_Tissues.R"


rule add_cellontology_details:
    input:
        INTEGRATED_RDS
    output:
        INTEGRATED_DETAILS_RDS
    conda:
        "../envs/environment_single_cell_analysis.yml"
    script:
        "../Scripts/analysis_add_cellontology_details.R"




rule get_specific_subsets_space:
    input:
        expand("Results/{Tissue}/DEGs/de_wilcox_for_{celltype_column}.csv",
               Tissue=TISSUES, celltype_column=config["DEG"]["celltype_column"])
    params:
        tissues         = TISSUES,
        deg_method      = "wilcox",
        celltype_column = config["DEG"]["celltype_column"]
    output:
        "Analysis/Space_Overlap.csv",
        "Analysis/Celltype_Specific_Space.csv",
        "Analysis/Cellcluster_Specific_Space.csv",
        "Analysis/Tissue_Specific_Space.csv"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Scripts/analysis_get_specific_subsets_space.R"


rule get_specific_subsets_age:
    input:
        expand("Results/{Tissue}/DEGs/de_wilcox_for_{celltype_column}.csv",
               Tissue=TISSUES, celltype_column=config["DEG"]["celltype_column"])
    params:
        tissues         = TISSUES,
        deg_method      = "wilcox",
        celltype_column = config["DEG"]["celltype_column"]
    output:
        "Analysis/Age_Specific.csv",
        "Analysis/Celltype_Specific_Age.csv",
        "Analysis/Cellcluster_Specific_Age.csv",
        "Analysis/Tissue_Specific_Age.csv"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Scripts/analysis_get_specific_subsets_age.R"


rule get_interaction_model_age:
    input:
        expand("{data_dir}/{Tissue}/AnnotatedObject_cleaned_wAgeGroup.rds",
               data_dir=SEURAT_DATA, Tissue=TISSUES)
    params:
        tissues  = TISSUES,
        data_dir = SEURAT_DATA
    output:
        "Analysis/Condition_Age_MixedModel.csv"
    conda:
        "../envs/single_cell_R_diffexp.yml"
    script:
        "../Scripts/analysis_interaction_model_age.R"


rule plot_supp_interaction_validation:
    input:
        "Analysis/Age_Specific.csv",
        "Analysis/Condition_Age_MixedModel.csv"
    output:
        "Plots_For_Paper/Supplementary/Interaction_Model_Validation.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/FigureSupp_InteractionValidation.R"


rule perform_ora_space:
    input:
        "Analysis/Space_Overlap.csv",
        "Analysis/Celltype_Specific_Space.csv",
        "Analysis/Cellcluster_Specific_Space.csv",
        "Analysis/Tissue_Specific_Space.csv"
    output:
        "Analysis/ORA_tissue_Space.csv",
        "Analysis/ORA_tissue_up_Space.csv",
        "Analysis/ORA_tissue_down_Space.csv",
        "Analysis/ORA_cellCluster_Space.csv",
        "Analysis/ORA_cellCluster_up_Space.csv",
        "Analysis/ORA_cellCluster_down_Space.csv"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/PerformORA_Figure3.R"


rule perform_ora_age:
    input:
        "Analysis/Age_Specific.csv",
        "Analysis/Celltype_Specific_Age.csv",
        "Analysis/Cellcluster_Specific_Age.csv",
        "Analysis/Tissue_Specific_Age.csv"
    output:
        "Analysis/ORA_tissue_Age.csv",
        "Analysis/ORA_tissue_up_Age.csv",
        "Analysis/ORA_tissue_down_Age.csv",
        "Analysis/ORA_cellCluster_Age.csv",
        "Analysis/ORA_cellCluster_up_Age.csv",
        "Analysis/ORA_cellCluster_down_Age.csv"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/PerformORA_Figure4.R"


rule plot_ora_space:
    input:
        "Analysis/ORA_tissue_Space.csv",
        "Analysis/ORA_tissue_up_Space.csv",
        "Analysis/ORA_tissue_down_Space.csv",
        "Analysis/ORA_cellCluster_Space.csv",
        "Analysis/ORA_cellCluster_up_Space.csv",
        "Analysis/ORA_cellCluster_down_Space.csv"
    params:
        deg_method = "wilcox",
        database   = "GO_BP",
        sort_by    = "padj"
    output:
        directory("Plots_For_Paper/ORA_Space")
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/PlotORA_Space.R"


rule plot_ora_age:
    input:
        "Analysis/ORA_tissue_Age.csv",
        "Analysis/ORA_tissue_up_Age.csv",
        "Analysis/ORA_tissue_down_Age.csv",
        "Analysis/ORA_cellCluster_Age.csv",
        "Analysis/ORA_cellCluster_up_Age.csv",
        "Analysis/ORA_cellCluster_down_Age.csv"
    params:
        deg_method = "wilcox",
        database   = "GO_BP",
        sort_by    = "padj"
    output:
        directory("Plots_For_Paper/ORA_Age")
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/PlotORA_Age.R"


rule plot_markers_overview:
    input:
        expand(SEURAT_DATA + "/{Tissue}/AnnotatedObject_cleaned_wAgeGroup.rds", Tissue=TISSUES)
    output:
        directory("CheckAndFixAnnotation/ManualAnnotation_Marker")
    conda:
        "../envs/environment_single_cell_analysis.yml"
    script:
        "../CheckAndFixAnnotation/PlotMarkers_Overview.R"


rule assemble_s2_marker_dotplots:
    input:
        "CheckAndFixAnnotation/ManualAnnotation_Marker"
    output:
        "Plots_For_Paper/Supplementary/S2/MarkerDotplots.pdf"
    shell:
        "cp {input}/All_Tissues_Combined_Dotplot.pdf {output}"


##############################################################################
# Figure 1
##############################################################################

rule plot_figure1c:
    input:
        expand(SEURAT_DATA + "/{Tissue}/AnnotatedObject_cleaned_wAgeGroup.rds", Tissue=TISSUES)
    params:
        tissues = TISSUES
    output:
        "Plots_For_Paper/Figure1/Number_Cells_Overview.pdf",
        "Plots_For_Paper/Figure1/Number_Cells_Overview_noLegend.pdf"
    conda:
        "../envs/environment_single_cell_analysis.yml"
    script:
        "../Plotting/Figure1c.R"


rule plot_figure1d:
    input:
        INTEGRATED_RDS
    output:
        "Plots_For_Paper/Figure1/Overview_CellID_DimPlot_NR.png",
        "Plots_For_Paper/Figure1/Overview_tissue_DimPlot_NR_wLegend.png",
        "Plots_For_Paper/Figure1/Overview_age_DimPlot_NR.png",
        "Plots_For_Paper/Figure1/Overview_group_DimPlot_NR.png",
        "Plots_For_Paper/Figure1/Overview_tissue_celltype_labeled_DimPlot.png",
        "Plots_For_Paper/Figure1/Overview_tissue_celltype_labeled_DimPlot.rds"
    conda:
        "../envs/environment_single_cell_analysis.yml"
    script:
        "../Plotting/Figure1d.R"


# S6: ONE combined figure — overview + HC & LAR circle plots for 4 pathways
rule plot_supp5_cellchat_scat:
    input:
        SEURAT_DATA + "/SCAT/AnnotatedObject_cleaned_wAgeGroup.rds",
        "Results/SCAT/CellChat/cellchat_objects.rds"
    output:
        "Plots_For_Paper/CellChat/CellChat_SCAT_S5_Overview.pdf",
        "Plots_For_Paper/CellChat/CellChat_SCAT_PECAM1_HC.pdf",
        "Plots_For_Paper/CellChat/CellChat_SCAT_PECAM1_LAR.pdf",
        "Plots_For_Paper/CellChat/CellChat_SCAT_LAMININ_HC.pdf",
        "Plots_For_Paper/CellChat/CellChat_SCAT_LAMININ_LAR.pdf",
        "Plots_For_Paper/CellChat/CellChat_SCAT_ICAM_HC.pdf",
        "Plots_For_Paper/CellChat/CellChat_SCAT_ICAM_LAR.pdf",
        "Plots_For_Paper/CellChat/CellChat_SCAT_THBS_HC.pdf",
        "Plots_For_Paper/CellChat/CellChat_SCAT_THBS_LAR.pdf"
    conda:
        "../envs/cellchat.yml"
    script:
        "../Plotting/FigureSupp5_CellChat_SCAT_Combined.R"


# S4: ONE figure — fixed parameters (signed_p / go / all)
rule plot_supp4_pseudobulk_validation:
    input:
        expand("Results/{Tissue}/DEGs/de_limma-voom_for_{celltype_column}_FCandP_filtered.csv",
               Tissue=TISSUES, celltype_column=config["DEG"]["celltype_column"]),
        expand("Results/{Tissue}/DEGs/de_wilcox_for_{celltype_column}_FCandP_filtered.csv",
               Tissue=TISSUES, celltype_column=config["DEG"]["celltype_column"]),
        expand("Results/{Tissue}/Pathways/pathways_limma-voom_for_{celltype_column}_preranked_signed_p_go_all.csv",
               Tissue=TISSUES, celltype_column=config["DEG"]["celltype_column"])
    params:
        tissues         = TISSUES,
        celltype_column = config["DEG"]["celltype_column"],
        gene_sets       = "go",
        rank_method     = "signed_p",
        direction       = "all"
    output:
        "Plots_For_Paper/Supplementary/S4/PseudobulkValidation.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/FigureSupp4_PseudobulkValidation.R"


# S4 is now just the pseudobulk validation panels A-C (no pathway heatmap)
# The pathway heatmaps moved to S6


rule plot_supp3_cluster_composition:
    input:
        INTEGRATED_RDS
    output:
        "Plots_For_Paper/Supplementary/S3/ClusterComposition.pdf"
    conda:
        "../envs/environment_single_cell_analysis.yml"
    script:
        "../Plotting/FigureSupp1_AnnotationWorkflow.R"


rule plot_figure1e:
    input:
        expand(SEURAT_DATA + "/{Tissue}/AnnotatedObject_cleaned_wAgeGroup.rds", Tissue=TISSUES)
    params:
        tissues = TISSUES
    output:
        "Plots_For_Paper/Figure1/DotPlot_CellGroups.pdf"
    conda:
        "../envs/environment_single_cell_analysis.yml"
    script:
        "../Plotting/Figure_1E.R"


rule plot_figure1f:
    input:
        "Results/QPCA_Celltype_Tissue.csv",
        expand("Results/{Tissue}/QPCA_values.csv", Tissue=TISSUES)
    params:
        tissues = TISSUES
    output:
        "Plots_For_Paper/Figure1/QPCA_compariative.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/Figure1F.R"


rule plot_figure1g:
    input:
        expand("Results/{Tissue}/DEGs/de_{{deg_method}}_for_{{celltype_column}}.csv", Tissue=TISSUES)
    params:
        tissues = TISSUES,
        deg_method = "{deg_method}",
        celltype_column = "{celltype_column}"
    output:
        "Plots_For_Paper/Figure1/CorrelationAGandSP_{deg_method}_{celltype_column}.pdf",
        "Plots_For_Paper/Figure1/LegendTissues_{deg_method}_{celltype_column}.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/Figure1G.R"


##############################################################################
# Figure 2
##############################################################################

rule plot_figure2a:
    input:
        expand("Results/{Tissue}/DEGs/de_{{deg_method}}_for_{{celltype_column}}_FCandP_filtered.csv", Tissue=TISSUES)
    params:
        tissues = TISSUES,
        deg_method = "{deg_method}",
        celltype_column = "{celltype_column}"
    output:
        "Plots_For_Paper/Figure2/BarplotNumberDEGsPerTissue_SP_{deg_method}_{celltype_column}.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/Figure2A.R"


rule plot_figure2b:
    input:
        expand("Results/{Tissue}/DEGs/de_{{deg_method}}_for_{{celltype_column}}_FCandP_filtered.csv", Tissue=TISSUES)
    params:
        tissues = TISSUES,
        deg_method = "{deg_method}",
        celltype_column = "{celltype_column}"
    output:
        "Plots_For_Paper/Figure2/ScatterPlotNumDEGs_4vs9_{deg_method}_{celltype_column}.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/Figure2B.R"


rule plot_figure2c:
    input:
        expand("Results/{Tissue}/DEGs/de_{{deg_method}}_for_{{celltype_column}}_FCandP_filtered.csv", Tissue=TISSUES)
    params:
        tissues = TISSUES,
        deg_method = "{deg_method}",
        celltype_column = "{celltype_column}"
    output:
        "Plots_For_Paper/Figure2/Histogram_mRNA_freq_{deg_method}_{celltype_column}.pdf",
        "Plots_For_Paper/Supplementary/Systemic_Genes_Heatmap_{deg_method}_{celltype_column}.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/Figure2C.R"


rule plot_deg_summary:
    input:
        expand("Results/{Tissue}/DEGs/de_{{deg_method}}_for_{{celltype_column}}_FCandP_filtered.csv", Tissue=TISSUES),
        expand("Results/{Tissue}/DEGs/de_wilcox_for_{{celltype_column}}_FCandP_filtered.csv", Tissue=TISSUES)
    params:
        tissues = TISSUES,
        deg_method = "{deg_method}",
        ref_method = "wilcox",
        celltype_column = "{celltype_column}",
        n_threshold = 40
    output:
        "Plots_For_Paper/Supplementary/DEG_Summary_Heatmap_{deg_method}_{celltype_column}.pdf",
        "Plots_For_Paper/Supplementary/DEG_Summary_NDEGs_{deg_method}_{celltype_column}.pdf",
        "Plots_For_Paper/Supplementary/DEG_Summary_AvgFC_{deg_method}_{celltype_column}.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/FigureS_DEGSummary.R"


rule plot_figure2d:
    input:
        SEURAT_DATA + "/SCAT/AnnotatedObject_cleaned_wAgeGroup.rds"
    output:
        "Plots_For_Paper/Figure2/DotPlotRibosomal.pdf"
    conda:
        "../envs/environment_single_cell_analysis.yml"
    script:
        "../Plotting/Figure2D.R"


rule plot_figure2e:
    input:
        expand("Results/{Tissue}/Pathways/pathways_{{deg_method}}_for_{{celltype_column}}_preranked_{{rank_method}}_{{gene_sets}}_{{direction}}.csv",
               Tissue=TISSUES)
    params:
        tissues = TISSUES,
        deg_method = "{deg_method}",
        celltype_column = "{celltype_column}",
        gene_sets = "{gene_sets}",
        direction = "{direction}",
        rank_method = "{rank_method}"
    output:
        "Plots_For_Paper/Figure2/pathway_alternatives/Pathway_SP_colored_{deg_method}_{celltype_column}_{rank_method}_{gene_sets}_{direction}.pdf",
        "Plots_For_Paper/Figure2/GSEA_top20/{deg_method}/{gene_sets}/{rank_method}/{direction}/SPY_SPO_top20_barplot_{celltype_column}.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/Figure2E.R"


rule plot_figure2e_primary:
    input:
        expand("Results/{Tissue}/Pathways/pathways_wilcox_for_{celltype_column}_preranked_signed_p_go_all.csv",
               Tissue=TISSUES, celltype_column=config["DEG"]["celltype_column"])
    params:
        tissues         = TISSUES,
        deg_method      = "wilcox",
        celltype_column = config["DEG"]["celltype_column"],
        gene_sets       = "go",
        direction       = "all",
        rank_method     = "signed_p"
    output:
        expand("Plots_For_Paper/Figure2/Pathway_SP_colored_wilcox_{celltype_column}_signed_p_go_all.pdf",
               celltype_column=config["DEG"]["celltype_column"]),
        expand("Plots_For_Paper/Figure2/GSEA_top20/wilcox/go/signed_p/all/SPY_SPO_top20_barplot_{celltype_column}.pdf",
               celltype_column=config["DEG"]["celltype_column"])
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/Figure2E.R"


##############################################################################
# Figure 3
##############################################################################

rule plot_figure3a:
    input:
        "Analysis/Space_Overlap.csv",
        "Analysis/Celltype_Specific_Space.csv",
        "Analysis/Cellcluster_Specific_Space.csv",
        "Analysis/Tissue_Specific_Space.csv"
    output:
        "Plots_For_Paper/Figure3/Upset_Gene_Groups.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/Figure3A.R"


rule plot_figure3b:
    input:
        "Analysis/Tissue_Specific_Space.csv"
    output:
        "Plots_For_Paper/Figure3/Number_Specific_Tissue_DEGs.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/Figure3B.R"


rule plot_figure3c:
    input:
        "Analysis/Cellcluster_Specific_Space.csv"
    output:
        "Plots_For_Paper/Figure3/Number_Specific_CellGroup_DEGs.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/Figure3C.R"


rule plot_figure3ef:
    input:
        "Analysis/ORA_cellCluster_up_Space.csv",
        "Analysis/ORA_cellCluster_down_Space.csv",
        "Analysis/Cellcluster_Specific_Space.csv",
        "Analysis/ORA_tissue_up_Space.csv",
        "Analysis/ORA_tissue_down_Space.csv",
        "Analysis/Tissue_Specific_Space.csv",
        "data/colors.csv"
    output:
        "Plots_For_Paper/Figure3/ORA_CellCluster_ByTissue.pdf",
        "Plots_For_Paper/Figure3/ORA_Tissue_ByCelltype.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/Figure3EF.R"


rule plot_figure3d:
    input:
        "Analysis/ORA_cellCluster_Space.csv",
        "Analysis/Cellcluster_Specific_Space.csv"
    output:
        "Plots_For_Paper/Figure3/Pathways_CellCluster.pdf",
        "Plots_For_Paper/Figure3/Pathways_CellCluster_Supplement.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/Figure3D.R"


rule plot_figure3e:
    input:
        "Analysis/Celltype_Specific_Space.csv",
        "Analysis/Space_Overlap.csv"
    output:
        "Plots_For_Paper/Figure3/Overview_Specific_RNA.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/Figure3E.R"


##############################################################################
# Figure 4
##############################################################################

rule plot_figure4a:
    input:
        expand("Results/{Tissue}/DEGs/de_{{deg_method}}_for_{{celltype_column}}_FCandP_filtered.csv", Tissue=TISSUES)
    params:
        tissues = TISSUES,
        deg_method = "{deg_method}",
        celltype_column = "{celltype_column}"
    output:
        "Plots_For_Paper/Figure4/BarplotNumberDEGsPerTissue_AG_{deg_method}_{celltype_column}.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/Figure4A.R"


rule plot_figure4b:
    input:
        expand("Results/{Tissue}/DEGs/de_{{deg_method}}_for_{{celltype_column}}_FCandP_filtered.csv", Tissue=TISSUES)
    params:
        tissues = TISSUES,
        deg_method = "{deg_method}",
        celltype_column = "{celltype_column}"
    output:
        "Plots_For_Paper/Figure4/ScatterPlotNumDEGs_HCvsLAR_{deg_method}_{celltype_column}.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/Figure4B.R"


rule plot_figure4c:
    input:
        expand("Results/{Tissue}/DEGs/de_{{deg_method}}_for_{{celltype_column}}.csv", Tissue=TISSUES)
    params:
        tissues = TISSUES,
        deg_method = "{deg_method}",
        celltype_column = "{celltype_column}"
    output:
        "Plots_For_Paper/Figure4/Significant_Correlations_AG_{deg_method}_{celltype_column}.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/Figure4C.R"


rule plot_figure4e:
    input:
        expand("Results/{Tissue}/Pathways/pathways_{{deg_method}}_for_{{celltype_column}}_preranked_{{rank_method}}_{{gene_sets}}_{{direction}}.csv",
               Tissue=TISSUES)
    params:
        tissues = TISSUES,
        deg_method = "{deg_method}",
        celltype_column = "{celltype_column}",
        gene_sets = "{gene_sets}",
        direction = "{direction}",
        rank_method = "{rank_method}"
    output:
        "Plots_For_Paper/Figure4/pathway_alternatives/Pathway_AG_colored_{deg_method}_{celltype_column}_{rank_method}_{gene_sets}_{direction}.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/Figure4E.R"


rule plot_figure4e_primary:
    input:
        expand("Results/{Tissue}/Pathways/pathways_wilcox_for_{celltype_column}_preranked_signed_p_go_all.csv",
               Tissue=TISSUES, celltype_column=config["DEG"]["celltype_column"])
    params:
        tissues         = TISSUES,
        deg_method      = "wilcox",
        celltype_column = config["DEG"]["celltype_column"],
        gene_sets       = "go",
        direction       = "all",
        rank_method     = "signed_p"
    output:
        expand("Plots_For_Paper/Figure4/Pathway_AG_colored_wilcox_{celltype_column}_signed_p_go_all.pdf",
               celltype_column=config["DEG"]["celltype_column"])
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/Figure4E.R"


rule plot_figure4g:
    input:
        expand("Results/{Tissue}/DEGs/de_wilcox_for_{celltype_column}.csv",
               Tissue=TISSUES, celltype_column=config["DEG"]["celltype_column"]),
        "data/Celltypes_Tissues.csv"
    params:
        tissues         = TISSUES,
        deg_method      = "wilcox",
        celltype_column = config["DEG"]["celltype_column"]
    output:
        expand("Plots_For_Paper/Figure4/DotPlot_SpecificityScore_wilcox_{celltype_column}.pdf",
               celltype_column=config["DEG"]["celltype_column"])
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/Figure4G.R"


rule plot_figure4h:
    input:
        "Analysis/Cellcluster_Specific_Age.csv"
    output:
        "Plots_For_Paper/Figure4/Number_Specific_CellGroup_DEGs_Age.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/Figure4H.R"


rule plot_figure4i:
    input:
        "Analysis/ORA_cellCluster_Age.csv",
        "Analysis/Cellcluster_Specific_Age.csv"
    output:
        "Plots_For_Paper/Figure4/Pathways_CellCluster_Age.pdf",
        "Plots_For_Paper/Figure4/Pathways_CellCluster_SupplementAge.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/Figure4I.R"


##############################################################################
# Figure 2G + Supplementary 3: CellChat SCAT
##############################################################################

rule plot_figure2g_supp3:
    input:
        SEURAT_DATA + "/SCAT/AnnotatedObject_cleaned_wAgeGroup.rds",
        SEURAT_DATA + "/CellChat_installed.flag"
    output:
        "Plots_For_Paper/CellChat/CellChat_SCAT_Overview.pdf",
        "Plots_For_Paper/CellChat/CellChat_SCAT_COLLAGEN_HC.pdf",
        "Plots_For_Paper/CellChat/CellChat_SCAT_COLLAGEN_LAR.pdf",
        "Results/SCAT/CellChat/cellchat_objects.rds"
    conda:
        "../envs/cellchat.yml"
    script:
        "../Plotting/Figure2G_Supp3_CellChat_SCAT.R"


##############################################################################
# Supplementary 7: CellChat Marrow
##############################################################################

rule plot_figureSupp7:
    input:
        SEURAT_DATA + "/Marrow/AnnotatedObject_cleaned_wAgeGroup.rds",
        SEURAT_DATA + "/CellChat_installed.flag"
    output:
        "Plots_For_Paper/CellChat/CellChatMarrow_Circle_HC_young.pdf",
        "Plots_For_Paper/CellChat/CellChatMarrow_Overview_HC.pdf",
        "Plots_For_Paper/CellChat/CellChatMarrow_Overview_LAR.pdf",
        "Plots_For_Paper/CellChat/CellChatMarrow_Circle_LAR_young.pdf",
        "Plots_For_Paper/CellChat/CellChatMarrow_Circle_HC_old.pdf",
        "Plots_For_Paper/CellChat/CellChatMarrow_Circle_LAR_old.pdf"
    conda:
        "../envs/cellchat.yml"
    script:
        "../Plotting/FigureSupp7_CellChat_Marrow.R"


##############################################################################
# Figure 4G + Supplementary 9: Cosine similarity
##############################################################################

rule plot_figureSupp9_similarity:
    input:
        expand("Results/{Tissue}/DEGs/de_wilcox_for_{celltype_column}.csv",
               Tissue=TISSUES, celltype_column=config["DEG"]["celltype_column"]),
        "data/Celltypes_Tissues.csv",
        "data/colors.csv"
    params:
        tissues         = TISSUES,
        deg_method      = "wilcox",
        celltype_column = config["DEG"]["celltype_column"]
    output:
        "Plots_For_Paper/Supplementary/S15/Similarities_Tissues.pdf",
        "Plots_For_Paper/Supplementary/S14C_Similarities_Celltypes.pdf",
        directory("Plots_For_Paper/Supplementary/SimilarityHeatmaps"),
        "Plots_For_Paper/Supplementary/S15/FullSimilarityHeatmap.pdf",
        "Plots_For_Paper/Supplementary/S15/WithinAcross_Similarity.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/FigureSupp9_Similarity.R"


##############################################################################
# Supplementary Figures
##############################################################################

rule plot_figureS1a:
    input:
        INTEGRATED_DETAILS_RDS
    output:
        "Plots_For_Paper/Supplementary/CirclePlotCl9.pdf",
        "Plots_For_Paper/Supplementary/CirclePlotCl3.pdf",
        "Plots_For_Paper/Supplementary/CirclePlotCl1.pdf"
    conda:
        "../envs/environment_single_cell_analysis.yml"
    script:
        "../Plotting/FigureS1A.R"


rule plot_figureS1b:
    input:
        INTEGRATED_DETAILS_RDS
    output:
        "Plots_For_Paper/Supplementary/NumberCells_Overview.pdf"
    conda:
        "../envs/environment_single_cell_analysis.yml"
    script:
        "../Plotting/FigureS1B.R"


rule plot_figureS2_2f:
    input:
        expand("Results/{Tissue}/Pathways/pathways_{{deg_method}}_for_{{celltype_column}}_preranked_{{rank_method}}_{{gene_sets}}_{{direction}}.csv",
               Tissue=TISSUES)
    params:
        tissues = TISSUES,
        deg_method = "{deg_method}",
        celltype_column = "{celltype_column}",
        gene_sets = "{gene_sets}",
        direction = "{direction}",
        rank_method = "{rank_method}"
    output:
        "Plots_For_Paper/Supplementary/pathway_alternatives/Heatmap_Pathways_SPY_{deg_method}_{celltype_column}_{rank_method}_{gene_sets}_{direction}.pdf",
        "Plots_For_Paper/Supplementary/pathway_alternatives/Heatmap_Pathways_SPO_{deg_method}_{celltype_column}_{rank_method}_{gene_sets}_{direction}.pdf",
        "Plots_For_Paper/Supplementary/pathway_alternatives/Heatmap_Pathways_Combined_{deg_method}_{celltype_column}_{rank_method}_{gene_sets}_{direction}.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/FigureS2_2F.R"


rule plot_figureS2_2f_primary:
    input:
        expand("Results/{Tissue}/Pathways/pathways_wilcox_for_{celltype_column}_preranked_signed_p_go_all.csv",
               Tissue=TISSUES, celltype_column=config["DEG"]["celltype_column"])
    params:
        tissues         = TISSUES,
        deg_method      = "wilcox",
        celltype_column = config["DEG"]["celltype_column"],
        gene_sets       = "go",
        direction       = "all",
        rank_method     = "signed_p"
    output:
        expand("Plots_For_Paper/Supplementary/Heatmap_Pathways_SPY_wilcox_{celltype_column}_signed_p_go_all.pdf",
               celltype_column=config["DEG"]["celltype_column"]),
        expand("Plots_For_Paper/Figure2/Heatmap_Pathways_SPO_wilcox_{celltype_column}_signed_p_go_all.pdf",
               celltype_column=config["DEG"]["celltype_column"]),
        expand("Plots_For_Paper/Supplementary/Heatmap_Pathways_Combined_wilcox_{celltype_column}_signed_p_go_all.pdf",
               celltype_column=config["DEG"]["celltype_column"]),
        expand("Plots_For_Paper/Supplementary/S5/Heatmap_Pathways_SPY_SPO_wilcox_{celltype_column}_signed_p_go_all.pdf",
               celltype_column=config["DEG"]["celltype_column"])
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/FigureS2_2F.R"


rule plot_supp_ecm_heatmap:
    input:
        expand("Results/{Tissue}/DEGs/de_wilcox_for_{celltype_column}.csv",
               Tissue=TISSUES, celltype_column=config["DEG"]["celltype_column"])
    params:
        tissues         = TISSUES,
        deg_method      = "wilcox",
        celltype_column = config["DEG"]["celltype_column"]
    output:
        "Plots_For_Paper/Supplementary/S7/ECM_Heatmap_SPY.pdf",
        "Plots_For_Paper/Supplementary/S7/ECM_Heatmap_SPO.pdf",
        "Plots_For_Paper/Supplementary/S7/ECM_Heatmap_Significant.pdf"
    conda:
        "../envs/plotting_minimal.yaml"
    script:
        "../Plotting/FigureSupp6_ECMHeatmap.R"


rule plot_figureS4a:
    input:
        "Analysis/Tissue_Specific_Space.csv"
    output:
        "Plots_For_Paper/Supplementary/S8/TissueSpecific_ECM_DEGs.pdf"
    conda:
        "../envs/plotting_minimal.yaml"
    script:
        "../Plotting/FigureS4A.R"


rule plot_figureS5a:
    input:
        "Analysis/Cellcluster_Specific_Space.csv"
    output:
        "Plots_For_Paper/Supplementary/S9A/CellClusterSpecific_DEGs.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/FigureS5A.R"


rule assemble_s13_age_specific:
    input:
        upset = "Plots_For_Paper/Supplementary/Upset_Gene_Groups_Age.pdf"
    output:
        "Plots_For_Paper/Supplementary/S16/Marrow_AgeChanges.pdf"
    shell:
        "cp {input.upset} {output}"


rule assemble_s12_similarity:
    input:
        panel_a = "Plots_For_Paper/Supplementary/S15/FullSimilarityHeatmap.pdf",
        panel_b = "Plots_For_Paper/Supplementary/S15/WithinAcross_Similarity.pdf",
        panel_c = "Plots_For_Paper/Supplementary/S14C_Similarities_Celltypes.pdf"
    params:
        inputs = lambda wc, input: [input.panel_a, input.panel_b, input.panel_c],
        ncol   = 2,
        labels = ["A", "B", "C"],
        widths = [0.65, 0.35]
    output:
        "Plots_For_Paper/Supplementary/S15/Similarity_AGS.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/combine_pdf_pages.R"


rule assemble_s11_pathway_heatmaps:
    input:
        ags = expand("Plots_For_Paper/Supplementary/S14A/Heatmap_Pathways_AGS_wilcox_{celltype_column}_signed_p_go_all.pdf",
               celltype_column=config["DEG"]["celltype_column"]),
        age = expand("Plots_For_Paper/Supplementary/S14B/Heatmap_Pathways_AGE_wilcox_{celltype_column}_signed_p_go_all.pdf",
               celltype_column=config["DEG"]["celltype_column"])
    params:
        inputs = lambda wc, input: [input.ags[0], input.age[0]],
        ncol   = 1,
        labels = ["A", "B"]
    output:
        "Plots_For_Paper/Supplementary/S14/ImmunePathways_AGS_AGE.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/combine_pdf_pages.R"


rule assemble_s10_cellchat_marrow:
    input:
        overview_hc  = "Plots_For_Paper/CellChat/CellChatMarrow_Overview_HC.pdf",
        overview_lar = "Plots_For_Paper/CellChat/CellChatMarrow_Overview_LAR.pdf"
    params:
        inputs  = lambda wc, input: [input.overview_hc, input.overview_lar],
        ncol    = 2,
        labels  = ["A", "B"],
        heights = [1]
    output:
        "Plots_For_Paper/Supplementary/S13/CellChat_Marrow_Age.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/combine_pdf_pages.R"


rule plot_supp9_interaction_top:
    input:
        "Analysis/Condition_Age_MixedModel.csv"
    output:
        "Plots_For_Paper/Supplementary/S12/InteractionModel_TopGenes.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/FigureSupp9_InteractionModelTop.R"


rule assemble_s9_ribosomal_scatter:
    input:
        nonribo_wilcox = expand("Plots_For_Paper/Supplementary/Deregulated_NonRibosomal_Genes_{deg_method}_{celltype_column}.pdf",
                                deg_method="wilcox", celltype_column=config["DEG"]["celltype_column"]),
        ribo_wilcox    = expand("Plots_For_Paper/Supplementary/Deregulated_Ribosomal_Genes_{deg_method}_{celltype_column}.pdf",
                                deg_method="wilcox", celltype_column=config["DEG"]["celltype_column"]),
        nonribo_lv     = expand("Plots_For_Paper/Supplementary/Deregulated_NonRibosomal_Genes_{deg_method}_{celltype_column}.pdf",
                                deg_method="limma-voom", celltype_column=config["DEG"]["celltype_column"]),
        ribo_lv        = expand("Plots_For_Paper/Supplementary/Deregulated_Ribosomal_Genes_{deg_method}_{celltype_column}.pdf",
                                deg_method="limma-voom", celltype_column=config["DEG"]["celltype_column"])
    params:
        inputs = lambda wc, input: [
            input.nonribo_wilcox[0], input.ribo_wilcox[0],
            input.nonribo_lv[0],    input.ribo_lv[0]
        ],
        ncol   = 2,
        labels = ["A", "B", "C", "D"]
    output:
        "Plots_For_Paper/Supplementary/S11/RibosomalScatter.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/combine_pdf_pages.R"


rule copy_s9b_pathways:
    input:
        "Plots_For_Paper/Figure3/Pathways_CellCluster_Supplement.pdf"
    output:
        "Plots_For_Paper/Supplementary/S10/CellCluster_Pathways.pdf"
    shell:
        "cp {input} {output}"


rule plot_figureS6:
    input:
        expand("Results/{Tissue}/DEGs/de_{{deg_method}}_for_{{celltype_column}}.csv", Tissue=TISSUES)
    params:
        tissues = TISSUES,
        deg_method = "{deg_method}",
        celltype_column = "{celltype_column}"
    output:
        "Plots_For_Paper/Supplementary/Deregulated_Ribosomal_Genes_{deg_method}_{celltype_column}.pdf",
        "Plots_For_Paper/Supplementary/Deregulated_NonRibosomal_Genes_{deg_method}_{celltype_column}.pdf",
        "Plots_For_Paper/Supplementary/Deregulated_Legend_{deg_method}_{celltype_column}.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/FigureS6.R"


rule plot_figureS8:
    input:
        expand("Results/{Tissue}/Pathways/pathways_{{deg_method}}_for_{{celltype_column}}_preranked_{{rank_method}}_{{gene_sets}}_{{direction}}.csv",
               Tissue=TISSUES)
    params:
        tissues = TISSUES,
        deg_method = "{deg_method}",
        celltype_column = "{celltype_column}",
        gene_sets = "{gene_sets}",
        direction = "{direction}",
        rank_method = "{rank_method}"
    output:
        "Plots_For_Paper/Supplementary/S14A/pathway_alternatives/Heatmap_Pathways_AGS_{deg_method}_{celltype_column}_{rank_method}_{gene_sets}_{direction}.pdf",
        "Plots_For_Paper/Supplementary/S14B/pathway_alternatives/Heatmap_Pathways_AGE_{deg_method}_{celltype_column}_{rank_method}_{gene_sets}_{direction}.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/FigureS8.R"


rule plot_figureS8_primary:
    input:
        expand("Results/{Tissue}/Pathways/pathways_wilcox_for_{celltype_column}_preranked_signed_p_go_all.csv",
               Tissue=TISSUES, celltype_column=config["DEG"]["celltype_column"])
    params:
        tissues         = TISSUES,
        deg_method      = "wilcox",
        celltype_column = config["DEG"]["celltype_column"],
        gene_sets       = "go",
        direction       = "all",
        rank_method     = "signed_p"
    output:
        expand("Plots_For_Paper/Supplementary/S14A/Heatmap_Pathways_AGS_wilcox_{celltype_column}_signed_p_go_all.pdf",
               celltype_column=config["DEG"]["celltype_column"]),
        expand("Plots_For_Paper/Supplementary/S14B/Heatmap_Pathways_AGE_wilcox_{celltype_column}_signed_p_go_all.pdf",
               celltype_column=config["DEG"]["celltype_column"])
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/FigureS8.R"


rule copy_ags_heatmap_to_figure4:
    input:
        pdf = expand("Plots_For_Paper/Supplementary/S14A/Heatmap_Pathways_AGS_wilcox_{celltype_column}_signed_p_go_all.pdf",
                     celltype_column=config["DEG"]["celltype_column"]),
        svg = expand("Plots_For_Paper/Supplementary/S14A/Heatmap_Pathways_AGS_wilcox_{celltype_column}_signed_p_go_all.svg",
                     celltype_column=config["DEG"]["celltype_column"])
    output:
        pdf = expand("Plots_For_Paper/Figure4/Heatmap_Pathways_AGS_wilcox_{celltype_column}_signed_p_go_all.pdf",
                     celltype_column=config["DEG"]["celltype_column"]),
        svg = expand("Plots_For_Paper/Figure4/Heatmap_Pathways_AGS_wilcox_{celltype_column}_signed_p_go_all.svg",
                     celltype_column=config["DEG"]["celltype_column"])
    shell:
        "cp {input.pdf} {output.pdf} && cp {input.svg} {output.svg}"


rule plot_ranking_comparison:
    input:
        expand("Results/{Tissue}/Pathways/pathways_{{deg_method}}_for_{{celltype_column}}_preranked_{rank_method}_{{gene_sets}}_{{direction}}.csv",
               Tissue=TISSUES, rank_method=config["GSEA"]["rank_method"])
    params:
        tissues       = TISSUES,
        deg_method    = "{deg_method}",
        celltype_column = "{celltype_column}",
        gene_sets     = "{gene_sets}",
        direction     = "{direction}",
        rank_methods  = config["GSEA"]["rank_method"]
    output:
        "Plots_For_Paper/Supplementary/Ranking_Comparison_{deg_method}_{celltype_column}_{gene_sets}_{direction}.pdf",
        "Plots_For_Paper/Supplementary/Ranking_Comparison_{deg_method}_{celltype_column}_{gene_sets}_{direction}.csv"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/FigureS_RankingComparison.R"


rule plot_degmethod_comparison:
    input:
        expand("Results/{Tissue}/Pathways/pathways_{deg_method}_for_{{celltype_column}}_preranked_{{rank_method}}_{{gene_sets}}_{{direction}}.csv",
               Tissue=TISSUES, deg_method=config["DEG"]["method"])
    params:
        tissues         = TISSUES,
        deg_methods     = config["DEG"]["method"],
        celltype_column = "{celltype_column}",
        rank_method     = "{rank_method}",
        gene_sets       = "{gene_sets}",
        direction       = "{direction}"
    output:
        "Plots_For_Paper/Supplementary/DEGMethod_Comparison_{celltype_column}_{rank_method}_{gene_sets}_{direction}.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/FigureS_DEGMethodComparison.R"


rule plot_figureS10b:
    input:
        "Analysis/Tissue_Specific_Age.csv"
    output:
        "Plots_For_Paper/Supplementary/Number_Specific_Tissue_DEGs_Age.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/FigureS10B.R"


rule plot_figure4_ora:
    input:
        "Analysis/ORA_cellCluster_up_Age.csv",
        "Analysis/ORA_cellCluster_down_Age.csv",
        "Analysis/Cellcluster_Specific_Age.csv",
        "Analysis/ORA_tissue_Age.csv",
        "Analysis/Tissue_Specific_Age.csv"
    output:
        "Plots_For_Paper/Figure4/ORA_CellCluster_Immune_Age.pdf",
        "Plots_For_Paper/Figure4/ORA_Tissue_Specific_Age.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/FigureS10EF.R"


rule plot_supplement10a:
    input:
        "Analysis/Age_Specific.csv",
        "Analysis/Celltype_Specific_Age.csv",
        "Analysis/Cellcluster_Specific_Age.csv",
        "Analysis/Tissue_Specific_Age.csv"
    output:
        "Plots_For_Paper/Supplementary/Upset_Gene_Groups_Age.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/Supplement10A.R"


##############################################################################
# Paper numbers report
##############################################################################

rule plot_supp_preprocessing_qc:
    input:
        stats = expand("Results/{Tissue}/Preprocessing/sample_qc_stats.csv", Tissue=TISSUES)
    params:
        # per-cell files optional — only available after preprocessing server rsync
        qc_cells = expand("Results/{Tissue}/Preprocessing/QC_per_cell.csv.gz", Tissue=TISSUES)
    output:
        plot  = "Plots_For_Paper/Supplementary/S1/Preprocessing_QC.pdf",
        table = "Plots_For_Paper/Supplementary/S1/Preprocessing_QC_per_sample.csv"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/FigureSupp_PreprocessingQC.R"


rule combine_ranking_robustness_table:
    input:
        expand("Plots_For_Paper/Supplementary/Ranking_Comparison_{deg_method}_{celltype_column}_{gene_sets}_{direction}.csv",
               deg_method=config["DEG"]["method"],
               celltype_column=config["DEG"]["celltype_column"],
               gene_sets=config["GSEA"]["gene_sets"],
               direction=config["GSEA"]["direction"])
    output:
        "SupplementaryTables/TableS2_GSEA_Ranking_Robustness.csv"
    run:
        import pandas as pd, os
        os.makedirs("SupplementaryTables", exist_ok=True)
        frames = []
        for f in input:
            try:
                frames.append(pd.read_csv(f))
            except: pass
        pd.concat(frames, ignore_index=True).to_csv(output[0], index=False)


rule generate_marker_table:
    input:
        expand(SEURAT_DATA + "/{Tissue}/AnnotatedObject_cleaned_wAgeGroup.rds", Tissue=TISSUES)
    params:
        tissues         = TISSUES,
        seurat_dir      = SEURAT_DATA,
        celltype_column = config["DEG"]["celltype_column"]
    output:
        "SupplementaryTables/DataS3_MarkerGenes.csv.gz"
    conda:
        "../envs/environment_single_cell_analysis.yml"
    script:
        "../CheckAndFixAnnotation/GetMarkers_Supplementary.R"


rule generate_supplementary_tables:
    input:
        # Data S1: sample overview
        qc_stats      = "Plots_For_Paper/Supplementary/S1/Preprocessing_QC_per_sample.csv",
        # Data S4: cell type taxonomy
        celltype_info = "data/celltype_info_updated.csv",
        celltypes_tis = "data/Celltypes_Tissues.csv",
        # Data S5: Wilcoxon DEGs
        degs_wilcox   = expand("Results/{Tissue}/DEGs/de_wilcox_for_{celltype_column}_FCandP_filtered.csv",
                               Tissue=TISSUES, celltype_column=config["DEG"]["celltype_column"]),
        # Data S5: category-assignment files (space)
        sp_all        = "Analysis/Space_Overlap.csv",
        sp_celltype   = "Analysis/Celltype_Specific_Space.csv",
        sp_cluster    = "Analysis/Cellcluster_Specific_Space.csv",
        sp_tissue     = "Analysis/Tissue_Specific_Space.csv",
        # Data S5: category-assignment files (age)
        ag_all        = "Analysis/Age_Specific.csv",
        ag_celltype   = "Analysis/Celltype_Specific_Age.csv",
        ag_cluster    = "Analysis/Cellcluster_Specific_Age.csv",
        ag_tissue     = "Analysis/Tissue_Specific_Age.csv",
        # Data S6: GSEA pathway results (wilcox + signed_p + go + all)
        pathways      = expand("Results/{Tissue}/Pathways/pathways_wilcox_for_{celltype_column}_preranked_signed_p_go_all.csv",
                               Tissue=TISSUES, celltype_column=config["DEG"]["celltype_column"]),
        # Data S7: pseudobulk (limma-voom) DEGs
        degs_lv       = expand("Results/{Tissue}/DEGs/de_limma-voom_for_{celltype_column}_FCandP_filtered.csv",
                               Tissue=TISSUES, celltype_column=config["DEG"]["celltype_column"]),
        # Data S8: clusterProfiler ORA results (space + age, tissue + cluster, all/up/down)
        ora_tis_sp    = "Analysis/ORA_tissue_Space.csv",
        ora_tis_sp_up = "Analysis/ORA_tissue_up_Space.csv",
        ora_tis_sp_dn = "Analysis/ORA_tissue_down_Space.csv",
        ora_ccl_sp    = "Analysis/ORA_cellCluster_Space.csv",
        ora_ccl_sp_up = "Analysis/ORA_cellCluster_up_Space.csv",
        ora_ccl_sp_dn = "Analysis/ORA_cellCluster_down_Space.csv",
        ora_tis_ag    = "Analysis/ORA_tissue_Age.csv",
        ora_tis_ag_up = "Analysis/ORA_tissue_up_Age.csv",
        ora_tis_ag_dn = "Analysis/ORA_tissue_down_Age.csv",
        ora_ccl_ag    = "Analysis/ORA_cellCluster_Age.csv",
        ora_ccl_ag_up = "Analysis/ORA_cellCluster_up_Age.csv",
        ora_ccl_ag_dn = "Analysis/ORA_cellCluster_down_Age.csv",
        # Data S7: interaction model
        interaction_model = "Results/Condition_Age_MixedModel.csv",
        # markers = "SupplementaryTables/DataS3_MarkerGenes.csv.gz"  # run overnight separately
    output:
        s1 = "SupplementaryTables/DataS1_SampleOverview.csv",
        s4 = "SupplementaryTables/DataS4_CellTypeTaxonomy.csv",
        s5 = "SupplementaryTables/DataS5_DEGResults.csv.gz",
        s6 = "SupplementaryTables/DataS6_PathwayResults.csv.gz",
        s7 = "SupplementaryTables/DataS7_PseudobulkDEGs.csv.gz",
        s8 = "SupplementaryTables/DataS8_ORAResults.csv.gz",
        # s3 = "SupplementaryTables/DataS3_MarkerGenes.csv.gz",  # run overnight separately
    run:
        import pandas as pd, os
        os.makedirs("SupplementaryTables", exist_ok=True)

        # ── Data S1: QC stats ────────────────────────────────────────────────────
        qc = pd.read_csv(input.qc_stats)
        qc.to_csv(output.s1, index=False)

        # ── Data S4: cell type taxonomy ──────────────────────────────────────────
        ct   = pd.read_csv(input.celltype_info)
        ctis = pd.read_csv(input.celltypes_tis)
        s4 = ct.merge(ctis, how="outer", left_on=["CellOntology_Name","tissue"],
                      right_on=["celltype","tissue"])
        s4.to_csv(output.s4, index=False)

        # ── Helper: build gene → specificity_category lookup ─────────────────────
        def make_category_map(all_csv, celltype_csv, cluster_csv, tissue_csv):
            all_genes     = set(pd.read_csv(all_csv)["gene"].dropna().astype(str))
            celltype_genes = set(pd.read_csv(celltype_csv)["gene"].dropna().astype(str))
            cluster_genes  = set(pd.read_csv(cluster_csv)["gene"].dropna().astype(str))
            tissue_genes   = set(pd.read_csv(tissue_csv)["gene"].dropna().astype(str))
            def classify(g):
                if g in celltype_genes:  return "cell_type_specific"
                if g in cluster_genes:   return "cluster_specific"
                if g in tissue_genes:    return "tissue_specific"
                if g in all_genes:       return "non_specific"
                return pd.NA
            return classify

        sp_classify = make_category_map(input.sp_all, input.sp_celltype,
                                        input.sp_cluster, input.sp_tissue)
        ag_classify = make_category_map(input.ag_all, input.ag_celltype,
                                        input.ag_cluster, input.ag_tissue)

        # ── Helper: map contrast + subset_group → comparison label ──────────────
        def comparison_label(contrast, subset_group):
            sg = str(subset_group)
            if sg in ("nan", "NaN", "None", ""):      return "SP_All"
            if contrast == "HCvsLAR" and sg == "4":   return "SPY"
            if contrast == "HCvsLAR" and sg == "9":   return "SPO"
            if "group_4vsgroup_9" in str(contrast) and sg == "HC":  return "AGE"
            if "group_4vsgroup_9" in str(contrast) and sg == "LAR": return "AGS"
            return pd.NA

        # ── Helper: remap pathway comparison string (e.g. "HCvsLAR__4" → "SPY") ─
        _COMP_MAP = {
            "HCvsLAR__nan": "SP_All", "HCvsLAR__NaN": "SP_All",
            "HCvsLAR__4": "SPY", "HCvsLAR__9": "SPO",
            "group_4vsgroup_9__HC": "AGE", "group_4vsgroup_9__LAR": "AGS",
        }
        def remap_pw_comparison(s):
            return _COMP_MAP.get(str(s), s)

        # ── Data S5: Wilcoxon DEGs + category columns ────────────────────────────
        deg_frames = []
        for f in input.degs_wilcox:
            try:
                d = pd.read_csv(f).drop(columns=["Unnamed: 0"], errors="ignore")
                d["Tissue"] = f.split("/")[1]
                deg_frames.append(d)
            except Exception: pass
        degs = pd.concat(deg_frames, ignore_index=True)
        degs["comparison"] = degs.apply(
            lambda r: comparison_label(r.get("contrast"), r.get("subset_group")), axis=1)
        if "gene" in degs.columns:
            degs["specificity_category_space"] = degs["gene"].astype(str).map(sp_classify)
            degs["specificity_category_age"]   = degs["gene"].astype(str).map(ag_classify)
        s5_cols = [c for c in ["gene", "Tissue", "celltype", "comparison", "avg_log2FC",
                               "p_val_adj", "pct.1", "pct.2", "category",
                               "specificity_category_space", "specificity_category_age"]
                   if c in degs.columns]
        degs[s5_cols].to_csv(output.s5, index=False, compression="gzip")

        # ── Data S6: GSEA pathway results ────────────────────────────────────────
        pw_frames = []
        for f in input.pathways:
            try:
                d = pd.read_csv(f).drop(columns=["Unnamed: 0"], errors="ignore")
                d["Tissue"] = f.split("/")[1]
                if "comparison" in d.columns:
                    d["comparison"] = d["comparison"].map(remap_pw_comparison)
                pw_frames.append(d)
            except Exception: pass
        pw = pd.concat(pw_frames, ignore_index=True)
        s6_cols = [c for c in ["Tissue", "gene_set_database", "celltype", "comparison",
                               "name", "term", "es", "nes", "nom p-val", "fdr q-val",
                               "fwer p-val", "tag %", "gene %", "lead_genes", "direction"]
                   if c in pw.columns]
        pw[s6_cols].to_csv(output.s6, index=False, compression="gzip")

        # ── Data S7: pseudobulk (limma-voom) DEGs + category columns ─────────────
        lv_frames = []
        for f in input.degs_lv:
            try:
                d = pd.read_csv(f).drop(columns=["Unnamed: 0"], errors="ignore")
                d["Tissue"] = f.split("/")[1]
                lv_frames.append(d)
            except Exception: pass
        if lv_frames:
            lv = pd.concat(lv_frames, ignore_index=True)
            lv["comparison"] = lv.apply(
                lambda r: comparison_label(r.get("contrast"), r.get("subset_group")), axis=1)
            if "gene" in lv.columns:
                lv["specificity_category_space"] = lv["gene"].astype(str).map(sp_classify)
                lv["specificity_category_age"]   = lv["gene"].astype(str).map(ag_classify)
        else:
            lv = pd.DataFrame()
        # Append interaction model results (significant genes only)
        try:
            im = pd.read_csv(input.interaction_model).drop(columns=["Unnamed: 0"], errors="ignore")
            im = im[(im["p_adj.loc__interaction"] < 0.05) &
                    (im["logFC__interaction"].abs() > 0.5)].copy()
            im = im.rename(columns={"tissue": "Tissue",
                                    "logFC__interaction": "avg_log2FC",
                                    "p_adj.loc__interaction": "p_val_adj"})
            im["comparison"] = "interaction"
            im["specificity_category_space"] = im["gene"].astype(str).map(sp_classify)
            im["specificity_category_age"]   = im["gene"].astype(str).map(ag_classify)
            lv = pd.concat([lv, im], ignore_index=True)
        except Exception: pass
        s7_cols = [c for c in ["gene", "Tissue", "celltype", "comparison", "avg_log2FC",
                               "p_val_adj", "category",
                               "specificity_category_space", "specificity_category_age"]
                   if c in lv.columns]
        lv[s7_cols].to_csv(output.s7, index=False, compression="gzip") if not lv.empty else \
            pd.DataFrame().to_csv(output.s7, index=False, compression="gzip")

        # ── Data S8: clusterProfiler ORA results ─────────────────────────────────
        ora_specs = [
            (input.ora_tis_sp,    "space", "tissue_specific",   "all"),
            (input.ora_tis_sp_up, "space", "tissue_specific",   "up"),
            (input.ora_tis_sp_dn, "space", "tissue_specific",   "down"),
            (input.ora_ccl_sp,    "space", "cluster_specific",  "all"),
            (input.ora_ccl_sp_up, "space", "cluster_specific",  "up"),
            (input.ora_ccl_sp_dn, "space", "cluster_specific",  "down"),
            (input.ora_tis_ag,    "age",   "tissue_specific",   "all"),
            (input.ora_tis_ag_up, "age",   "tissue_specific",   "up"),
            (input.ora_tis_ag_dn, "age",   "tissue_specific",   "down"),
            (input.ora_ccl_ag,    "age",   "cluster_specific",  "all"),
            (input.ora_ccl_ag_up, "age",   "cluster_specific",  "up"),
            (input.ora_ccl_ag_dn, "age",   "cluster_specific",  "down"),
        ]
        ora_frames = []
        for fpath, comparison, gene_group, direction in ora_specs:
            try:
                d = pd.read_csv(fpath)
                d["comparison"] = comparison
                d["gene_group"] = gene_group
                d["direction"]  = direction
                ora_frames.append(d)
            except Exception: pass
        if ora_frames:
            pd.concat(ora_frames, ignore_index=True).to_csv(output.s8, index=False, compression="gzip")
        else:
            pd.DataFrame().to_csv(output.s8, index=False, compression="gzip")

        # Data S3: marker genes — run generate_marker_table separately overnight
        # import shutil; shutil.copy(input.markers, output.s3)


rule generate_paper_numbers:
    input:
        # Space gene sets
        "Analysis/Space_Overlap.csv",
        "Analysis/Celltype_Specific_Space.csv",
        "Analysis/Cellcluster_Specific_Space.csv",
        "Analysis/Tissue_Specific_Space.csv",
        # Age gene sets
        "Analysis/Age_Specific.csv",
        "Analysis/Celltype_Specific_Age.csv",
        "Analysis/Cellcluster_Specific_Age.csv",
        "Analysis/Tissue_Specific_Age.csv",
        # Cell counts (optional — not required if file not yet generated)
        # "Analysis/cell_counts_per_sample.csv",
        # "Analysis/cell_counts_per_celltype.csv",
        # ORA — all genes
        "Analysis/ORA_tissue_Space.csv",
        "Analysis/ORA_cellCluster_Space.csv",
        "Analysis/ORA_tissue_Age.csv",
        "Analysis/ORA_cellCluster_Age.csv",
        # ORA — directional
        "Analysis/ORA_tissue_up_Space.csv",
        "Analysis/ORA_tissue_down_Space.csv",
        "Analysis/ORA_cellCluster_up_Space.csv",
        "Analysis/ORA_cellCluster_down_Space.csv",
        "Analysis/ORA_tissue_up_Age.csv",
        "Analysis/ORA_tissue_down_Age.csv",
        "Analysis/ORA_cellCluster_up_Age.csv",
        "Analysis/ORA_cellCluster_down_Age.csv",
        # Interaction model validation
        "Analysis/Condition_Age_MixedModel.csv"
    output:
        "Paper_Numbers/paper_numbers.md"
    conda:
        "../envs/plotting.yaml"
    shell:
        "Rscript Scripts/generate_results_stats.R"


##############################################################################
# Aggregate target
##############################################################################

rule plotting_all:
    input:
        # Prerequisites
        "Analysis/Space_Overlap.csv",
        "Analysis/Age_Specific.csv",
        "Analysis/ORA_tissue_Space.csv",
        "Analysis/ORA_cellCluster_Space.csv",
        "Analysis/ORA_cellCluster_Age.csv",
        "Plots_For_Paper/ORA_Space",
        "Plots_For_Paper/ORA_Age",
        "Analysis/Condition_Age_MixedModel.csv",
        "Plots_For_Paper/Supplementary/Interaction_Model_Validation.pdf",
        "Paper_Numbers/paper_numbers.md",
        # Figure 1
        "Plots_For_Paper/Figure1/Number_Cells_Overview.pdf",
        "Plots_For_Paper/Figure1/Overview_CellID_DimPlot_NR.png",
        "Plots_For_Paper/Figure1/DotPlot_CellGroups.pdf",
        "Plots_For_Paper/Figure1/QPCA_compariative.pdf",
        expand("Plots_For_Paper/Figure1/CorrelationAGandSP_{deg_method}_{celltype_column}.pdf",
               deg_method=config["DEG"]["method"], celltype_column=config["DEG"]["celltype_column"]),
        # Figure 2
        expand("Plots_For_Paper/Figure2/BarplotNumberDEGsPerTissue_SP_{deg_method}_{celltype_column}.pdf",
               deg_method=config["DEG"]["method"], celltype_column=config["DEG"]["celltype_column"]),
        expand("Plots_For_Paper/Figure2/ScatterPlotNumDEGs_4vs9_{deg_method}_{celltype_column}.pdf",
               deg_method=config["DEG"]["method"], celltype_column=config["DEG"]["celltype_column"]),
        expand("Plots_For_Paper/Figure2/Histogram_mRNA_freq_{deg_method}_{celltype_column}.pdf",
               deg_method=config["DEG"]["method"], celltype_column=config["DEG"]["celltype_column"]),
        expand("Plots_For_Paper/Supplementary/Systemic_Genes_Heatmap_{deg_method}_{celltype_column}.pdf",
               deg_method=config["DEG"]["method"], celltype_column=config["DEG"]["celltype_column"]),
        "Plots_For_Paper/Figure2/DotPlotRibosomal.pdf",
        # Figure 2E: primary (wilcox + signed_p + go + all) in main folder
        expand("Plots_For_Paper/Figure2/Pathway_SP_colored_wilcox_{celltype_column}_signed_p_go_all.pdf",
               celltype_column=config["DEG"]["celltype_column"]),
        # Figure 2E: all method/rank/geneset alternatives in subfolder
        expand("Plots_For_Paper/Figure2/pathway_alternatives/Pathway_SP_colored_{deg_method}_{celltype_column}_{rank_method}_{gene_sets}_{direction}.pdf",
               deg_method=config["DEG"]["method"], celltype_column=config["DEG"]["celltype_column"],
               rank_method=config["GSEA"]["rank_method"], gene_sets=config["GSEA"]["gene_sets"],
               direction=config["GSEA"]["direction"]),
        # Figure 3
        "Plots_For_Paper/Figure3/Upset_Gene_Groups.pdf",
        "Plots_For_Paper/Figure3/Number_Specific_Tissue_DEGs.pdf",
        "Plots_For_Paper/Figure3/Number_Specific_CellGroup_DEGs.pdf",
        "Plots_For_Paper/Figure3/ORA_CellCluster_ByTissue.pdf",
        "Plots_For_Paper/Figure3/ORA_Tissue_ByCelltype.pdf",
        "Plots_For_Paper/Figure3/Pathways_CellCluster.pdf",
        "Plots_For_Paper/Figure3/Overview_Specific_RNA.pdf",
        # Figure 4
        expand("Plots_For_Paper/Figure4/BarplotNumberDEGsPerTissue_AG_{deg_method}_{celltype_column}.pdf",
               deg_method=config["DEG"]["method"], celltype_column=config["DEG"]["celltype_column"]),
        expand("Plots_For_Paper/Figure4/ScatterPlotNumDEGs_HCvsLAR_{deg_method}_{celltype_column}.pdf",
               deg_method=config["DEG"]["method"], celltype_column=config["DEG"]["celltype_column"]),
        expand("Plots_For_Paper/Figure4/Significant_Correlations_AG_{deg_method}_{celltype_column}.pdf",
               deg_method=config["DEG"]["method"], celltype_column=config["DEG"]["celltype_column"]),
        # Figure 4E: primary in main folder, alternatives in subfolder
        expand("Plots_For_Paper/Figure4/Pathway_AG_colored_wilcox_{celltype_column}_signed_p_go_all.pdf",
               celltype_column=config["DEG"]["celltype_column"]),
        expand("Plots_For_Paper/Figure4/pathway_alternatives/Pathway_AG_colored_{deg_method}_{celltype_column}_{rank_method}_{gene_sets}_{direction}.pdf",
               deg_method=config["DEG"]["method"], celltype_column=config["DEG"]["celltype_column"],
               rank_method=config["GSEA"]["rank_method"], gene_sets=config["GSEA"]["gene_sets"],
               direction=config["GSEA"]["direction"]),
        expand("Plots_For_Paper/Figure4/DotPlot_SpecificityScore_wilcox_{celltype_column}.pdf",
               celltype_column=config["DEG"]["celltype_column"]),
        "Plots_For_Paper/Figure4/Number_Specific_CellGroup_DEGs_Age.pdf",
        "Plots_For_Paper/Figure4/Pathways_CellCluster_Age.pdf",
        "Plots_For_Paper/Figure4/ORA_CellCluster_Immune_Age.pdf",
        "Plots_For_Paper/Figure4/ORA_Tissue_Specific_Age.pdf",
        expand("Plots_For_Paper/Figure4/Heatmap_Pathways_AGS_wilcox_{celltype_column}_signed_p_go_all.pdf",
               celltype_column=config["DEG"]["celltype_column"]),
        expand("Plots_For_Paper/Figure4/Heatmap_Pathways_AGS_wilcox_{celltype_column}_signed_p_go_all.svg",
               celltype_column=config["DEG"]["celltype_column"]),
        # Supplementary
        "Plots_For_Paper/Supplementary/CirclePlotCl9.pdf",
        "Plots_For_Paper/Supplementary/NumberCells_Overview.pdf",
        # Pathway heatmaps: primary in figure folders, alternatives in subfolder
        expand("Plots_For_Paper/Supplementary/Heatmap_Pathways_SPY_wilcox_{celltype_column}_signed_p_go_all.pdf",
               celltype_column=config["DEG"]["celltype_column"]),
        expand("Plots_For_Paper/Figure2/Heatmap_Pathways_SPO_wilcox_{celltype_column}_signed_p_go_all.pdf",
               celltype_column=config["DEG"]["celltype_column"]),
        expand("Plots_For_Paper/Supplementary/Heatmap_Pathways_Combined_wilcox_{celltype_column}_signed_p_go_all.pdf",
               celltype_column=config["DEG"]["celltype_column"]),
        expand("Plots_For_Paper/Supplementary/S5/Heatmap_Pathways_SPY_SPO_wilcox_{celltype_column}_signed_p_go_all.pdf",
               celltype_column=config["DEG"]["celltype_column"]),
        expand("Plots_For_Paper/Supplementary/pathway_alternatives/Heatmap_Pathways_SPY_{deg_method}_{celltype_column}_{rank_method}_{gene_sets}_{direction}.pdf",
               deg_method=config["DEG"]["method"], celltype_column=config["DEG"]["celltype_column"],
               rank_method=config["GSEA"]["rank_method"], gene_sets=config["GSEA"]["gene_sets"],
               direction=config["GSEA"]["direction"]),
        "Plots_For_Paper/Supplementary/S8/TissueSpecific_ECM_DEGs.pdf",
        expand("Plots_For_Paper/Supplementary/Deregulated_Ribosomal_Genes_{deg_method}_{celltype_column}.pdf",
               deg_method=config["DEG"]["method"], celltype_column=config["DEG"]["celltype_column"]),
        "Plots_For_Paper/Supplementary/S14/ImmunePathways_AGS_AGE.pdf",
        "Plots_For_Paper/Supplementary/Number_Specific_Tissue_DEGs_Age.pdf",
        "Plots_For_Paper/Supplementary/Upset_Gene_Groups_Age.pdf",
        expand("Plots_For_Paper/Supplementary/Ranking_Comparison_{deg_method}_{celltype_column}_{gene_sets}_{direction}.pdf",
               deg_method=config["DEG"]["method"], celltype_column=config["DEG"]["celltype_column"],
               gene_sets=config["GSEA"]["gene_sets"], direction=config["GSEA"]["direction"]),
        expand("Plots_For_Paper/Supplementary/DEGMethod_Comparison_{celltype_column}_{rank_method}_{gene_sets}_{direction}.pdf",
               celltype_column=config["DEG"]["celltype_column"], rank_method=config["GSEA"]["rank_method"],
               gene_sets=config["GSEA"]["gene_sets"], direction=config["GSEA"]["direction"]),
        expand("Plots_For_Paper/Supplementary/DEG_Summary_Heatmap_{deg_method}_{celltype_column}.pdf",
               deg_method=config["DEG"]["method"], celltype_column=config["DEG"]["celltype_column"]),
        expand("Plots_For_Paper/Supplementary/DEG_Summary_NDEGs_{deg_method}_{celltype_column}.pdf",
               deg_method=config["DEG"]["method"], celltype_column=config["DEG"]["celltype_column"]),
        expand("Plots_For_Paper/Supplementary/DEG_Summary_AvgFC_{deg_method}_{celltype_column}.pdf",
               deg_method=config["DEG"]["method"], celltype_column=config["DEG"]["celltype_column"]),
        # CellChat (serialised via resources: cellchat=1 — pass --resources cellchat=1 to snakemake)
        "Plots_For_Paper/CellChat/CellChat_SCAT_Overview.pdf",
        "Plots_For_Paper/CellChat/CellChat_SCAT_COLLAGEN_HC.pdf",
        "Plots_For_Paper/CellChat/CellChat_SCAT_COLLAGEN_LAR.pdf",
        "Plots_For_Paper/CellChat/CellChat_SCAT_S5_Overview.pdf",
        "Plots_For_Paper/CellChat/CellChat_SCAT_PECAM1_HC.pdf",
        "Plots_For_Paper/CellChat/CellChat_SCAT_PECAM1_LAR.pdf",
        "Plots_For_Paper/CellChat/CellChat_SCAT_LAMININ_HC.pdf",
        "Plots_For_Paper/CellChat/CellChat_SCAT_LAMININ_LAR.pdf",
        "Plots_For_Paper/CellChat/CellChat_SCAT_ICAM_HC.pdf",
        "Plots_For_Paper/CellChat/CellChat_SCAT_ICAM_LAR.pdf",
        "Plots_For_Paper/CellChat/CellChat_SCAT_THBS_HC.pdf",
        "Plots_For_Paper/CellChat/CellChat_SCAT_THBS_LAR.pdf",
        "Plots_For_Paper/CellChat/CellChatMarrow_Circle_HC_young.pdf",
        "Plots_For_Paper/CellChat/CellChatMarrow_Circle_LAR_young.pdf",
        "Plots_For_Paper/CellChat/CellChatMarrow_Circle_HC_old.pdf",
        "Plots_For_Paper/CellChat/CellChatMarrow_Circle_LAR_old.pdf",
        "Plots_For_Paper/CellChat/CellChatMarrow_Overview_HC.pdf",
        "Plots_For_Paper/CellChat/CellChatMarrow_Overview_LAR.pdf",
        # Supp 9
        "Plots_For_Paper/Supplementary/S15/Similarities_Tissues.pdf",
        "Plots_For_Paper/Supplementary/S14C_Similarities_Celltypes.pdf",
        "Plots_For_Paper/Supplementary/SimilarityHeatmaps",
        # Supplementary S1
        "Plots_For_Paper/Supplementary/S1/Preprocessing_QC.pdf",
        # Annotation
        "CheckAndFixAnnotation/ManualAnnotation_Marker",
        "Plots_For_Paper/Supplementary/S2/MarkerDotplots.pdf",
        "Plots_For_Paper/Supplementary/S3/ClusterComposition.pdf",
        "Plots_For_Paper/Supplementary/S4/PseudobulkValidation.pdf",
        # CellChat SCAT (old S6) → individual PDFs in CellChat/ for Inkscape assembly
        # S6 is now the pathway heatmap SPY+SPO combined figure
        "Plots_For_Paper/Supplementary/S7/ECM_Heatmap_SPY.pdf",
        "Plots_For_Paper/Supplementary/S7/ECM_Heatmap_SPO.pdf",
        "Plots_For_Paper/Supplementary/S7/ECM_Heatmap_Significant.pdf",
        "Plots_For_Paper/Supplementary/S8/TissueSpecific_ECM_DEGs.pdf",
        "Plots_For_Paper/Supplementary/S9A/CellClusterSpecific_DEGs.pdf",
        "Plots_For_Paper/Supplementary/S10/CellCluster_Pathways.pdf",
        "Plots_For_Paper/Supplementary/S11/RibosomalScatter.pdf",
        "Plots_For_Paper/Supplementary/S12/InteractionModel_TopGenes.pdf",
        "Plots_For_Paper/Supplementary/S13/CellChat_Marrow_Age.pdf",
        "Plots_For_Paper/Supplementary/S14/ImmunePathways_AGS_AGE.pdf",
        "Plots_For_Paper/Supplementary/S15/Similarity_AGS.pdf",
        "Plots_For_Paper/Supplementary/S16/Marrow_AgeChanges.pdf",
        "SupplementaryTables/DataS1_SampleOverview.csv",
        # DataS2_RemovedSamples.xlsx — manual Excel file, copy to SupplementaryTables/ before submission
        "SupplementaryTables/DataS4_CellTypeTaxonomy.csv",
        # "SupplementaryTables/DataS3_MarkerGenes.csv.gz",  # run overnight separately
        "SupplementaryTables/DataS5_DEGResults.csv.gz",
        "SupplementaryTables/DataS6_PathwayResults.csv.gz",
        "SupplementaryTables/DataS7_PseudobulkDEGs.csv.gz",
        "SupplementaryTables/DataS8_ORAResults.csv.gz",
        "SupplementaryTables/TableS2_GSEA_Ranking_Robustness.csv"