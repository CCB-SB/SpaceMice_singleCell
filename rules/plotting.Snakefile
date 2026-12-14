SEURAT_DATA = DATA_ROOT
INTEGRATED_RDS         = SEURAT_DATA + "/Complete_Dataset/AnnotatedObject_cleaned_union_new_2.rds"
INTEGRATED_DETAILS_RDS         = SEURAT_DATA + "/Complete_Dataset/AnnotatedObject_cleaned_union_new_2.rds"

PER_MOUSE_TISSUE    = "GAT"
PER_MOUSE_CELLTYPES = ["Macrophages/Monocytes", "T cell"]

rule integrate_tissues:
    input:
        expand(SEURAT_DATA + "/{Tissue}/AnnotatedObject_cleaned_wAgeGroup.rds", Tissue=TISSUES)
    output:
        INTEGRATED_RDS
    conda:
        "../envs/environment_single_cell_analysis.yml"
    shell:
        "Rscript Scripts/Integrate_Tissues.R"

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
    """Specificity gene sets feeding Figures 3 and 4.

    The DE method comes from Figures.primary_deg_method, so these tables follow
    the same analysis as the main panels instead of being pinned to Wilcoxon.
    The output names do not encode the method, so switching the config rewrites
    them in place; Snakemake's params trigger forces the rerun, and the method
    used is recorded in provenance/software_versions.md and in Data S5/S6.
    """
    input:
        expand("Results/{Tissue}/DEGs/de_{deg_method}_for_{celltype_column}.csv",
               Tissue=TISSUES, deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"])
    params:
        tissues         = TISSUES,
        deg_method      = config["Figures"]["primary_deg_method"],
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
    """Specificity gene sets feeding Figures 3 and 4.

    The DE method comes from Figures.primary_deg_method, so these tables follow
    the same analysis as the main panels instead of being pinned to Wilcoxon.
    The output names do not encode the method, so switching the config rewrites
    them in place; Snakemake's params trigger forces the rerun, and the method
    used is recorded in provenance/software_versions.md and in Data S5/S6.
    """
    input:
        expand("Results/{Tissue}/DEGs/de_{deg_method}_for_{celltype_column}.csv",
               Tissue=TISSUES, deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"])
    params:
        tissues         = TISSUES,
        deg_method      = config["Figures"]["primary_deg_method"],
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

rule export_cell_counts:
    """Cells per sample, per cell type, and per sample x cell type.

    The sample x cell type table is what Data S9 derives donor counts from: the
    mouse is the biological replicate, and the aggregate tables cannot tell many
    cells from few mice. Reads every tissue object, so it is slow — but it is a
    rule rather than a manual script so the supplementary tables cannot be built
    from a stale or missing copy.
    """
    input:
        expand("{data_dir}/{Tissue}/AnnotatedObject_cleaned_wAgeGroup.rds",
               data_dir=SEURAT_DATA, Tissue=TISSUES)
    params:
        tissues  = TISSUES,
        data_dir = SEURAT_DATA
    output:
        per_sample          = "Analysis/cell_counts_per_sample.csv",
        per_celltype        = "Analysis/cell_counts_per_celltype.csv",
        per_sample_celltype = "Analysis/cell_counts_per_sample_celltype.csv"
    log:
        "logs/export_cell_counts.log"
    conda:
        "../envs/single_cell_R_diffexp.yml"
    script:
        "../Scripts/export_cell_counts.R"

rule get_interaction_model_age:
    input:
        expand("{data_dir}/{Tissue}/AnnotatedObject_cleaned_wAgeGroup.rds",
               data_dir=SEURAT_DATA, Tissue=TISSUES),
        "Scripts/Functions/DEG_analysis.R"
    params:
        tissues  = TISSUES,
        data_dir = SEURAT_DATA
    output:
        "Analysis/Condition_Age_MixedModel.csv"
    log:
        "logs/get_interaction_model_age.log"
    conda:
        "../envs/single_cell_R_diffexp.yml"
    script:
        "../Scripts/analysis_interaction_model_age.R"

rule plot_supp_interaction_per_mouse:
    """Fig. S15: the interaction calls drawn per animal.

    Reviewer R2.2 asked for the individual mouse-level values of the strongest
    interaction genes; the round-2 letter declined because the per-mouse export
    carried none of those genes. PerMouse.interaction_export_genes fixes the
    export and this draws it.

    Every tissue's per-mouse export is an input, not just the four that carry
    calls today: which tissues those are is a property of the fit, and pinning
    the list here would break the figure the first time the fit changed. The
    script reads only the tissues it draws.

    CHANGING PerMouse.interaction_export_genes DOES NOT REBUILD THE EXPORTS:
    the config reaches per_mouse_pseudobulk through params, not input. See the
    note on that key in analysis.config.yaml for the forcerun line.
    """
    input:
        interaction = "Analysis/Condition_Age_MixedModel.csv",
        per_mouse = expand(
            "Results/{Tissue}/DEGs/per_mouse_pseudobulk_{deg_method}_for_{celltype_column}.csv",
            Tissue=TISSUES,
            deg_method=config["Figures"]["primary_deg_method"],
            celltype_column=config["DEG"]["celltype_column"]),
    params:
        celltype_column    = config["DEG"]["celltype_column"],
        primary_deg_method = config["Figures"]["primary_deg_method"],
        interaction_genes  = config["PerMouse"]["interaction_export_genes"],
    output:
        "Plots_For_Paper/Supplementary/InteractionPerMouse.pdf"
    log:
        "logs/plot_supp_interaction_per_mouse.log"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/FigureSupp_InteractionPerMouse.R"

rule plot_supp_interaction_validation:
    input:
        "Analysis/Age_Specific.csv",
        "Analysis/Condition_Age_MixedModel.csv"
    params:
        first_label = "E"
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
        "Analysis/Tissue_Specific_Space.csv",
        helper = "Scripts/Functions/map_symbols.R",
        degs = expand("Results/{Tissue}/DEGs/de_{deg_method}_for_{celltype_column}.csv",
                      Tissue=TISSUES,
                      deg_method=config["Figures"]["primary_deg_method"],
                      celltype_column=config["DEG"]["celltype_column"])
    params:
        tissues         = TISSUES,
        deg_method      = config["Figures"]["primary_deg_method"],
        celltype_column = config["DEG"]["celltype_column"]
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
        "Analysis/Tissue_Specific_Age.csv",
        helper = "Scripts/Functions/map_symbols.R",
        degs = expand("Results/{Tissue}/DEGs/de_{deg_method}_for_{celltype_column}.csv",
                      Tissue=TISSUES,
                      deg_method=config["Figures"]["primary_deg_method"],
                      celltype_column=config["DEG"]["celltype_column"])
    params:
        tissues         = TISSUES,
        deg_method      = config["Figures"]["primary_deg_method"],
        celltype_column = config["DEG"]["celltype_column"]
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
        deg_method = config["Figures"]["primary_deg_method"],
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
        deg_method = config["Figures"]["primary_deg_method"],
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
        "Plots_For_Paper/Supplementary/MarkerDotplots/MarkerDotplots.pdf"
    shell:
        "cp {input}/All_Tissues_Combined_Dotplot.pdf {output}"

rule plot_cell_counts_per_tissue:
    input:
        expand(SEURAT_DATA + "/{Tissue}/AnnotatedObject_cleaned_wAgeGroup.rds", Tissue=TISSUES)
    params:
        tissues = TISSUES
    output:
        "Plots_For_Paper/Overview/Number_Cells_Overview.pdf",
        "Plots_For_Paper/Overview/Number_Cells_Overview_noLegend.pdf",
        "Plots_For_Paper/Overview/Number_Cells_MouseGrid.pdf",
        "Plots_For_Paper/Overview/Number_Cells_MouseGrid_bare.pdf"
    conda:
        "../envs/environment_single_cell_analysis.yml"
    script:
        "../Plotting/plot_cell_counts_per_tissue.R"

rule plot_umap_overview:
    input:
        INTEGRATED_RDS
    output:
        "Plots_For_Paper/Overview/Overview_CellID_DimPlot_NR.png",
        "Plots_For_Paper/Overview/Overview_tissue_DimPlot_NR_wLegend.png",
        "Plots_For_Paper/Overview/Overview_age_DimPlot_NR.png",
        "Plots_For_Paper/Overview/Overview_group_DimPlot_NR.png",
        "Plots_For_Paper/Overview/Overview_tissue_celltype_labeled_DimPlot.png",
        "Plots_For_Paper/Overview/Overview_tissue_celltype_labeled_DimPlot.rds",
        "Plots_For_Paper/Overview/Overview_tissue_DimPlot_NR_noLegend.png",
        "Plots_For_Paper/Overview/Overview_tissue_Legend.png"
    conda:
        "../envs/environment_single_cell_analysis.yml"
    script:
        "../Plotting/plot_umap_overview.R"

rule plot_supp5_cellchat_scat:
    input:
        SEURAT_DATA + "/SCAT/AnnotatedObject_cleaned_wAgeGroup.rds",
        "Results/SCAT/CellChat/cellchat_objects.rds",
        cc_labels = "Scripts/Functions/cellchat_labels.R"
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

rule report_per_mouse_separation:
    input:
        expand("Results/{Tissue}/DEGs/per_mouse_pseudobulk_limma-voom_for_{celltype_column}.csv",
               Tissue=TISSUES, celltype_column=config["DEG"]["celltype_column"]),
        script = "Scripts/report_per_mouse_consistency.py"
    output:
        "Analysis/per_mouse_separation.csv"
    shell:
        "python3 -I Scripts/report_per_mouse_consistency.py --out-csv {output}"

rule plot_supp4_stability:
    input:
        ranking    = "SupplementaryTables/DataS12_GSEA_Ranking_Robustness.csv",
        pathways   = expand("Results/{Tissue}/Pathways/pathways_limma-voom_for_{celltype_column}_preranked_{rank_method}_{gene_sets}_all.csv",
               Tissue=TISSUES,
               celltype_column=config["DEG"]["celltype_column"],
               rank_method=config["Figures"]["primary_rank_method"],
               gene_sets=["go", "hallmark"]),
        functions  = "Scripts/Functions/pathway_clusters.R"
    params:
        tissues         = TISSUES,
        celltype_column = config["DEG"]["celltype_column"],
        rank_method     = config["Figures"]["primary_rank_method"]
    output:
        pdf = "Plots_For_Paper/Supplementary/Stability/Stability.pdf",
        rds = "Plots_For_Paper/Supplementary/Stability/Stability.rds"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/FigureS4_Stability.R"

rule plot_supp5_aucc_concordance:
    input:
        aucc = "data/precomputed/aucc_concordance.csv"
    params:
        k = 500
    output:
        pdf = "Plots_For_Paper/Supplementary/AUCCConcordance/AUCC_Concordance.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/FigureS_AUCCConcordance.R"

rule plot_supp4_pseudobulk_validation:
    input:
        expand("Results/{Tissue}/DEGs/de_limma-voom_for_{celltype_column}_FCandP_filtered.csv",
               Tissue=TISSUES, celltype_column=config["DEG"]["celltype_column"]),
        expand("Results/{Tissue}/DEGs/de_wilcox_for_{celltype_column}_FCandP_filtered.csv",
               Tissue=TISSUES, celltype_column=config["DEG"]["celltype_column"]),
        expand("Results/{Tissue}/Pathways/pathways_limma-voom_for_{celltype_column}_preranked_{rank_method}_go_all.csv",
               Tissue=TISSUES, celltype_column=config["DEG"]["celltype_column"],
               rank_method=config["Figures"]["primary_rank_method"]),
        functions = "Scripts/Functions/pathway_clusters.R"
    params:
        tissues         = TISSUES,
        celltype_column = config["DEG"]["celltype_column"],
        gene_sets       = "go",
        rank_method     = config["Figures"]["primary_rank_method"],
        direction       = "all"
    output:
        "Plots_For_Paper/ResponseToReviewers/MethodAgreement.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/FigureSupp4_PseudobulkValidation.R"

rule plot_supp_pooled_vs_stratified:
    input:
        expand("Results/{Tissue}/DEGs/de_{deg_method}_for_{celltype_column}.csv",
               Tissue=TISSUES,
               deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"]),
        expand("Results/{Tissue}/DEGs/pseudobulk_logfc_for_{celltype_column}.csv",
               Tissue=TISSUES, celltype_column=config["DEG"]["celltype_column"])
    params:
        tissues         = TISSUES,
        deg_method      = config["Figures"]["primary_deg_method"],
        celltype_column = config["DEG"]["celltype_column"]
    output:
        "Plots_For_Paper/Supplementary/PooledVsStratified.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/FigureS_PooledVsStratified.R"

rule plot_supp3_cluster_composition:
    input:
        INTEGRATED_RDS
    output:
        "Plots_For_Paper/Supplementary/ClusterComposition/ClusterComposition.pdf"
    conda:
        "../envs/environment_single_cell_analysis.yml"
    script:
        "../Plotting/FigureSupp1_AnnotationWorkflow.R"

rule plot_cellgroup_tissue_dotplot:
    input:
        expand(SEURAT_DATA + "/{Tissue}/AnnotatedObject_cleaned_wAgeGroup.rds", Tissue=TISSUES)
    params:
        tissues = TISSUES
    output:
        "Plots_For_Paper/Overview/DotPlot_CellGroups.pdf"
    conda:
        "../envs/environment_single_cell_analysis.yml"
    script:
        "../Plotting/plot_cellgroup_tissue_dotplot.R"

rule plot_qpca_variance_explained:
    input:
        "Analysis/cell_counts_per_sample.csv",
        "Results/QPCA_Celltype_Tissue.csv",
        expand("Results/{Tissue}/QPCA_values.csv", Tissue=TISSUES)
    params:
        tissues = TISSUES
    output:
        "Plots_For_Paper/Overview/QPCA_compariative.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/plot_qpca_variance_explained.R"

rule plot_logfc_correlation_age_vs_space:
    """SPY/SPO vs AGE/AGS effect-size correlation per cell type.

    Deliberately NOT wildcarded on deg_method. The panel needs fold-changes for
    as many cell types as possible, so it uses the descriptive pseudobulk
    estimate (pseudobulk_logfc, >=1 animal per arm) for every point rather than
    the tested one (pbDS, >=2 per arm), which covered only 18 of ~94 cell types.
    Mixing the two estimators across points is not an option: they differ by a
    median 0.23 log2FC, comparable to the effects being correlated. One method
    for every point means one output file, hence no wildcard.
    """
    input:
        expand("Results/{Tissue}/DEGs/pseudobulk_logfc_for_{celltype_column}.csv",
               Tissue=TISSUES, celltype_column=config["DEG"]["celltype_column"])
    params:
        tissues = TISSUES,
        celltype_column = config["DEG"]["celltype_column"]
    output:
        "Plots_For_Paper/Overview/CorrelationAGandSP.pdf",
        "Plots_For_Paper/Overview/LegendTissues.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/plot_logfc_correlation_age_vs_space.R"

rule plot_deg_counts_per_tissue_space:
    input:
        expand("Results/{Tissue}/DEGs/de_{{deg_method}}_for_{{celltype_column}}_FCandP_filtered.csv", Tissue=TISSUES)
    params:
        tissues = TISSUES,
        deg_method = "{deg_method}",
        celltype_column = "{celltype_column}"
    output:
        "Plots_For_Paper/SpaceResponse/BarplotNumberDEGsPerTissue_SP_{deg_method}_{celltype_column}.pdf",
        "Plots_For_Paper/SpaceResponse/BarplotNumberDEGsPerTissue_SPYSPO_{deg_method}_{celltype_column}.pdf",
        "Plots_For_Paper/SpaceResponse/BarplotNumberDEGsPerTissue_SPYSPO_{deg_method}_{celltype_column}.rds"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/plot_deg_counts_per_tissue_space.R"

rule plot_deg_counts_spy_vs_spo:
    input:
        expand("Results/{Tissue}/DEGs/de_{{deg_method}}_for_{{celltype_column}}_FCandP_filtered.csv", Tissue=TISSUES)
    params:
        tissues = TISSUES,
        deg_method = "{deg_method}",
        celltype_column = "{celltype_column}"
    output:
        "Plots_For_Paper/SpaceResponse/ScatterPlotNumDEGs_4vs9_{deg_method}_{celltype_column}.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/plot_deg_counts_spy_vs_spo.R"

rule plot_systemic_gene_frequency:
    input:
        expand("Results/{Tissue}/DEGs/de_{{deg_method}}_for_{{celltype_column}}_FCandP_filtered.csv", Tissue=TISSUES)
    params:
        tissues = TISSUES,
        deg_method = "{deg_method}",
        celltype_column = "{celltype_column}"
    output:
        "Plots_For_Paper/SpaceResponse/Histogram_mRNA_freq_{deg_method}_{celltype_column}.pdf",
        "Plots_For_Paper/Supplementary/Systemic_Genes_Heatmap_{deg_method}_{celltype_column}.pdf",
        annot = "Plots_For_Paper/SpaceResponse/Histogram_mRNA_freq_annot_{deg_method}_{celltype_column}.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/plot_systemic_gene_frequency.R"

rule plot_per_mouse_consistency:
    input:
        degs = expand("Results/{Tissue}/DEGs/de_limma-voom_for_{{celltype_column}}_FCandP_filtered.csv", Tissue=TISSUES),
        per_mouse = expand("Results/{Tissue}/DEGs/per_mouse_pseudobulk_limma-voom_for_{{celltype_column}}.csv", Tissue=TISSUES),
        taxonomy = "SupplementaryTables/DataS4_CellTypeTaxonomy.csv"
    params:
        tissues = TISSUES,
        deg_method = "limma-voom",
        celltype_column = "{celltype_column}",
        min_group_celltypes = 6,
        genes_per_group = 3,
        focus_cells = [
            "SCAT::mesenchymal stem cell",
            "SCAT::T cell",
            "Diaphragm::capillary endothelial cell",
            "Diaphragm::tendon cell",
        ],
        min_celltypes_shown = 2,
        max_genes = 6,
        min_per_group = 2
    output:
        "Plots_For_Paper/SpaceResponse/PerMouseConsistency_limma-voom_{celltype_column}.pdf"
    conda:
        "../envs/plotting_nested.yaml"
    script:
        "../Plotting/Figure2_PerMouseConsistency.R"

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

rule plot_ribosomal_dotplot_scat:
    input:
        SEURAT_DATA + "/SCAT/AnnotatedObject_cleaned_wAgeGroup.rds"
    output:
        "Plots_For_Paper/SpaceResponse/DotPlotRibosomal.pdf"
    conda:
        "../envs/environment_single_cell_analysis.yml"
    script:
        "../Plotting/plot_ribosomal_dotplot_scat.R"

rule plot_pathway_spy_vs_spo:
    input:
        pathways = expand("Results/{Tissue}/Pathways/pathways_{deg_method}_for_{celltype_column}_preranked_{rank_method}_{gene_sets}_{direction}.csv",
               Tissue=TISSUES,
               deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"],
               rank_method=config["Figures"]["primary_rank_method"],
               gene_sets=config["Figures"]["primary_gene_sets"],
               direction=config["Figures"]["primary_direction"]),
        functions = "Scripts/Functions/pathway_clusters.R"
    params:
        tissues         = TISSUES,
        deg_method      = config["Figures"]["primary_deg_method"],
        celltype_column = config["DEG"]["celltype_column"],
        gene_sets       = config["Figures"]["primary_gene_sets"],
        direction       = config["Figures"]["primary_direction"],
        rank_method     = config["Figures"]["primary_rank_method"]
    output:
        "Plots_For_Paper/Supplementary/Pathway_SPY_vs_SPO_{celltype_column}.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/FigureS_PathwaySPYvsSPO.R"

rule plot_pathway_nes_concordance:
    input:
        pathways = expand("Results/{Tissue}/Pathways/pathways_{deg_method}_for_{celltype_column}_preranked_{rank_method}_{gene_sets}_{direction}.csv",
               Tissue=TISSUES,
               deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"],
               rank_method=config["Figures"]["primary_rank_method"],
               gene_sets=config["Figures"]["primary_gene_sets"],
               direction=config["Figures"]["primary_direction"])
    params:
        tissues         = TISSUES,
        deg_method      = config["Figures"]["primary_deg_method"],
        celltype_column = config["DEG"]["celltype_column"],
        gene_sets       = config["Figures"]["primary_gene_sets"],
        direction       = config["Figures"]["primary_direction"],
        rank_method     = config["Figures"]["primary_rank_method"]
    output:
        "Plots_For_Paper/Supplementary/Pathway_NES_Concordance_{celltype_column}.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/FigureS_PathwayNESConcordance.R"

rule plot_pathway_cluster_heatmap:
    input:
        pathways = expand("Results/{Tissue}/Pathways/pathways_{deg_method}_for_{celltype_column}_preranked_{rank_method}_{gene_sets}_{direction}.csv",
               Tissue=TISSUES,
               deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"],
               rank_method=config["Figures"]["primary_rank_method"],
               gene_sets="go",
               direction=config["Figures"]["primary_direction"]),
        functions = "Scripts/Functions/pathway_clusters.R"
    params:
        tissues         = TISSUES,
        deg_method      = config["Figures"]["primary_deg_method"],
        celltype_column = config["DEG"]["celltype_column"],
        gene_sets       = "go",
        direction       = config["Figures"]["primary_direction"],
        rank_method     = config["Figures"]["primary_rank_method"],
        n_terms         = 55
    output:
        "Plots_For_Paper/Supplementary/Pathway_Cluster_Heatmap.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/FigureS_PathwayClusterHeatmap.R"

rule plot_pathway_breadth_space:
    input:
        pathways = expand("Results/{Tissue}/Pathways/pathways_{{deg_method}}_for_{{celltype_column}}_preranked_{{rank_method}}_{{gene_sets}}_{{direction}}.csv",
               Tissue=TISSUES),
        functions = "Scripts/Functions/pathway_clusters.R"
    params:
        tissues = TISSUES,
        deg_method = "{deg_method}",
        celltype_column = "{celltype_column}",
        gene_sets = "{gene_sets}",
        direction = "{direction}",
        rank_method = "{rank_method}"
    output:
        "Plots_For_Paper/SpaceResponse/pathway_alternatives/Pathway_SP_colored_{deg_method}_{celltype_column}_{rank_method}_{gene_sets}_{direction}.pdf",
        "Plots_For_Paper/SpaceResponse/GSEA_top20/{deg_method}/{gene_sets}/{rank_method}/{direction}/Pooled_top20_barplot_{celltype_column}.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/plot_pathway_breadth_space.R"

rule plot_pathway_breadth_space_primary:
    input:
        pathways = expand("Results/{Tissue}/Pathways/pathways_{deg_method}_for_{celltype_column}_preranked_{rank_method}_{gene_sets}_{direction}.csv",
               Tissue=TISSUES,
               deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"],
               rank_method=config["Figures"]["primary_rank_method"],
               gene_sets=config["Figures"]["primary_gene_sets"],
               direction=config["Figures"]["primary_direction"]),
        functions = "Scripts/Functions/pathway_clusters.R"
    params:
        tissues         = TISSUES,
        deg_method      = config["Figures"]["primary_deg_method"],
        celltype_column = config["DEG"]["celltype_column"],
        gene_sets       = config["Figures"]["primary_gene_sets"],
        direction       = config["Figures"]["primary_direction"],
        rank_method     = config["Figures"]["primary_rank_method"]
    output:
        expand("Plots_For_Paper/SpaceResponse/Pathway_SP_colored_{deg_method}_{celltype_column}_{rank_method}_{gene_sets}_{direction}.pdf",
               deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"],
               rank_method=config["Figures"]["primary_rank_method"],
               gene_sets=config["Figures"]["primary_gene_sets"],
               direction=config["Figures"]["primary_direction"]),
        expand("Plots_For_Paper/SpaceResponse/Pooled_top20_barplot_{deg_method}_{celltype_column}_{rank_method}_{gene_sets}_{direction}.pdf",
               deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"],
               rank_method=config["Figures"]["primary_rank_method"],
               gene_sets=config["Figures"]["primary_gene_sets"],
               direction=config["Figures"]["primary_direction"])
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/plot_pathway_breadth_space.R"

rule plot_gene_group_upset_space:
    input:
        "Analysis/Space_Overlap.csv",
        "Analysis/Celltype_Specific_Space.csv",
        "Analysis/Cellcluster_Specific_Space.csv",
        "Analysis/Tissue_Specific_Space.csv"
    output:
        "Plots_For_Paper/SpaceSpecificity/Upset_Gene_Groups.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/plot_gene_group_upset_space.R"

rule plot_tissue_specific_deg_counts:
    input:
        "Analysis/Tissue_Specific_Space.csv"
    params:
        tissues = TISSUES
    output:
        "Plots_For_Paper/SpaceSpecificity/Number_Specific_Tissue_DEGs.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/plot_tissue_specific_deg_counts.R"

rule plot_cellcluster_specific_deg_counts:
    input:
        "Analysis/Cellcluster_Specific_Space.csv"
    output:
        "Plots_For_Paper/SpaceSpecificity/Number_Specific_CellGroup_DEGs.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/plot_cellcluster_specific_deg_counts.R"

rule plot_ora_cellcluster_and_tissue_space:
    input:
        "Analysis/ORA_cellCluster_up_Space.csv",
        "Analysis/ORA_cellCluster_down_Space.csv",
        "Analysis/Cellcluster_Specific_Space.csv",
        "Analysis/ORA_tissue_up_Space.csv",
        "Analysis/ORA_tissue_down_Space.csv",
        "Analysis/Tissue_Specific_Space.csv",
        "data/colors.csv"
    output:
        "Plots_For_Paper/SpaceSpecificity/ORA_CellCluster_ByTissue.pdf",
        "Plots_For_Paper/SpaceSpecificity/ORA_Tissue_ByCelltype.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/plot_ora_cellcluster_and_tissue_space.R"

rule plot_cellcluster_pathways_space:
    input:
        "Analysis/ORA_cellCluster_Space.csv",
        "Analysis/Cellcluster_Specific_Space.csv"
    params:
        first_label = "A"
    output:
        "Plots_For_Paper/SpaceSpecificity/Pathways_CellCluster.pdf",
        "Plots_For_Paper/SpaceSpecificity/Pathways_CellCluster_Supplement.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/plot_cellcluster_pathways_space.R"

rule plot_celltype_specific_deg_share:
    input:
        "Analysis/Celltype_Specific_Space.csv",
        "Analysis/Space_Overlap.csv"
    output:
        "Plots_For_Paper/SpaceSpecificity/Overview_Specific_RNA.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/plot_celltype_specific_deg_share.R"

rule plot_deg_counts_per_tissue_age:
    input:
        "Analysis/cell_counts_per_sample.csv",
        "Analysis/Condition_Age_MixedModel.csv",
        expand("Results/{Tissue}/DEGs/de_{{deg_method}}_for_{{celltype_column}}_FCandP_filtered.csv", Tissue=TISSUES)
    params:
        tissues = TISSUES,
        deg_method = "{deg_method}",
        celltype_column = "{celltype_column}"
    output:
        "Plots_For_Paper/AgeResponse/BarplotNumberDEGsPerTissue_AG_{deg_method}_{celltype_column}.pdf"
    log:
        "logs/plot_figure4a_{deg_method}_{celltype_column}.log"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/plot_deg_counts_per_tissue_age.R"

rule plot_deg_counts_ags_vs_age:
    input:
        expand("Results/{Tissue}/DEGs/de_{{deg_method}}_for_{{celltype_column}}_FCandP_filtered.csv", Tissue=TISSUES)
    params:
        tissues = TISSUES,
        deg_method = "{deg_method}",
        celltype_column = "{celltype_column}"
    output:
        "Plots_For_Paper/AgeResponse/ScatterPlotNumDEGs_HCvsLAR_{deg_method}_{celltype_column}.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/plot_deg_counts_ags_vs_age.R"

rule plot_logfc_correlation_volcano_age:
    input:
        expand("Results/{Tissue}/DEGs/de_{{deg_method}}_for_{{celltype_column}}.csv", Tissue=TISSUES)
    params:
        tissues = TISSUES,
        deg_method = "{deg_method}",
        celltype_column = "{celltype_column}"
    output:
        "Plots_For_Paper/AgeResponse/Significant_Correlations_AG_{deg_method}_{celltype_column}.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/plot_logfc_correlation_volcano_age.R"

rule plot_pathway_recurrence_age:
    input:
        expand("Results/{Tissue}/Pathways/pathways_{{deg_method}}_for_{{celltype_column}}_preranked_{{rank_method}}_{{gene_sets}}_{{direction}}.csv",
               Tissue=TISSUES),
        functions = ["Scripts/Functions/pathway_clusters.R",
                     "Scripts/Functions/pathway_breadth.R"]
    params:
        tissues = TISSUES,
        deg_method = "{deg_method}",
        celltype_column = "{celltype_column}",
        gene_sets = "{gene_sets}",
        direction = "{direction}",
        rank_method = "{rank_method}"
    output:
        "Plots_For_Paper/AgeResponse/pathway_alternatives/Pathway_AG_colored_{deg_method}_{celltype_column}_{rank_method}_{gene_sets}_{direction}.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/plot_pathway_recurrence_age.R"

rule plot_pathway_recurrence_age_primary:
    input:
        expand("Results/{Tissue}/Pathways/pathways_{deg_method}_for_{celltype_column}_preranked_{rank_method}_{gene_sets}_{direction}.csv",
               Tissue=TISSUES,
               deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"],
               rank_method=config["Figures"]["primary_rank_method"],
               gene_sets=config["Figures"]["primary_gene_sets"],
               direction=config["Figures"]["primary_direction"]),
        functions = ["Scripts/Functions/pathway_clusters.R",
                     "Scripts/Functions/pathway_breadth.R"]
    params:
        tissues         = TISSUES,
        deg_method      = config["Figures"]["primary_deg_method"],
        celltype_column = config["DEG"]["celltype_column"],
        gene_sets       = config["Figures"]["primary_gene_sets"],
        direction       = config["Figures"]["primary_direction"],
        rank_method     = config["Figures"]["primary_rank_method"]
    output:
        expand("Plots_For_Paper/AgeResponse/Pathway_AG_colored_{deg_method}_{celltype_column}_{rank_method}_{gene_sets}_{direction}.pdf",
               deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"],
               rank_method=config["Figures"]["primary_rank_method"],
               gene_sets=config["Figures"]["primary_gene_sets"],
               direction=config["Figures"]["primary_direction"])
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/plot_pathway_recurrence_age.R"

rule plot_figure4_age_evidence:
    input:
        expand("Results/{Tissue}/Pathways/pathways_{deg_method}_for_{celltype_column}_preranked_{rank_method}_{gene_sets}_{direction}.csv",
               Tissue=TISSUES,
               deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"],
               rank_method=config["Figures"]["primary_rank_method"],
               gene_sets=config["Figures"]["primary_gene_sets"],
               direction=config["Figures"]["primary_direction"]),
        interaction = "Analysis/Condition_Age_MixedModel.csv",
        per_mouse = expand("Results/{tissue}/DEGs/per_mouse_pseudobulk_limma-voom_for_{celltype_column}.csv",
                           tissue=PER_MOUSE_TISSUE,
                           celltype_column=config["DEG"]["celltype_column"]),
        taxonomy = "SupplementaryTables/DataS4_CellTypeTaxonomy.csv",
        functions = "Scripts/Functions/celltype_labels.R"
    params:
        tissues         = TISSUES,
        deg_method      = config["Figures"]["primary_deg_method"],
        celltype_column = config["DEG"]["celltype_column"],
        gene_sets       = config["Figures"]["primary_gene_sets"],
        direction       = config["Figures"]["primary_direction"],
        rank_method     = config["Figures"]["primary_rank_method"],
        core_genes      = config["PerMouse"]["always_export_genes"],
        per_mouse_celltypes = PER_MOUSE_CELLTYPES
    output:
        recurrent       = "Plots_For_Paper/AgeResponse/Age_Recurrent_Sets.pdf",
        concordance     = "Plots_For_Paper/AgeResponse/Age_NES_Concordance.pdf",
        per_mouse_genes = "Plots_For_Paper/AgeResponse/Age_Inflammation_PerMouse.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/Figure4_AgeEvidence.R"

rule plot_figureS_wilcox_age_secondary:
    input:
        primary_degs = expand("Results/{Tissue}/DEGs/de_{deg_method}_for_{celltype_column}_FCandP_filtered.csv",
               Tissue=TISSUES,
               deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"]),
        secondary_degs = expand("Results/{Tissue}/DEGs/de_wilcox_for_{celltype_column}_FCandP_filtered.csv",
               Tissue=TISSUES,
               celltype_column=config["DEG"]["celltype_column"]),
        per_mouse = expand("Results/{Tissue}/DEGs/per_mouse_pseudobulk_{deg_method}_for_{celltype_column}.csv",
               Tissue=TISSUES,
               deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"])
    params:
        tissues           = TISSUES,
        celltype_column   = config["DEG"]["celltype_column"],
        primary_deg_method   = config["Figures"]["primary_deg_method"],
        secondary_deg_method = "wilcox",
        core_genes        = config["PerMouse"]["always_export_genes"]
    output:
        "Plots_For_Paper/Supplementary/FigureS_WilcoxAgeSecondary.pdf"
    log:
        "logs/plot_figureS_wilcox_age_secondary.log"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/FigureS_WilcoxAgeSecondary.R"

rule plot_specificity_score_dotplot:
    input:
        expand("Results/{Tissue}/DEGs/de_{deg_method}_for_{celltype_column}.csv",
               Tissue=TISSUES,
               deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"]),
        "data/Celltypes_Tissues.csv"
    params:
        tissues         = TISSUES,
        deg_method      = config["Figures"]["primary_deg_method"],
        celltype_column = config["DEG"]["celltype_column"]
    output:
        plot = expand("Plots_For_Paper/AgeResponse/DotPlot_SpecificityScore_{deg_method}_{celltype_column}.pdf",
               deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"]),
        table = expand("Analysis/specificity_score_{deg_method}_{celltype_column}.csv",
               deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"])
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/plot_specificity_score_dotplot.R"

rule plot_cellcluster_specific_deg_counts_age:
    input:
        "Analysis/Cellcluster_Specific_Age.csv"
    output:
        "Plots_For_Paper/AgeResponse/Number_Specific_CellGroup_DEGs_Age.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/plot_cellcluster_specific_deg_counts_age.R"

rule plot_cellcluster_pathways_age:
    input:
        "Analysis/ORA_cellCluster_Age.csv",
        "Analysis/Cellcluster_Specific_Age.csv"
    output:
        "Plots_For_Paper/AgeResponse/Pathways_CellCluster_Age.pdf",
        "Plots_For_Paper/AgeResponse/Pathways_CellCluster_SupplementAge.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/plot_cellcluster_pathways_age.R"

rule plot_figure2g_supp3:
    input:
        SEURAT_DATA + "/SCAT/AnnotatedObject_cleaned_wAgeGroup.rds",
        SEURAT_DATA + "/CellChat_installed.flag",
        cc_labels = "Scripts/Functions/cellchat_labels.R"
    output:
        "Plots_For_Paper/CellChat/CellChat_SCAT_Overview.pdf",
        "Plots_For_Paper/CellChat/CellChat_SCAT_COLLAGEN_HC.pdf",
        "Plots_For_Paper/CellChat/CellChat_SCAT_COLLAGEN_LAR.pdf",
        "Plots_For_Paper/CellChat/CellChat_SCAT_COLLAGEN_HC.svg",
        "Plots_For_Paper/CellChat/CellChat_SCAT_COLLAGEN_LAR.svg",
        "Results/SCAT/CellChat/cellchat_objects.rds"
    conda:
        "../envs/cellchat.yml"
    script:
        "../Plotting/Figure2G_Supp3_CellChat_SCAT.R"

rule plot_figureSupp7:
    input:
        SEURAT_DATA + "/Marrow/AnnotatedObject_cleaned_wAgeGroup.rds",
        SEURAT_DATA + "/CellChat_installed.flag",
        cc_labels = "Scripts/Functions/cellchat_labels.R"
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

rule plot_figureSupp9_similarity:
    input:
        expand("Results/{Tissue}/DEGs/de_{deg_method}_for_{celltype_column}.csv",
               Tissue=TISSUES, deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"]),
        "data/Celltypes_Tissues.csv",
        "data/colors.csv"
    params:
        tissues         = TISSUES,
        deg_method      = config["Figures"]["primary_deg_method"],
        celltype_column = config["DEG"]["celltype_column"]
    output:
        "Plots_For_Paper/Supplementary/TissueSimilarity/Similarities_Tissues.pdf",
        "Plots_For_Paper/Supplementary/S14C_Similarities_Celltypes.pdf",
        directory("Plots_For_Paper/Supplementary/SimilarityHeatmaps"),
        "Plots_For_Paper/Supplementary/TissueSimilarity/FullSimilarityHeatmap.pdf",
        "Plots_For_Paper/Supplementary/TissueSimilarity/WithinAcross_Similarity.pdf",
        "Plots_For_Paper/Supplementary/TissueSimilarity/Similarity_AGS.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/FigureSupp9_Similarity.R"

rule plot_cluster_composition_pie:
    input:
        INTEGRATED_DETAILS_RDS
    output:
        "Plots_For_Paper/Supplementary/CirclePlotCl9.pdf",
        "Plots_For_Paper/Supplementary/CirclePlotCl3.pdf",
        "Plots_For_Paper/Supplementary/CirclePlotCl1.pdf"
    conda:
        "../envs/environment_single_cell_analysis.yml"
    script:
        "../Plotting/plot_cluster_composition_pie.R"

rule plot_cell_counts_per_cluster:
    input:
        INTEGRATED_DETAILS_RDS
    output:
        "Plots_For_Paper/Supplementary/NumberCells_Overview.pdf"
    conda:
        "../envs/environment_single_cell_analysis.yml"
    script:
        "../Plotting/plot_cell_counts_per_cluster.R"

rule plot_pathway_heatmaps_space:
    input:
        expand("Results/{Tissue}/Pathways/pathways_{{deg_method}}_for_{{celltype_column}}_preranked_{{rank_method}}_{{gene_sets}}_{{direction}}.csv",
               Tissue=TISSUES),
        functions = "Scripts/Functions/celltype_labels.R"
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
        "Plots_For_Paper/Supplementary/pathway_alternatives/Heatmap_Pathways_Combined_{deg_method}_{celltype_column}_{rank_method}_{gene_sets}_{direction}.pdf",
        pooled = "Plots_For_Paper/Supplementary/pathway_alternatives/Heatmap_Pathways_POOLED_{deg_method}_{celltype_column}_{rank_method}_{gene_sets}_{direction}.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/plot_pathway_heatmaps_space.R"

PRIMARY_PW = dict(
    deg_method      = config["Figures"]["primary_deg_method"],
    celltype_column = config["DEG"]["celltype_column"],
    rank_method     = config["Figures"]["primary_rank_method"],
    gene_sets       = config["Figures"]["primary_gene_sets"],
    direction       = config["Figures"]["primary_direction"],
)
PW_SUFFIX = "{deg_method}_{celltype_column}_{rank_method}_{gene_sets}_{direction}"

rule plot_pathway_heatmaps_space_primary:
    input:
        expand("Results/{Tissue}/Pathways/pathways_{deg_method}_for_{celltype_column}_preranked_{rank_method}_{gene_sets}_{direction}.csv",
               Tissue=TISSUES, **PRIMARY_PW),
        functions = "Scripts/Functions/celltype_labels.R"
    params:
        tissues         = TISSUES,
        deg_method      = PRIMARY_PW["deg_method"],
        celltype_column = PRIMARY_PW["celltype_column"],
        gene_sets       = PRIMARY_PW["gene_sets"],
        direction       = PRIMARY_PW["direction"],
        rank_method     = PRIMARY_PW["rank_method"]
    output:
        expand("Plots_For_Paper/Supplementary/Heatmap_Pathways_SPY_" + PW_SUFFIX + ".pdf",
               **PRIMARY_PW),
        expand("Plots_For_Paper/Supplementary/Heatmap_Pathways_SPO_" + PW_SUFFIX + ".pdf",
               **PRIMARY_PW),
        expand("Plots_For_Paper/Supplementary/Heatmap_Pathways_Combined_" + PW_SUFFIX + ".pdf",
               **PRIMARY_PW),
        spy_spo = expand("Plots_For_Paper/Supplementary/AUCCConcordance/Heatmap_Pathways_SPY_SPO_" + PW_SUFFIX + ".pdf",
               **PRIMARY_PW),
        pooled  = expand("Plots_For_Paper/SpaceResponse/Heatmap_Pathways_POOLED_" + PW_SUFFIX + ".pdf",
               **PRIMARY_PW)
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/plot_pathway_heatmaps_space.R"

rule plot_supp_ecm_heatmap:
    input:
        expand("Results/{Tissue}/DEGs/de_{deg_method}_for_{celltype_column}.csv",
               Tissue=TISSUES, deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"])
    params:
        tissues         = TISSUES,
        deg_method      = config["Figures"]["primary_deg_method"],
        celltype_column = config["DEG"]["celltype_column"]
    output:
        "Plots_For_Paper/Supplementary/ECMHeatmap/ECM_Heatmap_SPY.pdf",
        "Plots_For_Paper/Supplementary/ECMHeatmap/ECM_Heatmap_SPO.pdf",
        "Plots_For_Paper/Supplementary/ECMHeatmap/ECM_Heatmap_Significant.pdf"
    conda:
        "../envs/plotting_minimal.yaml"
    script:
        "../Plotting/FigureSupp6_ECMHeatmap.R"

rule plot_tissue_specific_degs_by_category:
    input:
        "Analysis/Tissue_Specific_Space.csv"
    output:
        "Plots_For_Paper/Supplementary/TissueSpecificDEGs/TissueSpecific_ECM_DEGs.pdf"
    conda:
        "../envs/plotting_minimal.yaml"
    script:
        "../Plotting/plot_tissue_specific_degs_by_category.R"

rule plot_cellcluster_specific_degs_heatmap:
    input:
        "Analysis/Cellcluster_Specific_Space.csv"
    output:
        "Plots_For_Paper/Supplementary/CellClusterSpecificDEGs/CellClusterSpecific_DEGs.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/plot_cellcluster_specific_degs_heatmap.R"

rule assemble_s13_age_specific:
    input:
        upset = "Plots_For_Paper/Supplementary/Upset_Gene_Groups_Age.pdf"
    output:
        "Plots_For_Paper/Supplementary/MarrowAgeChanges/Marrow_AgeChanges.pdf"
    shell:
        "cp {input.upset} {output}"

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
        "Plots_For_Paper/Supplementary/CellChatMarrowAge/CellChat_Marrow_Age.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/combine_pdf_pages.R"

rule plot_supp9_interaction_top:
    input:
        "Analysis/Condition_Age_MixedModel.csv"
    output:
        "Plots_For_Paper/Supplementary/InteractionModel/InteractionModel_TopGenes.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/FigureSupp9_InteractionModelTop.R"

rule plot_s11_ribosomal_scatter:
    input:
        degs = expand("Results/{Tissue}/DEGs/de_{deg_method}_for_{celltype_column}.csv",
               Tissue=TISSUES,
               deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"]),
        concordance = "Paper_Numbers/figure_data/spy_spo_concordance_partition.csv",
    params:
        tissues         = TISSUES,
        celltype_column = config["DEG"]["celltype_column"],
        deg_methods     = [config["Figures"]["primary_deg_method"]],
        first_label     = "C",
        include_scatters = False
    output:
        "Plots_For_Paper/Supplementary/RibosomalScatter/RibosomalScatter.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/FigureS11_RibosomalScatter.R"

rule plot_response_ribosomal_scatter_methods:
    input:
        expand("Results/{Tissue}/DEGs/de_{deg_method}_for_{celltype_column}.csv",
               Tissue=TISSUES, deg_method=["wilcox", "limma-voom"],
               celltype_column=config["DEG"]["celltype_column"])
    params:
        tissues         = TISSUES,
        celltype_column = config["DEG"]["celltype_column"],
        deg_methods     = ["wilcox", "limma-voom"]
    output:
        "Plots_For_Paper/ResponseToReviewers/RibosomalScatter_BothMethods.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/FigureS11_RibosomalScatter.R"

rule copy_s9b_pathways:
    input:
        "Plots_For_Paper/SpaceSpecificity/Pathways_CellCluster_Supplement.pdf"
    output:
        "Plots_For_Paper/Supplementary/CellClusterPathways/CellCluster_Pathways.pdf"
    shell:
        "cp {input} {output}"

rule plot_ribosomal_vs_nonribosomal_logfc:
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
        "../Plotting/plot_ribosomal_vs_nonribosomal_logfc.R"

rule plot_pathway_heatmaps_age:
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
        "Plots_For_Paper/Supplementary/PathwayHeatmapAGS/pathway_alternatives/Heatmap_Pathways_AGS_{deg_method}_{celltype_column}_{rank_method}_{gene_sets}_{direction}.pdf",
        "Plots_For_Paper/Supplementary/PathwayHeatmapAGE/pathway_alternatives/Heatmap_Pathways_AGE_{deg_method}_{celltype_column}_{rank_method}_{gene_sets}_{direction}.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/plot_pathway_heatmaps_age.R"

rule plot_pathway_heatmaps_age_primary:
    input:
        expand("Results/{Tissue}/Pathways/pathways_{deg_method}_for_{celltype_column}_preranked_{rank_method}_{gene_sets}_{direction}.csv",
               Tissue=TISSUES,
               deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"],
               rank_method=config["Figures"]["primary_rank_method"],
               gene_sets=config["Figures"]["primary_gene_sets"],
               direction=config["Figures"]["primary_direction"])
    params:
        tissues         = TISSUES,
        deg_method      = config["Figures"]["primary_deg_method"],
        celltype_column = config["DEG"]["celltype_column"],
        gene_sets       = config["Figures"]["primary_gene_sets"],
        direction       = config["Figures"]["primary_direction"],
        rank_method     = config["Figures"]["primary_rank_method"]
    output:
        expand("Plots_For_Paper/Supplementary/PathwayHeatmapAGS/Heatmap_Pathways_AGS_{deg_method}_{celltype_column}_{rank_method}_{gene_sets}_{direction}.pdf",
               deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"],
               rank_method=config["Figures"]["primary_rank_method"],
               gene_sets=config["Figures"]["primary_gene_sets"],
               direction=config["Figures"]["primary_direction"]),
        expand("Plots_For_Paper/Supplementary/PathwayHeatmapAGE/Heatmap_Pathways_AGE_{deg_method}_{celltype_column}_{rank_method}_{gene_sets}_{direction}.pdf",
               deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"],
               rank_method=config["Figures"]["primary_rank_method"],
               gene_sets=config["Figures"]["primary_gene_sets"],
               direction=config["Figures"]["primary_direction"]),
        "Plots_For_Paper/Supplementary/ImmunePathwaysAge/ImmunePathways_AGS_AGE.pdf",
        svg_ags = expand("Plots_For_Paper/Supplementary/PathwayHeatmapAGS/Heatmap_Pathways_AGS_{deg_method}_{celltype_column}_{rank_method}_{gene_sets}_{direction}.svg",
               deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"],
               rank_method=config["Figures"]["primary_rank_method"],
               gene_sets=config["Figures"]["primary_gene_sets"],
               direction=config["Figures"]["primary_direction"])
    log:
        "logs/plot_pathway_heatmaps_age_primary.log"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/plot_pathway_heatmaps_age.R"

rule copy_ags_heatmap_to_figure4:
    input:
        pdf = expand("Plots_For_Paper/Supplementary/PathwayHeatmapAGS/Heatmap_Pathways_AGS_{deg_method}_{celltype_column}_{rank_method}_{gene_sets}_{direction}.pdf",
               deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"],
               rank_method=config["Figures"]["primary_rank_method"],
               gene_sets=config["Figures"]["primary_gene_sets"],
               direction=config["Figures"]["primary_direction"]),
        svg = expand("Plots_For_Paper/Supplementary/PathwayHeatmapAGS/Heatmap_Pathways_AGS_{deg_method}_{celltype_column}_{rank_method}_{gene_sets}_{direction}.svg",
               deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"],
               rank_method=config["Figures"]["primary_rank_method"],
               gene_sets=config["Figures"]["primary_gene_sets"],
               direction=config["Figures"]["primary_direction"])
    output:
        pdf = expand("Plots_For_Paper/AgeResponse/Heatmap_Pathways_AGS_{deg_method}_{celltype_column}_{rank_method}_{gene_sets}_{direction}.pdf",
               deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"],
               rank_method=config["Figures"]["primary_rank_method"],
               gene_sets=config["Figures"]["primary_gene_sets"],
               direction=config["Figures"]["primary_direction"]),
        svg = expand("Plots_For_Paper/AgeResponse/Heatmap_Pathways_AGS_{deg_method}_{celltype_column}_{rank_method}_{gene_sets}_{direction}.svg",
               deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"],
               rank_method=config["Figures"]["primary_rank_method"],
               gene_sets=config["Figures"]["primary_gene_sets"],
               direction=config["Figures"]["primary_direction"])
    shell:
        "cp {input.pdf} {output.pdf} && cp {input.svg} {output.svg}"

rule plot_ranking_comparison:
    input:
        lambda wc: expand(
            "Results/{Tissue}/Pathways/pathways_{deg_method}_for_{celltype_column}_preranked_{rank_method}_{gene_sets}_{direction}.csv",
            Tissue=TISSUES, deg_method=wc.deg_method,
            celltype_column=wc.celltype_column,
            rank_method=rank_methods_for(wc.deg_method),
            gene_sets=wc.gene_sets, direction=wc.direction)
    params:
        tissues       = TISSUES,
        deg_method    = "{deg_method}",
        celltype_column = "{celltype_column}",
        gene_sets     = "{gene_sets}",
        direction     = "{direction}",
        rank_methods  = lambda wc: rank_methods_for(wc.deg_method)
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

rule plot_tissue_specific_deg_counts_age:
    input:
        "Analysis/Tissue_Specific_Age.csv"
    output:
        "Plots_For_Paper/Supplementary/Number_Specific_Tissue_DEGs_Age.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/plot_tissue_specific_deg_counts_age.R"

rule plot_figure4_ora:
    input:
        "Analysis/ORA_cellCluster_up_Age.csv",
        "Analysis/ORA_cellCluster_down_Age.csv",
        "Analysis/Cellcluster_Specific_Age.csv",
        "Analysis/ORA_tissue_Age.csv",
        "Analysis/Tissue_Specific_Age.csv"
    output:
        "Plots_For_Paper/AgeResponse/ORA_CellCluster_Immune_Age.pdf",
        "Plots_For_Paper/AgeResponse/ORA_Tissue_Specific_Age.pdf"
    conda:
        "../envs/plotting.yaml"
    script:
        "../Plotting/plot_ora_cellcluster_and_tissue_age.R"

rule plot_gene_group_upset_age:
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
        "../Plotting/plot_gene_group_upset_age.R"

rule plot_supp_preprocessing_qc:
    input:
        stats = expand("data/precomputed/sample_qc_stats__{Tissue}.csv",
                       Tissue=TISSUES)
    params:
        qc_cells = expand("Results/{Tissue}/Preprocessing/QC_per_cell.csv.gz", Tissue=TISSUES)
    output:
        plot  = "Plots_For_Paper/Supplementary/PreprocessingQC/Preprocessing_QC.pdf",
        table = "Plots_For_Paper/Supplementary/PreprocessingQC/Preprocessing_QC_per_sample.csv"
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
        "SupplementaryTables/DataS12_GSEA_Ranking_Robustness.csv"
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

rule build_datas2_sample_removal:
    input:
        "Plots_For_Paper/Plots_old_for_reference/DataS2_SampleRemoval.xlsx"
    output:
        "SupplementaryTables/DataS2_SampleRemoval.csv"
    log:
        "logs/build_datas2_sample_removal.log"
    shell:
        "python3 -I Scripts/build_datas2_sample_removal.py > {log} 2>&1"

rule generate_supplementary_tables:
    input:
        qc_stats      = "Plots_For_Paper/Supplementary/PreprocessingQC/Preprocessing_QC_per_sample.csv",
        cell_counts   = "Analysis/cell_counts_per_sample.csv",
        removed       = "SupplementaryTables/DataS2_SampleRemoval.csv",
        qc_per_tissue = expand("data/precomputed/sample_qc_stats__{Tissue}.csv",
                               Tissue=TISSUES),
        celltype_info = "data/celltype_info_updated.csv",
        celltypes_tis = "data/Celltypes_Tissues.csv",
        degs_wilcox   = expand("Results/{Tissue}/DEGs/de_wilcox_for_{celltype_column}_FCandP_filtered.csv",
                               Tissue=TISSUES, celltype_column=config["DEG"]["celltype_column"]),
        sp_all        = "Analysis/Space_Overlap.csv",
        sp_celltype   = "Analysis/Celltype_Specific_Space.csv",
        sp_cluster    = "Analysis/Cellcluster_Specific_Space.csv",
        sp_tissue     = "Analysis/Tissue_Specific_Space.csv",
        ag_all        = "Analysis/Age_Specific.csv",
        ag_celltype   = "Analysis/Celltype_Specific_Age.csv",
        ag_cluster    = "Analysis/Cellcluster_Specific_Age.csv",
        ag_tissue     = "Analysis/Tissue_Specific_Age.csv",
        pathways_pb   = expand("Results/{Tissue}/Pathways/pathways_limma-voom_for_{celltype_column}_preranked_{rank_method}_{gene_sets}_{direction}.csv",
                               Tissue=TISSUES, celltype_column=config["DEG"]["celltype_column"],
                               rank_method=config["Figures"]["primary_rank_method"],
                               gene_sets=config["GSEA"]["gene_sets"],
                               direction=config["GSEA"]["direction"]),
        pathways_wx   = expand("Results/{Tissue}/Pathways/pathways_wilcox_for_{celltype_column}_preranked_signed_p_{gene_sets}_{direction}.csv",
                               Tissue=TISSUES, celltype_column=config["DEG"]["celltype_column"],
                               gene_sets=config["GSEA"]["gene_sets"],
                               direction=config["GSEA"]["direction"]),
        degs_lv       = expand("Results/{Tissue}/DEGs/de_limma-voom_for_{celltype_column}_FCandP_filtered.csv",
                               Tissue=TISSUES, celltype_column=config["DEG"]["celltype_column"]),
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
        interaction_model = "Analysis/Condition_Age_MixedModel.csv",
        sample_celltype_counts = "Analysis/cell_counts_per_sample_celltype.csv",
    output:
        s1 = "SupplementaryTables/DataS1_SampleOverview.csv",
        s4 = "SupplementaryTables/DataS4_CellTypeTaxonomy.csv",
        s5 = "SupplementaryTables/DataS5_PseudobulkDEGs.csv.gz",
        s6 = "SupplementaryTables/DataS6_DEGResults.csv.gz",
        s7 = "SupplementaryTables/DataS7_ORAResults.csv.gz",
        s8 = "SupplementaryTables/DataS8_PathwayResults.csv.gz",
        s9 = "SupplementaryTables/DataS9_DonorCountsPerCellType.csv",
        s10 = "SupplementaryTables/DataS10_InteractionModelResults.csv.gz",
        s13 = "SupplementaryTables/DataS13_CellsPerMousePerCellType.csv",
    params:
        comparisons = config["Comparisons"]
    run:
        import pandas as pd, os
        os.makedirs("SupplementaryTables", exist_ok=True)

        shell("python3 -I Scripts/build_datas1_sample_overview.py")

        S4_KEY = ["CellOntology_Name", "tissue", "celltype"]
        ct   = pd.read_csv(input.celltype_info)
        ctis = pd.read_csv(input.celltypes_tis)
        for frame, label in ((ct, "celltype_info"), (ctis, "celltypes_tissues")):
            dup = frame.duplicated(subset=S4_KEY).sum()
            if dup:
                raise WorkflowError(
                    f"Data S4: {dup} duplicate rows on {S4_KEY} in {label}; "
                    "the merge below would fan out")
        s4 = ct.merge(ctis[S4_KEY + ["Overview"]], how="outer", on=S4_KEY)
        if len(s4) != len(ct):
            raise WorkflowError(
                f"Data S4: merge produced {len(s4)} rows from {len(ct)}; "
                "celltypes_tissues.csv is no longer a subset of celltype_info")
        s4.to_csv(output.s4, index=False)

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

        DEG_KEY_DTYPES = {"contrast": str, "subset_group": str}

        def normalise_subset_group(subset_group):
            """subset_group as a bare string: 4, 4.0, '4', '' and NaN -> '4'/''."""
            if subset_group is None:
                return ""
            s = str(subset_group).strip()
            if s in ("", "nan", "NaN", "None", "<NA>"):
                return ""
            try:
                f = float(s)
            except (TypeError, ValueError):
                return s
            return str(int(f)) if f.is_integer() else s

        def comparison_label(contrast, subset_group):
            sg = normalise_subset_group(subset_group)
            ct_s = str(contrast)
            if sg == "":                                 return "SP_All"
            if ct_s == "HCvsLAR" and sg == "4":          return "SPY"
            if ct_s == "HCvsLAR" and sg == "9":          return "SPO"
            if "group_4vsgroup_9" in ct_s and sg == "HC":  return "AGE"
            if "group_4vsgroup_9" in ct_s and sg == "LAR": return "AGS"
            return pd.NA

        def require_labelled(frame, table):
            unlabelled = frame[frame["comparison"].isna()]
            if not unlabelled.empty:
                combos = (unlabelled[["contrast", "subset_group"]]
                          .drop_duplicates().to_dict("records")
                          if {"contrast", "subset_group"} <= set(unlabelled.columns)
                          else [])
                raise WorkflowError(
                    f"{table}: {len(unlabelled)} rows have no comparison label. "
                    f"Unmapped contrast/subset_group combinations: {combos}")

        _COMP_MAP = {
            "HCvsLAR__nan": "SP_All", "HCvsLAR__NaN": "SP_All",
            "HCvsLAR__POOLED": "SP_All",
            "HCvsLAR__4": "SPY", "HCvsLAR__9": "SPO",
            "group_4vsgroup_9__HC": "AGE", "group_4vsgroup_9__LAR": "AGS",
        }
        _COMP_LABELS = set(_COMP_MAP.values())

        def remap_pw_comparison(s):
            return _COMP_MAP.get(str(s), s)

        def require_pw_labelled(frame, table):
            """Every comparison must be one of the DEG tables' labels."""
            unknown = sorted(set(frame["comparison"].astype(str)) - _COMP_LABELS)
            if unknown:
                raise WorkflowError(
                    f"{table}: comparison labels not in the shared vocabulary "
                    f"{sorted(_COMP_LABELS)}: {unknown}. Add them to _COMP_MAP "
                    "rather than depositing a table that will not join to the "
                    "DEG tables.")

        FITTED_CONTRAST = {
            "SP_All": "LAR - HC with age blocked (positive: higher in flight)",
            "SPY":    "LAR - HC within 4-month animals (positive: higher in flight)",
            "SPO":    "LAR - HC within 9-month animals (positive: higher in flight)",
            "AGE":    "9 mo - 4 mo within ground controls (positive: higher in the older animals)",
            "AGS":    "9 mo - 4 mo within flight animals (positive: higher in the older animals)",
            "interaction": "(LAR - HC at 9 mo) - (LAR - HC at 4 mo)",
        }

        def add_fitted_contrast(frame, table):
            """State the fitted difference per row, so no label has to be trusted."""
            unknown = sorted(set(frame["comparison"].astype(str)) - set(FITTED_CONTRAST))
            if unknown:
                raise WorkflowError(
                    f"{table}: no fitted-contrast description for {unknown}. "
                    "Add it to FITTED_CONTRAST; depositing a signed effect "
                    "whose direction is undocumented is how the reversed "
                    "HCvsLAR label became a problem in the first place.")
            frame["fitted_contrast"] = frame["comparison"].astype(str).map(FITTED_CONTRAST)
            return frame

        deg_frames = []
        for f in input.degs_wilcox:
            try:
                d = (pd.read_csv(f, dtype=DEG_KEY_DTYPES)
                       .drop(columns=["Unnamed: 0"], errors="ignore"))
                d["Tissue"] = f.split("/")[1]
                deg_frames.append(d)
            except Exception: pass
        degs = pd.concat(deg_frames, ignore_index=True)
        degs["comparison"] = degs.apply(
            lambda r: comparison_label(r.get("contrast"), r.get("subset_group")), axis=1)
        require_labelled(degs, "Data S6")
        if "gene" in degs.columns:
            degs["specificity_category_space"] = degs["gene"].astype(str).map(sp_classify)
            degs["specificity_category_age"]   = degs["gene"].astype(str).map(ag_classify)
        degs = add_fitted_contrast(degs, "Data S6")
        s6_cols = [c for c in ["gene", "Tissue", "celltype", "comparison",
                               "fitted_contrast", "avg_log2FC",
                               "p_val", "p_val_adj", "pct.1", "pct.2", "category",
                               "specificity_category_space", "specificity_category_age"]
                   if c in degs.columns]
        degs[s6_cols].to_csv(output.s6, index=False, compression="gzip")

        pw_frames = []
        pw_sources = [
            (input.pathways_pb, "limma-voom (pseudobulk)",
             config["Figures"]["primary_rank_method"], "primary"),
            (input.pathways_wx, "wilcox (cell-level)",
             "signed_p", "secondary"),
        ]
        for files, deg_method, rank_method, role in pw_sources:
            for f in files:
                try:
                    d = pd.read_csv(f).drop(columns=["Unnamed: 0"], errors="ignore")
                except Exception:
                    continue
                if "fdr q-val" not in d.columns:
                    continue
                d["Tissue"]      = f.split("/")[1]
                d["deg_method"]  = deg_method
                d["rank_method"] = rank_method
                d["analysis"]    = role
                if "comparison" in d.columns:
                    d["comparison"] = d["comparison"].map(remap_pw_comparison)
                pw_frames.append(d)
        pw = pd.concat(pw_frames, ignore_index=True)
        pw = pw[pd.to_numeric(pw["fdr q-val"], errors="coerce") < 0.05]
        require_pw_labelled(pw, "Data S8")
        pw = add_fitted_contrast(pw, "Data S8")
        s8_cols = [c for c in ["Tissue", "deg_method", "rank_method", "analysis",
                               "gene_set_database", "celltype", "comparison",
                               "fitted_contrast",
                               "name", "term", "es", "nes", "nom p-val", "fdr q-val",
                               "fwer p-val", "tag %", "gene %", "lead_genes", "direction"]
                   if c in pw.columns]
        pw[s8_cols].to_csv(output.s8, index=False, compression="gzip")
        print(f"[DataS8] {len(pw):,} enriched terms (FDR < 0.05): " +
              ", ".join(f"{m} {g} {v:,}" for (m, g), v in
                        pw.groupby(['deg_method', 'gene_set_database']).size().items()))
        missing = [(m, g)
                   for m in pw["deg_method"].unique()
                   for g in pw["gene_set_database"].unique()
                   if not ((pw["deg_method"] == m) &
                           (pw["gene_set_database"] == g)).any()]
        if missing:
            print(f"[DataS8] WARNING: no enriched terms for {missing}; "
                  "check the inputs expanded as expected")

        lv_frames = []
        for f in input.degs_lv:
            try:
                d = (pd.read_csv(f, dtype=DEG_KEY_DTYPES)
                       .drop(columns=["Unnamed: 0"], errors="ignore"))
                d["Tissue"] = f.split("/")[1]
                lv_frames.append(d)
            except Exception: pass
        if lv_frames:
            lv = pd.concat(lv_frames, ignore_index=True)
            lv["comparison"] = lv.apply(
                lambda r: comparison_label(r.get("contrast"), r.get("subset_group")), axis=1)
            require_labelled(lv, "Data S5")
            if "gene" in lv.columns:
                lv["specificity_category_space"] = lv["gene"].astype(str).map(sp_classify)
                lv["specificity_category_age"]   = lv["gene"].astype(str).map(ag_classify)
        else:
            lv = pd.DataFrame()
        interaction = (
            pd.read_csv(input.interaction_model)
              .drop(columns=["Unnamed: 0"], errors="ignore")
              .rename(columns={"tissue": "Tissue"})
        )
        im = interaction[(interaction["p_adj.loc__interaction"] < 0.05) &
                         (interaction["logFC__interaction"].abs() > 0.5)].copy()
        im = im.drop(columns=["avg_log2FC", "p_val_adj", "p_val"], errors="ignore")
        im = im.rename(columns={"logFC__interaction": "avg_log2FC",
                                "p_adj.loc__interaction": "p_val_adj",
                                "p_val__interaction": "p_val",
                                "t__interaction": "stat"})
        im["stat_name"] = "t"
        im["comparison"] = "interaction"
        im["specificity_category_space"] = im["gene"].astype(str).map(sp_classify)
        im["specificity_category_age"]   = im["gene"].astype(str).map(ag_classify)
        for frame, label in ((lv, "limma-voom DEGs"), (im, "interaction model")):
            duplicated = frame.columns[frame.columns.duplicated()].tolist()
            if duplicated:
                raise WorkflowError(
                    f"Duplicate columns in {label} before concat: {duplicated}"
                )
        lv = pd.concat([lv, im], ignore_index=True)
        lv = add_fitted_contrast(lv, "Data S5")
        s5_cols = [c for c in ["gene", "Tissue", "celltype", "comparison",
                               "fitted_contrast", "avg_log2FC",
                               "p_val", "p_val_adj", "stat", "stat_name", "category",
                               "specificity_category_space", "specificity_category_age"]
                   if c in lv.columns]
        lv[s5_cols].to_csv(output.s5, index=False, compression="gzip") if not lv.empty else \
            pd.DataFrame().to_csv(output.s5, index=False, compression="gzip")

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
            pd.concat(ora_frames, ignore_index=True).to_csv(output.s7, index=False, compression="gzip")
        else:
            pd.DataFrame().to_csv(output.s7, index=False, compression="gzip")

        counts = pd.read_csv(input.sample_celltype_counts)
        counts = counts[counts["n_cells"] > 0]

        unlabelled = counts["celltype"].isna()
        if unlabelled.any():
            print(f"Data S9: dropping {int(unlabelled.sum())} unannotated "
                  f"sample x cell type rows "
                  f"({int(counts.loc[unlabelled, 'n_cells'].sum())} cells) in "
                  f"{sorted(counts.loc[unlabelled, 'tissue'].unique())}")
            counts = counts[~unlabelled]

        MIN_CELLS_PSEUDOBULK = 10

        def arm_totals(frame, column, value):
            """Animals and cells per tissue x cell type for one arm of a contrast.

            n_mice counts animals contributing any cells; n_mice_ge10 counts
            those clearing the pseudobulk threshold. Only the latter decides
            whether pbDS can fit the cell type.
            """
            selected = frame[frame[column].astype(str) == str(value)]
            return (
                selected
                .groupby(["tissue", "celltype"])
                .agg(n_mice=("sample", "nunique"),
                     n_cells=("n_cells", "sum"),
                     n_mice_ge10=("n_cells",
                                  lambda col: int((col >= MIN_CELLS_PSEUDOBULK).sum())))
                .reset_index()
            )

        donor_frames = []
        for comparison, spec in params.comparisons.items():
            subset = counts
            subset_label = "all"
            if "subset_group" in spec:
                subset = counts[
                    counts[spec["subset_column"]].astype(str) == str(spec["subset_group"])
                ]
                subset_label = f'{spec["subset_column"]}={spec["subset_group"]}'

            arm1 = arm_totals(subset, spec["metadata"], spec["v1"])
            arm2 = arm_totals(subset, spec["metadata"], spec["v2"])
            merged = arm1.merge(
                arm2, on=["tissue", "celltype"], how="outer",
                suffixes=("_group1", "_group2"),
            )
            count_cols = [c for c in merged.columns
                          if c.startswith(("n_mice", "n_cells"))]
            merged[count_cols] = merged[count_cols].fillna(0)

            merged.insert(2, "comparison", comparison)
            merged.insert(3, "contrast", f'{spec["v1"]} vs {spec["v2"]}')
            merged.insert(4, "fitted_contrast",
                          f'{spec["v2"]} - {spec["v1"]}')
            merged.insert(5, "contrast_variable", spec["metadata"])
            merged.insert(6, "subset", subset_label)
            merged.insert(7, "group1", str(spec["v1"]))
            merged.insert(8, "group2", str(spec["v2"]))
            donor_frames.append(merged)

        donors = pd.concat(donor_frames, ignore_index=True)
        for col in ("n_mice_group1", "n_mice_group2", "n_cells_group1",
                    "n_cells_group2", "n_mice_ge10_group1", "n_mice_ge10_group2"):
            donors[col] = donors[col].astype(int)

        donors["pseudobulk_eligible"] = (
            (donors["n_mice_ge10_group1"] >= 2) & (donors["n_mice_ge10_group2"] >= 2)
        )
        donors["descriptive_logfc_eligible"] = (
            (donors["n_mice_ge10_group1"] >= 1) & (donors["n_mice_ge10_group2"] >= 1)
        )
        donors["wilcoxon_eligible"] = (
            (donors["n_cells_group1"] > 3) & (donors["n_cells_group2"] > 3)
        )

        POOLED_COMPARISON = "comp1"

        samples_all = pd.read_csv(input.cell_counts)
        pooled_calls = lv[lv["comparison"] == "SP_All"]

        design = (counts[counts["n_cells"] >= MIN_CELLS_PSEUDOBULK]
                  .groupby(["tissue", "celltype", "group", "age"])["sample"]
                  .nunique().reset_index(name="n_mice"))
        filled = (design[design["n_mice"] >= 2]
                  .groupby(["tissue", "celltype"]).size())
        inter_eligible = (filled[filled == 4].reset_index()
                          .groupby("tissue").size())

        summary = pd.DataFrame({
            "tissue_samples_retained":
                samples_all.groupby("tissue")["sample"].nunique(),
            "tissue_samples_excluded":
                pd.read_csv(input.removed).groupby("tissue").size(),
            "tissue_celltypes_annotated":
                counts.groupby("tissue")["celltype"].nunique(),
            "tissue_eligible_pooled":
                donors[(donors["comparison"] == POOLED_COMPARISON)
                       & donors["pseudobulk_eligible"]].groupby("tissue").size(),
            "tissue_eligible_interaction": inter_eligible,
            "tissue_interaction_fitted":
                interaction.groupby("Tissue")["celltype"].nunique(),
            "tissue_celltypes_with_degs":
                pooled_calls.groupby("Tissue")["celltype"].nunique(),
            "tissue_pooled_deg_calls":
                pooled_calls.groupby("Tissue").size(),
        }).fillna(0).astype(int)
        summary.index.name = "tissue"
        summary["tissue_samples_collected"] = (summary["tissue_samples_retained"]
                                               + summary["tissue_samples_excluded"])

        LAUNCH_AGE = {"4": "3", "9": "8"}
        design_cells = (samples_all.groupby(["tissue", "group", "age"])["sample"]
                        .nunique().reset_index(name="n_mice"))
        design_cells["cell"] = ("tissue_n_mice_"
                                + design_cells["group"].astype(str) + "_"
                                + design_cells["age"].astype(str).map(LAUNCH_AGE))
        summary = summary.join(
            design_cells.pivot_table(index="tissue", columns="cell",
                                     values="n_mice", fill_value=0),
            how="left")

        summary_cols = ["tissue_samples_collected", "tissue_samples_excluded",
                        "tissue_samples_retained",
                        "tissue_n_mice_HC_3", "tissue_n_mice_HC_8",
                        "tissue_n_mice_LAR_3", "tissue_n_mice_LAR_8",
                        "tissue_celltypes_annotated", "tissue_eligible_pooled",
                        "tissue_eligible_interaction",
                        "tissue_interaction_fitted",
                        "tissue_celltypes_with_degs", "tissue_pooled_deg_calls"]
        missing_cols = [c for c in summary_cols if c not in summary.columns]
        if missing_cols:
            raise WorkflowError(f"Data S9 summary is missing {missing_cols}")
        summary = summary[summary_cols].fillna(0).astype(int)

        donors = donors.merge(summary.reset_index(), on="tissue", how="left")
        unmatched = donors[summary_cols[0]].isna().sum()
        if unmatched:
            raise WorkflowError(
                f"Data S9: {unmatched} rows got no per-tissue summary")
        print("[DataS9] per-tissue summary: "
              f"{summary['tissue_samples_retained'].sum()} samples retained, "
              f"{summary['tissue_celltypes_annotated'].sum()} annotated, "
              f"{summary['tissue_eligible_pooled'].sum()} eligible pooled, "
              f"{summary['tissue_interaction_fitted'].sum()} interaction fits, "
              f"{summary['tissue_pooled_deg_calls'].sum():,} pooled calls")

        donors.sort_values(["tissue", "celltype", "comparison"]).to_csv(
            output.s9, index=False
        )

        import numpy as np
        s10 = interaction.copy()
        s10["SE__interaction"] = (
            (s10["logFC__interaction"] / s10["t__interaction"])
            .abs()
            .replace([np.inf, -np.inf], np.nan)
        )
        s10["CI95_lower__interaction"] = s10["logFC__interaction"] - 1.96 * s10["SE__interaction"]
        s10["CI95_upper__interaction"] = s10["logFC__interaction"] + 1.96 * s10["SE__interaction"]

        design_cells = (
            counts
            .groupby(["tissue", "celltype", "group", "age"], dropna=False)
            .agg(n_mice=("sample", "nunique"))
            .reset_index()
        )
        AGE_AT_LAUNCH = {"4": "3", "9": "8"}
        design_cells["arm"] = (
            "n_mice_" + design_cells["group"].astype(str)
            + "_age" + design_cells["age"].astype(str).map(
                lambda a: AGE_AT_LAUNCH.get(a, a))
        )
        design_wide = (
            design_cells
            .pivot_table(index=["tissue", "celltype"], columns="arm",
                         values="n_mice", fill_value=0)
            .reset_index()
        )
        design_wide.columns.name = None
        for col in design_wide.columns:
            if col.startswith("n_mice_"):
                design_wide[col] = design_wide[col].astype(int)

        s10 = s10.merge(design_wide, how="left",
                        left_on=["Tissue", "celltype"], right_on=["tissue", "celltype"])
        s10 = s10.drop(columns=["tissue"], errors="ignore")
        mice_cols = sorted(c for c in design_wide.columns if c.startswith("n_mice_"))

        p_nom = s10["p_val__interaction"]
        tested = p_nom.notna()
        n_tests = int(tested.sum())
        s10["q_global__interaction"] = np.nan
        if n_tests > 0:
            order = p_nom[tested].sort_values(kind="mergesort").index
            qv = p_nom.loc[order].to_numpy() * n_tests / np.arange(1, n_tests + 1)
            qv = np.minimum.accumulate(qv[::-1])[::-1]
            s10.loc[order, "q_global__interaction"] = np.clip(qv, 0, 1)
            print(f"Data S10: BH over {n_tests} interaction tests "
                  f"({s10['Tissue'].nunique()} tissues, "
                  f"{s10.groupby(['Tissue','celltype']).ngroups} tissue x cell types); "
                  f"{int((s10['q_global__interaction'] < 0.05).sum())} at q < 0.05, "
                  f"smallest q = {s10['q_global__interaction'].min():.3f}")

        s10_cols = [c for c in [
            "gene", "Tissue", "celltype",
            "logFC__interaction", "SE__interaction",
            "CI95_lower__interaction", "CI95_upper__interaction",
            "AveExpr__interaction", "t__interaction", "B__interaction",
            "p_val__interaction",
            "p_adj.loc__interaction",
            "p_adj.glb__interaction",
            "q_global__interaction",
            *mice_cols,
            "n_celltypes_tested", "n_celltypes_excluded", "category",
        ] if c in s10.columns]
        if "category" in s10.columns:
            s10["category"] = s10["category"].replace(
                {"Not deregulated": "Not significant",
                 "Sig. upregulated": "Significantly higher in flight",
                 "Sig. downregulated": "Significantly lower in flight"})
        s10[s10_cols].sort_values(
            ["Tissue", "celltype", "p_val__interaction"]
        ).to_csv(output.s10, index=False, compression="gzip")

        per_mouse = pd.read_csv(input.sample_celltype_counts)
        per_mouse["arm"] = (per_mouse["group"].astype(str) + "_"
                            + per_mouse["age"].astype(str))
        per_mouse["mouse"] = per_mouse.groupby(["tissue", "arm"])["sample"].transform(
            lambda col: pd.Series(pd.factorize(col)[0] + 1, index=col.index)).astype(str)
        per_mouse["col"] = per_mouse["arm"] + "_m" + per_mouse["mouse"]

        s13 = (per_mouse.pivot_table(index=["tissue", "celltype"], columns="col",
                                     values="n_cells", aggfunc="sum", fill_value=0)
               .astype(int).reset_index())
        mouse_cols = [c for arm in ("HC_4", "HC_9", "LAR_4", "LAR_9")
                      for c in sorted(s13.columns) if str(c).startswith(arm)]
        s13 = s13[["tissue", "celltype"] + mouse_cols]
        s13["total_cells"] = s13[mouse_cols].sum(axis=1)
        s13["n_mice_any"]  = (s13[mouse_cols] > 0).sum(axis=1)
        s13["n_mice_ge10"] = (s13[mouse_cols] >= 10).sum(axis=1)

        MIN_CELLS = 10
        per_arm = {arm: (s13[[c for c in mouse_cols if str(c).startswith(arm)]]
                         >= MIN_CELLS).sum(axis=1)
                   for arm in ("HC_4", "HC_9", "LAR_4", "LAR_9")}
        for label, (arm_a, arm_b) in {"SPY": ("HC_4", "LAR_4"),
                                      "SPO": ("HC_9", "LAR_9"),
                                      "AGE": ("HC_4", "HC_9"),
                                      "AGS": ("LAR_4", "LAR_9")}.items():
            s13[f"tested_{label}"]      = (per_arm[arm_a] >= 2) & (per_arm[arm_b] >= 2)
            s13[f"descriptive_{label}"] = (per_arm[arm_a] >= 1) & (per_arm[arm_b] >= 1)

        s13 = s13.rename(columns={c: c.replace("HC_4_", "HC_3_")
                                   .replace("HC_9_", "HC_8_")
                                   .replace("LAR_4_", "LAR_3_")
                                   .replace("LAR_9_", "LAR_8_")
                                  for c in s13.columns if str(c).startswith(
                                      ("HC_4_", "HC_9_", "LAR_4_", "LAR_9_"))})

        s13.sort_values(["tissue", "total_cells"], ascending=[True, False]).to_csv(
            output.s13, index=False)

rule generate_paper_numbers:
    input:
        expand("Results/{Tissue}/DEGs/de_{deg_method}_for_{celltype_column}_FCandP_filtered.csv",
               Tissue=TISSUES, deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"]),
        expand("Results/{Tissue}/DEGs/de_wilcox_for_{celltype_column}_FCandP_filtered.csv",
               Tissue=TISSUES, celltype_column=config["DEG"]["celltype_column"]),
        "Analysis/Space_Overlap.csv",
        "Analysis/Celltype_Specific_Space.csv",
        "Analysis/Cellcluster_Specific_Space.csv",
        "Analysis/Tissue_Specific_Space.csv",
        "Analysis/Age_Specific.csv",
        "Analysis/Celltype_Specific_Age.csv",
        "Analysis/Cellcluster_Specific_Age.csv",
        "Analysis/Tissue_Specific_Age.csv",
        "Analysis/ORA_tissue_Space.csv",
        "Analysis/ORA_cellCluster_Space.csv",
        "Analysis/ORA_tissue_Age.csv",
        "Analysis/ORA_cellCluster_Age.csv",
        "Analysis/ORA_tissue_up_Space.csv",
        "Analysis/ORA_tissue_down_Space.csv",
        "Analysis/ORA_cellCluster_up_Space.csv",
        "Analysis/ORA_cellCluster_down_Space.csv",
        "Analysis/ORA_tissue_up_Age.csv",
        "Analysis/ORA_tissue_down_Age.csv",
        "Analysis/ORA_cellCluster_up_Age.csv",
        "Analysis/ORA_cellCluster_down_Age.csv",
        "Analysis/Condition_Age_MixedModel.csv"
    output:
        "Paper_Numbers/paper_numbers.md",
        "Paper_Numbers/values/stats.tsv"
    params:
        deg_method = config["Figures"]["primary_deg_method"],
    conda:
        "../envs/plotting.yaml"
    shell:
        "Rscript Scripts/generate_results_stats.R {params.deg_method}"

rule build_tissue_table:
    """Per-tissue totals: samples, animals per design cell, eligibility, DEGs.

    NOT part of any aggregate target since 2026-12-13. This was Table 1 of the
    main text; the table was removed and its content became the tissue_-
    prefixed columns of Data S9, which generate_supplementary_tables computes
    independently. The rule is kept because building it by name
    (`snakemake Paper_Numbers/table1_tissues.md`) is the cross-check on those
    columns: all eight totals should agree.

    Answers reviewer R1 round-2 major comments 1 and 5. The script existed
    since 2026-11-25 but had no rule, so its output was produced by hand and
    pasted into PaperDraft/paper_revised.md -- which is why Table 1 missed the
    Myeloid Cerebellum re-run of 2026-12-03 and still showed that tissue as a
    null. Reads small CSVs, plus the interaction fit streamed for its keys.

    The interaction model is an input because the table reports both the cell
    types ELIGIBLE for it (a design property) and those it returned a FIT for,
    which is the smaller number the reviewer sees in Data S10. Declaring it
    keeps the two in step; without it the table would keep an eligibility
    count from one run beside a fitted count from another.
    """
    input:
        "Analysis/cell_counts_per_sample.csv",
        "data/precomputed/cells_per_mouse_per_celltype.csv",
        "Analysis/Condition_Age_MixedModel.csv",
        expand("Results/{Tissue}/DEGs/de_{deg_method}_for_{celltype_column}_FCandP_filtered.csv",
               Tissue=TISSUES, deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"]),
    output:
        "Paper_Numbers/table1_tissues.md"
    shell:
        "python3 Scripts/build_tissue_table.py > {output}"

rule plotting_all:
    input:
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
        "Plots_For_Paper/Overview/Number_Cells_Overview.pdf",
        "Plots_For_Paper/Overview/Overview_CellID_DimPlot_NR.png",
        "Plots_For_Paper/Overview/DotPlot_CellGroups.pdf",
        "Plots_For_Paper/Overview/QPCA_compariative.pdf",
        "Plots_For_Paper/Overview/CorrelationAGandSP.pdf",
        expand("Plots_For_Paper/SpaceResponse/BarplotNumberDEGsPerTissue_SP_{deg_method}_{celltype_column}.pdf",
               deg_method=config["DEG"]["method"], celltype_column=config["DEG"]["celltype_column"]),
        expand("Plots_For_Paper/SpaceResponse/ScatterPlotNumDEGs_4vs9_{deg_method}_{celltype_column}.pdf",
               deg_method=config["DEG"]["method"], celltype_column=config["DEG"]["celltype_column"]),
        expand("Plots_For_Paper/SpaceResponse/Histogram_mRNA_freq_{deg_method}_{celltype_column}.pdf",
               deg_method=config["DEG"]["method"], celltype_column=config["DEG"]["celltype_column"]),
        expand("Plots_For_Paper/SpaceResponse/PerMouseConsistency_limma-voom_{celltype_column}.pdf",
               celltype_column=config["DEG"]["celltype_column"]),
        "Plots_For_Paper/Supplementary/Pathway_Cluster_Heatmap.pdf",
        expand("Plots_For_Paper/Supplementary/Pathway_SPY_vs_SPO_{celltype_column}.pdf",
               celltype_column=config["DEG"]["celltype_column"]),
        expand("Plots_For_Paper/Supplementary/Pathway_NES_Concordance_{celltype_column}.pdf",
               celltype_column=config["DEG"]["celltype_column"]),
        expand("Plots_For_Paper/Supplementary/Systemic_Genes_Heatmap_{deg_method}_{celltype_column}.pdf",
               deg_method=config["DEG"]["method"], celltype_column=config["DEG"]["celltype_column"]),
        "Plots_For_Paper/SpaceResponse/DotPlotRibosomal.pdf",
        expand("Plots_For_Paper/SpaceResponse/Pathway_SP_colored_{deg_method}_{celltype_column}_{rank_method}_{gene_sets}_{direction}.pdf",
               deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"],
               rank_method=config["Figures"]["primary_rank_method"],
               gene_sets=config["Figures"]["primary_gene_sets"],
               direction=config["Figures"]["primary_direction"]),
        expand("Plots_For_Paper/SpaceResponse/Pooled_top20_barplot_{deg_method}_{celltype_column}_{rank_method}_{gene_sets}_{direction}.pdf",
               deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"],
               rank_method=config["Figures"]["primary_rank_method"],
               gene_sets=config["Figures"]["primary_gene_sets"],
               direction=config["Figures"]["primary_direction"]),
        expand_methods_ranks("Plots_For_Paper/SpaceResponse/pathway_alternatives/Pathway_SP_colored_{deg_method}_{celltype_column}_{rank_method}_{gene_sets}_{direction}.pdf",
               celltype_column=config["DEG"]["celltype_column"],
               gene_sets=config["GSEA"]["gene_sets"],
               direction=config["GSEA"]["direction"]),
        "Plots_For_Paper/SpaceSpecificity/Upset_Gene_Groups.pdf",
        "Plots_For_Paper/SpaceSpecificity/Number_Specific_Tissue_DEGs.pdf",
        "Plots_For_Paper/SpaceSpecificity/Number_Specific_CellGroup_DEGs.pdf",
        "Plots_For_Paper/SpaceSpecificity/ORA_CellCluster_ByTissue.pdf",
        "Plots_For_Paper/SpaceSpecificity/ORA_Tissue_ByCelltype.pdf",
        "Plots_For_Paper/SpaceSpecificity/Pathways_CellCluster.pdf",
        "Plots_For_Paper/SpaceSpecificity/Overview_Specific_RNA.pdf",
        expand("Plots_For_Paper/AgeResponse/BarplotNumberDEGsPerTissue_AG_{deg_method}_{celltype_column}.pdf",
               deg_method=config["DEG"]["method"], celltype_column=config["DEG"]["celltype_column"]),
        expand("Plots_For_Paper/AgeResponse/ScatterPlotNumDEGs_HCvsLAR_{deg_method}_{celltype_column}.pdf",
               deg_method=config["DEG"]["method"], celltype_column=config["DEG"]["celltype_column"]),
        expand("Plots_For_Paper/AgeResponse/Significant_Correlations_AG_{deg_method}_{celltype_column}.pdf",
               deg_method=config["DEG"]["method"], celltype_column=config["DEG"]["celltype_column"]),
        expand("Plots_For_Paper/AgeResponse/Pathway_AG_colored_{deg_method}_{celltype_column}_{rank_method}_{gene_sets}_{direction}.pdf",
               deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"],
               rank_method=config["Figures"]["primary_rank_method"],
               gene_sets=config["Figures"]["primary_gene_sets"],
               direction=config["Figures"]["primary_direction"]),
        "Plots_For_Paper/AgeResponse/Age_Recurrent_Sets.pdf",
        "Plots_For_Paper/AgeResponse/Age_NES_Concordance.pdf",
        "Plots_For_Paper/AgeResponse/Age_Inflammation_PerMouse.pdf",
        expand_methods_ranks("Plots_For_Paper/AgeResponse/pathway_alternatives/Pathway_AG_colored_{deg_method}_{celltype_column}_{rank_method}_{gene_sets}_{direction}.pdf",
               celltype_column=config["DEG"]["celltype_column"],
               gene_sets=config["GSEA"]["gene_sets"],
               direction=config["GSEA"]["direction"]),
        expand("Plots_For_Paper/AgeResponse/DotPlot_SpecificityScore_{deg_method}_{celltype_column}.pdf",
               deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"]),
        "Plots_For_Paper/AgeResponse/ORA_CellCluster_Immune_Age.pdf",
        "Plots_For_Paper/AgeResponse/ORA_Tissue_Specific_Age.pdf",
        expand("Plots_For_Paper/AgeResponse/Heatmap_Pathways_AGS_{deg_method}_{celltype_column}_{rank_method}_{gene_sets}_{direction}.pdf",
               deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"],
               rank_method=config["Figures"]["primary_rank_method"],
               gene_sets=config["Figures"]["primary_gene_sets"],
               direction=config["Figures"]["primary_direction"]),
        expand("Plots_For_Paper/AgeResponse/Heatmap_Pathways_AGS_{deg_method}_{celltype_column}_{rank_method}_{gene_sets}_{direction}.svg",
               deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"],
               rank_method=config["Figures"]["primary_rank_method"],
               gene_sets=config["Figures"]["primary_gene_sets"],
               direction=config["Figures"]["primary_direction"]),
        "Plots_For_Paper/Supplementary/CirclePlotCl9.pdf",
        "Plots_For_Paper/Supplementary/NumberCells_Overview.pdf",
        expand("Plots_For_Paper/SpaceResponse/Heatmap_Pathways_POOLED_" + PW_SUFFIX + ".pdf",
               **PRIMARY_PW),
        expand("Plots_For_Paper/Supplementary/Heatmap_Pathways_SPY_" + PW_SUFFIX + ".pdf",
               **PRIMARY_PW),
        expand("Plots_For_Paper/Supplementary/Heatmap_Pathways_SPO_" + PW_SUFFIX + ".pdf",
               **PRIMARY_PW),
        expand("Plots_For_Paper/Supplementary/Heatmap_Pathways_Combined_" + PW_SUFFIX + ".pdf",
               **PRIMARY_PW),
        expand("Plots_For_Paper/Supplementary/AUCCConcordance/Heatmap_Pathways_SPY_SPO_" + PW_SUFFIX + ".pdf",
               **PRIMARY_PW),
        expand_methods_ranks("Plots_For_Paper/Supplementary/pathway_alternatives/Heatmap_Pathways_SPY_{deg_method}_{celltype_column}_{rank_method}_{gene_sets}_{direction}.pdf",
               celltype_column=config["DEG"]["celltype_column"],
               gene_sets=config["GSEA"]["gene_sets"],
               direction=config["GSEA"]["direction"]),
        "Plots_For_Paper/Supplementary/TissueSpecificDEGs/TissueSpecific_ECM_DEGs.pdf",
        expand("Plots_For_Paper/Supplementary/Deregulated_Ribosomal_Genes_{deg_method}_{celltype_column}.pdf",
               deg_method=config["DEG"]["method"], celltype_column=config["DEG"]["celltype_column"]),
        "Plots_For_Paper/Supplementary/ImmunePathwaysAge/ImmunePathways_AGS_AGE.pdf",
        "Plots_For_Paper/Supplementary/Upset_Gene_Groups_Age.pdf",
        expand("Plots_For_Paper/Supplementary/Ranking_Comparison_{deg_method}_{celltype_column}_{gene_sets}_{direction}.pdf",
               deg_method=config["DEG"]["method"], celltype_column=config["DEG"]["celltype_column"],
               gene_sets=config["GSEA"]["gene_sets"], direction=config["GSEA"]["direction"]),
        expand("Plots_For_Paper/Supplementary/DEGMethod_Comparison_{celltype_column}_{rank_method}_{gene_sets}_{direction}.pdf",
               celltype_column=config["DEG"]["celltype_column"],
               rank_method=rank_methods_for("wilcox"),
               gene_sets=config["GSEA"]["gene_sets"], direction=config["GSEA"]["direction"]),
        expand("Plots_For_Paper/Supplementary/DEG_Summary_Heatmap_{deg_method}_{celltype_column}.pdf",
               deg_method=config["DEG"]["method"], celltype_column=config["DEG"]["celltype_column"]),
        expand("Plots_For_Paper/Supplementary/DEG_Summary_NDEGs_{deg_method}_{celltype_column}.pdf",
               deg_method=config["DEG"]["method"], celltype_column=config["DEG"]["celltype_column"]),
        expand("Plots_For_Paper/Supplementary/DEG_Summary_AvgFC_{deg_method}_{celltype_column}.pdf",
               deg_method=config["DEG"]["method"], celltype_column=config["DEG"]["celltype_column"]),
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
        "Plots_For_Paper/Supplementary/TissueSimilarity/Similarities_Tissues.pdf",
        "Plots_For_Paper/Supplementary/S14C_Similarities_Celltypes.pdf",
        "Plots_For_Paper/Supplementary/SimilarityHeatmaps",
        "Plots_For_Paper/Supplementary/PreprocessingQC/Preprocessing_QC.pdf",
        "CheckAndFixAnnotation/ManualAnnotation_Marker",
        "Plots_For_Paper/Supplementary/MarkerDotplots/MarkerDotplots.pdf",
        "Plots_For_Paper/Supplementary/ClusterComposition/ClusterComposition.pdf",
        "Plots_For_Paper/Supplementary/Stability/Stability.pdf",
        "Plots_For_Paper/Supplementary/AUCCConcordance/AUCC_Concordance.pdf",
        "Plots_For_Paper/ResponseToReviewers/MethodAgreement.pdf",
        "Plots_For_Paper/Supplementary/PooledVsStratified.pdf",
        "Plots_For_Paper/Supplementary/ECMHeatmap/ECM_Heatmap_SPY.pdf",
        "Plots_For_Paper/Supplementary/ECMHeatmap/ECM_Heatmap_SPO.pdf",
        "Plots_For_Paper/Supplementary/ECMHeatmap/ECM_Heatmap_Significant.pdf",
        "Plots_For_Paper/Supplementary/TissueSpecificDEGs/TissueSpecific_ECM_DEGs.pdf",
        "Plots_For_Paper/Supplementary/CellClusterSpecificDEGs/CellClusterSpecific_DEGs.pdf",
        "Plots_For_Paper/Supplementary/CellClusterPathways/CellCluster_Pathways.pdf",
        "Plots_For_Paper/Supplementary/RibosomalScatter/RibosomalScatter.pdf",
        "Plots_For_Paper/ResponseToReviewers/RibosomalScatter_BothMethods.pdf",
        "Plots_For_Paper/Supplementary/InteractionModel/InteractionModel_TopGenes.pdf",
        "Plots_For_Paper/Supplementary/ImmunePathwaysAge/ImmunePathways_AGS_AGE.pdf",
        "Plots_For_Paper/Supplementary/TissueSimilarity/Similarity_AGS.pdf",
        "Plots_For_Paper/Supplementary/MarrowAgeChanges/Marrow_AgeChanges.pdf",
        "Plots_For_Paper/Supplementary/FigureS_WilcoxAgeSecondary.pdf",
        "Plots_For_Paper/Supplementary/InteractionPerMouse.pdf",
        "SupplementaryTables/DataS1_SampleOverview.csv",
        "SupplementaryTables/DataS4_CellTypeTaxonomy.csv",
        "SupplementaryTables/DataS6_DEGResults.csv.gz",
        "SupplementaryTables/DataS8_PathwayResults.csv.gz",
        "SupplementaryTables/DataS5_PseudobulkDEGs.csv.gz",
        "SupplementaryTables/DataS7_ORAResults.csv.gz",
        "SupplementaryTables/DataS12_GSEA_Ranking_Robustness.csv"

ASSEMBLED_FIGURES = ["Overview_Variance", "SpaceResponse_Recurrent", "SpaceSpecificity", "AgeResponse_Pathways",
                     "PooledVsStrata",
                     "AnalysisStability",
                     "RecurrentGenesDetail",
                     "PathwayAlternatives",
                     "CellChatSCAT",
                     "TissueClusterSpecificDetail",
                     "AgeBurdenAndPathways",
                     "InteractionModel",
                     "SimilarityAndSpecificity",
                     "InteractionPerMouse"]

VELOCITY_ASSEMBLY_PANELS = []

rule assemble_figures:
    """Compose the multi-panel paper figures from the per-panel outputs.

    Previously run by hand after plotting_all, which left the final deliverable
    outside the DAG — nothing checked that the assembled figures matched the
    current panels. Depending on the whole plotting stage is coarse (any panel
    change rebuilds all six figures) but it is correct, and assembly is cheap
    next to producing the panels.

    Which panel variant is used (Wilcoxon or pseudobulk, and which GSEA ranking)
    comes from Figures.* in analysis.config.yaml — see the note there about the
    reviewer's request to make the pseudobulk analysis primary.
    """
    input:
        rules.plotting_all.input,
        velocity = VELOCITY_ASSEMBLY_PANELS
    params:
        deg_method      = config["Figures"]["primary_deg_method"],
        celltype_column = config["DEG"]["celltype_column"],
        rank_method     = config["Figures"]["primary_rank_method"],
        gene_sets       = config["Figures"]["primary_gene_sets"],
        direction       = config["Figures"]["primary_direction"]
    output:
        expand("Plots_For_Paper/Assembled/{figure}.{ext}",
               figure=ASSEMBLED_FIGURES, ext=["pdf", "png"])
    log:
        "logs/assemble_figures.log"
    conda:
        "../envs/assemble_figures.yml"
    script:
        "../Scripts/assemble_figures.R"

SUBMISSION_STANDALONE = [
    "Plots_For_Paper/Supplementary/PreprocessingQC/Preprocessing_QC.pdf",
    "Plots_For_Paper/Supplementary/MarkerDotplots/MarkerDotplots.pdf",
    "Plots_For_Paper/Supplementary/ClusterComposition/ClusterComposition.pdf",
    "Plots_For_Paper/SpaceSpecificity/Pathways_CellCluster_Supplement.pdf",
    "Plots_For_Paper/Supplementary/FigureS_WilcoxAgeSecondary.pdf",
    "Plots_For_Paper/Supplementary/InteractionPerMouse.pdf",
]

rule submission_folder:
    """Copy every manuscript figure and table into Submission/, named by its
    manuscript number.

    WHY. The pipeline's output paths are historical: a figure's folder is the
    number it had when the rule was written. After the supplement was merged
    from 24 figures to 17 on 2026-12-08 almost none of them agree with the
    paper any more -- Fig. S6 is in Supplementary/S11/, Fig. S14 is in
    Supplementary/S12/, Fig. S11 is not under Supplementary/ at all. Renaming
    the folders would mean touching every rule that writes into them, so the
    files are copied out under the names the manuscript uses instead.

    The copy is one-way and the originals are untouched, so re-running the
    plotting stage and re-running this is always safe.

    Carries PaperDraft/paper.md too, as Manuscript/Manuscript.md. The .qmd is
    the source and still holds `r n("...")` calls instead of numbers, so the
    rendered file is the one to hand anyone.

    directory() rather than a file list: the table names carry their own
    descriptive suffixes (DataS6_DEGResults.csv.gz) and which of them are
    gzipped has changed over the project, so enumerating them here would be a
    second place to keep in step. The script reports anything missing and exits
    non-zero, which is the check that matters.
    """
    input:
        assembled = expand("Plots_For_Paper/Assembled/{figure}.{ext}",
                           figure=ASSEMBLED_FIGURES, ext=["pdf", "png"]),
        standalone = SUBMISSION_STANDALONE,
        manuscript = "PaperDraft/paper.md"
    output:
        directory("Submission/Figures"),
        directory("Submission/Tables"),
        directory("Submission/Manuscript")
    log:
        "logs/collect_submission.log"
    shell:
        "python3 Scripts/collect_submission.py > {log} 2>&1"
