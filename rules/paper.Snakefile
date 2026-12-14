import os

os.makedirs("logs/revision", exist_ok=True)

rule gene_frequency_values:
    """Fig. 2C/2D recurrence numbers, keyed for the manuscript.

    These were previously recomputed by hand in a scratch script, and
    paper_numbers.md Sections 6 and 12 are NOT a substitute: they report the
    >=40 / >=35 thresholds on the Wilcoxon, age-stratified lists and give the
    wrong answer for these sentences.

    Reads the unfiltered DEG tables as well as the filtered ones, to count the
    units that were fitted but yielded no DEG -- about 260 MB streamed. Run on
    the server, not over the mount.
    """
    input:
        filtered = expand("Results/{Tissue}/DEGs/de_{deg_method}_for_{celltype_column}_FCandP_filtered.csv",
                          Tissue=TISSUES, deg_method=config["Figures"]["primary_deg_method"],
                          celltype_column=config["DEG"]["celltype_column"]),
        unfiltered = expand("Results/{Tissue}/DEGs/de_{deg_method}_for_{celltype_column}.csv",
                            Tissue=TISSUES, deg_method=config["Figures"]["primary_deg_method"],
                            celltype_column=config["DEG"]["celltype_column"]),
    output:
        "Paper_Numbers/values/gene_frequency.tsv"
    params:
        deg_method = config["Figures"]["primary_deg_method"],
    shell:
        "python3 -I Scripts/report_gene_frequency.py --method {params.deg_method} "
        "--values-tsv {output} > logs/revision/gene_frequency.txt"

rule aucc_values:
    """Threshold-free concordance (AUCC), keyed for the manuscript.

    Reads one small CSV written by Scripts/analysis_aucc_concordance.R. The
    Results quote medians over cell types for two of its comparisons, each
    against its own null expectation -- the median alone says nothing.
    """
    input:
        "data/precomputed/aucc_concordance.csv"
    output:
        "Paper_Numbers/values/aucc.tsv"
    shell:
        "python3 -I Scripts/report_aucc_values.py --values-tsv {output} "
        "> logs/revision/aucc_values.txt"

rule heart_immune_composition:
    """Composition of the heart-ventricle immune cluster, and its keyed values.

    Reviewer R2.2 asked whether the interaction signal in this cluster could be
    a shift in immune-cell composition rather than an expression change within a
    stable subtype. The script answering that question had no rule until
    2026-12-10: it was run by hand on 2026-11-25, its numbers were typed into
    the manuscript as literals, and the correlation it computes between
    neutrophil content and the interaction genes was described in the Methods
    but never reported. It is in the DAG now, and the numbers are keyed, so the
    Results quote this run or the render stops.

    Reads the Heart_Ventricles object -- one tissue, but a Seurat object: this
    is the slow rule of this file. The interaction table is an input because the
    cluster's calls define the gene set whose per-animal abundance is tracked.

    The script is still runnable standalone (Rscript Scripts/analysis_heart_
    immune_composition.R), which is how it is usually iterated on; the rule
    exists so the manuscript cannot be built from a copy nobody re-ran.
    """
    input:
        object = join(DATA_ROOT, "Heart_Ventricles/AnnotatedObject_cleaned_wAgeGroup.rds"),
        interaction = "Analysis/Condition_Age_MixedModel.csv",
        functions = "Scripts/Functions/paper_values.R",
    output:
        values     = "Paper_Numbers/values/heart_immune.tsv",
        per_mouse  = "Analysis/heart_immune_composition_per_mouse.csv",
        tracking   = "Analysis/heart_immune_interaction_per_mouse.csv",
        per_cell   = "Analysis/heart_immune_per_cell_calls.csv",
        report     = "Analysis/heart_immune_composition_report.txt",
    log:
        "logs/heart_immune_composition.log"
    conda:
        "../envs/single_cell_R_diffexp.yml"
    shell:
        "Rscript Scripts/analysis_heart_immune_composition.R > {log} 2>&1"

rule interaction_fdr_values:
    """Interaction model at all three correction levels.

    Only the within-cell-type level is carried in the model output; the
    within-tissue and whole-analysis BH recomputations were previously done by
    hand, which left the smallest global q-value without a reproducible source.
    The manuscript's conclusion rests on the third level, so it cannot stay
    hand-computed. Reads one CSV.
    """
    input:
        "Analysis/Condition_Age_MixedModel.csv"
    output:
        "Paper_Numbers/values/interaction.tsv"
    shell:
        "python3 -I Scripts/report_interaction_fdr.py --values-tsv {output} "
        "> logs/revision/interaction_fdr.txt"

rule deg_summary_values:
    """SPY/SPO concordance counts, keyed for the manuscript.

    Needs the UNFILTERED tables as well: a SPY DEG that is not significant in
    SPO has no filtered row there but still has a fitted fold-change, and the
    "same direction in SPO" figure is defined over exactly those. ~260 MB
    streamed -- run on the server, not over the mount.

    Also writes the tidy counts behind the concordance panel of Fig. S6, so
    that panel and the Results quote one derivation rather than two. This is
    why a plotting rule depends on a rule in this file.
    """
    input:
        filtered = expand("Results/{Tissue}/DEGs/de_{deg_method}_for_{celltype_column}_FCandP_filtered.csv",
                          Tissue=TISSUES, deg_method=config["Figures"]["primary_deg_method"],
                          celltype_column=config["DEG"]["celltype_column"]),
        unfiltered = expand("Results/{Tissue}/DEGs/de_{deg_method}_for_{celltype_column}.csv",
                            Tissue=TISSUES, deg_method=config["Figures"]["primary_deg_method"],
                            celltype_column=config["DEG"]["celltype_column"]),
    output:
        values    = "Paper_Numbers/values/deg_summary.tsv",
        partition = "Paper_Numbers/figure_data/spy_spo_concordance_partition.csv",
    shell:
        "python3 -I Scripts/report_deg_summary.py --values-tsv {output.values} "
        "--partition-csv {output.partition} "
        "> logs/revision/deg_summary.md"

rule gsea_age_values:
    """GSEA numbers for the two age contrasts, keyed for the manuscript.

    The age pathway paragraph quoted a mid-run snapshot whose counts moved by
    up to 50% within ten minutes. These come from the finished tables instead.
    Streams every preranked GSEA table (~190 MB) -- run on the server.
    """
    input:
        expand("Results/{Tissue}/Pathways/pathways_{deg_method}_for_{celltype_column}_preranked_stat_go_all.csv",
               Tissue=TISSUES, deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"]),
    output:
        "Paper_Numbers/values/gsea_age.tsv"
    shell:
        "python3 -I Scripts/report_gsea_age_values.py --values-tsv {output} "
        "> logs/revision/gsea_age_values.txt"

rule fig4_breadth_values:
    """The Fig. 4A breadth correlation, for that figure's legend.

    The r used to be drawn inside panel A. It is quoted in the legend now, so
    it has to reach the manuscript through the value registry like every other
    number. The reporter calls the SAME pw_breadth_pairs() the panel is built
    from -- see Scripts/Functions/pathway_breadth.R -- so the legend cannot
    describe a different set of calls than the one drawn.

    Hallmark, not GO: this is the primary main-text collection, and panel A is
    built from it. The parameters are passed explicitly rather than left to the
    script's defaults so that analysis.config.yaml stays the single place the
    primary analysis is declared.
    """
    input:
        expand("Results/{Tissue}/Pathways/pathways_{deg_method}_for_{celltype_column}"
               "_preranked_{rank_method}_{gene_sets}_{direction}.csv",
               Tissue=TISSUES,
               deg_method=config["Figures"]["primary_deg_method"],
               celltype_column=config["DEG"]["celltype_column"],
               rank_method=config["Figures"]["primary_rank_method"],
               gene_sets=config["Figures"]["primary_gene_sets"],
               direction=config["Figures"]["primary_direction"]),
        functions = ["Scripts/Functions/pathway_breadth.R",
                     "Scripts/Functions/paper_values.R"]
    params:
        deg_method      = config["Figures"]["primary_deg_method"],
        celltype_column = config["DEG"]["celltype_column"],
        rank_method     = config["Figures"]["primary_rank_method"],
        gene_sets       = config["Figures"]["primary_gene_sets"],
        direction       = config["Figures"]["primary_direction"]
    output:
        "Paper_Numbers/values/fig4_breadth.tsv"
    conda:
        "../envs/plotting.yaml"
    shell:
        "Rscript --vanilla Scripts/report_fig4_breadth_values.R "
        "--values-tsv {output} "
        "--deg-method {params.deg_method} "
        "--celltype-column {params.celltype_column} "
        "--rank {params.rank_method} "
        "--sets {params.gene_sets} "
        "--direction {params.direction} "
        "> logs/revision/fig4_breadth_values.txt"

rule specificity_score_values:
    """Fig. 4G specificity scores, keyed for the manuscript.

    Reads the table rule plot_specificity_score_dotplot writes alongside the panel. The Results
    sentence about that panel is qualitative -- which cell types lean to
    cell-type identity, which tissues to tissue -- so it is guarded by claim()
    against these numbers rather than quoting them.
    """
    input:
        rules.plot_specificity_score_dotplot.output.table
    output:
        "Paper_Numbers/values/specificity_score.tsv"
    shell:
        "python3 -I Scripts/report_specificity_score_values.py --values-tsv {output} "
        "> logs/revision/specificity_score_values.txt"

rule ora_terms_values:
    """ORA terms and leading-edge genes (Figure 3), keyed for the manuscript.

    The two specificity paragraphs name GO terms and carrier genes. They were
    typed until the 2026-12-07 ORA re-run replaced half the terms without
    anything flagging it; they are generated from these values now.
    """
    input:
        "Analysis/ORA_cellCluster_Space.csv",
        "Analysis/ORA_cellCluster_up_Space.csv",
        "Analysis/ORA_cellCluster_down_Space.csv",
        "Analysis/ORA_tissue_Space.csv",
        "Analysis/ORA_tissue_up_Space.csv",
        "Analysis/ORA_tissue_down_Space.csv",
    output:
        "Paper_Numbers/values/ora_terms.tsv"
    shell:
        "python3 -I Scripts/report_ora_terms_values.py --values-tsv {output} "
        "> logs/revision/ora_terms_values.txt"

rule pathway_category_values:
    """Chromatin category breadth and direction, for the abstract's claim guard.

    The abstract states that chromatin regulators were "uniformly elevated".
    Breadth and direction come from the same leading-edge clustering the
    pathway figures are coloured by, so the sentence and the figure cannot
    disagree. The script stops rather than tagging a value if the clustering
    renames or splits the chromatin category.
    """
    input:
        pathways = expand(
            "Results/{Tissue}/Pathways/pathways_limma-voom_for_CellOntology_Name"
            "_preranked_stat_go_all.csv",
            Tissue=TISSUES),
        functions = ["Scripts/Functions/pathway_clusters.R",
                     "Scripts/Functions/paper_values.R"]
    output:
        "Paper_Numbers/values/pathway_categories.tsv"
    conda:
        "../envs/plotting.yaml"
    shell:
        "Rscript --vanilla Scripts/report_pathway_categories.R "
        "--values-tsv {output} > logs/revision/pathway_category_values.txt"

rule mirna_target_values:
    """Where the companion miRNA study's mRNA targets sit in our cell types.

    The Discussion paragraph comparing the two studies localises their target
    sets to annotated cell types -- something that study could not do, because
    it reused this dataset only as tissue-level pseudobulk. The target lists
    are read off its published figures and hard-coded in the script; everything
    else is computed from the DEG and specificity tables here.

    Reads only the FC/p-filtered tables and the three Analysis specificity
    tables, streamed -- small enough to run anywhere.

    Writes Data S11 in the same invocation rather than from rule
    generate_supplementary_tables, so the table a reader checks and the
    sentences the Discussion quotes come from one pass over one set of inputs.
    Split across two rules they could be built from different states of the
    DEG tables and disagree, which is the failure the value registry exists to
    prevent.
    """
    input:
        filtered = expand("Results/{Tissue}/DEGs/de_{deg_method}_for_{celltype_column}_FCandP_filtered.csv",
                          Tissue=TISSUES, deg_method=config["Figures"]["primary_deg_method"],
                          celltype_column=config["DEG"]["celltype_column"]),
        specific = ["Analysis/Celltype_Specific_Space.csv",
                    "Analysis/Cellcluster_Specific_Space.csv",
                    "Analysis/Tissue_Specific_Space.csv"],
        overlap  = "Analysis/Space_Overlap.csv",
    output:
        values = "Paper_Numbers/values/mirna_targets.tsv",
        s11    = "SupplementaryTables/DataS11_miRNATargetCellTypes.csv",
    params:
        deg_method = config["Figures"]["primary_deg_method"],
    shell:
        "python3 -I Scripts/report_mirna_target_celltypes.py "
        "--method {params.deg_method} --values-tsv {output.values} "
        "--data-s11 {output.s11} "
        "> logs/revision/mirna_target_celltypes.txt"

rule paper_values:
    """Every keyed value the manuscript reads."""
    input:
        "Paper_Numbers/values/stats.tsv",
        "Paper_Numbers/values/gene_frequency.tsv",
        "Paper_Numbers/values/aucc.tsv",
        "Paper_Numbers/values/interaction.tsv",
        "Paper_Numbers/values/deg_summary.tsv",
        "Paper_Numbers/values/gsea_age.tsv",
        "Paper_Numbers/values/fig4_breadth.tsv",
        "Paper_Numbers/values/specificity_score.tsv",
        "Paper_Numbers/values/ora_terms.tsv",
        "Paper_Numbers/values/pathway_categories.tsv",
        rules.heart_immune_composition.output.values,
        rules.mirna_target_values.output.values,

rule render_paper:
    """Render the manuscript to markdown with live numbers.

    paper.qmd calls n() for every quoted value; an unknown key stops the render
    rather than leaving a gap, so a number that disappears from the analysis
    cannot silently disappear from the paper. claim() guards sentences whose
    wording -- not just whose digits -- depends on the result.
    """
    input:
        qmd    = "PaperDraft/paper.qmd",
        setup  = "PaperDraft/_paper_setup.R",
        values = rules.paper_values.input,
    output:
        "PaperDraft/paper.md"
    conda:
        "../envs/render_paper.yml"
    params:
        renderer   = config.get("renderer", "knitr"),
        quarto_env = config.get("quarto_env", "quarto"),
        quarto_bin = config.get("quarto_bin", ""),
    shell:
        r'''
        set -euo pipefail

        if [ "{params.renderer}" = "knitr" ]; then
            Rscript --vanilla Scripts/render_paper_knitr.R \
                --qmd {input.qmd} --out {output}
            exit 0
        fi

        # Where is the conda installation? CONDA_EXE is set by conda itself and
        # inherited by the job; "conda info --base" is the fallback for the case
        # where only the executable is on PATH.
        CONDA_BASE=""
        if [ -n "${{CONDA_EXE:-}}" ]; then
            CONDA_BASE="$(dirname "$(dirname "$CONDA_EXE")")"
        elif command -v conda > /dev/null 2>&1; then
            CONDA_BASE="$(conda info --base)"
        fi

        QUARTO="{params.quarto_bin}"
        if [ -z "$QUARTO" ]; then
            if command -v quarto > /dev/null 2>&1; then
                QUARTO=quarto
            elif [ -n "$CONDA_BASE" ] \
                 && [ -x "$CONDA_BASE/envs/{params.quarto_env}/bin/quarto" ]; then
                export PATH="$PATH:$CONDA_BASE/envs/{params.quarto_env}/bin"
                QUARTO="$CONDA_BASE/envs/{params.quarto_env}/bin/quarto"
            else
                echo "render_paper: no quarto binary found." >&2
                echo "  Looked on PATH and in the conda env '{params.quarto_env}'" >&2
                echo "  under '${{CONDA_BASE:-<conda base unknown>}}'." >&2
                echo "  Point the rule at it with:" >&2
                echo "    snakemake ... --config renderer=quarto quarto_bin=/full/path/to/quarto" >&2
                exit 1
            fi
        fi
        "$QUARTO" --version >&2
        "$QUARTO" render {input.qmd} --to gfm
        '''

rule paper_all:
    input:
        "PaperDraft/paper.md"
