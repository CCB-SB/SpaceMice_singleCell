#!/usr/bin/env bash

set -euo pipefail
cd "$(dirname "$0")/.."
SM="snakemake --profile profile --use-conda"
mkdir -p logs/revision

step0_preflight() {
  $SM --dry-run --quiet --rerun-triggers mtime input code params \
      2>&1 | tee logs/revision/00_dryrun.log
}

step1_pathway_panels() {
  $SM --rerun-triggers mtime input code params \
      "Plots_For_Paper/AgeResponse/Pathway_AG_colored_limma-voom_CellOntology_Name_stat_go_all.pdf" \
      "Plots_For_Paper/Supplementary/Stability/PseudobulkValidation.pdf" \
      2>&1 | tee logs/revision/01_pathway_panels.log

  $SM --dry-run \
      "Plots_For_Paper/SpaceResponse/Pathway_SP_colored_limma-voom_CellOntology_Name_stat_go_all.pdf" \
      2>&1 | tee -a logs/revision/01_pathway_panels.log
}

step2_per_mouse_stat() {
  python3 -I Scripts/report_per_mouse_consistency.py \
      2>&1 | tee logs/revision/02_per_mouse_consistency.log
}

step3_report_numbers() {
  python3 -I Scripts/report_deg_summary.py         > logs/revision/03a_deg_summary.md
  python3 -I Scripts/report_specificity_numbers.py > logs/revision/03b_specificity.txt
  python3 -I Scripts/build_tissue_table.py         > logs/revision/03c_tissue_table.md
  python3 -I Scripts/report_degs_vs_cells.py       > logs/revision/03d_degs_vs_cells.txt

  Rscript --vanilla Scripts/report_pathway_categories.R \
      > logs/revision/03e_pathway_categories.txt
}

step4_pvca() {
  $SM --rerun-triggers mtime input code params \
      Results/QPCA_Celltype_Tissue.csv \
      2>&1 | tee logs/revision/04_pvca.log
  $SM "Plots_For_Paper/Overview/PVCA.pdf" 2>&1 | tee -a logs/revision/04_pvca.log || \
      echo "NOTE: check the actual Figure 1F output name in rules/plotting.Snakefile"
  Rscript --vanilla Scripts/generate_results_stats.R \
      2>&1 | tee logs/revision/04_results_stats.log
}

step5_ora_donor_level() {
  $SM --rerun-triggers mtime input code params \
      "Plots_For_Paper/ORA_Space" "Plots_For_Paper/ORA_Age" \
      "Plots_For_Paper/Supplementary/ECMHeatmap/ECM_Heatmap_SPY.pdf" \
      "Plots_For_Paper/Supplementary/TissueSimilarity/Similarity_AGS.pdf" \
      2>&1 | tee logs/revision/05_ora.log
  echo
  echo "Now LOOK AT: S7/ECM_Heatmap_*.pdf and S15/*.pdf -- both change content."
}

step5b_figure2_panels() {
  test -f Results/SCAT/CellChat/cellchat_objects.rds \
    && echo "CellChat cache present - rule will redraw, not re-infer." \
    || echo "WARNING: no CellChat cache; plot_figure2g_supp3 will re-run the inference."

  $SM --rerun-triggers mtime input code params \
      "Plots_For_Paper/CellChat/CellChat_SCAT_COLLAGEN_HC.svg" \
      "Plots_For_Paper/CellChat/CellChat_SCAT_COLLAGEN_LAR.svg" \
      "Plots_For_Paper/SpaceResponse/Pathway_SP_colored_limma-voom_CellOntology_Name_stat_go_all.pdf" \
      "Plots_For_Paper/SpaceResponse/Heatmap_Pathways_POOLED_limma-voom_CellOntology_Name_stat_go_all.pdf" \
      2>&1 | tee logs/revision/05b_figure2_panels.log

  $SM --rerun-triggers mtime input code params \
      "Plots_For_Paper/Assembled/SpaceResponse_Recurrent.pdf" \
      2>&1 | tee -a logs/revision/05b_figure2_panels.log

  echo
  echo "CHECK: 2D sharp (not rasterised), 2E legend fully visible, 2E and 2F"
  echo "category names identical, 2G two circle plots (HC left, LAR right)."
  echo "assemble_figures.R reports rasterised panels at the end - that list"
  echo "should no longer contain PerMouseConsistency."
}

step6_figure3() {
  $SM --rerun-triggers mtime input code params \
      "Plots_For_Paper/SpaceSpecificity/Upset_Gene_Groups.pdf" \
      "Plots_For_Paper/SpaceSpecificity/Number_Specific_Tissue_DEGs.pdf" \
      "Plots_For_Paper/SpaceSpecificity/Number_Specific_CellGroup_DEGs.pdf" \
      "Plots_For_Paper/SpaceSpecificity/Pathways_CellCluster.pdf" \
      "Plots_For_Paper/SpaceSpecificity/ORA_CellCluster_ByTissue.pdf" \
      "Plots_For_Paper/SpaceSpecificity/Overview_Specific_RNA.pdf" \
      2>&1 | tee logs/revision/06_figure3.log
}

step7_rebuild_all() {
  read -r -p "Delete Plots_For_Paper/ and rebuild everything? [y/N] " ans
  [[ "$ans" == "y" ]] || { echo "aborted"; return 1; }
  local old="Plots_For_Paper__superseded_$(date +%Y%m%d_%H%M)"
  mv Plots_For_Paper "$old"

  mkdir -p Plots_For_Paper
  cp -p "$old"/earth.svg "$old"/iss.svg Plots_For_Paper/ 2>/dev/null \
    || echo "WARNING: could not restore earth.svg / iss.svg from $old"
  ls Plots_For_Paper/earth.svg Plots_For_Paper/iss.svg
  $SM --rerun-triggers mtime input code params \
      2>&1 | tee logs/revision/07_rebuild_all.log
}

usage() {
  cat <<'EOF'
Usage: bash Scripts/run_revision_rebuild.sh <step>

  0  preflight          dry run; what is out of date and why
  1  pathway_panels     rebuild Fig. 4E and S4 after the category fix   [M6]
  2  per_mouse_stat     re-derive the 76.4% separation statistic        [M1]
  3  report_numbers     regenerate every number in paper_revised.md
  4  pvca               re-run the stale PVCA and the results stats     [M1]
  5  ora_donor_level    rebuild rules moved off the cell-level test    [M1/M6]
  5b figure2_panels     rebuild Fig. 2 after the four panel fixes
  6  figure3            rebuild the Figure 3 panels                     [M1]
  7  rebuild_all        delete Plots_For_Paper/ and rebuild -- do last

Run them in order, reading the output of each before starting the next.
EOF
}

case "${1:-}" in
  0|preflight)        step0_preflight ;;
  1|pathway_panels)   step1_pathway_panels ;;
  2|per_mouse_stat)   step2_per_mouse_stat ;;
  3|report_numbers)   step3_report_numbers ;;
  4|pvca)             step4_pvca ;;
  5|ora_donor_level)  step5_ora_donor_level ;;
  5b|figure2_panels)  step5b_figure2_panels ;;
  6|figure3)          step6_figure3 ;;
  7|rebuild_all)      step7_rebuild_all ;;
  *)                  usage; exit 1 ;;
esac
