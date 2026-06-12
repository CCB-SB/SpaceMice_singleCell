# Conda Environments

All files use the minimal-specification style: only direct dependencies are listed, no transitive
dependencies pinned. This prevents solver conflicts. Pin only `r-base` major.minor to ensure
consistent Bioconductor compatibility. Over-specified archives are in `_archive/`.

## Active environments

| File | Conda name | R | Used by rules |
|---|---|---|---|
| `environment_single_cell_analysis.yml` | `single-cell-analysis` | 4.3 | `evaluateCellTypeComposition`, `getQPCA`, `pathway_tissue_overview`, plotting |
| `environment_single_cell_preprocessing_withSXaDF.yml` | `scPipeline_preprocessing_withSXaDF` | 4.3 | preprocessing (with SoupX + DoubletFinder); also used manually for interactive work |
| `environment_single_cell_preprocessing_woSXaDF.yml` | `single-cell-preprocessing` | 4.3 | preprocessing (without SoupX/DoubletFinder) |
| `single_cell_R_diffexp.yml` | `single-cell-diffexp` | 4.3 | `performDEGAnalysis` (wilcox, limma-voom, MAST) |
| `cellchat.yml` | `CellChat` | 4.3 | `install_CellChat`, `CellChat_prediction`, `CellChat_comparative_analysis` |
| `environment_ewce.yml` | `ewce` | 4.3 | `perform_EWCE_Analysis` |
| `environment_single_cell_automatic_annotation.yml` | `single-cell-automatic-annotation` | 4.3 | annotation rules |
| `plotting.yaml` | `plotting` | 4.3 | plotting rules (pure R, no Seurat needed for most) |
| `velocity_export.yml` | `velocity-export` | 4.3 | `export_to_h5ad` (Seurat RDS → h5ad via reticulate) |
| `scvelo.yml` | `scvelo` | — (Python) | `rna_velocity` |
| `monocle3.yml` | `monocle3` | 4.3 | `monocle_trajectory_analysis` (currently commented out) |
| `seurat.yml` | `seurat` | 4.3 | `Trajectory analysis` (currently commented out) |
| `pathway_analysis.yml` | `pathway_analysis` | — (Python) | legacy GeneTrail pathway rule (moved to `_archive/`) |

## Successfully built Snakemake environments (hashes)

These live in `.snakemake/conda/` and were confirmed working:

| Hash prefix | Name | R | Seurat | Notes |
|---|---|---|---|---|
| `fa6bb36f` | `single-cell-analysis` | 4.3.3 | 5.3.0 | ✓ confirmed working |
| `7db6eef4` | `ewce` | 4.2.3 | 5.1.0 | ✓ confirmed working |
| `6844c33f` | `velocity-export` | 4.3.3 | 5.3.0 | ✓ confirmed working |
| `37b31669` | (diffexp old) | 4.1.3 | 4.0.3 | built from over-specified yml; superseded |
| `5c66fd77` | `seurat` | 4.0.5 | 4.1.1 | built from full pin; superseded |

To export a built environment for reference:
```bash
conda env export --prefix .snakemake/conda/<hash>_ > envs/_archive/<name>_full_export.yml
```

## Note on the preprocessing / interactive environment

`scPipeline_preprocessing_withSXaDF` (from `environment_single_cell_preprocessing_withSXaDF.yml`)
is also used for interactive R sessions (plotting scripts not yet in the pipeline).
If Snakemake has built it, activate with:
```bash
conda activate .snakemake/conda/<hash>_
```
or create a standalone env:
```bash
mamba env create -f envs/environment_single_cell_preprocessing_withSXaDF.yml
```
