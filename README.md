# Space Mice — single-cell analysis pipeline

Snakemake workflow for the single-cell RNA-seq analysis of the Space Mice
mission: 23 tissues, two mission arms (`HC`, `LAR`) and two age groups,
processed from annotated Seurat objects through differential expression,
pathway enrichment, cell–cell communication and the manuscript figures.

Everything from the annotated objects onward is in this repository. The
workflow is deterministic: one command rebuilds every figure, table and number
in the manuscript, and the manuscript itself.

---

## 1. Requirements

**Software.** Conda (or Mamba) and Snakemake ≥ 7. Snakemake is *not* one of the
environments in `envs/` — it drives them, so install it separately. Version 7
is the floor because the `Snakefile` uses `default_target:`.

```bash
mamba create -n snakemake -c conda-forge -c bioconda snakemake
conda activate snakemake
```

Every rule declares its own conda environment (`envs/*.yml`). Snakemake builds
them on first run with `--use-conda`; nothing else needs installing by hand.
The first run therefore spends a long time solving environments — budget for
it, and see `envs/README.md` for what each environment covers.

**Data.** The per-tissue Seurat objects are *not* in this repository. The
workflow reads, for each tissue:

```
<data_root>/<Tissue>/AnnotatedObject_cleaned_wAgeGroup.rds
<data_root>/<Tissue>_sample_information.csv
```

`<data_root>` is set by `Paths.data_root` in `general.config.yaml`, which takes
a list of candidates and uses the first that exists — so the same config works
on a server and over a mount. Override it without editing the file:

```bash
snakemake --use-conda --config data_root=/path/to/objects -c8
```

Velocity rules additionally need velocyto `.loom` files (`Paths.loom_dir`).
They are opt-in and are not part of the default target.

---

## 2. Running

Always pass `--use-conda`. Check the plan before committing to a long run:

```bash
snakemake -n                      # dry run: what would be built, and why
snakemake --use-conda -c8         # build everything (rule all)
```

### Targets

| Target | Builds |
|---|---|
| *(default)* `all` | analysis + figures + assembled figures + manuscript + submission folder + provenance |
| `analysis_all` | DEG tables, pathway results, PVCA, CellChat, cell-type composition, supplementary data tables |
| `plotting_all` | every individual figure panel |
| `assemble_figures` | the multi-panel paper figures in `Plots_For_Paper/Assembled/` |
| `paper_all` | `PaperDraft/paper.md`, the manuscript with live numbers substituted |
| `submission_folder` | `Submission/`, figures and tables renamed to their manuscript numbers |
| `server_all` | the per-tissue bundle for the data browser (not part of `all`) |
| `velocity_all` | RNA velocity for Marrow (not part of `all`; needs `.loom` files) |

`all` is a long run on a full dataset. The stages are independent enough to
build separately — `analysis_all` first, then `plotting_all` — if you want to
inspect intermediate results.

### Build Data S3 once first

**`all` cannot finish on a fresh clone until you have built Data S3.** Run this
once, before or alongside everything else:

```bash
snakemake --use-conda -c8 SupplementaryTables/DataS3_MarkerGenes.csv.gz
```

Data S3 is the marker-gene table. `generate_marker_table` reads all 23
annotated Seurat objects and runs marker detection across them, which takes far
longer than the rest of the workflow combined — so it is deliberately left out
of `all` and built on demand. Every other supplementary table is produced by
`all` itself.

Skip it and the run completes every rule except the last one,
`submission_folder`, which fails like this:

```
Error in rule submission_folder:
    log: logs/collect_submission.log (check log file(s) for error message)
```

with the reason inside that log:

```
MISSING (required):
  DataS3  <- MISSING
```

That is the expected failure, not a broken checkout. `collect_submission.py`
requires the full Data S1–S13 series, copies everything it does find, and exits
non-zero naming what is absent. Once Data S3 exists, re-running `snakemake
--use-conda -c8` writes `Submission/` and the workflow is complete.

---

## 3. Where the results are

| Path | Contents |
|---|---|
| `Results/<Tissue>/DEGs/` | DE tables per tissue: `de_<method>_for_<celltype_column>.csv`, the `_FCandP_filtered.csv` version, descriptive `pseudobulk_logfc_*`, and per-animal `per_mouse_pseudobulk_*` |
| `Results/<Tissue>/Pathways/` | GSEA results, one file per DE method × ranking × gene set × direction |
| `Results/<Tissue>/figures/` | per-tissue diagnostic figures, CellChat comparisons, PVCA |
| `Results/QPCA_Celltype_Tissue.csv` | cell-type-level PVCA aggregated across tissues |
| `Analysis/` | cross-tissue summary tables: specificity sets, cell counts per sample and cell type, concordance statistics |
| `Plots_For_Paper/<Figure*>/` | individual panels, as PDF + PNG + SVG + RDS |
| `Plots_For_Paper/Assembled/` | **the final multi-panel figures** |
| `SupplementaryTables/` | Supplementary Data S1–S13 (`.csv` / `.csv.gz`) |
| `Paper_Numbers/values/` | the keyed numbers the manuscript text substitutes |
| `PaperDraft/paper.md` | **the rendered manuscript**, numbers filled in |
| `Submission/` | everything above, renamed to its manuscript number — figures, tables, manuscript, `MANIFEST.md` |
| `provenance/` | `software_versions.tsv` / `.md` and conda lockfiles: what actually ran |
| `logs/` | per-rule logs |

If you only want the deliverables, look in `Submission/`. The pipeline's own
output folders are named historically and no longer match the manuscript's
figure numbers; `submission_folder` exists precisely to resolve that, and it
exits non-zero if anything is missing.

**`PaperDraft/paper.qmd` is the manuscript source, not the output.** It holds
`r n("...")` calls where numbers belong; the rendered `paper.md` is the file to
read or hand to anyone. Numbers are never typed into the text by hand — see
`PaperDraft/README_generated_paper.md`.

---

## 4. Configuration

| File | Controls |
|---|---|
| `general.config.yaml` | machine-specific paths (`data_root`, `loom_dir`, `server_dir`) |
| `analysis.config.yaml` | everything scientific: comparisons, DE methods, GSEA parameters, which panel variant the figures use |
| `annotation.config.yaml`, `preprocessing.config.yaml` | the upstream stages (their rules are currently not included in the `Snakefile`) |
| `profile/config.yaml` | Snakemake execution defaults |

### The five comparisons

Defined under `Comparisons:` in `analysis.config.yaml`, and relabelled to the
manuscript's names in the DEG/server step:

| Config | Contrast | Label |
|---|---|---|
| `comp1` | HC vs LAR, pooled over age, age blocked in the design | `SP_All` |
| `comp2` | HC vs LAR within the younger animals | `SPY` |
| `comp3` | HC vs LAR within the older animals | `SPO` |
| `comp4` | young vs old within HC | `AGE` |
| `comp5` | young vs old within LAR | `AGS` |

### Sign convention — read this before interpreting any fold change

**Positive `avg_log2FC` means higher in spaceflight (`LAR`).** This holds for
both DE methods and for every space contrast.

The `contrast` column reads `HCvsLAR`, which names the arms in the opposite
order to the subtraction actually performed. `analysis_performDEGAnalysis.R`
passes the two groups to the DE functions swapped (`..., group2, group1, ...`),
so the fitted contrast is `LAR − HC`, while the label on the output rows is
built from the unswapped config order. Treat `HCvsLAR` as the *name* of the
spaceflight-vs-ground comparison, not as a statement of which term is
subtracted.

The same applies to the age contrasts (`AGE`, `AGS`): positive means higher in
the older animals.

Only `comp1` blocks on age; the others either subset by it or contrast on it,
where blocking would be meaningless. Cell types in which age is confounded with
the contrast fall back to the unblocked design automatically, and each one is
reported in the rule's log.

**Age coding differs between the data and the manuscript.** The metadata codes
the groups as 4 and 9; the manuscript and the data browser call them 3 and 8
months. The remap happens in the server export step. Expect `4`/`9` in
`Results/`, `3`/`8` in anything manuscript-facing.

### Primary vs secondary analysis

Two DE methods run over everything: `limma-voom` (donor-level pseudobulk) and
`wilcox` (cell-level). **Pseudobulk is the primary analysis** — the mouse is
the biological replicate — and the Wilcoxon results are kept as a secondary
comparison. Which one the assembled figures use is `Figures.primary_deg_method`
in `analysis.config.yaml`; set it to `wilcox` to rebuild the figures from the
cell-level test instead. Both variants are always produced.

Pathway panels likewise select a ranking (`Figures.primary_rank_method`, the
moderated *t* from the pseudobulk fit) and a gene-set collection. The
alternatives are built too and land in `pathway_alternatives/`.

---

## 5. Repository layout

```
Snakefile              entry point; target rules, tissue list, wildcard constraints
rules/                 the workflow, split by stage (analysis, plotting, paper,
                       server, provenance, and the inactive preprocessing/annotation)
Scripts/               analysis scripts a rule invokes, plus report_*/check_*
                       helpers that compute individual manuscript numbers
Scripts/Functions/     shared code: DE functions, path resolution, plotting theme,
                       symbol mapping, pathway clustering
Plotting/              one script per figure panel
envs/                  conda environment per rule
data/                  small reference tables (cell-type info, colours, tissues)
PaperDraft/            paper.qmd (source), _paper_setup.R
*.gmt                  MSigDB gene set collections
Plots_For_Paper/*.svg  hand-made figure assets (see below)
```

Four SVGs and one XLSX live inside `Plots_For_Paper/`, which is otherwise
generated output. They are **inputs**: hand-made assets that no rule can
rebuild, needed by Figure 1C, Figures S5 and S7, and Supplementary Data S2.
`.gitignore` un-ignores them explicitly. Do not delete them when clearing
output.

---

## 6. Checking a fresh clone

Before a long run:

```bash
snakemake -n                                     # fails loudly if a script or env is missing
find Scripts Plotting -name '*.R' \
  -exec Rscript -e 'invisible(parse(commandArgs(TRUE)[1]))' {} \;   # R files parse
snakemake --use-conda --conda-create-envs-only -c1                  # environments resolve
```

The dry run is the one that matters: it walks the whole DAG and reports any
missing input before any computation starts.

It does not catch everything, though. `submission_folder` reads
`SupplementaryTables/` at runtime instead of declaring those files as inputs,
so a missing supplementary table is invisible to `-n` and only surfaces when
that rule runs, at the very end. Data S3 is the case that matters — see
"Build Data S3 once first" above. To check the tables without running anything:

```bash
python3 -I Scripts/collect_submission.py --check
```

which reports what is present and missing and copies nothing.

`provenance/software_versions.tsv` is written as part of `all` and records the
exact package versions each environment resolved to, so the Methods section can
be checked against what actually ran rather than against the `.yml` files.

---

## 7. Notes

- **Comments have been stripped from this copy.** The sources here are
  functionally identical to the originals but carry no explanatory comments.
  Where a non-obvious choice is documented, that documentation lives in the
  development repository's history, not here. `EXPORT_README.md` records which
  commit this copy was made from.
- **Cells from one animal are not independent observations.** The pseudobulk
  path aggregates per animal before testing, which is why it is primary. Any
  re-analysis at cell level inherits that caveat.
- **Re-running is safe.** Snakemake rebuilds only what is out of date. The DE
  function file is declared as a rule *input*, so editing it correctly
  invalidates the tables that depend on it.
