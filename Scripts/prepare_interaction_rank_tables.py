#!/usr/bin/env python3
"""Reshape the group x age interaction fit into per-tissue ranking tables.

WHY THIS EXISTS
---------------
The age-specificity claim cannot rest on comparing which genes clear a
threshold in AGE (HC 4 vs 9) and which clear it in AGS (LAR 4 vs 9). That is a
significance intersection, and in this dataset it is worse than underpowered:
of 127 such discordant calls, 89 are in cell types where the AGE contrast was
never fitted at all and a further 24 are genes absent from the AGE fit, leaving
14 that were genuinely tested and not significant. The empty operand is not a
result.

The formal test is the interaction coefficient from ~ condition * age, fitted
on the same donor-level pseudobulk by getInteractionDEGs_muskat(). Ranking the
full gene list by its moderated t and running preranked GSEA tests the quantity
of interest once, with no threshold anywhere -- the age-side analogue of the
ranking reviewer R asked for on the space side.

This step only reshapes. It fits nothing and filters nothing.

WHAT IT WRITES
--------------
One table per tissue at the path the GSEA step already expects:

    Results/{Tissue}/DEGs/de_interaction_for_{celltype_column}.csv

`interaction` sits in the deg_method slot. It is a different MODEL, not a
different DE test, but nothing downstream of the ranking cares which -- so the
existing pathway_analysis_python rule runs over it unchanged, and its output
lands beside the other rankings as

    .../pathways_interaction_for_{celltype_column}_preranked_stat_go_all.csv

SIGN CONVENTION
---------------
The interaction contrast is built as condition{LAR}:age{9} with HC and 4 months
as the reference levels, so the raw coefficient is (9-4 in LAR) - (9-4 in HC).
The AGE and AGS contrasts run 4 vs 9 (contrast[v1] = +1, contrast[v2] = -1), so
a positive log fold-change there means HIGHER AT 4 MONTHS. The two conventions
are opposite.

Both the coefficient and the moderated t are therefore NEGATED here, putting
them on the panel's convention: a positive value means the 4-versus-9
difference is more positive under spaceflight than on the ground. The same
negation is applied in Plotting/plot_deg_counts_per_tissue_age.R, so the facet and the GSEA agree on
what "up" means. Negation does not touch |logFC|, |t| or the p-values.

POWER
-----
An interaction is a difference of differences estimated from 2+2+2+2 animals.
It costs power rather than buying it, and it is only estimable where all four
condition x age cells carry >=2 animals IN THAT CELL TYPE -- a stricter
requirement than either stratified contrast, which needs two cells. Coverage is
therefore partial by construction, and a tissue absent from the interaction fit
gets a header-only table here rather than being silently skipped, so the gap is
visible in the file listing and in the GSEA logs. Anything built on this output
is exploratory.
"""

import sys

import pandas as pd

SRC_LOGFC = "logFC__interaction"
SRC_STAT = "t__interaction"
SRC_P = "p_val__interaction"
SRC_PADJ = "p_adj.loc__interaction"

CONTRAST_LABEL = "interaction"

OUT_COLUMNS = ["gene", "contrast", "subset_group", "celltype",
               "avg_log2FC", "p_val_adj", "p_val", "stat"]

def tissue_of(path):
    """Results/<Tissue>/DEGs/de_interaction_for_<col>.csv -> <Tissue>."""
    parts = str(path).split("/")
    try:
        return parts[parts.index("Results") + 1]
    except (ValueError, IndexError):
        raise ValueError(f"Cannot read a tissue name out of output path: {path}")

def main():
    src = str(snakemake.input[0])
    outputs = [str(p) for p in snakemake.output]

    interaction = pd.read_csv(src, low_memory=False)
    print(f"[INFO] {src}: {len(interaction)} rows")

    if interaction.empty:
        sys.exit(f"[FATAL] {src} is empty; refusing to write ranking tables "
                 f"that would make every tissue look untested.")

    missing = {SRC_LOGFC, SRC_STAT, SRC_P, SRC_PADJ, "gene", "celltype",
               "Tissue"} - set(interaction.columns)
    if missing:
        sys.exit(f"[FATAL] {src} is missing expected columns: {sorted(missing)}. "
                 f"Re-run rule get_interaction_model_age.")

    interaction["avg_log2FC"] = -interaction[SRC_LOGFC]
    interaction["stat"] = -interaction[SRC_STAT]
    interaction["p_val"] = interaction[SRC_P]
    interaction["p_val_adj"] = interaction[SRC_PADJ]
    interaction["contrast"] = CONTRAST_LABEL
    interaction["subset_group"] = ""

    rankable = interaction.dropna(subset=["stat", "avg_log2FC"])
    dropped = len(interaction) - len(rankable)
    if dropped:
        print(f"[WARN] dropped {dropped} rows with no moderated statistic "
              f"or no coefficient")

    fitted = set(rankable["Tissue"].unique())
    written_rows = 0
    empty_tissues = []

    for out_path in outputs:
        tissue = tissue_of(out_path)
        sub = rankable[rankable["Tissue"] == tissue]
        sub[OUT_COLUMNS].to_csv(out_path, index=False)
        written_rows += len(sub)
        if sub.empty:
            empty_tissues.append(tissue)
        else:
            print(f"[INFO] {tissue:<24} {len(sub):>7} rows, "
                  f"{sub['celltype'].nunique()} cell types -> {out_path}")

    if empty_tissues:
        print(f"[WARN] interaction not estimable in {len(empty_tissues)} "
              f"tissue(s), header-only tables written: "
              f"{', '.join(sorted(empty_tissues))}")

    unknown = fitted - {tissue_of(p) for p in outputs}
    if unknown:
        sys.exit(f"[FATAL] {src} carries tissues with no output declared in the "
                 f"rule: {sorted(unknown)}")

    print(f"[INFO] wrote {written_rows} ranked rows across "
          f"{len(outputs) - len(empty_tissues)}/{len(outputs)} tissues")

main()
