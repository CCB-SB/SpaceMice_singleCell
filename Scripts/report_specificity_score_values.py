#!/usr/bin/env python3
"""Keyed specificity-score numbers (Fig. 4G) for the manuscript.

The Results describe this panel in words: higher within-cell-type similarity in
immune cells, endothelial cells and mesenchymal stem cells, and higher
within-tissue similarity in diaphragm and SCAT. A sentence of that kind has to
be checkable against the numbers rather than against a picture, which is why
Plotting/plot_specificity_score_dotplot.R now writes the scores it draws from.

THE SCORE (defined in plot_specificity_score_dotplot.R, described in the Methods)

For each cluster (cell type x tissue), the mean cosine similarity of its
expression-change vector to clusters of the SAME cell type in OTHER tissues
(cell_sim) and to clusters of OTHER cell types in the SAME tissue
(tissue_sim). The score is +cell_sim when cell_sim wins and -tissue_sim when
tissue_sim does, so its SIGN says which grouping the cluster follows and its
magnitude is a similarity, not an effect size.

The panel and this table are built on the AGS contrast with the primary DEG
method (limma-voom), not the Wilcoxon tables.

Reads one small CSV. Safe over the mount.

Usage, from the pipeline root:
    python3 -I Scripts/report_specificity_score_values.py
    python3 -I Scripts/report_specificity_score_values.py \\
        --values-tsv Paper_Numbers/values/specificity_score.tsv
"""

import csv
import glob
import os
import statistics
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "Functions"))
from paper_values import PaperValues  # noqa: E402

PATTERN = "Analysis/specificity_score_*.csv"
N_TOP = 6

def mean_by(rows, key_col, value_col):
    groups = {}
    for row in rows:
        key = row[key_col]
        try:
            value = float(row[value_col])
        except (TypeError, ValueError):
            continue
        if key:
            groups.setdefault(key, []).append(value)
    return {k: statistics.fmean(v) for k, v in groups.items() if v}

def main():
    out = None
    if "--values-tsv" in sys.argv:
        out = sys.argv[sys.argv.index("--values-tsv") + 1]

    files = sorted(glob.glob(PATTERN))
    if not files:
        sys.exit(f"no score table matched {PATTERN!r}. It is written by "
                 "rule plot_specificity_score_dotplot -- run that first.")
    src = files[0]
    with open(src, newline="") as handle:
        rows = [r for r in csv.DictReader(handle)
                if r.get("specificity_score") not in ("", "NA", None)]
    if not rows:
        sys.exit(f"{src} holds no scored clusters")

    pv = PaperValues()
    scores = [float(r["specificity_score"]) for r in rows]
    pv.add("specscore_clusters_n", len(rows), src, "clusters with a specificity score")
    pv.add("specscore_celltype_leaning_n", sum(1 for s in scores if s > 0), src,
           "clusters more similar to the same cell type elsewhere")
    pv.add("specscore_tissue_leaning_n", sum(1 for s in scores if s < 0), src,
           "clusters more similar to other cell types in the same tissue")

    def num(row, col):
        try:
            return float(row[col])
        except (TypeError, ValueError, KeyError):
            return 0.0

    empty = [r for r in rows if num(r, "cell_sim") == 0 and num(r, "tissue_sim") == 0]
    pv.add("specscore_empty_n", len(empty), src,
           "clusters whose within-cell-type AND within-tissue similarity are both zero")
    pv.add("specscore_scored_n", len(rows) - len(empty), src,
           "clusters with a non-zero similarity to at least one comparison group")

    leaning_tissues = sorted({r["tissue"] for r in rows if num(r, "specificity_score") < 0})
    pv.add("specscore_tissue_leaning_tissues", leaning_tissues, src,
           "tissues containing a cluster that leans to tissue identity")

    groups = {}
    for row in rows:
        groups.setdefault(row["overview1"], []).append(num(row, "specificity_score"))
    with_pos = sorted(((g, sum(1 for v in vals if v > 0), len(vals))
                       for g, vals in groups.items() if any(v > 0 for v in vals)),
                      key=lambda t: (-t[1], t[0]))
    pv.add("specscore_group_names", [g for g, _p, _n in with_pos], src,
           "cell-type groups with at least one cell-type-leaning cluster, descending")
    pv.add("specscore_group_positive", [p for _g, p, _n in with_pos], src,
           "how many of each group's clusters lean to cell-type identity")
    pv.add("specscore_group_total", [n for _g, _p, n in with_pos], src,
           "how many clusters each of those groups has")
    zero_groups = sorted(g for g, vals in groups.items() if all(v == 0 for v in vals))
    pv.add("specscore_zero_groups", zero_groups, src,
           "cell-type groups whose clusters all score zero")

    by_group = mean_by(rows, "overview1", "specificity_score")
    ranked = sorted(by_group.items(), key=lambda kv: kv[1], reverse=True)
    top = ranked[:N_TOP]
    pv.add("specscore_top_groups", [g for g, _m in top], src,
           "cell-type groups with the highest mean specificity score, descending")
    pv.add("specscore_top_group_means", [round(m, 4) for _g, m in top], src,
           "their mean specificity scores")
    pv.add("specscore_groups_positive_n", sum(1 for _g, m in ranked if m > 0), src,
           "cell-type groups whose mean score leans to cell-type identity")

    by_tissue = mean_by(rows, "tissue", "tissue_sim")
    ranked_t = sorted(by_tissue.items(), key=lambda kv: kv[1], reverse=True)
    pv.add("specscore_tissue_top_names", [t for t, _m in ranked_t[:N_TOP]], src,
           "tissues with the highest mean within-tissue similarity, descending")
    pv.add("specscore_tissue_top_means", [round(m, 4) for _t, m in ranked_t[:N_TOP]], src,
           "their mean within-tissue similarity")

    print(f"read {src}: {len(rows)} scored clusters "
          f"({sum(1 for s in scores if s > 0)} cell-type leaning, "
          f"{sum(1 for s in scores if s < 0)} tissue leaning)")
    print("\ncell-type groups by mean specificity score:")
    for group, mean in ranked:
        print(f"  {mean:+.3f}  {group}")
    print("\ntissues by mean within-tissue similarity:")
    for tissue, mean in ranked_t[:10]:
        print(f"  {mean:+.3f}  {tissue}")

    if out:
        os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
        pv.write(out)
        print(f"\nwrote {out}")
    return 0

if __name__ == "__main__":
    sys.exit(main())
