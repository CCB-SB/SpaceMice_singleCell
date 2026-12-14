#!/usr/bin/env python3
"""Are DEG counts explained by how many cells a tissue yielded?

Reviewer R noted that cell-number imbalance can inflate DEG counts and asked
for sensitivity checks. The Methods already report r = 0.744 between DEG count
and cells profiled for the cell-level Wilcoxon test. This computes the same
relationship for the pooled pseudobulk analysis, and reports each tissue's
residual, so a tissue can be seen to sit above or below what its cell yield
predicts rather than merely high in a ranking.

Reported per tissue:
  cells        total cells profiled
  celltypes    cell types with a fitted model in the pooled contrast
  DEGs         gene x cell type calls, pooled contrast
  per_ct       DEGs divided by cell types, which removes the most obvious
               confound: a tissue with more cell types has more chances
  resid        log10 DEGs minus the value predicted from log10 cells by an
               ordinary least-squares fit over all tissues

Usage, from the pipeline root:
    python3 -I Scripts/report_degs_vs_cells.py
"""

import collections
import csv
import glob
import math
import os
import sys

ADIPOSE = {"SCAT", "GAT", "BAT", "MAT"}

def main():
    counts_file = "Analysis/cell_counts_per_celltype.csv"
    if not os.path.exists(counts_file):
        sys.exit(f"Missing {counts_file}")

    cells = collections.Counter()
    with open(counts_file, newline="") as fh:
        for r in csv.DictReader(fh):
            try:
                cells[r["tissue"]] += int(float(r["Freq"]))
            except (ValueError, KeyError):
                continue

    degs = collections.Counter()
    celltypes = collections.defaultdict(set)
    for path in sorted(glob.glob(
            "Results/*/DEGs/de_limma-voom_for_CellOntology_Name_FCandP_filtered.csv")):
        tissue = path.split(os.sep)[1]
        celltypes.setdefault(tissue, set())
        degs.setdefault(tissue, 0)
        with open(path, newline="") as fh:
            for r in csv.DictReader(fh):
                if r.get("contrast") != "HCvsLAR":
                    continue
                if (r.get("subset_group") or "").strip():
                    continue
                degs[tissue] += 1
                celltypes[tissue].add(r["celltype"])

    rows = [t for t in degs if cells.get(t, 0) > 0 and degs[t] > 0]
    if len(rows) < 3:
        sys.exit("Too few tissues with both cells and DEGs.")

    xs = [math.log10(cells[t]) for t in rows]
    ys = [math.log10(degs[t]) for t in rows]
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    slope = sxy / sxx if sxx else 0.0
    intercept = my - slope * mx

    syy = sum((y - my) ** 2 for y in ys)
    r = sxy / math.sqrt(sxx * syy) if sxx and syy else float("nan")

    print(f"log10(DEGs) ~ log10(cells) over {n} tissues: "
          f"r = {r:.3f}, r^2 = {r*r:.3f}")
    print("  (the Methods report r = 0.744 for the cell-level Wilcoxon test)\n")

    print(f"{'tissue':<24}{'cells':>9}{'celltypes':>11}{'DEGs':>8}"
          f"{'per_ct':>9}{'resid':>8}")
    def resid(t):
        return math.log10(degs[t]) - (intercept + slope * math.log10(cells[t]))

    for t in sorted(rows, key=resid, reverse=True):
        mark = " *" if t in ADIPOSE else ""
        print(f"{t:<24}{cells[t]:>9,}{len(celltypes[t]):>11}{degs[t]:>8,}"
              f"{degs[t] / max(len(celltypes[t]), 1):>9.0f}{resid(t):>8.2f}{mark}")

    ad = [resid(t) for t in rows if t in ADIPOSE]
    other = [resid(t) for t in rows if t not in ADIPOSE]
    if ad and other:
        print(f"\n* adipose (n={len(ad)}): mean residual {sum(ad)/len(ad):+.2f}")
        print(f"  other   (n={len(other)}): mean residual "
              f"{sum(other)/len(other):+.2f}")
        print(f"\n  A positive residual means more DEGs than that tissue's "
              f"cell yield predicts.\n  Residuals are descriptive: {n} tissues "
              f"is a small sample, tissues are not\n  independent of each "
              f"other, and cell count is only one component of power.")
        print("  Tissues with no DEG in the pooled contrast are absent from "
              "the fit entirely.")

if __name__ == "__main__":
    main()
