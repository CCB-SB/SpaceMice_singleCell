#!/usr/bin/env python3
"""Keyed AUCC concordance numbers for the manuscript.

Scripts/analysis_aucc_concordance.R writes data/precomputed/aucc_concordance.csv, one
row per cell type per comparison. The Results quote the MEDIAN over cell types
for two of its comparisons, together with the null expectation and the
same-direction fraction:

  contrast: SPY vs SPO   the threshold-free check behind pooling the age groups
  contrast: AGE vs AGS   the threshold-free check behind the age-difference claim

AUCC is a rank-overlap measure: it says how much two rankings agree without
either having to clear a significance cut-off. The null column is the overlap
expected for unrelated rankings of the same lengths, so the comparison that
matters is median against null, not the median alone.

Reads one small CSV. Safe over the mount.

Usage, from the pipeline root:
    python3 -I Scripts/report_aucc_values.py
    python3 -I Scripts/report_aucc_values.py --values-tsv Paper_Numbers/values/aucc.tsv
"""

import csv
import os
import statistics
import sys

SRC = "data/precomputed/aucc_concordance.csv"

WANTED = {
    "contrast: SPY vs SPO": "aucc_spy_spo",
    "contrast: AGE vs AGS": "aucc_age_ags",
}

def median_of(rows, column):
    vals = [float(r[column]) for r in rows
            if r.get(column) not in ("", "NA", "NaN", None)]
    return statistics.median(vals) if vals else None

def main():
    if not os.path.exists(SRC):
        sys.exit(f"not found: {SRC} — run Scripts/analysis_aucc_concordance.R first")

    with open(SRC, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))

    collected = {}
    for label, prefix in WANTED.items():
        sub = [r for r in rows if r["comparison"] == label]
        if not sub:
            sys.exit(f"no rows for {label!r} in {SRC} — has the script been re-run?")
        collected[prefix] = {
            "n": len(sub),
            "median": median_of(sub, "aucc"),
            "null": median_of(sub, "aucc_null"),
            "same_sign": median_of(sub, "pct_same_sign_topk"),
        }
        s = collected[prefix]
        print(f"{label:<24} n={s['n']:<4} median AUCC={s['median']:.3f}  "
              f"null={s['null']:.3f}  same-direction={s['same_sign']:.1f}%")

    if "--values-tsv" in sys.argv:
        sys.path.insert(0, os.path.join(
            os.path.dirname(os.path.abspath(__file__)), "Functions"))
        from paper_values import PaperValues
        v = PaperValues()
        for prefix, s in collected.items():
            v.add(f"{prefix}_n", s["n"], SRC, "cell types with a defined AUCC")
            v.add(f"{prefix}_median", s["median"], SRC,
                  "median AUCC over cell types; units are genes, not animals")
            v.add(f"{prefix}_null", s["null"], SRC,
                  "median AUCC expected for unrelated rankings of the same lengths")
            v.add(f"{prefix}_same_sign_pct", s["same_sign"], SRC,
                  "median % of shared top-ranked genes changing in the same direction")
        v.write(sys.argv[sys.argv.index("--values-tsv") + 1])

    return 0

if __name__ == "__main__":
    sys.exit(main())
