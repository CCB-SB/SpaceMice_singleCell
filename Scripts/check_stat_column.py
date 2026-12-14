#!/usr/bin/env python3
"""Sanity-check the moderated statistic retained by the pseudobulk DE step.

Confirms which statistic resDS() returned, that it is populated, and that its
sign agrees with the fold change -- the last point matters because ranking on
it only makes sense if a positive statistic means "up in group1".

Usage:  python3 -I Scripts/check_stat_column.py [tissue]
"""

import collections
import csv
import statistics
import sys

tissue = sys.argv[1] if len(sys.argv) > 1 else "BAT"
path = f"Results/{tissue}/DEGs/de_limma-voom_for_CellOntology_Name.csv"

rows = list(csv.DictReader(open(path)))
print(f"{path}\n{len(rows):,} rows")

if "stat" not in (rows[0] if rows else {}):
    sys.exit("No 'stat' column — the DEG step has not been re-run for this tissue.")

print("stat_name:", dict(collections.Counter(r["stat_name"] for r in rows)))

missing = {"NA", "", "NaN", "NULL"}
vals, pairs = [], []
for r in rows:
    if r["stat"] in missing:
        continue
    try:
        s, fc = float(r["stat"]), float(r["avg_log2FC"])
    except ValueError:
        continue
    vals.append(s)
    pairs.append((s, fc))

print(f"populated: {len(vals):,} / {len(rows):,}")
if not vals:
    sys.exit("stat is entirely missing — ranking on it is not possible.")

print(f"range: {min(vals):.2f} to {max(vals):.2f}   median |stat|: "
      f"{statistics.median(abs(v) for v in vals):.2f}")

agree = sum(1 for s, fc in pairs if (s > 0) == (fc > 0))
print(f"sign agrees with avg_log2FC: {100 * agree / len(pairs):.1f}% "
      f"({agree:,}/{len(pairs):,})")
print("  -> expect ~100%. Much lower means the statistic is not signed the "
      "way the\n     fold change is, and ranking on it would invert "
      "directions.")

print(f"distinct values: {len(set(vals)):,}")
