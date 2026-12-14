#!/usr/bin/env python3
"""Check what the bone-marrow RNA velocity output can and cannot support.

Reads Analysis/velocity_Marrow_per_cell.csv -- the PER-CELL scVelo output.

Note for anyone repeating this: Results/Marrow/velocity/Marrow.h5ad is the
INPUT to the velocity step. It carries no velocity layer and no velocity .obs
columns, so checking the claim against it only shows that scVelo had not run
yet. An earlier version of this script made exactly that mistake.

The manuscript previously claimed altered granulocyte/monocyte differentiation
dynamics in mature mice after flight. This script prints the three things that
claim depends on, and deliberately prints no test statistic: with one to two
animals per cell of the design, the animal is the unit of replication and a
cell-level p-value would only launder that away.

    1. the design actually behind the velocity output (cells AND animals);
    2. latent_time and velocity_confidence per group x age;
    3. the same, per animal, so within-group spread can be read against
       between-group difference.

Run (no non-stdlib dependencies):
    python3 Scripts/check_velocity_claim.py
"""

import csv
import sys
import pathlib
import collections
import statistics

CSV = pathlib.Path("Analysis/velocity_Marrow_per_cell.csv")
LINEAGE_HINTS = ("granulo", "monocyt")
METRICS = ("latent_time", "velocity_confidence")

def median_or_nan(values):
    return statistics.median(values) if values else float("nan")

def main() -> int:
    if not CSV.exists():
        print(f"NOT FOUND: {CSV}", file=sys.stderr)
        return 1

    rows = list(csv.DictReader(CSV.open()))
    if not rows:
        print(f"{CSV} is empty", file=sys.stderr)
        return 1

    print(f"=== {CSV} ===")
    print(f"cells {len(rows)}; columns {list(rows[0])}\n")

    print("=== 1. design behind the velocity output ===")
    cells = collections.Counter()
    animals = collections.defaultdict(set)
    for r in rows:
        key = (r["group"], r["age"])
        cells[key] += 1
        animals[key].add(r["sample"])
    print(f"{'group':<6} {'age':<5} {'cells':>8} {'animals':>8}")
    for key in sorted(cells):
        print(f"{key[0]:<6} {key[1]:<5} {cells[key]:>8} {len(animals[key]):>8}")
    thin = [k for k in animals if len(animals[k]) < 2]
    if thin:
        print("\n  NO REPLICATION in: " + ", ".join(f"{g} age {a}" for g, a in sorted(thin)))
    counts = sorted(cells.values())
    if counts and counts[-1] > 10 * counts[0]:
        print(f"  cell-count imbalance {counts[-1] / counts[0]:.0f}x across design cells.")
        print("  latent_time is a global graph quantity, so the axis is set by")
        print("  whichever group supplies the cells; the rest is projected onto it.")
    print()

    lineage_rows = [r for r in rows
                    if any(h in r["celltype"].lower() for h in LINEAGE_HINTS)]
    print(f"=== lineage cells (granulocyte / granulopoietic / monocyte): "
          f"{len(lineage_rows)} ===")
    print("  " + ", ".join(sorted({r["celltype"] for r in lineage_rows})) + "\n")

    for metric in METRICS:
        print(f"=== 2. {metric}, by cell type x age x group ===")
        agg = collections.defaultdict(list)
        for r in lineage_rows:
            try:
                agg[(r["celltype"], r["age"], r["group"])].append(float(r[metric]))
            except (ValueError, KeyError):
                continue
        print(f"{'celltype':<24} {'age':<5} {'grp':<5} {'n':>6} {'median':>8}")
        for key in sorted(agg):
            v = agg[key]
            print(f"{key[0]:<24} {key[1]:<5} {key[2]:<5} {len(v):>6} "
                  f"{median_or_nan(v):>8.3f}")
        print()

        print(f"=== 3. {metric}, per animal ===")
        per = collections.defaultdict(list)
        for r in lineage_rows:
            try:
                per[(r["celltype"], r["age"], r["group"],
                     r["sample"].replace("Marrow-", ""))].append(float(r[metric]))
            except (ValueError, KeyError):
                continue
        print(f"{'celltype':<24} {'age':<5} {'grp':<5} {'animal':<32} "
              f"{'n':>6} {'median':>8}")
        for key in sorted(per):
            v = per[key]
            print(f"{key[0]:<24} {key[1]:<5} {key[2]:<5} {key[3]:<32} "
                  f"{len(v):>6} {median_or_nan(v):>8.3f}")
        print()

        print(f"--- {metric}: is the condition difference bigger than the "
              f"difference between animals? ---")
        for celltype in sorted({r["celltype"] for r in lineage_rows}):
            for age in sorted({r["age"] for r in lineage_rows}):
                by_group = {}
                spread = {}
                for grp in sorted({r["group"] for r in lineage_rows}):
                    med = [median_or_nan(per[k])
                           for k in per
                           if k[:3] == (celltype, age, grp)]
                    med = [m for m in med if m == m]
                    if not med:
                        continue
                    by_group[grp] = median_or_nan(med)
                    spread[grp] = max(med) - min(med) if len(med) > 1 else 0.0
                if len(by_group) == 2:
                    g1, g2 = sorted(by_group)
                    diff = abs(by_group[g1] - by_group[g2])
                    worst = max(spread.values())
                    verdict = "OK" if diff > worst else "SWAMPED by animal spread"
                    print(f"  {celltype:<24} age {age}: between {diff:.3f}, "
                          f"within {worst:.3f}  -> {verdict}")
        print()

    print("=== reading this ===")
    print("A design cell with one animal cannot support any statement about")
    print("its condition. Where 'within' exceeds 'between', the sentence is")
    print("describing individual mice, not the flight condition.")
    return 0

if __name__ == "__main__":
    sys.exit(main())
