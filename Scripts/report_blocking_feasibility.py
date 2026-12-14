#!/usr/bin/env python3
"""Could age be blocked, per tissue, in the pooled flight-versus-ground model?

getDEGsCelltypeSeparated_muskat() builds the design once per tissue from
metadata(pb)$experiment_info, checks whether `~ 0 + group_id + age` is full
rank, and silently falls back to `~ 0 + group_id` when it is not. The decision
is therefore per TISSUE, not per cell type, and it is reported only through a
message() that nothing currently captures.

This reconstructs the same check arithmetically from the sample table, so the
Methods can state how many tissues were actually blocked without re-running
anything.

Rank deficiency arises when age does not vary independently of group: if every
HC animal is one age and every LAR animal another, the age column is a linear
combination of the two group columns and the coefficients are not identifiable.

Usage, from the pipeline root:
    python3 -I Scripts/report_blocking_feasibility.py
"""

import collections
import csv
import os
import sys

COUNTS = "Analysis/cell_counts_per_sample.csv"

def rank(rows):
    """Rank of a small float matrix, by Gaussian elimination."""
    m = [list(map(float, r)) for r in rows]
    if not m:
        return 0
    ncol = len(m[0])
    r = 0
    for c in range(ncol):
        piv = next((i for i in range(r, len(m)) if abs(m[i][c]) > 1e-9), None)
        if piv is None:
            continue
        m[r], m[piv] = m[piv], m[r]
        pv = m[r][c]
        m[r] = [v / pv for v in m[r]]
        for i in range(len(m)):
            if i != r and abs(m[i][c]) > 1e-9:
                f = m[i][c]
                m[i] = [a - f * b for a, b in zip(m[i], m[r])]
        r += 1
        if r == len(m):
            break
    return r

def main():
    if not os.path.exists(COUNTS):
        sys.exit(f"Missing {COUNTS}")

    samples = collections.defaultdict(list)
    with open(COUNTS, newline="") as fh:
        for row in csv.DictReader(fh):
            samples[row["tissue"]].append((row["group"], str(row["age"])))

    print("Design: ~ 0 + group_id + age, built once per tissue\n")
    print(f"{'tissue':<24}{'samples':>8}{'groups':>8}{'ages':>6}"
          f"{'coefs':>7}{'rank':>6}{'res.df':>8}  blocking")
    blocked, unblocked = [], []

    for tissue in sorted(samples):
        rows = samples[tissue]
        groups = sorted({g for g, _ in rows})
        ages = sorted({a for _, a in rows})

        design = []
        for g, a in rows:
            row = [1.0 if g == gg else 0.0 for gg in groups]
            row += [1.0 if a == aa else 0.0 for aa in ages[1:]]
            design.append(row)

        ncoef = len(groups) + max(len(ages) - 1, 0)
        rk = rank(design)
        ok = len(ages) >= 2 and rk == ncoef
        res_df = len(rows) - rk
        why = "blocked" if ok else (
            "one age level" if len(ages) < 2 else "rank-deficient")
        (blocked if ok else unblocked).append(tissue)
        print(f"{tissue:<24}{len(rows):>8}{len(groups):>8}{len(ages):>6}"
              f"{ncoef:>7}{rk:>6}{res_df:>8}  {why}")

    n = len(blocked) + len(unblocked)
    print(f"\nage blocked in {len(blocked)}/{n} tissues")
    if unblocked:
        print(f"  fell back to the unblocked design: {', '.join(unblocked)}")
    print("\nResidual df is for the design as built; muscat drops samples with "
          "too few\ncells per cluster before fitting, so the df available to a "
          "given cell type\ncan be lower than shown here.")

if __name__ == "__main__":
    main()
