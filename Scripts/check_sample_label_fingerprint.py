#!/usr/bin/env python3
"""Flag tissues whose per-sample cell counts do not fit their sample labels.

A companion to check_sample_manifest_integrity.py, which needs the server. This
one runs anywhere, from two small CSVs, and gives an independent read on the
same question: are the cells in the analysed object attributed to the right
animal?

Method. For each tissue, take the per-sample cell count from the preprocessing
output (`n_cells_final`) and from the analysed object (`n_cells`). Annotation
only removes cells, so under correct labelling every sample's ratio
analysed/preprocessed should be at most about 1 and, more importantly, should be
*similar across the samples of a tissue*, since they go through the same steps.
Scattered ratios mean the two files are describing different cells.

Then ask whether some other pairing fits better: brute-force every bijection
between the tissue's analysed and preprocessed samples and keep the one with the
tightest ratio spread. If identity wins, the labels are consistent. If a
permutation fits far better, the labels may have been applied to the wrong data.

LIMITS, which matter for how far the result can be pushed:

  * The preprocessing outputs all date from one run. For any tissue preprocessed
    again afterwards, that run is not the right reference and the test says
    nothing -- scatter then reflects changed parameters, not changed labels.
  * With n samples there are n! pairings, so for n = 8 the best of 40,320 will
    beat identity by some margin purely by chance. Only a large margin counts,
    and the threshold here is deliberately conservative.
  * Where all ratios are already near-identical the search is degenerate: many
    pairings tie, and "labels moved" is meaningless. Those tissues are reported
    as consistent, which is what the tight identity fit already establishes.

A flag is a reason to check the manifest and the cellranger directories for that
tissue. It is not by itself evidence of a mislabelling.

    python3 -I Scripts/check_sample_label_fingerprint.py
"""

import csv
import glob
import itertools
import os
import sys

CELL_COUNTS = "Analysis/cell_counts_per_sample.csv"
QC_GLOB = "data/precomputed/sample_qc_stats__*.csv"

TIGHT = 0.35
PERM_MARGIN = 0.40
MAX_N = 8

def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None

def load():
    pre = {}
    for path in sorted(glob.glob(QC_GLOB)):
        with open(path, newline="") as fh:
            for r in csv.DictReader(fh):
                v = num(r.get("n_cells_final"))
                if r.get("sample") and v:
                    pre[r["sample"]] = v
    post = {}
    with open(CELL_COUNTS, newline="") as fh:
        for r in csv.DictReader(fh):
            v = num(r.get("n_cells"))
            if v:
                post.setdefault(r["tissue"], {})[r["sample"]] = v
    return pre, post

def spread(numerators, denominators):
    ratios = [a / b for a, b in zip(numerators, denominators)]
    return max(ratios) - min(ratios), ratios

def main():
    if not os.path.exists(CELL_COUNTS):
        sys.exit("missing %s -- run from the project root" % CELL_COUNTS)

    pre, post = load()
    consistent, flagged, untestable = [], [], []

    for tissue in sorted(post):
        shared = sorted(set(post[tissue]) & set(pre))
        if len(shared) < 3:
            untestable.append((tissue, "only %d sample(s) in both files" % len(shared)))
            continue
        if len(shared) > MAX_N:
            untestable.append((tissue, "%d samples, above the brute-force limit" % len(shared)))
            continue

        analysed = [post[tissue][s] for s in shared]
        ident, ratios = spread(analysed, [pre[s] for s in shared])

        if ident < TIGHT and max(ratios) <= 1.05:
            consistent.append((tissue, len(shared), ident))
            continue

        best_sp, best_perm = None, None
        for perm in itertools.permutations(shared):
            sp, _ = spread(analysed, [pre[s] for s in perm])
            if best_sp is None or sp < best_sp:
                best_sp, best_perm = sp, perm

        moved = sum(1 for a, b in zip(shared, best_perm) if a != b)
        if moved and best_sp < ident * PERM_MARGIN:
            flagged.append((tissue, shared, best_perm, ident, best_sp, moved, ratios))
        else:
            untestable.append(
                (tissue, "ratios scatter (spread %.2f) but no pairing fits clearly "
                         "better -- most likely preprocessed again after the reference run"
                 % ident))

    print("CONSISTENT -- analysed cells match their labels")
    for t, n, sp in consistent:
        print("  %-26s n=%d  ratio spread %.2f" % (t, n, sp))

    print("\nFLAGGED -- a different pairing fits far better; check manifest + cellranger dirs")
    if not flagged:
        print("  (none)")
    for t, shared, perm, ident, best, moved, _ in flagged:
        print("  %-26s identity %.2f -> best pairing %.2f  (%d of %d labels move)"
              % (t, ident, best, moved, len(shared)))
        for a, b in zip(shared, perm):
            if a != b:
                print("      label %-44s would hold the data of %s"
                      % (a.replace(t + "-", ""), b.replace(t + "-", "")))

    print("\nNOT TESTABLE")
    for t, why in untestable:
        print("  %-26s %s" % (t, why))

    print("\nA flag is a reason to check that tissue, not a finding on its own;")
    print("see the LIMITS section at the top of this file before quoting any of it.")

    if flagged:
        sys.exit(1)

if __name__ == "__main__":
    main()
