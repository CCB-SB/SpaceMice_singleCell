#!/usr/bin/env python3
"""Multiple-testing recomputation for the condition x age interaction model.

The Results report the interaction result at three correction levels, because
the answer depends entirely on which one is used:

  within cell type   BH over the genes of one cell type x tissue  -> 33 calls
  within tissue      BH over all tests of one tissue              -> 10 calls
  across everything  BH over all tests of the analysis            ->  0 calls

Only the first is carried in the model output (p_adj.loc__interaction). The
other two were previously recomputed by hand, which is why the smallest global
q-value had no reproducible source. This script recomputes both and emits every
number the Results quote.

The conclusion the manuscript draws rests on the third level: nothing survives
correction across the full analysis, so these are candidate signals.

Reads one ~small CSV. Safe to run over the mount.

Usage, from the pipeline root:
    python3 -I Scripts/report_interaction_fdr.py
    python3 -I Scripts/report_interaction_fdr.py --values-tsv Paper_Numbers/values/interaction.tsv
"""

import collections
import csv
import os
import sys

SRC = "Analysis/Condition_Age_MixedModel.csv"
LFC_CUT = 0.5
Q_CUT = 0.05

def as_float(value):
    if value in ("", "NA", "NaN", None):
        return None
    try:
        return float(value)
    except ValueError:
        return None

def benjamini_hochberg(pvals):
    """BH-adjusted q-values, in the input order."""
    n = len(pvals)
    if n == 0:
        return []
    order = sorted(range(n), key=lambda i: pvals[i])
    q = [0.0] * n
    running = 1.0
    for rank, i in enumerate(reversed(order), start=1):
        idx = n - rank + 1
        running = min(running, pvals[i] * n / idx)
        q[i] = running
    return q

def main():
    if not os.path.exists(SRC):
        sys.exit(f"not found: {SRC} — run from the pipeline root")

    with open(SRC, newline="", encoding="utf-8") as fh:
        rows = [r for r in csv.DictReader(fh)
                if as_float(r["p_val__interaction"]) is not None]

    pvals = [as_float(r["p_val__interaction"]) for r in rows]
    lfcs = [as_float(r["logFC__interaction"]) or 0.0 for r in rows]
    big = [abs(l) > LFC_CUT for l in lfcs]

    local = [r for i, r in enumerate(rows)
             if big[i] and (as_float(r["p_adj.loc__interaction"]) or 1.0) < Q_CUT]

    within_tissue = 0
    by_tissue = collections.defaultdict(list)
    for i, r in enumerate(rows):
        by_tissue[r["Tissue"]].append(i)
    for idxs in by_tissue.values():
        q = benjamini_hochberg([pvals[i] for i in idxs])
        within_tissue += sum(1 for j, i in enumerate(idxs)
                             if q[j] < Q_CUT and big[i])

    q_global = benjamini_hochberg(pvals)
    global_sig = sum(1 for i, q in enumerate(q_global) if q < Q_CUT and big[i])
    min_q = min(q_global)

    by_t = collections.Counter(r["Tissue"] for r in local)
    hv = collections.Counter(r["celltype"] for r in local
                             if r["Tissue"] == "Heart_Ventricles")

    print(f"interaction tests: {len(rows):,}")
    print(f"within cell type (p_adj.loc < {Q_CUT}, |logFC| > {LFC_CUT}): "
          f"{len(local)} calls, {len({r['gene'] for r in local})} unique genes, "
          f"{len(by_t)} tissues, {len({r['celltype'] for r in local})} cell types")
    print(f"within tissue:  {within_tissue} calls")
    print(f"across all:     {global_sig} calls, smallest q = {min_q:.3f}")
    print("\nby tissue:", ", ".join(f"{t} {n}" for t, n in by_t.most_common()))
    print("Heart_Ventricles by cell type:",
          ", ".join(f"{c} {n}" for c, n in hv.most_common()))

    if "--values-tsv" in sys.argv:
        sys.path.insert(0, os.path.join(
            os.path.dirname(os.path.abspath(__file__)), "Functions"))
        from paper_values import PaperValues
        v = PaperValues()
        v.add("interaction_tests_n", len(rows), SRC,
              "every gene x cell type x tissue test of the interaction model")
        v.add("interaction_within_tissue_n", within_tissue, SRC,
              f"BH within a tissue across its cell types, q < {Q_CUT}")
        v.add("interaction_global_sig_n", global_sig, SRC,
              "BH across the whole interaction analysis")
        v.add("interaction_min_q", min_q, SRC,
              "smallest BH q-value across the whole interaction analysis")
        v.add("interaction_hv_immune_n", hv.get("Immune Cell", 0), SRC,
              "heart ventricle immune-cluster interaction genes")
        v.add("interaction_mf_microglia_n", by_t.get("Myeloid_Forebrain", 0), SRC,
              "myeloid forebrain interaction genes")
        v.write(sys.argv[sys.argv.index("--values-tsv") + 1])

    return 0

if __name__ == "__main__":
    sys.exit(main())
