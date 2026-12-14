#!/usr/bin/env python3
"""Pathway occurrence counts for the Fig. 2E/2F Results text.

Counts, for the pooled age-blocked flight-versus-ground contrast, how many
cell types each enriched term occurs in, split by direction. The numbers in
the submitted text ("up to 70 cell types", "49 to 61", "up to 50", "up to 29")
come from the cell-level Wilcoxon analysis of the age-stratified contrasts and
have no counterpart under the pooled pseudobulk analysis.

A "cell type" here is one celltype x tissue combination, matching how the
figures count.

Usage, from the pipeline root:
    python3 -I Scripts/report_pathway_summary.py
    python3 -I Scripts/report_pathway_summary.py --method wilcox
"""

import argparse
import collections
import csv
import glob
import os
import re
import sys

POOLED_LABELS = {"POOLED", "nan", ""}

GROUPS = [
    ("ribosome",      re.compile(r"ribosom|cytoplasmic[_ ]translation")),
    ("muscle",        re.compile(r"myoblast|myotube|muscle[_ ]contraction|"
                                 r"muscle[_ ]differentiation|sarcomere|syncytium")),
    ("mitochondrial", re.compile(r"respiratory[_ ]chain|oxidative[_ ]phosphorylation|"
                                 r"electron[_ ]transport")),
    ("ECM",           re.compile(r"extracellular[_ ]matrix|extracellular[_ ]space|"
                                 r"extracellular[_ ]region")),
]

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--method", default="limma-voom")
    ap.add_argument("--rank", default="signed_p")
    ap.add_argument("--sets", default="go")
    ap.add_argument("--direction", default="all")
    ap.add_argument("--fdr", type=float, default=0.05)
    ap.add_argument("--top", type=int, default=20)
    args = ap.parse_args()

    pattern = (f"Results/*/Pathways/pathways_{args.method}_for_CellOntology_Name"
               f"_preranked_{args.rank}_{args.sets}_{args.direction}.csv")
    files = sorted(glob.glob(pattern))
    if not files:
        sys.exit(f"No pathway tables matched {pattern} — run from the pipeline root.")

    occ = collections.defaultdict(set)
    occ_dir = collections.defaultdict(lambda: collections.defaultdict(set))

    for path in files:
        tissue = path.split(os.sep)[1]
        with open(path, newline="") as fh:
            for row in csv.DictReader(fh):
                comp = row.get("comparison", "")
                if not comp.startswith("HCvsLAR"):
                    continue
                sg = comp.split("__")[-1] if "__" in comp else ""
                if sg not in POOLED_LABELS:
                    continue
                try:
                    if float(row["fdr q-val"]) >= args.fdr:
                        continue
                except (ValueError, KeyError):
                    continue
                key = f"{row['celltype']}|{tissue}"
                term = row["term"]
                occ[term].add(key)
                occ_dir[term][row.get("direction", "?")].add(key)

    if not occ:
        sys.exit("No pooled pathway rows found. Check the comparison labels.")

    print(f"method={args.method} rank={args.rank} sets={args.sets} "
          f"direction={args.direction} FDR<{args.fdr}")
    print(f"{len(files)} tissue tables; {len(occ)} enriched terms\n")

    ranked = sorted(occ.items(), key=lambda kv: -len(kv[1]))
    print(f"=== Top {args.top} terms by number of cell types ===")
    print(f"{'term':<58}{'cells':>7}{'up':>6}{'down':>6}")
    for term, cells in ranked[:args.top]:
        up = len(occ_dir[term].get("up", ()))
        dn = len(occ_dir[term].get("down", ()))
        print(f"{term[:56]:<58}{len(cells):>7}{up:>6}{dn:>6}")

    print("\n=== Groups named in the Results text ===")
    for label, pat in GROUPS:
        hits = [(t, c) for t, c in ranked if pat.search(t.lower())]
        if not hits:
            print(f"\n{label}: no matching terms")
            continue
        counts = [len(c) for _, c in hits]
        up = sum(len(occ_dir[t].get("up", ())) for t, _ in hits)
        dn = sum(len(occ_dir[t].get("down", ())) for t, _ in hits)
        print(f"\n{label}: {len(hits)} terms, {min(counts)} to {max(counts)} cell types")
        print(f"  direction across all occurrences: {up} up, {dn} down "
              f"({100 * dn / (up + dn) if up + dn else float('nan'):.0f}% down)")
        for term, cells in hits[:5]:
            u = len(occ_dir[term].get("up", ()))
            d = len(occ_dir[term].get("down", ()))
            print(f"    {term[:54]:<56}{len(cells):>5}  ({u} up / {d} down)")
    print()

if __name__ == "__main__":
    main()
