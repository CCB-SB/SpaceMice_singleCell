#!/usr/bin/env python3
"""Per-mouse consistency of the pooled flight-versus-ground differences.

For each gene x cell type that is differentially expressed in the pooled
contrast, asks whether the individual animals separate by group, or whether
the difference is carried by one of them.

The criterion is COMPLETE SEPARATION: every flight animal on one side of every
ground animal. It is purely rank-based, so it assumes nothing about the model.

Under the null the probability is 2/C(a+b, a) -- TWO of the equally likely
assignments separate completely, one in each direction, which is 2/C(8,4) =
2.9% for 4 vs 4 and 2/C(6,3) = 10% for 3 vs 3. The rate is reported weighted
over the group sizes actually present, since quoting the 4 vs 4 figure alone
understates it whenever smaller comparisons are included.

Note this is deliberately STRICTER than the model applied. The pooled contrast
blocks on age, so it compares animals having removed an age effect; raw
per-mouse values still carry it. A real flight effect can therefore fail
complete separation simply because a 3-month and an 8-month animal differ. A
signal that survives this is stronger than one that only survives the model.

Usage, from the pipeline root:
    python3 -I Scripts/report_per_mouse_consistency.py
    python3 -I Scripts/report_per_mouse_consistency.py --min-per-group 2
"""

import argparse
import collections
import csv
import glob
import math
import os
import statistics
import sys

def separation(values_a, values_b):
    """'complete' | 'partial' | None — how cleanly two groups separate."""
    if not values_a or not values_b:
        return None
    if min(values_a) > max(values_b) or max(values_a) < min(values_b):
        return "complete"
    return "partial"

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--method", default="limma-voom")
    ap.add_argument("--min-per-group", type=int, default=2,
                    help="animals required in each group for a comparison")
    ap.add_argument("--top", type=int, default=20)
    ap.add_argument("--out-csv", default="",
                    help="write a one-row summary plus a per-gene breakdown to "
                         "this CSV, for the stability figure. The script "
                         "otherwise only prints, so every figure quoting these "
                         "numbers had to re-run the 800 MB read or hardcode "
                         "them.")
    ap.add_argument("--genes", default="",
                    help="comma-separated genes to report individually, e.g. "
                         "the recurrently differentially expressed set")
    ap.add_argument("--all-combinations", action="store_true",
                    help="assess every exported gene x cell type. By default "
                         "only combinations actually called DE in the pooled "
                         "contrast are assessed, which is the question being "
                         "asked; the export also contains cell types where a "
                         "gene is present but not significant, and including "
                         "those dilutes the rate with null comparisons.")
    args = ap.parse_args()

    pattern = (f"Results/*/DEGs/per_mouse_pseudobulk_{args.method}"
               f"_for_CellOntology_Name.csv")
    files = sorted(glob.glob(pattern))
    if not files:
        sys.exit(f"No tables matched {pattern}\n"
                 "Run the per_mouse_pseudobulk rule first.")

    de_set = None
    if not args.all_combinations:
        de_set = set()
        for path in sorted(glob.glob(
                f"Results/*/DEGs/de_{args.method}_for_CellOntology_Name"
                f"_FCandP_filtered.csv")):
            tissue = path.split(os.sep)[1]
            with open(path, newline="") as fh:
                for r in csv.DictReader(fh):
                    if r.get("contrast") != "HCvsLAR":
                        continue
                    if (r.get("subset_group") or "").strip():
                        continue
                    de_set.add((r["gene"], r["celltype"], tissue))
        if not de_set:
            sys.exit("No pooled DE calls found; cannot restrict. "
                     "Use --all-combinations to assess everything.")
        print(f"restricting to {len(de_set):,} gene x cell type combinations "
              f"called DE in the pooled contrast")

    obs = collections.defaultdict(lambda: collections.defaultdict(list))
    for path in files:
        tissue = path.split(os.sep)[1]
        with open(path, newline="") as fh:
            for r in csv.DictReader(fh):
                key = (r["gene"], r["celltype"], tissue)
                if de_set is not None and key not in de_set:
                    continue
                try:
                    v = float(r["logcpm"])
                except (ValueError, KeyError):
                    continue
                obs[key][r["group"]].append(v)

    per_gene = collections.defaultdict(collections.Counter)
    overall = collections.Counter()
    n_animals = collections.Counter()

    for (gene, _ct, _t), groups in obs.items():
        if len(groups) != 2:
            continue
        (ga, va), (gb, vb) = sorted(groups.items())
        if len(va) < args.min_per_group or len(vb) < args.min_per_group:
            overall["too few animals"] += 1
            continue
        n_animals[(len(va), len(vb))] += 1
        sep = separation(va, vb)
        overall[sep] += 1
        per_gene[gene][sep] += 1

    total = overall["complete"] + overall["partial"]
    if total == 0:
        sys.exit("No comparison had enough animals in both groups.")

    print(f"method = {args.method};  {len(files)} tissue tables")
    print(f"gene x cell type comparisons assessed: {total:,}")
    print(f"  skipped, too few animals: {overall['too few animals']:,}")
    print("  animals per comparison (group sizes):")
    for sizes, n in sorted(n_animals.items(), key=lambda kv: -kv[1])[:6]:
        print(f"    {sizes[0]} vs {sizes[1]}: {n:,}")

    pct = 100 * overall["complete"] / total
    print(f"\ncomplete per-mouse separation: {overall['complete']:,}/{total:,}"
          f" = {pct:.1f}%")
    print(f"  NOT cleanly separated: {total - overall['complete']:,} "
          f"({100 - pct:.1f}%) - at least one animal overlaps the other group")

    exp_n = sum(n * 2 / math.comb(a + b, a) for (a, b), n in n_animals.items())
    print(f"  expected by chance, weighted over the group sizes above: "
          f"{100 * exp_n / total:.1f}%")
    if args.out_csv:
        import csv as _csv
        import os as _os
        _os.makedirs(_os.path.dirname(args.out_csv) or ".", exist_ok=True)
        with open(args.out_csv, "w", newline="") as fh:
            w = _csv.writer(fh)
            w.writerow(["level", "label", "assessed", "complete",
                        "pct_complete", "pct_expected"])
            w.writerow(["overall", "all DE gene x cell type", total,
                        overall["complete"], round(pct, 2),
                        round(100 * exp_n / total, 2)])
            for gene, c in sorted(per_gene.items(),
                                  key=lambda kv: -(kv[1]["complete"] +
                                                   kv[1]["partial"])):
                t_g = c["complete"] + c["partial"]
                if not t_g:
                    continue
                w.writerow(["gene", gene, t_g, c["complete"],
                            round(100 * c["complete"] / t_g, 2), ""])
        print(f"\nwrote {args.out_csv}")

    print(f"  NOTE: these are genes already selected as differentially "
          f"expressed, so\n  the comparison with a random-gene null is "
          f"informative but not a test.")

    wanted = None
    if args.genes:
        wanted = {g.strip() for g in args.genes.split(",") if g.strip()}
        missing = wanted - set(per_gene)
        if missing:
            print(f"\n  not assessed (absent, or too few animals): "
                  f"{', '.join(sorted(missing))}")

    ranked = sorted(
        ((g, c) for g, c in per_gene.items() if wanted is None or g in wanted),
        key=lambda kv: (-(kv[1]["complete"] + kv[1]["partial"]),
                        -kv[1]["complete"], kv[0]))

    label = "requested genes" if wanted else f"top {args.top} by cell types assessed"
    print(f"\nby gene ({label}):")
    print(f"  {'gene':<18}{'assessed':>9}{'complete':>10}{'%':>7}")
    shares = []
    shown = ranked if wanted else ranked[:args.top]
    for gene, c in shown:
        t = c["complete"] + c["partial"]
        if t == 0:
            continue
        shares.append(100 * c["complete"] / t)
        print(f"  {gene:<18}{t:>9}{c['complete']:>10}"
              f"{100 * c['complete'] / t:>6.0f}%")
    if shares:
        print(f"\n  median across these genes: {statistics.median(shares):.0f}%")
    if not wanted:
        print("  (with few tissues loaded most genes tie at a low count, so "
              "this\n   selection is close to arbitrary - use --genes)")
    print("\nNOTE: complete separation ignores age, which the pooled model "
          "blocks on,\nso this is a stricter test than the model applies.\n")

if __name__ == "__main__":
    main()
