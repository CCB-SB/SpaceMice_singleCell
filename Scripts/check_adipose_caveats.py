#!/usr/bin/env python3
"""Check the caveats attached to the adipose DEG-excess observation.

1. Small n / non-independence: how unusual is a 4-tissue set with the adipose
   mean residual? Enumerated exactly over all C(20,4) subsets. This quantifies
   the small-sample concern; it does NOT fix non-independence, since the four
   depots share biology and handling.
2. Power: cell count is a poor proxy under pseudobulk, where the replication
   that matters is animals contributing >= 10 cells to a cell type. Repeats
   the regression against that instead.
3. Technical confounding: whether processing pool is confounded with group
   within a tissue. A tissue whose HC and LAR animals sit in different pools
   has batch aliased with the contrast, which inflates DEG counts for reasons
   that are not biological.
4. Which tissues have been re-run with the precision fix (the `stat` column).

Usage, from the pipeline root:
    python3 -I Scripts/check_adipose_caveats.py
"""

import collections
import csv
import glob
import itertools
import math
import os
import re
import sys

ADIPOSE = {"SCAT", "GAT", "BAT", "MAT"}

def pooled_degs():
    degs, celltypes = collections.Counter(), collections.defaultdict(set)
    for path in sorted(glob.glob(
            "Results/*/DEGs/de_limma-voom_for_CellOntology_Name_FCandP_filtered.csv")):
        t = path.split(os.sep)[1]
        degs.setdefault(t, 0)
        with open(path, newline="") as fh:
            for r in csv.DictReader(fh):
                if r.get("contrast") != "HCvsLAR":
                    continue
                if (r.get("subset_group") or "").strip():
                    continue
                degs[t] += 1
                celltypes[t].add(r["celltype"])
    return degs, celltypes

def ols_residuals(keys, xvals, yvals):
    n = len(keys)
    mx, my = sum(xvals) / n, sum(yvals) / n
    sxx = sum((x - mx) ** 2 for x in xvals)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xvals, yvals))
    syy = sum((y - my) ** 2 for y in yvals)
    slope = sxy / sxx if sxx else 0.0
    inter = my - slope * mx
    r = sxy / math.sqrt(sxx * syy) if sxx and syy else float("nan")
    return {k: y - (inter + slope * x) for k, x, y in zip(keys, xvals, yvals)}, r

def main():
    degs, celltypes = pooled_degs()

    f = "data/precomputed/cells_per_mouse_per_celltype.csv"
    if not os.path.exists(f):
        sys.exit(f"Missing {f}")
    units, cells = collections.Counter(), collections.Counter()
    with open(f, newline="") as fh:
        for r in csv.DictReader(fh):
            t = r["tissue"]
            try:
                units[t] += int(float(r["n_mice_ge10"]))
                cells[t] += int(float(r["total_cells"]))
            except (ValueError, KeyError):
                pass

    keys = [t for t in degs if degs[t] > 0 and units.get(t, 0) > 0]
    res_u, r_u = ols_residuals(
        keys, [math.log10(units[t]) for t in keys],
        [math.log10(degs[t]) for t in keys])
    res_c, r_c = ols_residuals(
        keys, [math.log10(cells[t]) for t in keys],
        [math.log10(degs[t]) for t in keys])

    print("=== 2. What predicts DEG count? ===")
    print(f"  log10(DEGs) ~ log10(cells)            r = {r_c:.3f}")
    print(f"  log10(DEGs) ~ log10(animal-celltype units)  r = {r_u:.3f}")
    print("  (units = sum over cell types of animals contributing >=10 cells,")
    print("   i.e. the replication pseudobulk actually has)\n")
    print(f"  {'tissue':<24}{'units':>7}{'DEGs':>8}{'resid(cells)':>14}{'resid(units)':>14}")
    for t in sorted(keys, key=lambda k: -res_u[k]):
        mark = " *" if t in ADIPOSE else ""
        print(f"  {t:<24}{units[t]:>7}{degs[t]:>8,}"
              f"{res_c[t]:>14.2f}{res_u[t]:>14.2f}{mark}")

    ad = [res_u[t] for t in keys if t in ADIPOSE]
    ot = [res_u[t] for t in keys if t not in ADIPOSE]
    if ad and ot:
        print(f"\n  adipose mean resid(units) {sum(ad)/len(ad):+.2f}  |  "
              f"other {sum(ot)/len(ot):+.2f}")

    print("\n=== 1. Small n ===")
    obs = sum(ad) / len(ad)
    vals = [res_u[t] for t in keys]
    better = sum(1 for c in itertools.combinations(vals, len(ad))
                 if sum(c) / len(ad) >= obs)
    total = math.comb(len(vals), len(ad))
    print(f"  {better}/{total} of all {len(ad)}-tissue subsets reach a mean "
          f"residual >= {obs:+.2f}  ({100*better/total:.2f}%)")
    print("  Descriptive only: the four depots share biology, dissociation and")
    print("  handling, so they are not four independent draws.")

    print("\n=== 3. Is processing pool aliased with group? ===")
    sf = "Analysis/cell_counts_per_sample.csv"
    if not os.path.exists(sf):
        print(f"  {sf} missing — skipped")
    else:
        by_tissue = collections.defaultdict(lambda: collections.defaultdict(set))
        with open(sf, newline="") as fh:
            for r in csv.DictReader(fh):
                m = re.search(r"Pool[_-]?(\w+)", r.get("sample", ""))
                if not m:
                    continue
                by_tissue[r["tissue"]][r["group"]].add(m.group(1))
        if not by_tissue:
            print("  no Pool_ pattern found in sample names — skipped")
        for t in sorted(by_tissue):
            groups = by_tissue[t]
            pools = sorted({p for s in groups.values() for p in s})
            shared = set.intersection(*groups.values()) if len(groups) > 1 else set()
            flag = "ALIASED" if len(groups) > 1 and not shared else "ok"
            mark = " *" if t in ADIPOSE else ""
            print(f"  {t:<24} pools={','.join(pools):<10} "
                  f"shared={','.join(sorted(shared)) or '-':<8} {flag}{mark}")

    print("\n=== 4. Re-run with the precision fix? ===")
    done, todo = [], []
    for path in sorted(glob.glob(
            "Results/*/DEGs/de_limma-voom_for_CellOntology_Name.csv")):
        t = path.split(os.sep)[1]
        with open(path, newline="") as fh:
            hdr = next(csv.reader(fh), [])
        (done if "stat" in hdr else todo).append(t)
    print(f"  re-run ({len(done)}): {', '.join(done) or '-'}")
    print(f"  NOT re-run ({len(todo)}): {', '.join(todo) or '-'}")

if __name__ == "__main__":
    main()
