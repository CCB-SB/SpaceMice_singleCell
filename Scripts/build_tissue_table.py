#!/usr/bin/env python3
"""Consolidated per-tissue table: samples, animals, cell types, eligibility, DEGs.

Answers reviewer R1 round-2 major comments 1 (how many mice contributed to each
tissue x cell-type comparison) and 5 (one clear table of what was collected,
what failed QC, what entered each analysis, what had no detectable changes).

Reads only small CSVs, except Analysis/Condition_Age_MixedModel.csv (~28 MB),
which is streamed for the (tissue, cell type) keys alone. Safe over the mount.
"""
import csv
import glob
import os
import sys
from collections import Counter, defaultdict

samples = defaultdict(list)
with open("Analysis/cell_counts_per_sample.csv", newline="") as fh:
    for r in csv.DictReader(fh):
        samples[r["tissue"]].append((r["group"], r["age"], int(r["n_cells"])))

REMOVAL_CSV = "SupplementaryTables/DataS2_SampleRemoval.csv"
removed = Counter()
removed_stage = defaultdict(Counter)
with open(REMOVAL_CSV, newline="") as fh:
    for r in csv.DictReader(fh):
        removed[r["tissue"]] += 1
        removed_stage[r["tissue"]][r["stage"]] += 1

ARMS = {
    "HC": ["HC_4_m1", "HC_4_m2", "HC_9_m1", "HC_9_m2"],
    "LAR": ["LAR_4_m1", "LAR_4_m2", "LAR_9_m1", "LAR_9_m2"],
}
CELLS = {
    "HC_4": ["HC_4_m1", "HC_4_m2"], "HC_9": ["HC_9_m1", "HC_9_m2"],
    "LAR_4": ["LAR_4_m1", "LAR_4_m2"], "LAR_9": ["LAR_9_m1", "LAR_9_m2"],
}
MIN_CELLS = 10

ct_total = Counter()
ct_pooled_elig = Counter()
ct_inter_elig = Counter()
ct_spy_elig = Counter()
ct_spo_elig = Counter()
design_cell_mice = defaultdict(lambda: defaultdict(int))

with open("data/precomputed/cells_per_mouse_per_celltype.csv", newline="") as fh:
    for r in csv.DictReader(fh):
        t = r["tissue"]
        ct_total[t] += 1

        def n_ge10(cols):
            return sum(1 for c in cols if int(r[c] or 0) >= MIN_CELLS)

        if n_ge10(ARMS["HC"]) >= 2 and n_ge10(ARMS["LAR"]) >= 2:
            ct_pooled_elig[t] += 1
        if all(n_ge10(cols) >= 2 for cols in CELLS.values()):
            ct_inter_elig[t] += 1
        if n_ge10(CELLS["HC_4"]) >= 2 and n_ge10(CELLS["LAR_4"]) >= 2:
            ct_spy_elig[t] += 1
        if n_ge10(CELLS["HC_9"]) >= 2 and n_ge10(CELLS["LAR_9"]) >= 2:
            ct_spo_elig[t] += 1

INTERACTION_CSV = "Analysis/Condition_Age_MixedModel.csv"
ct_inter_fitted = Counter()
if os.path.exists(INTERACTION_CSV):
    seen_fitted = set()
    with open(INTERACTION_CSV, newline="") as fh:
        for r in csv.DictReader(fh):
            key = (r["Tissue"], r["celltype"])
            if key not in seen_fitted:
                seen_fitted.add(key)
                ct_inter_fitted[r["Tissue"]] += 1
else:
    print(f"WARNING: {INTERACTION_CSV} not found; fitted column left empty",
          file=sys.stderr)

animals = defaultdict(Counter)
for t, rows in samples.items():
    for group, age, _n in rows:
        animals[t][f"{group}_{age}"] += 1

deg_pooled = Counter()
deg_ct = defaultdict(set)
for path in sorted(glob.glob("Results/*/DEGs/"
                             "de_limma-voom_for_CellOntology_Name_FCandP_filtered.csv")):
    tissue = path.split(os.sep)[1]
    deg_pooled.setdefault(tissue, 0)
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            if r["contrast"] == "HCvsLAR" and r["subset_group"] == "":
                deg_pooled[tissue] += 1
                deg_ct[tissue].add(r["celltype"])

analysed_tissues = sorted(set(samples) | set(ct_total) | set(deg_pooled))
excluded_tissues = sorted(set(removed) - set(analysed_tissues))
all_tissues = analysed_tissues + excluded_tissues

print("| Tissue | samples collected | samples excluded | samples retained | "
      "animals HC_3 / HC_8 / LAR_3 / LAR_8 | "
      "cell types annotated | eligible pooled | eligible interaction | "
      "interaction fitted | cell types with DEGs | pooled DEG calls |")
print("|---|---|---|---|---|---|---|---|---|---|---|")
for t in all_tissues:
    a = animals[t]
    n_retained = len(samples[t])
    n_collected = n_retained + removed[t]
    if t in excluded_tissues:
        print(f"| {t} | {n_collected} | {removed[t]} | 0 | "
              f"— | — | — | — | — | — | — |")
        continue
    design = (f"{a['HC_4']} / {a['HC_9']} / {a['LAR_4']} / {a['LAR_9']}")
    print(f"| {t} | {n_collected} | {removed[t]} | {n_retained} | {design} | "
          f"{ct_total[t]} | "
          f"{ct_pooled_elig[t]} | {ct_inter_elig[t]} | {ct_inter_fitted[t]} | "
          f"{len(deg_ct[t])} | {deg_pooled.get(t, 0)} |")

print(f"\nTotals: {sum(len(v) for v in samples.values()) + sum(removed.values())} "
      f"samples collected from {len(all_tissues)} tissues, of which "
      f"{sum(removed.values())} were excluded, leaving "
      f"{sum(len(v) for v in samples.values())} samples in "
      f"{len(analysed_tissues)} tissues, "
      f"{sum(ct_total.values())} annotated tissue x cell-type combinations, "
      f"{sum(ct_pooled_elig.values())} eligible for the pooled contrast, "
      f"{sum(ct_inter_elig.values())} eligible for the interaction model and "
      f"{sum(ct_inter_fitted.values())} for which it returned a fit "
      f"(in {sum(1 for t in all_tissues if ct_inter_fitted[t])} tissues), "
      f"{sum(len(v) for v in deg_ct.values())} with at least one DEG.")

print(f"Eligible when the arms are split by age: "
      f"{sum(ct_spy_elig.values())} (SPY, 3 months at launch) and "
      f"{sum(ct_spo_elig.values())} (SPO, 8 months at launch), against "
      f"{sum(ct_pooled_elig.values())} pooled. Eligibility is a property of the "
      f"design; how many models were in the end fitted is a smaller number and "
      f"is counted from the DEG tables by "
      f"Plotting/FigureS_PooledVsStratified.R (panel A of Fig. S4).",
      file=sys.stderr)

LAUNCH_LABEL = {"HC_4": "HC_3", "HC_9": "HC_8",
                "LAR_4": "LAR_3", "LAR_9": "LAR_8"}

print("\nTissues with an incomplete condition x age design "
      "(a design cell with fewer than 2 animals profiled; groups are named by "
      "age at launch):")
for t in analysed_tissues:
    a = animals[t]
    thin = {k: a[k] for k in ("HC_4", "HC_9", "LAR_4", "LAR_9") if a[k] < 2}
    if thin:
        print(f"  {t}: " + ", ".join(f"{LAUNCH_LABEL[k]}={v}"
                                     for k, v in sorted(thin.items())))

null_tissues = [t for t in analysed_tissues if deg_pooled.get(t, 0) == 0]
if null_tissues:
    print("\nTissues that passed quality control and were analysed but returned "
          "no significant genes in the pooled contrast (retained and reported "
          "with zero counts, not excluded):")
    print("  " + ", ".join(null_tissues))

print("\nSamples excluded, by stage:")
for stage, n in sorted(Counter(
        s for t in removed_stage for s, c in removed_stage[t].items()
        for _ in range(c)).items(), key=lambda kv: -kv[1]):
    print(f"  {stage}: {n}")
print("Per-sample reasons are in Data S2; per-sample QC metrics in Data S1.")
