#!/usr/bin/env python3
"""Regenerate Data S1, the per-sample overview of every collected sample.

The published DataS1_SampleOverview.csv was a plain concatenation of the 23
data/precomputed/sample_qc_stats__<Tissue>.csv files. Two of those files
(Liver, Myeloid_Forebrain) are empty, so the table covered 165 samples in 21
tissues and silently omitted both tissues -- while the manuscript reports 177
retained samples across 23 tissues. It also carried no group or age column and
inherited a tissue-name typo ("Non-meyloid_Hippocampus").

Reviewer 1 (round 2, major 5) asked for a clear account of which samples were
collected, which failed QC and which entered the analysis. This builds that
account from the three sources that actually know, rather than from one of them:

  Analysis/cell_counts_per_sample.csv   what entered the analysis (177)
  SupplementaryTables/DataS2_...csv     what was removed, with reason (55)
  data/precomputed/sample_qc_...   per-sample QC metrics (165)

QC metrics are left empty where the preprocessing step wrote no row, rather than
dropping the sample, so a missing metric is visible instead of a missing sample.

The script reports any sample the three sources disagree about instead of
picking a winner. Those rows are a bookkeeping question for the authors, not
something a script should decide.

Output: SupplementaryTables/DataS1_SampleOverview.csv

Run from the project root (reads only small CSVs, no Seurat objects):
    python3 -I Scripts/build_datas1_sample_overview.py
"""

import csv
import glob
import os
import re
import sys

CELL_COUNTS = "Analysis/cell_counts_per_sample.csv"
DATA_S2 = "SupplementaryTables/DataS2_SampleRemoval.csv"
QC_GLOB = "data/precomputed/sample_qc_stats__*.csv"
DST = "SupplementaryTables/DataS1_SampleOverview.csv"

KNOWN_EMPTY_QC = {"Liver", "Myeloid_Forebrain"}

TISSUE_FIXES = {"Non-meyloid_Hippocampus": "Non-myeloid_Hippocampus"}
MISSPELLING = "Non-meyloid"

QC_FIELDS = ["contamination_pct", "n_cells_before_qc", "n_cells_final",
             "doublet_rate_pct", "median_nCount", "median_nFeature",
             "median_pct_mt"]

MOUSE_RE = re.compile(r"Mouse_(\d+)")
POOL_RE = re.compile(r"Pool_(\d+)")

def fix_tissue(name):
    return TISSUE_FIXES.get(name, name)

def age_at_launch(sample):
    """Age group in months at launch, from the mouse number within a pool.

    Verified against all 177 retained samples: odd mouse numbers are the young
    arm (3 months at launch, recorded internally as 4, which is age at
    dissection) and even numbers the mature arm (8 at launch, 9 internally).
    """
    m = MOUSE_RE.search(sample)
    if not m:
        return ""
    return 3 if int(m.group(1)) % 2 == 1 else 8

def first(pattern, sample):
    m = pattern.search(sample)
    return m.group(1) if m else ""

def load_qc():
    """Per-sample QC metrics, keyed by sample ID."""
    qc, empty = {}, []
    for path in sorted(glob.glob(QC_GLOB)):
        tissue = os.path.basename(path)[len("sample_qc_stats__"):-len(".csv")]
        rows = 0
        with open(path, newline="") as fh:
            for r in csv.DictReader(fh):
                if not r.get("sample"):
                    continue
                qc[r["sample"]] = r
                rows += 1
        if rows == 0:
            empty.append(tissue)
    return qc, empty

def main():
    for path in (CELL_COUNTS, DATA_S2):
        if not os.path.exists(path):
            sys.exit("missing input: %s\n(run build_datas2_sample_removal.py first)" % path)

    retained = {r["sample"]: r for r in csv.DictReader(open(CELL_COUNTS, newline=""))}
    removed = {r["sample"]: r for r in csv.DictReader(open(DATA_S2, newline=""))}
    qc, empty_tissues = load_qc()

    declared_removed_but_analysed = sorted(set(removed) & set(retained))
    preprocessed_but_unaccounted = sorted(set(qc) - set(retained) - set(removed))

    out = []

    for sample, r in retained.items():
        q = qc.get(sample, {})
        row = {
            "sample": sample,
            "tissue": fix_tissue(r["tissue"]),
            "group": r["group"],
            "age_at_launch_months": age_at_launch(sample),
            "pool": first(POOL_RE, sample),
            "entered_analysis": "TRUE",
            "n_cells_analysis": r["n_cells"],
            "exclusion_stage": "",
            "exclusion_reason": "",
        }
        for f in QC_FIELDS:
            row[f] = q.get(f, "")
        row["source_conflict"] = ("listed in Data S2 as removed"
                                  if sample in removed else "")
        out.append(row)

    for sample, r in removed.items():
        if sample in retained:
            continue
        q = qc.get(sample, {})
        row = {
            "sample": sample,
            "tissue": fix_tissue(r["tissue"]),
            "group": r["group"],
            "age_at_launch_months": r["age_at_launch_months"],
            "pool": r["pool"],
            "entered_analysis": "FALSE",
            "n_cells_analysis": "",
            "exclusion_stage": r["stage"],
            "exclusion_reason": r["exclusion_reason"],
            "source_conflict": "",
        }
        for f in QC_FIELDS:
            row[f] = q.get(f, "")
        out.append(row)

    for sample in preprocessed_but_unaccounted:
        q = qc[sample]
        row = {
            "sample": sample,
            "tissue": fix_tissue(q.get("tissue", "")),
            "group": "HC" if "-HC_" in sample or "_HC_" in sample else "LAR",
            "age_at_launch_months": age_at_launch(sample),
            "pool": first(POOL_RE, sample),
            "entered_analysis": "FALSE",
            "n_cells_analysis": "",
            "exclusion_stage": "",
            "exclusion_reason": "",
            "source_conflict": "preprocessed but absent from the analysed set "
                               "and undocumented in Data S2",
        }
        for f in QC_FIELDS:
            row[f] = q.get(f, "")
        out.append(row)

    out.sort(key=lambda r: (r["tissue"], r["sample"]))

    fields = (["sample", "tissue", "group", "age_at_launch_months", "pool",
               "entered_analysis", "n_cells_analysis",
               "exclusion_stage", "exclusion_reason"]
              + QC_FIELDS + ["source_conflict"])
    os.makedirs(os.path.dirname(DST), exist_ok=True)
    with open(DST, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(out)

    n_in = sum(1 for r in out if r["entered_analysis"] == "TRUE")
    n_out = len(out) - n_in
    tissues = {r["tissue"] for r in out}
    no_qc = [r for r in out if not r["n_cells_final"]]

    print("wrote %s" % DST)
    print("  samples:  %d  (%d entered the analysis, %d did not)" % (len(out), n_in, n_out))
    print("  tissues:  %d" % len(tissues))
    print("  without QC metrics: %d" % len(no_qc))
    if empty_tissues:
        known = [t for t in empty_tissues if t in KNOWN_EMPTY_QC]
        novel = [t for t in empty_tissues if t not in KNOWN_EMPTY_QC]
        print("  empty sample_qc_stats.csv: %s%s"
              % (", ".join(known) + " (known)" if known else "",
                 "  NEW: " + ", ".join(novel) if novel else ""))

    misspelt = [r["sample"] for r in out if MISSPELLING in r["sample"]]
    if misspelt:
        print("\n  NOTE: %d sample ID(s) spell the tissue %r; the tissue column is"
              % (len(misspelt), MISSPELLING))
        print("  corrected but the IDs are left verbatim, since they must match the"
              " raw data\n  and any deposit. Decide once whether to rename everywhere"
              " or keep as is.")

    if declared_removed_but_analysed or preprocessed_but_unaccounted:
        print("\n  SOURCE CONFLICTS -- resolve before submission:")
        for s in declared_removed_but_analysed:
            print("    %s" % s)
            print("      Data S2 says removed (%s); contributes %s cells to the analysis"
                  % (removed[s]["stage"], retained[s]["n_cells"]))
        for s in preprocessed_but_unaccounted:
            print("    %s" % s)
            print("      preprocessed (%s cells) but in neither the analysed set nor Data S2"
                  % qc[s].get("n_cells_final", "?"))
        print("    NOTE: these two offset each other, so the 177 + 55 = 232 total")
        print("    is correct only by coincidence; the composition is not.")

if __name__ == "__main__":
    main()
