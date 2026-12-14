#!/usr/bin/env python3
"""Split the existing cell-type PVCA table into the per-tissue files the new rules expect.

`rule getQPCA_celltype` and `rule aggregate_QPCA_celltype` replace a
Results/QPCA_Celltype_Tissue.csv that was built once by hand and then left outside
the DAG. Adding them without this step would make snakemake recompute all 23
tissues, which is hours of work for rows that are still valid.

So the existing table is split into Results/<Tissue>/QPCA_celltype_values.csv, one
per tissue, EXCEPT where the tissue's annotated object is newer than the table. A
newer object means the rows were computed from data that has since changed, so
those are deliberately not seeded and snakemake recomputes them. After the
Myeloid_Cerebellum relabelling that is exactly the one tissue whose rows are
invalid, and this rule finds it without being told.

The seeded values are the May computation. That is what the table already held, so
nothing is being asserted that was not already in use -- but the mixture of dates
is real and is reported, not hidden. If you would rather have one consistent
computation, delete the seeded files and let every tissue rebuild.

    python3 -I Scripts/seed_celltype_pvca_from_table.py          # dry run
    python3 -I Scripts/seed_celltype_pvca_from_table.py --apply
"""

import csv
import os
import sys
from collections import defaultdict

TABLE = "Results/QPCA_Celltype_Tissue.csv"
PER_TISSUE = os.path.join("Results", "%s", "QPCA_celltype_values.csv")
FIELDS = ["tissue", "celltype", "age", "group"]

DATA_ROOTS = [
    "/local/s8frgran/Space_Mice_SingleCell/data/data",
    "/home/friederike/Mounts/core4/local/s8frgran/Space_Mice_SingleCell/data/data",
]

TISSUES = [
    "BAT", "Blood", "Bone", "Diaphragm", "Eye", "GAT", "Heart_Atria",
    "Heart_Ventricles", "Large_Intestine", "Limb_Muscle", "Lung", "Marrow",
    "MAT", "Myeloid_Cerebellum", "Myeloid_Forebrain", "Myeloid_Hippocampus",
    "Non-myeloid_Hippocampus", "Non-myeloid_Cerebellum", "Non-myeloid_Forebrain",
    "Pancreas", "SCAT", "Skeletal_Stem_Cells", "Liver",
]

def object_mtime(tissue):
    for root in DATA_ROOTS:
        p = os.path.join(root, tissue, "AnnotatedObject_cleaned_wAgeGroup.rds")
        if os.path.exists(p):
            return os.path.getmtime(p), p
    return None, None

def main():
    apply_changes = "--apply" in sys.argv
    if not os.path.exists(TABLE):
        sys.exit("missing %s" % TABLE)

    table_mtime = os.path.getmtime(TABLE)
    by_tissue = defaultdict(list)
    with open(TABLE, newline="") as fh:
        for r in csv.DictReader(fh):
            by_tissue[r["tissue"]].append({k: r[k] for k in FIELDS})

    print("table : %s  (%d rows, %d tissues)"
          % (TABLE, sum(len(v) for v in by_tissue.values()), len(by_tissue)))
    print("mode  : %s\n" % ("APPLY" if apply_changes else "dry run"))

    seeded, recompute, missing = [], [], []
    for tissue in TISSUES:
        rows = by_tissue.get(tissue, [])
        mtime, path = object_mtime(tissue)

        if mtime is None:
            missing.append(tissue)
            print("  %-26s object not reachable -- skipped" % tissue)
            continue
        if mtime > table_mtime:
            recompute.append(tissue)
            print("  %-26s object is NEWER than the table -- left for snakemake" % tissue)
            continue
        if not rows:
            recompute.append(tissue)
            print("  %-26s no rows in the table -- left for snakemake" % tissue)
            continue

        out = PER_TISSUE % tissue
        seeded.append(tissue)
        print("  %-26s %3d cell types -> %s" % (tissue, len(rows), out))
        if apply_changes:
            os.makedirs(os.path.dirname(out), exist_ok=True)
            with open(out, "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=FIELDS)
                w.writeheader()
                w.writerows(rows)

    print("\nseeded: %d | to be recomputed by snakemake: %d%s"
          % (len(seeded), len(recompute),
             " | object unreachable: %d" % len(missing) if missing else ""))
    if recompute:
        print("  recompute: %s" % ", ".join(recompute))
    if missing:
        print("  unreachable (run this on the server): %s" % ", ".join(missing))

    if not apply_changes:
        print("\nDry run. Re-run with --apply to write the per-tissue files.")
        return

    print("\nNow run:")
    print("  snakemake --cores <n> Results/QPCA_Celltype_Tissue.csv")
    print("which will recompute %s and rebuild the aggregate."
          % (", ".join(recompute) if recompute else "nothing"))

if __name__ == "__main__":
    main()
