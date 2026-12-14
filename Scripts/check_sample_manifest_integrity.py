#!/usr/bin/env python3
"""Check, for every tissue, that the analysed samples are the ones that exist.

Motivated by Myeloid_Cerebellum, where three independent sources agree that
HC_1_10-Mouse_1-Pool_4 has no cellranger output and LAR_1_7-Mouse_4-Pool_1 does,
while the analysed object contains the opposite pair. A sample carrying the wrong
name carries the wrong condition and age with it, so this has to be ruled out
tissue by tissue rather than fixed once for the tissue that happened to be noticed.

For each tissue it compares three sets:

  manifest   data/<Tissue>_sample_information.csv        what we intended to load
  on disk    the `paths` column, tested with os.path.isdir  what cellranger produced
  analysed   Analysis/cell_counts_per_sample.csv          what reached the results

and reports every disagreement. Two patterns are called out by name:

  * a manifest row whose path does not exist but whose sample IS in the analysed
    set -- cells were attributed to a sample that produced no cellranger output;
  * a manifest row whose path exists but whose sample is NOT analysed -- data
    that should be in the results is missing.

It also flags the case where the analysed set is exactly the manifest's first N
names while a different N paths exist on disk, which is the signature of names
being applied positionally to a list that dropped its missing entries.

MUST BE RUN ON THE SERVER: the manifests and the cellranger directories are not
in the analysis checkout. Reads directory listings only, loads no objects.

    python3 -I Scripts/check_sample_manifest_integrity.py
"""

import csv
import os
import sys

CELL_COUNTS = "Analysis/cell_counts_per_sample.csv"
MANIFEST = os.path.join("data", "%s_sample_information.csv")

TISSUES = [
    "BAT", "Blood", "Bone", "Diaphragm", "Eye", "GAT", "Heart_Atria",
    "Heart_Ventricles", "Large_Intestine", "Limb_Muscle", "Lung", "Marrow",
    "MAT", "Myeloid_Cerebellum", "Myeloid_Forebrain", "Myeloid_Hippocampus",
    "Non-myeloid_Hippocampus", "Non-myeloid_Cerebellum", "Non-myeloid_Forebrain",
    "Pancreas", "SCAT", "Skeletal_Stem_Cells", "Liver",
]

def load_analysed():
    by_tissue = {}
    with open(CELL_COUNTS, newline="") as fh:
        for r in csv.DictReader(fh):
            by_tissue.setdefault(r["tissue"], set()).add(r["sample"])
    return by_tissue

def load_manifest(tissue):
    """Return [(sample, path, path_exists)] in manifest order, or None."""
    path = MANIFEST % tissue
    if not os.path.exists(path):
        return None
    rows = []
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            sample = (r.get("sample") or "").strip()
            p = (r.get("paths") or "").strip()
            if sample:
                rows.append((sample, p, bool(p) and os.path.isdir(p)))
    return rows

def main():
    if not os.path.exists(CELL_COUNTS):
        sys.exit("missing %s -- run from the project root" % CELL_COUNTS)

    analysed_by_tissue = load_analysed()
    missing_manifests, problems, clean = [], [], []

    for tissue in TISSUES:
        manifest = load_manifest(tissue)
        if manifest is None:
            missing_manifests.append(tissue)
            continue

        analysed = analysed_by_tissue.get(tissue, set())
        names = [s for s, _, _ in manifest]
        on_disk = {s for s, _, ok in manifest if ok}

        phantom = sorted(s for s, _, ok in manifest if not ok and s in analysed)
        dropped = sorted(s for s in on_disk if s not in analysed)
        unknown = sorted(analysed - set(names))

        shifted = (
            len(analysed) > 0
            and analysed == set(names[:len(analysed)])
            and on_disk != analysed
        )

        if phantom or dropped or unknown:
            problems.append((tissue, manifest, analysed, phantom, dropped, unknown, shifted))
        else:
            clean.append(tissue)

    print("tissues checked : %d" % (len(TISSUES) - len(missing_manifests)))
    print("consistent      : %d" % len(clean))
    print("with problems   : %d" % len(problems))
    if missing_manifests:
        print("manifest not found (expected when run off the server): %s"
              % ", ".join(missing_manifests))

    for tissue, manifest, analysed, phantom, dropped, unknown, shifted in problems:
        print("\n" + "=" * 68)
        print(tissue)
        print("  manifest rows %d | paths present %d | analysed %d"
              % (len(manifest),
                 sum(1 for _, _, ok in manifest if ok),
                 len(analysed)))
        if shifted:
            print("  !! the analysed names are exactly the manifest's first %d entries,"
                  % len(analysed))
            print("     but a different set of paths exists on disk. Consistent with")
            print("     names being applied by position to a list that dropped entries.")
        for s in phantom:
            print("  PHANTOM  %s" % s)
            print("           in the analysed set, but its cellranger path does not exist")
        for s in dropped:
            print("  DROPPED  %s" % s)
            print("           cellranger output exists, but absent from the analysed set")
        for s in unknown:
            print("  UNKNOWN  %s" % s)
            print("           analysed but not listed in the manifest")

        print("  manifest order (sample -> path exists?):")
        for i, (s, _, ok) in enumerate(manifest, 1):
            mark = "ok " if ok else "MISSING"
            seen = "analysed" if s in analysed else "        "
            print("    %2d. %-7s %-8s %s" % (i, mark, seen, s))

    if problems:
        print("\n%d tissue(s) need resolving before submission." % len(problems))
        sys.exit(1)

if __name__ == "__main__":
    main()
