#!/usr/bin/env python3
"""Identify each merge block's source cellranger sample from raw cell barcodes.

trace_cells_to_source_sample.R establishes that each sample label maps to exactly
one merge block, so no cell crossed a sample boundary, and names the blocks from
the preprocessing log by position: block k holds the k-th sample preprocessing
actually produced. That last step assumes merge order follows processing order.
The assumption is reasonable but it is an assumption, and it is the only thing
between us and a verified mapping. This checks it against the raw data.

Method. Cell barcodes survive untouched from cellranger into the Seurat object, so
each block's barcodes must appear in its source sample's filtered barcode list.
For every block we compute containment -- the fraction of its barcodes found in
each candidate sample -- using exact set intersection. No expression values are
read and no similarity measure is involved.

Why this is decisive rather than a score to interpret. A filtered barcode list
holds a few thousand of the 737,280 possible 10x barcodes, so two unrelated
samples share on the order of tens by chance: containment is ~1.0 for the true
source and under a percent for everything else. The separation comes from the size
of the barcode space, not from a tuned threshold. Individual barcodes are NOT
identifying -- the same whitelist is used in every GEM well -- so it is the set
that carries the signal. Where that separation is not seen the script reports the
tissue as inconclusive rather than naming a best guess.

Inputs: Analysis/cell_source_trace_<Tissue>.csv and the filtered barcode lists.
Loads no Seurat object, so this runs anywhere the barcode lists are reachable.

    python3 -I Scripts/confirm_blocks_by_barcode.py              # every traced tissue
    python3 -I Scripts/confirm_blocks_by_barcode.py Myeloid_Cerebellum
"""

import csv
import glob
import gzip
import os
import re
import sys
from collections import defaultdict

BARCODE_LAYOUTS = [
    "Plots_For_Paper/Plots_old_for_reference/filtered_matrix/%s/barcodes.tsv.gz",
    "/share/runs/space_mice_cellranger/results/cellranger/%s/outs/"
    "filtered_feature_bc_matrix/barcodes.tsv.gz",
]
TRACE = "Analysis/cell_source_trace_%s.csv"
TRACE_GLOB = "Analysis/cell_source_trace_*.csv"
LOG = "Plots_For_Paper/Plots_old_for_reference/Results/%s_preprocessing.log"

MIN_BEST = 0.90
MAX_RUNNER_UP = 0.25

def block_key(b):
    """Sort numeric block ids numerically; fall back to text for label grouping."""
    return (0, int(b), "") if b.isdigit() else (1, 0, b)

def tissue_variants(tissue):
    """Spellings a tissue's files may use.

    Eight samples carry "Non-meyloid_Hippocampus" in their IDs, and the log and
    barcode directories inherit it. The misspelling is part of the identifier
    upstream, so it is matched rather than corrected here.
    """
    out = [tissue]
    swapped = tissue.replace("myeloid", "meyloid")
    if swapped != tissue:
        out.append(swapped)
    return out

def candidates_from_log(tissue):
    """Every sample the manifest listed, in order, and whether it was skipped."""
    path = next((LOG % v for v in tissue_variants(tissue)
                 if os.path.exists(LOG % v)), None)
    if path is None:
        return None
    lines = open(path, errors="replace").read().splitlines()
    idx = [i for i, l in enumerate(lines) if re.match(r"^\[\d+/\d+\]", l)]
    out = []
    for n, i in enumerate(idx):
        end = idx[n + 1] if n + 1 < len(idx) else len(lines)
        name = re.sub(r"^\[\d+/\d+\]\s+(\S+).*$", r"\1", lines[i])
        out.append((name, any("SKIP" in l for l in lines[i:end])))
    return out

def load_barcodes(sample):
    for layout in BARCODE_LAYOUTS:
        path = layout % sample
        if os.path.exists(path):
            with gzip.open(path, "rt") as fh:
                return {line.strip() for line in fh if line.strip()}
    return None

def candidates_from_dirs(tissue):
    """Fallback when no log exists: every barcode list whose name starts with the tissue."""
    root = os.path.dirname(BARCODE_LAYOUTS[0] % "x")
    root = os.path.dirname(root)
    if not os.path.isdir(root):
        return []
    prefixes = tuple(v + "-" for v in tissue_variants(tissue))
    return [(d, False) for d in sorted(os.listdir(root)) if d.startswith(prefixes)]

def check_tissue(tissue, verbose=True):
    """Resolve every block of one tissue to a source sample. Returns a result dict."""
    trace_path = TRACE % tissue
    if not os.path.exists(trace_path):
        return {"tissue": tissue, "status": "no trace",
                "detail": "run trace_cells_to_source_sample.R first"}

    by_block, label_of = defaultdict(set), {}
    with open(trace_path, newline="") as fh:
        for r in csv.DictReader(fh):
            block = r["block"]
            if not block or block == "NA":
                continue
            by_block[block].add(re.sub(r"_\d+$", "", r["cell"]))
            label_of[block] = r["label"]

    grouped_by_label = False
    if not by_block:
        grouped_by_label = True
        with open(trace_path, newline="") as fh:
            for r in csv.DictReader(fh):
                by_block[r["label"]].add(re.sub(r"_\d+$", "", r["cell"]))
                label_of[r["label"]] = r["label"]
    if not by_block:
        return {"tissue": tissue, "status": "empty trace",
                "detail": "no cells in the trace file"}

    from_log = candidates_from_log(tissue) or []
    known = {name for name, _ in from_log}
    entries = from_log + [(d, False) for d, _ in candidates_from_dirs(tissue)
                          if d not in known]
    if not entries:
        return {"tissue": tissue, "status": "no candidates",
                "detail": "neither a preprocessing log nor matching barcode dirs"}

    barcodes, unreadable = {}, []
    for name, skipped in entries:
        bcs = load_barcodes(name)
        if bcs is None:
            unreadable.append((name, skipped))
        else:
            barcodes[name] = bcs

    if not barcodes:
        return {"tissue": tissue, "status": "no barcodes",
                "detail": "no barcode list readable for any candidate"}

    if verbose:
        print("\n" + "-" * 68)
        print("%s   blocks %d | candidate samples %d of %d"
              % (tissue, len(by_block), len(barcodes), len(entries)))
        for name, skipped in unreadable:
            print("    no barcode list: %s%s"
                  % (name, "  (skipped by preprocessing)" if skipped else ""))

    resolved, ambiguous = {}, []
    for block in sorted(by_block, key=block_key):
        bcs = by_block[block]
        scores = sorted(((len(bcs & s) / len(bcs), name)
                         for name, s in barcodes.items()), reverse=True)
        best = scores[0]
        runner = scores[1] if len(scores) > 1 else (0.0, "-")

        containing = [name for name, s in barcodes.items() if bcs <= s]
        if len(containing) == 1:
            resolved[block] = containing[0]
        else:
            ambiguous.append(block)
        if verbose:
            cur = label_of[block].replace(tissue + "-", "")
            mark = "" if resolved.get(block) == label_of[block] else "   <-- RELABEL"
            if block in ambiguous:
                mark = "   <-- INCONCLUSIVE"
            print("    block %-3s %6d cells  %6.1f%% -> %-42s (labelled %s)%s"
                  % (block, len(bcs), 100 * best[0],
                     best[1].replace(tissue + "-", ""), cur, mark))
            if block in ambiguous:
                n = len([1 for _, s2 in barcodes.items() if bcs <= s2])
                print("        %d samples contain ALL of this block's barcodes "
                      "(best %.1f%%, runner-up %.1f%%)"
                      % (n, 100 * best[0], 100 * runner[0]))

    wrong = [b for b, s in resolved.items() if s != label_of[b]]
    duplicated = len(set(resolved.values())) != len(resolved)

    status = "ok"
    if ambiguous:
        status = "inconclusive"
    elif duplicated:
        status = "duplicate"
    elif wrong:
        status = "mislabelled"

    return {"tissue": tissue, "status": status, "blocks": len(by_block),
            "resolved": resolved, "label_of": label_of, "wrong": wrong,
            "ambiguous": ambiguous, "duplicated": duplicated,
            "by_label": grouped_by_label}

def main():
    if len(sys.argv) > 1:
        tissues = sys.argv[1:]
    else:
        tissues = sorted(
            re.sub(r"^cell_source_trace_(.*)\.csv$", r"\1", os.path.basename(p))
            for p in glob.glob(TRACE_GLOB))
        if not tissues:
            sys.exit("no %s found -- run trace_cells_to_source_sample.R first" % TRACE_GLOB)

    results = [check_tissue(t) for t in tissues]

    print("\n" + "=" * 68)
    print("SUMMARY")
    print("  %-26s %-8s %s" % ("tissue", "blocks", "verdict"))
    for r in results:
        if r["status"] in ("no trace", "no blocks", "no candidates", "no barcodes"):
            print("  %-26s %-8s %s (%s)" % (r["tissue"], "-", r["status"], r["detail"]))
            continue
        if r["status"] == "ok":
            verdict = ("all labels correct (grouped by label, not block)"
                       if r.get("by_label") else "all labels correct")
        elif r["status"] == "mislabelled":
            verdict = "%d of %d blocks MISLABELLED" % (len(r["wrong"]), r["blocks"])
        elif r["status"] == "duplicate":
            verdict = "two blocks resolve to the same sample -- investigate"
        else:
            verdict = "inconclusive for block(s) %s" % ", ".join(r["ambiguous"])
        print("  %-26s %-8d %s" % (r["tissue"], r["blocks"], verdict))

    bad = [r for r in results if r["status"] in ("mislabelled", "duplicate")]
    unclear = [r for r in results if r["status"] == "inconclusive"]
    untested = [r for r in results
                if r["status"] in ("no trace", "no blocks", "no candidates", "no barcodes")]

    print("")
    for r in bad:
        if r["status"] != "mislabelled":
            continue
        print("%s correction map:" % r["tissue"])
        print("  %-7s %-44s %s" % ("block", "TRUE sample (by barcode)", "label currently on it"))
        for b in sorted(r["resolved"], key=block_key):
            t, cur = r["resolved"][b], r["label_of"][b]
            flag = "" if t == cur else "   <-- RELABEL"
            print("  %-7s %-44s %s%s"
                  % (b, t.replace(r["tissue"] + "-", ""),
                     cur.replace(r["tissue"] + "-", ""), flag))
        print("")

    if not bad and not unclear and not untested:
        print("Every block in every tissue resolves to the sample it is labelled as.")
        print("All sample labels are verified against raw cellranger barcodes.")
    if untested:
        print("Not tested: %s" % ", ".join(r["tissue"] for r in untested))
    if unclear:
        print("Inconclusive: %s" % ", ".join(r["tissue"] for r in unclear))

    sys.exit(1 if (bad or unclear) else 0)

if __name__ == "__main__":
    main()
