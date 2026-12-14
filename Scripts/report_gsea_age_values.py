#!/usr/bin/env python3
"""Keyed GSEA numbers for the two age contrasts, for the manuscript.

The pathway paragraph of the age section quoted a mid-run snapshot: the
stat-ranked GSEA tables were still being written when it was drafted and the
counts moved by up to 50% within ten minutes. This emitter replaces every one
of those literals with a value read from the finished tables.

WHAT IT READS

    Results/*/Pathways/pathways_limma-voom_for_*_preranked_stat_go_all.csv

one row per tissue x cell type x GO term, written by the preranked GSEA on the
*signed moderated t* of the donor-level pseudobulk fit (the ranking reviewer R
asked for). About 190 MB streamed in total -- run it on the server.

    comparison column        manuscript name
    group_4vsgroup_9__HC     AGE   age difference in ground controls
    group_4vsgroup_9__LAR    AGS   age difference in flight animals

A "call" is one (tissue, cell type, term) row at FDR < 0.05. A term's "breadth"
is the number of cell types it is called in. Breadth reflects detection power
as much as effect size and is not a measure of effect.

DIRECTION. `direction` is the sign of the NES, and the rank score is limma's
moderated t for the contrast group_4 - group_9, so "up" means higher in the
YOUNGER group. This follows the contrast's construction, not an inspection of
the data; if the contrast is ever rebuilt the other way round, every direction
sentence in this paragraph flips.

IMMUNE TERMS are identified by keyword match on the GO term name (IMMUNE_KEYWORDS
below). There is no immune branch of GO to select instead, so this is a
definition, not a lookup, and it belongs in the Methods. The list was checked
against the paragraph's original numbers: on the tables as they stood on
2026-12-07 it reproduces 81 distinct terms and 20 up / 72 down in AGE, against
the 79 and 21/69 the draft quoted from the older tables.

Usage, from the pipeline root:
    python3 -I Scripts/report_gsea_age_values.py
    python3 -I Scripts/report_gsea_age_values.py --values-tsv Paper_Numbers/values/gsea_age.tsv
"""

import collections
import csv
import glob
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "Functions"))
from paper_values import PaperValues  # noqa: E402

PATTERN = "Results/*/Pathways/pathways_limma-voom_for_*_preranked_stat_go_all.csv"
SRC = PATTERN
FDR = 0.05

CONTRASTS = {
    "group_4vsgroup_9__HC": "age",
    "group_4vsgroup_9__LAR": "ags",
}

RIBOSOMAL_KEYWORDS = ("RIBOSOM", "TRANSLATION", "POLYSOM")

IMMUNE_KEYWORDS = (
    "IMMUNE", "LEUKOCYTE", "LYMPHOCYTE", "T_CELL", "B_CELL", "INTERLEUKIN",
    "INTERFERON", "CYTOKINE", "CHEMOKINE", "ANTIGEN", "COMPLEMENT",
    "INFLAMMATORY", "PHAGOCYT", "MHC", "TOLL_LIKE", "NEUTROPHIL",
    "MACROPHAGE", "MYELOID", "GRANULOCYTE", "IMMUNOGLOBULIN",
)

LIPID_KEYWORDS = ("LIPID", "FATTY_ACID")

NAMED_TERMS = {
    "age": {
        "gsea_age_respiratory_chain_breadth": "GOCC_RESPIRATORY_CHAIN_COMPLEX",
        "gsea_age_oxphos_breadth": "GOBP_OXIDATIVE_PHOSPHORYLATION",
    },
    "ags": {
        "gsea_ags_myoblast_fusion_breadth": "GOBP_MYOBLAST_FUSION",
        "gsea_ags_myotube_diff_breadth": "GOBP_MYOTUBE_DIFFERENTIATION",
    },
}

N_TOP = 4
N_IMMUNE_TOP = 3

def label(term):
    """GOBP_CYTOSOLIC_RIBOSOME -> 'cytosolic ribosome'."""
    body = term.split("_", 1)[1] if "_" in term else term
    return body.replace("_", " ").lower()

def matches(term, keywords):
    return any(k in term for k in keywords)

def read_calls():
    """Significant calls per contrast: (tissue, celltype, term, direction)."""
    files = sorted(glob.glob(PATTERN))
    if not files:
        sys.exit(f"no GSEA tables matched {PATTERN!r} -- run from the pipeline root")
    calls = collections.defaultdict(list)
    for path in files:
        tissue = path.split(os.sep)[1]
        with open(path, newline="") as handle:
            for row in csv.DictReader(handle):
                slot = CONTRASTS.get(row["comparison"])
                if slot is None:
                    continue
                try:
                    q = float(row["fdr q-val"])
                except (TypeError, ValueError):
                    continue
                if q < FDR:
                    calls[slot].append(
                        (tissue, row["celltype"], row["term"], row["direction"]))
    print(f"read {len(files)} GSEA tables")
    return calls

def summarise(pv, slot, rows):
    name = {"age": "AGE", "ags": "AGS"}[slot]
    note_src = f"preranked GSEA on the signed moderated t, {name}, FDR < {FDR}"

    breadth = collections.Counter(term for _, _, term, _ in rows)
    units = {(tissue, ct) for tissue, ct, _, _ in rows}

    pv.add(f"gsea_{slot}_calls", len(rows), SRC, note_src)
    pv.add(f"gsea_{slot}_terms", len(breadth), SRC,
           f"distinct GO terms called at least once, {name}")
    pv.add(f"gsea_{slot}_units", len(units), SRC,
           f"tissue x cell-type units with at least one call, {name}")

    top = breadth.most_common(N_TOP)
    pv.add(f"gsea_{slot}_top_terms", [label(t) for t, _ in top], SRC,
           f"broadest terms in {name}, descending")
    pv.add(f"gsea_{slot}_top_breadth", [n for _, n in top], SRC,
           f"cell types each broadest term is called in, {name}")
    pv.add(f"gsea_{slot}_top_ribosomal_n",
           sum(1 for t, _ in top if matches(t, RIBOSOMAL_KEYWORDS)), SRC,
           f"how many of the {N_TOP} broadest terms are ribosome/translation terms, {name}")
    pv.add(f"gsea_{slot}_max_breadth", top[0][1] if top else 0, SRC,
           f"breadth of the single broadest term, {name}")

    for key, term in NAMED_TERMS[slot].items():
        pv.add(key, breadth.get(term, 0), SRC,
               f"{label(term)}, cell types called in, {name}")

    summary = {}
    immune_top = []
    for tag, keywords in (("immune", IMMUNE_KEYWORDS), ("lipid", LIPID_KEYWORDS)):
        hits = [r for r in rows if matches(r[2], keywords)]
        hit_breadth = collections.Counter(term for _, _, term, _ in hits)
        up = sum(1 for r in hits if r[3] == "up")
        down = sum(1 for r in hits if r[3] == "down")
        summary[tag] = (len(hit_breadth), up, down)
        pv.add(f"gsea_{slot}_{tag}_terms", len(hit_breadth), SRC,
               f"distinct {tag} terms (keyword definition, see the script), {name}")
        pv.add(f"gsea_{slot}_{tag}_up", up, SRC,
               f"{tag} calls higher in the younger group, {name}")
        pv.add(f"gsea_{slot}_{tag}_down", down, SRC,
               f"{tag} calls lower in the younger group, {name}")
        if tag == "immune" and hit_breadth:
            immune_top = hit_breadth.most_common(N_IMMUNE_TOP)
            pv.add(f"gsea_{slot}_immune_top_terms",
                   [label(t) for t, _ in immune_top], SRC,
                   f"broadest immune terms in {name}, descending")
            pv.add(f"gsea_{slot}_immune_top_breadths",
                   [b for _, b in immune_top], SRC,
                   f"cell types each of those immune terms is called in, {name}")
            pv.add(f"gsea_{slot}_immune_top_term", label(immune_top[0][0]), SRC,
                   f"broadest immune term, {name}")
            pv.add(f"gsea_{slot}_immune_top_breadth", immune_top[0][1], SRC,
                   f"cell types the broadest immune term is called in, {name}")

    print(f"\n=== {name} ({slot}) ===")
    print(f"  {len(rows)} calls, {len(breadth)} distinct terms, {len(units)} units")
    for term, n in top:
        print(f"    {n:>3}  {label(term)}")
    for tag, (n_terms, up, down) in summary.items():
        print(f"  {tag}: {n_terms} terms, {up} up / {down} down")
    for term, n in immune_top:
        print(f"    immune {n:>3}  {label(term)}")

def main():
    out = None
    if "--values-tsv" in sys.argv:
        out = sys.argv[sys.argv.index("--values-tsv") + 1]

    calls = read_calls()
    missing = [slot for slot in CONTRASTS.values() if not calls.get(slot)]
    if missing:
        sys.exit("no significant calls for: " + ", ".join(missing))

    pv = PaperValues()
    for slot in ("age", "ags"):
        summarise(pv, slot, calls[slot])

    if out:
        os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
        pv.write(out)
        print(f"\nwrote {out}")
    return 0

if __name__ == "__main__":
    sys.exit(main())
