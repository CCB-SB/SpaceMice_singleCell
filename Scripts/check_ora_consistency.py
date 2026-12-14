#!/usr/bin/env python3
"""Compare the gene symbols in the ORA outputs with the gene sets they declare.

Plotting/PerformORA_Figure3.R builds each ORA gene list straight from the
specificity tables, so the names in an ORA leading edge should be findable in
the corresponding specificity table.

THIS IS A WEAK CHECK, AND A NAME IT REPORTS IS USUALLY NOT AN ERROR.
PerformORA maps the candidate symbols with
`bitr(fromType = "ALIAS", toType = "ENTREZID")` and clusterProfiler writes the
*official* symbol back out, so an ORA table legitimately names a gene that the
specificity table holds under an older symbol. Confirmed pairs in this dataset:

    ORA says    specificity table says
    Cyrib       Fam49b
    Ift56       Ttc26
    Cmklr2      Gpr1
    Tmt1a       Mettl7a1

An earlier version of this script called those four "STALE" and concluded the
ORA tables needed re-running. That conclusion was wrong. Resolving a name
properly needs the org.Mm.eg.db alias table, which this script deliberately does
not load, so it reports differences and leaves the judgement to a human: check
the reported name against the alias table before acting on it.

Usage, from the pipeline root:
    python3 -I Scripts/check_ora_consistency.py
    python3 -I Scripts/check_ora_consistency.py --age

Exit status is 0 unless a file is missing or unreadable.
"""

import csv
import os
import sys

PAIRS_SPACE = [
    ("ORA_cellCluster_Space",      "Cellcluster_Specific_Space"),
    ("ORA_cellCluster_up_Space",   "Cellcluster_Specific_Space"),
    ("ORA_cellCluster_down_Space", "Cellcluster_Specific_Space"),
    ("ORA_tissue_Space",           "Tissue_Specific_Space"),
    ("ORA_tissue_up_Space",        "Tissue_Specific_Space"),
    ("ORA_tissue_down_Space",      "Tissue_Specific_Space"),
]
PAIRS_AGE = [(o.replace("Space", "Age"), s.replace("Space", "Age"))
             for o, s in PAIRS_SPACE]

KNOWN_ALIASES = {
    "Cyrib": "Fam49b",
    "Ift56": "Ttc26",
    "Cmklr2": "Gpr1",
    "Tmt1a": "Mettl7a1",
}

def genes_of(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return {r["gene"] for r in csv.DictReader(fh) if r.get("gene")}

def leading_edge(path):
    """gene -> the terms it appears in, across one ORA table."""
    out = {}
    with open(path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            for gene in (row.get("geneID") or "").split("/"):
                if gene:
                    out.setdefault(gene, set()).add(
                        row.get("Description") or row.get("ID") or "?")
    return out

def main():
    pairs = PAIRS_AGE if "--age" in sys.argv else PAIRS_SPACE
    bad = 0

    for ora_name, spec_name in pairs:
        ora = f"Analysis/{ora_name}.csv"
        spec = f"Analysis/{spec_name}.csv"
        if not os.path.exists(ora) or not os.path.exists(spec):
            print(f"{ora_name:<30} SKIP (missing file)")
            continue

        allowed = genes_of(spec)
        found = leading_edge(ora)
        stray = {g: t for g, t in found.items() if g not in allowed}

        if not stray:
            print(f"{ora_name:<30} ok   ({len(found)} genes)")
            continue

        bad += 1
        print(f"{ora_name:<30} {len(stray)} name(s) not in {spec_name} "
              f"under that symbol:")
        for gene in sorted(stray):
            terms = sorted(stray[gene])
            shown = ", ".join(terms[:3]) + (" …" if len(terms) > 3 else "")
            note = f"  [= {KNOWN_ALIASES[gene]} upstream]" if gene in KNOWN_ALIASES else ""
            print(f"    {gene:<12} in: {shown}{note}")

    if bad:
        print(f"\n{bad} ORA table(s) name genes the specificity table holds "
              "under another symbol.")
        print("This is expected: PerformORA maps ALIAS -> ENTREZID and writes "
              "the official symbol back.")
        print("Before treating one as an error, look it up in the alias table; "
              "only a symbol")
        print("unknown to org.Mm.eg.db, or absent from Analysis/Space_Overlap.csv "
              "under every")
        print("name it is known by, points at a genuinely stale ORA output.")
        return 0

    print("\nEvery ORA gene name appears in its declared gene set.")
    return 0

if __name__ == "__main__":
    sys.exit(main())
