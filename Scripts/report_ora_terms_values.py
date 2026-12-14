#!/usr/bin/env python3
"""Keyed ORA terms and leading-edge genes (Figure 3) for the manuscript.

The two specificity paragraphs of the Results name GO terms and the genes
carrying them. Until now both were typed by hand, and the 2026-12-07 ORA re-run
showed what that costs: the potassium-channel, pyrimidine-catabolism,
mRNA-stability and protein-hormone-receptor terms the text described were no
longer returned at all, while terms the text did not mention had appeared. The
sentences read fluently and described an analysis that no longer existed.

This emitter keys what the tables actually contain, per cell-type cluster or
tissue and per direction, so those sentences are generated and a term that
disappears stops the render instead of surviving in the prose.

    Analysis/ORA_cellCluster{,_up,_down}_Space.csv   cluster-specific genes
    Analysis/ORA_tissue{,_up,_down}_Space.csv        tissue-specific genes

For each direction and group it emits the term names, the union of the
leading-edge genes over that group's terms, and the first term with its genes
(the tables are written in significance order, so the first term is the
strongest). Gene names are the official symbols clusterProfiler writes; see
Scripts/Functions/map_symbols.R for why they can differ from the symbols in
the specificity tables.

Reads six small CSVs. Safe over the mount.

Usage, from the pipeline root:
    python3 -I Scripts/report_ora_terms_values.py
    python3 -I Scripts/report_ora_terms_values.py \\
        --values-tsv Paper_Numbers/values/ora_terms.tsv
"""

import csv
import os
import re
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "Functions"))
from paper_values import PaperValues  # noqa: E402

SCOPES = {
    "cluster": "ORA_cellCluster",
    "tissue": "ORA_tissue",
}
DIRECTIONS = {
    "all": "",
    "up": "_up",
    "down": "_down",
}

def slug(name):
    """'Stem/Progenitor cell' -> 'stemprogenitorcell'."""
    return re.sub(r"[^a-z0-9]", "", name.lower())

def group_of(row):
    return row.get("tissue") or row.get("group") or ""

def read(path):
    if not os.path.exists(path):
        sys.exit(f"missing {path} -- run perform_ora_space first")
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))

def main():
    out = None
    if "--values-tsv" in sys.argv:
        out = sys.argv[sys.argv.index("--values-tsv") + 1]

    pv = PaperValues()
    for scope, stem in SCOPES.items():
        for direction, suffix in DIRECTIONS.items():
            path = f"Analysis/{stem}{suffix}_Space.csv"
            rows = read(path)

            ordered_groups = []
            per_group = {}
            for row in rows:
                group = group_of(row)
                if not group:
                    continue
                if group not in per_group:
                    per_group[group] = []
                    ordered_groups.append(group)
                per_group[group].append(
                    (row.get("Description", ""), row.get("geneID", "")))

            prefix = f"ora_{scope}_{direction}"
            pv.add(f"{prefix}_groups", ordered_groups, path,
                   f"{scope}s with at least one enriched term, {direction}")

            print(f"\n=== {path} ===")
            for group in ordered_groups:
                items = per_group[group]
                terms = [t for t, _g in items]
                union, seen = [], set()
                for _t, gene_field in items:
                    for gene in gene_field.split("/"):
                        if gene and gene not in seen:
                            seen.add(gene)
                            union.append(gene)
                top_term, top_genes = items[0]
                key = f"{prefix}_{slug(group)}"
                pv.add(f"{key}_terms", terms, path,
                       f"GO terms enriched in {group} ({direction})")
                pv.add(f"{key}_genes", union, path,
                       f"leading-edge genes over those terms, {group} ({direction})")
                pv.add(f"{key}_top_term", top_term, path,
                       f"most significant term, {group} ({direction})")
                pv.add(f"{key}_top_genes",
                       [g for g in top_genes.split("/") if g], path,
                       f"leading-edge genes of that term, {group} ({direction})")
                print(f"  [{group}] {len(terms)} terms, {len(union)} genes")
                print(f"      top: {top_term} ({top_genes[:70]})")

    if out:
        os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
        pv.write(out)
        print(f"\nwrote {out}")
    return 0

if __name__ == "__main__":
    sys.exit(main())
