#!/usr/bin/env python3
"""Figure 3 specificity numbers on the pooled donor-level contrast."""
import csv
import glob
import os
from collections import Counter, defaultdict

pooled_genes = set()
for path in glob.glob("Results/*/DEGs/"
                      "de_limma-voom_for_CellOntology_Name_FCandP_filtered.csv"):
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            if r["contrast"] == "HCvsLAR" and r["subset_group"] == "":
                pooled_genes.add(r["gene"])
print(f"Unique genes differentially expressed in the pooled contrast: {len(pooled_genes)}")

FILES = [
    ("cell type-specific", "Analysis/Celltype_Specific_Space.csv"),
    ("cell cluster-specific", "Analysis/Cellcluster_Specific_Space.csv"),
    ("tissue-specific", "Analysis/Tissue_Specific_Space.csv"),
]

for label, path in FILES:
    rows = []
    with open(path, newline="") as fh:
        rows = [r for r in csv.DictReader(fh)
                if r["contrast"] == "HCvsLAR" and r["subset_group"] == ""]
    genes = {r["gene"] for r in rows}
    print(f"\n## {label}: {len(genes)} genes, {len(rows)} gene x cell-type rows")

    by_tissue = Counter(r["Tissue"] for r in rows)
    gene_tissue = defaultdict(set)
    for r in rows:
        gene_tissue[r["gene"]].add(r["Tissue"])
    tissue_gene_counts = Counter()
    for g, ts in gene_tissue.items():
        for t in ts:
            tissue_gene_counts[t] += 1
    print("  genes per tissue:", tissue_gene_counts.most_common(12))

    by_cluster = Counter()
    gene_cluster = defaultdict(set)
    for r in rows:
        gene_cluster[r["gene"]].add(r.get("celltype_overview1", ""))
    for g, cs in gene_cluster.items():
        for c in cs:
            by_cluster[c] += 1
    print("  genes per Cell Ontology group:", by_cluster.most_common(10))

    signs = defaultdict(set)
    for r in rows:
        signs[r["gene"]].add(1 if float(r["avg_log2FC"]) > 0 else -1)
    coherent = sum(1 for g, s in signs.items() if len(s) == 1)
    print(f"  coherent in direction across all its calls: {coherent}/{len(signs)} "
          f"({coherent / len(signs):.0%})")

ct_specific = Counter()
with open("Analysis/Celltype_Specific_Space.csv", newline="") as fh:
    for r in csv.DictReader(fh):
        if r["contrast"] == "HCvsLAR" and r["subset_group"] == "":
            ct_specific[(r["Tissue"], r["celltype"])] += 1
ct_all = Counter()
for path in glob.glob("Results/*/DEGs/"
                      "de_limma-voom_for_CellOntology_Name_FCandP_filtered.csv"):
    tissue = path.split(os.sep)[1]
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            if r["contrast"] == "HCvsLAR" and r["subset_group"] == "":
                ct_all[(tissue, r["celltype"])] += 1
print("\n## Fig. 3F: cell types with >22% cell type-specific DEGs and <30 such genes")
for key, n in sorted(ct_specific.items(), key=lambda kv: -kv[1]):
    tot = ct_all.get(key, 0)
    if tot and n / tot > 0.22 and n < 30:
        print(f"  {key[1]} ({key[0]}): {n}/{tot} = {n / tot:.0%}")
