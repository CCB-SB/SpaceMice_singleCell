#!/usr/bin/env python3
"""Summarise the filtered donor-level (limma-voom) DEG tables for the manuscript.

Reads only the small *_FCandP_filtered.csv tables (~13 MB total), so this is safe
to run over the mount. Writes a markdown report to stdout.
"""
import csv
import glob
import os
import re
from collections import Counter, defaultdict

ROOT = "Results"
RIBO = re.compile(r"^(Rp[sl]|Mrp[sl])", re.IGNORECASE)
MITO = re.compile(r"^mt-", re.IGNORECASE)

CONTRASTS = {
    ("HCvsLAR", ""): "pooled",
    ("HCvsLAR", "4"): "SPY",
    ("HCvsLAR", "9"): "SPO",
    ("group_4vsgroup_9", "LAR"): "AGS",
    ("group_4vsgroup_9", "HC"): "AGE",
}

rows_by_contrast = defaultdict(list)

for path in sorted(glob.glob(os.path.join(ROOT, "*", "DEGs",
                                          "de_limma-voom_for_CellOntology_Name_FCandP_filtered.csv"))):
    tissue = path.split(os.sep)[1]
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            key = CONTRASTS.get((r["contrast"], r["subset_group"]))
            if key is None:
                continue
            rows_by_contrast[key].append((
                tissue, r["celltype"], r["gene"],
                float(r["avg_log2FC"]), float(r["p_val_adj"]),
            ))

print("# Donor-level (limma-voom) DEG summary\n")

for label in ["pooled", "SPY", "SPO", "AGS", "AGE"]:
    rows = rows_by_contrast[label]
    print(f"\n## {label} — {len(rows)} significant gene x cell-type calls\n")
    per_tissue_up = Counter()
    per_tissue_dn = Counter()
    per_tissue_ct = defaultdict(set)
    for tissue, ct, gene, lfc, padj in rows:
        (per_tissue_up if lfc > 0 else per_tissue_dn)[tissue] += 1
        per_tissue_ct[tissue].add(ct)
    print("| Tissue | up | down | total | cell types with >=1 DEG |")
    print("|---|---|---|---|---|")
    for tissue in sorted(set(per_tissue_up) | set(per_tissue_dn),
                         key=lambda t: -(per_tissue_up[t] + per_tissue_dn[t])):
        tot = per_tissue_up[tissue] + per_tissue_dn[tissue]
        print(f"| {tissue} | {per_tissue_up[tissue]} | {per_tissue_dn[tissue]} | "
              f"{tot} | {len(per_tissue_ct[tissue])} |")

    per_ct = Counter((t, c) for t, c, _g, _l, _p in rows)
    print("\nTop 15 cell type x tissue:\n")
    print("| Cell type | Tissue | DEGs |")
    print("|---|---|---|")
    for (t, c), n in per_ct.most_common(15):
        print(f"| {c} | {t} | {n} |")

    gene_ct = defaultdict(set)
    for t, c, g, _l, _p in rows:
        gene_ct[g].add((t, c))
    rec = sorted(gene_ct.items(), key=lambda kv: -len(kv[1]))
    print(f"\nMax cell types for a single gene: {len(rec[0][1]) if rec else 0}")
    for thr in (10, 15, 20, 25, 30, 35):
        n = sum(1 for g, s in rec if len(s) >= thr)
        nrib = sum(1 for g, s in rec if len(s) >= thr and RIBO.match(g))
        nmt = sum(1 for g, s in rec if len(s) >= thr and MITO.match(g))
        print(f"  genes in >= {thr} cell types: {n} "
              f"({nrib} ribosomal, {nmt} mitochondrial, {n - nrib - nmt} other)")
    print("\nTop 30 recurrent genes (gene: n cell types, n tissues, mean log2FC):\n")
    lfc_by_gene = defaultdict(list)
    for t, c, g, l, _p in rows:
        lfc_by_gene[g].append(l)
    for g, s in rec[:30]:
        tis = len({t for t, _c in s})
        mean_lfc = sum(lfc_by_gene[g]) / len(lfc_by_gene[g])
        frac_dn = sum(1 for x in lfc_by_gene[g] if x < 0) / len(lfc_by_gene[g])
        print(f"- {g}: {len(s)} cell types, {tis} tissues, "
              f"mean log2FC {mean_lfc:+.2f}, {frac_dn:.0%} down")

print("\n\n## SPY -> SPO concordance (donor-level)\n")
spo = {}
for t, c, g, l, p in rows_by_contrast["SPO"]:
    spo[(t, c, g)] = l
spy = rows_by_contrast["SPY"]
same_dir = sum(1 for t, c, g, l, _p in spy
               if (t, c, g) in spo and spo[(t, c, g)] * l > 0)
print(f"SPY DEGs: {len(spy)}; SPO DEGs: {len(spo)}")
print(f"SPY DEGs also significant in SPO with the same sign: {same_dir} "
      f"({same_dir / len(spy):.1%} of SPY DEGs)")

STRATA = ("SPY", "SPO")
SUBSET_OF = {"SPY": "4", "SPO": "9"}
LABEL_OF = {v: k for k, v in SUBSET_OF.items()}
OTHER_OF = {"SPY": "SPO", "SPO": "SPY"}

STATES = ("same_sig", "same_ns", "opposite", "not_fitted", "untestable")
STATE_NOTE = {
    "same_sig":   "same direction in the other stratum and significant there",
    "same_ns":    "same direction in the other stratum, not significant there",
    "opposite":   "opposite direction in the other stratum's fit",
    "not_fitted": "cell type fitted in the other stratum, this gene was not",
    "untestable": "cell type never fitted in the other stratum: neither "
                  "confirmed nor contradicted",
}

STATE_LABEL = {
    "same_sig":   "same direction, significant",
    "same_ns":    "same direction, not significant",
    "opposite":   "opposite direction",
    "not_fitted": "gene not fitted",
    "untestable": "cell type not tested",
}

TESTABLE_STATES = {"same_sig", "same_ns", "opposite"}

def write_partition_csv(path, parts):
    """Tidy counts behind the concordance panel of the SPY/SPO figure.

    The panel reads these rather than recomputing them from the DEG tables:
    the Results quote the same counts, and two independent derivations of one
    number is how the earlier denominator error survived as long as it did.
    """
    directory = os.path.dirname(path)
    if directory:
        os.makedirs(directory, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as handle:
        w = csv.writer(handle)
        w.writerow(["focus", "other", "state", "label", "n", "total",
                    "testable"])
        for focus in STRATA:
            total = sum(parts[focus].values())
            for state in STATES:
                w.writerow([focus, OTHER_OF[focus], state, STATE_LABEL[state],
                            parts[focus][state], total,
                            "TRUE" if state in TESTABLE_STATES else "FALSE"])
    print(f"Concordance partition written to: {path}")

def emit_values(path, partition_csv=None):
    import sys
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                    "Functions"))
    from paper_values import PaperValues

    v = PaperValues()
    filtered_src = ("Results/*/DEGs/"
                    "de_limma-voom_for_CellOntology_Name_FCandP_filtered.csv")
    unfiltered_src = "Results/*/DEGs/de_limma-voom_for_CellOntology_Name.csv"
    v.add("spy_degs_n", len(spy), filtered_src)
    v.add("spo_degs_n", len(spo), filtered_src)

    sig = {s: {(t, c, g): l for t, c, g, l, _p in rows_by_contrast[s]}
           for s in STRATA}
    if len(sig["SPY"]) != len(spy) or len(sig["SPO"]) != len(spo):
        raise SystemExit(
            "filtered rows are not unique per (tissue, celltype, gene); "
            "the concordance counts assume one row per call")

    needed = {s: set(sig[OTHER_OF[s]]) for s in STRATA}
    fit = {s: {} for s in STRATA}
    tested_units = {s: set() for s in STRATA}
    pattern = os.path.join(ROOT, "*", "DEGs",
                           "de_limma-voom_for_CellOntology_Name.csv")
    for path_u in sorted(glob.glob(pattern)):
        tissue = path_u.split(os.sep)[1]
        with open(path_u, newline="") as fh:
            for r in csv.DictReader(fh):
                if r["contrast"] != "HCvsLAR":
                    continue
                stratum = LABEL_OF.get(r["subset_group"])
                if stratum is None:
                    continue
                tested_units[stratum].add((tissue, r["celltype"]))
                key = (tissue, r["celltype"], r["gene"])
                if key in needed[stratum]:
                    fit[stratum][key] = float(r["avg_log2FC"])

    def partition(focus):
        """Every `focus` DEG in exactly one state against the other stratum.

        Sign agreement is product > 0, as it has always been here, so a fitted
        log2FC of exactly zero counts as a disagreement rather than its own
        state. That case is vanishingly rare with continuous estimates; it is
        written down because the branch order hides it.
        """
        other = OTHER_OF[focus]
        states = Counter({s: 0 for s in STATES})
        for (t, c, g), lfc in sig[focus].items():
            if (t, c) not in tested_units[other]:
                states["untestable"] += 1
            elif (t, c, g) not in fit[other]:
                states["not_fitted"] += 1
            elif fit[other][(t, c, g)] * lfc <= 0:
                states["opposite"] += 1
            elif (t, c, g) in sig[other]:
                states["same_sig"] += 1
            else:
                states["same_ns"] += 1
        if sum(states.values()) != len(sig[focus]):
            raise SystemExit(f"{focus}: partition sums to {sum(states.values())}, "
                             f"expected {len(sig[focus])}")
        return states

    parts = {s: partition(s) for s in STRATA}

    if parts["SPY"]["same_sig"] != same_dir:
        raise SystemExit(
            f"SPY same-direction-and-significant disagrees: "
            f"{parts['SPY']['same_sig']} from the unfiltered fits, "
            f"{same_dir} from the filtered tables")

    for s in STRATA:
        p, low = parts[s], s.lower()
        v.add(f"{low}_same_dir_n", p["same_sig"] + p["same_ns"], unfiltered_src,
              f"{s} DEGs with the same sign in the {OTHER_OF[s]} fit, "
              "significant or not")
        v.add(f"{low}_also_sig_n", p["same_sig"], unfiltered_src,
              f"{s} DEGs: {STATE_NOTE['same_sig']}")
        v.add(f"{low}_opposite_n", p["opposite"], unfiltered_src,
              f"{s} DEGs: {STATE_NOTE['opposite']}")
        v.add(f"{low}_not_fitted_n", p["not_fitted"], unfiltered_src,
              f"{s} DEGs: {STATE_NOTE['not_fitted']}")
        v.add(f"{low}_untestable_n", p["untestable"], unfiltered_src,
              f"{s} DEGs: {STATE_NOTE['untestable']}")

    both = {s: sum(1 for k in sig[s] if k in sig[OTHER_OF[s]]) for s in STRATA}
    agree = {s: sum(1 for k, l in sig[s].items()
                    if k in sig[OTHER_OF[s]] and sig[OTHER_OF[s]][k] * l > 0)
             for s in STRATA}
    if both["SPY"] != both["SPO"] or agree["SPY"] != agree["SPO"]:
        raise SystemExit(
            "both-significant agreement came out asymmetric "
            f"(SPY {agree['SPY']}/{both['SPY']}, SPO {agree['SPO']}/{both['SPO']}); "
            "it is symmetric by construction, so a key is duplicated somewhere")
    v.add("spy_both_sig_n", both["SPY"], filtered_src,
          "calls significant in BOTH strata; symmetric, so there is no "
          "spo_ counterpart")
    v.add("spy_both_sig_agree_n", agree["SPY"], filtered_src,
          "both significant AND same direction")

    if partition_csv:
        write_partition_csv(partition_csv, parts)

    ags = rows_by_contrast["AGS"]
    age = rows_by_contrast["AGE"]

    v.add("age_donor_calls", len(ags) + len(age), filtered_src,
          "AGE + AGS significant gene x cell-type calls, donor-level limma-voom")
    v.add("age_donor_genes",
          len({g for _t, _c, g, _l, _p in ags + age}), filtered_src,
          "distinct genes behind those calls")
    v.add("ags_calls", len(ags), filtered_src, "AGS calls (age difference in flight animals)")
    v.add("age_calls", len(age), filtered_src, "AGE calls (age difference in ground controls)")

    per_tissue = Counter(t for t, _c, _g, _l, _p in ags)
    ordered = per_tissue.most_common()
    v.add("ags_tissues_n", len(ordered), filtered_src, "tissues contributing an AGS call")
    v.add("ags_tissue_names", [t for t, _n in ordered], filtered_src,
          "tissues with AGS calls, descending")
    v.add("ags_tissue_calls", [n for _t, n in ordered], filtered_src,
          "AGS calls per tissue, descending")

    v.add("age_unit_labels",
          sorted({f"{c} / {t}" for t, c, _g, _l, _p in age}), filtered_src,
          "cell type / tissue of every AGE call")

    unit_counts = Counter((t, c) for t, c, _g, _l, _p in ags)
    top5 = unit_counts.most_common(5)
    v.add("ags_top5_celltypes", [c for (_t, c), _n in top5], filtered_src,
          "cell types with the most AGS DEGs, descending")
    v.add("ags_top5_tissues", [t for (t, _c), _n in top5], filtered_src,
          "tissue of each of those cell types")
    v.add("ags_top5_calls", [n for _u, n in top5], filtered_src,
          "AGS calls in each of those cell types")

    v.write(path)

def _arg(flag):
    """Value following `flag` on the command line, or None."""
    argv = os.sys.argv
    return argv[argv.index(flag) + 1] if flag in argv else None

if __name__ == "__main__" and "--values-tsv" in os.sys.argv:
    emit_values(_arg("--values-tsv"), partition_csv=_arg("--partition-csv"))
