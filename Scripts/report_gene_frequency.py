#!/usr/bin/env python3
"""Recurrently differentially expressed genes, for the Fig. 2C/2D Results text.

Reports how many cell types each gene is differentially expressed in, under the
pooled age-blocked flight-versus-ground contrast (comp1) as the primary
analysis, with the two age strata alongside for comparison.

Two different counts are reported, because the manuscript uses both and they
are NOT interchangeable:

  per-gene        number of distinct cell type x tissue combinations a gene is
                  a DEG in, across the whole dataset. This is the "deregulated
                  in at least 35 cell types" figure in the Results text.

  per-cluster     the same count but computed WITHIN one Cell Ontology
                  cluster (Overview2), which is what Fig. 2C's histogram bins
                  and what its dashed line (> 12) separates. A gene can clear
                  35 overall while never clearing 12 inside any single cluster.

Reads only the FC/p-filtered DEG tables, streamed, so memory stays flat.

Usage, from the pipeline root:
    python3 -I Scripts/report_gene_frequency.py
    python3 -I Scripts/report_gene_frequency.py --method wilcox --top 40
"""

import argparse
import collections
import csv
import glob
import math
import os
import re
import statistics
import sys

RIB_PAT = re.compile(r"^Rp[sl]\d|^Rplp\d|^Rpsa")

CONTRASTS = [("", "POOLED (age-blocked)"), ("4", "SPY (3 M)"), ("9", "SPO (8 M)")]

COL_PAT = re.compile(r"^Col\d")
ECM_PAT = re.compile(
    r"^Col\d|^Mmp\d|^Timp\d|^Adamts|^Lam[abc]\d|^Fn1$|^Postn$|^Thbs\d"
    r"|^Sparc$|^Fbn\d|^Lox$|^Loxl\d|^Vtn$|^Ecm1$|^Spp1$")

def hypergeom_sf(k, N, K, n):
    """P(X >= k) for X ~ Hypergeometric(N, K, n). Exact, no SciPy needed."""
    total = math.comb(N, n)
    if total == 0:
        return float("nan")
    upper = min(K, n)
    return sum(math.comb(K, i) * math.comb(N - K, n - i)
               for i in range(k, upper + 1)) / total

def cooccurrence(gene, method, subset_group=""):
    """Do ECM/collagen genes tend to be DE in the same cell types as `gene`?

    Counts one cell type x tissue unit once. Reports the association together
    with the control that matters: cell types with more DEGs overall are more
    likely to contain BOTH the query gene and a collagen gene for reasons that
    have nothing to do with a shared mechanism, so the per-cell-type DEG burden
    of the two groups is printed alongside.
    """
    de_by_cell = collections.defaultdict(set)
    query_lfc = {}

    pattern = f"Results/*/DEGs/de_{method}_for_CellOntology_Name_FCandP_filtered.csv"
    for path in sorted(glob.glob(pattern)):
        tissue = path.split(os.sep)[1]
        with open(path, newline="") as fh:
            for row in csv.DictReader(fh):
                if row.get("contrast") != "HCvsLAR":
                    continue
                if (row.get("subset_group") or "").strip() != subset_group:
                    continue
                key = f"{row['celltype']}|{tissue}"
                de_by_cell[key].add(row["gene"])
                if row["gene"] == gene:
                    try:
                        query_lfc[key] = float(row["avg_log2FC"])
                    except (ValueError, KeyError):
                        pass

    if not de_by_cell:
        print(f"\nNo DE rows for the requested contrast — nothing to test.\n")
        return

    with_q = [k for k in de_by_cell if gene in de_by_cell[k]]
    without_q = [k for k in de_by_cell if gene not in de_by_cell[k]]
    if not with_q:
        print(f"\n{gene} is not DE in any cell type for this contrast.\n")
        return

    print(f"\n=== Co-occurrence: {gene} vs ECM / collagen genes ===")
    print(f"contrast subset_group = '{subset_group}', method = {method}")
    print(f"cell types with {gene} DE: {len(with_q)};  without: {len(without_q)}")

    for label, pat in (("collagen (Col*)", COL_PAT), ("ECM set", ECM_PAT)):
        hit_q = sum(1 for k in with_q if any(pat.match(g) for g in de_by_cell[k]))
        hit_n = sum(1 for k in without_q if any(pat.match(g) for g in de_by_cell[k]))
        N, K, n = len(de_by_cell), hit_q + hit_n, len(with_q)
        p = hypergeom_sf(hit_q, N, K, n)
        print(f"\n  {label}:")
        print(f"    with {gene:<6}: {hit_q:>4}/{len(with_q):<4} "
              f"({100 * hit_q / len(with_q):5.1f}%)")
        print(f"    without     : {hit_n:>4}/{len(without_q):<4} "
              f"({100 * hit_n / len(without_q) if without_q else float('nan'):5.1f}%)")
        print(f"    hypergeometric P(>= observed) = {p:.3g}")

    burden_q = statistics.median(len(de_by_cell[k]) for k in with_q)
    burden_n = statistics.median(len(de_by_cell[k]) for k in without_q) if without_q else float("nan")
    print(f"\n  CONTROL - median DEGs per cell type:")
    print(f"    with {gene:<6}: {burden_q:.0f}")
    print(f"    without     : {burden_n:.0f}")
    print(f"    (a large gap means the association above mostly reflects how "
          f"many\n     genes each cell type calls, not a shared mechanism)")

    conc = []
    for k in with_q:
        cols = [g for g in de_by_cell[k] if COL_PAT.match(g)]
        if cols and k in query_lfc:
            conc.append(k)
    print(f"\n  cell types with both {gene} and >=1 Col* gene DE: {len(conc)}")
    print("  (per-gene fold-change directions are not compared here: the sign "
          "of a\n   collagen gene is not a property of the cell type. Inspect "
          "these directly\n   if the association above survives the control.)")
    print("\n  NOTE: cell types within a tissue share animals, so they are not "
          "independent;\n  the P value above assumes they are and is therefore "
          "anti-conservative.\n")

def load_cluster_map(path="data/celltype_info_updated.csv"):
    """(CellOntology_Name, tissue) -> Overview2 cluster, as plot_systemic_gene_frequency.R assigns."""
    mapping = {}
    if not os.path.exists(path):
        sys.exit(f"Missing {path}")
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            cluster = (row.get("Overview2") or "").strip()
            mapping[(row["CellOntology_Name"], row["tissue"])] = cluster or "Others"
    return mapping

def collect(method, cluster_map):
    """Stream the filtered DEG tables into per-gene occurrence counters."""
    cells = collections.defaultdict(set)
    tissues = collections.defaultdict(set)
    per_cluster = collections.defaultdict(set)
    up_cells = collections.defaultdict(set)
    down_cells = collections.defaultdict(set)

    pattern = f"Results/*/DEGs/de_{method}_for_CellOntology_Name_FCandP_filtered.csv"
    files = sorted(glob.glob(pattern))
    if not files:
        sys.exit(f"No DEG tables matched {pattern} — run from the pipeline root.")

    for path in files:
        tissue = path.split(os.sep)[1]
        with open(path, newline="") as fh:
            for row in csv.DictReader(fh):
                if row.get("contrast") != "HCvsLAR":
                    continue
                sg = (row.get("subset_group") or "").strip()
                gene, celltype = row["gene"], row["celltype"]
                key = f"{celltype}|{tissue}"
                cells[(sg, gene)].add(key)
                tissues[(sg, gene)].add(tissue)
                cluster = cluster_map.get((celltype, tissue), "Others")
                per_cluster[(sg, gene, cluster)].add(key)
                cat = (row.get("category") or "").lower()
                if "up" in cat:
                    up_cells[(sg, gene)].add(key)
                elif "down" in cat:
                    down_cells[(sg, gene)].add(key)

    return cells, tissues, per_cluster, up_cells, down_cells, len(files)

def burden_report(method, subset_group="", top=15):
    """Is gene recurrence just a restatement of per-cell-type DEG burden?

    A gene's "recurrence" is the number of cell types it is DE in. If a handful
    of cell types call thousands of DEGs and the rest call a dozen, then any
    reasonably expressed gene will recur in roughly the well-powered set and
    nowhere else -- so recurrence measures detectability, not how systemic the
    biological response is. This prints what is needed to tell the two apart.
    """
    de_by_cell = collections.defaultdict(set)
    pattern = f"Results/*/DEGs/de_{method}_for_CellOntology_Name_FCandP_filtered.csv"
    for path in sorted(glob.glob(pattern)):
        tissue = path.split(os.sep)[1]
        with open(path, newline="") as fh:
            for row in csv.DictReader(fh):
                if row.get("contrast") != "HCvsLAR":
                    continue
                if (row.get("subset_group") or "").strip() != subset_group:
                    continue
                de_by_cell[f"{row['celltype']}|{tissue}"].add(row["gene"])

    if not de_by_cell:
        print("No DE rows for this contrast.")
        return

    burdens = sorted((len(v) for v in de_by_cell.values()), reverse=True)
    print(f"\n=== DEG burden per cell type ({method}, subset '{subset_group}') ===")
    print(f"cell types with >=1 DEG: {len(burdens)}")
    qs = statistics.quantiles(burdens, n=4) if len(burdens) > 3 else []
    if qs:
        print(f"  quartiles: Q1={qs[0]:.0f}  median={qs[1]:.0f}  Q3={qs[2]:.0f}")
    print(f"  max={burdens[0]}  min={burdens[-1]}")
    for t in (10, 50, 100, 500, 1000):
        print(f"  cell types with >= {t:>5} DEGs: {sum(1 for b in burdens if b >= t)}")

    ranked_cells = sorted(de_by_cell, key=lambda k: -len(de_by_cell[k]))
    cutoff = max(1, len(ranked_cells) // 4)
    well_powered = set(ranked_cells[:cutoff])

    recur = collections.Counter()
    for cell, genes in de_by_cell.items():
        for g in genes:
            recur[g] += 1

    print(f"\n  For the {top} most recurrent genes: how much of their recurrence")
    print(f"  comes from the top-quartile ({cutoff}) cell types by DEG burden?")
    print(f"  {'gene':<16}{'cell types':>11}{'in top quartile':>17}")
    for gene, n in recur.most_common(top):
        in_wp = sum(1 for c in well_powered if gene in de_by_cell[c])
        print(f"  {gene:<16}{n:>11}{in_wp:>10} ({100 * in_wp / n:3.0f}%)")
    print("\n  If that last column is at or near 100%, recurrence is a "
          "restatement of\n  which cell types are well powered, and cannot be "
          "read as evidence that\n  these genes respond across the organism.\n")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--method", default="limma-voom")
    ap.add_argument("--top", type=int, default=25, help="genes listed per contrast")
    ap.add_argument("--systemic", type=int, default=25,
                    help="cell-type threshold for the Results-text claim; "
                         "matches SYSTEMIC_THRESH in plot_systemic_gene_frequency.R. The old "
                         "default of 35 was the Wilcoxon-era value and "
                         "selects no genes under the pooled pseudobulk model")
    ap.add_argument("--cluster-thresh", type=int, default=12,
                    help="Fig. 2C per-cluster threshold (PER_GROUP_THRESH)")
    ap.add_argument("--cooccur", metavar="GENE",
                    help="test whether ECM/collagen genes are DE in the same "
                         "cell types as GENE, then exit")
    ap.add_argument("--cooccur-subset", default="",
                    help="subset_group for --cooccur/--burden: '' pooled, '4' SPY, '9' SPO")
    ap.add_argument("--burden", action="store_true",
                    help="report DEG burden per cell type and how much of gene "
                         "recurrence it explains, then exit")
    ap.add_argument("--values-tsv", metavar="PATH",
                    help="also write the Fig. 2C/2D numbers the manuscript "
                         "quotes to PATH, keyed, for PaperDraft/paper.qmd. "
                         "Only the POOLED contrast is emitted: that is the "
                         "primary analysis and the one the Results text uses")
    args = ap.parse_args()

    if args.cooccur:
        cooccurrence(args.cooccur, args.method, args.cooccur_subset)
        return

    if args.burden:
        burden_report(args.method, args.cooccur_subset)
        return

    cluster_map = load_cluster_map()
    (cells, tissues, per_cluster, up_cells, down_cells,
     n_files) = collect(args.method, cluster_map)
    print(f"method = {args.method};  {n_files} tissue tables read\n")

    values = None
    if args.values_tsv:
        sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                        "Functions"))
        from paper_values import PaperValues
        values = PaperValues()

    for sg, label in CONTRASTS:
        genes = {g: len(v) for (s, g), v in cells.items() if s == sg}
        if not genes:
            print(f"### {label}: no DEGs\n")
            continue
        ranked = sorted(genes.items(), key=lambda kv: (-kv[1], kv[0]))

        print(f"### {label} — {len(genes):,} distinct DE genes")
        print(f"{'gene':<18}{'cell types':>11}{'tissues':>9}  ribosomal")
        for gene, n in ranked[:args.top]:
            rib = "yes" if RIB_PAT.match(gene) else ""
            print(f"{gene:<18}{n:>11}{len(tissues[(sg, gene)]):>9}  {rib}")

        print(f"\n  max cell types for any gene: {ranked[0][1]}")

        g_up = sum(len(v) for (s, _), v in up_cells.items() if s == sg)
        g_dn = sum(len(v) for (s, _), v in down_cells.items() if s == sg)
        if g_up + g_dn:
            print(f"  all calls: {g_up:,} up, {g_dn:,} down "
                  f"({100 * g_dn / (g_up + g_dn):.0f}% down)   "
                  f"[sign convention: LAR - HC, so 'down' = lower in flight]")

        print(f"\n  {'cut-off':>8}{'per-gene':>20}{'per-cluster (Fig 2C)':>26}")
        print(f"  {'':>8}{'tot':>7}{'rib':>6}{'nonrib':>7}"
              f"{'tot':>9}{'rib':>6}{'nonrib':>7}")
        for cut in (5, 10, 12, 15, 20, 25, 30, 35):
            over = [g for g, n in ranked if n >= cut]
            o_rib = sum(1 for g in over if RIB_PAT.match(g))
            clus = {g for (s, g, _), v in per_cluster.items()
                    if s == sg and len(v) >= cut}
            c_rib = sum(1 for g in clus if RIB_PAT.match(g))
            print(f"  {cut:>8}{len(over):>7}{o_rib:>6}{len(over) - o_rib:>7}"
                  f"{len(clus):>9}{c_rib:>6}{len(clus) - c_rib:>7}")

        top_nonrib = [(g, n) for g, n in ranked if not RIB_PAT.match(g)][:12]
        print(f"\n  most frequent non-ribosomal genes:")
        for gene, n in top_nonrib:
            print(f"    {gene:<16}{n:>4} cell types, "
                  f"{len(tissues[(sg, gene)]):>3} tissues")

        recur = [g for g, n in ranked if n >= args.systemic]
        if not recur:
            print(f"\n  no gene reaches {args.systemic} cell types — "
                  f"direction consistency not assessed")
        if recur:
            print(f"\n  direction across cell types, genes in >= "
                  f"{args.systemic} cell types:")
            print(f"    {'gene':<16}{'cells':>6}{'up':>5}{'down':>6}"
                  f"{'% dominant':>12}")
            frac = []
            for gene in recur:
                u = len(up_cells[(sg, gene)])
                d = len(down_cells[(sg, gene)])
                tot = u + d
                if tot == 0:
                    continue
                dom = 100 * max(u, d) / tot
                frac.append(dom)
                print(f"    {gene:<16}{tot:>6}{u:>5}{d:>6}{dom:>11.0f}%")
            if frac:
                import statistics as _st
                print(f"    median dominant direction: {_st.median(frac):.0f}%"
                      f"   (50% = no consistency, 100% = always same way)")
        print()

        if values is not None and sg == "":
            emit_values(values, args, ranked, cells, tissues,
                        up_cells, down_cells)

    if values is not None:
        values.write(args.values_tsv)

MT_PAT = re.compile(r"^mt-")

def count_tested_units(method):
    """Distinct cell type x tissue units fitted in the pooled contrast.

    Streams the UNFILTERED DEG tables (~260 MB in total) a row at a time and
    keeps only the set of unit names, so memory stays flat. This is the one
    expensive read in this script; run it on the server rather than over the
    mount.
    """
    pattern = f"Results/*/DEGs/de_{method}_for_CellOntology_Name.csv"
    files = sorted(glob.glob(pattern))
    if not files:
        sys.exit(f"No unfiltered DEG tables matched {pattern} — "
                 "run from the pipeline root.")
    units = set()
    for path in files:
        tissue = path.split(os.sep)[1]
        with open(path, newline="") as fh:
            for row in csv.DictReader(fh):
                if row.get("contrast") != "HCvsLAR":
                    continue
                if (row.get("subset_group") or "").strip():
                    continue
                units.add(f"{row['celltype']}|{tissue}")
    return len(units)

def emit_values(values, args, ranked, cells, tissues, up_cells, down_cells):
    """Tag the Fig. 2C/2D numbers the Results text quotes (pooled contrast)."""
    src = f"Results/*/DEGs/de_{args.method}_for_CellOntology_Name_FCandP_filtered.csv"
    cut = args.systemic

    recur = [g for g, n in ranked if n >= cut]
    rib = [g for g in recur if RIB_PAT.match(g)]
    mt = [g for g in recur if MT_PAT.match(g)]
    other = [g for g in recur if g not in rib and g not in mt]

    values.add("recurrent_thresh", cut, "plot_systemic_gene_frequency.R: SYSTEMIC_THRESH")
    values.add("recurrent_genes_n", len(recur), src,
               f"genes DE in >= {cut} cell type x tissue units, pooled contrast")
    values.add("recurrent_genes_ribosomal_n", len(rib), src)
    values.add("recurrent_genes_mt_n", len(mt), src)
    values.add("recurrent_genes_other_n", len(other), src)
    values.add("recurrent_genes_ribosomal", rib, src)
    values.add("recurrent_genes_mt", mt, src)
    values.add("recurrent_genes_other", other, src)

    values.add("recurrent_units_with_deg_n",
               len({u for (s, _), v in cells.items() if s == "" for u in v}), src,
               "cell type x tissue units with >= 1 DEG in the pooled contrast")
    tested = count_tested_units(args.method)
    values.add("recurrent_units_tested_n", tested,
               f"Results/*/DEGs/de_{args.method}_for_CellOntology_Name.csv",
               "cell type x tissue units actually fitted in the pooled "
               "contrast; NOT Table 1's 'eligible pooled'")
    values.add("recurrent_max_units_any_gene", ranked[0][1], src,
               "most cell types any single gene is DE in")

    spans = [len(tissues[("", g)]) for g in recur]
    values.add("recurrent_tissue_span_min", min(spans), src)
    values.add("recurrent_tissue_span_max", max(spans), src)

    for gene in ("Ahnak", "Rbm3", "Cirbp"):
        key = gene.lower()
        n_units = len(cells.get(("", gene), ()))
        if not n_units:
            continue
        values.add(f"gene_{key}_units", n_units, src)
        values.add(f"gene_{key}_tissues_n", len(tissues[("", gene)]), src)
        values.add(f"gene_{key}_tissues", sorted(tissues[("", gene)]), src)
        values.add(f"gene_{key}_up", len(up_cells.get(("", gene), ())), src)
        values.add(f"gene_{key}_down", len(down_cells.get(("", gene), ())), src)

if __name__ == "__main__":
    main()
