#!/usr/bin/env python3
"""Where the companion miRNA study's mRNA targets sit in our cell types.

Background. The companion small-RNA study (Nat Commun 2026;17:1387) reused the
single-cell data of this study ONLY as tissue-level pseudobulk, so it never saw
which cell type carries a given target. This script asks the question that reuse
could not: for the mRNAs that study names as the most heavily miRNA-targeted,
are they differentially expressed in our data, in how many cell types, in which
ones, and do they fall in the cell-type-specific set?

Three caveats, which the output repeats, because they bound every number here:

  1. This is a LOOKUP, not a test of miRNA-mediated regulation. Neither study
     measured miRNA and mRNA in the same animal, so a target being DE in one of
     our cell types is co-occurrence across two cohorts, not evidence that the
     miRNA acted on it.
  2. The target lists are PREDICTED (TargetScan), filtered to deregulated
     miRNAs. The miRNA study itself validated only 9,569 of 62,754 pairs
     against TarBase 9 / miRTarBase 2025.
  3. Cell types within a tissue share the same four animals per arm, so counts
     of "cell types a gene is DE in" are not independent observations.

Reads only the FC/p-filtered DEG tables and the Analysis/*_Specific_Space.csv
tables, streamed, so memory stays flat. Same conventions as
Scripts/report_gene_frequency.py: contrast HCvsLAR, subset_group "" = pooled
age-blocked, "4" = SPY (3 M), "9" = SPO (8 M).

Usage, from the pipeline root:
    python3 -I Scripts/report_mirna_target_celltypes.py
    python3 -I Scripts/report_mirna_target_celltypes.py --method wilcox
"""

import argparse
import collections
import csv
import glob
import os
import statistics
import sys

FIG5A = [
    "Tram2", "Sgk1", "Tspan4", "Dnajc6", "Bsn", "Tenm1", "Slc7a8", "Pla2g4a",
    "Fzd7", "Cdk14", "Slc8a1", "Nrip3", "Rapgef2", "Ankib1", "Lcor", "Rarb",
    "Itgb8", "Slc16a3", "Necab1", "Pak5", "Klhl15", "Srgap1", "Eya4", "Crim1",
    "Smad9", "Abca1", "Mecom", "Edn1", "Flt1", "Mal2", "Phf6", "Ago1", "Stx6",
    "Ypel2", "Dgke",
]

FIG7E = [
    "Sh3rf3", "Epha5", "Shc4", "Col24a1", "Scn4b", "Atg9b", "Hapln1", "Greb1",
    "Il1rapl1", "Scn1a", "Xkr6", "Tead1", "Pcsk5", "Has2", "Rorb", "Yipf4",
    "Vat1l", "Six4", "Med12l", "Eya1", "Hp", "Bmx", "Tnfsf11", "Stac2",
    "Hmga1", "Fam169a", "Fbxw7", "Exoc5", "Wdr82", "Sik1", "Ppp1r16b", "Pde7a",
    "Pde3b", "Ets1", "Slc7a11", "Myb", "Bcl11b", "Nrp2", "Marcks", "Egln3",
    "Pkia", "Meis1", "Syngr1", "Ptprm", "Jam2", "Lgr4", "Col1a1", "Aspa",
    "Pcdh17",
]

CROSS_TISSUE_PAIRS = [
    ("miR-132-3p", "Rorb"),
    ("miR-206-3p", "Smad9"),
    ("miR-378a-3p", "Tfcp2l1"),
]

TFS_FIG5A = ["Lcor", "Rarb", "Smad9", "Mecom"]
TFS_FIG7E = ["Tead1", "Rorb", "Six4", "Eya1", "Ets1", "Myb", "Bcl11b", "Meis1",
             "Hmga1"]
TFS_OTHER = ["Tfcp2l1", "Phf6"]

RENAMED = {"Pak5": "PAK7 in the figure; MGI symbol is Pak5"}

CONTRASTS = [("", "POOLED (age-blocked)"), ("4", "SPY (3 M)"), ("9", "SPO (8 M)")]

SHARED_TISSUES = {
    "BAT", "GAT", "MAT", "SCAT", "Diaphragm", "Liver", "Lung", "Pancreas",
    "Heart_Atria", "Heart_Ventricles",
    "Myeloid_Cerebellum", "Myeloid_Forebrain", "Myeloid_Hippocampus",
    "Non-myeloid_Cerebellum", "Non-myeloid_Forebrain", "Non-myeloid_Hippocampus",
}

def read_degs(method):
    """Stream the filtered DEG tables into per-(subset, gene) indices."""
    pattern = f"Results/*/DEGs/de_{method}_for_CellOntology_Name_FCandP_filtered.csv"
    files = sorted(glob.glob(pattern))
    if not files:
        sys.exit(f"No DEG tables matched {pattern} — run from the pipeline root.")

    units = collections.defaultdict(set)
    tissues = collections.defaultdict(set)
    up = collections.defaultdict(set)
    down = collections.defaultdict(set)
    all_units = collections.defaultdict(set)

    for path in files:
        tissue = path.split(os.sep)[1]
        with open(path, newline="") as fh:
            for row in csv.DictReader(fh):
                if row.get("contrast") != "HCvsLAR":
                    continue
                sg = (row.get("subset_group") or "").strip()
                gene = row["gene"]
                key = f"{row['celltype']}|{tissue}"
                units[(sg, gene)].add(key)
                tissues[(sg, gene)].add(tissue)
                all_units[sg].add(key)
                cat = (row.get("category") or "").lower()
                if "up" in cat:
                    up[(sg, gene)].add(key)
                elif "down" in cat:
                    down[(sg, gene)].add(key)

    return units, tissues, up, down, all_units, len(files)

def read_specific(path):
    """gene -> {subset_group -> [(celltype, tissue, log2FC), ...]} for one table."""
    out = collections.defaultdict(lambda: collections.defaultdict(list))
    if not os.path.exists(path):
        print(f"  (missing: {path})")
        return out
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            if row.get("contrast") != "HCvsLAR":
                continue
            sg = (row.get("subset_group") or "").strip()
            try:
                lfc = float(row["avg_log2FC"])
            except (KeyError, ValueError):
                lfc = float("nan")
            out[row["gene"]][sg].append((row["celltype"], row["Tissue"], lfc))
    return out

def percentile_of(value, population):
    """Share of `population` at or below `value`, as a percentage."""
    if not population:
        return float("nan")
    return 100.0 * sum(1 for v in population if v <= value) / len(population)

def report_set(label, genes, sg, sg_label, units, tissues, up, down,
               ct_specific, cc_specific, ti_specific):
    """One target list against one contrast."""
    counts = {g: len(units.get((sg, g), ())) for g in genes}
    hit = [g for g in genes if counts[g]]
    population = [len(v) for (s, _), v in units.items() if s == sg]

    print(f"\n### {label} — {sg_label}")
    print(f"  {len(hit)} of {len(genes)} targets are DE in >=1 cell type "
          f"x tissue unit")
    if not hit:
        print("  (nothing further to report for this set)")
        return
    med = statistics.median(population) if population else float("nan")
    print(f"  median units per DE gene in this contrast: {med:.0f} "
          f"(n = {len(population):,} DE genes)")

    print(f"\n  {'gene':<10}{'units':>6}{'tiss':>5}{'up':>4}{'dn':>4}"
          f"{'pct':>6}  {'spec':<14}tissues")
    for g in sorted(hit, key=lambda x: -counts[x]):
        u, d = len(up.get((sg, g), ())), len(down.get((sg, g), ()))
        ts = sorted(tissues[(sg, g)])
        shared = [t for t in ts if t in SHARED_TISSUES]
        pct = percentile_of(counts[g], population)
        tags = []
        if g in ct_specific and sg in ct_specific[g]:
            tags.append("cell")
        if g in cc_specific and sg in cc_specific[g]:
            tags.append("cluster")
        if g in ti_specific and sg in ti_specific[g]:
            tags.append("tissue")
        note = ",".join(tags) if tags else "-"
        shown = ",".join(shared) if shared else "none shared"
        if len(shown) > 60:
            shown = shown[:57] + "..."
        print(f"  {g:<10}{counts[g]:>6}{len(ts):>5}{u:>4}{d:>4}{pct:>5.0f}%"
              f"  {note:<14}{shown}")

    miss = [g for g in genes if not counts[g]]
    if miss:
        print(f"\n  not DE in any cell type here ({len(miss)}): "
              f"{', '.join(sorted(miss))}")
    print("  pct = percentile of this gene's unit count among all DE genes in "
          "the contrast.")
    print("  spec = listed in Analysis/{Celltype,Cellcluster,Tissue}"
          "_Specific_Space.csv.")
    print("  tissues = only those the miRNA study also profiled; brain is six "
          "subsets here.")

def report_specific_detail(genes, label, ct_specific, sg):
    """Which cell types carry the cell-type-specific calls."""
    rows = [(g, ct_specific[g][sg]) for g in genes
            if g in ct_specific and sg in ct_specific[g]]
    if not rows:
        print(f"\n  no {label} is in the cell-type-specific set for this contrast")
        return
    print(f"\n  cell-type-specific calls among {label}:")
    for g, entries in sorted(rows):
        for ct, tissue, lfc in sorted(entries):
            arrow = "up" if lfc > 0 else "down"
            print(f"    {g:<10}{ct:<42}{tissue:<24}{lfc:+.2f}  {arrow} in flight")

S11_COLUMNS = [
    "gene", "symbol_in_mirna_study", "target_set", "mirna_study_figure",
    "is_transcription_factor", "comparison", "fitted_contrast", "status",
    "celltype", "Tissue",
    "avg_log2FC", "p_val_adj", "p_val", "category",
    "specificity_category_space", "n_units_in_comparison",
    "celltype_deg_burden", "tissue_in_mirna_study",
]

S11_COMPARISONS = [("", "SP_All"), ("4", "SPY"), ("9", "SPO")]

S11_FITTED_CONTRAST = {
    "SP_All": "LAR - HC with age blocked (positive: higher in flight)",
    "SPY": "LAR - HC within 4-month animals (positive: higher in flight)",
    "SPO": "LAR - HC within 9-month animals (positive: higher in flight)",
}

def target_membership():
    """gene -> (target sets, source figures, is a TF in that study)."""
    sets = collections.defaultdict(list)
    figures = collections.defaultdict(list)
    for gene in FIG5A:
        sets[gene].append("flight vs ground, ages pooled")
        figures[gene].append("Fig. 5a")
    for gene in FIG7E:
        sets[gene].append("age-dependent")
        figures[gene].append("Fig. 7e")
    for _, gene in CROSS_TISSUE_PAIRS:
        sets[gene].append("cross-tissue pair")
        figures[gene].append("Results text")
    tfs = set(TFS_FIG5A + TFS_FIG7E + TFS_OTHER)
    return sets, figures, tfs

def human_symbol(gene):
    """The symbol as the companion study's figures print it."""
    note = RENAMED.get(gene)
    if note:
        return note.split()[0]
    return gene.upper()

def space_category_map():
    """gene -> specificity category, with the vocabulary Data S5/S6 use.

    Gene-level, not gene x cell type, exactly as make_category_map() in rule
    generate_supplementary_tables defines it. Keeping the semantics identical
    is the point: a reader joining Data S11 to Data S5 on `gene` must get the
    same category from both.
    """
    def genes_in(path):
        if not os.path.exists(path):
            return set()
        with open(path, newline="") as fh:
            return {r["gene"] for r in csv.DictReader(fh) if r.get("gene")}

    celltype = genes_in("Analysis/Celltype_Specific_Space.csv")
    cluster = genes_in("Analysis/Cellcluster_Specific_Space.csv")
    tissue = genes_in("Analysis/Tissue_Specific_Space.csv")
    overlap = genes_in("Analysis/Space_Overlap.csv")

    def classify(gene):
        if gene in celltype:
            return "cell_type_specific"
        if gene in cluster:
            return "cluster_specific"
        if gene in tissue:
            return "tissue_specific"
        if gene in overlap:
            return "non_specific"
        return ""
    return classify

def write_data_s11(path, method, targets):
    """One row per target x cell type x tissue x comparison, plus the misses.

    The misses matter as much as the hits: "19 of the 35 targets are
    differentially expressed" cannot be checked from a table that holds only
    the 19. They are carried as rows with an empty celltype/Tissue and a
    `status` that says so, so one groupby reproduces the sentence.
    """
    sets, figures, tfs = target_membership()
    classify = space_category_map()
    wanted = set(targets)

    rows = collections.defaultdict(list)
    burden = collections.defaultdict(collections.Counter)

    pattern = f"Results/*/DEGs/de_{method}_for_CellOntology_Name_FCandP_filtered.csv"
    for src in sorted(glob.glob(pattern)):
        tissue = src.split(os.sep)[1]
        with open(src, newline="") as fh:
            for row in csv.DictReader(fh):
                if row.get("contrast") != "HCvsLAR":
                    continue
                sg = (row.get("subset_group") or "").strip()
                burden[sg][f"{row['celltype']}|{tissue}"] += 1
                if row["gene"] in wanted:
                    rows[(sg, row["gene"])].append(dict(row, Tissue=tissue))

    out = []
    for sg, label in S11_COMPARISONS:
        for gene in sorted(wanted):
            common = {
                "gene": gene,
                "symbol_in_mirna_study": human_symbol(gene),
                "target_set": "; ".join(sets[gene]),
                "mirna_study_figure": "; ".join(figures[gene]),
                "is_transcription_factor": "TRUE" if gene in tfs else "FALSE",
                "comparison": label,
                "fitted_contrast": S11_FITTED_CONTRAST[label],
                "specificity_category_space": classify(gene),
                "n_units_in_comparison": len(rows[(sg, gene)]),
            }
            if not rows[(sg, gene)]:
                out.append(dict(common, status="not DE in any cell type",
                                celltype="", Tissue="", avg_log2FC="",
                                p_val_adj="", p_val="", category="",
                                celltype_deg_burden="",
                                tissue_in_mirna_study=""))
                continue
            for row in sorted(rows[(sg, gene)],
                              key=lambda r: (r["Tissue"], r["celltype"])):
                unit = f"{row['celltype']}|{row['Tissue']}"
                out.append(dict(
                    common,
                    status="DE",
                    celltype=row["celltype"],
                    Tissue=row["Tissue"],
                    avg_log2FC=row.get("avg_log2FC", ""),
                    p_val_adj=row.get("p_val_adj", ""),
                    p_val=row.get("p_val", ""),
                    category=row.get("category", ""),
                    celltype_deg_burden=burden[sg][unit],
                    tissue_in_mirna_study=("TRUE" if row["Tissue"] in SHARED_TISSUES
                                           else "FALSE"),
                ))

    directory = os.path.dirname(path)
    if directory:
        os.makedirs(directory, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=S11_COLUMNS)
        writer.writeheader()
        writer.writerows(out)

    de_rows = sum(1 for r in out if r["status"] == "DE")
    print(f"\nData S11 written to: {path} "
          f"({len(out):,} rows, {de_rows:,} of them DE calls, "
          f"{len(wanted)} target genes x {len(S11_COMPARISONS)} comparisons)")

def emit_values(values, args, units, tissues, up, down, all_units,
                ct_specific):
    """Tag the Discussion numbers the manuscript quotes (pooled contrast).

    Only the pooled age-blocked contrast is emitted. The age strata are in the
    printed report for context, but the Discussion paragraph does not quote
    them, and a key nothing reads is a key that goes stale unnoticed.
    """
    src = (f"Results/*/DEGs/de_{args.method}_for_CellOntology_Name"
           f"_FCandP_filtered.csv")
    spec_src = "Analysis/Celltype_Specific_Space.csv"
    sg = ""

    def n_units(gene):
        return len(units.get((sg, gene), ()))

    values.add("mirna_fig5a_targets_n", len(FIG5A),
               "Nat Commun 2026;17:1387 Fig. 5a",
               "most heavily miRNA-targeted mRNAs in the companion study")
    values.add("mirna_fig7e_targets_n", len(FIG7E),
               "Nat Commun 2026;17:1387 Fig. 7e",
               "mRNAs targeted by its age-dependent miRNAs")

    for label, genes in (("fig5a", FIG5A), ("fig7e", FIG7E)):
        de = [g for g in genes if n_units(g)]
        values.add(f"mirna_{label}_de_n", len(de), src,
                   "of those targets, how many are DE in >=1 cell type x "
                   "tissue unit in the pooled contrast")
        calls = sum(n_units(g) for g in genes)
        values.add(f"mirna_{label}_calls_n", calls, src,
                   "gene x unit calls contributed by this target set")

    burden = {k: len({g for (s, g), v in units.items() if s == sg and k in v})
              for k in all_units[sg]}
    ranked = sorted(burden, key=lambda k: -burden[k])
    cutoff = max(1, len(ranked) // 4)
    well_powered = set(ranked[:cutoff])
    wp_calls = sum(1 for g in FIG5A for k in units.get((sg, g), ())
                   if k in well_powered)
    total_calls = sum(n_units(g) for g in FIG5A)
    values.add("mirna_fig5a_calls_well_powered_n", wp_calls, src)
    values.add("mirna_fig5a_calls_well_powered_pct",
               100.0 * wp_calls / total_calls, src,
               "share of Fig. 5a target calls falling in the top quartile of "
               "cell types by DEG burden")
    values.add("mirna_well_powered_quartile_n", cutoff, src,
               "cell type x tissue units in that top quartile")

    for gene in ("Tspan4", "Yipf4", "Abca1", "Crim1"):
        key = gene.lower()
        u, d = len(up.get((sg, gene), ())), len(down.get((sg, gene), ()))
        if u + d == 0:
            continue
        values.add(f"mirna_{key}_units", n_units(gene), src)
        values.add(f"mirna_{key}_up", u, src)
        values.add(f"mirna_{key}_down", d, src)

    confined = sorted(g for g in FIG5A
                      if g in ct_specific and sg in ct_specific[g])
    values.add("mirna_fig5a_celltype_specific_n", len(confined), spec_src)
    values.add("mirna_fig5a_celltype_specific_genes", confined, spec_src,
               "Fig. 5a targets listed in the cell-type-specific set")
    for gene in confined:
        key = gene.lower()
        celltype, tissue, lfc = ct_specific[gene][sg][0]
        values.add(f"mirna_{key}_celltype", celltype, spec_src)
        values.add(f"mirna_{key}_tissue", tissue, spec_src)
        values.add(f"mirna_{key}_lfc", lfc, spec_src,
                   "sign convention LAR - HC, so positive = higher in flight")

    for _, gene in CROSS_TISSUE_PAIRS:
        key = gene.lower()
        values.add(f"mirna_{key}_units", n_units(gene), src)
        if not n_units(gene):
            continue
        entries = ct_specific.get(gene, {}).get(sg, [])
        celltype, tissue, lfc = (entries[0] if len(entries) == 1
                                 else (sorted(units[(sg, gene)])[0].split("|")
                                       + [float("nan")])[:3])
        values.add(f"mirna_{key}_celltype", celltype, spec_src)
        values.add(f"mirna_{key}_tissue", tissue, spec_src)
        values.add(f"mirna_{key}_lfc", lfc, spec_src,
                   "sign convention LAR - HC, so positive = higher in flight")

    values.add("mirna_tissues_not_here", ["kidney", "spleen", "thymus"],
               "PaperDraft/paper.qmd Data Exclusion",
               "of the companion study's 13 organs, those absent here")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--method", default="limma-voom")
    ap.add_argument("--values-tsv", metavar="PATH",
                    help="also write the Discussion numbers the manuscript "
                         "quotes to PATH, keyed, for PaperDraft/paper.qmd")
    ap.add_argument("--data-s11", metavar="PATH",
                    help="also write Data S11, the per-cell-type table the "
                         "Discussion cites for these target sets")
    args = ap.parse_args()

    units, tissues, up, down, all_units, n_files = read_degs(args.method)
    print(f"method = {args.method};  {n_files} tissue tables read")
    print("sign convention: LAR - HC, so 'down' = lower in flight\n")
    for sg, lab in CONTRASTS:
        print(f"  {lab:<22}{len(all_units[sg]):>4} cell type x tissue units "
              f"with >=1 DEG")

    ct_specific = read_specific("Analysis/Celltype_Specific_Space.csv")
    cc_specific = read_specific("Analysis/Cellcluster_Specific_Space.csv")
    ti_specific = read_specific("Analysis/Tissue_Specific_Space.csv")

    for g, note in RENAMED.items():
        print(f"\nNOTE symbol: {g} — {note}")

    print("\n" + "=" * 74)
    print("A. Fig. 5a targets (35 most heavily miRNA-targeted mRNAs, FL vs HGC)")
    print("=" * 74)
    for sg, lab in CONTRASTS:
        report_set("Fig. 5a targets", FIG5A, sg, lab, units, tissues, up, down,
                   ct_specific, cc_specific, ti_specific)
    report_specific_detail(FIG5A, "Fig. 5a targets", ct_specific, "")

    print("\n" + "=" * 74)
    print("B. Fig. 7e targets (49 mRNAs targeted by age-dependent miRNAs)")
    print("=" * 74)
    for sg, lab in CONTRASTS:
        report_set("Fig. 7e targets", FIG7E, sg, lab, units, tissues, up, down,
                   ct_specific, cc_specific, ti_specific)
    report_specific_detail(FIG7E, "Fig. 7e targets", ct_specific, "4")
    report_specific_detail(FIG7E, "Fig. 7e targets", ct_specific, "9")

    print("\n" + "=" * 74)
    print("C. Transcription factors among the targets")
    print("=" * 74)
    tfs = TFS_FIG5A + TFS_FIG7E + TFS_OTHER
    for sg, lab in CONTRASTS:
        report_set("TF targets", tfs, sg, lab, units, tissues, up, down,
                   ct_specific, cc_specific, ti_specific)
    for sg, lab in CONTRASTS:
        print(f"\n  --- {lab} ---")
        report_specific_detail(tfs, "TF targets", ct_specific, sg)

    print("\n" + "=" * 74)
    print("D. The three cross-tissue miRNA-mRNA pairs")
    print("=" * 74)
    for mir, gene in CROSS_TISSUE_PAIRS:
        print(f"\n  {mir} -> {gene}")
        for sg, lab in CONTRASTS:
            n = len(units.get((sg, gene), ()))
            if not n:
                print(f"    {lab:<22}not DE in any cell type")
                continue
            ts = sorted(tissues[(sg, gene)])
            u, d = len(up.get((sg, gene), ())), len(down.get((sg, gene), ()))
            print(f"    {lab:<22}{n} units, {len(ts)} tissues "
                  f"({u} up / {d} down): {', '.join(ts)}")
            for key in sorted(units[(sg, gene)]):
                ct, tissue = key.split("|")
                print(f"      {ct:<42}{tissue}")

    print("\n" + "=" * 74)
    print("E. Which cell types carry the calls, against per-cell-type DEG burden")
    print("=" * 74)
    burden = {k: len({g for (s, g), v in units.items() if s == "" and k in v})
              for k in all_units[""]}
    ranked = sorted(burden, key=lambda k: -burden[k])
    cutoff = max(1, len(ranked) // 4)
    well_powered = set(ranked[:cutoff])
    print(f"\n  {len(ranked)} units with >=1 DEG in the pooled contrast; "
          f"top quartile = {cutoff} units")
    print(f"  burden range: {burden[ranked[0]]} ({ranked[0]}) down to "
          f"{burden[ranked[-1]]}")

    for label, genes in (("Fig. 5a", FIG5A), ("Fig. 7e", FIG7E),
                         ("TF targets", TFS_FIG5A + TFS_FIG7E + TFS_OTHER)):
        hits = collections.Counter()
        in_wp = 0
        total = 0
        for g in genes:
            for key in units.get(("", g), ()):
                hits[key] += 1
                total += 1
                if key in well_powered:
                    in_wp += 1
        if not total:
            continue
        print(f"\n  {label}: {total} gene x unit calls, "
              f"{in_wp} ({100 * in_wp / total:.0f}%) in the top-quartile units")
        print(f"    {'cell type | tissue':<58}{'target':>7}{'all DEG':>9}")
        for key, n in hits.most_common(12):
            print(f"    {key:<58}{n:>7}{burden[key]:>9}")
    print("\n  If the right-hand column tracks the middle one, the apparent "
          "localisation\n  of the targets is largely a statement about where "
          "this design has power.")

    print("\n" + "=" * 74)
    print("Caveats that bound every number above:")
    print("  - lookup, not a test of miRNA-mediated regulation; the two")
    print("    modalities were measured in different animals of one mission")
    print("  - targets are TargetScan predictions; the miRNA study validated")
    print("    9,569 of 62,754 pairs against TarBase 9 / miRTarBase 2025")
    print("  - cell types within a tissue share animals and are not independent")
    print("  - kidney, spleen and thymus are in the miRNA study but not here")
    print("=" * 74)

    if args.data_s11:
        write_data_s11(args.data_s11, args.method,
                       sorted(set(FIG5A) | set(FIG7E)
                              | {g for _, g in CROSS_TISSUE_PAIRS}))

    if args.values_tsv:
        sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                        "Functions"))
        from paper_values import PaperValues
        values = PaperValues()
        emit_values(values, args, units, tissues, up, down, all_units,
                    ct_specific)
        values.write(args.values_tsv)

if __name__ == "__main__":
    main()
