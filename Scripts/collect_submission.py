#!/usr/bin/env python3
"""Collect every manuscript figure and table, and the rendered manuscript,
into one folder, named by its manuscript number.

WHY THIS EXISTS. The pipeline's output paths are historical. A figure's folder
name is the number it had when the rule was written, not the number it carries
in the paper, and after two merges of the supplement -- 24 figures to 17 on
2026-12-08, 17 to 14 on 2026-12-09 -- almost none of them agree any more.
Fig. S10 comes out of Figure3/, Fig. S13 out of Supplementary/ without a
numbered folder, and the assembled figures keep their own numbering only
because assemble_figures.R was renumbered with the merge. Renaming those
folders would mean editing every rule that writes into them, so instead this
step copies the files out into Submission/ under the names the manuscript uses.

Nothing here reads a Seurat object or a result table -- it is file copying, and
it is safe to run on a laptop.

    python3 Scripts/collect_submission.py --check   # report only, copy nothing
    python3 Scripts/collect_submission.py           # copy into Submission/

THE MANIFEST BELOW IS THE AUTHORITY linking manuscript number to file. If a
figure is renumbered again, change it here and in PaperDraft/FIGURE_PLAN.md
together.
"""

from __future__ import annotations

import argparse
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PLOTS = ROOT / "Plots_For_Paper"
TABLES = ROOT / "SupplementaryTables"
OUT = ROOT / "Submission"

ASSEMBLED = {
    "Fig_1": "Overview_Variance",
    "Fig_2": "SpaceResponse_Recurrent",
    "Fig_3": "SpaceSpecificity",
    "Fig_4": "AgeResponse_Pathways",
    "Fig_S4": "PooledVsStrata",
    "Fig_S5": "AnalysisStability",
    "Fig_S6": "RecurrentGenesDetail",
    "Fig_S7": "PathwayAlternatives",
    "Fig_S8": "CellChatSCAT",
    "Fig_S9": "TissueClusterSpecificDetail",
    "Fig_S11": "AgeBurdenAndPathways",
    "Fig_S12": "InteractionModel",
    "Fig_S14": "SimilarityAndSpecificity",
    "Fig_S15": "InteractionPerMouse",
}

STANDALONE = {
    "Fig_S1": "Supplementary/S1/Preprocessing_QC.pdf",
    "Fig_S2": "Supplementary/S2/MarkerDotplots.pdf",
    "Fig_S3": "Supplementary/S3/ClusterComposition.pdf",
    "Fig_S10": "Figure3/Pathways_CellCluster_Supplement.pdf",
    "Fig_S13": "Supplementary/FigureS_WilcoxAgeSecondary.pdf",
}

TABLE_PREFIXES = [f"DataS{i}_" for i in range(1, 14)]

FIGURE_SUFFIXES = (".pdf", ".png", ".svg")
REQUIRED_SUFFIX = ".pdf"

MANUSCRIPT = {"Manuscript.md": "PaperDraft/paper.md"}

def collect_assembled() -> list[tuple[str, Path, str]]:
    """(target stem, source path, note) for each assembled figure."""
    out = []
    for target, stem in ASSEMBLED.items():
        for suffix in FIGURE_SUFFIXES:
            src = PLOTS / "Assembled" / f"{stem}{suffix}"
            out.append((target + suffix, src, f"assembled: {stem}{suffix}"))
    return out

def collect_standalone() -> list[tuple[str, Path, str]]:
    out = []
    for target, rel in STANDALONE.items():
        src = PLOTS / rel
        out.append((target + src.suffix, src, f"standalone: {rel}"))
        for suffix in FIGURE_SUFFIXES:
            if suffix == src.suffix:
                continue
            companion = src.with_suffix(suffix)
            if companion.exists():
                out.append((target + suffix, companion,
                            f"standalone: {companion.relative_to(PLOTS)}"))
    return out

def collect_manuscript() -> list[tuple[str, Path, str]]:
    """(target name, source path, note) for the rendered manuscript."""
    return [(name, ROOT / rel, f"rendered: {rel}")
            for name, rel in MANUSCRIPT.items()]

def collect_tables() -> list[tuple[str, Path, str]]:
    out = []
    for prefix in TABLE_PREFIXES:
        hits = sorted(TABLES.glob(prefix + "*"))
        gz = [h for h in hits if h.name.endswith(".gz")]
        plain = [h for h in hits if not h.name.endswith(".gz")]
        chosen = gz[0] if gz else (plain[0] if plain else None)
        label = prefix.rstrip("_")
        if chosen is None:
            out.append((label, TABLES / (prefix + "*"), "MISSING"))
        else:
            out.append((chosen.name, chosen, f"table: {label}"))
    return out

TITLES = {
    "Fig_1": "Flight condition accounts for more of the transcriptional variance "
             "across mouse organs than age group does",
    "Fig_2": "Post-flight transcriptional differences recur across tissues and "
             "cell types and are dominated by ribosomal and "
             "oxidative-phosphorylation genes",
    "Fig_3": "Specificity of the post-flight differences by cell type, "
             "cell-type cluster and tissue",
    "Fig_4": "Ageing on the ground and after flight engages the same pathways "
             "but does not reproduce cell type by cell type",
    "Fig_S1": "Preprocessing and quality control",
    "Fig_S2": "Marker gene expression across tissues",
    "Fig_S3": "Composition of the dataset",
    "Fig_S4": "Why the pooled contrast recovers more genes than the age strata",
    "Fig_S5": "Analysis choices and their stability",
    "Fig_S6": "The recurrent genes in detail",
    "Fig_S7": "Pathway results under other gene sets and by age stratum",
    "Fig_S8": "Inferred cell-cell signalling in subcutaneous adipose tissue",
    "Fig_S9": "Tissue- and cluster-specific differences in detail",
    "Fig_S10": "Over-representation analysis of the cell cluster-specific genes",
    "Fig_S11": "Age effects: gene-level burden and pathway enrichment",
    "Fig_S12": "The condition x age interaction model and its validation",
    "Fig_S13": "The cell-level Wilcoxon age analysis as a secondary, "
               "hypothesis-generating method",
    "Fig_S14": "Transcriptional similarity and the specificity score",
    "Fig_S15": "The condition x age interaction calls, animal by animal",
}

def write_manifest(groups) -> None:
    """One table mapping each manuscript number to the file it came from.

    Written on every copy so it cannot drift from the folder it describes.
    """

    def sort_key(name: str):
        stem = name.split(".")[0]
        if not stem.startswith("Fig_"):
            return (2, 0, name)
        tag = stem[4:]
        return (1, int(tag[1:]), tag) if tag.startswith("S") else (0, int(tag), tag)

    lines = [
        "# Submission folder",
        "",
        "Generated by `Scripts/collect_submission.py`. **Do not edit by hand** —",
        "it is overwritten on every run. The originals under `Plots_For_Paper/`",
        "are untouched; these are copies renamed to the manuscript's numbers.",
        "",
        "The source paths below are historical and mostly do NOT match the",
        "figure number: a figure's folder is the number it carried when its rule",
        "was written. The supplement was merged twice, from 24 figures to 17 on",
        "2026-12-08 and from 17 to 14 on 2026-12-09, which is why e.g. Fig. S10",
        "comes out of `Figure3/`. The supplement is now S1-S15. S15 is "
        "the per-animal view of the interaction calls added for reviewer "
        "R2.2; it is appended rather than placed beside the other interaction "
        "panels because S12 has no room left on the page. The leading-edge "
        "clustering was panel E of S7 until 2026-12-10, was briefly a figure "
        "of its own, and was removed on 2026-12-11: it supported no Results "
        "claim, and the grouping it showed is specified in the Methods and "
        "applies only to the two Gene Ontology panels of S7.",
        "",
        "## Figures",
        "",
        "| Manuscript | Title | Source |",
        "|---|---|---|",
    ]
    seen = set()
    figs = [i for t, items, _ in groups if t == "Figures" for i in items]
    for name, src, _ in sorted(figs, key=lambda i: sort_key(i[0])):
        stem = name.split(".")[0]
        if stem in seen or not name.endswith(".pdf"):
            continue
        seen.add(stem)
        try:
            rel = src.relative_to(ROOT)
        except ValueError:
            rel = src
        mark = "" if src.exists() else " **(missing)**"
        lines.append(f"| {stem.replace('_', ' ')} | {TITLES.get(stem, '')} | `{rel}`{mark} |")

    lines += ["", "## Tables", "", "| File | Source |", "|---|---|"]
    for name, src, note in [i for t, items, _ in groups if t == "Tables" for i in items]:
        if note == "MISSING":
            continue
        lines.append(f"| {name} | `{src.relative_to(ROOT)}` |")

    lines += ["", "## Manuscript", "", "| File | Source |", "|---|---|"]
    for name, src, _ in [i for t, items, _ in groups
                         if t == "Manuscript" for i in items]:
        mark = "" if src.exists() else " **(missing)**"
        lines.append(f"| {name} | `{src.relative_to(ROOT)}`{mark} |")

    lines += [
        "",
        "## Supplementary table numbering",
        "",
        "The supplement carries one series, Data S1-S13, numbered in the order",
        "the manuscript first cites each table (renumbered 2026-12-13). Data S1",
        "(sample metadata and per-sample quality control) is the first",
        "supplementary table; the GSEA ranking-robustness table, previously the",
        "lone `TableS2_`, joined the Data S series on 2026-12-10 and is now",
        "Data S12. There is no separate `Table S` series.",
        "",
    ]
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "MANIFEST.md").write_text("\n".join(lines))

def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true",
                    help="report what is present and missing; copy nothing")
    args = ap.parse_args()

    groups = [
        ("Figures", collect_assembled() + collect_standalone(), OUT / "Figures"),
        ("Tables", collect_tables(), OUT / "Tables"),
        ("Manuscript", collect_manuscript(), OUT / "Manuscript"),
    ]

    missing: list[str] = []
    copied = 0

    for title, items, dest in groups:
        print(f"\n{title}")
        print("-" * len(title))
        for name, src, note in items:
            if not src.exists():
                is_companion = (name.endswith(FIGURE_SUFFIXES)
                                and not name.endswith(REQUIRED_SUFFIX))
                severity = "missing" if is_companion else "MISSING"
                if severity == "MISSING":
                    missing.append(f"{name}  <- {note}")
                print(f"  {severity:8s} {name:18s} {note}")
                continue
            print(f"  ok       {name:18s} {note}")
            if not args.check:
                dest.mkdir(parents=True, exist_ok=True)
                shutil.copy2(src, dest / name)
                copied += 1

    if not args.check:
        write_manifest(groups)

    print()
    if args.check:
        print(f"check only — nothing copied. {len(missing)} required file(s) missing.")
    else:
        print(f"copied {copied} file(s) into {OUT.relative_to(ROOT)}/")

    if missing:
        print("\nMISSING (required):")
        for m in missing:
            print(f"  {m}")
        print("\nIf these are the assembled figures, the assembly step has not "
              "run since the outputs were cleared:")
        print("    snakemake --use-conda -c1 plotting_all")

    stray = sorted(q.name for q in TABLES.glob("TableS*_*"))
    if stray:
        print("\nNOTE: the supplement should carry one series, Data S1-S13, but "
              "SupplementaryTables/ also holds: " + ", ".join(stray) +
              ". Renumber into the Data S series or remove.")

    return 1 if missing else 0

if __name__ == "__main__":
    sys.exit(main())
