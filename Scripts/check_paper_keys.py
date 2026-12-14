#!/usr/bin/env python3
"""Check that every value PaperDraft/paper.qmd quotes is actually emitted.

A missing key stops the Quarto render, but only after the pipeline has run.
This check is static -- it reads the sources, not the data -- so it answers in
a second, over the mount, before anything is rebuilt.

Reports, per key:
  MISSING   quoted by paper.qmd, emitted by nothing. The render will fail.
  UNUSED    emitted but not quoted. Harmless; usually a value tagged ahead of
            the prose that will use it.

Usage, from the pipeline root:
    python3 -I Scripts/check_paper_keys.py
Exit status is non-zero when a key is missing, so it can gate a build.
"""

import re
import sys

QMD = "PaperDraft/paper.qmd"
EMITTERS = [
    ("Scripts/generate_results_stats.R",  r'pv\("([a-z0-9_]+)"'),
    ("Scripts/report_gene_frequency.py",  r'values\.add\("([a-z0-9_]+)"'),
    ("Scripts/report_interaction_fdr.py", r'v\.add\("([a-z0-9_]+)"'),
    ("Scripts/report_deg_summary.py",     r'v\.add\("([a-z0-9_]+)"'),
    ("Scripts/report_gsea_age_values.py", r'"(gsea_[a-z0-9_]+)"'),
    ("Scripts/report_specificity_score_values.py", r'pv\.add\("([a-z0-9_]+)"'),
    ("Scripts/report_pathway_categories.R", r'pv\("([a-z0-9_]+)"'),
    ("Scripts/analysis_heart_immune_composition.R", r'pv\("([a-z0-9_]+)"'),
    ("Scripts/report_fig4_breadth_values.R", r'pv\("([a-z0-9_]+)"'),
    ("Scripts/report_mirna_target_celltypes.py", r'values\.add\("([a-z0-9_]+)"'),
]

EMITTED_TSV = ["Paper_Numbers/values/ora_terms.tsv",
               "Paper_Numbers/values/mirna_targets.tsv"]

DYNAMIC = (
    [f"gsea_{slot}_{suffix}"
     for slot in ("age", "ags")
     for suffix in ("calls", "terms", "units", "top_terms", "top_breadth",
                    "top_ribosomal_n", "max_breadth", "immune_terms",
                    "immune_up", "immune_down", "immune_top_term",
                    "immune_top_breadth", "immune_top_terms",
                    "immune_top_breadths", "lipid_terms", "lipid_up",
                    "lipid_down")] +
    [f"ov2_{label}_{suffix}"
     for label in ("gliacell", "immunecell", "endothelialcell")
     for suffix in ("pct", "cells")]
    + [f"gene_{gene}_{suffix}"
       for gene in ("ahnak", "rbm3", "cirbp")
       for suffix in ("units", "tissues_n", "tissues", "up", "down")]
    + [f"spec_ct_{pop}_{suffix}"
       for pop in ("atria_cardiac", "limb_fastmuscle", "cerebellar_granule")
       for suffix in ("genes", "n", "up")]
    + [f"spec_cluster_{cl}_top_{suffix}"
       for cl in ("endo", "stem")
       for suffix in ("genes", "n")]
    + [f"aucc_{comparison}_{suffix}"
       for comparison in ("spy_spo", "age_ags")
       for suffix in ("n", "median", "null", "same_sign_pct")]
    + [f"{stratum}_{suffix}"
       for stratum in ("spy", "spo")
       for suffix in ("same_dir_n", "also_sig_n", "opposite_n",
                      "not_fitted_n", "untestable_n")]
    + ["meta_generated", "meta_deg_method"]
)

def main():
    qmd = re.sub(r"<!--.*?-->", "", open(QMD, encoding="utf-8").read(), flags=re.S)
    used = set(re.findall(r'n(?:_all|_source)?\("([a-z0-9_]+)"\)', qmd))

    emitted = set(DYNAMIC)
    for tsv in EMITTED_TSV:
        try:
            with open(tsv, encoding="utf-8") as handle:
                next(handle, None)
                emitted |= {line.split("\t", 1)[0] for line in handle if line.strip()}
        except OSError:
            print(f"note: {tsv} not found; its keys cannot be checked statically")

    for path, pattern in EMITTERS:
        try:
            emitted |= set(re.findall(pattern, open(path, encoding="utf-8").read()))
        except FileNotFoundError:
            sys.exit(f"emitter not found: {path} — run from the pipeline root")

    missing = sorted(used - emitted)
    unused = sorted(emitted - used)

    print(f"{len(used)} keys quoted by {QMD}; {len(emitted)} emitted\n")
    if missing:
        print("MISSING — the render will fail on these:")
        for key in missing:
            print(f"  {key}")
    else:
        print("MISSING: none")
    print(f"\nUNUSED (tagged, not yet quoted): {len(unused)}")
    for key in unused:
        print(f"  {key}")

    for count, _ in [(len(re.findall(r"\blit\(", qmd)), None)]:
        print(f"\nliteral numbers not derived from the pipeline: {count}"
              f"  (listed in the rendered paper's provenance appendix)")

    return 1 if missing else 0

if __name__ == "__main__":
    sys.exit(main())
