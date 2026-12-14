#!/usr/bin/env python3
"""Export the reproducible core of the Space Mice single-cell pipeline.

Copies the code, configuration and conda environment definitions needed to
re-run the workflow from raw data into a fresh directory, and leaves out
generated results, manuscript drafts and reviewer correspondence.

The file set is not taken from git: several files the pipeline cannot run
without are untracked or gitignored (Scripts/Functions/Plots_theme.R is sourced
by 60+ plotting scripts, rules/paper.Snakefile and ~40 Scripts/* are untracked).
Selection therefore works in two phases:

  1. seed   - explicit per-directory rules below (SEED_TREES, SEED_FILES, ...)
  2. closure- transitively follow references found inside the seeded files
              (source("..."), script:, conda:, include:, and any quoted
              repo-relative path that exists and is not a result file)

Anything the closure pulls in is reported, so a new dependency shows up in the
summary instead of silently appearing or silently going missing.

Usage:
    python3 Scripts/export_core_pipeline.py --dest ../Space_Mice_Core
    python3 Scripts/export_core_pipeline.py --dest ../Space_Mice_Core --dry-run
    python3 Scripts/export_core_pipeline.py --dest ../Space_Mice_Core --keep-comments
"""

from __future__ import annotations

import argparse
import ast
import hashlib
import re
import shutil
import subprocess
import sys
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent

@lru_cache(maxsize=None)
def _is_file(path: Path) -> bool:
    """Memoised is_file(); the same candidates recur across many scripts."""
    return path.is_file()

SEED_TREES: list[tuple[str, set[str]]] = [
    ("Scripts", {".R", ".py", ".sh"}),
    ("Scripts/CellTypeMarkers", {".txt", ".tsv", ".csv"}),
    ("Scripts/Functions", {".R", ".py"}),
    ("Plotting", {".R"}),
    ("rules", {".Snakefile", ".smk", ""}),
    ("envs", {".yml", ".yaml", ".md"}),
    ("profile", {".yaml", ".yml"}),
    ("data", {".csv"}),
]

SEED_FILES: list[str] = [
    "README.md",
    "Snakefile",
    "general.config.yaml",
    "analysis.config.yaml",
    "annotation.config.yaml",
    "preprocessing.config.yaml",
    "CheckAndFixAnnotation/PlotMarkers_Overview.R",
    "CheckAndFixAnnotation/GetMarkers_Supplementary.R",
    "PaperDraft/paper.qmd",
    "PaperDraft/_paper_setup.R",
    "PaperDraft/README_generated_paper.md",
]

PRECOMPUTED_INPUTS: list[tuple[str, int, str]] = [
    ("data/precomputed/sample_qc_stats__*.csv", 23,
     "per-sample QC statistics, one per tissue (Figure S1, Data S1)"),
    ("data/precomputed/cells_per_mouse_per_celltype.csv", 1,
     "per-mouse cell counts and eligibility flags (Table 1)"),
    ("data/precomputed/aucc_concordance.csv", 1,
     "threshold-free DE concordance (Results AUCC values)"),
    ("data/precomputed/README.md", 1,
     "what each of these is and why it is not rebuilt"),
]

REFERENCE_DATA: list[str] = [
    "m2.all.v2026.1.Mm.symbols.gmt",
    "m5.go.v2026.1.Mm.symbols.gmt",
    "mh.all.v2026.1.Mm.symbols.gmt",
]

ASSET_FILES: list[str] = [
    "Plots_For_Paper/earth.svg",
    "Plots_For_Paper/iss.svg",
    "Plots_For_Paper/Fig1a_OverviewGroups.svg",
    "Plots_For_Paper/Fig1b_TimelineOverview.svg",
    "Plots_For_Paper/Plots_old_for_reference/DataS2_SampleRemoval.xlsx",
]

UNREFERENCED_EXTRAS: list[str] = [
    "go_bp.gmt",
    "hallmarks.gmt",
    "MarkerDB",
]

EXCLUDE_DIRS: set[str] = {
    ".git", ".claude", ".quarto", ".snakemake", ".ora_tmp", "__pycache__",
    ".Rproj.user", ".ipynb_checkpoints",
    "Results", "Analysis", "_Analysis", "Archive", "logs", "provenance",
    "Submission", "SupplementaryTables", "Paper_Numbers",
    "Plots_For_Paper", "Plots_For_Paper__RevisionOld", "Plots_For_Paper_old",
    "ServerFiles", "ServerFiles_Updated",
    "query_h5ad", "celltypist_models_tm", "tabula_muris",
    "_annotation_validation", "_ManualAnnotation_Marker",
    "ManualAnnotation_Marker",
    "_archive",
}

EXCLUDE_ROOT_CSVS: set[str] = {
    "Age_Specific.csv", "Cellcluster_Specific_Age.csv",
    "Cellcluster_Specific_Space.csv", "Celltype_Specific_Age.csv",
    "Celltype_Specific_Space.csv", "Space_Overlap.csv",
    "Tissue_Specific_Age.csv", "Tissue_Specific_Space.csv",
    "__celltype_info.csv",
}

EXCLUDE_FILES: set[str] = {
    "Test.R", "TestAutomaticAnnotation.R", "TestMixedAgeCondition.R",
    "CleanRDS.R", "methods.txt", "SUBMISSION_TODO.md", "paper_numbers.md",
    "habilitation_framework_reviewed.md",
}

EXCLUDE_PATTERNS: list[re.Pattern] = [
    re.compile(r"^\.fuse_hidden"),
    re.compile(r"^\.nfs"),
    re.compile(r"^\.~lock\."),
    re.compile(r"^Answer to reviewers", re.IGNORECASE),
    re.compile(r"_superseded"),
    re.compile(r"^_", re.IGNORECASE),
    re.compile(r"\.(rds|h5ad|loom|pdf|png|svg|docx|xlsx|html|RData|Rhistory|pyc)$",
               re.IGNORECASE),
]

EXCLUDE_PATTERN_EXEMPTIONS: set[str] = {"PaperDraft/_paper_setup.R"}

STRIP_SUFFIXES: set[str] = {".R", ".py", ".Snakefile", ".smk", ".sh"}

TEXT_SUFFIXES: set[str] = {
    ".R", ".py", ".Snakefile", ".smk", ".sh", ".qmd", ".yml", ".yaml", ".md", "",
}

RELOCATIONS: dict[str, str] = {
    "Scripts/Functions/Plots_theme.R": "Scripts/Functions/Plots_theme.R",
    "Scripts/Integrate_Tissues.R": "Scripts/Integrate_Tissues.R",
    "Scripts/Calculate_QPCA_PerCelltype.R":
        "Scripts/Calculate_QPCA_PerCelltype.R",
}

CLOSURE_SUFFIXES: set[str] = {
    ".R", ".py", ".sh", ".Snakefile", ".smk", ".yml", ".yaml",
    ".csv", ".tsv", ".txt", ".gmt", ".Rmd", ".qmd",
}

def is_excluded(rel: Path) -> bool:
    """True if a repository-relative path must not be exported."""
    parts = rel.parts
    if any(part in EXCLUDE_DIRS for part in parts[:-1]):
        return True
    name = rel.name
    if name in EXCLUDE_FILES:
        return True
    if len(parts) == 1 and name in EXCLUDE_ROOT_CSVS:
        return True
    if rel.as_posix() in EXCLUDE_PATTERN_EXEMPTIONS:
        return False
    return any(pattern.search(name) for pattern in EXCLUDE_PATTERNS)

def seed_selection(root: Path, missing_seeds: list[str]) -> set[Path]:
    """Files picked by the explicit rules, before dependency closure.

    Any individually named file that has gone missing is appended to
    `missing_seeds` rather than skipped silently: a renamed asset would
    otherwise drop out of the export unnoticed.
    """
    selected: set[Path] = set()

    for tree, suffixes in SEED_TREES:
        tree_path = root / tree
        if not tree_path.is_dir():
            continue
        for path in sorted(tree_path.rglob("*")):
            if not path.is_file():
                continue
            rel = path.relative_to(root)
            if is_excluded(rel) or path.suffix not in suffixes:
                continue
            selected.add(rel)

    for name in SEED_FILES + ASSET_FILES:
        if (root / name).is_file():
            selected.add(Path(name))
        else:
            missing_seeds.append(name)

    return selected

def seed_precomputed(root: Path, counts: list[tuple[str, int, int, str]]) -> set[Path]:
    """Files matched by PRECOMPUTED_INPUTS, with the count found recorded.

    The count goes into `counts` whether or not it matches, so the summary can
    confirm the expected number as well as report a shortfall.
    """
    selected: set[Path] = set()
    for pattern, expected, description in PRECOMPUTED_INPUTS:
        matches = sorted(root.glob(pattern))
        selected |= {path.relative_to(root) for path in matches if path.is_file()}
        counts.append((pattern, len(matches), expected, description))
    return selected

_QUOTED = re.compile(
    r'"(?P<d>(?:[^"\\\n]|\\.)*)"'
    r"|'(?P<s>(?:[^'\\\n]|\\.)*)'"
)

_BARE_PATH = re.compile(
    r"(?:\.\./)?(?:Scripts|Plotting|rules|envs|data|profile|Unknown_Rscripts"
    r"|CheckAndFixAnnotation|PaperDraft)/[\w./-]+\.\w+"
)

def _plausible_path(candidate: str) -> str | None:
    """Normalise one candidate, or None if it cannot be a repo file we export.

    Candidates are filtered down to plausible file names here rather than by
    the caller: the project sits on an NFS mount where a stat() costs
    milliseconds, and testing every quoted string (column names, labels, hex
    colours) is tens of thousands of stats.
    """
    if not candidate or "{" in candidate or "*" in candidate:
        return None
    if candidate.startswith("/") or candidate.startswith("~"):
        return None
    candidate = candidate[3:] if candidate.startswith("../") else candidate
    if "." not in candidate.rsplit("/", 1)[-1]:
        return None
    if ("." + candidate.rsplit(".", 1)[-1]) not in CLOSURE_SUFFIXES:
        return None
    return candidate

def referenced_paths(text: str) -> set[str]:
    """Repo-relative paths a source file names.

    Covers source("..."), Snakemake's script:/conda:/include: and
    read.csv("data/colors.csv") in one pass, since all of them are quoted
    literals; a quoted literal is also split on whitespace, because
    shell: "Rscript Scripts/Integrate_Tissues.R" hides a real
    dependency inside a command line. Unquoted paths are matched separately.
    """
    found: set[str] = set()

    for match in _QUOTED.finditer(text):
        literal = match.group("d") if match.group("d") is not None else match.group("s")
        if not literal:
            continue
        for token in literal.split():
            candidate = _plausible_path(token)
            if candidate:
                found.add(candidate)

    for match in _BARE_PATH.finditer(text):
        candidate = _plausible_path(match.group(0))
        if candidate:
            found.add(candidate)

    return found

def close_over_dependencies(root: Path, seed: set[Path]) -> tuple[set[Path], set[Path]]:
    """Follow references out of the seeded files until nothing new appears.

    Returns (full selection, files added by the closure).
    """
    selected = set(seed)
    added: set[Path] = set()
    queue = sorted(seed)

    while queue:
        rel = queue.pop()
        path = root / rel
        if path.suffix not in {".R", ".py", ".Snakefile", ".smk", ".qmd", ".sh"}:
            continue
        if path.resolve() == Path(__file__).resolve():
            continue
        try:
            text = path.read_text(encoding="utf-8", errors="replace")
        except OSError:
            continue

        for candidate in referenced_paths(text):
            cand_rel = Path(candidate)
            if cand_rel in selected or is_excluded(cand_rel):
                continue
            if not _is_file(root / cand_rel):
                continue
            selected.add(cand_rel)
            added.add(cand_rel)
            queue.append(cand_rel)

    return selected, added

@dataclass
class StripResult:
    text: str
    removed_lines: int = 0
    unterminated_string: bool = False

def _split_code_and_comment(
    line: str, state: str | None, triple_quotes: bool, word_start_only: bool
) -> tuple[str, str | None, str | None]:
    """Split one line into (code, comment, string state carried to the next).

    `state` is the delimiter of a string literal left open by an earlier line.
    A "#" only starts a comment when it is not inside a string, which is what
    keeps hex colours ("#E64B35", 331 of them in this project) intact.
    """
    i = 0
    while i < len(line):
        if state is not None:
            if line.startswith(state, i):
                i += len(state)
                state = None
                continue
            if line[i] == "\\":
                i += 2
                continue
            i += 1
            continue

        if triple_quotes and (line.startswith('"""', i) or line.startswith("'''", i)):
            state = line[i:i + 3]
            i += 3
            continue
        char = line[i]
        if char in "\"'":
            state = char
            i += 1
            continue
        if char == "#":
            if word_start_only and i > 0 and not line[i - 1].isspace():
                i += 1
                continue
            return line[:i], line[i:], state
        i += 1

    return line, None, state

def strip_comments(text: str, suffix: str) -> StripResult:
    """Remove "#" comments, keeping the shebang and tool pragmas.

    Python/Snakemake docstrings are string literals rather than comments and
    are left in place: removing a function's only body statement would break
    the file.
    """
    python_like = suffix in {".py", ".Snakefile", ".smk"}
    shell_like = suffix == ".sh"
    keep = re.compile(r"^#\s*(?:noqa|nolint|type:|pylint:|pragma:|fmt:|!)")

    out: list[str] = []
    state: str | None = None
    removed = 0

    lines = text.split("\n")
    for index, line in enumerate(lines):
        code, comment, state = _split_code_and_comment(
            line, state, triple_quotes=python_like, word_start_only=shell_like
        )

        if state is not None and len(state) == 1 and python_like and not line.endswith("\\"):
            state = None

        if comment is None:
            out.append(line)
            continue
        if index == 0 and comment.startswith("#!"):
            out.append(line)
            continue
        if keep.match(comment.strip()):
            out.append(line)
            continue

        if code.strip() == "":
            removed += 1
            continue
        out.append(code.rstrip())

    text_out = "\n".join(out)
    text_out = re.sub(r"\n{3,}", "\n\n", text_out).lstrip("\n")
    if text.endswith("\n") and not text_out.endswith("\n"):
        text_out += "\n"

    return StripResult(text_out, removed, state is not None)

@dataclass
class ExportReport:
    copied: list[Path] = field(default_factory=list)
    closure_added: list[Path] = field(default_factory=list)
    stripped_lines: int = 0
    strip_skipped: list[Path] = field(default_factory=list)
    missing_refs: list[tuple[str, str]] = field(default_factory=list)
    parse_failures: list[tuple[str, str]] = field(default_factory=list)
    relocations: dict[str, str] = field(default_factory=dict)
    path_rewrites: int = 0
    stale_paths: list[tuple[str, str]] = field(default_factory=list)
    missing_seeds: list[str] = field(default_factory=list)
    precomputed: list[tuple[str, int, int, str]] = field(default_factory=list)
    cleaned: int = 0
    clean_skipped: bool = False

def verify_references(dest: Path, selection: set[Path], report: ExportReport) -> None:
    """Report code/config references that did not make it into the export.

    Data under the configured data_root lives outside the repository and is
    expected to be missing here, so only code and configuration suffixes are
    checked.
    """
    checked = {".R", ".py", ".Snakefile", ".smk", ".yml", ".yaml", ".gmt"}
    present = {rel.as_posix() for rel in selection}

    exporter = Path(__file__).resolve().relative_to(PROJECT_ROOT)
    for rel in sorted(selection):
        if rel.suffix not in {".R", ".py", ".Snakefile", ".smk", ".qmd"}:
            continue
        if rel == exporter:
            continue
        path = dest / rel
        if not path.is_file():
            continue
        text = path.read_text(encoding="utf-8", errors="replace")
        for candidate in referenced_paths(text):
            cand = Path(candidate)
            if cand.suffix not in checked or candidate in present:
                continue
            if _is_file(PROJECT_ROOT / cand):
                report.missing_refs.append((rel.as_posix(), candidate))

def verify_relocations(dest: Path, selection: set[Path], report: ExportReport) -> None:
    """Check that no reference to a moved file was left behind.

    A missed one fails at runtime rather than at export time (R's source() and
    a shell Rscript call both only break when the rule actually runs), so it is
    worth catching here.
    """
    exporter = Path(__file__).resolve().relative_to(PROJECT_ROOT)
    for old in RELOCATIONS:
        directory = old.split("/")[0] + "/"
        for rel in sorted(selection):
            if rel.suffix not in TEXT_SUFFIXES or rel.suffix in {".yml", ".yaml"}:
                continue
            if rel == exporter:
                continue
            path = dest / rel
            if not path.is_file():
                continue
            text = path.read_text(encoding="utf-8", errors="replace")
            if directory in text:
                report.stale_paths.append((rel.as_posix(), directory))
        break

def clean_obsolete(dest_selection: set[Path], dest: Path, report: ExportReport) -> None:
    """Delete only files a PREVIOUS export wrote that this one no longer ships.

    The destination is not scratch space: the pipeline is meant to be RUN there,
    so it also holds Results/, Paper_Numbers/, logs/ and, most expensively,
    .snakemake/conda/ with the built environments. An earlier version of this
    removed everything but .git/, which would have destroyed a run in progress
    and forced every conda environment to be rebuilt.

    MANIFEST.tsv from the previous export says exactly which files this script
    owns. Anything not in it was put there by someone or something else and is
    left alone. Without a manifest nothing is removed: stale-file detection
    needs a previous export to compare against, and guessing is how the whole
    directory got deleted.
    """
    manifest = dest / "MANIFEST.tsv"
    if not manifest.is_file():
        report.clean_skipped = True
        return

    previous: set[Path] = set()
    for line in manifest.read_text(encoding="utf-8", errors="replace").splitlines()[1:]:
        path = line.split("\t", 1)[0].strip()
        if path:
            previous.add(Path(path))

    for rel in sorted(previous - dest_selection):
        target = dest / rel
        if target.is_file():
            target.unlink()
            report.cleaned += 1

    protected = {".git", ".snakemake"}
    for directory in sorted(
        {(dest / rel).parent for rel in previous - dest_selection},
        key=lambda p: len(p.parts), reverse=True,
    ):
        while directory != dest and directory.is_dir():
            if any(part in protected for part in directory.relative_to(dest).parts):
                break
            if any(directory.iterdir()):
                break
            directory.rmdir()
            directory = directory.parent

def write_gitignore(dest: Path) -> None:
    """Write a .gitignore for the export rather than copying the project's.

    The source .gitignore excludes PaperDraft/ and paper_numbers.md, which are
    output there but source here -- copying it would leave paper.qmd untracked
    in a fresh repository.
    """
    asset_lines: list[str] = []
    seen: set[str] = set()
    for asset in ASSET_FILES:
        parts = Path(asset).parts
        for depth in range(1, len(parts)):
            directory = "/".join(parts[:depth])
            if directory not in seen:
                seen.add(directory)
                if depth > 1:
                    asset_lines.append(f"!{directory}/")
                asset_lines.append(f"{directory}/*")
        asset_lines.append(f"!{asset}")

    assets = "\n".join(asset_lines)
    content = f"""# Pipeline output
Results/
Analysis/
SupplementaryTables/
Paper_Numbers/
Submission/
ServerFiles/
logs/
provenance/

# Figures, except the hand-made assets the pipeline cannot rebuild
{assets}

# Build products of PaperDraft/paper.qmd
PaperDraft/paper.md
PaperDraft/paper.pdf
PaperDraft/paper.html

# Large data
*.rds
*.h5ad
*.loom

# Tooling state
.snakemake/
__pycache__/
*.pyc
.Rhistory
.RData
.Rproj.user/
"""
    (dest / ".gitignore").write_text(content, encoding="utf-8")

def verify_python_syntax(dest: Path, selection: set[Path], report: ExportReport) -> None:
    """Parse every exported .py file so a stripping bug cannot pass unnoticed.

    Snakefiles are not valid Python (rule blocks), and R needs an R session, so
    neither is parsed here; EXPORT_README.md gives the R command to run.
    """
    for rel in sorted(selection):
        if rel.suffix != ".py":
            continue
        path = dest / rel
        try:
            ast.parse(path.read_text(encoding="utf-8", errors="replace"), filename=str(path))
        except SyntaxError as error:
            report.parse_failures.append((rel.as_posix(), f"line {error.lineno}: {error.msg}"))

def git_provenance(root: Path) -> dict[str, str]:
    """Commit, branch and dirty-file count of the source tree, best effort."""
    def run(args: list[str]) -> str:
        try:
            return subprocess.run(
                args, cwd=root, capture_output=True, text=True, timeout=30, check=True
            ).stdout.strip()
        except (subprocess.SubprocessError, OSError):
            return "unavailable"

    dirty = run(["git", "status", "--porcelain"])
    return {
        "commit": run(["git", "rev-parse", "HEAD"]),
        "branch": run(["git", "rev-parse", "--abbrev-ref", "HEAD"]),
        "dirty_files": "unavailable" if dirty == "unavailable"
        else str(len([line for line in dirty.split("\n") if line.strip()])),
    }

def write_manifest(dest: Path, selection: set[Path]) -> None:
    """Checksum every exported file, so the copy can be audited later."""
    rows = ["path\tbytes\tsha256"]
    for rel in sorted(selection):
        path = dest / rel
        if not path.is_file():
            continue
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        rows.append(f"{rel.as_posix()}\t{path.stat().st_size}\t{digest}")
    (dest / "MANIFEST.tsv").write_text("\n".join(rows) + "\n", encoding="utf-8")

def write_readme(dest: Path, report: ExportReport, args, provenance: dict[str, str]) -> None:
    """Describe what this folder is, what it needs, and how to run it."""
    extras = "\n".join(f"  - {name}" for name in UNREFERENCED_EXTRAS)
    precomputed_lines = "\n".join(
        f"  {found:>3} x {pattern}  -- {description}"
        for pattern, found, _expected, description in report.precomputed
    ) or "  (none)"
    relocation_lines = "\n".join(
        f"  {old}\n    -> {new}" for old, new in sorted(report.relocations.items())
    ) or "  (none: --keep-legacy-paths was used)"
    readme = f"""# Space Mice single-cell pipeline - core export

Exported from `{PROJECT_ROOT}`
by `Scripts/export_core_pipeline.py`.

Source commit : {provenance['commit']} ({provenance['branch']})
Uncommitted files in the source tree at export time: {provenance['dirty_files']}
Files exported: {len(report.copied)}
Comments stripped: {'no' if args.keep_comments else f'yes ({report.stripped_lines} comment lines removed)'}

## What is here

Workflow definition   Snakefile, rules/, profile/
Configuration         general.config.yaml, analysis.config.yaml,
                      annotation.config.yaml, preprocessing.config.yaml
Analysis code         Scripts/ (incl. Scripts/Functions/)
Figure code           Plotting/, Scripts/Functions/Plots_theme.R
Environments          envs/*.yml, envs/*.yaml
Reference tables      data/*.csv, Scripts/CellTypeMarkers/
Gene sets             *.Mm.symbols.gmt {'(excluded: --no-reference-data)' if args.no_reference_data else ''}
Manuscript source     PaperDraft/paper.qmd, PaperDraft/_paper_setup.R
Pre-computed inputs   data/precomputed/ (see below)

## Pre-computed inputs

`data/precomputed/` holds every file a rule takes as input but no rule
produces. Each is either the output of a stage whose own input is too large to
travel (the raw CellRanger output) or a table that was built by hand. Without
them Snakemake stops at a MissingInputException before any job runs. All are
small, so they are committed rather than deposited externally:

{precomputed_lines}

Where a script does write one of these, it writes to this directory, not to
`Analysis/` or `Results/`. There is deliberately one path per file: a shipped
copy beside a freshly written one would let a figure be built from the stale
one without anything saying so.

Not shipped: `Results/<Tissue>/Preprocessing/QC_per_cell.csv.gz`, the per-cell
values behind panels D-F of Figure S1 (~10 MB). Figure S1 builds without them,
with those panels omitted and a warning on stderr.

Everything else under `Analysis/` and `Results/` IS rebuilt by a rule, from the
Seurat objects at `Paths.data_root`.

## Difference from the source repository

`Unknown_Rscripts/` is gone. Of its 33 files only three were live
dependencies; they moved to where this project already keeps that kind of
code, and every reference to them was rewritten:

{relocation_lines}

The other 30 were superseded drafts and are not exported. Run with
`--keep-legacy-paths` to reproduce the original layout instead.

## What is NOT here

Pipeline output (Results/, Analysis/, Plots_For_Paper/, SupplementaryTables/,
Paper_Numbers/, logs/, Submission/, ServerFiles/), Seurat objects and other
large data (*.rds, *.h5ad, *.loom, query_h5ad/, tabula_muris/,
celltypist_models_tm/), manuscript builds (paper.md, paper.pdf, *.docx),
reviewer correspondence, and scratch scripts.

Present in the source repository but referenced by no pipeline code, so not
exported{' (pass --include-unreferenced to keep them)' if not args.include_unreferenced else ''}:
{extras}

## Before running

The per-tissue Seurat objects are not part of this export. Point the pipeline
at them, either by editing `Paths.data_root` in `general.config.yaml` or on the
command line:

    snakemake --use-conda --config data_root=/path/to/data -c8 <target>

`data/sample_information.csv` and the per-tissue
`<data_root>/<Tissue>/AnnotatedObject_cleaned_wAgeGroup.rds` objects come from
that directory.

## Checking this copy

`MANIFEST.tsv` lists every exported file with its SHA-256.

The exported Python files were parsed after stripping. R files were not, since
that needs an R session. To check them yourself:

    find Scripts Plotting -name '*.R' \\
      -exec Rscript -e 'invisible(parse(commandArgs(TRUE)[1]))' {{}} \\;

The original, fully commented sources remain in the source repository; this
export is a copy, and nothing in the source tree was modified.
"""
    (dest / "EXPORT_README.md").write_text(readme, encoding="utf-8")

def export(args) -> ExportReport:
    root = PROJECT_ROOT
    dest = Path(args.dest).expanduser().resolve()
    report = ExportReport()

    seed = seed_selection(root, report.missing_seeds)
    seed |= seed_precomputed(root, report.precomputed)
    if not args.no_reference_data:
        seed |= {Path(name) for name in REFERENCE_DATA if (root / name).is_file()}
    if args.include_unreferenced:
        for name in UNREFERENCED_EXTRAS:
            path = root / name
            if path.is_file():
                seed.add(Path(name))
            elif path.is_dir():
                seed |= {
                    item.relative_to(root)
                    for item in path.rglob("*")
                    if item.is_file() and not is_excluded(item.relative_to(root))
                }

    selection, added = close_over_dependencies(root, seed)
    report.closure_added = sorted(added)

    if args.dry_run:
        report.copied = sorted(selection)
        return report

    if dest == root or dest in root.parents:
        raise SystemExit(f"refusing to export into {dest}: it contains the source project")

    if dest.exists() and any(dest.iterdir()) and not (args.force or args.clean):
        raise SystemExit(
            f"{dest} exists and is not empty; pass --clean to refresh it and drop "
            f"files the previous export shipped but this one does not, or --force "
            f"to write into it leaving everything else in place"
        )

    dest.mkdir(parents=True, exist_ok=True)

    relocations = {} if args.keep_legacy_paths else {
        Path(old): Path(new) for old, new in RELOCATIONS.items()
        if Path(old) in selection
    }
    report.relocations = {k.as_posix(): v.as_posix() for k, v in relocations.items()}

    if args.clean:
        clean_obsolete({relocations.get(rel, rel) for rel in selection}, dest, report)

    for rel in sorted(selection):
        source = root / rel
        target = dest / relocations.get(rel, rel)
        target.parent.mkdir(parents=True, exist_ok=True)

        if source.suffix not in TEXT_SUFFIXES:
            shutil.copy2(source, target)
            report.copied.append(rel)
            continue

        text = source.read_text(encoding="utf-8", errors="replace")
        if not args.keep_comments and source.suffix in STRIP_SUFFIXES:
            result = strip_comments(text, source.suffix)
            if result.unterminated_string:
                report.strip_skipped.append(rel)
            else:
                text = result.text
                report.stripped_lines += result.removed_lines

        for old, new in relocations.items():
            if old.as_posix() in text:
                text = text.replace(old.as_posix(), new.as_posix())
                report.path_rewrites += 1

        target.write_text(text, encoding="utf-8")
        shutil.copystat(source, target)
        report.copied.append(rel)

    dest_selection = {relocations.get(rel, rel) for rel in selection}
    write_gitignore(dest)
    verify_references(dest, dest_selection, report)
    verify_python_syntax(dest, dest_selection, report)
    verify_relocations(dest, dest_selection, report)
    write_manifest(dest, dest_selection)
    write_readme(dest, report, args, git_provenance(root))
    return report

def print_summary(report: ExportReport, args) -> None:
    label = "would export" if args.dry_run else "exported"
    if report.cleaned:
        print(f"cleaned destination: {report.cleaned} obsolete file(s) from the "
              f"previous export removed")
    print(f"{label}: {len(report.copied)} files -> {args.dest}")

    if report.precomputed:
        print("\npre-computed pipeline inputs:")
        for pattern, found, expected, description in report.precomputed:
            flag = "" if found == expected else f"  <-- EXPECTED {expected}"
            print(f"  {found:>3} x {pattern}  ({description}){flag}")

    if report.closure_added:
        print(f"\npulled in by dependency closure ({len(report.closure_added)}):")
        for rel in report.closure_added:
            print(f"  {rel.as_posix()}")

    if report.relocations:
        print(f"\nmoved out of Unknown_Rscripts/ ({report.path_rewrites} files "
              f"had their references rewritten):")
        for old, new in sorted(report.relocations.items()):
            print(f"  {old} -> {new}")

    if report.stale_paths:
        print(f"\nWARNING - references to a moved file left behind ({len(report.stale_paths)}):")
        for rel, directory in report.stale_paths:
            print(f"  {rel} still mentions {directory}")

    if not args.dry_run and not args.keep_comments:
        print(f"\ncomment lines removed: {report.stripped_lines}")
        if report.strip_skipped:
            print(f"left unstripped (string scan inconclusive, {len(report.strip_skipped)}):")
            for rel in report.strip_skipped:
                print(f"  {rel.as_posix()}")

    if report.missing_refs:
        print(f"\nWARNING - referenced in the export but not exported ({len(report.missing_refs)}):")
        for source, target in report.missing_refs:
            print(f"  {source} -> {target}")

    if report.parse_failures:
        print(f"\nERROR - exported Python no longer parses ({len(report.parse_failures)}):")
        for source, message in report.parse_failures:
            print(f"  {source}: {message}")

def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--dest", required=True,
                        help="destination directory for the exported pipeline")
    parser.add_argument("--dry-run", action="store_true",
                        help="list what would be exported without writing anything")
    parser.add_argument("--keep-comments", action="store_true",
                        help="copy sources verbatim instead of stripping comments")
    parser.add_argument("--no-reference-data", action="store_true",
                        help="skip the MSigDB .gmt gene set files (~8.5 MB)")
    parser.add_argument("--include-unreferenced", action="store_true",
                        help="also copy reference files no pipeline code reads")
    parser.add_argument("--keep-legacy-paths", action="store_true",
                        help="keep Unknown_Rscripts/ instead of moving its three "
                             "live files into Scripts/ and Scripts/Functions/")
    parser.add_argument("--clean", action="store_true",
                        help="also remove files the PREVIOUS export shipped that "
                             "this one does not; run output and .snakemake/ are "
                             "never touched; "
                             "use this when re-exporting over a previous export")
    parser.add_argument("--force", action="store_true",
                        help="write into a destination that already has files in it, "
                             "leaving anything already there in place")
    args = parser.parse_args()

    report = export(args)
    print_summary(report, args)

    short = [row for row in report.precomputed if row[1] != row[2]]
    if short:
        print("\nERROR - pre-computed inputs missing from the source tree:")
        for pattern, found, expected, _ in short:
            print(f"  {pattern}: found {found}, expected {expected}")

    return 1 if (report.parse_failures or short) else 0

if __name__ == "__main__":
    sys.exit(main())
