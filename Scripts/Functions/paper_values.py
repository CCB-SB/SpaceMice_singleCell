"""Named-value registry for the generated manuscript — Python side.

Mirrors Scripts/Functions/paper_values.R. Several numbers the paper quotes are
computed by Python reporters rather than by generate_results_stats.R, so each
reporter writes its own TSV into Paper_Numbers/values/ and PaperDraft/paper.qmd
reads the whole directory.

One file per producer, never a shared file: two producers appending to one file
would race under `snakemake -j`, and a key defined twice is an error the
manuscript must see rather than silently resolve.

Usage:

    from paper_values import PaperValues
    pv = PaperValues()
    pv.add("recurrent_genes_n", 22, "Results/*/DEGs/de_limma-voom_*_filtered.csv")
    pv.write("Paper_Numbers/values/gene_frequency.tsv")

Standard library only: the reporters that use it run in snakemake's own
interpreter with no conda environment.
"""

import os

SEP = "|"
_RESERVED = {"meta_generated", "meta_deg_method"}

class PaperValues:
    """Collects keyed values and writes the TSV the manuscript reads."""

    def __init__(self):
        self._values = {}

    def add(self, key, value, source="", note=""):
        """Record a value and return it unchanged, so a tagging call can wrap
        an existing expression without altering what it evaluates to."""
        if not key or not all(c.islower() or c.isdigit() or c == "_" for c in key):
            raise ValueError(
                f"key {key!r} must be lower snake case ([a-z0-9_]+)")
        if key in _RESERVED:
            raise ValueError(f"key {key!r} is reserved for registry metadata")
        if key in self._values:
            raise ValueError(f"key {key!r} is already set; keys are written once")

        items = list(value) if isinstance(value, (list, tuple)) else [value]
        if not items:
            raise ValueError(f"{key!r}: value must not be empty")

        if all(isinstance(x, bool) for x in items):
            kind = "lgl"
        elif all(isinstance(x, int) for x in items):
            kind = "int"
        elif all(isinstance(x, (int, float)) for x in items):
            kind = "num"
        else:
            kind = "chr"
            items = [str(x) for x in items]
            for x in items:
                if any(c in x for c in "\t\n\r"):
                    raise ValueError(
                        f"{key!r}: values must not contain tabs or newlines")
                if len(items) > 1 and SEP in x:
                    raise ValueError(f"{key!r}: elements must not contain {SEP!r}")

        if len(items) > 1:
            kind += "[]"

        def render(x):
            if isinstance(x, bool):
                return "TRUE" if x else "FALSE"
            if isinstance(x, float):
                return repr(x)
            return str(x)

        self._values[key] = (kind, SEP.join(render(x) for x in items),
                             source, note)
        return value

    def write(self, path):
        directory = os.path.dirname(path)
        if directory:
            os.makedirs(directory, exist_ok=True)
        with open(path, "w", encoding="utf-8") as handle:
            handle.write("key\ttype\tvalue\tsource\tnote\n")
            for key in sorted(self._values):
                kind, value, source, note = self._values[key]
                handle.write(f"{key}\t{kind}\t{value}\t{source}\t{note}\n")
        print(f"Paper values written to: {path} ({len(self._values)} values)")
