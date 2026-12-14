import json
import os
from glob import glob
from os.path import basename, exists, join, splitext

CONDA_PREFIX_DIR = ".snakemake/conda"
PROVENANCE_DIR = "provenance"

METHODS_PACKAGES = {
    "r-base": "R",
    "r-seurat": "Seurat",
    "bioconductor-muscat": "muscat",
    "bioconductor-limma": "limma",
    "bioconductor-edger": "edgeR",
    "bioconductor-mast": "MAST",
    "bioconductor-deseq2": "DESeq2",
    "r-soupx": "SoupX",
    "r-doubletfinder": "DoubletFinder",
    "bioconductor-ewce": "EWCE",
    "r-monocle3": "Monocle3",
    "r-cellchat": "CellChat",
    "bioconductor-pvca": "pvca",
    "bioconductor-clusterprofiler": "clusterProfiler",
    "python": "Python",
    "gseapy": "gseapy",
    "scvelo": "scVelo",
    "scanpy": "scanpy",
    "anndata": "anndata",
}

def _env_specs():
    """Map each envs/* file to its conda env name (the `name:` field)."""
    specs = {}
    for path in sorted(glob("envs/*.yml") + glob("envs/*.yaml")):
        for line in open(path):
            if line.startswith("name:"):
                specs[line.split(":", 1)[1].strip()] = path
                break
    return specs

def _packages(prefix):
    """(name, version, build) for every package installed in a conda prefix.

    Parsed from conda-meta filenames, which are always <name>-<version>-<build>.
    Package names may contain hyphens; version and build never do, so splitting
    from the right is unambiguous.
    """
    packages = []
    for meta in glob(join(prefix, "conda-meta", "*.json")):
        stem = splitext(basename(meta))[0]
        parts = stem.rsplit("-", 2)
        if len(parts) == 3:
            packages.append(tuple(parts))
    return sorted(packages)

def _identify(prefix, packages=("r-base", "r-seurat", "bioconductor-muscat", "python")):
    """Short fingerprint of a prefix, for labelling environments with no name."""
    installed = dict((name, version) for name, version, _build in _packages(prefix))
    found = [f"{p}={installed[p]}" for p in packages if p in installed]
    return ", ".join(found) if found else "(no recognisable packages)"

def _materialised_envs():
    """Map envs/* file -> materialised prefixes, newest build first.

    A <hash>.yaml sidecar whose `name:` matches no current envs/* file predates
    that spec's present content (older sidecars carry no `name:` at all). Those
    prefixes are leftovers: reporting them matters, because results produced
    before a spec changed were built in one of them.
    """
    specs = _env_specs()
    matched, stale = {}, []
    for sidecar in sorted(glob(join(CONDA_PREFIX_DIR, "*.yaml"))):
        prefix = splitext(sidecar)[0]
        if not exists(join(prefix, "conda-meta")):
            continue
        name = None
        for line in open(sidecar):
            if line.startswith("name:"):
                name = line.split(":", 1)[1].strip()
                break
        if name in specs:
            matched.setdefault(specs[name], []).append(prefix)
        else:
            stale.append((prefix, name or _identify(prefix)))
    for paths in matched.values():
        paths.sort(key=os.path.getmtime, reverse=True)
    return matched, stale

def _unmaterialised(matched):
    """envs/* files with no corresponding prefix in this working directory."""
    return sorted(set(_env_specs().values()) - set(matched))

rule provenance:
    """Regenerate every provenance artefact."""
    input:
        join(PROVENANCE_DIR, "software_versions.tsv"),
        join(PROVENANCE_DIR, "software_versions.md"),
        join(PROVENANCE_DIR, "env_lockfiles.done"),

rule provenance_lock_envs:
    """Write a fully pinned lock file per environment.

    `conda env create -f provenance/envs/<env>.lock.yaml` reproduces the exact
    environment that produced Results/, independent of what the channels serve
    today. Regenerate after any environment change.
    """
    output:
        done = join(PROVENANCE_DIR, "env_lockfiles.done"),
    run:
        matched, stale = _materialised_envs()
        os.makedirs(join(PROVENANCE_DIR, "envs"), exist_ok=True)

        if not matched:
            raise WorkflowError(
                "No materialised conda environments found under "
                f"{CONDA_PREFIX_DIR}. Run the pipeline with --use-conda first."
            )

        written = []
        for spec, prefixes in sorted(matched.items()):
            prefix = prefixes[0]
            env_name = splitext(basename(spec))[0]
            lock = join(PROVENANCE_DIR, "envs", env_name + ".lock.yaml")
            with open(lock, "w") as handle:
                handle.write(f"# Generated from {spec}\n")
                handle.write(f"# Materialised prefix: {prefix}\n")
                handle.write(
                    "# Fully pinned; recreate with:\n"
                    f"#   conda env create -f {lock}\n"
                )
                handle.write(f"name: {env_name}\n")
                handle.write("channels:\n  - conda-forge\n  - bioconda\n  - defaults\n")
                handle.write("dependencies:\n")
                for name, version, build in _packages(prefix):
                    handle.write(f"  - {name}={version}={build}\n")
            written.append(lock)

        with open(output.done, "w") as handle:
            for lock in written:
                handle.write(lock + "\n")
            for prefix, label in stale:
                handle.write(f"# leftover prefix [{label}]: {prefix}\n")
            for spec in _unmaterialised(matched):
                handle.write(f"# not materialised in this working directory: {spec}\n")

rule provenance_software_table:
    """Every package of every environment, as one long TSV."""
    output:
        tsv = join(PROVENANCE_DIR, "software_versions.tsv"),
    run:
        matched, stale = _materialised_envs()
        os.makedirs(PROVENANCE_DIR, exist_ok=True)
        with open(output.tsv, "w") as handle:
            handle.write("env_file\tconda_prefix\tpackage\tversion\tbuild\n")
            for spec, prefixes in sorted(matched.items()):
                prefix = prefixes[0]
                for name, version, build in _packages(prefix):
                    handle.write(
                        f"{spec}\t{prefix}\t{name}\t{version}\t{build}\n"
                    )
            for prefix, label in stale:
                handle.write(f"# leftover\t{prefix}\t{label}\t\t\n")
            for spec in _unmaterialised(matched):
                handle.write(f"# not materialised\t\t{spec}\t\t\n")

rule provenance_methods_table:
    """Methods-ready table: the cited tools, their versions, and which rule used them.

    Check this against methods.txt before submission — it is the authority on
    what actually ran.
    """
    input:
        tsv = join(PROVENANCE_DIR, "software_versions.tsv"),
    output:
        md = join(PROVENANCE_DIR, "software_versions.md"),
    run:
        rows = {}
        for line in open(input.tsv):
            if line.startswith(("env_file", "#")):
                continue
            spec, _prefix, package, version, _build = line.rstrip("\n").split("\t")
            if package in METHODS_PACKAGES:
                label = METHODS_PACKAGES[package]
                rows.setdefault((label, package, version), set()).add(spec)

        with open(output.md, "w") as handle:
            handle.write("# Software versions as run\n\n")
            handle.write(
                "Generated from the conda environments that produced `Results/`.\n"
                "Where one tool appears at several versions, the environments\n"
                "differ and the Methods must say which analysis used which.\n\n"
            )
            handle.write("| Tool | conda package | Version | Environment(s) |\n")
            handle.write("|---|---|---|---|\n")
            for (label, package, version), specs in sorted(rows.items()):
                envs = ", ".join(sorted(basename(s) for s in specs))
                handle.write(f"| {label} | {package} | {version} | {envs} |\n")

            conflicts = {}
            for (label, _package, version) in rows:
                conflicts.setdefault(label, set()).add(version)
            conflicts = {k: v for k, v in conflicts.items() if len(v) > 1}
            if conflicts:
                handle.write("\n## Version conflicts across environments\n\n")
                for label, versions in sorted(conflicts.items()):
                    handle.write(f"- **{label}**: {', '.join(sorted(versions))}\n")
