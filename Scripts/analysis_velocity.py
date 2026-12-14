import os
import sys

def drop_host_site_packages_from_path():
    """Remove the Snakemake host environment's site-packages from sys.path.

    Snakemake 7 injects a preamble into every `script:` job that appends the
    site-packages of the environment Snakemake itself runs in to sys.path.
    Any package missing from this rule's conda environment is then silently
    imported from there. Here that is pyarrow, which the host environment
    built against NumPy 1.x; importing it inside this NumPy 2 environment
    raises `ImportError: numpy.core.multiarray failed to import`, and
    scikit-learn (via scanpy, via scvelo) only guards that import against
    ModuleNotFoundError, so the job dies at `import scvelo`.

    The snakemake object has already been unpickled when this runs, so the
    host path is no longer needed. The workflow's own basedir, which the same
    preamble appends, is kept so local module imports keep working.
    """
    import snakemake

    host_site_packages = os.path.dirname(
        os.path.dirname(os.path.realpath(snakemake.__file__))
    )
    sys.path = [
        p for p in sys.path
        if not p or os.path.realpath(p) != host_site_packages
    ]

drop_host_site_packages_from_path()

import glob
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import anndata
import scvelo as scv

h5ad_file    = snakemake.input["h5ad"]
loom_dir     = snakemake.params["loom_dir"]
tissue       = snakemake.wildcards["Tissue"]
annot_slot   = snakemake.params["annotation_slot"]
out_stream   = snakemake.output["stream"]
out_latent   = snakemake.output["latent"]
out_arms     = snakemake.output["stream_by_group"]
out_cells    = snakemake.output["cell_table"]

ARMS = [
    ("Ground, 3 M", "HC",  "4"),
    ("Ground, 8 M", "HC",  "9"),
    ("Flight, 3 M", "LAR", "4"),
    ("Flight, 8 M", "LAR", "9"),
]
MIN_CELLS_PER_ARM = 50

scv.settings.verbosity = 3
scv.set_figure_params("scvelo")

adata = anndata.io.read_h5ad(h5ad_file)

if "X_umap" not in adata.obsm:
    raise KeyError(
        f"{h5ad_file} has no obsm['X_umap'] (obsm keys: {list(adata.obsm)}). "
        "Re-export it with a UMAP, or point this script at the basis that is "
        "actually present. Do not let scvelo compute its own -- the velocity "
        "stream must sit on the same embedding as the other Figure 4 panels."
    )

if annot_slot not in adata.obs:
    raise KeyError(
        f"{h5ad_file} has no obs['{annot_slot}'] "
        f"(available: {sorted(adata.obs.columns)[:20]} ...)"
    )

for col in ("group", "age"):
    if col not in adata.obs:
        raise KeyError(
            f"{h5ad_file} has no obs['{col}'], which the per-arm velocity "
            f"panels need (available: {sorted(adata.obs.columns)[:20]} ...)"
        )

loom_paths = sorted(glob.glob(os.path.join(loom_dir, f"{tissue}-*.loom")))
if not loom_paths:
    raise FileNotFoundError(f"No loom files found for {tissue} in {loom_dir}")

print(f"[INFO] {len(loom_paths)} loom files for {tissue}")
ldata_list = []
for path in loom_paths:
    print(f"  {path}")
    ld = anndata.io.read_loom(path, validate=False)
    ld.var_names_make_unique()
    ldata_list.append(ld)

ldata = ldata_list[0] if len(ldata_list) == 1 else ldata_list[0].concatenate(ldata_list[1:])

n_before = adata.n_obs
adata = scv.utils.merge(adata, ldata)
frac = adata.n_obs / n_before if n_before else 0.0
print(f"[INFO] merge kept {adata.n_obs}/{n_before} cells ({frac:.1%}) "
      f"from {ldata.n_obs} loom cells")
if adata.n_obs < 0.2 * n_before:
    raise ValueError(
        f"Only {adata.n_obs} of {n_before} annotated cells survived the loom "
        f"merge ({frac:.1%}). That is a barcode-format mismatch between the "
        f"Seurat export and the velocyto looms, not biology. Compare "
        f"adata.obs_names with ldata.obs_names before trusting any velocity "
        f"field computed from this."
    )

scv.pp.filter_and_normalize(adata)
scv.pp.moments(adata)

scv.tl.velocity(adata)
scv.tl.velocity_graph(adata)

scv.tl.recover_dynamics(adata)
top_genes = adata.var["fit_likelihood"].sort_values(ascending=False).index[:100]
scv.tl.differential_kinetic_test(adata, var_names=top_genes, groupby=annot_slot)
scv.tl.velocity(adata, mode="dynamical", diff_kinetics=True)
scv.tl.velocity_graph(adata)

scv.tl.latent_time(adata)
scv.tl.velocity_confidence(adata)

scv.tl.velocity_embedding(adata, basis="umap")

os.makedirs(os.path.dirname(out_stream), exist_ok=True)

scv.pl.velocity_embedding_stream(
    adata, basis="umap", color=annot_slot,
    legend_loc="right margin", show=False
)
plt.savefig(out_stream, bbox_inches="tight")
plt.close()

scv.pl.scatter(adata, color="latent_time", color_map="gnuplot", size=80, show=False)
plt.savefig(out_latent, bbox_inches="tight")
plt.close()

umap = adata.obsm["X_umap"]
xlim = (umap[:, 0].min(), umap[:, 0].max())
ylim = (umap[:, 1].min(), umap[:, 1].max())
pad_x = 0.04 * (xlim[1] - xlim[0])
pad_y = 0.04 * (ylim[1] - ylim[0])

group_str = adata.obs["group"].astype(str)
age_str = adata.obs["age"].astype(str).str.replace(r"\.0$", "", regex=True)

fig, axes = plt.subplots(2, 2, figsize=(11, 10), sharex=True, sharey=True)
for ax, (label, grp, age) in zip(axes.ravel(), ARMS):
    mask = (group_str == grp).values & (age_str == age).values
    n = int(mask.sum())
    print(f"[INFO] arm {label}: {n} cells")
    if n < MIN_CELLS_PER_ARM:
        ax.set_title(f"{label}\n(only {n} cells)", fontsize=10)
        ax.set_xticks([]); ax.set_yticks([])
        continue
    scv.pl.velocity_embedding_stream(
        adata[mask], basis="umap", color=annot_slot,
        ax=ax, show=False, legend_loc="none", title=f"{label}  (n = {n})",
        fontsize=10, size=20, alpha=0.3,
    )
    ax.set_xlim(xlim[0] - pad_x, xlim[1] + pad_x)
    ax.set_ylim(ylim[0] - pad_y, ylim[1] + pad_y)

colour_key = f"{annot_slot}_colors"
if colour_key in adata.uns:
    cats = list(adata.obs[annot_slot].astype("category").cat.categories)
    handles = [
        plt.Line2D([0], [0], marker="o", linestyle="", markersize=6, color=c, label=l)
        for l, c in zip(cats, adata.uns[colour_key])
    ]
    fig.legend(handles=handles, loc="center left", bbox_to_anchor=(1.0, 0.5),
               frameon=False, fontsize=9)
fig.tight_layout()
fig.savefig(out_arms, bbox_inches="tight")
plt.close(fig)

cols = {
    "cell": adata.obs_names,
    "group": group_str.values,
    "age": age_str.values,
    "celltype": adata.obs[annot_slot].astype(str).values,
    "latent_time": adata.obs["latent_time"].values,
    "velocity_confidence": adata.obs["velocity_confidence"].values,
}
if "sample" in adata.obs:
    cols["sample"] = adata.obs["sample"].astype(str).values
import pandas as pd
pd.DataFrame(cols).to_csv(out_cells, index=False)
print(f"[INFO] wrote {out_cells}")
