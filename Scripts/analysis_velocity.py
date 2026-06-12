import os
import glob
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import scvelo as scv

h5ad_file    = snakemake.input["h5ad"]
loom_dir     = snakemake.params["loom_dir"]
tissue       = snakemake.wildcards["Tissue"]
annot_slot   = snakemake.params["annotation_slot"]
out_stream   = snakemake.output["stream"]
out_latent   = snakemake.output["latent"]

scv.settings.verbosity = 3
scv.set_figure_params("scvelo")

# ---- annotated Seurat object ----
adata = scv.read(h5ad_file)

# ---- loom files ----
loom_paths = sorted(glob.glob(os.path.join(loom_dir, f"{tissue}-*.loom")))
if not loom_paths:
    raise FileNotFoundError(f"No loom files found for {tissue} in {loom_dir}")

print(f"[INFO] {len(loom_paths)} loom files for {tissue}")
ldata_list = []
for path in loom_paths:
    print(f"  {path}")
    ld = scv.read(path, validate=False)
    ld.var_names_make_unique()
    ldata_list.append(ld)

ldata = ldata_list[0] if len(ldata_list) == 1 else ldata_list[0].concatenate(ldata_list[1:])
adata = scv.utils.merge(adata, ldata)

# ---- preprocessing ----
scv.pp.filter_and_normalize(adata)
scv.pp.moments(adata)

# ---- stochastic velocity ----
scv.tl.velocity(adata)
scv.tl.velocity_graph(adata)

# ---- dynamical model ----
scv.tl.recover_dynamics(adata)
top_genes = adata.var["fit_likelihood"].sort_values(ascending=False).index[:100]
scv.tl.differential_kinetic_test(adata, var_names=top_genes, groupby=annot_slot)
scv.tl.velocity(adata, mode="dynamical", diff_kinetics=True)
scv.tl.velocity_graph(adata)

# ---- latent time ----
scv.tl.latent_time(adata)

# ---- figures ----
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
