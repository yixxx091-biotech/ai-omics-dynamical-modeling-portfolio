from pathlib import Path
import scanpy as sc
import scvelo as scv
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# -----------------------------
# Paths
# -----------------------------
ROOT = Path(".").resolve()
H5 = ROOT / "10xdownload" / "sample_feature_bc_matrix.h5"

# Use your small test loom first.
# Later switch this to full loom.
LOOM = ROOT / "velocyto_test_out" / "A549_test500.loom"

OUT = ROOT / "scvelo_output"
OUT.mkdir(exist_ok=True)

print("ROOT:", ROOT)
print("H5:", H5)
print("LOOM:", LOOM)
print("OUT:", OUT)

assert H5.exists(), f"Missing H5: {H5}"
assert LOOM.exists(), f"Missing loom: {LOOM}"

# -----------------------------
# Read 10x expression matrix
# -----------------------------
adata = sc.read_10x_h5(H5)
adata.var_names_make_unique()

print("\n10x adata:")
print(adata)
print("10x obs examples:", adata.obs_names[:5].tolist())
print("10x var examples:", adata.var_names[:5].tolist())

# -----------------------------
# Read velocyto loom
# -----------------------------
ldata = sc.read_loom(
    str(LOOM),
    sparse=True,
    X_name="spliced",
    obs_names="CellID",
    var_names="Gene"
)

print("\nloom ldata before barcode cleanup:")
print(ldata)
print("loom obs examples:", ldata.obs_names[:5].tolist())
print("loom var examples:", ldata.var_names[:5].tolist())
print("loom layers:", list(ldata.layers.keys()))

# Clean loom barcode names if they look like sample:barcode
def fix_velocyto_barcode(x):
    x = x.split(":")[-1]
    if x.endswith("x"):
        x = x[:-1] + "-1"
    return x

ldata.obs_names = [fix_velocyto_barcode(x) for x in ldata.obs_names]
ldata.var_names_make_unique()

print("\nloom ldata after barcode cleanup:")
print("loom obs examples:", ldata.obs_names[:5].tolist())

# -----------------------------
# Check barcode overlap
# -----------------------------
overlap = adata.obs_names.intersection(ldata.obs_names)
print("\nBarcode overlap:", len(overlap))
print("Overlap examples:", overlap[:5].tolist())

if len(overlap) == 0:
    raise ValueError(
        "No barcode overlap between 10x H5 and loom. "
        "Need to inspect barcode formats."
    )

# -----------------------------
# Merge H5 and loom
# -----------------------------
adata = scv.utils.merge(adata, ldata)
print("\nMerged adata:")
print(adata)
print("Merged layers:", list(adata.layers.keys()))

for layer in ["spliced", "unspliced"]:
    if layer not in adata.layers:
        raise ValueError(f"Missing layer: {layer}")

print("spliced shape:", adata.layers["spliced"].shape)
print("unspliced shape:", adata.layers["unspliced"].shape)

# Save raw merged object before processing
adata.write_h5ad(OUT / "a549_test500_merged_raw.h5ad")

# -----------------------------
# scVelo preprocessing
# For tiny test data, use relaxed thresholds.
# -----------------------------
scv.pp.filter_and_normalize(
    adata,
    min_shared_counts=1
)

sc.tl.pca(adata, svd_solver="arpack")
sc.pp.neighbors(adata, n_neighbors=15, n_pcs=20)
sc.tl.umap(adata)

scv.pp.moments(adata, n_pcs=20, n_neighbors=15)

# -----------------------------
# Velocity: start with stochastic mode.
# Dynamical mode can be slow and unstable on tiny/sparse test data.
# -----------------------------
scv.tl.velocity(adata, mode="stochastic")
scv.tl.velocity_graph(adata)

# Velocity pseudotime is easier than latent_time for first run.
scv.tl.velocity_pseudotime(adata)

print("\nadata.obs columns after velocity:")
print(adata.obs.columns.tolist())

# -----------------------------
# Plots
# -----------------------------
scv.settings.figdir = str(OUT)

scv.pl.umap(
    adata,
    color="velocity_pseudotime",
    save="_velocity_pseudotime.png",
    show=False
)

scv.pl.velocity_embedding_stream(
    adata,
    basis="umap",
    color="velocity_pseudotime",
    save="_velocity_stream_pseudotime.png",
    show=False
)

# Save processed object
adata.write_h5ad(OUT / "a549_test500_scvelo_processed.h5ad")

print("\nDONE")
print("Saved:")
print(" -", OUT / "a549_test500_merged_raw.h5ad")
print(" -", OUT / "a549_test500_scvelo_processed.h5ad")
print(" - figures in", OUT)
