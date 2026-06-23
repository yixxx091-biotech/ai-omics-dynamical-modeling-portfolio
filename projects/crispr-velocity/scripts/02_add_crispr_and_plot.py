from pathlib import Path
import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt

ROOT = Path(".").resolve()
H5 = ROOT / "10xdownload" / "sample_feature_bc_matrix.h5"
ADATA_IN = ROOT / "scvelo_output" / "a549_test500_scvelo_processed.h5ad"
OUT = ROOT / "scvelo_output"
OUT.mkdir(exist_ok=True)

print("Read processed scVelo adata:", ADATA_IN)
adata = sc.read_h5ad(ADATA_IN)
print(adata)

print("Read full 10x H5 with guide features:", H5)
all_data = sc.read_10x_h5(H5, gex_only=False)
all_data.var_names_make_unique()

print("\nFeature types:")
print(all_data.var["feature_types"].value_counts())

# Find CRISPR guide features
guide_mask = all_data.var["feature_types"].astype(str).str.contains(
    "CRISPR|Guide", case=False, regex=True
)

guide_data = all_data[:, guide_mask].copy()
print("\nGuide matrix:")
print(guide_data)
print("Guide feature examples:")
print(guide_data.var.head())

if guide_data.n_vars == 0:
    raise ValueError("No CRISPR guide features found in H5. Need to use crispr_analysis CSV instead.")

# Match to cells in scVelo adata
common = adata.obs_names.intersection(guide_data.obs_names)
print("\nCells in scVelo adata:", adata.n_obs)
print("Cells with guide data:", len(common))

if len(common) == 0:
    raise ValueError("No cell overlap between scVelo adata and guide matrix.")

# Reorder guide data to match adata cells
guide_data = guide_data[adata.obs_names, :].copy()

X = guide_data.X
if hasattr(X, "tocsr"):
    X = X.tocsr()

guide_names = np.array(guide_data.var_names)

# target gene names from 10x feature metadata if available
if "target_gene_name" in guide_data.var.columns:
    target_names = guide_data.var["target_gene_name"].astype(str).values
elif "target_gene_id" in guide_data.var.columns:
    target_names = guide_data.var["target_gene_id"].astype(str).values
else:
    target_names = guide_names.copy()

top_guide = []
top_target = []
top_umi = []
second_umi = []

for i in range(X.shape[0]):
    row = X.getrow(i)
    if row.nnz == 0:
        top_guide.append("unassigned")
        top_target.append("unassigned")
        top_umi.append(0)
        second_umi.append(0)
        continue

    cols = row.indices
    vals = row.data
    order = np.argsort(vals)[::-1]

    c1 = cols[order[0]]
    v1 = vals[order[0]]
    v2 = vals[order[1]] if len(order) > 1 else 0

    top_guide.append(guide_names[c1])
    top_target.append(target_names[c1])
    top_umi.append(float(v1))
    second_umi.append(float(v2))

adata.obs["top_guide"] = top_guide
adata.obs["top_target"] = top_target
adata.obs["top_guide_umi"] = top_umi
adata.obs["second_guide_umi"] = second_umi

# Conservative simple assignment rule.
# You can adjust min_umi from 3 to 5 later.
min_umi = 3
ratio = adata.obs["top_guide_umi"] / (adata.obs["second_guide_umi"] + 1)

adata.obs["guide_confident"] = (
    (adata.obs["top_guide_umi"] >= min_umi) &
    (ratio >= 2)
)

adata.obs["guide_call"] = np.where(
    adata.obs["guide_confident"],
    adata.obs["top_guide"],
    "unassigned_or_ambiguous"
)

adata.obs["target_call"] = np.where(
    adata.obs["guide_confident"],
    adata.obs["top_target"],
    "unassigned_or_ambiguous"
)

print("\nTop guide calls:")
print(adata.obs["guide_call"].value_counts().head(20))

print("\nTop target calls:")
print(adata.obs["target_call"].value_counts().head(20))

# Make a simplified target label: top 8 targets, all others grouped
top_targets = (
    adata.obs["target_call"]
    .value_counts()
    .drop(labels=["unassigned_or_ambiguous"], errors="ignore")
    .head(8)
    .index
)

adata.obs["target_top8"] = adata.obs["target_call"].where(
    adata.obs["target_call"].isin(top_targets),
    "other_or_unassigned"
)

print("\nTarget top8 labels:")
print(adata.obs["target_top8"].value_counts())

# Save annotated object
adata.write_h5ad(OUT / "a549_test500_scvelo_crispr_annotated.h5ad")

# Basic plots
sc.settings.figdir = str(OUT)

sc.pl.umap(
    adata,
    color=["velocity_pseudotime", "target_top8"],
    frameon=False,
    save="_pseudotime_and_crispr_target_top8.png",
    show=False
)

sc.pl.umap(
    adata,
    color=["top_guide_umi", "guide_confident"],
    frameon=False,
    save="_guide_umi_and_confidence.png",
    show=False
)

# Overlay: pseudotime background + confident CRISPR cells outlined
umap = adata.obsm["X_umap"]
pt = adata.obs["velocity_pseudotime"].values
mask = adata.obs["guide_confident"].values.astype(bool)

plt.figure(figsize=(7, 6))
plt.scatter(umap[:, 0], umap[:, 1], c=pt, s=12)
plt.colorbar(label="velocity pseudotime")
plt.scatter(
    umap[mask, 0],
    umap[mask, 1],
    facecolors="none",
    edgecolors="black",
    s=45,
    linewidths=0.8,
)
plt.xlabel("UMAP1")
plt.ylabel("UMAP2")
plt.title("Velocity pseudotime with confident CRISPR cells outlined")
plt.tight_layout()
plt.savefig(OUT / "umap_pseudotime_crispr_outline.png", dpi=300)
plt.close()

print("\nDONE")
print("Saved annotated object:")
print(OUT / "a549_test500_scvelo_crispr_annotated.h5ad")
print("Saved figures in:")
print(OUT)
