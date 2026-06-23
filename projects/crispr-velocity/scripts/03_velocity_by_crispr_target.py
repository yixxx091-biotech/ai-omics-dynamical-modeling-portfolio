from pathlib import Path
import re
import numpy as np
import pandas as pd
import scanpy as sc
import scvelo as scv
import matplotlib.pyplot as plt

ROOT = Path(".").resolve()
IN = ROOT / "scvelo_output" / "a549_test500_scvelo_crispr_annotated.h5ad"
OUT = ROOT / "scvelo_output" / "03_velocity_by_crispr"
OUT.mkdir(parents=True, exist_ok=True)

print("Reading:", IN)
adata = sc.read_h5ad(IN)
print(adata)

# -----------------------------
# Check required fields
# -----------------------------
required_obs = ["velocity_pseudotime", "target_call"]
for c in required_obs:
    if c not in adata.obs.columns:
        raise ValueError(f"Missing adata.obs['{c}']. Run script 02 first.")

if "X_umap" not in adata.obsm:
    raise ValueError("Missing adata.obsm['X_umap']. Run script 01 first.")

# Compute velocity vector projected onto UMAP if absent
if "velocity_umap" not in adata.obsm:
    print("Computing velocity embedding on UMAP...")
    scv.tl.velocity_embedding(adata, basis="umap")

if "velocity_umap" not in adata.obsm:
    raise ValueError("Still missing velocity_umap after scv.tl.velocity_embedding.")

X = adata.obsm["X_umap"]
V = adata.obsm["velocity_umap"]
pt = adata.obs["velocity_pseudotime"].astype(float).values

# For current downloaded sample, drug treatment is No_Treatment only.
adata.obs["drug_treatment"] = "No_Treatment"

# Use confident CRISPR targets, exclude unassigned
target_series = adata.obs["target_call"].astype(str)
valid = ~target_series.isin(["unassigned", "unassigned_or_ambiguous", "nan", "None"])

counts = target_series[valid].value_counts()
print("\nCRISPR target counts:")
print(counts.head(30))

# Small 500-cell smoke test: keep groups with at least 5 cells.
MIN_CELLS = 5
TOP_N = 8

targets = counts[counts >= MIN_CELLS].head(TOP_N).index.tolist()
print("\nSelected targets:", targets)

if len(targets) == 0:
    raise ValueError("No CRISPR target group has enough cells. Lower MIN_CELLS or inspect target_call.")

def safe_name(x):
    x = str(x)
    x = re.sub(r"[^A-Za-z0-9_.-]+", "_", x)
    return x[:80]

# -----------------------------
# Figure 1: all cells colored by CRISPR target
# -----------------------------
sc.settings.figdir = str(OUT)

target_call_str = adata.obs["target_call"].astype(str)

adata.obs["target_for_plot"] = target_call_str.where(
    target_call_str.isin(targets),
    "other_or_unassigned"
).astype("category")

sc.pl.umap(
    adata,
    color=["velocity_pseudotime", "target_for_plot"],
    frameon=False,
    save="_03_overview_pseudotime_target.png",
    show=False,
)

# -----------------------------
# Helper: plot velocity inside one CRISPR target
# -----------------------------
def plot_one_target(target):
    mask = (adata.obs["target_call"].astype(str).values == str(target))
    n = int(mask.sum())

    fig, ax = plt.subplots(figsize=(7, 6))

    # background all cells
    ax.scatter(
        X[:, 0], X[:, 1],
        s=10,
        alpha=0.18,
        linewidths=0,
        label="all cells"
    )

    # selected cells colored by pseudotime
    sca = ax.scatter(
        X[mask, 0], X[mask, 1],
        c=pt[mask],
        s=28,
        linewidths=0,
        label=f"{target}"
    )

    # velocity arrows only for selected group
    # Scale may need adjustment for different datasets.
    ax.quiver(
        X[mask, 0], X[mask, 1],
        V[mask, 0], V[mask, 1],
        angles="xy",
        scale_units="xy",
        scale=1.0,
        width=0.003,
        alpha=0.85
    )

    cb = fig.colorbar(sca, ax=ax)
    cb.set_label("velocity pseudotime")

    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    ax.set_title(f"No_Treatment | CRISPR target: {target} | n={n}")
    ax.legend(loc="best", frameon=False)
    fig.tight_layout()

    fn = OUT / f"03_velocity_inside_CRISPR_{safe_name(target)}.png"
    fig.savefig(fn, dpi=300)
    plt.close(fig)
    print("Saved:", fn)

for target in targets:
    plot_one_target(target)

# -----------------------------
# Figure 2: faceted grid of top CRISPR targets
# -----------------------------
n = len(targets)
ncols = 2
nrows = int(np.ceil(n / ncols))

fig, axes = plt.subplots(nrows=nrows, ncols=ncols, figsize=(7*ncols, 6*nrows))
axes = np.array(axes).reshape(-1)

for ax, target in zip(axes, targets):
    mask = (adata.obs["target_call"].astype(str).values == str(target))
    nn = int(mask.sum())

    ax.scatter(X[:, 0], X[:, 1], s=8, alpha=0.12, linewidths=0)
    sca = ax.scatter(X[mask, 0], X[mask, 1], c=pt[mask], s=22, linewidths=0)

    ax.quiver(
        X[mask, 0], X[mask, 1],
        V[mask, 0], V[mask, 1],
        angles="xy",
        scale_units="xy",
        scale=1.0,
        width=0.003,
        alpha=0.85
    )

    ax.set_title(f"{target} | n={nn}")
    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")

for ax in axes[len(targets):]:
    ax.axis("off")

fig.suptitle("Velocity vectors within CRISPR target groups | No_Treatment sample", y=1.01)
fig.tight_layout()

fn_grid = OUT / "03_velocity_inside_CRISPR_targets_grid.png"
fig.savefig(fn_grid, dpi=300, bbox_inches="tight")
plt.close(fig)
print("Saved:", fn_grid)

# -----------------------------
# Figure 3: pseudotime distribution by CRISPR target
# -----------------------------
df = adata.obs.loc[adata.obs["target_call"].astype(str).isin(targets), ["target_call", "velocity_pseudotime"]].copy()
df["target_call"] = df["target_call"].astype(str)

fig, ax = plt.subplots(figsize=(max(8, len(targets)*1.1), 5))
data = [df.loc[df["target_call"] == t, "velocity_pseudotime"].astype(float).values for t in targets]

ax.boxplot(data, labels=targets, showfliers=False)
ax.set_ylabel("velocity pseudotime")
ax.set_xlabel("CRISPR target")
ax.set_title("Velocity pseudotime distribution by CRISPR target")
ax.tick_params(axis="x", rotation=45)
fig.tight_layout()

fn_box = OUT / "03_velocity_pseudotime_by_CRISPR_target_boxplot.png"
fig.savefig(fn_box, dpi=300)
plt.close(fig)
print("Saved:", fn_box)

# Save object with velocity_umap added
adata.write_h5ad(OUT / "a549_test500_crispr_velocity_by_target.h5ad")
print("\nDONE. Outputs in:", OUT)
