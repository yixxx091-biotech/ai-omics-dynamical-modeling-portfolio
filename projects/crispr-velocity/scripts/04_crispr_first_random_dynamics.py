from pathlib import Path
import re
import numpy as np
import pandas as pd
import scanpy as sc
import scvelo as scv
import matplotlib.pyplot as plt
import scipy.sparse as sp

# ============================================================
# Settings
# ============================================================
ROOT = Path(".").resolve()

H5 = ROOT / "10xdownload" / "sample_feature_bc_matrix.h5"
LOOM = ROOT / "velocyto_500_complete_out" / "A549_500_complete.loom"
MAP = ROOT / "velocyto_500_complete" / "selected_barcodes_with_treatment.csv"

OUT = ROOT / "scvelo_output" / "04_crispr_first_random_dynamics"
OUT.mkdir(parents=True, exist_ok=True)

RANDOM_SEED = 7

# CRISPR-first settings
MIN_CELLS_PER_TARGET = 15      # lower if too few targets survive
N_RANDOM_TARGETS = 6           # random CRISPR targets to analyze
INCLUDE_NON_TARGETING = True   # keep Non-Targeting as baseline if available

# Optional within-target downsampling
MAX_CELLS_PER_TARGET = 80     # if a target has >120 cells, randomly sample 120

# scVelo speed settings
MIN_SHARED_COUNTS = 3
GENE_CAP = 500                # max active genes for recover_dynamics
N_PCS_MAX = 10
N_NEIGHBORS_MAX = 8
N_JOBS = 4

print("ROOT:", ROOT)
print("H5:", H5)
print("LOOM:", LOOM)
print("MAP:", MAP)
print("OUT:", OUT)

assert H5.exists(), f"Missing H5: {H5}"
assert LOOM.exists(), f"Missing loom: {LOOM}"


# ============================================================
# Helper functions
# ============================================================
def fix_velocyto_barcode(x):
    x = str(x).split(":")[-1]
    if x.endswith("x"):
        x = x[:-1] + "-1"
    return x


def safe_name(x):
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", str(x))[:80]


def layer_sum(x):
    if sp.issparse(x):
        return np.asarray(x.sum(axis=0)).ravel()
    return np.asarray(x.sum(axis=0)).ravel()


def choose_active_velocity_genes(ad, gene_cap=800):
    """
    Keep genes with both spliced and unspliced signal.
    Then keep top half by total spliced + unspliced count, capped at gene_cap.
    """
    spliced_sum = layer_sum(ad.layers["spliced"])
    unspliced_sum = layer_sum(ad.layers["unspliced"])
    total_su = spliced_sum + unspliced_sum

    candidate = (spliced_sum > 0) & (unspliced_sum > 0)
    candidate_idx = np.where(candidate)[0]

    print("Velocity gene candidates:", len(candidate_idx))

    if len(candidate_idx) < 50:
        print("Too few active velocity genes; keep all filtered genes.")
        return ad

    scores = total_su[candidate_idx]
    n_keep = min(gene_cap, max(50, len(candidate_idx) // 2))

    top_local = np.argsort(scores)[::-1][:n_keep]
    keep_idx = candidate_idx[top_local]

    keep = np.zeros(ad.n_vars, dtype=bool)
    keep[keep_idx] = True

    ad = ad[:, keep].copy()
    print("After active-gene selection:", ad)
    return ad


# ============================================================
# 1. Read gene expression H5 and velocyto loom
# ============================================================
print("\nReading 10x gene expression matrix...")
adata = sc.read_10x_h5(H5)
adata.var_names_make_unique()
print(adata)

print("\nReading velocyto loom...")
ldata = sc.read_loom(
    str(LOOM),
    sparse=True,
    X_name="spliced",
    obs_names="CellID",
    var_names="Gene"
)

ldata.obs_names = [fix_velocyto_barcode(x) for x in ldata.obs_names]
ldata.var_names_make_unique()

print(ldata)
print("Loom layers:", list(ldata.layers.keys()))

overlap = adata.obs_names.intersection(ldata.obs_names)
print("Barcode overlap:", len(overlap))

if len(overlap) == 0:
    raise ValueError("No barcode overlap between H5 and loom.")

adata = scv.utils.merge(adata, ldata)
print("\nMerged object:")
print(adata)
print("Layers:", list(adata.layers.keys()))


# ============================================================
# 2. Add treatment labels if available
# ============================================================
if MAP.exists():
    meta = pd.read_csv(MAP).set_index("barcode")
    adata.obs["treatment"] = meta.reindex(adata.obs_names)["treatment"].fillna("Unknown").astype(str)
else:
    adata.obs["treatment"] = "No_Treatment"

print("\nTreatment counts:")
print(adata.obs["treatment"].value_counts())


# ============================================================
# 3. Add CRISPR guide / target labels from 10x guide features
# ============================================================
print("\nReading full H5 to extract CRISPR guide features...")
all_data = sc.read_10x_h5(H5, gex_only=False)
all_data.var_names_make_unique()

print("Feature types:")
print(all_data.var["feature_types"].value_counts())

guide_mask = all_data.var["feature_types"].astype(str).str.contains(
    "CRISPR|Guide", case=False, regex=True
)

guide_data = all_data[:, guide_mask].copy()
print("\nGuide data:")
print(guide_data)

if guide_data.n_vars == 0:
    raise ValueError("No CRISPR guide features found.")

guide_data = guide_data[adata.obs_names, :].copy()

Xg = guide_data.X
if hasattr(Xg, "tocsr"):
    Xg = Xg.tocsr()

guide_names = np.array(guide_data.var_names)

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

for i in range(Xg.shape[0]):
    row = Xg.getrow(i)

    if row.nnz == 0:
        top_guide.append("unassigned")
        top_target.append("unassigned")
        top_umi.append(0.0)
        second_umi.append(0.0)
        continue

    cols = row.indices
    vals = row.data
    order = np.argsort(vals)[::-1]

    c1 = cols[order[0]]
    v1 = float(vals[order[0]])
    v2 = float(vals[order[1]]) if len(order) > 1 else 0.0

    top_guide.append(str(guide_names[c1]))
    top_target.append(str(target_names[c1]))
    top_umi.append(v1)
    second_umi.append(v2)

adata.obs["top_guide"] = top_guide
adata.obs["top_target"] = top_target
adata.obs["top_guide_umi"] = top_umi
adata.obs["second_guide_umi"] = second_umi

# Conservative guide assignment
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

adata.obs["target_call"] = adata.obs["target_call"].astype(str)

print("\nTarget counts:")
target_counts = adata.obs["target_call"].value_counts()
print(target_counts.head(30))

adata.write_h5ad(OUT / "a549_500_complete_with_crispr_labels.h5ad")


# ============================================================
# 4. CRISPR-first random target selection
# ============================================================
valid = ~adata.obs["target_call"].isin([
    "unassigned",
    "unassigned_or_ambiguous",
    "nan",
    "None"
])

eligible_counts = adata.obs.loc[valid, "target_call"].value_counts()
eligible_counts = eligible_counts[eligible_counts >= MIN_CELLS_PER_TARGET]

print("\nEligible CRISPR targets:")
print(eligible_counts)

rng = np.random.default_rng(RANDOM_SEED)

targets = eligible_counts.index.tolist()

selected_targets = []

if INCLUDE_NON_TARGETING and "Non-Targeting" in targets:
    selected_targets.append("Non-Targeting")
    targets = [t for t in targets if t != "Non-Targeting"]

n_remaining = max(0, N_RANDOM_TARGETS - len(selected_targets))

if len(targets) > 0 and n_remaining > 0:
    picked = rng.choice(targets, size=min(n_remaining, len(targets)), replace=False)
    selected_targets.extend([str(x) for x in picked])

print("\nRandomly selected CRISPR targets for dynamics:")
print(selected_targets)

if len(selected_targets) == 0:
    raise ValueError(
        "No CRISPR targets selected. Lower MIN_CELLS_PER_TARGET or check target_call counts."
    )

# Overview plot: selected targets on global UMAP using expression only
print("\nMaking global overview UMAP...")
overview = adata.copy()
scv.pp.filter_and_normalize(overview, min_shared_counts=MIN_SHARED_COUNTS)
overview = choose_active_velocity_genes(overview, gene_cap=GENE_CAP)

npcs = min(N_PCS_MAX, overview.n_obs - 2, overview.n_vars - 1)
nnei = min(N_NEIGHBORS_MAX, overview.n_obs - 1)

sc.tl.pca(overview, svd_solver="arpack", n_comps=npcs)
sc.pp.neighbors(overview, n_neighbors=nnei, n_pcs=npcs)
sc.tl.umap(overview)

target_str = overview.obs["target_call"].astype(str)
overview.obs["selected_crispr_target"] = target_str.where(
    target_str.isin(selected_targets),
    "other_or_unassigned"
).astype("category")

sc.settings.figdir = str(OUT)
sc.pl.umap(
    overview,
    color=["selected_crispr_target", "treatment"],
    frameon=False,
    save="_04_crispr_first_selected_targets_overview.png",
    show=False
)

overview.write_h5ad(OUT / "a549_500_complete_overview_selected_targets.h5ad")


# ============================================================
# 5. Run scVelo dynamics separately inside each CRISPR target
# ============================================================
summary_rows = []

for target in selected_targets:
    print("\n==================================================")
    print("CRISPR target:", target)

    cells = adata.obs_names[adata.obs["target_call"].astype(str) == str(target)].tolist()
    print("Cells before optional downsample:", len(cells))

    if len(cells) < MIN_CELLS_PER_TARGET:
        print("Skip: too few cells.")
        continue

    if len(cells) > MAX_CELLS_PER_TARGET:
        cells = rng.choice(cells, size=MAX_CELLS_PER_TARGET, replace=False).tolist()
        print("Cells after random downsample:", len(cells))

    ad = adata[cells, :].copy()

    tdir = OUT / safe_name(target)
    tdir.mkdir(exist_ok=True)

    try:
        scv.pp.filter_and_normalize(ad, min_shared_counts=MIN_SHARED_COUNTS)
        print("After filter_and_normalize:", ad)

        ad = choose_active_velocity_genes(ad, gene_cap=GENE_CAP)

        if ad.n_obs < 10 or ad.n_vars < 50:
            print("Skip: too few cells or genes after filtering.")
            summary_rows.append({
                "target": target,
                "n_cells": ad.n_obs,
                "n_genes": ad.n_vars,
                "status": "skipped_too_small"
            })
            continue

        npcs = min(N_PCS_MAX, ad.n_obs - 2, ad.n_vars - 1)
        nnei = min(N_NEIGHBORS_MAX, ad.n_obs - 1)

        print("npcs:", npcs, "n_neighbors:", nnei)

        sc.tl.pca(ad, svd_solver="arpack", n_comps=npcs)
        sc.pp.neighbors(ad, n_neighbors=nnei, n_pcs=npcs)
        sc.tl.umap(ad)
        scv.pp.moments(ad, n_pcs=npcs, n_neighbors=nnei)

        # Try dynamical mode first.
        # If it fails, fall back to stochastic mode.
        mode_used = "dynamical"

        try:
            print("Running recover_dynamics...")
            scv.tl.recover_dynamics(ad, n_jobs=N_JOBS)
            scv.tl.velocity(ad, mode="dynamical")
            scv.tl.velocity_graph(ad)
            scv.tl.latent_time(ad)
            time_key = "latent_time"

        except Exception as e:
            print("Dynamical mode failed; fallback to stochastic.")
            print("Error:", repr(e))

            mode_used = "stochastic_fallback"
            scv.tl.velocity(ad, mode="stochastic")
            scv.tl.velocity_graph(ad)
            scv.tl.velocity_pseudotime(ad)
            time_key = "velocity_pseudotime"

        if "velocity_umap" not in ad.obsm:
            scv.tl.velocity_embedding(ad, basis="umap")

        scv.settings.figdir = str(tdir)
        sc.settings.figdir = str(tdir)

        # Make sure velocity embedding exists
        if "velocity_umap" not in ad.obsm:
            scv.tl.velocity_embedding(ad, basis="umap")

        # -----------------------------
        # Robust plots first
        # These save even when scVelo stream plot fails on tiny groups.
        # -----------------------------
        scv.settings.figdir = str(tdir)
        sc.settings.figdir = str(tdir)

        X = np.asarray(ad.obsm["X_umap"])
        V = np.asarray(ad.obsm["velocity_umap"])
        V = np.nan_to_num(V, nan=0.0, posinf=0.0, neginf=0.0)

        # Scale arrows to visible size on this UMAP
        Vplot = V.copy()
        norms = np.linalg.norm(Vplot, axis=1)
        good = norms[np.isfinite(norms) & (norms > 0)]

        if len(good) > 0:
            vscale = np.nanpercentile(good, 90)
            xrange = np.ptp(X[:, 0])
            yrange = np.ptp(X[:, 1])
            xy_range = max(xrange, yrange)

            if vscale > 0 and xy_range > 0:
                Vplot = Vplot / vscale * (xy_range * 0.10)

        def save_quiver(vals, label, filename):
            vals = np.asarray(vals, dtype=float)
            vals = np.nan_to_num(vals, nan=np.nanmedian(vals) if np.isfinite(vals).any() else 0.0)

            fig, ax = plt.subplots(figsize=(9, 7))

            sca = ax.scatter(
                X[:, 0], X[:, 1],
                c=vals,
                s=110,
                linewidths=0.5,
                edgecolors="black",
                alpha=0.95
            )

            ax.quiver(
                X[:, 0], X[:, 1],
                Vplot[:, 0], Vplot[:, 1],
                angles="xy",
                scale_units="xy",
                scale=1.0,
                width=0.004,
                alpha=0.85
            )

            cb = fig.colorbar(sca, ax=ax)
            cb.set_label(label)

            ax.set_xlabel("UMAP1")
            ax.set_ylabel("UMAP2")
            ax.set_title(f"{target} | CRISPR-first velocity | n={ad.n_obs} | {mode_used}")
            ax.margins(0.15)
            ax.set_aspect("equal", adjustable="datalim")

            fig.tight_layout()
            fig.savefig(tdir / filename, dpi=300)
            plt.close(fig)

        # Save robust quiver by time
        time_vals = pd.to_numeric(ad.obs[time_key], errors="coerce").values
        save_quiver(
            time_vals,
            time_key,
            f"robust_quiver_{safe_name(target)}_{time_key}.png"
        )

        # Save robust quiver by guide UMI
        umi_vals = pd.to_numeric(ad.obs["top_guide_umi"], errors="coerce").values
        save_quiver(
            umi_vals,
            "top_guide_umi",
            f"robust_quiver_{safe_name(target)}_top_guide_umi.png"
        )

        # Clean scatter, no arrows
        try:
            scv.pl.umap(
                ad,
                color=[time_key, "top_guide_umi"],
                title=[
                    f"{target} | {time_key} | n={ad.n_obs}",
                    f"{target} | guide UMI | n={ad.n_obs}"
                ],
                frameon=False,
                figsize=(8, 6),
                size=100,
                alpha=0.95,
                colorbar=True,
                save=f"_{safe_name(target)}_scatter_time_guideumi.png",
                show=False
            )
        except Exception as e:
            print("scVelo scatter plot failed, but robust quiver was saved.")
            print("Scatter error:", repr(e))

        # Try stream plot only when enough cells exist.
        # Stream plots are unstable/frequently fail below ~25 cells.
        if ad.n_obs >= 25:
            try:
                scv.pl.velocity_embedding_stream(
                    ad,
                    basis="umap",
                    color=time_key,
                    title=f"{target} | stream | {time_key} | n={ad.n_obs} | {mode_used}",
                    frameon=False,
                    figsize=(9, 7),
                    density=0.6,
                    smooth=0.5,
                    min_mass=0.1,
                    linewidth=1.2,
                    size=90,
                    alpha=0.9,
                    legend_loc="right",
                    colorbar=True,
                    save=f"_{safe_name(target)}_stream_{time_key}.png",
                    show=False
                )
            except Exception as e:
                print("Stream plot failed; this is common for small CRISPR groups.")
                print("Stream error:", repr(e))
        else:
            print(f"Skip stream plot for {target}: only {ad.n_obs} cells. Robust quiver saved instead.")

        # Save object
        ad.write_h5ad(tdir / f"{safe_name(target)}_crispr_first_scvelo.h5ad")

        summary_rows.append({
            "target": target,
            "n_cells": ad.n_obs,
            "n_genes": ad.n_vars,
            "mode": mode_used,
            "time_key": time_key,
            "status": "done"
        })

        print("Saved target output:", tdir)

    except Exception as e:
        print("FAILED target:", target)
        print("Error:", repr(e))

        summary_rows.append({
            "target": target,
            "n_cells": len(cells),
            "n_genes": np.nan,
            "mode": "failed",
            "time_key": "",
            "status": repr(e)
        })


# ============================================================
# 6. Save summary
# ============================================================
summary = pd.DataFrame(summary_rows)
summary.to_csv(OUT / "04_crispr_first_random_dynamics_summary.csv", index=False)

print("\nDONE.")
print("Summary:")
print(summary)
print("\nOutputs saved in:")
print(OUT)
