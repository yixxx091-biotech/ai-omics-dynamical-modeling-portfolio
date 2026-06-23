"""Reproducible monocyte preprocessing and RNA-velocity demonstration.

This script replaces the preprocessing stages of the original Seurat workflow
with Scanpy and provides a separate scVelo branch for data that contain real
spliced and unspliced count layers.

Important: ordinary gene-by-cell expression matrices are sufficient for QC,
normalization, PCA, UMAP, clustering, and marker analysis, but they are not
sufficient for RNA velocity. The ``velocity`` command therefore exits unless
the input contains both ``spliced`` and ``unspliced`` layers.
"""

from __future__ import annotations

import argparse
import os
import shlex
import subprocess
import sys
from pathlib import Path
from typing import Iterable

os.environ.setdefault("MPLBACKEND", "Agg")


def import_analysis_stack():
    """Import optional scientific dependencies with a useful error message."""
    try:
        import anndata as ad
        import matplotlib.pyplot as plt
        import numpy as np
        import pandas as pd
        import scanpy as sc
        from scipy import sparse
    except ImportError as exc:
        raise SystemExit(
            "Missing analysis dependencies. Install them with:\n"
            "  python -m pip install -r requirements.txt"
        ) from exc
    if hasattr(ad.settings, "allow_write_nullable_strings"):
        ad.settings.allow_write_nullable_strings = True
    return ad, plt, np, pd, sc, sparse


def import_scvelo():
    try:
        import scvelo as scv
    except ImportError as exc:
        raise SystemExit(
            "scVelo is required for this command. Install requirements.txt."
        ) from exc
    return scv


def comma_list(value: str | None) -> list[str]:
    if not value:
        return []
    return [item.strip() for item in value.split(",") if item.strip()]


def read_dense_gene_table(path: Path, sample: str):
    """Read the whitespace-delimited gene-by-cell tables used in the R code."""
    ad, _, _, pd, _, sparse = import_analysis_stack()
    frame = pd.read_csv(path, sep=r"\s+", index_col=0)
    frame.index = frame.index.astype(str)
    frame.columns = [f"{sample}_{barcode}" for barcode in frame.columns.astype(str)]
    matrix = sparse.csr_matrix(frame.to_numpy(dtype="float32", copy=False).T)
    return ad.AnnData(
        X=matrix,
        obs=pd.DataFrame(index=frame.columns),
        var=pd.DataFrame(index=frame.index),
    )


def read_sample(row, manifest_dir: Path):
    """Load one sample described by the public manifest."""
    _, _, _, _, sc, _ = import_analysis_stack()
    sample = str(row["sample"])
    data_format = str(row["format"]).lower()
    source = Path(str(row["path"]))
    if not source.is_absolute():
        source = (manifest_dir / source).resolve()

    if data_format == "10x_mtx":
        adata = sc.read_10x_mtx(
            source,
            var_names="gene_symbols",
            make_unique=True,
            cache=False,
        )
        adata.obs_names = [f"{sample}_{barcode}" for barcode in adata.obs_names]
    elif data_format == "dense_table":
        adata = read_dense_gene_table(source, sample)
    elif data_format == "h5ad":
        adata = sc.read_h5ad(source)
        adata.obs_names = [f"{sample}_{barcode}" for barcode in adata.obs_names]
    else:
        raise ValueError(
            f"Unsupported format {data_format!r} for {sample}. "
            "Use 10x_mtx, dense_table, or h5ad."
        )

    adata.var_names_make_unique()
    adata.obs["sample"] = sample
    adata.obs["condition"] = str(row["condition"])
    if "source_accession" in row and str(row["source_accession"]).strip():
        adata.obs["source_accession"] = str(row["source_accession"])
    return adata


def load_manifest(manifest_path: Path):
    """Load and concatenate all samples using genes shared across datasets."""
    _, _, _, pd, sc, _ = import_analysis_stack()
    manifest = pd.read_csv(manifest_path)
    required = {"sample", "condition", "format", "path"}
    missing = required.difference(manifest.columns)
    if missing:
        raise ValueError(f"Manifest is missing columns: {sorted(missing)}")

    datasets = [
        read_sample(row, manifest_path.parent)
        for _, row in manifest.iterrows()
    ]
    if not datasets:
        raise ValueError("The manifest contains no samples.")

    adata = sc.concat(
        datasets,
        join="inner",
        merge="same",
        index_unique=None,
    )
    adata.obs_names_make_unique()
    return adata


def save_scanpy_figure(plotter, output_path: Path) -> None:
    """Run a Scanpy plotting callback and save the active Matplotlib figure."""
    _, plt, _, _, _, _ = import_analysis_stack()
    plotter()
    plt.savefig(output_path, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close("all")


def save_interpretation_figures(adata, markers, figure_dir: Path) -> None:
    """Save marker, feature, and sample-composition views."""
    _, plt, _, pd, sc, _ = import_analysis_stack()

    significant = markers.loc[markers["pvals_adj"] < 0.05].copy()
    top_markers = (
        significant.sort_values(["group", "scores"], ascending=[True, False])
        .groupby("group", observed=True)
        .head(3)["names"]
        .drop_duplicates()
        .tolist()
    )
    if top_markers:
        save_scanpy_figure(
            lambda: sc.pl.dotplot(
                adata,
                top_markers,
                groupby="cluster",
                use_raw=True,
                standard_scale="var",
                color_map="viridis",
                show=False,
            ),
            figure_dir / "top_cluster_markers_dotplot.png",
        )

    candidate_genes = [
        "Ccl2",
        "Ccl4",
        "S100a8",
        "S100a9",
        "Tnf",
        "Stat1",
        "Irf7",
        "Klf4",
    ]
    feature_genes = [gene for gene in candidate_genes if gene in adata.var_names]
    if feature_genes:
        save_scanpy_figure(
            lambda: sc.pl.umap(
                adata,
                color=feature_genes,
                use_raw=True,
                ncols=4,
                color_map="magma",
                show=False,
            ),
            figure_dir / "inflammation_gene_umaps.png",
        )

    composition = pd.crosstab(
        adata.obs["cluster"],
        adata.obs["condition"],
        normalize="index",
    )
    ax = composition.plot(
        kind="bar",
        stacked=True,
        figsize=(8, 5),
        width=0.85,
        colormap="Set2",
    )
    ax.set_ylabel("Fraction of cells within cluster")
    ax.set_xlabel("Leiden cluster")
    ax.set_title("Condition composition of monocyte clusters")
    ax.legend(title="Condition", bbox_to_anchor=(1.02, 1), loc="upper left")
    plt.tight_layout()
    plt.savefig(
        figure_dir / "cluster_condition_composition.png",
        dpi=300,
        bbox_inches="tight",
        facecolor="white",
    )
    plt.close("all")


def preprocess_expression(args) -> None:
    """Reimplement the original count-matrix preprocessing in Python."""
    _, _, _, pd, sc, _ = import_analysis_stack()
    sc.settings.verbosity = 2
    sc.set_figure_params(dpi=100, facecolor="white", frameon=False)

    output_dir = args.output_dir.resolve()
    figure_dir = output_dir / "figures"
    table_dir = output_dir / "tables"
    figure_dir.mkdir(parents=True, exist_ok=True)
    table_dir.mkdir(parents=True, exist_ok=True)

    adata = load_manifest(args.manifest.resolve())
    print(f"Loaded {adata.n_obs:,} cells and {adata.n_vars:,} shared genes.")

    sc.pp.filter_cells(adata, min_genes=args.min_genes)
    sc.pp.filter_genes(adata, min_cells=args.min_cells)
    adata.var["mt"] = adata.var_names.str.startswith(("mt-", "MT-"))
    sc.pp.calculate_qc_metrics(
        adata,
        qc_vars=["mt"],
        percent_top=None,
        log1p=False,
        inplace=True,
    )
    adata = adata[adata.obs["pct_counts_mt"] <= args.max_pct_mt].copy()
    adata.layers["counts"] = adata.X.copy()

    sc.pp.normalize_total(adata, target_sum=args.target_sum)
    sc.pp.log1p(adata)
    adata.raw = adata

    if args.hvg_fraction is not None:
        n_top_genes = max(1, round(args.hvg_fraction * adata.n_vars))
    else:
        n_top_genes = args.n_top_genes
    n_top_genes = min(n_top_genes, adata.n_vars)
    sc.pp.highly_variable_genes(
        adata,
        flavor="seurat",
        n_top_genes=n_top_genes,
        subset=False,
    )
    # Scale only the highly variable genes. Scaling the complete merged matrix
    # can densify tens of thousands of genes and consume several gigabytes.
    hvg = adata[:, adata.var["highly_variable"]].copy()
    sc.pp.scale(hvg, max_value=10)
    max_pcs = max(2, min(args.n_pcs, adata.n_obs - 1, adata.n_vars - 1))
    sc.tl.pca(
        hvg,
        n_comps=max_pcs,
        random_state=args.random_state,
    )
    adata.obsm["X_pca"] = hvg.obsm["X_pca"].copy()
    adata.uns["pca"] = hvg.uns["pca"].copy()
    sc.pp.neighbors(
        adata,
        n_pcs=max_pcs,
        n_neighbors=args.n_neighbors,
        random_state=args.random_state,
    )
    sc.tl.umap(adata, random_state=args.random_state)
    sc.tl.leiden(
        adata,
        resolution=args.resolution,
        key_added="cluster",
        random_state=args.random_state,
    )

    excluded = comma_list(args.exclude_clusters)
    if excluded:
        keep = ~adata.obs["cluster"].astype(str).isin(excluded)
        adata = adata[keep].copy()
        if adata.n_obs == 0:
            raise ValueError("Cluster exclusion removed every cell.")
        sc.pp.neighbors(
            adata,
            n_pcs=max_pcs,
            n_neighbors=args.n_neighbors,
            random_state=args.random_state,
        )
        sc.tl.umap(adata, random_state=args.random_state)
        sc.tl.leiden(
            adata,
            resolution=args.recluster_resolution,
            key_added="cluster",
            random_state=args.random_state,
        )

    sc.tl.rank_genes_groups(
        adata,
        groupby="cluster",
        method="wilcoxon",
        use_raw=True,
    )
    markers = sc.get.rank_genes_groups_df(adata, group=None)

    adata.write(output_dir / "monocyte_expression.h5ad")
    adata.obs.to_csv(table_dir / "cell_metadata.csv", index_label="cell_id")
    adata.var.to_csv(table_dir / "gene_metadata.csv", index_label="gene")
    markers.to_csv(table_dir / "cluster_markers.csv", index=False)
    pd.DataFrame(
        adata.obsm["X_umap"],
        index=adata.obs_names,
        columns=["UMAP1", "UMAP2"],
    ).to_csv(table_dir / "umap_coordinates.csv", index_label="cell_id")

    save_scanpy_figure(
        lambda: sc.pl.violin(
            adata,
            ["n_genes_by_counts", "total_counts", "pct_counts_mt"],
            groupby="sample",
            rotation=45,
            show=False,
        ),
        figure_dir / "qc_by_sample.png",
    )
    save_scanpy_figure(
        lambda: sc.pl.umap(
            adata,
            color=["condition", "sample", "cluster"],
            wspace=0.35,
            show=False,
        ),
        figure_dir / "monocyte_umap_overview.png",
    )
    save_interpretation_figures(adata, markers, figure_dir)
    print(f"Expression analysis written to {output_dir}")


def require_velocity_layers(adata) -> None:
    required = {"spliced", "unspliced"}
    missing = required.difference(adata.layers.keys())
    if missing:
        raise SystemExit(
            "RNA velocity was not run because the input lacks genuine "
            f"{sorted(missing)} layers. Standard filtered count matrices contain "
            "total expression only. Generate a velocyto loom or another "
            "spliced/unspliced AnnData object from alignment-level data."
        )


def canonicalize_loom_cells(adata, sample: str) -> None:
    """Match the historical velocyto/Seurat barcode reconciliation."""
    canonical = []
    for raw_name in adata.obs_names.astype(str):
        barcode = raw_name.split(":", 1)[-1]
        if barcode.endswith("x"):
            barcode = barcode[:-1]
        if barcode.endswith("-1"):
            barcode = barcode[:-2]
        canonical.append(f"{sample}_{barcode}")
    adata.obs_names = canonical
    adata.obs_names_make_unique()
    adata.obs["sample"] = sample


def load_velocity_data(args):
    """Read one velocity object or concatenate the historical loom manifest."""
    _, _, _, pd, sc, _ = import_analysis_stack()
    scv = import_scvelo()
    if args.velocity_input:
        velocity = scv.read(str(args.velocity_input.resolve()), cache=False)
        if args.sample_name:
            canonicalize_loom_cells(velocity, args.sample_name)
        return velocity

    manifest_path = args.velocity_manifest.resolve()
    manifest = pd.read_csv(manifest_path)
    required = {"sample", "path"}
    missing = required.difference(manifest.columns)
    if missing:
        raise ValueError(f"Velocity manifest is missing columns: {sorted(missing)}")

    datasets = []
    for _, row in manifest.iterrows():
        sample = str(row["sample"])
        loom_path = Path(str(row["path"]))
        if not loom_path.is_absolute():
            loom_path = (manifest_path.parent / loom_path).resolve()
        adata = scv.read(str(loom_path), cache=False)
        require_velocity_layers(adata)
        canonicalize_loom_cells(adata, sample)
        if "condition" in row and str(row["condition"]).strip():
            adata.obs["condition"] = str(row["condition"])
        datasets.append(adata)

    velocity = sc.concat(
        datasets,
        join="inner",
        merge="same",
        index_unique=None,
    )
    velocity.obs_names_make_unique()
    return velocity


def merge_velocity_layers(expression, velocity):
    """Attach velocity layers to a preprocessed object using exact identifiers."""
    common_cells = expression.obs_names.intersection(velocity.obs_names)
    common_genes = expression.var_names.intersection(velocity.var_names)
    if len(common_cells) == 0:
        raise ValueError(
            "No shared cell identifiers. Prefixing and barcode suffixes must "
            "match between the expression object and velocity input."
        )
    if len(common_genes) == 0:
        raise ValueError("No shared gene identifiers between the two inputs.")

    expression = expression[common_cells, common_genes].copy()
    velocity = velocity[common_cells, common_genes].copy()
    expression.layers["spliced"] = velocity.layers["spliced"].copy()
    expression.layers["unspliced"] = velocity.layers["unspliced"].copy()
    if "ambiguous" in velocity.layers:
        expression.layers["ambiguous"] = velocity.layers["ambiguous"].copy()
    # Use molecule counts for velocity preprocessing while retaining the
    # expression object's metadata and precomputed embedding.
    expression.X = (
        expression.layers["spliced"] + expression.layers["unspliced"]
    ).copy()
    return expression


def prepare_velocity_counts(adata, min_shared_counts: int, n_top_genes: int) -> None:
    """Preprocess velocity layers with the current scVelo/Scanpy API."""
    _, _, _, _, sc, _ = import_analysis_stack()
    scv = import_scvelo()
    scv.pp.filter_and_normalize(
        adata,
        min_shared_counts=min_shared_counts,
    )
    if "log1p" not in adata.uns:
        sc.pp.log1p(adata)
    if n_top_genes and adata.n_vars > n_top_genes:
        sc.pp.highly_variable_genes(
            adata,
            flavor="seurat",
            n_top_genes=n_top_genes,
            subset=True,
        )


def compute_velocity_moments(adata, n_pcs: int, n_neighbors: int, random_state: int) -> None:
    """Build the Scanpy neighbor graph before calculating scVelo moments."""
    _, _, _, _, sc, _ = import_analysis_stack()
    scv = import_scvelo()
    usable_pcs = max(2, min(n_pcs, adata.n_obs - 1, adata.n_vars - 1))
    sc.tl.pca(adata, n_comps=usable_pcs, random_state=random_state)
    sc.pp.neighbors(
        adata,
        n_pcs=usable_pcs,
        n_neighbors=n_neighbors,
        random_state=random_state,
    )
    scv.pp.moments(adata)


def save_velocity_plot(plotter, output_path: Path) -> None:
    _, plt, _, _, _, _ = import_analysis_stack()
    plotter()
    plt.savefig(output_path, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close("all")


def run_velocity(args) -> None:
    """Run scVelo only when authentic splicing layers are available."""
    _, _, _, pd, sc, _ = import_analysis_stack()
    scv = import_scvelo()
    scv.settings.verbosity = 3
    scv.set_figure_params("scvelo", dpi=100, facecolor="white")

    velocity = load_velocity_data(args)
    require_velocity_layers(velocity)
    if args.expression_h5ad:
        expression = sc.read_h5ad(args.expression_h5ad.resolve())
        adata = merge_velocity_layers(expression, velocity)
    else:
        adata = velocity
    include_samples = comma_list(args.include_samples)
    exclude_samples = comma_list(args.exclude_samples)
    if include_samples:
        adata = adata[adata.obs["sample"].isin(include_samples)].copy()
    if exclude_samples:
        adata = adata[~adata.obs["sample"].isin(exclude_samples)].copy()
    if adata.n_obs == 0:
        raise ValueError("Sample filtering removed every cell.")

    output_dir = args.output_dir.resolve()
    figure_dir = output_dir / "figures"
    table_dir = output_dir / "tables"
    figure_dir.mkdir(parents=True, exist_ok=True)
    table_dir.mkdir(parents=True, exist_ok=True)

    prepare_velocity_counts(
        adata,
        min_shared_counts=args.min_shared_counts,
        n_top_genes=min(args.n_top_genes, adata.n_vars),
    )
    compute_velocity_moments(
        adata,
        n_pcs=args.n_pcs,
        n_neighbors=args.n_neighbors,
        random_state=args.random_state,
    )
    if "X_umap" not in adata.obsm:
        sc.tl.umap(adata, random_state=args.random_state)

    if args.mode == "dynamical":
        scv.tl.recover_dynamics(adata, n_jobs=args.n_jobs)
    scv.tl.velocity(adata, mode=args.mode)
    scv.tl.velocity_graph(adata, n_jobs=args.n_jobs)
    scv.tl.velocity_confidence(adata)
    scv.tl.velocity_pseudotime(adata)

    color = args.color if args.color in adata.obs else None
    save_velocity_plot(
        lambda: scv.pl.velocity_embedding_stream(
            adata,
            basis="umap",
            color=color,
            legend_loc="right margin",
            title=(
                f"Monocyte RNA velocity ({args.mode}; "
                f"{args.n_pcs} PCs, {args.n_neighbors} neighbors)"
            ),
            show=False,
        ),
        figure_dir / "monocyte_scvelo_stream.png",
    )
    save_velocity_plot(
        lambda: scv.pl.proportions(
            adata,
            groupby=color,
            show=False,
        ),
        figure_dir / "spliced_unspliced_proportions.png",
    )

    genes = [gene for gene in comma_list(args.phase_genes) if gene in adata.var_names]
    if genes:
        save_velocity_plot(
            lambda: scv.pl.velocity(
                adata,
                genes,
                color=color,
                ncols=2,
                show=False,
            ),
            figure_dir / "velocity_phase_portraits.png",
        )

    if color:
        scv.tl.rank_velocity_genes(
            adata,
            groupby=color,
            min_corr=args.min_corr,
        )
        pd.DataFrame(
            adata.uns["rank_velocity_genes"]["names"]
        ).to_csv(table_dir / "ranked_velocity_genes.csv", index=False)

    summary_columns = [
        column
        for column in [
            args.color,
            "velocity_length",
            "velocity_confidence",
            "velocity_pseudotime",
        ]
        if column and column in adata.obs
    ]
    adata.obs[summary_columns].to_csv(
        table_dir / "velocity_cell_summary.csv",
        index_label="cell_id",
    )
    adata.write(output_dir / "monocyte_velocity.h5ad")
    print(f"RNA-velocity analysis written to {output_dir}")


def run_velocyto(args) -> None:
    """Generate or execute the historical velocyto run10x commands."""
    _, _, _, pd, _, _ = import_analysis_stack()
    manifest_path = args.manifest.resolve()
    manifest = pd.read_csv(manifest_path)
    required = {"sample", "cellranger_path"}
    missing = required.difference(manifest.columns)
    if missing:
        raise ValueError(f"Velocyto manifest is missing columns: {sorted(missing)}")

    for _, row in manifest.iterrows():
        cellranger_path = Path(str(row["cellranger_path"]))
        if not cellranger_path.is_absolute():
            cellranger_path = (manifest_path.parent / cellranger_path).resolve()
        command = [
            args.velocyto_executable,
            "run10x",
            "-m",
            str(args.repeat_mask.resolve()),
            str(cellranger_path),
            str(args.gtf.resolve()),
        ]
        print(f"[{row['sample']}] {shlex.join(command)}")
        if args.execute:
            subprocess.run(command, check=True)


def run_reference_demo(args) -> None:
    """Create a clearly labeled scVelo reference figure from its tutorial data."""
    _, _, _, _, sc, _ = import_analysis_stack()
    scv = import_scvelo()
    scv.settings.verbosity = 2
    scv.set_figure_params("scvelo", dpi=100, facecolor="white")

    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    adata = scv.datasets.pancreas()
    require_velocity_layers(adata)
    prepare_velocity_counts(adata, min_shared_counts=20, n_top_genes=2000)
    compute_velocity_moments(
        adata,
        n_pcs=30,
        n_neighbors=30,
        random_state=args.random_state,
    )
    scv.tl.velocity(adata, mode="stochastic")
    scv.tl.velocity_graph(adata)
    if "X_umap" not in adata.obsm:
        sc.tl.umap(adata, random_state=args.random_state)

    save_velocity_plot(
        lambda: scv.pl.velocity_embedding_stream(
            adata,
            basis="umap",
            color="clusters",
            title="scVelo reference-data demonstration (not monocyte data)",
            show=False,
        ),
        output_dir / "scvelo_reference_demo.png",
    )
    print(f"Reference demonstration written to {output_dir}")


def add_common_embedding_args(parser) -> None:
    parser.add_argument("--n-top-genes", type=int, default=2000)
    parser.add_argument("--n-pcs", type=int, default=15)
    parser.add_argument("--n-neighbors", type=int, default=30)
    parser.add_argument("--random-state", type=int, default=0)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)

    expression = commands.add_parser(
        "expression",
        help="QC, normalize, cluster, and visualize ordinary count matrices.",
    )
    expression.add_argument("--manifest", type=Path, required=True)
    expression.add_argument("--output-dir", type=Path, default=Path("results/expression"))
    expression.add_argument("--min-genes", type=int, default=200)
    expression.add_argument("--min-cells", type=int, default=3)
    expression.add_argument("--max-pct-mt", type=float, default=20.0)
    expression.add_argument("--target-sum", type=float, default=10_000)
    expression.add_argument("--resolution", type=float, default=0.2)
    expression.add_argument(
        "--hvg-fraction",
        type=float,
        help="Select this fraction of genes as highly variable, e.g. 0.05.",
    )
    expression.add_argument("--exclude-clusters", default="")
    expression.add_argument("--recluster-resolution", type=float, default=0.3)
    add_common_embedding_args(expression)
    expression.set_defaults(func=preprocess_expression)

    velocity = commands.add_parser(
        "velocity",
        help="Run the publication scVelo workflow on one object or a loom manifest.",
    )
    velocity_source = velocity.add_mutually_exclusive_group(required=True)
    velocity_source.add_argument("--velocity-input", type=Path)
    velocity_source.add_argument("--velocity-manifest", type=Path)
    velocity.add_argument(
        "--sample-name",
        help="Canonical sample prefix when a single raw loom is supplied.",
    )
    velocity.add_argument("--expression-h5ad", type=Path)
    velocity.add_argument("--output-dir", type=Path, default=Path("results/velocity"))
    velocity.add_argument(
        "--mode",
        choices=["deterministic", "stochastic", "dynamical"],
        default="dynamical",
    )
    velocity.add_argument("--min-shared-counts", type=int, default=20)
    velocity.add_argument("--color", default="cluster")
    velocity.add_argument(
        "--phase-genes",
        default="Ccl2,Ccl4,S100a8,S100a9,Tnf,Rsad2,Stat1,Irf7",
    )
    velocity.add_argument("--n-jobs", type=int, default=1)
    velocity.add_argument("--min-corr", type=float, default=0.3)
    velocity.add_argument(
        "--include-samples",
        default="",
        help="Comma-separated canonical samples to retain.",
    )
    velocity.add_argument(
        "--exclude-samples",
        default="",
        help="Comma-separated canonical samples to remove.",
    )
    add_common_embedding_args(velocity)
    velocity.set_defaults(n_pcs=13, n_neighbors=30)
    velocity.set_defaults(func=run_velocity)

    velocyto = commands.add_parser(
        "velocyto",
        help="Print or execute velocyto run10x for every sample in a manifest.",
    )
    velocyto.add_argument("--manifest", type=Path, required=True)
    velocyto.add_argument("--repeat-mask", type=Path, required=True)
    velocyto.add_argument("--gtf", type=Path, required=True)
    velocyto.add_argument("--velocyto-executable", default="velocyto")
    velocyto.add_argument(
        "--execute",
        action="store_true",
        help="Execute commands; otherwise only print them.",
    )
    velocyto.set_defaults(func=run_velocyto)

    demo = commands.add_parser(
        "reference-demo",
        help="Generate a labeled scVelo tutorial-data figure.",
    )
    demo.add_argument("--output-dir", type=Path, default=Path("results/reference_demo"))
    demo.add_argument("--random-state", type=int, default=0)
    demo.set_defaults(func=run_reference_demo)
    return parser


def main(argv: Iterable[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    args.func(args)
    return 0


if __name__ == "__main__":
    sys.exit(main())
