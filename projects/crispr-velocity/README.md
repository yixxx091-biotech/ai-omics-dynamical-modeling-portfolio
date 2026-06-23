# Public CRISPR velocity workflow

This project publishes the reproducible upstream portion of a perturbation
single-cell workflow:

```text
public 10x CRISPR data
-> deterministic 500-cell subset
-> velocyto spliced/unspliced counts
-> scVelo RNA velocity
-> guide/target assignment
-> perturbation-specific velocity analysis
```

![CRISPR target overview](results/figures/crispr_targets_overview.png)

## Included code

The reviewed scripts cover:

1. public data download;
2. barcode-based BAM subsetting and velocyto;
3. expression/loom reconciliation and a scVelo smoke test;
4. CRISPR guide assignment;
5. target-specific velocity visualization;
6. CRISPR-first dynamical or stochastic velocity analysis.

Run order:

```bash
bash scripts/00_subset_500_cells_and_run_velocyto.sh
python scripts/01_scvelo_smoke_test.py
python scripts/02_add_crispr_and_plot.py
python scripts/03_velocity_by_crispr_target.py
python scripts/04_crispr_first_random_dynamics.py
```

The download helper is
[`scripts/00_download_10x_data.ps1`](scripts/00_download_10x_data.ps1).

## Deliberately withheld stage

The public repository does **not** disclose the final CellRank 2
transition-aggregation and machine-learning training-data generation code.
That private stage converts cell-level transition matrices into ordered
state-level backbones and LazyNet-ready trajectory fragments.

Representative figures and compact result tables from that stage remain
available for inspection, but they are outputs rather than a release of the
private implementation. Full source is retained only in the restricted
technical-review repository.

## Data and interpretation

The demonstration uses a deterministic 500-cell subset of the public 10x
Genomics A549 CRISPR dataset. Small perturbation groups and stochastic
fallbacks make this a workflow demonstration, not a validated causal result.

- [Data and limitations](docs/DATA_AND_LIMITATIONS.md)
- [Workflow PDF](docs/10x_crispr_velocity_workflow.pdf)

Large BAM, reference, loom, and H5AD files are intentionally excluded.
