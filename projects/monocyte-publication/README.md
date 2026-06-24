# Monocyte publication workflow: Python and scVelo

This folder is a sanitized Python reimplementation of the monocyte
single-cell preprocessing found in the archived R analysis. It also provides a
real scVelo entry point for spliced/unspliced data.

See [HISTORICAL_SOURCE_NOTES.md](HISTORICAL_SOURCE_NOTES.md) for the direct
mapping from the archived Li Lab scripts to the public Python commands.
See [RUN_REPORT.md](RUN_REPORT.md) for the verified real-data execution
summary.

See the [single-cell data quality and harmonization guide](docs/SINGLE_CELL_DATA_QUALITY_GUIDE.md)
or [download its PDF](docs/single_cell_data_quality_guide.pdf) for a concise
explanation of sequencing QC, Scanpy filtering, normalization, scaling,
visual assessment, PBS-anchored comparisons, and cross-study harmonization.

## What the archived analysis did

The main publication-preparation branch:

1. loaded six whitespace-delimited mouse monocyte count matrices and two 10x
   matrix folders;
2. created one object per sample with minimum thresholds of 200 detected
   features per cell and three cells per gene;
3. merged samples while retaining sample identity;
4. normalized each cell to 10,000 counts and log-transformed expression;
5. selected approximately 5% of genes as variable features;
6. scaled expression, ran PCA, constructed a neighbor graph, calculated UMAP,
   and clustered cells;
7. manually removed selected clusters after visual review and reclustered;
8. used cluster labels to sample ordered cell-state sequences for the later
   interpolation and dynamical-model experiments.

The original R scripts also used Slingshot for pseudotime. A separate archived
workflow contained both velocyto and scVelo analysis:

- `rnav.sh` ran `velocyto run10x` against the mouse repeat mask and Cell Ranger
  reference annotation.
- `velomaster.py` combined 11 loom files, reconciled loom barcodes with Seurat
  cell IDs, reused the Seurat UMAP and cluster assignments, and ran dynamical
  scVelo.
- `velocyto.R`, `3pvelo.R`, and `lpso.R` contain the earlier
  `velocyto.R`/pagoda2 implementation on t-SNE coordinates.

## The important RNA-velocity limitation

The archived `WT*pro.txt` files and `matrix.mtx.gz` folders contain ordinary
gene-expression counts. They do not contain separate `spliced` and
`unspliced` layers. Those layers must be quantified from alignment-level data,
commonly with velocyto, or supplied in a compatible loom/AnnData object.

The Python script therefore has separate commands:

- `expression`: reproduces count-matrix QC, normalization, PCA, UMAP,
  clustering, markers, and exports.
- `velocyto`: prints or executes the original `velocyto run10x` stage for each
  sample in `velocyto_manifest.csv`.
- `velocity`: combines the 11 loom inputs, applies the historical barcode
  reconciliation, and reproduces the publication settings: dynamical mode,
  13 PCs, 30 neighbors, and velocity-gene ranking with `min_corr=0.3`.
- `reference-demo`: downloads the public scVelo pancreas tutorial data and
  generates a clearly labeled reference-data velocity figure. It is never
  presented as a monocyte result.

## Installation

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
```

On Windows PowerShell, activate with:

```powershell
.\.venv\Scripts\Activate.ps1
```

## Expression workflow

Copy or link the public matrices into a local, ignored `data/` folder and
adjust `sample_manifest.csv` if needed:

```bash
python monocyte_velocity_pipeline.py expression \
  --manifest sample_manifest.csv \
  --output-dir results/expression \
  --n-top-genes 717 \
  --n-pcs 15 \
  --resolution 0.2
```

Cluster removal from the exploratory R session is exposed as an explicit,
auditable option rather than hard-coded:

```bash
python monocyte_velocity_pipeline.py expression \
  --manifest sample_manifest.csv \
  --output-dir results/expression_filtered \
  --exclude-clusters 5 \
  --recluster-resolution 0.3
```

Because cluster numbers depend on software versions and random state, inspect
markers and sample composition before excluding any cluster.

For the exact 11-sample velocity design, use `panmonocyte_manifest.csv`
instead. It mirrors the samples listed in the archived `panmono.R` and
`velomaster.py`.

```bash
python monocyte_velocity_pipeline.py expression \
  --manifest panmonocyte_manifest.csv \
  --output-dir results/panmonocyte_expression \
  --hvg-fraction 0.05 \
  --n-pcs 15 \
  --resolution 0.1 \
  --exclude-clusters 3 \
  --recluster-resolution 0.3
```

These match the exploratory settings in `panmono.R`; cluster numbering can
still change across Scanpy/Seurat implementations, so exclusion must be
reviewed rather than applied blindly.

## Genuine scVelo workflow

First generate the loom files from Cell Ranger outputs. Without `--execute`,
the command is a safe preview:

```bash
python monocyte_velocity_pipeline.py velocyto \
  --manifest velocyto_manifest.csv \
  --repeat-mask references/mm10_rmsk.gtf \
  --gtf references/mm10/genes/genes.gtf
```

Add `--execute` after checking every path.

Then combine the loom files and reproduce the archived dynamical-scVelo
settings:

```bash
python monocyte_velocity_pipeline.py velocity \
  --velocity-manifest velocyto_manifest.csv \
  --expression-h5ad results/panmonocyte_expression/monocyte_expression.h5ad \
  --output-dir results/velocity \
  --mode dynamical \
  --n-pcs 13 \
  --n-neighbors 30 \
  --color cluster
```

This runs `recover_dynamics`, calculates the dynamical velocity and velocity
graph, saves a stream plot, and exports ranked velocity genes. The original
cluster/UMAP CSV handoff is replaced by the Python-generated `.h5ad`, so the
full public workflow no longer depends on R.

The archived no-4-PBA panel can be regenerated by excluding the treatment
samples:

```bash
python monocyte_velocity_pipeline.py velocity \
  --velocity-manifest velocyto_manifest.csv \
  --expression-h5ad results/panmonocyte_expression/monocyte_expression.h5ad \
  --exclude-samples pba1,pba2,lpspba1,lpspba2 \
  --output-dir results/monocyte_no_pba_velocity \
  --mode dynamical \
  --n-pcs 13 \
  --n-neighbors 30
```

## Reference-data velocity figure

```bash
python monocyte_velocity_pipeline.py reference-demo \
  --output-dir results/reference_demo
```

The output title states that this is scVelo tutorial data, not monocyte data.

## Included historical figures

Freshly generated from the real count matrices with this Python script:

- `figures/python_real_monocyte_umap.png`
- `figures/python_real_monocyte_qc.png`
- `figures/python_real_monocyte_markers.png`
- `figures/python_real_monocyte_inflammation_genes.png`
- `figures/python_real_monocyte_condition_composition.png`

Archived comparison and velocity figures:

- `figures/original_integrated_umap.png`: integrated murine/public-data UMAP
  from the archived analysis.
- `figures/original_cross_dataset_umap.png`: cross-dataset integration view.
- `figures/original_expression_heatmap.png`: archived clustered-expression
  heatmap.
- `figures/original_monocyte_scvelo_dynamical.png`: archived no-4-PBA
  dynamical scVelo result using 13 PCs and 30 neighbors.
- `figures/original_panmonocyte_scvelo_dynamical.png`: archived 11-sample
  dynamical scVelo result.
- `figures/original_panmonocyte_umap.png`: the expression embedding used by
  the archived pan-monocyte velocity workflow.
- `figures/scvelo_reference_demo.png`: a freshly generated, executable scVelo
  smoke-test figure using the package's public pancreas tutorial data. The
  title explicitly states that it is not monocyte data.

These are historical analysis outputs. Their cluster labels are exploratory
identifiers and should not be read as validated cell-type annotations.

The archived ranked velocity-gene table is included at
`tables/original_monocyte_ranked_velocity_genes.csv`.

## Data policy

Raw sequencing data, large count matrices, `.h5ad`/`.loom` objects, model
weights, and local filesystem paths are intentionally excluded from Git. The
manifest records public accession identifiers and expected local filenames.

## References

- Bergen V. et al. Generalizing RNA velocity to transient cell states through
  dynamical modeling. *Nature Biotechnology* (2020).
- La Manno G. et al. RNA velocity of single cells. *Nature* (2018).
- scVelo RNA Velocity Basics:
  https://scvelo.readthedocs.io/en/stable/VelocityBasics.html
