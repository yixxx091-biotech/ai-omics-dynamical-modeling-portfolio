# Data, interpretation, and limitations

## Public source

The workflow uses the public 10x Genomics sample:

`SC3_v3_NextGem_DI_CellPlex_CRISPR_A549_30K_A549_Small_Pool_v2_No_Treatment`

The download commands are preserved in `scripts/00_download_10x_data.ps1`.

## What "500-cell dataset" means

The workflow selects 500 real cell barcodes from the public dataset and filters the source BAM to reads carrying those barcodes. This creates a compact demonstration subset. It does not simulate 500 artificial cells.

## What "infra" means

`infra` is shorthand for infrastructure: the GRCh38 reference genome, gene annotation, and indices required by tools such as velocyto and samtools.

## What CellRank contributes

CellRank produces a sparse cell-cell transition matrix. The demo then bins cells into time-ordered states and aggregates cell-cell transition mass into state-state probabilities.

State centroids are useful for plotting but do not fully represent biological state. A production machine-learning export should add:

- mean or pseudobulk expression per state
- PCA coordinates or learned latent vectors
- perturbation and treatment metadata
- replicate and batch identifiers
- transition uncertainty or bootstrap support
- stronger minimum cell-count thresholds

## Demo-scale QC

The 500-cell subset is deliberately small. Individual perturbation groups contain only 15 to 28 cells in the included run. The code therefore marks the exported fragments as demonstration rows rather than production training candidates.

## Scientific interpretation

The inferred backbone is a trajectory hypothesis constrained to forward-time state transitions. It should not be interpreted as proof of causal gene regulation without replication, uncertainty analysis, and orthogonal validation.
