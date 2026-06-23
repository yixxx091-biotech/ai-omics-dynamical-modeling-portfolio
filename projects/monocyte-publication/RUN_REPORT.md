# Verified Python run

The public Python expression workflow was executed on June 23, 2026 against
the eight locally archived monocyte matrices represented by
`sample_manifest.csv`.

## Parameters

- minimum detected genes per cell: 200
- minimum cells per gene: 3
- maximum mitochondrial fraction: 25%
- normalization target: 10,000 counts per cell
- highly variable genes: 717
- PCA dimensions: 15
- neighbors: 30
- Leiden resolution: 0.2
- random state: 0

## Run summary

- input cells: 8,286
- input shared genes: 31,017
- retained cells after gene-count and mitochondrial QC: 6,545
- retained genes after detection filtering: 15,329
- Leiden clusters: 6
- ranked marker rows exported: 91,974

Retained cells by condition:

| Condition | Cells |
| --- | ---: |
| LPS | 1,693 |
| LPS + 4-PBA | 3,179 |
| PBS | 1,673 |

Retained cells by cluster:

| Cluster | Cells |
| --- | ---: |
| 0 | 1,428 |
| 1 | 1,330 |
| 2 | 1,259 |
| 3 | 1,100 |
| 4 | 837 |
| 5 | 591 |

## Interpretation boundary

These outputs demonstrate executable Python preprocessing, QC, dimensionality
reduction, clustering, marker ranking, and biological feature visualization on
the real count matrices. Cluster IDs are computational labels, not finalized
cell-type annotations.

The LPS + 4-PBA inputs show lower library complexity than the dense-table
cohorts in the QC panel. Consequently, condition separation may include input
format or batch effects and should not be interpreted as treatment causality
without integration, replicate-aware statistics, and source-level QC.

The verified scVelo reference figure proves the velocity code path executes.
The archived monocyte velocity figures prove that authentic monocyte loom
layers were previously analyzed. Recalculation of those vector fields still
requires the original loom files or alignment-level inputs.
