# AI-Omics and Dynamical Modeling Portfolio

This public portfolio presents selected architectures, workflow diagrams, and
research results from projects in interpretable dynamical modeling and
single-cell CRISPR trajectory analysis.

This repository is a **documentation, selected-results, and reproducible-code
portfolio**. Sanitized code is included where its inputs and limitations can
be described responsibly. It does not contain trained-model checkpoints, raw
sequencing data, large intermediate analysis objects, private design notes, or
development history.

## Portfolio overview

![AI-omics workflow and model architecture](assets/ai_omics_workflow.png)

The work connects two themes:

- interpretable neural operators for dynamical and ODE-style forecasting;
- transformation of perturbation single-cell data into inspectable
  transition-state representations.

## Projects

See the compact [project index](projects/) for the disclosure status and
deliverables of each project.

### CRISPR perturbation and RNA velocity

![Perturbation scRNA-seq workflow](assets/perturbation_scrna_markov_workflow.png)

The [public CRISPR workflow](projects/crispr-velocity/) releases the upstream
implementation from public-data acquisition through perturbation-specific
scVelo dynamics. The final CellRank 2 transition aggregation and training-data
export code remains restricted and is explicitly documented as such.

## Cross-project architecture

![Integrated multi-omics analytics](assets/integrated_multiomics_analytics_workflow.png)

This diagram summarizes a broader analytics path from single-cell, immune
repertoire, and bulk sequencing inputs through quality control, statistical
analysis, trajectory inference, regulatory-network analysis, and
human-generated biological interpretation.

### Selected CRISPR outputs

The retained figures show representative perturbation groups, RNA-velocity
output, and state-level CellRank backbones:

- [CRISPR target overview](projects/crispr-velocity/results/figures/crispr_targets_overview.png)
- [PAIP2 RNA velocity](projects/crispr-velocity/results/figures/paip2_scvelo_velocity.png)
- [PAIP2 state backbone](projects/crispr-velocity/results/figures/paip2_cellrank_backbone.png)
- [GSK3A state backbone](projects/crispr-velocity/results/figures/gsk3a_cellrank_backbone.png)

Compact, machine-readable result tables are available under
[`projects/crispr-velocity/results/tables`](projects/crispr-velocity/results/tables/). The demonstration uses a
deterministic 500-cell subset of a public 10x Genomics dataset. Individual
perturbation groups are small, so the retained rows are demonstration outputs,
not production training candidates.

See:

- [Disclosure boundary](projects/crispr-velocity/DISCLOSURE_BOUNDARY.md)
- [Workflow PDF](projects/crispr-velocity/docs/10x_crispr_velocity_workflow.pdf)
- [Data and limitations](projects/crispr-velocity/docs/DATA_AND_LIMITATIONS.md)

### LazyFormer-ODE forecasting

Three held-out rollout evaluations are included under
[`projects/lazyformer-ode`](projects/lazyformer-ode/). They use the same 16-feature dataset,
model scale, seed, preprocessing, 512-epoch budget, and four refinement steps.
They differ in loss balancing:

| Run | Loss balancing | Pearson | RMSE | NMSE | Directional AUC |
| --- | --- | ---: | ---: | ---: | ---: |
| 26 | Fixed point, derivative, and semigroup weights | 0.829 | 0.259 | 0.318 | 0.509 |
| 28 | ReLoBRaLo over derivative and semigroup losses | **0.842** | 0.273 | 0.353 | 0.476 |
| 29 | Stronger multi-loss fit; exploratory overfit regime | 0.800 | 0.281 | 0.375 | 0.492 |

Run 26 gives the lower absolute and normalized error. Run 28 gives the higher
trajectory correlation, showing that adaptive loss balancing changes the
optimization tradeoff rather than dominating every metric. Run 29 is retained
to inspect study-specific deviations and possible unusual motifs, with an
explicit warning that these can equally be noise or model hallucination. The
corresponding [machine-readable comparison](projects/lazyformer-ode/evidence/metrics.csv) and
sample plots are retained so the result is inspectable rather than represented
by a single best-looking score.

Run 26 examples:

- [Sample 0](projects/lazyformer-ode/evidence/run26_sample0.png)
- [Sample 5](projects/lazyformer-ode/evidence/run26_sample5.png)

Run 28 examples:

- [Sample 0](projects/lazyformer-ode/evidence/run28_sample0.png)
- [Sample 5](projects/lazyformer-ode/evidence/run28_sample5.png)

Run 29 examples:

- [Sample 0](projects/lazyformer-ode/evidence/run29_sample0.png)
- [Sample 5](projects/lazyformer-ode/evidence/run29_sample5.png)

These plots demonstrate experimental behavior; they are not a claim of
clinical, regulatory, or universal predictive validity.

The project now also includes a reviewed
[runnable method capsule](projects/lazyformer-ode/capsule/) and a
[scientific reasoning note](projects/lazyformer-ode/SCIENTIFIC_REASONING.md).
The capsule demonstrates gene-wise focus, time conditioning, iterative
Euler-style updates, feature masks, and trajectory-consistency losses on a
small synthetic coupled system. It is intentionally compact and is not a
release of the full research trainer or trained checkpoints.

### Published monocyte analysis: Python reimplementation

The [monocyte publication workflow](projects/monocyte-publication/) documents
how the archived Seurat analysis loaded and combined public count matrices,
performed QC, normalization, PCA, UMAP, clustering, and marker analysis. A
single Python CLI reimplements those stages and adds a separate scVelo command
that runs only when authentic spliced/unspliced layers are supplied.

Representative historical outputs are included:

- [Python-generated real monocyte UMAP](projects/monocyte-publication/figures/python_real_monocyte_umap.png)
- [Python-generated marker dot plot](projects/monocyte-publication/figures/python_real_monocyte_markers.png)
- [Python-generated inflammatory-gene UMAPs](projects/monocyte-publication/figures/python_real_monocyte_inflammation_genes.png)
- [Integrated UMAP](projects/monocyte-publication/figures/original_integrated_umap.png)
- [Cross-dataset UMAP](projects/monocyte-publication/figures/original_cross_dataset_umap.png)
- [Expression heatmap](projects/monocyte-publication/figures/original_expression_heatmap.png)
- [Original monocyte dynamical scVelo](projects/monocyte-publication/figures/original_monocyte_scvelo_dynamical.png)
- [Original pan-monocyte dynamical scVelo](projects/monocyte-publication/figures/original_panmonocyte_scvelo_dynamical.png)
- [Labeled scVelo reference-data demonstration](projects/monocyte-publication/figures/scvelo_reference_demo.png)

## Scope and access

This portfolio is intended for professional and technical review. It shows the
problem framing, architecture, output contracts, and selected experimental
evidence while keeping explicitly restricted final-stage implementation
details out of the public repository.

Additional experimental code and large analysis inputs remain private when
they cannot be distributed responsibly. A focused technical walkthrough may
be arranged for serious reviewers.

## Important limitations

- The projects are research prototypes, not clinical software.
- The single-cell workflow is a small-scale demonstration based on public data.
- Figures and metrics should not be interpreted as validated biological or
  therapeutic conclusions.
- Reproduction depends on obtaining the cited public data and, for true RNA
  velocity, alignment-derived spliced/unspliced counts.

## Rights

Copyright (c) 2026 Ziyue Yi. All rights reserved.

The public availability of these materials does not grant permission to copy,
modify, redistribute, train on, or commercially use them. Contact the author
for permission or technical-review access.
