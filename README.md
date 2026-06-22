# AI-Omics and Dynamical Modeling Portfolio

This public portfolio presents selected architectures, workflow diagrams, and
research results from projects in interpretable dynamical modeling and
single-cell CRISPR trajectory analysis.

This repository is intentionally a **documentation and results portfolio**.
It does not contain source code, trained-model checkpoints, raw sequencing
data, intermediate analysis objects, private design notes, or development
history.

## Portfolio overview

![AI-omics workflow and model architecture](assets/ai_omics_workflow.png)

The work connects two themes:

- interpretable neural operators for dynamical and ODE-style forecasting;
- transformation of perturbation single-cell data into inspectable
  transition-state representations.

## Architecture and workflow diagrams

### Perturbation scRNA-seq to Markov-style training fragments

![Perturbation scRNA-seq workflow](assets/perturbation_scrna_markov_workflow.png)

The demonstrated workflow begins with public 10x Genomics CRISPR data and
connects guide assignment, RNA velocity, CellRank transition probabilities,
pseudotime-derived states, and QC-gated trajectory fragments.

### Integrated multi-omics analytics

![Integrated multi-omics analytics](assets/integrated_multiomics_analytics_workflow.png)

This diagram summarizes a broader analytics path from single-cell, immune
repertoire, and bulk sequencing inputs through quality control, statistical
analysis, trajectory inference, regulatory-network analysis, and
human-generated biological interpretation.

## Selected results

### Single-cell CRISPR trajectory demonstration

The retained figures show representative perturbation groups, RNA-velocity
output, and state-level CellRank backbones:

- [CRISPR target overview](results/crispr/figures/crispr_targets_overview.png)
- [PAIP2 RNA velocity](results/crispr/figures/paip2_scvelo_velocity.png)
- [PAIP2 state backbone](results/crispr/figures/paip2_cellrank_backbone.png)
- [GSK3A state backbone](results/crispr/figures/gsk3a_cellrank_backbone.png)

Compact, machine-readable result tables are available under
[`results/crispr/tables`](results/crispr/tables/). The demonstration uses a
deterministic 500-cell subset of a public 10x Genomics dataset. Individual
perturbation groups are small, so the retained rows are demonstration outputs,
not production training candidates.

See:

- [Workflow PDF](docs/10x_crispr_velocity_workflow.pdf)
- [Data and limitations](docs/DATA_AND_LIMITATIONS.md)

### Dynamical forecasting examples

Two matched held-out rollout evaluations are included under
[`results/lazynet`](results/lazynet/). Both use the same 16-feature dataset,
model scale, seed, preprocessing, 512-epoch budget, and four refinement steps.
They differ in loss balancing:

| Run | Loss balancing | Pearson | RMSE | NMSE | Directional AUC |
| --- | --- | ---: | ---: | ---: | ---: |
| 26 | Fixed point, derivative, and semigroup weights | 0.829 | 0.259 | 0.318 | 0.509 |
| 28 | ReLoBRaLo over derivative and semigroup losses | **0.842** | 0.273 | 0.353 | 0.476 |

Run 26 gives the lower absolute and normalized error. Run 28 gives the higher
trajectory correlation, showing that adaptive loss balancing changes the
optimization tradeoff rather than dominating every metric. The corresponding
[machine-readable comparison](results/lazynet/run26_run28_metrics.csv) and
sample plots are retained so the result is inspectable rather than represented
by a single best-looking score.

Run 26 examples:

- [Sample 0](results/lazynet/run26_sample0.png)
- [Sample 5](results/lazynet/run26_sample5.png)

Run 28 examples:

- [Sample 0](results/lazynet/run28_sample0.png)
- [Sample 5](results/lazynet/run28_sample5.png)

These plots demonstrate experimental behavior; they are not a claim of
clinical, regulatory, or universal predictive validity.

## Scope and access

This portfolio is intended for professional and technical review. It shows the
problem framing, architecture, output contracts, and selected experimental
evidence without publicly distributing implementation details.

Code is maintained separately. A focused technical walkthrough or access to a
sanitized review package may be arranged for serious reviewers after the
review scope is agreed.

## Important limitations

- The projects are research prototypes, not clinical software.
- The single-cell workflow is a small-scale demonstration based on public data.
- Figures and metrics should not be interpreted as validated biological or
  therapeutic conclusions.
- Reproduction requires implementation and environment details that are not
  distributed in this public portfolio.

## Rights

Copyright (c) 2026 Ziyue Yi. All rights reserved.

The public availability of these materials does not grant permission to copy,
modify, redistribute, train on, or commercially use them. Contact the author
for permission or technical-review access.
