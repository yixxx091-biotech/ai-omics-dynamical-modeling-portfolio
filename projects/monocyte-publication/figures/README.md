# Historical figure notes

These PNG files were copied from the archived publication-analysis workspace.
They are retained as representative historical outputs.

The `python_real_monocyte_*` figures were generated on June 23, 2026 by
executing the public Python pipeline against the eight real monocyte count
matrices:

- `python_real_monocyte_umap.png`: condition, sample, and Leiden-cluster UMAPs.
- `python_real_monocyte_qc.png`: genes, total counts, and mitochondrial
  fraction by sample.
- `python_real_monocyte_markers.png`: top three ranked markers per cluster.
- `python_real_monocyte_inflammation_genes.png`: selected inflammatory and
  interferon-associated genes on the UMAP.
- `python_real_monocyte_condition_composition.png`: within-cluster condition
  proportions.

- `original_integrated_umap.png` came from `bigc_umap_15.png`.
- `original_cross_dataset_umap.png` came from
  `liXsepmice_dim14_all.png`.
- `original_expression_heatmap.png` came from
  `pub080624_model6_orig_heat.png`.
- `scvelo_reference_demo.png` was generated on June 23, 2026 by running the
  public `reference-demo` command with scVelo 0.3.4 and the package's pancreas
  tutorial dataset. It is a software/reproducibility demonstration, not a
  result from the monocyte publication.
- `original_monocyte_scvelo_dynamical.png` came from the archived
  `mono_nopba_dyn_13_30.png`.
- `original_panmonocyte_scvelo_dynamical.png` came from the archived
  `panmono_dyn_13_30.png`.
- `original_panmonocyte_umap.png` came from the archived
  `panmono_cluster_03.png`.

The figures predate this Python reimplementation. The new script does not
claim pixel-level reproduction because package versions, graph construction,
random seeds, and the exploratory manual cluster exclusions differ.
