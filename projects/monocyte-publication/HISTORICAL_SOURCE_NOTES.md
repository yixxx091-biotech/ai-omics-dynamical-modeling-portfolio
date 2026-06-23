# Historical source-to-Python mapping

The public Python workflow was reconstructed from the following archived Li
Lab scripts.

| Archived file | Historical role | Public Python replacement |
| --- | --- | --- |
| `rnav.sh` | Run `velocyto run10x` using the mm10 repeat mask and reference GTF | `velocyto` command plus `velocyto_manifest.csv` |
| `panmono.R` | Load 11 10x samples; normalize; select 5% variable genes; PCA/UMAP; remove cluster 3; recluster; export cell IDs, embedding, and clusters | `expression` command plus `panmonocyte_manifest.csv` |
| `velomaster.py` | Combine 11 loom files; rename loom sample/barcode IDs; attach Seurat UMAP/clusters; run dynamical scVelo with 13 PCs and 30 neighbors; rank velocity genes | `velocity` command plus `velocyto_manifest.csv` |
| `velocyto.R` | Earlier four-sample PBS/LPS RNA-velocity analysis on t-SNE | Superseded by the Python/scVelo workflow |
| `3pvelo.R` | Earlier PBS/LPS/4-PBA RNA-velocity analysis | Superseded by the Python/scVelo workflow |
| `lpso.R` | Earlier LPS-only velocity analysis | Reproducible through velocity sample filters |

Private cluster filesystem paths and scheduler/account settings were not
copied. The public manifests contain only portable relative placeholders.

## Historical scVelo settings preserved

- velocity mode: `dynamical`
- principal components: `13`
- neighbors: `30`
- dynamics recovery before velocity calculation
- stream visualization on the precomputed UMAP
- ranked velocity genes grouped by cluster
- minimum velocity-gene correlation: `0.3`

The Python rewrite uses canonical cell names of the form
`sample_barcode`. It removes the velocyto loom colon/prefix convention and the
10x `-1` barcode suffix before intersecting cells, matching the intent of the
archived barcode-reconciliation code.
