# Single-cell data quality, preprocessing, and harmonization

This note separates operations that are often grouped loosely under "QC."
They belong to one data-quality workflow, but they solve different problems.

## 1. Sequencing-level quality control

This happens before the expression matrix is analyzed.

- read depth and sequencing saturation
- base-call quality and read length
- mapping and unique-mapping rates
- valid barcode and UMI fractions
- reads assigned to cells
- duplication and exonic, intronic, or intergenic fractions

Typical summaries come from Cell Ranger, FastQC, MultiQC, or the relevant
alignment and quantification pipeline.

## 2. Cell-level quality control

Cell QC asks whether each barcode represents a usable cell rather than an
empty droplet, damaged cell, or likely doublet.

```python
adata.var["mt"] = adata.var_names.str.startswith("mt-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True)

adata = adata[
    (adata.obs["n_genes_by_counts"] >= 200)
    & (adata.obs["n_genes_by_counts"] <= 5000)
    & (adata.obs["pct_counts_mt"] < 20)
].copy()
```

Thresholds are dataset-dependent and should be selected after inspecting the
distributions, not copied blindly from another study.

## 3. Gene-level quality control

Gene QC removes features supported by too few cells.

```python
sc.pp.filter_genes(adata, min_cells=3)
```

`min_genes` describes the number of detected genes required in a cell.
`min_cells` describes the number of cells required to retain a gene.

## 4. Numerical preprocessing

These steps optimize the numerical representation. They do not improve the
original sequencing quality.

### Normalization

```python
sc.pp.normalize_total(adata, target_sum=1e4)
```

Normalization adjusts cells to a common library-size target so that cells with
different total counts are more comparable.

### Log transformation

```python
sc.pp.log1p(adata)
```

The log transform compresses large values and reduces right-skew. It does not
force genes to have mean zero or equal variance.

### Centering, scaling, and standardization

For one gene, standardization is:

```text
z = (x - gene mean) / gene standard deviation
```

Centering subtracts the mean. Standardization both centers and divides by the
standard deviation. "Scaling" is a broader term, but `sc.pp.scale()` usually
refers to gene-wise standardization in Scanpy:

```python
sc.pp.scale(adata, max_value=10)
```

This helps prevent high-variance genes from dominating PCA. Scaled values are
useful for dimensionality reduction, but normalized log-expression or raw
counts should be retained for expression interpretation and suitable
statistical testing.

## 5. Visual quality assessment

```python
sc.pl.violin(
    adata,
    ["n_genes_by_counts", "total_counts", "pct_counts_mt"],
    multi_panel=True,
)

sc.pl.umap(adata, color=["sample", "condition", "leiden"])
sc.pl.umap(adata, color=["MS4A1", "CD3D", "LYZ"])
sc.pl.dotplot(adata, ["MS4A1", "CD3D", "LYZ"], groupby="leiden")
```

- UMAP shows where cells and expression patterns occur.
- Violin plots show distributions and outliers.
- Feature plots show expression across an embedding.
- Dot plots summarize expression prevalence and average abundance by group.

## 6. Dataset-level quality and harmonization

Batch assessment asks whether unwanted technical or environmental structure
dominates the biological question. Possible sources include laboratory,
sequencing chemistry, animal strain, facility, microbiome, incubation
environment, handling, donor, and study design.

### Similar biology with manageable technical batches

For the same species, cell type, and broadly compatible experimental design:

1. process samples consistently;
2. preserve `study`, `sample`, `condition`, `donor`, and batch metadata;
3. inspect separation before correction;
4. use a batch-aware representation such as Harmony or scVI when justified;
5. verify that correction mixes comparable cells without erasing condition or
   cell-state biology.

Integration is primarily useful for representation, clustering, annotation,
and visualization. Raw counts and biological replicates should be retained for
statistical inference.

### Shared PBS controls as anchors

When each laboratory contains PBS and LPS samples, a useful comparison is the
within-laboratory response:

```text
response_lab = LPS_lab - PBS_lab
```

The question becomes whether the direction and magnitude of the LPS response
are reproducible across laboratories. PBS groups do not need to be forced into
numerical identity.

An exploratory PBS-anchored standardized response can be written as:

```text
z_lab = (expression - mean(PBS_lab)) / sd(PBS_lab)
```

This expresses each observation relative to its local control baseline.
However, it requires independent PBS replicates and a stable variance
estimate. A very small PBS variance can create an artificially large z-score.
Log fold-change, standardized effect size, and pathway-level results should
therefore be considered together.

### Cross-species or substantially different biological systems

Human and mouse macrophages should not automatically be forced into a single
integrated cell manifold. Species differences are biology, not simply batch.
A more defensible comparison is:

1. QC and process each species separately;
2. map reliable one-to-one orthologs;
3. aggregate by biological replicate and cell type when possible;
4. calculate treatment-versus-control responses within each species;
5. compare response direction, effect size, gene ranks, modules, and pathways.

This asks whether a response is conserved without pretending that the
baselines are identical.

### No shared anchor and complete confounding

If one study contains only PBS and another contains only LPS, study and
treatment are confounded. Harmonization may produce a joint visualization, but
it cannot determine whether the difference is caused by treatment or study.

## 7. Replicate-aware statistical interpretation

Cells from one animal or sample are not independent biological replicates.
For differential expression across studies, pseudobulk profiles or another
replicate-aware model are generally preferable.

With PBS and LPS represented in multiple laboratories, a conceptual model is:

```text
expression ~ laboratory + treatment + laboratory:treatment
```

- `laboratory` captures baseline differences;
- `treatment` estimates a shared response;
- `laboratory:treatment` tests whether the response differs by laboratory.

## Practical principle

Do not apply correction merely because datasets separate. First ask whether
the separation is technical noise, biological context, or both. The aim is not
to make every dataset look alike. The aim is to make valid comparisons while
preserving the biology needed to answer the question.
