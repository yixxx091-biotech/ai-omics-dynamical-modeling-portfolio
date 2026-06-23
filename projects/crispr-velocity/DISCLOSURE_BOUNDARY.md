# CRISPR code disclosure boundary

## Public

- public-data acquisition
- deterministic barcode subset creation
- BAM filtering and velocyto execution
- scVelo preprocessing and velocity estimation
- CRISPR guide/target assignment
- target-level visualization
- perturbation-specific dynamics with documented fallbacks

## Restricted

- CellRank 2 transition-kernel construction used for the final export
- cell-to-state transition aggregation
- forward-path selection and QC gates
- generation of LazyNet-ready training fragments

The public result tables demonstrate the output contract. Their presence does
not imply that the restricted exporter implementation is released.
