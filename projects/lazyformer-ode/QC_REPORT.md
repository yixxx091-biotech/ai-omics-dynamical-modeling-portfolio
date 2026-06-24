# Public release QC report

## Release scope

This review covers the LazyFormer-ODE method capsule and its documentation.
It does not certify the private research workspace, historical experiments, or
unreleased checkpoints.

## Included

- compact model and configuration code;
- trajectory-consistency losses;
- deterministic synthetic-data generator;
- CPU training/evaluation demonstration;
- unit tests;
- scientific reasoning and limitation statements;
- existing held-out metrics and selected plots.

## Deliberately excluded

- raw biological data and large intermediate objects;
- checkpoints and optimizer states;
- private filesystem paths and command history;
- unpublished collaborator material;
- full historical trainer and application-specific experiment policy;
- final CRISPR-to-training-fragment implementation;
- claims of a newly executed model ablation.

## Automated checks

Run from `projects/lazyformer-ode/capsule`:

```bash
python -m unittest discover -s tests -v
python demo.py --epochs 3 --output-dir qc_smoke
```

The short smoke run checks execution only. It is not a performance benchmark.

Verified on June 24, 2026:

- 6 capsule unit tests passed;
- the three-epoch CPU smoke run completed and wrote JSON, CSV, and PNG
  outputs;
- the smoke metrics were inspected only for finite values and successful
  serialization, not presented as scientific performance.

## Manual checks

- Source files contain no credentials or personal filesystem paths.
- The demo uses generated synthetic data and does not redistribute biological
  datasets.
- Random seeds are explicit.
- Feature masks remain enforced after every update.
- Documentation distinguishes approximation, hypothesis generation, and
  validation.
- Existing run metrics are reported together rather than cherry-picked.

## Interpretation boundary

Passing software checks establishes that the capsule executes as documented.
It does not establish biological validity, causal identification, clinical
utility, or superiority over other models.
