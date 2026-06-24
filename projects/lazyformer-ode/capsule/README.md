# LazyFormer-ODE method capsule

This directory is a compact, reviewed implementation of the methodological
ideas used in the larger LazyFormer-ODE research workspace.

It demonstrates:

- gene-wise query/key focusing;
- signed logarithmic score compression;
- optional time embeddings;
- iterative Euler-style state updates;
- feature masks;
- point, delta, derivative, and semigroup-consistency losses;
- deterministic training on a synthetic coupled dynamical system.

It is **not** checkpoint-compatible with the private research implementation
and is not a production or clinical package.

## Install

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

Windows PowerShell:

```powershell
.\.venv\Scripts\Activate.ps1
```

## Run the demonstration

```bash
python demo.py --epochs 200 --output-dir demo_output
```

The command writes:

- `metrics.json`
- `trajectory.csv`
- `trajectory.png`
- `config.json`

The synthetic system is used so the code can be run without redistributing
biological data. Results from this demo are software evidence, not biological
validation.

## Run tests

```bash
python -m unittest discover -s tests -v
```

See [`../SCIENTIFIC_REASONING.md`](../SCIENTIFIC_REASONING.md) for the
biological motivation and interpretation boundaries.
