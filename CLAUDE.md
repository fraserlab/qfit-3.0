# qFit

Multiconformer modelling for X-ray and cryo-EM data. Package source is in
`src/qfit/` with one C extension (`src/_extensions.c`, built as
`qfit._extensions`).

## Environment

- Conda env `qfit` (`environment.yml`). Two pins there must stay, because a
  solve without them gets it wrong: `cvxpy<1.7` (cvxpy 1.8+ needs NumPy 2,
  qFit needs NumPy 1.x, and the conda-forge builds do not declare that) and
  `pyscipopt>=5.1.1` (the SCIP solver is unusable without it). The same ranges
  are repeated in `setup.py`, `pyproject.toml` and `requirements.txt`;
  `tests/unit/test_dependency_pins.py` checks all four.
- Install for development: `pip install -e .` inside the env. To test a second
  checkout without disturbing the first: `pip install --no-deps --target <dir> .`
  and run with `PYTHONPATH=<dir>`.

## Tests

- `pytest tests -m "not perf" -n 4` is the full suite (about 4 minutes on an idle machine).
  Markers: `slow`, `fast`, `cryoem`, `perf`. Unit tests are in `tests/unit/`.
- `pytest -m perf tests/test_performance.py -s` runs the timing tests.
- `python scripts/benchmarks/bench_qfit_protein.py --out results.json` is the
  end-to-end benchmark (1G8A; stages `residues`, `overhead`, `segment`).

## Conventions

- This repository is a fork of `ExcitedStates/qfit-3.0`. Work here lands on
  this fork's `main`; do not open pull requests against upstream or push there
  unless asked.
- `black` formatting; Google-style docstrings.

## Software factory

`factory/` holds scheduled agents that fix labelled issues and try
optimizations unattended; see `factory/README.md`. The scripts in
`factory/bin/` and the prompts in `factory/prompts/` define what those agents
may merge, so change them only on request from a person, never as part of a
factory job.
