# Issue 11: B-factor sampling had no effect with the default transformer

**Run of 2026-12-24 (owner decision to merge; clean timing of the benchmark,
2.06 times slower than `main`): see [TIMING_20261224.md](TIMING_20261224.md).**

**Run of 2026-12-23 (the solvent floor on real data and on synthetic data
with bulk solvent): see [SOLVENT_FLOOR.md](SOLVENT_FLOOR.md).** What follows
is the report of the run of 2026-12-18.

Run of 2026-12-18, branch `factory/issue-11-20261218-112345`, continuing
pull request 12. Three builds, side by side on the same machine:

- **main**: `origin/main` at 4a3d67b.
- **PR 12**: the transformer fix alone (c5d1148). The B-factor factors
  compound from one `sample_b()` call to the next.
- **this branch**: the transformer fix, and `sample_b()` applies its factors
  to the B-factors of the input model.

**Status: not merged, not gated. One of the owner's two merge conditions is
not met** (output B on the synthetic cases is further from the truth than
on `main`); see "Merge conditions". A person has to decide.

## What was wrong, and what changed

1. (From PR 12.) `legacy_transformer.Transformer` (`--transformer qfit`, the
   default of `qfit_protein` and `qfit_ligand`) built its radial density
   tables once from the B-factors the structure had at that moment and never
   rebuilt them. The five B-factor copies `sample_b()` makes of every
   conformer had identical densities, the MIQP dropped four of five as
   redundant, and the output B was always the input B. `density()` now
   rebuilds the tables when `structure.b` has changed.
2. (New.) `sample_b()` multiplied the B-factors a conformer had been
   selected with, so the factors compounded over the sampling stages
   (0.9 x 0.9 x 0.5 ...). The factors (`B_SAMPLING_FACTORS`: 1.0, 1.3, 1.5,
   0.9, 0.5) now apply to the B-factors of the input model, so the output B
   of an atom is one of five values. Conformers with identical coordinates
   are copied once. This also changes the CCTBX transformer, where the
   factors have always compounded.

The BIC noise level is unchanged (0.15 e/A^3).

## Synthetic data with known truth

The 17 two-conformer cases of issue 22 (`qfit_protein`, truth two
conformers at occupancy 0.5 and one B), `synthetic_report.py`,
`synthetic_cases.csv`, `synthetic_summary.csv`. Cells are occupancies /
B-factors of the output conformers.

### Default transformer (qfit), input model at the true B

| case | true B | main | PR 12 (compounding) | this branch |
|---|---|---|---|---|
| ARG | 10 | 0.49 0.51 / 10 10 | 0.51 0.49 / 8.1 7.29 | 0.49 0.51 / 9 9 |
| ASP | 10 | 0.53 0.47 / 10 10 | 0.48 0.52 / 5.85 11.7 | 0.45 0.55 / 5 13 |
| CYS | 10 | 0.51 0.49 / 10 10 | 0.5 0.5 / 10 10 | 0.5 0.5 / 10 10 |
| GLN | 10 | 0.52 0.48 / 10 10 | 0.52 0.48 / 9 9 | 0.51 0.49 / 9 10 |
| GLU | 8 | 0.5 0.5 / 8 8 | 0.51 0.49 / 7.2 7.2 | 0.51 0.49 / 7.2 7.2 |
| HIS | 10 | 0.5 0.5 / 10 10 | 0.51 0.49 / 8.1 8.1 | 0.51 0.49 / 9 9 |
| ILE | 10 | 0.49 0.51 / 10 10 | 0.47 0.53 / 8.1 10 | 0.48 0.52 / 9 10 |
| LEU | 10 | 0.5 0.5 / 10 10 | 0.5 0.5 / 9 8.1 | 0.49 0.51 / 9 9 |
| LYS | 10 | 0.51 0.49 / 10 10 | 0.49 0.51 / 8.1 9 | 0.51 0.49 / 9 9 |
| MET | 10 | 0.5 0.5 / 10 10 | 0.5 0.5 / 9 9 | 0.51 0.49 / 9 9 |
| PHE | 10 | 0.49 0.51 / 10 10 | 0.49 0.51 / 8.1 8.1 | 0.49 0.51 / 9 9 |
| SER | 10 | 0.5 0.5 / 10 10 | 0.5 0.5 / 10 10 | 0.5 0.5 / 10 10 |
| THR | 10 | 0.48 0.52 / 10 10 | 0.47 0.53 / 9 10 | 0.47 0.53 / 9 10 |
| TRP | 10 | 0.51 0.49 / 10 10 | 0.51 0.49 / 6.5 5 | 0.51 0.49 / 5 5 |
| TYR | 10 | 0.51 0.49 / 10 10 | 0.5 0.5 / 9 10 | 0.5 0.5 / 9 10 |
| VAL | 10 | 0.51 0.49 / 10 10 | 0.49 0.51 / 9 10 | 0.49 0.51 / 9 10 |
| SERBOX | 8 | 0.49 0.51 / 8.67 8.67 | 0.5 0.5 / 3.9 3.9 | 0.5 0.5 / 4.33 4.33 |

| | main | PR 12 | this branch |
|---|---|---|---|
| cases with two conformers, of 17 | 17 | 17 | 17 |
| cases with the true rotamers | 17 | 17 | 17 |
| mean of abs(B - true B), A^2 | 0.04 | 1.50 | 1.29 |
| mean of B - true B, A^2 | +0.04 | -1.40 | -1.12 |
| median map CC of the output model | 0.9989 | 0.9981 | 0.9986 |

- Conformer count, rotamers and occupancies (0.45 to 0.55) hold in all
  three builds.
- **Compounding overshoots.** The truth is at factor 1.0. PR 12 ends at
  0.9 x 0.9 (8.1) in eight conformers, at 0.9^3 in ARG and at 0.9 x 0.5 in
  the serine monomer. Applying the factors to the input B is closer to the
  truth in 8 cases, further in 2 (ASP and TRP: both builds choose a sharp
  copy, 5.85 against 5 and 6.5 against 5), equal in 7.
- **Both are further from the truth than `main`**, which is right by
  construction here: the input model already has the true B and `main`
  cannot change it. So this comparison can only show harm, and it does:
  24 of 34 conformers of this branch get a B below the truth, mostly 0.9
  times, TRP and one ASP conformer 0.5 times; 9 are at the truth. (The serine monomer in the
  6 A cell is the low-resolution problem of the qfit transformer noted in
  issue 22. Why `main` reports 8.67 for an input of 8 there was not looked
  into.)

### Where the preference for a lower B comes from

`_convert` raises every conformer density to the bulk solvent level
(0.3 e/A^3), and this data has no solvent; issue 22 found the same offset
(best B 0.85 of the true B with CCTBX) and listed it as an open decision.
The same 17 cases with `--bulk-solvent-level 0` (builds `mainbulk0`,
`fixbulk0` in the CSVs):

| input at the true B | this branch | this branch, bulk solvent level 0 |
|---|---|---|
| conformers at the true B, of 34 | 9 | 27 |
| mean of abs(B - true B), A^2 | 1.29 | 0.48 |
| the same without the serine monomer | 1.14 | 0.28 |

Without the clamp 13 of the 16 tripeptides return the true B for both
conformers (not ARG and TRP: 13 and 9; ASP: 9 and 10). So the systematic
shift to 0.9 is the solvent clamp acting on solvent-free data, not the
sampling as such. Whether real maps, which do have solvent, show a
comparable bias cannot be told from this data.

### Input model with a wrong B

A test in which `main` is not right by construction: the same cases with
the B of the residue multiplied by 0.77 or 1.3 in the input model (true B
then is input x 1.3, which is on the grid, or input x 0.77, which is not:
the nearest values are 0.9 and 0.5).

| mean of abs(B - true B), A^2 | main | this branch | main, bulk 0 | this branch, bulk 0 |
|---|---|---|---|---|
| input 0.77 x true | 2.22 | 2.01 | 2.22 | 1.44 |
| input 1.3 x true | 2.98 | 2.54 | 2.98 | 2.18 |

All of these have two conformers in every case except LYS with bulk level 0
at input 0.77 (one conformer, in `main` and in this branch).

The sampling moves B towards the truth on average, but by little, and not
conformer by conformer. From an input of 13 it returns 11.7 and 11.7 in 5
cases, and in 10 a sharp and a broad conformer with unequal occupancies
(ILE 0.42 / 0.58 at B 6.5 / 13; truth 0.5 / 0.5 at 10 / 10): occupancy and
B trade against each other, and the grid step from 0.9 to 0.5 is large.
With bulk level 0 that pair appears in 5 of 17 and 11.7 / 11.7 in 11.

| case | true B | input 0.77 x true: main | this branch | input 1.3 x true: main | this branch |
|---|---|---|---|---|---|
| ARG | 10 | 0.49 0.51 / 7.7 7.7 | 0.5 0.5 / 7.7 6.93 | 0.48 0.52 / 13 13 | 0.53 0.47 / 11.7 6.5 |
| ASP | 10 | 0.53 0.47 / 7.7 7.7 | 0.51 0.49 / 6.93 10.01 | 0.53 0.47 / 13 13 | 0.47 0.53 / 6.5 13 |
| CYS | 10 | 0.5 0.5 / 7.7 7.7 | 0.51 0.49 / 10.01 10.01 | 0.5 0.5 / 13 13 | 0.51 0.49 / 11.7 11.7 |
| GLN | 10 | 0.52 0.48 / 7.7 7.7 | 0.48 0.52 / 6.93 10.01 | 0.5 0.5 / 13 13 | 0.49 0.51 / 11.7 11.7 |
| GLU | 8 | 0.5 0.5 / 6.16 6.16 | 0.5 0.5 / 6.16 6.16 | 0.5 0.5 / 10.4 10.4 | 0.45 0.55 / 5.2 9.36 |
| HIS | 10 | 0.51 0.49 / 7.7 7.7 | 0.5 0.5 / 6.93 7.7 | 0.53 0.47 / 13 13 | 0.53 0.47 / 11.7 6.5 |
| ILE | 10 | 0.49 0.51 / 7.7 7.7 | 0.46 0.54 / 6.93 10.01 | 0.49 0.51 / 13 13 | 0.42 0.58 / 6.5 13 |
| LEU | 10 | 0.49 0.51 / 7.7 7.7 | 0.49 0.51 / 7.7 7.7 | 0.5 0.5 / 13 13 | 0.45 0.55 / 6.5 11.7 |
| LYS | 10 | 0.49 0.51 / 7.7 7.7 | 0.49 0.51 / 7.7 7.7 | 0.51 0.49 / 13 13 | 0.43 0.57 / 6.5 13 |
| MET | 10 | 0.5 0.5 / 7.7 7.7 | 0.47 0.53 / 7.7 10.01 | 0.5 0.5 / 13 13 | 0.5 0.5 / 11.7 11.7 |
| PHE | 10 | 0.51 0.49 / 7.7 7.7 | 0.5 0.5 / 6.93 7.7 | 0.49 0.51 / 13 13 | 0.54 0.46 / 11.7 6.5 |
| SER | 10 | 0.5 0.5 / 7.7 7.7 | 0.53 0.47 / 10.01 7.7 | 0.5 0.5 / 13 13 | 0.5 0.5 / 11.7 11.7 |
| THR | 10 | 0.48 0.52 / 7.7 7.7 | 0.46 0.54 / 7.7 10.01 | 0.48 0.52 / 13 13 | 0.41 0.59 / 6.5 13 |
| TRP | 10 | 0.5 0.5 / 7.7 7.7 | 0.53 0.47 / 6.93 3.85 | 0.48 0.52 / 13 13 | 0.48 0.52 / 6.5 6.5 |
| TYR | 10 | 0.51 0.49 / 7.7 7.7 | 0.49 0.51 / 7.7 10.01 | 0.51 0.49 / 13 13 | 0.51 0.49 / 11.7 11.7 |
| VAL | 10 | 0.49 0.51 / 7.7 7.7 | 0.48 0.52 / 7.7 10.01 | 0.5 0.5 / 13 13 | 0.42 0.58 / 6.5 13 |
| SERBOX | 8 | 0.49 0.51 / 6.67 6.67 | 0.49 0.51 / 3.34 3.34 | 0.49 0.51 / 11.27 11.27 | 0.5 0.5 / 5.63 5.63 |

### CCTBX transformer

Its densities always depended on B, so only change 2 acts on it. Input at
the true B: two conformers in 17 of 17 with both builds; mean of
abs(B - true B) 1.25 A^2 on `main` (compounding), 0.91 on this branch;
median map CC 0.9977 and 0.9979. ARG is worse (8.1 and 7.29 become 10 and
5); ASP, GLU, HIS, LEU, LYS, PHE, TRP and TYR are better. PHE has one ring flipped
relative to the truth with both builds, as in issue 22.

## Noise level in the BIC

The check that chose 0.15 e/A^3 in issue 22 (the residue job of each
synthetic case at five levels), repeated with this branch and the qfit
transformer (`synthetic_noise_level.csv`):

| noise level | 0 | 0.1 | 0.15 | 0.2 | 0.3 |
|---|---|---|---|---|---|
| two conformers, of 17, this branch | 16 | 17 | 17 | 17 | 15 |

At 0 CYS has four conformers (chi1 58 and 64 for the true 62, -69 and -63
for the true -65, now also with four different B-factors); at 0.3 ASP and
TRP lose a true conformer. This is the pattern of issue 22 (there, for the
qfit transformer: 0: 15, 0.1 to 0.2: 17, 0.3: 15). 0.15 is still inside the
window, so **the default is not changed**. For the CCTBX transformer only
the default level was run with this branch (the full `qfit_protein` runs
above: two conformers in 17 of 17); its window was not rescanned.

## 1G8A benchmark

`scripts/benchmarks/bench_qfit_protein.py`, `main` and then this branch,
one process each, one after the other (`benchmark_times.csv`,
`benchmark_model.csv`, made with `benchmark_report.py`). The machine was in
interactive use at the time (load 5 to 7 on 10 cores), so the times are
good to perhaps 10%.

| stage | main (s) | this branch (s) | ratio |
|---|---|---|---|
| residues (11) | 327.0 | 1454.0 | 4.45 |
| overhead | 4.0 | 4.2 | 1.05 |
| segment | 7.8 | 8.6 | 1.10 |
| total | 338.8 | 1466.8 | 4.33 |

The residue stage is 4.4 times slower here, more than the 2.7 times of
pull request 12 (which measured ten other residues): 2.5 to 3.5 times for
PHE, TRP and TYR, 1.6 to 13 times for the others (MET63 42 s to 69 s,
LYS67 29 s to 374 s, ILE62 3.7 s to 45 s).

**Segment stage.** 7.8 s to 8.6 s. `QFitSegment.find_paths` calls
`sample_b()` and overwrites the result, so B is not sampled there; the
stage differs only through its input (2366 to 2390 atoms, average
conformers 1.079 to 1.093).

**Output model after the segment stage.** Only the 11 residues of the
residue stage differ from `main`; every other residue is identical.

| residue | conformers (main to branch) | occupancies, main | occupancies, branch | B / input B, branch | largest shift (A) |
|---|---|---|---|---|---|
| ILE62 | 4 to 4 | 0.31 0.29 0.20 0.20 | 0.33 0.27 0.20 0.20 | 0.90 0.90 0.90 0.90 | 0.00 |
| MET63 | 4 to 4 | 0.31 0.29 0.20 0.20 | 0.33 0.27 0.20 0.20 | 0.90 0.90 1.30 1.30 | 0.00 |
| ASN64 | 4 to 4 | 0.31 0.29 0.20 0.20 | 0.33 0.27 0.20 0.20 | 0.50 1.30 0.90 0.90 | 0.23 |
| GLY65 | 4 to 4 | 0.31 0.29 0.20 0.20 | 0.33 0.27 0.20 0.20 | 0.90 1.30 0.90 0.90 | 0.00 |
| LEU66 | 4 to 4 | 0.31 0.29 0.20 0.20 | 0.33 0.27 0.20 0.20 | 0.50 0.50 1.50 1.50 | 0.04 |
| LYS67 | 4 to 4 | 0.31 0.29 0.20 0.20 | 0.33 0.27 0.20 0.20 | 1.30 0.90 0.90 0.90 | 0.59 |
| ASN68 | 1 to 4 | 1.00 | 0.33 0.27 0.20 0.20 | 1.00 1.00 1.00 1.00 | 1.23 |
| PHE69 | 1 to 1 | 1.00 | 1.00 | 1.30 | 0.00 |
| TRP97 | 1 to 1 | 1.00 | 1.00 | 1.30 | 0.00 |
| ARG109 | 1 to 1 | 1.00 | 1.00 | 1.30 | 0.00 |
| TYR167 | 1 to 1 | 1.00 | 1.00 | 1.50 | 0.00 |

On `main` B / input B is 1.00 everywhere. Residues 62 to 67 are one
segment with four alternate locations on `main`; ASN68 now has a second
conformer and joins it. Conformers out of the residue stage: 18 on `main`,
20 on this branch (ASN64 2 to 3, ASN68 1 to 2). The four single-conformer
residues keep their coordinates and get a larger B, as in pull request 12,
but TYR167 now ends at 1.5 where compounding gave 1.69. Whether these
models are better cannot be told without refinement, which was not run.

**Ten other residues, residue stage** (`residue_comparison.csv`, `.md`;
`run_residues.py`, `compare_residues.py` of pull request 12, rerun with
this branch): conformer count unchanged in all ten, coordinates unchanged
in nine (LYS67 picks another second conformer, 0.59 A), B / input B from
0.90 to 1.50, occupancies changed by up to 0.15 (GLU113 0.62 / 0.35 to 0.50 / 0.50); 250 s to 951 s (other
jobs were running during the second run).

## Run time: nothing straightforward found

A profile of LYS67 and ILE62 with the fix: 241 of 254 s inside the SCIP
solver, in the MIQPs that follow `sample_b()` (five times the candidates,
all of them now distinct). Densities and table rebuilds are below 1 s. Of
the five thresholds per MIQP, 0.33, 0.25 and 0.2 take 95% of the solver
time. Tried and dropped: adding the implied bound sum(z) <= floor(1 /
threshold) to the MIQP. It was not faster (24 problems: faster in 15,
slower in 9) and SCIP returned different weights in several (objective
within 4e-3), so it does not leave the result unchanged. The five
threshold solves are independent, but cvxpy's SCIP interface holds the GIL,
so threads as in OPT-005 do not apply. Reducing the cost needs fewer
candidates (for example sampling B once at the end, or only for the
conformers of the last stage), which changes the result and is a decision.

## Tests

`pytest tests -m "not perf" -n 4` on this branch, run by hand: **300
passed, 103 skipped, 0 failed** (`main`: 287 passed; 13 new). No existing
test failed, so none encoded the old behaviour, and none was changed.

New: `tests/unit/test_qfit_sample_b.py` (the factors apply to the input B
and do not compound; the selected B is among the copies; identical
coordinates are copied once; no sampling for cryo-EM; with both
transformers the five copies of a residue are different densities, which
fails on `main` for the qfit transformer) and, from pull request 12, the
transformer tests in `tests/unit/test_xtal_transformer.py`.

## Merge conditions set by the owner

| condition | result |
|---|---|
| every test passes | yes (by hand; the gate was not requested) |
| synthetic cases: two conformers in every case | yes, 17 of 17 |
| synthetic cases: output B at least as close to the truth on average | **no**: 1.29 A^2 against 0.04 on `main` (PR 12: 1.50) |

## Decisions needed

1. Accept B-factor sampling on the default path although, on solvent-free
   synthetic data that starts at the true B, it moves B away from the truth
   by 1.3 A^2 on average (0.5 with the solvent clamp off)? The comparison
   with `main` cannot be won on that data as it is set up; with a wrong
   input B the branch is better than `main` by 0.2 to 0.8 A^2.
2. The solvent clamp of the conformer densities in `_convert` (open since
   issue 22) is what biases B downwards on this data.
3. The cost: the residue stage of the benchmark is 4.4 times slower.
4. The B grid: the step from 0.9 to 0.5 produces sharp and broad pairs with
   unequal occupancies. A finer grid, or one B factor per residue instead
   of per conformer, would be a design change.

## Reproduce

Build `main` and the branch into two directories (`pip install --no-deps
--target`), then per build and case:

    synthetic_report.py run <case> qfit <input B factor> <work dir> <build>-run-<case>-qfit-<factor>.json
    synthetic_report.py noise <case> qfit <level> <work dir> <build>-noise-<case>-qfit-<level>.json
    synthetic_report.py report <json dir> <out dir>

and the benchmark as described in `benchmark_report.py`.
`repro_density_vs_b.py` and `density_vs_b_*.json` are the reproduction of
pull request 12 (identical densities for five B-factors on `main`).
