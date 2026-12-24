# Issue 42: bulk-solvent floor 0 against 0.3 in `_convert`

Run of 2026-12-24, branch `factory/issue-42-20261224-120531` on `main` at
0a4689d (the B-factor sampling fix of issue 11 is 7f58ec2, so the
precondition holds). "Floor": `_convert` raises the density of every candidate
conformer to `--bulk-solvent-level` before the QP and MIQP. Every comparison
below is the same build run with `--bulk-solvent-level 0.3` and `0`; default
transformer (`qfit`) unless CCTBX is named.

## Answer

**Recommendation: keep 0.3 as the default; do not change it to 0. The level
that fits depends on the kind of map, and the next step is a level measured
from each map, not another fixed number.**

What decides it is the one comparison against measured amplitudes, and it
goes in opposite directions on the two data sets that have them:

| | map | floor 0.3: R-work / R-free | floor 0: R-work / R-free | residues with alternative conformers, 0.3 / 0 |
|---|---|---|---|---|
| 1G8A (1.23 A) | composite omit map | **0.2095 / 0.2408** | 0.2217 / 0.2504 | 144 / 123 of 227 |
| 5ORL (1.69 A) | REFMAC 2mFo-DFc | 0.2580 / 0.2975 | **0.2549 / 0.2889** | 7 / 20 of 264 |

These are output models as qFit wrote them, **not refined**: no refinement
program is installed here (see "Refinement"), so this is the R-factor of an
unfinished model and the comparison the issue asks for stays open. Within a
data set the two models are on the same footing.

The two maps differ in something that can be measured before any sampling:
in the shell between one and two mask radii around a residue of the input
model, the three composite omit maps hold 0.19 to 0.23 e/A^3 more than the
model (neighbours subtracted), the two REFMAC maps 0.00 to 0.04. On 1G8A the
floor absorbs part of that background and floor 0 loses conformers; on 5ORL
there is no background, and the floor suppresses conformers. The same split
shows in the fit of the selected conformers: the level with the lowest
residual is 0.45 for 1G8A and 0 for 5ORL and 4E3Y.

So:

- **0.3 suits the maps the qFit pipeline recommends** (composite omit maps),
  and 0 would make 1G8A worse by one point of R-free and 21 residues with
  alternative conformers. That outweighs what speaks for 0: the B-factors on
  noise-free synthetic data, and run time.
- **For a 2mFo-DFc map from REFMAC, `--bulk-solvent-level 0` is the better
  setting** on the one data set tested (5ORL: R-free 0.9 points lower, 20
  residues with alternative conformers instead of 7).
- A level taken from the map would give about 0.2 for the first kind and
  about 0 for the second. It is described under "A level from the map". Tried
  once, 1G8A at its measured 0.23 gives R-free 0.2415, as good as 0.3; it is
  not implemented.

What the owner accepts by keeping 0.3:

- B-factors about 2% lower than at floor 0 on real data (not clearly
  different from zero) and 0.88 of the truth on noise-free synthetic data
  (0.98 at floor 0).
- Run time: the residue stage of the benchmark takes 1.65 times as long at
  0.3 (302 s against 183 s).
- Worse results on REFMAC-style maps unless the user passes
  `--bulk-solvent-level 0`.

What changing to 0 would have required, had the results gone the other way,
is listed under "Tests at floor 0".

**The candidate change in this pull request is not the floor.** It is a fix
for the fault that made LYS "return one conformer" at floor 0
(`is_same_rotamer`, see "Why PHE, TYR and LYS looked worse"). It leaves the
output model of the 1G8A benchmark byte-identical at both floors and all
tests pass with it. The default floor is untouched.

## 1. Tests at floor 0

`pytest tests -m "not perf" -n 4`, `main` build:

| default floor | passed | skipped | failed |
|---|---|---|---|
| 0.3 | 325 | 103 | 0 |
| 0 (both defaults changed: `QFitOptions.bulk_solvent_level` and `--bulk-solvent-level` in `common_options.py`) | 322 (321 with the fix build) | 103 | 3 (4) |

The default is set in two places; changing only `QFitOptions` leaves every
command-line run at 0.3 (a first run made that way passed all 325 tests and
measured nothing).

| test | why it fails at floor 0 |
|---|---|
| `tests/unit/test_qfit_subtract.py::test_subtract_neighbours_qfit`, `..._cctbx` | **An encoded number.** `assert level == 0.3` on the default, and the level is then used as a threshold (`(subtracted < level).mean() > 0.8`). Nothing about the subtraction changes. |
| `tests/test_qfit_protein_synth.py::test_qfit_protein_3mer_arg_rebuild` | **A slightly worse result, on the limit of the test.** Both true conformers are found with occupancies 0.50 / 0.50 (0.49 / 0.51 at 0.3). One of them is selected at chi2 170 and chi4 75 for a true 177 and 83 (176 and 81 at 0.3), which is exactly 10 degrees from the library rotamer (180, 85), and the test helper requires less than 10. Its B is 5.2 for a true 4.0 (4.0 at 0.3). `arg_rebuild_test.json`. |
| `tests/test_qfit_protein_synth.py::test_qfit_protein_keeps_residues_that_fail_sampling` | **Depends on the run.** Failed in 5 of 6 runs at floor 0 (it passed in the run of the whole suite with `main`'s code, and failed in the one with the fix build and in four runs of the test alone, two with each build); passed in 4 of 4 at 0.3. The test expects ALA4 to fail in backbone sampling with an IndexError; at floor 0 it is usually sampled without an error, so the message the test looks for is not in the log. The output model is complete either way. Why the path differs between runs was not examined. |

## 2. The noise level in the BIC

The check that chose 0.15 e/A^3 (issue 22): the residue job of each of the 17
synthetic cases at several `--bic-noise-level`, now at both floors and with
both transformers. Cases with exactly two conformers, of 17
(`noise_level_summary.csv`, `noise_level_cases.csv`):

| noise level | 0 | 0.05 | 0.1 | 0.15 | 0.2 | 0.25 | 0.3 | 0.4 |
|---|---|---|---|---|---|---|---|---|
| qfit, floor 0.3 | 16 | 17 | 17 | **17** | 17 | 16 | 15 | 12 |
| qfit, floor 0 | 13 | 16 | 17 | **17** | 17 | 17 | 16 | 16 |
| cctbx, floor 0.3 | 15 | 15 | 16 | **17** | 17 | 16 | 16 | 14 |
| cctbx, floor 0 | 8 | 14 | 17 | **17** | 17 | 17 | 17 | 16 |

- 0.15 is inside the window at both floors and with both transformers, so
  the noise level does not have to move with the floor.
- At floor 0 the window is wider (0.1 to 0.25 or 0.3) than at 0.3 (0.05 or
  0.15 to 0.2); with CCTBX at 0.3 it is only 0.15 to 0.2.
- Without a noise level, floor 0 over-splits much more (13 and 8 of 17
  against 16 and 15). The floor had been doing part of the work the noise
  level does now.
- One job at 0.3 (ARG, qfit, noise level 0.4) ended with "No conformers could
  be generated"; that is the fault described in part 3, at the default floor.

## 3. Synthetic data with known truth

`qfit_protein` on the 17 two-conformer cases (truth: occupancies 0.5 / 0.5,
one B), input model at 1, 0.77 and 1.3 times the true B, maps without and
with a flat bulk solvent (k_sol 0.35, B_sol 46, as in issue 11)
(`synthetic_summary.csv`, `synthetic_cases.csv`). "Both true conformers":
every chi angle within 15 degrees of the truth, a ring or carboxylate turned
by 180 degrees counted as the same. B relative to the truth: below 0.95 /
within / above 1.05.

| transformer, map | input B / true B | floor | two conformers | both true conformers | largest occupancy error, mean | mean of abs(B - true B), A^2 | conformers below / at / above the true B |
|---|---|---|---|---|---|---|---|
| qfit, no solvent | 1.0 | 0.3 | 17 | 17 | 0.012 | 1.29 | 24 / 9 / 1 |
| | | 0 | 17 | 17 | 0.006 | 0.48 | 5 / 27 / 2 |
| | 0.77 | 0.3 | 17 | 17 | 0.016 | 2.01 | 24 / 10 / 0 |
| | | 0 | 16 | 16 | 0.049 | 1.49 | 14 / 12 / 7 |
| | 1.3 | 0.3 | 17 | 17 | 0.035 | 2.54 | 14 / 0 / 20 |
| | | 0 | 17 | 17 | 0.022 | 2.18 | 7 / 0 / 27 |
| qfit, solvent | 1.0 | 0.3 | 17 | 17 | 0.012 | 1.56 | 25 / 8 / 1 |
| | | 0 | 17 | 17 | 0.007 | 0.54 | 7 / 25 / 2 |
| | 0.77 | 0.3 | 17 | 17 | 0.019 | 2.30 | 24 / 9 / 1 |
| | | 0 | 16 | 16 | 0.046 | 1.60 | 17 / 11 / 5 |
| | 1.3 | 0.3 | 17 | 17 | 0.044 | 2.60 | 16 / 0 / 18 |
| | | 0 | 17 | 17 | 0.024 | 2.27 | 8 / 0 / 26 |
| cctbx, no solvent | 1.0 | 0.3 | 17 | 17 | 0.013 | 0.91 | 23 / 11 / 0 |
| | | 0 | 17 | 17 | 0.010 | 0.49 | 6 / 25 / 3 |
| | 0.77 | 0.3 | 17 | 17 | 0.016 | 1.85 | 24 / 10 / 0 |
| | | 0 | 16 | 16 | 0.047 | 1.10 | 14 / 15 / 4 |
| | 1.3 | 0.3 | 17 | 17 | 0.042 | 2.63 | 14 / 0 / 20 |
| | | 0 | 17 | 17 | 0.019 | 2.16 | 5 / 0 / 29 |

- The numbers of issue 11 are reproduced (1.29 and 0.48 A^2 without solvent,
  1.56 and 0.54 with). At the true input B the mean B is 0.88 of the truth
  with the floor and 0.98 without; the floor pulls 24 of 34 conformers below
  the truth, floor 0 leaves 27 of 34 on it.
- Conformer count, rotamers and occupancies are the same at both floors,
  except for the one case with one conformer at floor 0 (LYS from 0.77 times
  the true B, all three settings), which is the fault below.
- From 1.3 times the true B neither floor gets back to the truth: the grid of
  `sample_b()` has no factor between 0.5 and 0.9, and 10 A^2 from 13 needs
  0.77.
- CCTBX densities can be negative, so "floor 0" still cuts them off at zero.
  With no cut at all (`--bulk-solvent-level -10`) the result is the same
  within the noise: 0.42 A^2 at the true input B (0.49 at 0), 1.22 from 0.77
  (1.10), 2.16 from 1.3 (2.16).

### Why PHE, TYR and LYS looked worse at floor 0

Traced stage by stage (`trace_stages.py`, `stage_trace.csv`: what every QP
and MIQP of the residue job keeps).

**PHE and TYR: nothing is lost.** Both true ring orientations are selected
at both floors. At floor 0 one ring is written turned by 180 degrees (chi2
-94 for a true 90), which is the same ring with CD1/CD2 and CE1/CE2
exchanged. The comparison used by the tests and by the earlier reports
(`_get_rotamer` in `qfit/utils/mock_utils.py`) compares chi2 as a number and
calls that a different rotamer. It happens at 0.3 too (PHE and TYR from 1.3
times the true B; PHE with CCTBX at the true B): in 6 of 153 runs at 0.3 and
10 of 153 at floor 0, always PHE or TYR, always with both true conformers
present. In the residue job the fit at floor 0 is the better one: for PHE
occupancies 0.48 / 0.51 at the true B (0.43 / 0.45 at 0.9 times the true B
with the floor), for TYR 0.49 / 0.49 (0.42 / 0.41). No fix is needed in
qFit; the helper would have to know about the symmetry, and
`test_qfit_protein_3mer_phe_p21` and `..._tyr_p21` are skipped anyway.

**LYS: a fault in the sampling, not the floor.** The window around a library
rotamer is `arange(-rotamer_neighborhood, rotamer_neighborhood +
dihedral_stepsize, dihedral_stepsize)`. With the 10 and 6 degrees of the
synthetic tests that is -10, -4, 2, 8, **14**. `is_same_rotamer` accepted
only 10, so a conformer selected at +14 matched no rotamer in the next chi
stage, got no candidates there and disappeared without a message. For LYS at
floor 0 from 0.77 times the true B, chi2 of the second conformer is selected
at -54 (-68 + 14): it is gone after chi3; then chi3 of the first is selected
at -166 (180 + 14), nothing is left for chi4, and the job ends with "No
conformers could be generated", after which `qfit_protein` writes the input
conformer. The floor only decides which grid point wins; the same fault ends
the ARG job at noise level 0.4 and floor 0.3 (part 2).

With the default settings (24 and 6 degrees) the window ends exactly at the
neighbourhood, and a conformer at +/-24 was kept or dropped by the rounding
of the measured angle.

**The fix (in this pull request):** `is_same_rotamer` uses the largest offset
of the sampling window as its tolerance, with a 0.001 degree margin. Result
(`synthetic_summary.csv`, build "window fix"; `stage_trace.csv`):

| qfit, no solvent, floor 0 | two conformers | both true conformers | mean of abs(B - true B) |
|---|---|---|---|
| input B 0.77, main | 16 | 16 | 1.49 |
| input B 0.77, with the fix | 17 | 17 | 1.35 |
| input B 0.77, CCTBX, with the fix | 17 (16) | 17 (16) | 1.10 (1.10) |

Of the 204 runs with the fix (both transformers, both floors, three input
B, no solvent) 198 are identical to `main`. The six that differ: the two LYS
runs above; PHE from 0.77 times the true B in three runs (chi2 of one ring 92
or 94 instead of 88 or 100 for a true 90; with CCTBX at floor 0 also B 10 and
10 instead of 11.6 and 7.7); and MET at floor 0 from 1.3 times the true B,
which is worse: both true conformers, but each now as a sharp and a broad
copy (B 6.5 and 16.9 for a true 10; four conformers). That is the missing
factor in the B grid again, reached through a conformer at +14 degrees that
used to be dropped. On real data with default settings the fix changes nothing that was
measured: the benchmark model is byte-identical at both floors
(`benchmark_times.csv`).

## 4. Real data

### Residue stage, 66 residues of five data sets

The residues of the issue 11 run (`solvent_floor_exposure.csv` there; ILE16
of 1G8A again fails in sampling at floor 0.3, where the input conformer is
now written, and is left out as it was there), one process per residue (`real_residues.csv`, `real_residues_summary.csv`):

| | residues | conformers, 0.3 / 0 | same count | more at 0.3 / at 0 | B / input B, 0.3 / 0 | difference (95% interval) | occupancy sum, 0.3 / 0 |
|---|---|---|---|---|---|---|---|
| all | 66 | 100 / 99 | 53 | 7 / 6 | 1.026 / 1.048 | -0.021 (-0.045 to +0.002) | 0.973 / 0.978 |
| buried | 33 | 52 / 48 | 25 | 6 / 2 | 1.025 / 1.050 | -0.025 (-0.053 to +0.003) | 0.982 / 0.983 |
| exposed | 33 | 48 / 51 | 28 | 1 / 4 | 1.028 / 1.046 | -0.018 (-0.056 to +0.019) | 0.963 / 0.974 |
| 1G8A | 34 | 60 / 56 | 26 | 6 / 2 | 1.024 / 1.062 | -0.038 (-0.078 to +0.002) | 0.999 / 1.000 |
| 4MS6 | 8 | 8 / 8 | 8 | 0 / 0 | 1.075 / 1.088 | -0.012 | 0.979 / 0.988 |
| 3NM0 | 8 | 9 / 9 | 6 | 1 / 1 | 0.977 / 0.951 | +0.026 | 0.992 / 0.986 |
| 5ORL | 8 | 8 / 9 | 7 | 0 / 1 | 1.125 / 1.098 | +0.027 | 0.972 / 0.972 |
| 4E3Y | 8 | 15 / 17 | 6 | 0 / 2 | 0.937 / 0.993 | -0.056 | 0.834 / 0.875 |

This is the issue 11 result again, with `main` as it is now: B about 2%
lower with the floor (Wilcoxon p = 0.04, interval touching zero), conformer
count changed in 13 of 66 residues. New in the split by data set: 1G8A loses
conformers at floor 0 (6 residues lose one, 2 gain one), the two REFMAC maps
gain (3 gain, none lose). Eight residues per data set did not show that; the
whole proteins below do.

### 1G8A benchmark (`scripts/benchmarks/bench_qfit_protein.py`)

Two runs per floor, alternating, one process, nothing else running
(`benchmark_times.csv`); the two runs of a floor give byte-identical models.

| seconds | floor 0.3 | floor 0 | 0 / 0.3 |
|---|---|---|---|
| residues (11) | 303.6, 301.2 | 186.7, 178.4 | 0.60 |
| overhead | 3.2, 3.2 | 3.4, 3.2 | |
| segment | 7.1, 7.8 | 5.6, 5.6 | 0.75 |
| total | 313.9, 312.2 | 195.7, 187.2 | 0.61 |

Output model (`benchmark_model_residues.csv`): all 11 sampled residues
differ in occupancies or B; one has another conformer count (ARG109: one
conformer at 0.3, two at 0); B / input B is the same on average (1.005 and
1.004 over the model). The segment stage gives the residues 62 to 68 four
labels at both floors, with other occupancies (0.33 0.27 0.2 0.2 against
0.22 0.2 0.38 0.2).

### Whole proteins

`qfit_protein`, 1G8A with 8 processes (one run after the other) and 5ORL
with 4 (both floors at once, so its times are not comparable)
(`full_model_summary.csv`, `full_model_residues.csv`, `full_model_5orl_*`):

| | 1G8A, floor 0.3 | 1G8A, floor 0 | 5ORL, floor 0.3 | 5ORL, floor 0 |
|---|---|---|---|---|
| residues with alternative conformers after the residue stage | 144 of 227 | 123 | 7 of 264 | 20 |
| conformers after the residue stage | 378 | 357 | 271 | 284 |
| conformer labels in the final model (after the segment stage) | 584 | 443 | 271 | 284 |
| residues with more conformers than at the other floor | 87 | 20 | 2 | 15 |
| B / input B, mean over residues | 1.062 | 1.097 | 1.066 | 1.053 |
| run time, s | 1057 | 834 | | |

Between the two models of 1G8A, 22 of 227 residues are identical and 19
have a conformer more than 1 A (rms) from every conformer of the other
model; for 5ORL 63 of 264 and 20.

## 5. Refinement

**No refinement program is installed**, in the `qfit` environment or
elsewhere on this machine: no `phenix.refine`, REFMAC, BUSTER, SHELXL or
servalcat (the conda cctbx has the mmtbx library and `phenix.fmodel`, not
`phenix.refine`). Nothing was installed. The comparison of refined models is
open.

What mmtbx can do without one (`rfactors.py`): structure factors of a model
with a flat bulk solvent and anisotropic scaling fitted to the data
(`mmtbx.f_model`, `update_all_scales`), R-work and R-free against the
observed amplitudes with the test set of the file. Amplitudes with a test
set exist for 1G8A (`example/qfit_protein_example/1G8A.mtz`), 5ORL and 4E3Y
(not run: 1016 residues at 0.95 A).

| model, as written | atoms | R-work | R-free |
|---|---|---|---|
| 1G8A input model (header: 0.1520 / 0.1846) | 4093 | 0.1518 | 0.1842 |
| 1G8A input model without hydrogens | 2232 | 0.1636 | 0.1971 |
| 1G8A qFit output, floor 0.3 | 4888 | 0.2095 | 0.2408 |
| 1G8A qFit output, floor 0 | 3810 | 0.2217 | 0.2504 |
| 5ORL input model (header: 0.205 / 0.238) | 2388 | 0.2085 | 0.2411 |
| 5ORL qFit output, floor 0.3 | 2457 | 0.2580 | 0.2975 |
| 5ORL qFit output, floor 0 | 2576 | 0.2549 | 0.2889 |

- The qFit models are 4 to 6 points of R-free above their input: B-factors
  from a grid of five factors, occupancies that do not add up to one, no
  hydrogens, nothing minimized. A refinement would close most of that, and it
  could also change which floor is ahead.
- Within a data set the two floors are treated alike. 1G8A: the floor is
  better by 1.2 points of R-work and 1.0 of R-free. 5ORL: floor 0 is better
  by 0.3 and 0.9. In both, the better model is the one with more alternative
  conformers, and R-free moves with R-work, so the extra conformers are not
  fitted noise as far as an unrefined model can show.

## 6. A level from the map

Three measurements say the level belongs to the map.

**The level that fits the selected conformers** (`floor_report.py levels`,
`level_scan_summary.csv`, `level_scan_rms.csv`, `level_scan.png`): for the 61
conformer sets with two or more conformers that the residue runs returned
(both floors), coordinates and B fixed, the conformer densities raised to
each level from 0 to 0.6, occupancies by QP.

![rms residual against the level](level_scan.png)

| | conformer sets | level with the lowest residual | rms there | rms at 0 | rms at 0.3 |
|---|---|---|---|---|---|
| 1G8A | 45 | 0.45 | 0.2841 | 0.2905 | 0.2856 |
| 1G8A, buried | 24 | 0.55 | 0.2890 | 0.2996 | 0.2935 |
| 1G8A, exposed | 21 | 0.35 | 0.2767 | 0.2803 | 0.2769 |
| 3NM0 | 2 | 0.35 | 0.0961 | 0.1106 | 0.0972 |
| 5ORL | 1 | 0 | 0.1757 | 0.1757 | 0.2057 |
| 4E3Y | 13 | 0 | 0.2796 | 0.2796 | 0.2904 |

For 1G8A the minimum is shallow (2% between 0 and 0.45) and higher for buried
residues than for exposed ones, so it is not solvent. For 4E3Y and 5ORL any
level above 0 makes the fit worse (4% and 17% at 0.3).

**The background of the map around the input model**
(`floor_report.py background`, `map_background.csv`). Nothing is sampled: for
the input conformer of each residue, the map as the residue job sees it
(scaled, neighbours subtracted) minus the density of the residue itself, in
the shell between one and two mask radii from its atoms, which is where
another conformer would be and where the floor adds density.

| | map | residues | map minus model in the shell, e/A^3: mean (quartiles) | buried / exposed | on the residue itself |
|---|---|---|---|---|---|
| 1G8A | composite omit map | 227 | 0.226 (0.197 to 0.269) | 0.254 / 0.199 | 0.022 |
| 4MS6 | composite omit map | 203 (every third) | 0.191 (0.176 to 0.209) | 0.200 / 0.184 | -0.014 |
| 3NM0 | composite omit map | 274 (every third) | 0.191 (0.173 to 0.213) | 0.199 / 0.185 | -0.011 |
| 5ORL | REFMAC 2mFo-DFc | 264 | 0.041 (0.010 to 0.065) | 0.020 / 0.062 | -0.031 |
| 4E3Y | REFMAC 2mFo-DFc | 120 (every fourth) | 0.002 (-0.031 to 0.040) | 0.015 / -0.011 | -0.275 |

The composite omit maps carry about 0.2 e/A^3 next to every residue (219 of
227 residues of 1G8A above 0.1), a little more where the residue is buried;
the REFMAC maps carry almost nothing (22 of 264 residues of 5ORL above 0.1),
and in 5ORL what there is goes with solvent exposure (rank correlation
+0.59; -0.54 in 1G8A). Where the background comes from was not examined
(how the composite omit map is made, or how qFit scales it); it is not bulk
solvent, which would be the other way round.

**The R-factors** above go the same way.

**What a level from the map would be.** Before sampling, measure the shell
background over the residues of the input model (as `background` does: about
0.4 s per residue, or a sample of residues) and use its median as the level,
in place of the fixed 0.3. That gives 0.24 for 1G8A, 0.19 for 4MS6 and 3NM0,
0.04 for 5ORL, 0.00 for 4E3Y, and about 0 on synthetic maps without solvent.
Two cautions:

- The measured background is not the level with the lowest residual (0.24
  against 0.45 for 1G8A). Raising each conformer to a level is one way to
  model a background; subtracting the measured background from the target
  and not raising anything is the more direct one, and would also remove the
  inconsistency with the neighbour subtraction noted in issue 22. Either is
  a design change that needs the comparison of part 4 and a refinement.
- On the synthetic maps with a flat bulk solvent the floor makes B worse
  (1.56 against 0.54 A^2) although solvent is present. A shell measure would
  probably see some of that solvent and choose a level above 0 there. This
  was not measured.

**One trial**: 1G8A, whole protein, at 0.23 (the mean of its shell
background; the median is 0.24):

| 1G8A, whole protein | floor 0 | level 0.23 | floor 0.3 |
|---|---|---|---|
| R-work / R-free, not refined | 0.2217 / 0.2504 | 0.2122 / 0.2415 | 0.2095 / 0.2408 |
| residues with alternative conformers after the residue stage | 123 | 143 | 144 |
| conformers after the residue stage | 357 | 377 | 378 |
| conformer labels in the final model | 443 | 566 | 584 |
| run time, s | 834 | 1090 | 1057 |

The measured level does as well as 0.3 in R-free (0.2415 against 0.2408) and
keeps nearly all of its conformers; it does not do better, and it is as slow.
For 5ORL the measured level is 0.04, which was not run separately from 0.

It is not implemented: about 30 lines, but it changes every output model and
cannot be judged without refinement.

## The change in this pull request

- `src/qfit/qfit.py`, `is_same_rotamer`: tolerance is the largest offset of
  the sampling window (was `rotamer_neighborhood`), plus 0.001 degree.
- `tests/unit/test_qfit_rotamer_window.py` (new, 7 tests): every angle of the
  sampling window belongs to its rotamer, for four settings, across +/-180
  degrees and with rounding error; angles outside are still rejected; the
  LYS tripeptide from 0.77 times the true B at floor 0 returns its two
  conformers. Six of the seven fail on `main`.
- Tests by hand with this change: 332 passed, 103 skipped, 0 failed
  (`main`: 325 passed, 103 skipped).
- 1G8A benchmark with this change: model byte-identical to `main` at floor
  0.3 and at floor 0; 309.9 s and 186.3 s (`benchmark_times.csv`).

The default floor is not changed. To change it, both defaults have to move
(`QFitOptions.bulk_solvent_level` in `qfit.py`, `--bulk-solvent-level` in
`command_line/common_options.py`) and the four tests of part 1 decided.

## Not done

- No refinement (no program installed).
- CCTBX on real data: only the synthetic cases and the noise level were run
  with it.
- 4E3Y as a whole protein, and R-factors for 4MS6 and 3NM0 (no amplitudes in
  the repository).
- Ligands (`qfit_ligand` uses the same floor; issue 11 has one comparison on
  3NM0).
- Times of the residue stage on the 66 residues and of 5ORL were taken with
  other jobs running and are not quoted.

## Reproduce

Each script measures the build on `PYTHONPATH` / `PATH`; the floor is always
passed explicitly.

    floor_report.py inputs <work>/syn
    floor_report.py noise <case> <transformer> <noise level> <floor> <work>/syn <work>/out/noise-<case>-<transformer>-<level>-<floor>.json
    floor_report.py synth <case> <transformer> <input B factor> <floor> <solvent 0|1> <work>/syn <work>/out/synth-....json
        (with the fix build: synthfix-....json)
    floor_report.py residue <data> <chain> <resi> <floor> <dir> <work>/res/fix-<floor>-<data>-<chain>-<resi>.json
    floor_report.py levels <work>/res <work>/levels.json
    floor_report.py background <data> <every n-th residue> <work>/bg/<data>.json
    floor_report.py models <input.pdb> <floor 0.3 model> <floor 0 model> <prefix>
    floor_report.py report <work> <output directory>
    trace_stages.py <case> qfit <floor> <input B factor> <work>/syn <dir>/<build>-<case>-qfit-<floor>-<factor>.json
    trace_stages.py summary <dir> stage_trace.csv
    rfactors.py <model.pdb> <data.mtz> <out.json>
    python scripts/benchmarks/bench_qfit_protein.py --out <floor>.json --save-model <floor>.pdb
        (a build whose two defaults are 0, for floor 0)
    qfit_protein composite_omit_map.mtz 1G8A_refined.pdb -l 2FOFCWT,PH2FOFCWT -p 8 --bulk-solvent-level <floor>
    qfit_protein 5orl_phases.mtz 5orl.pdb -l FWT,PHWT -p 4 --bulk-solvent-level <floor>
