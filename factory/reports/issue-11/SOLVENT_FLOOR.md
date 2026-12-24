# Issue 11: does the solvent floor in `_convert` bias B on real data?

Run of 2026-12-23, branch `factory/issue-11-20261223-142241`: current
`main` (b8c85d0) with the branch of pull request 36 merged in. An
investigation; nothing was gated or merged, and no source file was changed
in this run. Default transformer (`qfit`) throughout.

"Floor": `_convert` raises the density of every candidate conformer to
`--bulk-solvent-level` (0.3 e/A^3) before the QP and MIQP. "Branch" is pull
request 36 (B-factor sampling takes effect). B is always given relative to
the B of the input model (the refined model for real data, for which there
is no known truth).

## Answer

1. **Not an artefact of solvent-free data.** With a flat bulk solvent added
   to the 17 synthetic maps (0.31 e/A^3 far from the atoms instead of
   -0.01), the branch still puts 25 of 34 conformers below the true B with
   the floor (mean 0.86 of the true B) and 7 of 34 without it (0.98). The
   solvent of a mask model does not reach the grid points qFit scores: where
   the floor adds density to the true model (52% of the points, 0.14 e/A^3
   on average), the calculated maps hold nothing extra, with solvent
   (-0.02) or without (-0.01).
2. **On real data the shift exists but is about a sixth as large.** 66
   residues of five data sets, floor 0.3 against 0, same build: B / input B
   per residue 1.026 against 1.048, difference -0.021 (95% interval -0.045
   to +0.001; lower in 23 residues, equal in 34, higher in 9; Wilcoxon p =
   0.04). On the synthetic cases the same difference is -0.12. Buried and
   exposed residues do not differ by more than the noise (-0.025 and
   -0.018). With the floor as it is, the branch leaves B centred on the
   refined value: median 1.0, mean 1.00 per conformer.
3. **The floor does not behave like solvent on real maps.** Where it adds
   density, the real maps hold 0.06 e/A^3 more than the unraised model on
   average against the 0.09 the floor adds, but 0.12 where the side chain is
   buried and 0.01 where it is exposed, and +0.12 in 1G8A against -0.05 in
   the other data. It acts as a constant background that fits 1G8A slightly
   better (lower residual in 57 of 67 conformer sets, by 2%) and the other
   data slightly worse (higher in 14 of 23).

Of the three conclusions offered: **the data cannot tell** which floor gives
the truer B on real data. There is a small downward shift with the floor
(point 2), not a need for the floor (point 3), and no measurement here that
says which of two B-factors 2% apart is right; that takes refinement of the
output models, which was not run. The large shift on the synthetic cases is
real but belongs to exact, noise-free maps, not to missing solvent.

**Recommendation: leave the floor at 0.3 for now, and do not let it hold
pull request 36.** If it is changed, the candidate is 0, as a decision of its own
(issue 22, decision 4), because it also moves things that have nothing to do
with B; see "What changing the floor would move".

## Real data: residue stage, floor 0.3 against 0

**Data.** 1G8A (1.23 A, composite omit map), 4MS6 (1.72 A), 3NM0 (1.81 A),
5ORL (1.69 A) and 4E3Y (0.95 A); the last two are the 2mFo-DFc coefficients
in `tests/qfit_io_test`. Not used: 1FNT (3.2 A, 70 000 atoms), the cryo-EM
example (B is not sampled and the floor is 0 for EM), the PanDDA event map,
and the ligands 5C40 and 5AGK, which do not run to a ligand model (issue 22).

**Residues, chosen before any run** (`solvent_floor.py select`, `chosen()`;
`solvent_floor_exposure.csv`). Exposure of a residue is the fraction of grid
points within 4 A of its side-chain atoms that lie in the bulk-solvent mask
of the crystal (`mmtbx.masks`, symmetry copies included). For 1G8A: the 11
benchmark residues and 24 more; for each other data set 8; the additional
residues are those of chain A with a side-chain dihedral, at evenly spaced
ranks of exposure from the most buried to the most exposed. 67 residues.
"Buried" and "exposed" are below and above the median exposure of all
residues of the same data set (1G8A 0.04, 4MS6 0.12, 3NM0 0.12, 5ORL 0.15,
4E3Y 0.02; these crystals differ a lot in how much solvent touches a side
chain). ILE16 of 1G8A failed in one of the three runs (see "Also found") and
is left out of every number below: 66 residues, 33 buried and 33 exposed.

**Runs.** `_run_qfit_residue` with default options, one process per
residue: the branch at floor 0.3, the branch with `--bulk-solvent-level 0`,
and `main` at 0.3 (`solvent_floor_residues.csv`, `solvent_floor_summary.csv`).

| 66 residues | main, floor 0.3 | branch, floor 0.3 | branch, floor 0 |
|---|---|---|---|
| conformers | 98 | 100 | 99 |
| B / input B per conformer: median (quartiles) | 1.0 (1.0 to 1.0) | 1.0 (0.9 to 1.0) | 1.0 (0.9 to 1.0) |
| mean per conformer | 1.000 | 0.998 | 1.036 |
| mean per residue (weighted by occupancy) | 1.000 | 1.026 | 1.048 |
| conformers at 0.5 / 0.9 / 1.0 / 1.3 / 1.5 | 0 / 0 / 98 / 0 / 0 | 5 / 39 / 38 / 14 / 4 | 3 / 35 / 37 / 17 / 7 |
| occupancy sum per residue: mean (lowest) | 0.956 (0.75) | 0.973 (0.75) | 0.978 (0.76) |
| residues with occupancy sum below 0.95 | 16 | 11 | 10 |
| rms residual of the chosen solution, e/A^3, median (scored with the floor / without) | 0.245 / 0.248 | 0.245 / 0.246 | 0.238 / 0.240 |

The residual is taken on the grid points around the chosen conformers and
scored both ways for every run, so the columns can be compared. It does not
separate the two floors: of the 66 residues the floor-0.3 run has the lower
residual in about half, whichever way it is scored.

| | residues | conformers (main / 0.3 / 0) | B / input B per residue (0.3 / 0) | at 0.5 / 0.9 / 1.0 / 1.3 / 1.5, floor 0.3 | the same, floor 0 |
|---|---|---|---|---|---|
| buried | 33 | 52 / 52 / 48 | 1.025 / 1.050 | 4 / 19 / 20 / 6 / 3 | 1 / 17 / 19 / 7 / 4 |
| exposed | 33 | 46 / 48 / 51 | 1.028 / 1.045 | 1 / 20 / 18 / 8 / 1 | 2 / 18 / 18 / 10 / 3 |

Floor 0.3 against floor 0, residue by residue (`solvent_floor_paired.csv`;
interval from 10 000 bootstrap samples of the residues):

| | residues | B / input B, floor 0.3 | floor 0 | difference (95% interval) | lower / equal / higher with the floor | Wilcoxon p | same conformer count | more / fewer conformers with the floor |
|---|---|---|---|---|---|---|---|---|
| all | 66 | 1.026 | 1.048 | -0.021 (-0.045 to +0.001) | 23 / 34 / 9 | 0.04 | 53 | 7 / 6 |
| buried | 33 | 1.025 | 1.050 | -0.025 (-0.054 to +0.003) | 11 / 19 / 3 | 0.08 | 25 | 6 / 2 |
| exposed | 33 | 1.028 | 1.045 | -0.018 (-0.056 to +0.019) | 12 / 15 / 6 | 0.31 | 28 | 1 / 4 |
| 1G8A | 34 | 1.024 | 1.062 | -0.038 (-0.078 to +0.002) | 17 / 11 / 6 | 0.03 | 26 | 6 / 2 |
| 4MS6 | 8 | 1.075 | 1.087 | -0.012 | 1 / 7 / 0 | | 8 | 0 / 0 |
| 3NM0 | 8 | 0.977 | 0.951 | +0.026 | 0 / 6 / 2 | | 6 | 1 / 1 |
| 5ORL | 8 | 1.125 | 1.098 | +0.027 | 0 / 7 / 1 | | 7 | 0 / 1 |
| 4E3Y | 8 | 0.938 | 0.993 | -0.055 | 5 / 3 / 0 | | 6 | 0 / 2 |

- The floor lowers B by about 2% on average. The interval touches zero and
  several comparisons were made, so this is at the edge of what 66 residues
  resolve; the direction agrees with the synthetic cases, the size is a
  sixth of theirs.
- **Buried and exposed residues behave alike** within the noise; the rank
  correlation of the difference with exposure is 0.21 (p = 0.09), that is,
  if anything the floor lowers B more where there is *less* solvent.
- The shift is in 1G8A and 4E3Y (the two high-resolution sets) and absent or
  reversed in the three sets near 1.7 to 1.8 A, 8 residues each.
- In both settings more conformers go to 0.9 than to 1.3. The grid is finer
  downwards than upwards, and a multiconformer model is expected to need
  lower B than the single-conformer model it was refined as, so this is not
  evidence of a bias by itself.
- Against `main`: the branch at floor 0.3 has the same number of conformers
  in 59 of 66 residues, and occupancies that add up to more (0.973 against
  0.956).

**Ligand.** `qfit_ligand` never calls `sample_b()`, so B stays at the input
with either floor. 3NM0 (`-nc 100`): three conformers with both, occupancies
0.53 / 0.27 / 0.20 at floor 0.3 and 0.44 / 0.33 / 0.23 at 0
(`solvent_floor_ligand.csv`).

**Run time** (sum over the 34 1G8A residues; four to ten jobs were running at
once, load about 20 on 10 cores, so indicative only): `main` 772 s, branch
1180 s at floor 0.3 and 949 s at 0. That is 1.5 times `main`, not the 4.4
times measured on 2026-12-18 before OPT-006 and OPT-007 moved the MIQP
threshold scan into worker processes. It should be measured again on an idle
machine before it is quoted.

### The same question without conformer selection

A run at another floor also selects other conformers, which adds noise to
the comparison above. Two scans keep the coordinates fixed
(`solvent_floor.py scan`, `scan2`):

**One conformer** (the input conformer of every residue of 1G8A, 5ORL and
4MS6, 1099 residues, B scaled from 0.4 to 2.0 in steps of 0.1, least-squares
occupancy; `solvent_floor_b_scan.csv`): the best B is the same with both
floors in 1095 residues. A single conformer at full occupancy is above
0.3 e/A^3 nearly everywhere inside its own mask (94 grid points below it in
all 1099 residues), so the floor does nothing. It only matters once there
are several conformers.

**The conformer sets the residue runs returned** (two or more conformers;
90 sets from 36 residues, all conformers at the input B times one factor,
QP occupancies; `solvent_floor_b_scan_conformers.csv`):

| conformer sets | n | best B / input B, floor 0.3 | floor 0 | lower / equal / higher with the floor | floor 0.3 fits better / worse | median change of the residual | points where the floor adds | it adds, e/A^3 | the map has in excess there |
|---|---|---|---|---|---|---|---|---|---|
| all | 90 | 0.956 | 0.964 | 12 / 74 / 4 | 66 / 22 | -1.7% | 26% | 0.088 | 0.061 |
| buried | 50 | 0.950 | 0.966 | 8 / 42 / 0 | 44 / 6 | -2.0% | 22% | 0.081 | 0.124 |
| exposed | 40 | 0.963 | 0.963 | 4 / 32 / 4 | 22 / 16 | -1.1% | 30% | 0.093 | 0.013 |
| conformers less than 1.5 A apart | 62 | 0.939 | 0.953 | 9 / 53 / 0 | 53 / 9 | -1.9% | 21% | 0.079 | 0.118 |
| 1.5 A or more apart | 28 | 0.993 | 0.989 | 3 / 21 / 4 | 13 / 13 | 0.0% | 34% | 0.098 | 0.000 |
| 1G8A | 67 | 0.966 | 0.967 | 5 / 58 / 4 | 57 / 8 | -1.9% | 26% | 0.086 | 0.121 |
| other data | 23 | 0.926 | 0.957 | 7 / 16 / 0 | 9 / 14 | +0.7% | 26% | 0.091 | -0.053 |

The sets of one residue from the three runs are not independent; by residue
the best B is lower with the floor in 6 of 19 buried residues (higher in
none) and in 3 of 17 exposed ones (higher in 2). The last three columns are
taken at the input B without the floor: the grid points where the floor
would add more than 0.01 e/A^3 to the weighted model, what it would add
there, and what the map holds there above the unraised model.

- With the coordinates fixed the floor moves the best B by -0.01 on average
  (steps of 0.1), again mostly in buried residues.
- If the floor stood for solvent, the map would hold about what the floor
  adds where the side chain is exposed and nothing where it is buried. It is
  the other way round (0.01 against 0.12), and the excess is where the
  conformers overlap, not where they are apart. Whatever the floor matches
  in 1G8A is not bulk solvent; in 4E3Y and 5ORL the map has less than the
  model at those points (-0.06).
- The residual says the same: a 2% better fit with the floor in 1G8A, a
  0.7% worse one in the other data. Against a residual of 0.25 e/A^3 the
  floor is a small term either way, which is why it moves B so little here.

## Synthetic data with bulk solvent

`phenix.fmodel` of the installed mmtbx takes `k_sol` and `b_sol`, so this
could be done: the 17 two-conformer cases with a flat mask solvent, k_sol
0.35 e/A^3 and B_sol 46 A^2 (`solvent_floor.py synth`, `truth`). The
tripeptide cells are mostly solvent. After map scaling the map is 0.31 e/A^3
(0.31 to 0.33) at points more than 2.5 A from every atom, against -0.01
without solvent, so the solvent is in the target.

`qfit_protein` runs (`solvent_floor_synthetic_cases.csv`,
`solvent_floor_synthetic_summary.csv`); in brackets the solvent-free
numbers of 2026-12-18:

| input B / true B | | main, floor 0.3 | branch, floor 0.3 | main, floor 0 | branch, floor 0 |
|---|---|---|---|---|---|
| 1.0 | two conformers, of 17 | 17 | 17 | 17 | 17 |
| | true rotamers, of 17 | 17 | 17 | 15 | 15 |
| | mean of abs(B - true B), A^2 | 0.04 (0.04) | 1.56 (1.29) | 0.04 | 0.54 (0.48) |
| | conformers below / at / above the true B | 0 / 32 / 2 | 25 / 8 / 1 | 0 / 32 / 2 | 7 / 25 / 2 |
| 0.77 | two conformers | 17 | 17 | 16 | 16 |
| | mean of abs(B - true B) | 2.22 (2.22) | 2.30 (2.01) | 2.22 | 1.55 (1.44) |
| 1.3 | two conformers | 17 | 17 | 17 | 17 |
| | mean of abs(B - true B) | 2.98 (2.98) | 2.60 (2.54) | 2.98 | 2.27 (2.18) |

Input at the true B, per case (occupancies / B; (r): a rotamer differs from
the truth), and the B that fits best when the two true conformers are given
and only their common B is scanned:


| case | true B | main | branch, floor 0.3 | branch, floor 0 | best B / true B of the true conformers, floor 0.3 | the same, floor 0 |
|---|---|---|---|---|---|---|
| ARG | 10 | 0.51 0.49 / 10 10 | 0.48 0.52 / 5 9 | 0.51 0.49 / 10 10 | 0.7 | 1.0 |
| ASP | 10 | 0.53 0.47 / 10 10 | 0.46 0.54 / 5 13 | 0.5 0.5 / 9 9 | 0.8 | 0.9 |
| CYS | 10 | 0.5 0.5 / 10 10 | 0.5 0.5 / 10 10 | 0.51 0.49 / 10 10 | 1.0 | 1.0 |
| GLN | 10 | 0.51 0.49 / 10 10 | 0.52 0.48 / 9 9 | 0.52 0.48 / 10 10 | 0.9 | 1.0 |
| GLU | 8 | 0.5 0.5 / 8 8 | 0.5 0.5 / 7.2 7.2 | 0.5 0.5 / 8 8 | 0.9 | 1.0 |
| HIS | 10 | 0.52 0.48 / 10 10 | 0.47 0.53 / 5 10 | 0.5 0.5 / 10 10 | 0.8 | 1.0 |
| ILE | 10 | 0.49 0.51 / 10 10 | 0.49 0.51 / 9 9 | 0.5 0.5 / 10 10 | 0.9 | 1.0 |
| LEU | 10 | 0.49 0.51 / 10 10 | 0.49 0.51 / 9 9 | 0.5 0.5 / 10 10 | 0.8 | 1.0 |
| LYS | 10 | 0.49 0.51 / 10 10 | 0.49 0.51 / 9 9 | 0.51 0.49 / 10 10 | 0.8 | 1.0 |
| MET | 10 | 0.5 0.5 / 10 10 | 0.5 0.5 / 9 9 | 0.5 0.5 / 10 10 | 0.9 | 1.0 |
| PHE | 10 | 0.49 0.51 / 10 10 | 0.49 0.51 / 9 9 | 0.49 0.51 / 10 10 (r) | 0.8 | 1.0 |
| SER | 10 | 0.49 0.51 / 10 10 | 0.49 0.51 / 10 10 | 0.5 0.5 / 10 10 | 1.0 | 1.0 |
| THR | 10 | 0.49 0.51 / 10 10 | 0.48 0.52 / 9 10 | 0.52 0.48 / 10 9 | 0.9 | 0.9 |
| TRP | 10 | 0.51 0.49 / 10 10 | 0.5 0.5 / 5 5 | 0.51 0.49 / 13 9 | 0.5 | 0.9 |
| TYR | 10 | 0.51 0.49 / 10 10 | 0.5 0.5 / 9 10 | 0.49 0.51 / 13 10 (r) | 0.8 | 1.0 |
| VAL | 10 | 0.51 0.49 / 10 10 | 0.49 0.51 / 9 10 | 0.51 0.49 / 10 9 | 1.0 | 1.0 |
| SERBOX | 8 | 0.49 0.51 / 8.67 8.67 | 0.49 0.51 / 4.33 4.33 | 0.49 0.51 / 4.33 4.33 | 0.5 | 0.5 |

- Adding solvent changes nothing of substance: with the floor the branch is
  1.56 A^2 from the truth (1.29 without solvent), without the floor 0.54
  (0.48).
- The true conformers themselves fit best at 0.84 of the true B with the
  floor (0.86 on the solvent-free maps) and at 0.98 without it (1.00), mean
  of the 16 tripeptides (`solvent_floor_synthetic_truth.csv`).
- Why solvent does not help: the floor adds density to the true model at
  52% of the scored grid points (22% to 76%), 0.14 e/A^3 on average, namely
  where one conformer is and the other is not. The calculated map holds
  nothing extra there: -0.01 without solvent, -0.02 with. A mask-based
  solvent keeps clear of all atoms of the model, both conformers included,
  by more than the radius qFit scores around them (0.9 to 1.0 A here).
- With a wrong input B the floor-0 runs are closer to the truth (1.55 and
  2.27 against 2.30 and 2.60), as on 2026-12-18.
- Floor 0 has costs on this data too: PHE and TYR lose a true ring
  orientation at the true input B (with `main` as well, so it is the floor
  and not the B sampling), and LYS from 0.77 times the true B comes back as
  one conformer.
- The serine monomer in the 6 A cell (SERBOX) returns half the true B with
  either floor; this is the low-resolution problem of the qfit transformer
  noted in issue 22, not the floor.

## Why the synthetic cases and the real data differ

Measured, not inferred: on the synthetic maps the true model fits to 0.03
e/A^3 rms without the floor and 0.10 with it, so the floor is the largest
misfit there is and the fit pays for it with sharper atoms. On the real maps
the chosen solutions fit to 0.14 e/A^3 (3NM0) to 0.28 (1G8A, 4E3Y; medians),
the floor changes that by 2% at most, in either direction, and the maps hold
part of what it adds (though not where solvent would be). The synthetic cases are also two conformers as
far apart as the rotamer library allows; on real data 62 of the 90 conformer
sets are less than 1.5 A apart.

## What changing the floor would move

From the runs above, going from 0.3 to 0 with the branch:

- B up by about 2% on average; conformer count changed in 13 of 66 residues
  (7 lose a conformer, 6 gain one); occupancy sums 0.973 to 0.978 on
  average, by up to 0.13 in a single residue.
- Ligand occupancies (3NM0: 0.53 / 0.27 / 0.20 to 0.44 / 0.33 / 0.23).
- Synthetic cases: B error down from 1.56 to 0.54 A^2, but two aromatic
  cases lose a true rotamer and one LYS case a conformer. The existing
  tests were not run at floor 0.
- The BIC noise level (0.15 e/A^3) was chosen at floor 0.3 (issue 22, and
  again on 2026-12-18) and would have to be checked again.
- Not examined in this run: the CCTBX transformer, the segment stage, the
  full benchmark at floor 0.

A level estimated from the map would have more support than a fixed 0.3
(what the maps hold where the floor adds ranges from -0.06 in 4E3Y and 5ORL
to +0.12 in 1G8A), but it would be a background term, not a solvent level,
and it is a design change that was not tried here.

## Also found

- **The fallback after a failed residue does not write the deposited
  conformer.** ILE16 of 1G8A raised a RuntimeError in the branch run at
  floor 0.3; the log says "Using deposited conformer A", but the file holds
  a conformer up to 1.3 A away from the input with 1.3 times its B. The
  transformer writes each candidate's coordinates and B into the residue
  object, and `reset_residue()` then copies that object. The code path is
  the same on `main` (not tested there; with B sampling inert only the
  coordinates could be affected).
- Tests on this branch (`main` with pull request 36 merged), run by hand:
  `pytest tests -m "not perf" -n 4`: 318 passed, 103 skipped, 0 failed.

## Limits

- No truth for real data. The refined B of a single-conformer model is the
  reference, and it is not the B a multiconformer model should have.
- 66 residues, five structures, 8 residues for four of them; residues of one
  structure share its map scaling, so they are not independent.
- Conformer selection is discrete: 13 residues change their conformer count
  between floors, and part of the paired difference is that, not B at fixed
  coordinates.
- No refinement and no R-factors.

## Per residue

| data | residue | solvent fraction | class | main: occupancies | floor 0.3: occupancies | floor 0.3: B / input B | floor 0: occupancies | floor 0: B / input B |
|---|---|---|---|---|---|---|---|---|
| 1G8A | VAL12 | 0.00 | buried | 0.59 0.41 | 0.59 0.41 | 1.00 1.00 | 0.53 0.47 | 1.00 1.00 |
| 1G8A | VAL144 | 0.00 | buried | 0.52 0.48 | 0.52 0.48 | 1.00 1.00 | 1.00 | 1.30 |
| 1G8A | SER92 | 0.00 | buried | 0.59 0.41 | 0.61 0.39 | 0.90 0.90 | 0.43 0.57 | 1.00 1.00 |
| 1G8A | TYR167 | 0.01 | buried | 0.88 | 1.00 | 1.50 | 1.00 | 1.50 |
| 1G8A | VAL30 | 0.01 | buried | 0.50 0.50 | 0.50 0.50 | 1.00 1.00 | 0.50 0.50 | 0.90 1.30 |
| 1G8A | LEU29 | 0.01 | buried | 0.57 0.42 | 0.57 0.42 | 1.00 1.00 | 1.00 | 1.00 |
| 1G8A | LEU128 | 0.01 | buried | 0.34 0.31 0.35 | 0.56 0.44 | 0.90 1.00 | 0.58 0.42 | 0.90 1.00 |
| 1G8A | ILE71 | 0.02 | buried | 0.69 0.31 | 0.60 0.40 | 0.90 0.50 | 0.68 0.32 | 0.90 0.90 |
| 1G8A | ILE62 | 0.02 | buried | 0.49 0.51 | 0.49 0.51 | 0.90 0.90 | 0.50 0.50 | 0.50 1.30 |
| 1G8A | PHE204 | 0.02 | buried | 0.97 | 1.00 | 1.30 | 1.00 | 1.30 |
| 1G8A | PHE69 | 0.02 | buried | 0.93 | 1.00 | 1.30 | 1.00 | 1.30 |
| 1G8A | LEU210 | 0.03 | buried | 0.65 0.35 | 0.53 0.47 | 0.90 0.90 | 0.54 0.46 | 0.90 0.90 |
| 1G8A | LYS27 | 0.03 | buried | 0.70 0.30 | 0.67 0.33 | 0.90 1.00 | 1.00 | 1.00 |
| 1G8A | ASN64 | 0.03 | buried | 0.58 0.42 | 0.31 0.26 0.44 | 0.50 1.30 0.90 | 0.57 0.43 | 0.90 0.90 |
| 1G8A | ARG170 | 0.03 | buried | 0.44 0.56 | 0.50 0.50 | 1.00 1.00 | 0.62 0.38 | 1.00 1.00 |
| 1G8A | LEU66 | 0.04 | buried | 0.68 0.32 | 0.50 0.50 | 0.50 1.50 | 0.64 0.36 | 0.90 1.50 |
| 1G8A | ARG55 | 0.04 | buried | 0.98 | 0.61 0.39 | 0.90 0.90 | 1.00 | 1.00 |
| 1G8A | GLU190 | 0.05 | exposed | 0.50 0.50 | 0.43 0.57 | 1.00 0.90 | 0.61 0.39 | 1.30 0.50 |
| 1G8A | GLU120 | 0.05 | exposed | 0.56 0.44 | 0.56 0.44 | 1.00 1.00 | 1.00 | 1.30 |
| 1G8A | GLY65 | 0.05 | exposed | 0.50 0.50 | 0.50 0.50 | 0.90 1.30 | 0.66 0.34 | 1.00 1.30 |
| 1G8A | ARG181 | 0.06 | exposed | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| 1G8A | TRP97 | 0.06 | exposed | 0.96 | 1.00 | 1.30 | 1.00 | 1.00 |
| 1G8A | ILE124 | 0.06 | exposed | 0.71 0.29 | 0.62 0.38 | 0.90 0.50 | 0.61 0.39 | 0.90 0.90 |
| 1G8A | TYR173 | 0.07 | exposed | 1.00 | 1.00 | 1.00 | 1.00 | 1.30 |
| 1G8A | THR86 | 0.08 | exposed | 0.52 0.48 | 0.52 0.48 | 0.90 0.90 | 0.50 0.50 | 0.90 1.00 |
| 1G8A | ARG194 | 0.10 | exposed | 0.37 0.63 | 0.42 0.58 | 0.90 1.00 | 0.38 0.62 | 1.00 0.90 |
| 1G8A | MET63 | 0.10 | exposed | 0.35 0.28 0.37 | 0.32 0.34 0.34 | 0.90 1.30 0.90 | 0.37 0.36 0.28 | 0.90 1.50 0.90 |
| 1G8A | ASN68 | 0.11 | exposed | 1.00 | 0.67 0.33 | 0.90 1.00 | 0.63 0.37 | 1.00 1.00 |
| 1G8A | ARG109 | 0.11 | exposed | 0.95 | 1.00 | 1.30 | 0.50 0.50 | 0.90 1.30 |
| 1G8A | ILE41 | 0.15 | exposed | 1.00 | 1.00 | 1.00 | 0.70 0.30 | 0.90 1.00 |
| 1G8A | ILE16 | 0.18 | exposed | 0.89 | 1.00 (failed, see below) | 1.30 | 0.82 | 0.90 |
| 1G8A | GLU165 | 0.21 | exposed | 0.49 0.49 | 0.45 0.55 | 0.90 1.30 | 0.44 0.56 | 0.90 1.30 |
| 1G8A | LYS67 | 0.21 | exposed | 0.57 0.43 | 0.56 0.44 | 0.90 1.30 | 0.60 0.40 | 1.00 1.00 |
| 1G8A | ASP17 | 0.24 | exposed | 0.82 | 0.97 | 1.30 | 1.00 | 1.30 |
| 1G8A | LYS42 | 0.39 | exposed | 1.00 | 1.00 | 0.90 | 1.00 | 0.90 |
| 4MS6 | ASP148 | 0.00 | buried | 0.89 | 1.00 | 1.30 | 1.00 | 1.30 |
| 4MS6 | LEU365 | 0.03 | buried | 0.98 | 1.00 | 1.00 | 1.00 | 1.00 |
| 4MS6 | ILE104 | 0.06 | buried | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| 4MS6 | VAL353 | 0.10 | buried | 1.00 | 1.00 | 0.90 | 1.00 | 1.00 |
| 4MS6 | LEU9 | 0.17 | exposed | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| 4MS6 | THR6 | 0.25 | exposed | 0.97 | 1.00 | 1.00 | 1.00 | 1.00 |
| 4MS6 | GLU522 | 0.37 | exposed | 0.75 | 0.93 | 1.50 | 1.00 | 1.50 |
| 4MS6 | ILE3 | 0.63 | exposed | 0.96 | 0.90 | 0.90 | 0.90 | 0.90 |
| 3NM0 | CYS432 | 0.00 | buried | 0.55 0.41 | 0.33 0.61 | 0.50 1.30 | 0.89 | 0.90 |
| 3NM0 | ASN411 | 0.03 | buried | 0.96 | 1.00 | 1.00 | 1.00 | 1.00 |
| 3NM0 | VAL426 | 0.06 | buried | 1.00 | 1.00 | 0.90 | 1.00 | 0.90 |
| 3NM0 | CYS443 | 0.11 | buried | 0.94 | 1.00 | 1.00 | 1.00 | 1.00 |
| 3NM0 | GLN364 | 0.19 | exposed | 0.95 | 1.00 | 1.00 | 1.00 | 1.00 |
| 3NM0 | SER374 | 0.30 | exposed | 1.00 | 1.00 | 0.90 | 0.77 0.23 | 0.90 0.50 |
| 3NM0 | GLU663 | 0.43 | exposed | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| 3NM0 | LYS511 | 0.64 | exposed | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| 5ORL | ILE253 | 0.00 | buried | 0.86 | 0.98 | 1.30 | 1.00 | 1.30 |
| 5ORL | LEU264 | 0.06 | buried | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| 5ORL | TYR236 | 0.08 | buried | 0.98 | 0.98 | 1.00 | 0.98 | 1.00 |
| 5ORL | ARG180 | 0.12 | buried | 0.42 0.45 | 1.00 | 1.50 | 0.44 0.56 | 1.00 1.50 |
| 5ORL | LEU244 | 0.19 | exposed | 0.96 | 1.00 | 1.00 | 0.99 | 1.00 |
| 5ORL | LYS166 | 0.27 | exposed | 1.00 | 1.00 | 1.00 | 0.99 | 1.00 |
| 5ORL | GLN168 | 0.37 | exposed | 0.87 | 1.00 | 1.30 | 1.00 | 1.30 |
| 5ORL | GLN127 | 0.64 | exposed | 0.88 | 0.82 | 0.90 | 0.82 | 0.90 |
| 4E3Y | ASN1008 | 0.00 | buried | 0.66 0.23 | 0.61 0.25 | 0.90 0.90 | 0.54 0.33 | 0.90 0.90 |
| 4E3Y | HIS1089 | 0.00 | buried | 0.79 | 0.76 | 0.90 | 0.76 | 0.90 |
| 4E3Y | ILE1174 | 0.01 | buried | 0.50 0.48 | 0.50 0.48 | 1.00 1.00 | 0.25 0.40 0.35 | 1.50 0.90 0.90 |
| 4E3Y | LEU1240 | 0.02 | buried | 0.42 0.54 | 0.41 0.51 | 0.90 0.90 | 0.44 0.50 | 1.00 0.90 |
| 4E3Y | ARG1204 | 0.04 | exposed | 0.82 | 0.83 | 1.00 | 0.62 0.25 | 0.90 1.50 |
| 4E3Y | ASN1020 | 0.08 | exposed | 0.23 0.28 0.33 | 0.45 0.34 | 1.00 1.00 | 0.51 0.41 | 1.30 1.00 |
| 4E3Y | ASP1128 | 0.18 | exposed | 0.76 | 0.20 0.22 0.36 | 0.90 0.90 0.90 | 0.23 0.24 0.41 | 0.90 1.30 0.90 |
| 4E3Y | ASP1049 | 0.56 | exposed | 0.37 0.42 | 0.35 0.40 | 0.90 0.90 | 0.36 0.40 | 0.90 0.90 |

## Reproduce

Two builds (`pip install --no-deps --target`), `main` and this branch. Per
build, floor and residue of `chosen()`:

    solvent_floor.py select <data> sel/<data>.csv
    solvent_floor.py residue <data> <chain> <resi> <level> <work dir> res/<build>-<level>-<data>-<chain>-<resi>.json
    solvent_floor.py scan <data> scan/<data>.json
    solvent_floor.py scan2 res scan2/all.json
    solvent_floor.py ligand <level> <work dir> lig/<build>-<level>.json
    solvent_floor.py synth <case> <input B factor> <work dir> synres/<build>-run-<case>-qfit-<factor>.json [--bulk-solvent-level 0]
    solvent_floor.py truth <case> <work dir> truth/<case>.json
    solvent_floor.py report <directory holding sel, res, scan, scan2, lig, synres, truth> <output directory>

Builds are named `fix` and `main` for the residue runs and `fix`, `main`,
`fixbulk0`, `mainbulk0` for the synthetic runs.
