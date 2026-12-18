# Issue 22: CCTBX density summation does not reproduce the map

Two parts. Part 1 is the run that changed the conformer selection (this
branch, superseding pull request 34). Part 2 is the report of the run before
it (pull request 34: the density, the neighbour subtraction, the box limit),
unchanged except for its status line.

# Part 1: conformer selection (run of 2026-12-17, branch `factory/issue-22-20261217-152812`)

"before" is the branch of pull request 34 at 45b79b4, "after" is this branch.
Both were built side by side and measured with `selection_report.py` on the
same machine, the paired runs at the same time.

## What was wrong

With the density and the target corrected, the models reproduce a calculated
map almost exactly. The BIC that chooses the number of conformers estimates
the variance of the data from the residual of the solution itself, so it only
sees the ratio of two residuals. When the residual is what the 6 degree
dihedral grid, the B-factor grid and the density model leave over (0.1 to
0.2 e/A^3 rms per grid point in the three cases below), fitting that remainder
with more conformers lowers it by a large factor and is accepted:

- CYS, 1.5 A, both transformers: chi1 58 and 64 degrees for the true 62, -69
  and -63 for the true -65 (and with CCTBX a sharp and a broad copy: B 2.5 to
  22.5 for a true 10). Residual rms 0.097 with two conformers, 0.065 with
  four.
- MET, 1.3 A, qfit transformer: two neighbours in chi2 for one conformer
  (0.116 -> 0.103).
- HIS, 1.3 A, CCTBX: a ring and its near flip (0.204 -> 0.182). This is the
  failure of `test_qfit_protein_rebuilt_tripeptide_his`.

## Which of the two candidates, and why

The owner named two directions: build the side chain up so that the first
stage is not scored against atoms it has not placed, or a selection criterion
that takes the noise level into account. The evidence is for the criterion:

- CYS has one chi angle. Every atom is placed in its only sampling stage, so
  there is nothing left to build up, and it over-splits the most (4
  conformers, both transformers). MET with the qfit transformer splits in
  chi2 and again in the final stage where the whole side chain is present.
  A build-up change cannot reach either.
- Re-scoring the MIQP solutions recorded in every stage of all 34 jobs with a
  noise term showed that one value corrects all three and changes no other
  final result; the real runs confirm it (table below).
- HIS is the one case where the first stage does misplace an atom (chi1 -57
  degrees for the true -65 with CCTBX, because the target at CG contains the
  ring). The criterion makes it return the two rotamers at the resolution of
  its test, but the misplacement is still there; see "What is not fixed".

## What changed

1. **Noise level in the BIC** (`_BaseQFit._get_bic`, option
   `--bic-noise-level`, default 0.15 e/A^3; `QFitOptions.bic_noise_level`).
   BIC = n log(RSS/n) + k log n becomes n log(RSS/n + sigma^2) + k log n
   (per grid point, before the voxel volume): the variance of the map error
   is added to the mean squared residual, so an improvement below that level
   does not pay for another conformer. With 0 the old criterion is back. It
   applies wherever the BIC is used (every sampling stage of a residue; a
   ligand with `--ligand_bic`); it is set to 0 for cryo-EM, whose maps are
   not in e/A^3.
2. **Conformer densities of the CCTBX transformer on the part of the box
   that holds the conformers** (`Transformer.get_conformers_local_densities`,
   used by `_convert`). The cost of a density is the two FFTs that apply the
   resolution limits. They ran on the whole box cut out for the residue plus
   the margin (100 x 100 x 90 points for ASN64 of 1G8A); they now run on the
   points within the mask radius of the conformers plus the same margin
   (60 x 60 x 54). `get_conformers_densities`, `density()` and maps of the
   whole unit cell are unchanged.

No existing test expectation changed in this run. New tests:
`tests/unit/test_qfit_bic.py` (the formula; one peak between two candidates
gives 2 conformers without the noise level and 1 with it; two real peaks
stay; the CYS residue job returns exactly two conformers at B within 3 of 10
with both transformers, which fails on the branch of pull request 34) and two
tests of the local densities in `tests/unit/test_xtal_transformer.py`.

## Why 0.15 e/A^3

- Synthetic data, residue job of all 17 cases with both transformers at five
  levels (`selection_noise_level.csv`). Cases with exactly two conformers:

  | noise level | 0 | 0.1 | 0.15 | 0.2 | 0.3 |
  |---|---|---|---|---|---|
  | two conformers, of 34 | 30 | 33 | 34 | 34 | 31 |

  At 0.1 HIS with CCTBX still has three. At 0.3 a true conformer is lost in
  ASP (qfit) and TRP (both transformers), in the first stage where only CB
  and CG are scored. So the value has to be between 0.1 and 0.3; the window
  is not wide.
- Real data: in the 36 BIC decisions of the 11 benchmark residues of 1G8A
  (qfit transformer) the chosen solutions have a residual of 0.17 to 0.70
  e/A^3 rms, median 0.36. Re-scored without the noise term, 1 of the 36
  would differ. 0.15 is below what a real map leaves and above what the
  sampling grid leaves on calculated data.

It is a fixed number, not an estimate from the data. An estimate would need
the error of the map, which a 2mFo-DFc MTZ file does not carry.

## Synthetic data with known truth (`selection_synthetic.csv`)

`qfit_protein` on the 17 cases, truth two conformers at occupancy 0.5 and one
B (10 A^2; 8 for GLU and the serine monomer).

| | cases with other than 2 conformers, before | after |
|---|---|---|
| cctbx | CYS (4), HIS (3) | none |
| qfit | CYS (4), MET (3) | none |

| case | before: occupancies / B | after: occupancies / B |
|---|---|---|
| CYS cctbx | 0.26 0.23 0.20 0.31 / 16.9 4.5 2.5 22.5 | 0.51 0.49 / 10 10 |
| CYS qfit | 0.21 0.29 0.29 0.21 / 10 | 0.51 0.49 / 10 10 |
| HIS cctbx | 0.23 0.26 0.51 / 9 6.5 8.1 | 0.49 0.51 / 9 8.1 |
| MET qfit | 0.21 0.50 0.29 / 10 | 0.50 0.50 / 10 10 |

Of the other 30 results, 25 are identical to before. GLN, GLU, ILE, PHE and
TRP with CCTBX keep their two conformers with occupancies within 0.02, B
within 1.6 A^2 and chi angles within 6 degrees of before (the densities now
come from the smaller FFT grid). Over all 34 after: occupancies 0.47 to
0.53; B with CCTBX 5.0 to 11.7 for a true 10 and 6.5 to 7.8 for a true 8;
map CC of the output model at least 0.993 in every case whose test is not
skipped. PHE with CCTBX has the two conformers with one ring flipped
relative to the truth, before and after (its test is skipped for that
reason).

## Real data (`selection_real_data.csv`)

**1G8A, residue stage of the benchmark, 11 residues, one after another.**

| | conformers in total | run time (s) |
|---|---|---|
| cctbx before | 21 | 2951 |
| cctbx after | 18 | 2558 |
| qfit before | 20 | 394 |
| qfit after | 18 | 397 |

(`main` had 16 with both transformers, from the report in part 2.)
Residues that change: with CCTBX ILE62 3 -> 2 (occupancies 0.50 0.50; B 2.4
and 11.4 for an input B of 7.5, so the sharp and broad pair is still
selected there) and ARG109 3 -> 1 (the one at B 7.4 against an input B of
22.5 is gone; now 26.3); with qfit GLY65 3 -> 2 and ASN68 2 -> 1 (the 0.20
conformer). The other residues have the same conformers and occupancies as
before, within 0.01. Whether fewer is better here cannot be told without
refinement, which this job does not run.

**3NM0 ligand** (`-nc 100`): three conformers before and after with both
transformers (cctbx 0.55 0.20 0.25 -> 0.54 0.20 0.26; qfit 0.53 0.27 0.20
unchanged), 31 -> 32 s and 45 -> 46 s. `qfit_ligand` does not select by BIC
unless `--ligand_bic` is given, so the noise level does not act on it.

## Run time of the CCTBX transformer

- Per conformer density (`density_timing.csv`, 50 conformers of three 1G8A
  residues): 11.8 to 13.9 ms on the whole box, 3.2 to 3.9 ms on the part.
  The two differ by 0.002 to 0.006 e/A^3 rms (0.035 at the worst grid point,
  where the density reaches 8.5): what comes back in through the faces of
  the two periodic grids. Against a 40 A margin (ASN64 and ARG109) the
  whole box is off by 0.001 to 0.002 rms and the part by 0.002 to 0.004.
- ASN64 alone, profiled: 126.5 -> 94.8 s, of which `_convert` (the
  densities) 17.0 -> 3.6 s. The rest is the QP and MIQP solvers.
- The 11 residues: 2951 -> 2558 s (13% less). The total is dominated by the
  MIQP solver on three residues (LYS67 793 -> 894 s, PHE69 593 -> 671 s,
  TRP97 537 -> 328 s), which this run did not change and whose time varies
  with the machine load. So the density part is no longer what makes CCTBX
  slow; the MIQP on the sharper problem is. The earlier report measured
  729 s for `main` on the same stage (another day, another load), so CCTBX
  remains several times slower than it was on `main`.

## What is not fixed

- **HIS away from the resolution of its test**
  (`selection_his_resolution.csv`). Two rotamers found:

  | d_min (A) | 1.2 | 1.25 | 1.3 | 1.35 | 1.4 | 1.5 |
  |---|---|---|---|---|---|---|
  | cctbx before | no (3) | yes | no (3) | yes | yes | no (1) |
  | cctbx after | no (3) | yes | yes | yes | yes | no (1) |
  | qfit before | yes | yes | yes | no (3) | yes | yes |
  | qfit after | yes | yes | yes | yes | yes | yes |

  At 1.2 A with CCTBX the first stage puts chi1 at 70 degrees for the true
  62 and the ring is again fitted twice (0.23 + 0.27); at 1.5 A it selects
  the ends of the sampling window and the residue comes back unchanged.
  Both are the first-stage misplacement described in part 2, they are the
  same before and after, and `main` passes all six. This is where a build-up
  change would act; it was not attempted in this run.
- ILE62 of 1G8A with CCTBX keeps a sharp and a broad conformer (B 2.4 and
  11.4). The B-factor factors multiply from stage to stage (0.5 x 0.5 ...),
  which the noise level does not limit when the residual is at real-data
  level.

## Reproduce

`selection_report.py`; see its docstring. Each measuring subcommand is run
once per build with output named `before-...json` or `after-...json`, then
`report`.

# Part 2: density, neighbour subtraction and box limit (pull request 34)

Status at the end of that run: one test that passes on `main` still failed
(`test_qfit_protein_rebuilt_tripeptide_his`), and on real data the CCTBX
transformer was about 4 times slower and returned more conformers. The owner
answered the decisions listed at the end on 2026-12-17; part 1 above is the
result.

"before" is `origin/main` at fee56d3, "after" is this branch. Everything was
measured locally; the gate was not requested.

## What changed

1. **Model density of the CCTBX transformer** (`xtal/transformer.py`, from the
   earlier run). `sampled_model_density` is only the first step of the CCTBX
   FFT structure-factor calculation. The branch finishes it: FFT, remove the
   extra B-factor of the sampling (`d_min²` Å²), keep the coefficients in the
   resolution range, transform back; symmetry copies for maps of the whole
   cell; boxes cut out of the map are extended before the FFT.
2. **Neighbour density is subtracted as it is** (`_subtract_transformer` in
   `qfit.py`, owner decision of 2026-12-17). It used to be raised to the bulk
   solvent level (0.3 e/Å³) first, which took 0.3 off the target wherever the
   neighbours do not reach, including on the residue being fitted. Both
   transformers.
3. **Low-resolution limit on a box** (`_get_fourier_filter`, new in this run;
   this is why `ser_basic_box` failed). The limit removed every Fourier term
   of the box with d > d_max. The map lacks only the reflections beyond d_max;
   below the crystal's first reflection it lacks nothing but F(000), which the
   map scaling restores, and in a box those terms hold the slowly varying part
   of every atom. They are now kept; only the range between the first
   reflection and d_max is removed. In the 6 Å cell of `ser_basic_box` (data
   from 6 Å) the old limit put the model density of the box 0.36 e/Å³ below
   the density of the same atoms in the full cell; now 0.002 on average (0.14
at the worst grid point, from the copies in neighbouring cells). With
   ordinary cells the effect is negligible, and the density comparison below
   is unchanged to the last digit.
4. Test expectations, as allowed: the three scaler tests that pin `S` and `k`
   of the old CCTBX density (same tolerances), and `solver_zxi`, whose
   occupancy range [0.47, 0.5) is now [0.49, 0.51] (truth 0.5; measured
   0.4965 to 0.5029 for both transformers after QP and MIQP).

New tests: `tests/unit/test_qfit_subtract.py` (what is subtracted is the
neighbour density, both transformers; fails on `main`) and two tests of the
box limit in `tests/unit/test_xtal_transformer.py` (the first fails without
change 3), next to the density tests of the earlier run.

## Density against the fmodel map (`density_vs_fmodel_map.csv`, `.png`)

GNNAFNS peptide declared P1, grid points within 0.5 + d_min/3 Å of an atom.
Re-measured with the final code: identical to the earlier run.

| d_min (Å) | CC before | CC after | CC qfit transformer |
|---|---|---|---|
| 1.0 | 0.9968 | 1.0000 | 0.9998 |
| 1.5 | 0.9575 | 1.0000 | 0.9987 |
| 2.0 | 0.9084 | 0.9999 | 0.9939 |
| 2.5 | 0.8302 | 1.0000 | 0.9892 |
| 3.0 | 0.7818 | 0.9996 | 0.9814 |

Whole map with symmetry (`density_full_cell_symmetry.csv`): CC 0.661 → 1.000
(P 1 21 1), 0.271 → 1.000 (P 63 2 2).

## Synthetic data with known truth

17 cases: the A-X-A tripeptides of `test_qfit_protein_synth.py` at the
resolution of their test, and the serine monomer in a 6 Å cell. Truth is two
conformers at occupancy 0.5 with one B-factor (10 Å²; 8 for GLU and the
serine monomer).

**The two true conformers given to the residue job**
(`synthetic_true_conformers.csv`): QP occupancies and residual at the true
B, and the B with the lowest residual in a scan.

| | occupancy at true B, mean (range) | median residual | target against true model, mean intercept (e/Å³) | cases where the best B is the true B |
|---|---|---|---|---|
| cctbx before | 0.360 (0.280 to 0.413) | 110.3 | −0.42 | 0 of 17 |
| cctbx after | 0.475 (0.451 to 0.505) | 11.5 | −0.13 | 3 of 17 |
| qfit before | 0.387 (0.327 to 0.506) | 53.5 | −0.39 | n/a |
| qfit after | 0.479 (0.452 to 0.505) | 12.6 | −0.10 | n/a |

(B has no effect on the density of the qfit transformer.) The best B of the
CCTBX transformer is on average 0.85 of the true B before and after: the
remaining offset comes from the conformer densities, which are still raised
to 0.3 e/Å³ in `_convert` while this data has no solvent.

**Output of `qfit_protein`** (`synthetic_output_models.csv`):

| | mean B − true B (Å²) | cases with other than 2 conformers | median map CC |
|---|---|---|---|
| cctbx before | −1.64 | TRP (1) | 0.9971 |
| cctbx after | −0.89 | CYS (4), HIS (3) | 0.9976 |
| qfit before | +0.04 | none | 0.9990 |
| qfit after | +0.04 | CYS (4), MET (3) | 0.9989 |

- Serine monomer, CCTBX: B 11.3 and 10.1 → 7.8 and 7.8 (truth 8), map CC
  0.9946 → 0.9980.
- TRP at 1.5 Å, CCTBX (its test is skipped): one conformer, CC 0.921 → two
  conformers at 0.50 and 0.50, CC 0.988.
- **More conformers.** CYS goes from 2 conformers (0.50, 0.50) to 4 with both
  transformers (CCTBX: chi1 58° and 64° for the true 62°, −63° and −69° for the
  true −65°; occupancies 0.26 + 0.23 and 0.20 + 0.31). Its test passes because
  it compares rotamers, not the number of conformers. The sampling grid does
  not contain the true angle; with the residual ten times lower, two
  neighbours of the truth fit measurably better than one and the BIC, which
  depends on the ratio of residuals, accepts them. On noise-free data nothing
  limits that.

## Why `rebuilt_tripeptide_his` fails

HIS at 1.3 Å returns three conformers: one for the true (62°, 80°) at 0.51,
and two for the true (−65°, 80°), at chi2 70° (0.26) and −80° (0.23), a ring
and its near flip. The test expects two rotamers.

- The first sampling stage places CG while the ring is not yet built. The
  target there contains the ring atoms on both sides of CG, and the stage
  selects chi1 = −57° (truth −65°; `main` selects −58.6°). Given the true
  backbone and only the candidates' own mask, the pair (−63°, 64°) scores best
  (residual 8.4, against 11.2 for (−57°, 58°)), so the loss happens in the QP
  over all 500
  candidates, which keeps the ones that bracket the truth and drops the
  nearest.
- With chi1 8° off, no single chi2 fits the ring. Two orientations give a
  residual 1.25 times lower than one (5.15 → 4.13), more than the 1.17 the BIC
  needs for a third conformer at this number of grid points.
- `main` makes a similar chi1 error and keeps two conformers only because its
  residual is dominated by the density and offset errors (140 against 48 here
  for the final solution), so no extra conformer pays.
- It is not the remaining conformer clamp alone: with that clamp switched off
  (experiment, not committed) the true conformers fit with residual 0.25 and
  occupancies 0.494 and 0.495 at B = 10, yet the run still returns three or
  four conformers at 1.2, 1.3 and 1.35 Å (two at 1.25, 1.4 and 1.5 Å). Nor is
  it the sampling window missing the library rotamer: with a window of −6°,
  0°, +6° the first stage still selects −59°.
- Over resolutions (same model): `main` returns the two rotamers at 1.2,
  1.25, 1.3, 1.35, 1.4 and 1.5 Å; the branch at 1.35 and 1.4 Å only. At
  1.5 Å the branch's first stage selects the ends of the sampling window
  (chi1 76° and −51°), every chi2 then clashes, and the residue is returned
  unchanged (map CC 0.935). That one does go away with the conformer clamp
  off.

So the test cannot be made to pass by correcting the density or the target.
It needs a change to how conformers are selected (the staged build-up, or a
selection criterion that knows the noise level), or a decision that the
expectation of this test changes.

## Real data

**Map scaling** (`real_data_scaling.csv`, radius 0.5 + d_min/3). The qfit
transformer is unchanged; the CCTBX transformer now agrees with it.

| data | S cctbx before → after (qfit) | k cctbx before → after (qfit) |
|---|---|---|
| 3NM0 | 0.1860 → 0.1913 (0.1917) | 0.4638 → 0.4852 (0.4843) |
| 5C40 | 0.3287 → 0.3276 (0.3228) | 0.4181 → 0.4812 (0.4883) |
| 5AGK | 0.1772 → 0.1810 (0.1748) | 0.4419 → 0.4633 (0.4615) |
| 4MS6 | 0.2788 → 0.2802 (0.2804) | 0.4296 → 0.4759 (0.4774) |
| 1G8A | 0.4717 → 0.4943 (0.4971) | 0.4705 → 0.4949 (0.4873) |

**1G8A, residue stage of the benchmark, 11 residues**
(`real_data_output_models.csv`):

| | conformers in total | occupancy sum per residue | B of the conformers relative to the input B |
|---|---|---|---|
| cctbx before | 16 | 0.81 to 1.00 | 1.05 to 1.95, median 1.30 |
| cctbx after | 21 | 1.00 in all | 0.33 to 1.69, median 0.97 |
| qfit before | 16 | 0.75 to 0.92 | 1 (not sampled) |
| qfit after | 20 | 0.88 to 1.00 | 1 (not sampled) |

Occupancies now add up to 1, as expected once the offset is gone, and the
B-factors chosen with CCTBX are no longer systematically above those of the
refined input model, but they spread more widely. Residues
that gain conformers: ILE62 (2 → 3), MET63 (2 → 3), ASN68 (1 → 2) and ARG109
(1 → 3, one of them at B 7.4 against an input B of 22.5) with CCTBX; ASN64,
GLY65 (1 → 3, backbone only) and LYS67 with qfit. Whether these are better
models cannot be told without refinement, which this job does not run.

**Ligands**: 3NM0 (`-nc 100`, as in its test) goes from 2 conformers
(0.27, 0.20) to 3 (0.54, 0.20, 0.26) with CCTBX and from (0.29, 0.20) to
(0.53, 0.27, 0.20) with qfit. 5C40 and 5AGK do not run to a ligand model with
either build or transformer ("failed to produce any valid conformers" or "No
matching found"), so they show nothing about this change.

**Run time** (`real_data_timing.csv`; from the same runs, taken while other
jobs were running, so indicative only): 1G8A residue stage 729 s → 2932 s
with CCTBX, 408 s → 404 s with qfit. Profile of ASN64 alone on a quieter
machine: 23.7 s → 99.1 s, of which MIQP 15.3 s → 76.4 s (same 15 solves,
harder problems) and conformer densities 0.8 s → 15.1 s (0.8 ms → 14 ms
each: the FFT on the extended box). LYS67 took 57 s → 831 s, most of it in
the MIQP solver.

## Also found

- The qfit transformer has the same low-resolution problem as change 3 (it
  integrates each atom from `smin`). It only shows in the 6 Å cell: with the
  true conformers of the serine monomer the residual goes 13.6 → 87.6 now
  that the old offset no longer hides it; the output model is unchanged.
  Not touched here.
- When `qfit_ligand` logs "No matching found" it can still write a
  `multiconformer_ligand_only.pdb`, which then holds protein residues, not
  the ligand (5AGK with both builds).

## Decisions needed

1. `rebuilt_tripeptide_his`: accept that its expectation changes (the result
   is the true pair plus a near flip of one ring), or keep it failing until
   conformer selection is changed.
2. Whether the extra conformers on 1G8A and 3NM0 (and the wider spread of
   B-factors with CCTBX) are acceptable without a refinement comparison.
3. The cost: about 4 times slower with the CCTBX transformer. The density
   part can probably be reduced (smaller FFT box); the MIQP part comes with
   the sharper problem.
4. Whether the conformer densities should still be raised to the bulk solvent
   level in `_convert`. It is what keeps the target 0.13 e/Å³ below the true
   model on solvent-free synthetic data, and with the neighbours no longer
   clamped it is also inconsistent where the mask reaches into a neighbour.

## Reproduce

`density_report.py` (density against fmodel) and `fit_report.py` (everything
else) each measure the build they are run with; see their docstrings. Run
once per build, then `report`.
