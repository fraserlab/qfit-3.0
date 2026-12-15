# Issue 22: CCTBX density summation does not reproduce the map

**Status: not merged, needs a decision.** The model density is fixed on this
branch and reproduces `phenix.fmodel` maps, but with the correct density 14
end-to-end tests that pass on `main` fail, because of how qFit subtracts the
bulk-solvent level from the target (below). "before" is `origin/main` at
bcb37a7, "after" is this branch.

## What was wrong with the density

`Transformer.get_density` calls `cctbx.xray.sampled_model_density`, the first
step of the CCTBX FFT structure-factor calculation, and uses its output as the
model density. Three things that the full calculation does were missing:

1. **An extra B-factor was left in.** The sampling adds `u_extra` to every atom
   so that the density can be put on the FFT grid without aliasing; the
   structure factors are multiplied by `exp(2π² u_extra d*²)` afterwards. With
   the arguments qFit passed, the extra B is `d_min²` Å² (2.25 Å² at 1.5 Å,
   9 Å² at 3 Å), and it was never removed.
2. **No resolution limit.** The map is a Fourier series cut at `d_min`; the
   model density was the un-truncated sum of Gaussians (`smax`/`smin`, which
   `qfit.py` passes, were ignored). This is the larger effect. The extra B of
   (1) partly hid it: without (1) alone the agreement is worse (CC 0.71 instead
   of 0.83 at 2.5 Å).
3. **No symmetry copies in a map of the whole unit cell** (X-ray only; done for
   cryo-EM). This matters for the map scaling, which runs on the whole cell.

The branch finishes the calculation: FFT of the sampled density, remove
`u_extra`, keep the coefficients inside the resolution range (and the constant
term, so the density stays absolute), transform back. A box cut out of the map
is extended by max(8 Å, 4 d_min) before the FFT so that series-termination
ripples do not wrap around. Full-cell maps get the symmetry copies.

## Density against the fmodel map (`density_vs_fmodel_map.csv`, `.png`)

GNNAFNS peptide declared P1, grid points within 0.5 + d_min/3 Å of an atom.

| d_min (Å) | CC before | CC after | CC qfit transformer | RSR before | RSR after |
|---|---|---|---|---|---|
| 1.0 | 0.9968 | 1.0000 | 0.9998 | 0.038 | 0.002 |
| 1.5 | 0.9575 | 1.0000 | 0.9987 | 0.131 | 0.003 |
| 1.8 | 0.9359 | 0.9999 | 0.9974 | 0.163 | 0.006 |
| 2.0 | 0.9084 | 0.9999 | 0.9939 | 0.193 | 0.006 |
| 2.5 | 0.8302 | 1.0000 | 0.9892 | 0.270 | 0.002 |
| 3.0 | 0.7818 | 0.9996 | 0.9814 | 0.314 | 0.015 |

Whole map with symmetry (`density_full_cell_symmetry.csv`): CC 0.661 → 1.000
(P 1 21 1), 0.271 → 1.000 (P 63 2 2). One residue on a box cut out of the map
against the same residue in the full cell (`density_extracted_box.csv`): CC
1.0000, 0.9999, 0.9987 at 1.0, 1.8, 3.0 Å.

Map scaling (`scaling_before_after.csv`, radius 0.5 + d_min/3): the CCTBX
transformer now gives nearly what the qFit transformer gives.

| data | S before → after (qfit) | k before → after (qfit) |
|---|---|---|
| 3NM0 | 0.1860 → 0.1913 (0.1917) | 0.4638 → 0.4852 (0.4843) |
| 5C40 | 0.3286 → 0.3276 (0.3228) | 0.4183 → 0.4815 (0.4883) |

Cost: the first 7 residues of the 1G8A benchmark took 98.6 s before and 99.5 s
with the FFT, same conformer counts (measured before the box extension was
added, which roughly doubles the time of one density; not re-measured).

Reproduce: `python density_report.py measure <root> out.json` once per build,
then `python density_report.py report before.json after.json .`

## Why it cannot merge as it is

Full suite (`pytest tests -m "not perf" -n 4`), run locally. The branch row
was measured before the box extension was added; with it, the six of these
tests that were re-run fail the same way. The gate was not requested.

| build | failed | which |
|---|---|---|
| `main` | 0 | |
| this branch | 14 | 13 `test_qfit_protein_synth` (output-model CC 0.961-0.988, limit 0.99), `test_qfit_ligand_solver_zxi` |
| this branch, neighbour density not clamped (experiment, not committed) | 3 | `ser_basic_box` (CC 0.988), `rebuilt_tripeptide_his` (one rotamer missing), `solver_zxi` |

In the 13 protein tests qFit finds the right conformers but picks B = 4.5-5 Å²
where the truth is 10. Cause, shown for the CYS tripeptide at 1.5 Å with the
two true conformers (least squares of target on the two conformer densities):

| | B with lowest residual | occupancies at B = 10 | residual at B = 10 |
|---|---|---|---|
| `main` | 10 | 0.40, 0.40 | 24.5 |
| this branch | 5 | 0.41, 0.40 | 13.4 |
| this branch, no bulk-solvent clamp at all | 10 | 0.50, 0.50 | 0.05 |

`_subtract_transformer` subtracts `max(neighbour density, bulk_solvent_level)`
from the map, so 0.3 e/Å³ is taken off the target wherever the neighbours do
not reach, including on the residue being fitted (target ≈ 0.96 × model − 0.25;
the qFit transformer shows the same offset, 0.95 and −0.23). A constant offset
is fitted best by a sharper atom at lower occupancy. The old density, too
smooth in one way and too sharp in another, happened to have its minimum at the
right B; the tests' resolutions were tuned to it. With the qFit transformer
the question does not arise because the B-factors passed to
`get_conformers_densities` have no effect there.

`test_qfit_ligand_solver_zxi` requires both occupancies in [0.47, 0.5) where
the truth is 0.5. It now gets 0.493 and 0.503 (0.486 and 0.487 before); the
qFit transformer gives 0.499 and 0.501 once the neighbour clamp is off. It can
only pass while the estimate is biased low.

Three scaler tests pin S and k of the old density; the branch updates the
numbers (same tolerances) to what the corrected density gives; for the
tripeptide and 3NM0 these now agree with the qFit-transformer values pinned in
the same file.

## Decision needed

Whether, and how, to change the bulk-solvent treatment in `qfit.py` together
with the density: not clamping the neighbour density is the consistent choice
(the conformer densities keep their clamp, i.e. solvent where a conformer is
not), it changes the target of every residue by up to 0.3 e/Å³ for both
transformers, and it needs validation on real data that this job cannot
provide. With it, the three remaining tests need their own look, and the
upper bound in `solver_zxi` has to move.
