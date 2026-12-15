# Issue 20: non-standard space-group settings

One synthetic crystal, written in two settings: the 7-residue peptide
`tests/data/GNNAFNS_single.pdb` (single conformer) in P 2 21 21 with cell
22 x 26 x 30 Å, and the same crystal in the standard setting P 21 21 2
(axes a,b,c -> b,c,a; cell 26 x 30 x 22 Å). The map is the model's own
structure factors at 1.5 Å (`phenix.fmodel`), so the correct answer is known:
the two settings must scale alike, and the model has no alternate conformers.

"before" is `origin/main` at 3866f5b, "after" is this change.

## Map scaling (`scaling_before_after.csv`)

`python scaling_report.py <repository root> <before|after> out.json`, once per
build. It loads and scales the map the way `load_and_scale_map` does.

| code | input setting | transformer | setting of model map | S | k | CC model map vs map, in mask |
|---|---|---|---|---|---|---|
| before | P 2 21 21 | qfit (default) | P 21 21 2 | 0.0636 | 1.4217 | 0.2148 |
| before | P 21 21 2 | qfit (default) | P 21 21 2 | 0.3504 | 0.0792 | 0.9999 |
| after | P 2 21 21 | qfit (default) | P 2 21 21 | 0.3503 | 0.0793 | 0.9999 |
| after | P 21 21 2 | qfit (default) | P 21 21 2 | 0.3504 | 0.0792 | 0.9999 |

With `--transformer cctbx` the scaling was already right (S 0.3993, k -0.2532,
CC 0.9525 in all four cases): that transformer takes the symmetry from the
structure, not from the model map. Its model map still carried the wrong
space-group label before the change.

## qfit_protein end to end (`qfit_protein_before_after.csv`)

`qfit_protein <setting>.mtz <setting>.pdb --label FWT,PHIFWT -p 2`, one run
per case, default options otherwise.

| code | input setting | S / k in qfit.log | multiconformer residues (of 7) | conformers |
|---|---|---|---|---|
| before | P 2 21 21 | 0.06 / 1.41 | 6 | 13 |
| before | P 21 21 2 | 0.34 / 0.10 | 0 | 7 |
| after | P 2 21 21 | 0.34 / 0.10 | 0 | 7 |
| after | P 21 21 2 | 0.34 / 0.10 | 0 | 7 |

Not covered: the structures named in the issue (5GYB, 5GYC) are not in the
repository and were not run.
