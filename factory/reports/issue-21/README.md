# Issue 21: complete maps were re-expanded to P1 by default

Synthetic crystals: the 7-residue peptide `tests/data/GNNAFNS_single.pdb`
(single conformer) in a general position of twelve cells in ten space groups.
The map is the model's own structure factors at 1.5 Å (`phenix.fmodel`), so it
covers the unit cell and the correct answer is known: the model fits it and
has no alternate conformers. The maps of three ligand test data sets
(`tests/qfit_ligand_test`) are included as real examples.

"before" is `origin/main` at 23cb070, "after" is this change. Default options
(`--transformer qfit`, neither `--expand-to-p1` nor `--no-expand-to-p1`).

## Map before and after re-expansion (`reexpansion_before_after.csv`)

`python reexpansion_report.py <repository root> <before|after> out.json`, once
per build.

- "CC re-expanded": correlation of the map from the coefficients with its copy
  after `canonical_unit_cell(expand_to_p1=True)`. Same in both builds; it
  shows which grids the expansion damages.
- "CC default map": correlation of the map from the coefficients with the map
  `load_and_scale_map` returns by default.
- S, k: scaling of that default map against the model. "CC model": correlation
  of the model map with it inside the scaling mask.

| case | space group | grid (z,y,x) | CC re-expanded | CC default map, before → after | S | k | CC model |
|---|---|---|---|---|---|---|---|
| P 1 | P 1 | 80x70x58 | 1.0000 | 1.0000 → 1.0000 | 0.1783 → 0.1783 | 0.0210 → 0.0210 | 0.9999 → 0.9999 |
| P 1 21 1 | P 1 21 1 | 79x68x58 | 1.0000 | 1.0000 → 1.0000 | 0.2552 → 0.2552 | 0.0407 → 0.0407 | 0.9999 → 0.9999 |
| C 1 2 1 | C 1 2 1 | 79x68x104 | 1.0000 | 1.0000 → 1.0000 | 0.2672 → 0.2672 | 0.0448 → 0.0448 | 0.9999 → 0.9999 |
| P 21 21 2 | P 21 21 2 | 59x80x70 | 1.0000 | 1.0000 → 1.0000 | 0.3507 → 0.3507 | 0.0802 → 0.0802 | 0.9999 → 0.9999 |
| P 21 21 21 | P 21 21 21 | 80x70x58 | 1.0000 | 1.0000 → 1.0000 | 0.3503 → 0.3503 | 0.0793 → 0.0793 | 0.9999 → 0.9999 |
| **P 21 21 21 (b)** | P 21 21 21 | 85x72x62 | **0.9716** | 0.9716 → 1.0000 | 0.2766 → 0.3254 | 0.3155 → 0.0681 | 0.8972 → 0.9999 |
| P 41 21 2 | P 41 21 2 | 118x80x80 | 1.0000 | 1.0000 → 1.0000 | 0.3270 → 0.3270 | 0.0698 → 0.0698 | 0.9999 → 0.9999 |
| P 43 21 2 | P 43 21 2 | 120x84x84 | 1.0000 | 1.0000 → 1.0000 | 0.3104 → 0.3104 | 0.0631 → 0.0631 | 0.9999 → 0.9999 |
| **P 31 2 1** | P 31 2 1 | 104x89x88 | **0.9076** | 0.9076 → 1.0000 | 0.1626 → 0.2593 | 0.7766 → 0.1967 | 0.6831 → 0.9470 |
| **P 32 2 1** | P 32 2 1 | 108x91x90 | **0.9057** | 0.9057 → 1.0000 | 0.1523 → 0.2450 | 0.7808 → 0.1870 | 0.6775 → 0.9457 |
| P 61 | P 61 | 104x94x94 | 1.0000 | 1.0000 → 1.0000 | 0.2677 → 0.2677 | 0.0481 → 0.0481 | 0.9999 → 0.9999 |
| P 63 | P 63 | 80x96x96 | 1.0000 | 1.0000 → 1.0000 | 0.2925 → 0.2925 | 0.0549 → 0.0549 | 1.0000 → 1.0000 |
| 3NM0 (real) | P 21 21 21 | 362x244x114 | 1.0000 | 1.0000 → 1.0000 | 0.1917 → 0.1917 | 0.4843 → 0.4843 | 0.9114 → 0.9114 |
| 5C40 (real) | P 1 21 1 | 246x192x122 | 1.0000 | 1.0000 → 1.0000 | 0.3113 → 0.3113 | 0.4907 → 0.4907 | 0.9092 → 0.9092 |
| 5AGK (real) | P 21 21 21 | 328x221x102 | 1.0000 | 1.0000 → 1.0000 | 0.1744 → 0.1744 | 0.4612 → 0.4612 | 0.8850 → 0.8850 |

Three of the fifteen maps are damaged by the re-expansion (bold); in those,
essentially every voxel changes (fraction 1.00 in the CSV). Whether a map is
affected depends on the grid as well as the space group: the two P 21 21 21
crystals differ only in cell lengths, and the damaged one has an odd number of
grid points (85) along an axis with a half-cell translation. After the change
the default map equals the map from the coefficients in every case, and the
twelve undamaged cases scale exactly as before.

The trigonal cases still reach only CC model 0.95 after the change, against
0.9999 elsewhere. That is not caused by the expansion (the map is now
untouched) and is not addressed here.

## qfit_protein end to end (`qfit_protein_before_after.csv`)

`qfit_protein <case>.mtz <case>.pdb --label FWT,PHIFWT -p 2`, one run per
case and build, default options otherwise.

| case | S / k in qfit.log, before → after | multiconformer residues (of 7) | conformers |
|---|---|---|---|
| P 21 21 21 (undamaged grid) | 0.34 / 0.10 → 0.34 / 0.10 | 0 → 0 | 7 → 7 |
| P 21 21 21 (b) | 0.27 / 0.33 → 0.32 / 0.09 | 1 → 0 | 8 → 7 |
| P 31 2 1 | 0.16 / 0.78 → 0.26 / 0.20 | 4 → 0 | 11 → 7 |

For the undamaged crystal the output model is byte-identical before and
after. For the damaged ones qFit no longer builds alternate conformers into
a map made from a single-conformer model.

## Not changed

`--expand-to-p1` still runs the same expansion, and maps that do not cover the
unit cell (for example a CCP4 map of the asymmetric unit) still go through it,
so the truncation in `extend_to_p1` (`src/_extensions.c`) can still shift
density in those two cases.
