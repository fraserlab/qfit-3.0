# Issue 5: map values in TestVolumeXmapIO changed with cctbx 2026.11

`probe_cctbx.py` imports only cctbx. It runs `phenix.fmodel` on
`tests/data/phe113_fake_uc.pdb` with the arguments of
`qfit.utils.mock_utils.create_fmodel`, FFTs the coefficients, sigma-scales and
prints the grid values the three tests assert on. It was run in one conda
environment per cctbx-base version (conda-forge), and in the `qfit`
environment (last row of the CSV).

`map_values_by_cctbx_version.csv` columns: `sigma_i_j_k` is the sigma-scaled
map from the MTZ at grid point (i, j, k); `sigma_17_11_6` is the corner of the
region extracted in `test_xmap_from_mtz_protein`; `mtz2map_*` are values of
the boxed map written by `mmtbx.command_line.mtz2map`.

Result: with the default FFT structure factors, cctbx 2025.6 and 2026.6 to
2026.10 give the values the tests expected, and 2026.11 gives the values in
the issue, with either numpy 1.26.4 / Python 3.12 or numpy 2.5.5 / Python
3.14. With `structure_factors_accuracy.algorithm=direct` all versions give the
same values.

The change in cctbx 2026.11 is in `cctbx/xray/sampling_base.h`: the exp()
table used when sampling the model density for FFT structure factors returns
a linearly interpolated value instead of the nearest table entry. The default
bulk-solvent mask radii also changed in 2026.11, but `phenix.fmodel` applies
no bulk solvent by default (`k_sol=0`), so that does not affect these tests.
