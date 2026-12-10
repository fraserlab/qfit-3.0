"""Pure-cctbx probe for issue #5 (no qFit import).

Runs phenix.fmodel on tests/data/phe113_fake_uc.pdb exactly as
qfit.utils.mock_utils.create_fmodel does, FFTs the coefficients with cctbx,
sigma-scales, and prints the grid values the unit tests assert on.

With algorithm=direct the structure factors are computed by direct summation
instead of the FFT approximation, which removes the version dependence.

Usage: python probe_cctbx.py <pdb> [fft|direct]
"""
import json
import sys
import tempfile

import numpy as np
from cctbx import maptbx
from iotbx.file_reader import any_file
from libtbx.utils import null_out
import libtbx.version


def run_fmodel(pdb, mtz_out, algorithm):
    args = [
        pdb,
        "r_free_flags_fraction=0.1",
        "output.label=FWT",
        f"output.file_name={mtz_out}",
        "high_resolution=1.39",
    ]
    if algorithm != "fft":
        args.append(f"structure_factors_accuracy.algorithm={algorithm}")
    try:
        from mmtbx.command_line import fmodel

        if not hasattr(fmodel, "run"):
            raise ImportError
        fmodel.run(args=args, log=null_out())
    except ImportError:
        from iotbx.cli_parser import run_program
        from mmtbx.programs import fmodel as fmodel_program

        run_program(program_class=fmodel_program.Program, args=args, logger=null_out())


def run_mtz2map(mtz, pdb):
    """Same call as test_ccp4_map_io_with_offset; returns the boxed map."""
    import os.path as op

    import iotbx.ccp4_map
    from mmtbx.command_line import mtz2map

    tmp_dir = tempfile.mkdtemp("ccp4-map")
    args = [
        mtz,
        pdb,
        f"output.directory={tmp_dir}",
        "output.prefix=tiny",
        "buffer=5.0",
        "grid_resolution_factor=0.25",
    ]
    mtz2map.run(args, log=null_out())
    reader = iotbx.ccp4_map.map_reader(op.join(tmp_dir, "tiny_1.ccp4"))
    return reader.data.as_numpy_array()


def main(pdb, algorithm="fft"):
    mtz = tempfile.NamedTemporaryFile(suffix="-fmodel.mtz").name
    run_fmodel(pdb, mtz, algorithm)
    coeffs = any_file(mtz).file_object.as_miller_arrays()[0]
    fft_map = coeffs.fft_map(
        resolution_factor=0.25, symmetry_flags=maptbx.use_space_group_symmetry
    )
    raw = fft_map.real_map_unpadded().as_numpy_array().copy()
    fft_map.apply_sigma_scaling()
    sig = fft_map.real_map_unpadded().as_numpy_array()
    try:
        version = libtbx.version.get_version()
    except Exception:
        version = "unknown"
    result = {
        "cctbx": version,
        "numpy": np.__version__,
        "python": sys.version.split()[0],
        "n_refl": coeffs.size(),
        "d_min": round(coeffs.d_min(), 5),
        "n_real": list(sig.shape),
        "sum_abs_F": float(np.abs(coeffs.data().as_numpy_array()).sum()),
        "raw_mean": float(raw.mean()),
        "raw_sd": float(raw.std()),
        "sigma_0_0_0": float(sig[0, 0, 0]),
        "sigma_11_16_20": float(sig[11, 16, 20]),
        "sigma_22_18_12": float(sig[22, 18, 12]),
        # corner of the region extracted in test_xmap_from_mtz_protein
        # (offset (-7, 11, 6) on the 24 x 36 x 48 grid)
        "sigma_17_11_6": float(sig[17, 11, 6]),
    }
    boxed = run_mtz2map(mtz, pdb)
    result["mtz2map_0_0_0"] = float(boxed[0, 0, 0])
    result["mtz2map_20_20_20"] = float(boxed[20, 20, 20])
    result["algorithm"] = algorithm
    print(json.dumps(result))


if __name__ == "__main__":
    main(*sys.argv[1:3])
