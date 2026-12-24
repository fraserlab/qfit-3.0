"""Issue 42: R-work and R-free of a model as it is, without refinement.

    rfactors.py <model.pdb> <data.mtz> <out.json>

No refinement program is installed in the factory environment (no
phenix.refine, REFMAC, BUSTER or SHELXL; the conda cctbx carries the mmtbx
library only).  This computes what mmtbx can without one: structure factors
of the model with a flat bulk solvent and anisotropic scaling fitted to the
data (mmtbx.f_model, update_all_scales), and R-work / R-free against the observed
amplitudes (FOBS or FP) with the test set of the file.  Coordinates, occupancies and B-factors are
used exactly as qFit wrote them.
"""

import json
import sys


def main(model_file, mtz_file, out_file):
    import iotbx.pdb
    import mmtbx.f_model
    from iotbx import reflection_file_reader
    from libtbx.utils import null_out

    arrays = reflection_file_reader.any_reflection_file(
        mtz_file).as_miller_arrays()
    f_obs = [a for a in arrays if a.info().labels[0] in ("FOBS", "FP")][0]
    flags = [a for a in arrays if "free" in a.info().labels[0].lower()][0]
    values = sorted(set(flags.data()))
    if len(values) > 2:
        # CCP4 convention: sets 0 to n - 1, set 0 is the test set
        test_value = 0
    else:
        # the test set is the smaller class
        counts = {v: flags.data().count(v) for v in values}
        test_value = min(counts, key=counts.get)
    flags = flags.customized_copy(data=flags.data() == test_value)
    f_obs, flags = f_obs.common_sets(flags)

    pdb_inp = iotbx.pdb.input(file_name=model_file)
    xrs = pdb_inp.xray_structure_simple(
        crystal_symmetry=f_obs.crystal_symmetry())
    fmodel = mmtbx.f_model.manager(
        f_obs=f_obs, r_free_flags=flags, xray_structure=xrs)
    fmodel.update_all_scales(log=null_out())
    occ = xrs.scatterers().extract_occupancies()
    result = {
        "model": model_file,
        "n_atoms": int(xrs.scatterers().size()),
        "n_atoms_partial_occupancy": int((occ < 0.999).count(True)),
        "n_reflections": int(f_obs.size()),
        "n_test": int(flags.data().count(True)),
        "d_min": round(float(f_obs.d_min()), 3),
        "r_work": round(float(fmodel.r_work()), 4),
        "r_free": round(float(fmodel.r_free()), 4),
    }
    with open(out_file, "w") as f:
        json.dump(result, f, indent=1)
    print(result)


if __name__ == "__main__":
    main(*sys.argv[1:])
