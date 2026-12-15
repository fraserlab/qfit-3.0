"""Effect of re-expanding a complete map to P1 (issue 21).

The 7-residue peptide tests/data/GNNAFNS_single.pdb (single conformer) is put
in a general position of synthetic crystals in several space groups. Model
structure factors at 1.5 A (phenix.fmodel) give a map that already covers the
unit cell. For each crystal the script reports

- the correlation of that map with its copy after
  ``canonical_unit_cell(expand_to_p1=True)`` (1.0 = the rewrite is harmless),
- the scaling (S, k) and the correlation of the model map with the map inside
  the scaling mask, for the map ``load_and_scale_map`` hands to qFit with
  default options.

The maps of the repository's ligand test data are included as real examples.

Run once per build:

    python reexpansion_report.py <repository root> <before|after> <out.json>
"""

import argparse
import json
import os
import sys
import tempfile

import numpy as np

from qfit.command_line.common_options import load_and_scale_map
from qfit.structure import Structure
from qfit.utils.mock_utils import create_fmodel
from qfit.xtal.volume import XMap

D_MIN = 1.5
CENTRE_FRAC = (0.31, 0.27, 0.22)  # general position, away from the axes

# symbol: (a, b, c, alpha, beta, gamma)
SYNTHETIC = {
    "P 1": (22.0, 26.0, 30.0, 90, 90, 90),
    "P 1 21 1": (22.0, 26.0, 30.0, 90, 105, 90),
    "C 1 2 1": (40.0, 26.0, 30.0, 90, 105, 90),
    "P 21 21 2": (26.0, 30.0, 22.0, 90, 90, 90),
    "P 21 21 21": (22.0, 26.0, 30.0, 90, 90, 90),
    "P 21 21 21 (b)": (23.3, 27.1, 31.7, 90, 90, 90),
    "P 41 21 2": (30.0, 30.0, 44.0, 90, 90, 90),
    "P 43 21 2": (31.3, 31.3, 45.1, 90, 90, 90),
    "P 31 2 1": (34.0, 34.0, 40.0, 90, 90, 120),
    "P 32 2 1": (35.3, 35.3, 41.9, 90, 90, 120),
    "P 61": (36.0, 36.0, 40.0, 90, 90, 120),
    "P 63": (37.3, 37.3, 31.1, 90, 90, 120),
}

REAL = {
    # name: (pdb, mtz) under tests/qfit_ligand_test
    "3NM0": ("3NM0.pdb", "3NM0_composite_omit_map.mtz"),
    "5C40": ("5C40.pdb", "5C40_composite_omit_map.mtz"),
    "5AGK": ("5AGK.pdb", "5AGK_composite_omit_map.mtz"),
}


def write_model(repo, workdir, name, cell):
    """Write the peptide into the given cell; return the PDB path."""
    from cctbx import uctbx

    symbol = name.split(" (")[0]
    lines = [
        line
        for line in open(os.path.join(repo, "tests/data/GNNAFNS_single.pdb"))
        if line.startswith(("ATOM", "HETATM"))
    ]
    xyz = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in lines])
    centre = np.array(uctbx.unit_cell(cell).orthogonalize(CENTRE_FRAC))
    xyz += centre - xyz.mean(axis=0)
    path = os.path.join(workdir, name.translate(str.maketrans("", "", " ()")) + ".pdb")
    with open(path, "w") as out:
        out.write("CRYST1%9.3f%9.3f%9.3f%7.2f%7.2f%7.2f %-11s\n" % (*cell, symbol))
        for line, (x, y, z) in zip(lines, xyz):
            out.write("%s%8.3f%8.3f%8.3f%s" % (line[:30], x, y, z, line[54:]))
        out.write("END\n")
    return path


def default_options(mtz, label):
    """The options load_and_scale_map reads, at qfit_protein's defaults."""
    return argparse.Namespace(
        map=mtz,
        label=label,
        resolution=None,
        transformer="qfit",
        transformer_map_coeffs=None,
        expand_to_p1=None,
        scale=True,
        scale_rmask=1.0,
        em=False,
        debug=False,
    )


def measure(pdb, mtz, label):
    structure = Structure.fromfile(pdb)
    if structure.altloc.size and set(structure.altloc) - {""}:
        structure = structure.extract("altloc", ("", "A"))
    # the map as computed from the coefficients, and its re-expanded copy
    xmap = XMap.fromfile(mtz, label=label, transformer="qfit")
    assert xmap.is_canonical_unit_cell()
    expanded = xmap.canonical_unit_cell(expand_to_p1=True)
    cc_expand = np.corrcoef(xmap.array.ravel(), expanded.array.ravel())[0, 1]
    moved = np.mean(~np.isclose(xmap.array, expanded.array, atol=1e-6))

    # what qFit works with by default
    used = load_and_scale_map(default_options(mtz, label), structure)
    cc_used = np.corrcoef(xmap.array.ravel(), used.array.ravel())[0, 1]

    # scaling of the default map against the model, on an unscaled copy
    from qfit.xtal.scaler import MapScaler

    raw = XMap.fromfile(mtz, label=label, transformer="qfit")
    raw = raw.canonical_unit_cell(expand_to_p1=None)
    if cc_used < 0.9999999:  # this build re-expands by default
        raw = raw.canonical_unit_cell(expand_to_p1=True)
    observed = raw.array.copy()
    scaler = MapScaler(raw)
    radius = 0.5 + raw.resolution.high / 3.0
    s, k = scaler.scale(structure, radius=radius, transformer="qfit")
    model_tf = scaler._get_model_transformer(structure, transformer="qfit")
    model_tf.mask(radius)
    mask = scaler._model_map.array > 0
    model_tf.reset(full=True)
    model_tf.density()
    cc_model = np.corrcoef(scaler._model_map.array[mask], observed[mask])[0, 1]
    return {
        "space_group": str(xmap.unit_cell.space_group.pdb_name)
        if hasattr(xmap.unit_cell.space_group, "pdb_name")
        else str(xmap.unit_cell.space_group),
        "grid_zyx": "x".join(str(n) for n in xmap.shape),
        "cc_map_vs_reexpanded": round(float(cc_expand), 4),
        "fraction_voxels_changed_by_reexpansion": round(float(moved), 4),
        "cc_map_vs_map_used_by_default": round(float(cc_used), 4),
        "S": round(float(s), 4),
        "k": round(float(k), 4),
        "cc_model_vs_default_map_in_mask": round(float(cc_model), 4),
    }


def main(repo, label, out):
    results = []
    with tempfile.TemporaryDirectory() as workdir:
        cases = []
        for name, cell in SYNTHETIC.items():
            pdb = write_model(repo, workdir, name, cell)
            mtz = create_fmodel(pdb, high_resolution=D_MIN, output_file=pdb[:-4] + ".mtz")
            cases.append((name, "synthetic", pdb, mtz, "FWT,PHIFWT"))
        data = os.path.join(repo, "tests", "qfit_ligand_test")
        for name, (pdb, mtz) in REAL.items():
            cases.append(
                (name, "real", os.path.join(data, pdb), os.path.join(data, mtz), "2FOFCWT,PH2FOFCWT")
            )
        for name, kind, pdb, mtz, mtz_label in cases:
            row = {"code": label, "case": name, "kind": kind}
            row.update(measure(pdb, mtz, mtz_label))
            results.append(row)
            print(row, flush=True)
    with open(out, "w") as fh:
        json.dump(results, fh, indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:4])
