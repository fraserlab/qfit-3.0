"""Map scaling for one synthetic crystal in two settings (issue 20).

The 7-residue peptide tests/data/GNNAFNS_single.pdb is put in an orthorhombic
cell twice: in the non-standard setting P 2 21 21, and in the standard
setting P 21 21 2 of the same crystal (axes permuted a,b,c -> b,c,a). Model
structure factors are computed for each, and the map is loaded and scaled
against the model the way qfit_protein does it. The two are the same crystal,
so they must give the same scaling.

Run once with the code before the fix and once with the code after it:

    python scaling_report.py <repository root> <label> <out.json>
"""

import json
import os
import sys
import tempfile

import numpy as np

from qfit.structure import Structure
from qfit.utils.mock_utils import create_fmodel
from qfit.xtal.scaler import MapScaler
from qfit.xtal.volume import XMap

D_MIN = 1.5
CELL = (22.0, 26.0, 30.0)  # a, b, c of the P 2 21 21 setting
CENTRE_FRAC = (0.31, 0.27, 0.22)  # general position, away from the axes


def write_models(repo, workdir):
    """Write the peptide in P 2 21 21 and in the equivalent P 21 21 2."""
    lines = [
        line
        for line in open(os.path.join(repo, "tests/data/GNNAFNS_single.pdb"))
        if line.startswith(("ATOM", "HETATM"))
    ]
    xyz = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in lines])
    xyz += np.array(CENTRE_FRAC) * np.array(CELL) - xyz.mean(axis=0)
    a, b, c = CELL
    settings = {
        # symbol: (cell, coordinates)
        "P 2 21 21": ((a, b, c), xyz),
        "P 21 21 2": ((b, c, a), xyz[:, [1, 2, 0]]),
    }
    paths = {}
    for symbol, (cell, coor) in settings.items():
        path = os.path.join(workdir, symbol.replace(" ", "") + ".pdb")
        with open(path, "w") as out:
            out.write(
                "CRYST1%9.3f%9.3f%9.3f%7.2f%7.2f%7.2f %-11s\n"
                % (*cell, 90, 90, 90, symbol)
            )
            for line, (x, y, z) in zip(lines, coor):
                out.write("%s%8.3f%8.3f%8.3f%s" % (line[:30], x, y, z, line[54:]))
            out.write("END\n")
        paths[symbol] = path
    return paths


def scale(pdb, transformer):
    """Load and scale the map as qfit.command_line.common_options does."""
    mtz = create_fmodel(pdb, high_resolution=D_MIN, output_file=pdb[:-4] + ".mtz")
    structure = Structure.fromfile(pdb)
    xmap = XMap.fromfile(mtz, label="FWT,PHIFWT", transformer=transformer)
    xmap = xmap.canonical_unit_cell(expand_to_p1=(transformer == "qfit"))
    observed = xmap.array.copy()
    scaler = MapScaler(xmap)
    radius = 0.5 + xmap.resolution.high / 3.0
    s, k = scaler.scale(structure, radius=radius, transformer=transformer)

    # Agreement of the model map with the map it is scaled against.
    model_tf = scaler._get_model_transformer(structure, transformer=transformer)
    model_tf.mask(radius)
    mask = scaler._model_map.array > 0
    model_tf.reset(full=True)
    model_tf.density()
    cc = np.corrcoef(scaler._model_map.array[mask], observed[mask])[0, 1]
    return {
        "space_group_of_map": str(xmap.unit_cell.space_group),
        "space_group_of_model_map": str(scaler._model_map.unit_cell.space_group),
        "S": round(float(s), 4),
        "k": round(float(k), 4),
        "cc_model_vs_map_in_mask": round(float(cc), 4),
    }


def main(repo, label, out):
    results = []
    with tempfile.TemporaryDirectory() as workdir:
        for symbol, pdb in write_models(repo, workdir).items():
            for transformer in ("qfit", "cctbx"):
                row = {"code": label, "input_setting": symbol, "transformer": transformer}
                row.update(scale(pdb, transformer))
                results.append(row)
                print(row)
    with open(out, "w") as fh:
        json.dump(results, fh, indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:4])
