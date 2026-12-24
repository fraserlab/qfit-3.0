"""
Issue 41: what does qfit_protein write for a residue whose sampling fails?

Forces the MIQP of ASN3 of the GNNAFNS test peptide to raise (so rotamer
sampling, the QP and B-factor sampling have run), then compares the residue
file that _run_qfit_residue leaves with the residue in the input file.

    PYTHONPATH=<build> python measure_fallback.py <label> <out.json>

Run once per build of qFit; results are appended to <out.json>.
"""

import json
import os
import sys
import tempfile
from unittest import mock

import numpy as np

from qfit.command_line import qfit_protein
from qfit.command_line.qfit_protein import (
    QFitOptions,
    _run_qfit_residue,
    _select_residues_to_run,
)
from qfit.structure import Structure
from qfit.utils.mock_utils import create_fmodel

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                    "..", "..", "..", "tests", "data")
RESI = 3
D_MIN = 1.5
OCCUPANCIES = {" ": 0.8, "A": 0.6, "B": 0.4}


def write_input(source, fname):
    n = 0
    with open(source) as pdb_in, open(fname, "w") as pdb_out:
        for line in pdb_in:
            if line.startswith("ATOM") and int(line[22:26]) == RESI:
                n += 1
                line = (f"{line[:54]}{OCCUPANCIES[line[16]]:6.2f}"
                        f"{8 + 0.5 * n:6.2f}{line[66:]}")
            pdb_out.write(line)
    return fname


def arrays(structure, keep=None):
    out = {k: getattr(structure, k) for k in ("name", "altloc", "coor", "b", "q")}
    if keep is not None:
        out = {k: v[keep] for k, v in out.items()}
    order = np.argsort(out["name"], kind="stable")
    return {k: np.asarray(v)[order] for k, v in out.items()}


def measure(input_kind, transformer, fail_in):
    os.chdir(tempfile.mkdtemp("issue41"))
    pdb_multi = os.path.join(DATA, "GNNAFNS_multiconf.pdb")
    source = pdb_multi if input_kind == "altlocs A and B" else os.path.join(
        DATA, "GNNAFNS_single.pdb")
    pdb_input = write_input(source, "input.pdb")
    mtz = create_fmodel(pdb_multi, high_resolution=D_MIN)
    args = qfit_protein.build_argparser().parse_args([
        mtz, pdb_input, "--resolution", str(D_MIN), "--label", "FWT,PHIFWT",
        "--transformer", transformer, "--backbone-amplitude", "0.1",
        "--rotamer-neighborhood", "10", "-d", os.getcwd()])
    options = QFitOptions()
    options.apply_command_args(args)
    qfit = qfit_protein.prepare_qfit_protein(options)
    residues = _select_residues_to_run(qfit.structure)
    (residue,) = [r for r in residues if r.resi[0] == RESI]

    def fail(*a, **k):
        raise RuntimeError("forced failure")

    with mock.patch.object(qfit_protein, "poolworker_setup_logging"), \
            mock.patch.object(qfit_protein.QFitRotamericResidue, fail_in, fail):
        _run_qfit_residue(
            residue=residue, structure=qfit.structure,
            xmap=qfit.get_map_around_substructure(residue),
            options=qfit.options, logqueue=None,
            backbone_coor_dict=qfit._build_backbone_coor_dict(residues))
    written = arrays(Structure.fromfile(qfit._get_partial_model_path(residue)))
    full = Structure.fromfile(pdb_input).extract("resi", RESI, "==").copy()
    expected = arrays(full, np.flatnonzero(np.isin(full.altloc, ("", "A"))))
    assert written["name"].tolist() == expected["name"].tolist()
    ratio = written["b"] / expected["b"]
    return {
        "input": input_kind,
        "transformer": transformer,
        "fails_in": fail_in,
        "max_coordinate_shift_A": round(float(np.linalg.norm(
            written["coor"] - expected["coor"], axis=1).max()), 3),
        "b_ratio_min": round(float(ratio.min()), 3),
        "b_ratio_max": round(float(ratio.max()), 3),
        "occupancy_input": sorted(set(np.round(expected["q"], 2).tolist())),
        "occupancy_written": sorted(set(np.round(written["q"], 2).tolist())),
        "altloc_input": sorted(set(expected["altloc"].tolist())),
        "altloc_written": sorted(set(written["altloc"].tolist())),
    }


def main():
    label, out = sys.argv[1], os.path.abspath(sys.argv[2])
    rows = []
    for input_kind, transformer, fail_in in [
        ("single conformer", "qfit", "_solve_miqp"),
        ("single conformer", "cctbx", "_solve_miqp"),
        ("altlocs A and B", "qfit", "_solve_miqp"),
        ("single conformer", "qfit", "_update_transformer"),
    ]:
        row = {"build": label}
        row.update(measure(input_kind, transformer, fail_in))
        rows.append(row)
        print(row)
    results = json.load(open(out)) if os.path.exists(out) else []
    results = [r for r in results if r["build"] != label] + rows
    with open(out, "w") as f:
        json.dump(results, f, indent=1)
        f.write("\n")


if __name__ == "__main__":
    main()
