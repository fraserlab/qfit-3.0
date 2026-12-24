#!/usr/bin/env python
"""
Issue #11: does the model density that _BaseQFit._convert() computes depend on
the B-factors in self._bs?

One residue of 1G8A, the same coordinates five times, with the B-factor
multipliers that sample_b() uses.  Reports, for each transformer, the L2
distance and correlation between the density of the x1.0 model and the others,
and how many survive the MIQP redundancy filter.

Usage: python repro_density_vs_b.py [--resi 113] [--out density_vs_b.json]
"""
import argparse
import json
import os
import tempfile

import numpy as np

from qfit.command_line.qfit_protein import (
    QFitOptions, build_argparser, prepare_qfit_protein)
from qfit.qfit import QFitRotamericResidue
from qfit.solvers import get_miqp_solver_class

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "..", "..", "tests", "basic_qfit_protein_test")
FACTORS = [1.0, 1.3, 1.5, 0.9, 0.5]


def run(transformer, resi, tmp):
    args = build_argparser().parse_args([
        os.path.join(DATA, "composite_omit_map.mtz"),
        os.path.join(DATA, "1G8A_refined.pdb"),
        "-l", "2FOFCWT,PH2FOFCWT", "-d", tmp,
        "--transformer", transformer,
    ])
    options = QFitOptions()
    options.apply_command_args(args)
    qfit = prepare_qfit_protein(options)
    protein = (qfit.structure.extract("record", "HETATM", "!=")
               .extract("resn", "HOH", "!="))
    residue = {r.id[0]: r for r in protein.single_conformer_residues}[resi]
    xmap = qfit.get_map_around_substructure(residue)
    q = QFitRotamericResidue(residue, qfit.structure, xmap, options)
    coor = q.residue.coor.copy()
    b = q.residue.b.copy()
    q._coor_set = [coor] * len(FACTORS)
    q._bs = [b * f for f in FACTORS]
    q._convert()
    models = q._models
    solver = get_miqp_solver_class(options.miqp_solver)(q._target, models)
    solver.find_redundant_conformers()
    rows = []
    for f, m in zip(FACTORS, models):
        rows.append({
            "b_multiplier": f,
            "mean_b": float((b * f).mean()),
            "density_peak": float(m.max()),
            "l2_distance_to_x1.0": float(np.linalg.norm(m - models[0])),
            "max_abs_diff_to_x1.0": float(np.abs(m - models[0]).max()),
        })
    return {
        "transformer": transformer,
        "residue": f"{residue.resn[0]}{resi}",
        "n_grid_points": int(models.shape[1]),
        "n_models_in": len(FACTORS),
        "n_valid_after_redundancy_filter": len(solver.valid_indices),
        "models": rows,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--resi", type=int, default=113)
    p.add_argument("--out", default=None)
    a = p.parse_args()
    results = []
    for transformer in ("qfit", "cctbx"):
        with tempfile.TemporaryDirectory() as tmp:
            results.append(run(transformer, a.resi, tmp))
    for r in results:
        print(f"\ntransformer={r['transformer']}  {r['residue']}  "
              f"valid after redundancy filter: "
              f"{r['n_valid_after_redundancy_filter']}/{r['n_models_in']}")
        for m in r["models"]:
            print(f"  B x{m['b_multiplier']:<4} mean B {m['mean_b']:6.2f}  "
                  f"peak {m['density_peak']:7.4f}  "
                  f"L2 to x1.0 {m['l2_distance_to_x1.0']:.3e}  "
                  f"max|diff| {m['max_abs_diff_to_x1.0']:.3e}")
    if a.out:
        with open(a.out, "w") as fh:
            json.dump(results, fh, indent=1)
