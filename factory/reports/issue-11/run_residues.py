#!/usr/bin/env python
"""
Issue #11: run qfit_protein's per-residue stage on a few 1G8A residues with
whichever qfit build is on PYTHONPATH, and record the output conformers and
what the MIQP redundancy filter did.

Usage: python run_residues.py --out result.json [--residues 69 167 ...]
"""
import argparse
import json
import os
import tempfile
import time

import numpy as np

from qfit import Structure
from qfit.command_line.qfit_protein import (
    QFitOptions, build_argparser, prepare_qfit_protein, _run_qfit_residue)
from qfit import solvers

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "..", "..", "tests", "basic_qfit_protein_test")
DEFAULT_RESIDUES = [69, 97, 167, 62, 67, 113, 65, 15, 21, 14]

MIQP_LOG = []


def _instrument():
    """Record models in / models valid for every MIQP that is set up."""
    for name in dir(solvers):
        cls = getattr(solvers, name)
        if not (isinstance(cls, type) and "compute_quadratic_coeffs" in vars(cls)):
            continue
        orig = cls.compute_quadratic_coeffs

        def wrapped(self, _orig=orig):
            _orig(self)
            MIQP_LOG.append((self.nconformers, len(self.valid_indices)))
        cls.compute_quadratic_coeffs = wrapped


class _NullQueue:
    def put_nowait(self, record):
        pass

    def put(self, record, *args, **kwargs):
        pass


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--out", required=True)
    p.add_argument("--residues", type=int, nargs="+", default=DEFAULT_RESIDUES)
    a = p.parse_args()
    _instrument()
    out = {}
    with tempfile.TemporaryDirectory() as tmp:
        args = build_argparser().parse_args([
            os.path.join(DATA, "composite_omit_map.mtz"),
            os.path.join(DATA, "1G8A_refined.pdb"),
            "-l", "2FOFCWT,PH2FOFCWT", "-d", tmp, "--nproc", "1"])
        options = QFitOptions()
        options.apply_command_args(args)
        qfit = prepare_qfit_protein(options)
        protein = (qfit.structure.extract("record", "HETATM", "!=")
                   .extract("resn", "HOH", "!="))
        lookup = {r.id[0]: r for r in protein.single_conformer_residues}
        residues = [lookup[i] for i in a.residues]
        bb = qfit._build_backbone_coor_dict(residues)
        for residue in residues:
            del MIQP_LOG[:]
            input_b = dict(zip(residue.name.tolist(), residue.b.tolist()))
            xmap = qfit.get_map_around_substructure(residue)
            t0 = time.perf_counter()
            msg = _run_qfit_residue(
                residue=residue, structure=qfit.structure, xmap=xmap,
                options=qfit.options, logqueue=_NullQueue(),
                backbone_coor_dict=bb)
            dt = time.perf_counter() - t0
            fname = os.path.join(tmp, residue.shortcode,
                                 "multiconformer_residue.pdb")
            s = Structure.fromfile(fname)
            confs = []
            for altloc in sorted(set(s.altloc.tolist())):
                c = s.extract("altloc", altloc)
                confs.append({
                    "altloc": altloc,
                    "q": float(c.q[0]),
                    "names": c.name.tolist(),
                    "coor": np.round(c.coor, 3).tolist(),
                    "b": np.round(c.b, 2).tolist(),
                })
            key = f"{residue.resn[0]}{residue.id[0]}"
            out[key] = {
                "seconds": dt, "message": str(msg), "input_b": input_b,
                "miqp_in_valid": list(MIQP_LOG), "conformers": confs}
            print(f"{key:8s} {dt:7.1f}s  nconf={len(confs)}  "
                  f"miqp(in,valid)={MIQP_LOG}", flush=True)
    with open(a.out, "w") as fh:
        json.dump(out, fh)


if __name__ == "__main__":
    main()
