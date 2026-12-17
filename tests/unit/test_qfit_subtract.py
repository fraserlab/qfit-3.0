"""
The density of the neighbours is taken out of the map as it is (issue 22).
"""

import tempfile

import numpy as np
import pytest

from qfit.command_line.qfit_protein import build_argparser, prepare_qfit_protein
from qfit.qfit import QFitOptions, QFitRotamericResidue
from qfit.xtal.transformer import get_transformer

from .base_test_case import UnitBase


class TestSubtractNeighbours(UnitBase):

    def _get_qfit_residue(self, transformer, d_min=1.5):
        pdb_multi, pdb_single = self._get_start_models("ASA")
        fmodel_mtz = self._create_fmodel(pdb_multi, high_resolution=d_min)
        args = build_argparser().parse_args([
            fmodel_mtz, pdb_single,
            "--resolution", str(d_min),
            "--label", "FWT,PHIFWT",
            "--transformer", transformer,
            "-d", tempfile.mkdtemp("qfit-subtract"),
        ])
        options = QFitOptions()
        options.apply_command_args(args)
        qfit_protein = prepare_qfit_protein(options)
        structure = qfit_protein.structure
        residue = structure.extract("resi", 2)["A"].conformers[0][(2, "")]
        xmap = qfit_protein.get_map_around_substructure(residue)
        before = xmap.array.copy()
        qfit = QFitRotamericResidue(residue, structure.copy(), xmap, options)
        return qfit, before

    def _check(self, transformer):
        qfit, before = self._get_qfit_residue(transformer)
        level = qfit.options.bulk_solvent_level
        assert level == 0.3
        subtracted = before - qfit.xmap.array
        neighbours = qfit.structure.extract_neighbors(
            qfit.residue, qfit.options.padding)
        assert neighbours.natoms == 10
        # as qfit.py sets up its model maps: without symmetry copies
        model_map = qfit.xmap.zeros_like(qfit.xmap)
        model_map.set_space_group("P1")
        t = get_transformer(
            transformer, neighbours, model_map,
            smax=qfit._smax, smin=qfit._smin, simple=False)
        t.initialize()
        t.reset(full=True)
        t.density()
        np.testing.assert_allclose(subtracted, t.xmap.array, atol=1e-10)
        # most of the box is far from the neighbours, where nothing is
        # subtracted; it used to be the bulk solvent level
        assert np.median(np.abs(subtracted)) < 0.02
        assert (subtracted < level).mean() > 0.8
        # so the map is unchanged where the residue is fitted: on its
        # side-chain oxygen, which is 2.4 A or more from every neighbour
        og = qfit.residue.coor[qfit.residue.name == "OG"]
        (before_og,) = self._interpolate(qfit.xmap, before, og)
        (after_og,) = qfit.xmap.interpolate(og)
        assert before_og > 1.0
        assert after_og == pytest.approx(before_og, abs=0.1)

    @staticmethod
    def _interpolate(xmap, array, coor):
        copy = xmap.zeros_like(xmap)
        copy.array[:] = array
        return copy.interpolate(coor)

    def test_subtract_neighbours_cctbx(self):
        self._check("cctbx")

    def test_subtract_neighbours_qfit(self):
        self._check("qfit")
