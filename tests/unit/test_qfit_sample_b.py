"""
B-factor sampling (issue 11): the copies sample_b() makes must differ in
density with both transformers, and the factors apply to the B-factors of
the input model instead of compounding from one call to the next.
"""

import tempfile
from types import SimpleNamespace

import numpy as np
import pytest

from qfit.command_line.qfit_protein import build_argparser, prepare_qfit_protein
from qfit.qfit import (
    B_SAMPLING_FACTORS,
    QFitOptions,
    QFitRotamericResidue,
    _BaseQFit,
)

from .base_test_case import UnitBase


class _Sampler(_BaseQFit):
    """Only the conformer lists; no structure and no map."""

    def __init__(self, coor_set, bs, input_b, **options):  # pylint: disable=super-init-not-called
        self.options = SimpleNamespace(
            **{"sample_bfactors": True, "em": False, **options})
        self.conformer = "test conformer"
        self._coor_set = list(coor_set)
        self._bs = list(bs)
        self._input_b = np.asarray(input_b, dtype=np.float64)

    def run(self):
        raise NotImplementedError


class TestSampleB:

    INPUT_B = np.array([10.0, 12.0, 20.0])

    def _coor(self, shift=0.0):
        return np.arange(9, dtype=np.float64).reshape(3, 3) + shift

    def test_factors_include_the_input(self):
        assert 1.0 in B_SAMPLING_FACTORS
        assert len(set(B_SAMPLING_FACTORS)) == len(B_SAMPLING_FACTORS)

    def test_copies_scale_the_input_b(self):
        coor_a, coor_b = self._coor(), self._coor(1.0)
        fit = _Sampler([coor_a, coor_b], [self.INPUT_B, self.INPUT_B],
                       self.INPUT_B)
        fit.sample_b()
        n = len(B_SAMPLING_FACTORS)
        assert len(fit._coor_set) == len(fit._bs) == 2 * n
        for i, coor in enumerate((coor_a, coor_b)):
            for j, factor in enumerate(B_SAMPLING_FACTORS):
                np.testing.assert_array_equal(fit._coor_set[i * n + j], coor)
                np.testing.assert_allclose(
                    fit._bs[i * n + j], self.INPUT_B * factor)

    def test_factors_do_not_compound(self):
        # A conformer that was selected with 0.5 times the input B in an
        # earlier stage is offered the same five B-factors again, not
        # 0.5 times each of them.
        coor = self._coor()
        fit = _Sampler([coor], [self.INPUT_B * 0.5], self.INPUT_B)
        for _ in range(3):
            fit.sample_b()
            expected = sorted(10.0 * f for f in B_SAMPLING_FACTORS)
            assert sorted(b[0] for b in fit._bs) == pytest.approx(expected)
            # the stage selects the sharpest copy
            fit._coor_set = [coor]
            fit._bs = [min(fit._bs, key=lambda b: b[0])]
        assert fit._bs[0] == pytest.approx(self.INPUT_B * 0.5)

    def test_selected_b_is_among_the_copies(self):
        for factor in B_SAMPLING_FACTORS:
            fit = _Sampler([self._coor()], [self.INPUT_B * factor],
                           self.INPUT_B)
            fit.sample_b()
            assert any(np.allclose(b, self.INPUT_B * factor)
                       for b in fit._bs)

    def test_same_coordinates_are_copied_once(self):
        # the same coordinates selected with two B-factors (a sharp and a
        # broad copy) would otherwise give every copy twice
        coor = self._coor()
        fit = _Sampler([coor, coor.copy(), self._coor(1.0)],
                       [self.INPUT_B * 0.5, self.INPUT_B * 1.5, self.INPUT_B],
                       self.INPUT_B)
        fit.sample_b()
        assert len(fit._coor_set) == 2 * len(B_SAMPLING_FACTORS)

    @pytest.mark.parametrize(
        "options", [{"sample_bfactors": False}, {"em": True}])
    def test_not_sampled(self, options):
        coor = self._coor()
        fit = _Sampler([coor], [self.INPUT_B * 0.9], self.INPUT_B, **options)
        fit.sample_b()
        assert len(fit._coor_set) == len(fit._bs) == 1
        np.testing.assert_allclose(fit._bs[0], self.INPUT_B * 0.9)


class TestSampleBDensities(UnitBase):
    """
    The residue job as qfit_protein sets it up: after sample_b() the models
    given to the MIQP must be different densities. With the qfit transformer
    (the command line default) they were identical, so the MIQP dropped four
    of every five as redundant and the output B was always the input B.
    """

    def _get_qfit(self, transformer):
        d_min = 1.5
        pdb_multi, pdb_single = self._create_mock_multi_conf_3mer(
            "SER", set_b_iso=10)
        fmodel_mtz = self._create_fmodel(pdb_multi, high_resolution=d_min)
        args = build_argparser().parse_args([
            fmodel_mtz, pdb_single,
            "--resolution", str(d_min),
            "--label", "FWT,PHIFWT",
            "--transformer", transformer,
            "-d", tempfile.mkdtemp("qfit-sample-b"),
        ])
        options = QFitOptions()
        options.apply_command_args(args)
        qfit_protein = prepare_qfit_protein(options)
        structure = qfit_protein.structure
        residue = structure.extract("resi", 2)["A"].conformers[0][(2, "")]
        xmap = qfit_protein.get_map_around_substructure(residue)
        return QFitRotamericResidue(residue, structure.copy(), xmap, options)

    def _check(self, transformer):
        qfit = self._get_qfit(transformer)
        input_b = qfit.residue.b.copy()
        np.testing.assert_allclose(qfit._input_b, input_b)
        qfit.sample_b()
        qfit._convert()
        n = len(B_SAMPLING_FACTORS)
        assert len(qfit._models) == n
        # a larger B lowers the peak
        peaks = qfit._models.max(axis=1)
        order = np.argsort(B_SAMPLING_FACTORS)
        assert np.all(np.diff(peaks[order]) < 0), peaks
        for i in range(n):
            for j in range(i + 1, n):
                distance = np.linalg.norm(qfit._models[i] - qfit._models[j])
                assert distance > 0.1, (i, j, distance)
        # the residue's own B-factors are changed along the way (_convert,
        # the clash check); the next call must still start from the input
        qfit.residue.b = input_b * 0.5
        qfit._bs = [b for b in qfit._bs]
        qfit.sample_b()
        assert sorted(b[0] for b in qfit._bs) == pytest.approx(
            sorted(input_b[0] * f for f in B_SAMPLING_FACTORS))

    def test_models_differ_qfit(self):
        self._check("qfit")

    def test_models_differ_cctbx(self):
        self._check("cctbx")
