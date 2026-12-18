"""
Selection of the number of conformers by BIC with a noise level (issue 22).
"""

import tempfile
from types import SimpleNamespace

import numpy as np
import pytest

from qfit.command_line.qfit_protein import build_argparser, prepare_qfit_protein
from qfit.qfit import MIN_OCCUPANCY, QFitOptions, QFitRotamericResidue, _BaseQFit
from qfit.solvers import available_miqp_solvers

from .base_test_case import UnitBase


class _Selection(_BaseQFit):
    """Only the selection; no structure and no map."""

    def __init__(self, target, models, noise_level):  # pylint: disable=super-init-not-called
        self.options = SimpleNamespace(
            em=False,
            bic_threshold=True,
            sample_bfactors=True,
            ligand_bic=None,
            miqp_solver=next(iter(available_miqp_solvers.keys())),
            bic_noise_level=noise_level,
        )
        self._target = target
        self._models = models
        # six atoms per conformer
        self._coor_set = [np.zeros((6, 3))] * len(models)
        self._voxel_volume = 0.05

    def run(self):
        raise NotImplementedError

    def n_selected(self):
        self._solve_miqp(threshold=0.2, cardinality=5)
        return int(np.sum(self._occupancies >= MIN_OCCUPANCY))


def _peak(x, center, width=0.6):
    return 5.0 * np.exp(-0.5 * ((x - center) / width) ** 2)


class TestBicNoiseLevel:

    X = np.linspace(-3, 3, 200)

    def test_bic_formula(self):
        target = np.zeros(50)
        fit = _Selection(target, np.zeros((1, 50)), noise_level=0.0)
        rss, bic = fit._get_bic(objective_value=8.0, n=50, k=3.2)
        assert rss == pytest.approx(8.0 * 0.05)
        assert bic == pytest.approx(50 * np.log(rss / 50) + 3.2 * np.log(50))
        # the variance of the noise is added to the mean squared residual
        fit.options.bic_noise_level = 0.15
        rss2, bic2 = fit._get_bic(objective_value=8.0, n=50, k=3.2)
        assert rss2 == rss
        assert bic2 == pytest.approx(
            50 * np.log((8.0 / 50 + 0.15**2) * 0.05) + 3.2 * np.log(50))

    def test_one_peak_between_two_candidates(self):
        # One atom halfway between two candidate positions, without noise:
        # half of each candidate fits better than one of them, by an amount
        # that is far below the error of a map.
        x = self.X
        target = _peak(x, 0.0)
        models = np.array([_peak(x, -0.04), _peak(x, 0.04)])
        one = np.sqrt(np.mean((target - models[0]) ** 2))
        two = np.sqrt(np.mean((target - models.mean(axis=0)) ** 2))
        assert two < one < 0.15
        # judged by the ratio of the residuals alone, both are selected
        assert _Selection(target, models, noise_level=0.0).n_selected() == 2
        # with the noise level, one of them is
        assert _Selection(target, models, noise_level=0.15).n_selected() == 1

    def test_two_peaks_are_kept(self):
        # two conformers that are really there are selected, and their
        # neighbours on the grid are not
        x = self.X
        target = 0.5 * _peak(x, -1.0) + 0.5 * _peak(x, 1.0)
        models = np.array([_peak(x, -1.04), _peak(x, -0.96),
                           _peak(x, 0.96), _peak(x, 1.04)])
        assert _Selection(target, models, noise_level=0.15).n_selected() == 2
        assert _Selection(target, models, noise_level=0.0).n_selected() == 4

    def test_option(self):
        assert QFitOptions().bic_noise_level == 0.15
        with tempfile.NamedTemporaryFile(suffix=".mtz") as mtz, \
                tempfile.NamedTemporaryFile(suffix=".pdb") as pdb:
            args = build_argparser().parse_args([mtz.name, pdb.name])
            assert args.bic_noise_level == 0.15
            args = build_argparser().parse_args(
                [mtz.name, pdb.name, "--bic-noise-level", "0"])
            options = QFitOptions()
            options.apply_command_args(args)
            assert options.bic_noise_level == 0


class TestConformerCountSynthetic(UnitBase):
    """
    The CYS tripeptide of the rebuild tests has two conformers at chi1 = 62
    and -65 degrees; the sampling has 58 and 64, -69 and -63.  Without a
    noise level in the BIC both neighbours of each true angle were kept
    (four conformers at B-factors from 2.5 to 22.5 for a true 10).
    """

    def _run_residue(self, transformer):
        d_min = 1.5
        pdb_multi, pdb_single = self._create_mock_multi_conf_3mer(
            "CYS", set_b_iso=10)
        fmodel_mtz = self._create_fmodel(pdb_multi, high_resolution=d_min)
        args = build_argparser().parse_args([
            fmodel_mtz, pdb_single,
            "--resolution", str(d_min),
            "--label", "FWT,PHIFWT",
            "--transformer", transformer,
            "--backbone-amplitude", "0.1",
            "--rotamer-neighborhood", "10",
            "-d", tempfile.mkdtemp("qfit-bic"),
        ])
        options = QFitOptions()
        options.apply_command_args(args)
        qfit_protein = prepare_qfit_protein(options)
        structure = qfit_protein.structure
        residue = structure.extract("resi", 2)["A"].conformers[0][(2, "")]
        xmap = qfit_protein.get_map_around_substructure(residue)
        qfit = QFitRotamericResidue(residue, structure.copy(), xmap, options)
        qfit.run()
        chis = []
        for coor in qfit._coor_set:
            qfit.residue.coor = coor
            chis.append(qfit.residue.get_chi(1))
        return sorted(chis), qfit._occupancies, qfit._bs

    def _check(self, transformer):
        chis, occupancies, bs = self._run_residue(transformer)
        assert len(chis) == 2, (chis, occupancies)
        assert chis[0] == pytest.approx(-65, abs=6)
        assert chis[1] == pytest.approx(62, abs=6)
        assert np.all(np.abs(np.asarray(occupancies) - 0.5) < 0.05)
        return bs

    def test_cys_two_conformers_cctbx(self):
        bs = self._check("cctbx")
        # and one B-factor for both, near the true one
        assert np.all(np.abs(np.concatenate(bs) - 10) <= 3.0), bs

    def test_cys_two_conformers_qfit(self):
        self._check("qfit")
