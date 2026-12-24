"""
The rotamer a partly built side chain belongs to (issue 42).

The sampling window around a library rotamer runs from -rotamer_neighborhood
in steps of dihedral_stepsize until it has passed +rotamer_neighborhood; with
10 and 6 degrees (the settings of the synthetic tests) the offsets are -10,
-4, 2, 8 and 14.  A conformer selected at 14 degrees used to match no rotamer
in the next chi stage, so that stage made no candidates from it.
"""

import tempfile
from types import SimpleNamespace

import numpy as np
import pytest

from qfit.command_line.qfit_protein import build_argparser, prepare_qfit_protein
from qfit.qfit import QFitOptions, QFitRotamericResidue, _BaseQFit

from .base_test_case import UnitBase


class _Window(_BaseQFit):
    """Only the sampling window; no structure and no map."""

    def __init__(self, neighborhood, stepsize):  # pylint: disable=super-init-not-called
        self.options = SimpleNamespace(
            rotamer_neighborhood=neighborhood, dihedral_stepsize=stepsize
        )
        self._resn = "LYS"

    @property
    def primary_entity(self):
        return SimpleNamespace(resn=[self._resn])

    def run(self):
        raise NotImplementedError


class TestSamplingWindowIsSameRotamer:

    @pytest.mark.parametrize(
        "neighborhood,stepsize", [(10, 6), (24, 6), (60, 8), (10, 10)]
    )
    def test_every_sampled_angle_belongs_to_its_rotamer(
        self, neighborhood, stepsize
    ):
        fit = _Window(neighborhood, stepsize)
        window = fit.get_sampling_window()
        for rotamer_chi in (62.0, -68.0, 180.0, -180.0, 175.0):
            for offset in window:
                # as get_chi() returns it: within (-180, 180], with rounding
                # error
                chi = (rotamer_chi + offset + 180.0) % 360.0 - 180.0
                for noise in (-1e-9, 0.0, 1e-9):
                    assert fit.is_same_rotamer(
                        [rotamer_chi, 0.0], [chi + noise]
                    ), (rotamer_chi, offset, noise)

    def test_window_10_6_reaches_14(self):
        fit = _Window(10, 6)
        assert list(fit.get_sampling_window()) == [-10, -4, 2, 8, 14]
        # the offset that used to be orphaned, plain and across +/-180
        assert fit.is_same_rotamer([-68.0], [-54.0])
        assert fit.is_same_rotamer([180.0], [-166.0])

    def test_other_rotamers_are_still_rejected(self):
        fit = _Window(10, 6)
        assert not fit.is_same_rotamer([-68.0], [-50.0])
        assert not fit.is_same_rotamer([-68.0], [-84.0])
        assert not fit.is_same_rotamer([62.0, 180.0], [62.0, 60.0])
        assert not fit.is_same_rotamer([180.0], [-160.0])
        # the default window ends at the neighbourhood: nothing changes
        fit = _Window(24, 6)
        assert fit.is_same_rotamer([62.0], [86.0])
        assert not fit.is_same_rotamer([62.0], [88.0])
        assert not fit.is_same_rotamer([62.0], [36.0])


class TestLysBothConformersSurvive(UnitBase):
    """
    The LYS tripeptide (chi 62, 180, 180, 65 and -62, -68, 180, 180) from an
    input B of 0.77 times the true one, without the bulk-solvent floor: the
    chi2 stage selects -54 degrees (-68 + 14) for the second conformer and
    the chi3 stage -166 (180 + 14) for the first.  Neither matched a rotamer
    in the stage after, so the second conformer was lost and the job then
    ended with "No conformers could be generated".
    """

    def test_lys_two_conformers_without_floor(self):
        d_min = 1.3
        pdb_multi, pdb_single = self._create_mock_multi_conf_3mer(
            "LYS", set_b_iso=10
        )
        scaled = tempfile.NamedTemporaryFile(suffix="-single.pdb").name
        with open(pdb_single) as f, open(scaled, "w") as out:
            for line in f:
                if line.startswith(("ATOM", "HETATM")) and int(line[22:26]) == 2:
                    b = float(line[60:66]) * 0.77
                    line = f"{line[:60]}{b:6.2f}{line[66:]}"
                out.write(line)
        fmodel_mtz = self._create_fmodel(pdb_multi, high_resolution=d_min)
        args = build_argparser().parse_args([
            fmodel_mtz, scaled,
            "--resolution", str(d_min),
            "--label", "FWT,PHIFWT",
            "--backbone-amplitude", "0.1",
            "--rotamer-neighborhood", "10",
            "--bulk-solvent-level", "0",
            "-d", tempfile.mkdtemp("qfit-window"),
        ])
        options = QFitOptions()
        options.apply_command_args(args)
        qfit_protein = prepare_qfit_protein(options)
        structure = qfit_protein.structure
        residue = structure.extract("resi", 2)["A"].conformers[0][(2, "")]
        xmap = qfit_protein.get_map_around_substructure(residue)
        qfit = QFitRotamericResidue(residue, structure.copy(), xmap, options)
        qfit.run()
        chi1 = []
        for coor in qfit._coor_set:
            qfit.residue.coor = coor
            chi1.append(qfit.residue.get_chi(1))
        assert len(chi1) == 2, (chi1, qfit._occupancies)
        assert sorted(np.sign(chi1)) == [-1, 1], chi1
        assert min(chi1) == pytest.approx(-62, abs=15)
        assert max(chi1) == pytest.approx(62, abs=15)
