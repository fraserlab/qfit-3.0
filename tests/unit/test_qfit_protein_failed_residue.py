"""
A residue whose sampling fails must stay in the model that qfit_protein
stitches together, as it is in the input.
"""

import os
from unittest import mock

import numpy as np

from qfit.command_line import qfit_protein
from qfit.command_line.qfit_protein import (
    QFitOptions,
    QFitProtein,
    _run_qfit_residue,
    _select_residues_to_run,
)
from qfit.structure import Structure

from .base_test_case import UnitBase


def _residue_ids(structure):
    return sorted(set(zip(structure.chain, structure.resi.tolist())))


def _assert_same_residue(actual, expected):
    assert actual.natoms == expected.natoms
    assert np.array_equal(actual.name, expected.name)
    assert np.array_equal(actual.resn, expected.resn)
    assert np.array_equal(actual.resi, expected.resi)
    assert np.allclose(actual.coor, expected.coor, atol=1e-3)
    assert np.allclose(actual.q, expected.q)
    assert np.allclose(actual.b, expected.b)


class TestFailedResidueIsKept(UnitBase):

    def setUp(self):
        super().setUp()
        self.structure = Structure.fromfile(
            self._get_file_path("GNNAFNS_single.pdb")).reorder()
        self.residues = _select_residues_to_run(self.structure)
        self.options = QFitOptions()
        self.options.directory = os.getcwd()
        self.options.nproc = 1
        # Running a residue in this process must not add log handlers here.
        patcher = mock.patch.object(qfit_protein, "poolworker_setup_logging")
        patcher.start()
        self.addCleanup(patcher.stop)

    def _run_residue(self, residue, qfit_class):
        qfit = QFitProtein(self.structure, None, self.options)
        with mock.patch.object(qfit_protein, "QFitRotamericResidue",
                               qfit_class):
            return _run_qfit_residue(
                residue=residue,
                structure=self.structure,
                xmap=None,
                options=self.options,
                logqueue=None,
                backbone_coor_dict=qfit._build_backbone_coor_dict(
                    self.residues),
            )

    def _check_fallback_file(self, residue):
        """The fallback must be the file QFitProtein reads back."""
        qfit = QFitProtein(self.structure, None, self.options)
        fname = qfit._get_partial_model_path(residue)
        assert os.path.exists(fname), os.listdir(os.path.dirname(fname))
        _assert_same_residue(Structure.fromfile(fname), residue)
        _assert_same_residue(qfit._load_partial_model(residue), residue)

    def test_setup_runtime_error_writes_input_residue(self):
        class FailsInSetup:
            def __init__(self, *args, **kwds):
                raise RuntimeError("Unable to rebuild residue.")

        residue = self.residues[2]
        result = self._run_residue(residue, FailsInSetup)
        assert result.endswith("1 conformer")
        self._check_fallback_file(residue)

    def test_setup_other_exception_writes_input_residue(self):
        """Exceptions other than RuntimeError used to escape the fallback."""
        class FailsInSetup:
            def __init__(self, *args, **kwds):
                raise IndexError("Index out of range.")

        residue = self.residues[2]
        self._run_residue(residue, FailsInSetup)
        self._check_fallback_file(residue)

    def test_missing_partial_model_falls_back_to_input(self):
        qfit = QFitProtein(self.structure, None, self.options)
        residue = self.residues[4]
        assert not os.path.exists(qfit._get_partial_model_path(residue))
        _assert_same_residue(qfit._load_partial_model(residue), residue)

    def test_stitched_model_has_every_input_residue(self):
        """Jobs that leave no file at all (they raised, or the worker died)
        must not leave a gap in the multiconformer model."""
        qfit = QFitProtein(self.structure, mock.MagicMock(), self.options)
        no_output = {3, 6}

        def fake_run_qfit_residue(residue, structure, xmap, options,
                                  logqueue, backbone_coor_dict):
            if residue.resi[0] in no_output:
                raise KeyError("sampling failed without writing a file")
            fname = qfit._get_partial_model_path(residue)
            os.makedirs(os.path.dirname(fname), exist_ok=True)
            residue.tofile(fname)

        with mock.patch.object(qfit_protein, "_run_qfit_residue",
                               fake_run_qfit_residue):
            model = qfit._run_qfit_residue_parallel()

        assert _residue_ids(model) == _residue_ids(self.structure)
        assert model.natoms == self.structure.natoms
        for resi in no_output:
            _assert_same_residue(
                model.extract("resi", resi, "=="),
                self.structure.extract("resi", resi, "=="),
            )
