"""
A residue whose sampling fails must stay in the model that qfit_protein
stitches together, as it is in the input.
"""

import os
from unittest import mock

import numpy as np
import pytest

from qfit.command_line import qfit_protein
from qfit.command_line.qfit_protein import (
    QFitOptions,
    QFitProtein,
    _run_qfit_residue,
    _select_residues_to_run,
)
from qfit.qfit import B_SAMPLING_FACTORS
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


class TestFailedSamplingWritesInputConformer(UnitBase):
    """
    Issue 41: a residue that fails after sampling has started must be written
    as it is in the input. Sampling (the clash check, the transformer) writes
    candidate coordinates and B-factors into the residue object it works on,
    and the constructor sets its occupancy to 1, so that object is not the
    input conformer any more by the time the fallback runs.
    """

    D_MIN = 1.5
    RESI = 3  # ASN

    def setUp(self):
        super().setUp()
        patcher = mock.patch.object(qfit_protein, "poolworker_setup_logging")
        patcher.start()
        self.addCleanup(patcher.stop)

    def _write_input(self, source, fname):
        """A copy of `source` in which no two atoms of the residue have the
        same B-factor, and the occupancies are not 1 (0.6 and 0.4 for
        altlocs A and B, 0.8 for a residue without altlocs)."""
        occupancies = {" ": 0.8, "A": 0.6, "B": 0.4}
        n = 0
        with open(source) as pdb_in, open(fname, "w") as pdb_out:
            for line in pdb_in:
                if line.startswith("ATOM") and int(line[22:26]) == self.RESI:
                    n += 1
                    line = (f"{line[:54]}{occupancies[line[16]]:6.2f}"
                            f"{8 + 0.5 * n:6.2f}{line[66:]}")
                pdb_out.write(line)
        return fname

    def _prepare(self, pdb_input, transformer):
        pdb_multi, _ = self._get_start_models("GNNAFNS")
        fmodel_mtz = self._create_fmodel(pdb_multi,
                                         high_resolution=self.D_MIN)
        args = qfit_protein.build_argparser().parse_args([
            fmodel_mtz, pdb_input,
            "--resolution", str(self.D_MIN),
            "--label", "FWT,PHIFWT",
            "--transformer", transformer,
            "--backbone-amplitude", "0.1",
            "--rotamer-neighborhood", "10",
            "-d", os.getcwd(),
        ])
        options = QFitOptions()
        options.apply_command_args(args)
        return qfit_protein.prepare_qfit_protein(options)

    def _run_residue(self, qfit):
        residues = _select_residues_to_run(qfit.structure)
        (residue,) = [r for r in residues if r.resi[0] == self.RESI]
        result = _run_qfit_residue(
            residue=residue,
            structure=qfit.structure,
            xmap=qfit.get_map_around_substructure(residue),
            options=qfit.options,
            logqueue=None,
            backbone_coor_dict=qfit._build_backbone_coor_dict(residues),
        )
        written = Structure.fromfile(qfit._get_partial_model_path(residue))
        return result, written

    def _input_conformer(self, pdb_input, altlocs=("",)):
        """The residue as a plain read of the input file has it."""
        residue = Structure.fromfile(pdb_input).extract(
            "resi", self.RESI, "==").copy()
        keep = np.flatnonzero(np.isin(residue.altloc, altlocs))
        return {
            key: getattr(residue, key)[keep]
            for key in ("name", "altloc", "coor", "b", "q")
        }

    @staticmethod
    def _by_name(arrays):
        order = np.argsort(arrays["name"], kind="stable")
        return {key: np.asarray(value)[order] for key, value in arrays.items()}

    def _as_arrays(self, structure):
        return {
            key: getattr(structure, key)
            for key in ("name", "altloc", "coor", "b", "q")
        }

    def _assert_is_input_conformer(self, written, expected):
        written = self._by_name(self._as_arrays(written))
        expected = self._by_name(expected)
        assert written["name"].tolist() == expected["name"].tolist()
        # Both were read from PDB files, so they must agree to the last digit.
        for key in ("coor", "b", "q"):
            np.testing.assert_allclose(
                written[key], expected[key], atol=1e-6, err_msg=key)
        assert written["altloc"].tolist() == expected["altloc"].tolist()

    def _check_failure_in(self, method, pdb_source, transformer,
                          altlocs=("",)):
        pdb_input = self._write_input(pdb_source, "input.pdb")
        qfit = self._prepare(pdb_input, transformer)
        sampled = mock.Mock()
        original = getattr(qfit_protein.QFitRotamericResidue, method)

        def fail(self_, *args, **kwds):
            # The state of the working residue when the job fails.
            sampled.coor = self_.residue.coor.copy()
            sampled.b = self_.residue.b.copy()
            sampled.q = self_.residue.q.copy()
            sampled.calls = True
            raise RuntimeError(f"forced failure in {method}")

        assert callable(original)
        with mock.patch.object(qfit_protein.QFitRotamericResidue, method,
                               fail):
            result, written = self._run_residue(qfit)
        assert sampled.calls is True
        expected = self._input_conformer(pdb_input, altlocs)
        self._assert_is_input_conformer(written, expected)
        assert result.endswith("1 conformer")
        return sampled, expected

    def _check_failure_after_sampling(self, transformer):
        """The MIQP fails: rotamers were sampled, the QP was solved and the
        B-factors were sampled before that."""
        _, pdb_single = self._get_start_models("GNNAFNS")
        sampled, expected = self._check_failure_in(
            "_solve_miqp", pdb_single, transformer)
        # The test is only worth something if the working residue was not
        # the input conformer any more when the job failed.
        assert not np.allclose(sampled.q, 0.8)
        return sampled, self._by_name(expected)

    def test_failure_after_sampling_qfit_transformer(self):
        self._check_failure_after_sampling("qfit")

    def test_failure_after_sampling_cctbx_transformer(self):
        self._check_failure_after_sampling("cctbx")

    def test_failure_in_setup_after_occupancy_reset(self):
        """The constructor fails after it has set the occupancy to 1."""
        _, pdb_single = self._get_start_models("GNNAFNS")
        self._check_failure_in("_update_transformer", pdb_single, "qfit")

    def test_failure_after_sampling_input_with_altlocs(self):
        """Conformer A of a residue with alternate conformers is written
        with the altloc and the occupancy it has in the input."""
        pdb_multi, _ = self._get_start_models("GNNAFNS")
        self._check_failure_in("_solve_miqp", pdb_multi, "qfit",
                               altlocs=("", "A"))

    def test_no_conformer_survives_the_clash_check(self):
        """Every sampled conformer is rejected: the residue job then scores
        the input coordinates, not the last candidate that was checked."""
        _, pdb_single = self._get_start_models("GNNAFNS")
        pdb_input = self._write_input(pdb_single, "input.pdb")
        qfit = self._prepare(pdb_input, "qfit")
        with mock.patch.object(qfit_protein.QFitRotamericResidue,
                               "is_clashing", return_value=True):
            _, written = self._run_residue(qfit)
        expected = self._by_name(self._input_conformer(pdb_input))
        written = self._by_name(self._as_arrays(written))
        assert written["name"].tolist() == expected["name"].tolist()
        assert set(written["altloc"].tolist()) == {""}
        np.testing.assert_allclose(
            written["coor"], expected["coor"], atol=1e-6)
        # B-factor sampling may scale the input B-factors by one factor.
        ratio = written["b"] / expected["b"]
        assert np.allclose(ratio, ratio[0], atol=2e-3), ratio
        assert any(abs(ratio[0] - f) < 2e-3 for f in B_SAMPLING_FACTORS)

    def test_run_leaves_no_conformer(self):
        """run() returns without a conformer, after it has sampled."""
        _, pdb_single = self._get_start_models("GNNAFNS")
        pdb_input = self._write_input(pdb_single, "input.pdb")
        qfit = self._prepare(pdb_input, "qfit")

        def run(self_):
            self_.residue.coor = self_.residue.coor + 1.0
            self_.residue.b = self_.residue.b * 1.3
            self_._coor_set = []
            self_._bs = []
            self_._occupancies = np.array([])

        with mock.patch.object(qfit_protein.QFitRotamericResidue, "run", run):
            _, written = self._run_residue(qfit)
        self._assert_is_input_conformer(
            written, self._input_conformer(pdb_input))

    def test_residue_job_falls_back_to_input_coordinates(self):
        """QFitRotamericResidue's own stand-ins for an empty conformer set
        (in _convert and in tofile) are the input coordinates and B-factors,
        not what sampling left in the residue."""
        _, pdb_single = self._get_start_models("GNNAFNS")
        pdb_input = self._write_input(pdb_single, "input.pdb")
        qfit = self._prepare(pdb_input, "qfit")
        structure = qfit.structure.copy()
        residue = structure.extract(
            "resi", self.RESI, "==")["A"].conformers[0][(self.RESI, "")]
        input_coor, input_b = residue.coor.copy(), residue.b.copy()
        job = qfit_protein.QFitRotamericResidue(
            residue, structure, qfit.get_map_around_substructure(residue),
            qfit.options)
        for write in ("convert", "tofile"):
            job.residue.coor = input_coor + 1.0
            job.residue.b = input_b * 1.3
            job._coor_set, job._bs, job._occupancies = [], [], np.array([])
            if write == "convert":
                job._convert()
            else:
                os.makedirs(job.directory_name, exist_ok=True)
                job.tofile()
            assert len(job._coor_set) == len(job._bs) == 1
            np.testing.assert_allclose(job._coor_set[0], input_coor)
            np.testing.assert_allclose(job._bs[0], input_b)
