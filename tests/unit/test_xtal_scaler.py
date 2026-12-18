import argparse
import tempfile
import copy
import os.path as op

import numpy as np
import pytest

from qfit.command_line.common_options import load_and_scale_map
from qfit.structure import Structure
from qfit.utils.mock_utils import BaseTestRunner
from qfit.xtal.scaler import MapScaler
from qfit.xtal.transformer import get_transformer
from qfit.xtal.volume import XMap


class TestMapScaler(BaseTestRunner):
    DATA = op.join(op.dirname(__file__), "..", "qfit_ligand_test")
    MTZ = op.join(DATA, "3NM0_composite_omit_map.mtz")
    PDB = op.join(DATA, "3NM0.pdb")
    MTZ2 = op.join(DATA, "5C40_composite_omit_map.mtz")
    PDB2 = op.join(DATA, "5C40.pdb")

    def _write_peptide_crystal(self, symbol, cell, axis_order):
        """
        Write the GNNAFNS peptide into an orthorhombic cell, with the
        Cartesian axes permuted as in axis_order.
        """
        peptide = op.join(op.dirname(__file__), "..", "data", "GNNAFNS_single.pdb")
        with open(peptide) as pdb_in:
            lines = [line for line in pdb_in if line.startswith("ATOM")]
        xyz = np.array([[float(line[30:38]), float(line[38:46]), float(line[46:54])]
                        for line in lines])
        # a general position, clear of the symmetry axes
        xyz += np.array([0.31, 0.27, 0.22]) * np.array([22.0, 26.0, 30.0]) - xyz.mean(axis=0)
        xyz = xyz[:, axis_order]
        pdb_out = tempfile.NamedTemporaryFile(
            suffix="-" + symbol.replace(" ", "") + ".pdb").name
        with open(pdb_out, "w") as out:
            out.write("CRYST1%9.3f%9.3f%9.3f%7.2f%7.2f%7.2f %-11s\n"
                      % (*cell, 90, 90, 90, symbol))
            for line, (x, y, z) in zip(lines, xyz):
                out.write("%s%8.3f%8.3f%8.3f%s" % (line[:30], x, y, z, line[54:]))
            out.write("END\n")
        return pdb_out

    def _scale_synthetic_crystal(self, pdb_file, transformer="qfit"):
        """Load and scale a model-derived map as qfit_protein does."""
        mtz = self._create_fmodel(pdb_file, 1.5)
        structure = Structure.fromfile(pdb_file)
        xmap = XMap.fromfile(mtz, label="FWT,PHIFWT", transformer=transformer)
        xmap = xmap.canonical_unit_cell(expand_to_p1=True)
        observed = xmap.array.copy()
        scaler = MapScaler(xmap)
        radius = 0.5 + xmap.resolution.high / 3.0
        (s, k) = scaler.scale(structure, radius=radius, transformer=transformer)
        # agreement of the model map with the map it was scaled against
        tf = scaler._get_model_transformer(structure, transformer=transformer)
        tf.mask(radius)
        mask = scaler._model_map.array > 0
        tf.reset(full=True)
        tf.density()
        cc = np.corrcoef(scaler._model_map.array[mask], observed[mask])[0, 1]
        return scaler, s, k, cc

    def test_map_scaler_non_standard_setting(self):
        """
        The same crystal in P 2 21 21 and in the standard setting P 21 21 2
        (axes a,b,c -> b,c,a) must scale the same way. The model map used to
        be built in the standard setting whatever the input, which put three
        of the four symmetry mates in the wrong place.
        """
        pdb_p22121 = self._write_peptide_crystal(
            "P 2 21 21", (22.0, 26.0, 30.0), [0, 1, 2])
        pdb_p21212 = self._write_peptide_crystal(
            "P 21 21 2", (26.0, 30.0, 22.0), [1, 2, 0])
        scaler_ns, s_ns, k_ns, cc_ns = self._scale_synthetic_crystal(pdb_p22121)
        scaler_std, s_std, k_std, cc_std = self._scale_synthetic_crystal(pdb_p21212)
        assert scaler_ns.xmap.unit_cell.space_group.short_name == "P22121"
        assert scaler_ns._model_map.unit_cell.space_group.short_name == "P22121"
        assert scaler_std._model_map.unit_cell.space_group.short_name == "P21212"
        # the model map is a model of the map it is scaled against
        assert cc_std > 0.99
        assert cc_ns > 0.99
        assert s_ns == pytest.approx(s_std, abs=0.005)
        assert k_ns == pytest.approx(k_std, abs=0.005)

    def _load_and_scale_map(self, pdb_file, mtz, expand_to_p1=None):
        """Run load_and_scale_map with the options qfit_protein defaults to."""
        options = argparse.Namespace(
            map=mtz,
            label="FWT,PHIFWT",
            resolution=None,
            transformer="qfit",
            transformer_map_coeffs=None,
            expand_to_p1=expand_to_p1,
            scale=False,
            scale_rmask=1.0,
            em=False,
            debug=False)
        return load_and_scale_map(options, Structure.fromfile(pdb_file))

    def _check_complete_map_is_kept(self, symbol, cell):
        pdb_file = self._write_peptide_crystal(symbol, cell, [0, 1, 2])
        mtz = self._create_fmodel(pdb_file, 1.5)
        reference = XMap.fromfile(mtz, label="FWT,PHIFWT", transformer="qfit")
        assert reference.is_canonical_unit_cell()
        xmap = self._load_and_scale_map(pdb_file, mtz)
        assert xmap.is_canonical_unit_cell()
        assert xmap.shape == reference.shape
        np.testing.assert_array_equal(xmap.array, reference.array)
        # --no-expand-to-p1 is the same as the default
        xmap_off = self._load_and_scale_map(pdb_file, mtz, expand_to_p1=False)
        np.testing.assert_array_equal(xmap_off.array, reference.array)

    def test_load_and_scale_map_keeps_complete_map(self):
        """
        A map computed from map coefficients covers the unit cell and must
        reach qFit unchanged. It used to be re-expanded to P1 by default,
        which moves density by up to a voxel when a symmetry operation does
        not map grid points onto grid points.
        """
        # 2-fold screw axes along grid dimensions with an odd point count
        self._check_complete_map_is_kept("P 21 21 21", (23.3, 27.1, 31.7))

    def test_load_and_scale_map_keeps_complete_map_unaffected_grid(self):
        """Same, on a grid that the symmetry maps onto itself."""
        self._check_complete_map_is_kept("P 21 21 21", (22.0, 26.0, 30.0))

    def test_load_and_scale_map_expand_to_p1_on_request(self):
        """--expand-to-p1 still forces the (inexact) expansion."""
        pdb_file = self._write_peptide_crystal(
            "P 21 21 21", (23.3, 27.1, 31.7), [0, 1, 2])
        mtz = self._create_fmodel(pdb_file, 1.5)
        reference = XMap.fromfile(mtz, label="FWT,PHIFWT", transformer="qfit")
        xmap = self._load_and_scale_map(pdb_file, mtz, expand_to_p1=True)
        assert xmap.shape == reference.shape
        assert xmap.array is not reference.array
        cc = np.corrcoef(xmap.array.ravel(), reference.array.ravel())[0, 1]
        # documents the damage the default no longer does
        assert cc < 0.99

    def test_map_scaler_water_synthetic_data(self):
        transformer = "qfit"
        pdb_tmp = self._get_water_pdb()
        mtz_out = tempfile.NamedTemporaryFile(suffix="-water-fmodel.mtz").name
        self._create_fmodel(pdb_tmp, 1.0, mtz_out)
        xmap1 = XMap.fromfile(mtz_out, label="FWT,PHIFWT", transformer=transformer)
        xmap_start = copy.deepcopy(xmap1)
        structure = Structure.fromfile(pdb_tmp)
        scaler = MapScaler(xmap1)
        (s, k) = scaler.scale(structure, transformer=transformer)
        # XXX I wish I understood where these numbers come from
        assert s == pytest.approx(0.327, abs=0.001)
        assert k == pytest.approx(0.056, abs=0.001)
        # test qfit transformer
        xmap_qfit = XMap.fromfile(mtz_out, label="FWT,PHIFWT", transformer=transformer)
        scaler_qfit = MapScaler(xmap_qfit)
        (s, k) = scaler_qfit.scale(structure, transformer=transformer)
        assert s == pytest.approx(0.32, abs=0.01)
        assert k == pytest.approx(0.056, abs=0.001)
        # test fft transformer
        xmap2 = XMap.fromfile(mtz_out, label="FWT,PHIFWT", transformer=transformer)
        scaler_fft = MapScaler(xmap2)
        (s, k) = scaler_fft.scale(structure, enable_fft=True, transformer=transformer)
        assert s == pytest.approx(0.32, abs=0.01)
        assert k == pytest.approx(0.056, abs=0.001)
        # density recycling
        xmap3 = copy.deepcopy(xmap_start)
        tx = get_transformer(transformer, structure, xmap3)
        tx.reset(full=True)
        tx.density()
        scaler3 = MapScaler(xmap3)
        (s, k) = scaler3.scale(structure, transformer=transformer)
        assert s == pytest.approx(1.0, abs=0.001)
        # FIXME why does k = 0.138?
        #assert k == pytest.approx(0.0, abs=0.0001)

    def test_map_scaler_tripeptide_synthetic_data(self):
        transformer = "cctbx"
        pdb_multi = op.join(self.DATA, "..", "data", "AKA_p6322_3conf.pdb")
        fmodel_mtz = self._create_fmodel(pdb_multi, high_resolution=0.8)
        xmap1 = XMap.fromfile(fmodel_mtz, label="FWT,PHIFWT", transformer=transformer)
        structure = Structure.fromfile(pdb_multi)
        scaler = MapScaler(xmap1)
        (s, k) = scaler.scale(structure)
        assert s == pytest.approx(0.2513, abs=0.001)
        assert k == pytest.approx(0.0480, abs=0.002)
        # test qFit transformer
        xmap_qfit = XMap.fromfile(fmodel_mtz, label="FWT,PHIFWT",
                                  transformer=transformer)
        scaler_qfit = MapScaler(xmap_qfit)
        (s, k) = scaler_qfit.scale(structure, transformer=transformer)
        # these were 0.235 and 0.103 while the CCTBX model density had an
        # extra B-factor, no resolution limit and no symmetry copies; they
        # now agree with the values from the qFit transformer above
        assert s == pytest.approx(0.2514, abs=0.01)
        assert k == pytest.approx(0.0426, abs=0.001)
        # test fft transformer
        xmap2 = XMap.fromfile(fmodel_mtz, label="FWT,PHIFWT", transformer=transformer)
        scaler_fft = MapScaler(xmap2)
        (s, k) = scaler_fft.scale(structure, enable_fft=True)
        assert s == pytest.approx(0.251, abs=0.01)
        assert k == pytest.approx(0.048, abs=0.002)
        # density recycling
        xmap3 = copy.deepcopy(xmap1)
        tx = get_transformer(transformer, structure, xmap3)
        tx.reset(full=True)
        tx.density()
        scaler3 = MapScaler(xmap3)
        (s, k) = scaler3.scale(structure, transformer=transformer)
        assert s == pytest.approx(1.0, abs=0.001)
        assert k == pytest.approx(0.0, abs=0.002)

    def test_map_scaler_3nm0(self):
        structure = Structure.fromfile(self.PDB)
        xmap = XMap.fromfile(self.MTZ, label="2FOFCWT,PH2FOFCWT", transformer="cctbx")
        scaler = MapScaler(xmap)
        (s, k) = scaler.scale(structure, transformer="cctbx")
        # these were 0.18 and 0.4908 before the CCTBX model density was
        # limited to the resolution of the map and given its symmetry
        # copies; compare test_map_scaler_qfit_3nm0
        assert s == pytest.approx(0.1854, abs=0.001)
        assert k == pytest.approx(0.5136, abs=0.0001)
        # density recycling
        xmap2 = copy.deepcopy(xmap)
        tx = get_transformer("cctbx", structure, xmap2)
        tx.reset(full=True)
        tx.density()
        scaler2 = MapScaler(xmap2)
        (s, k) = scaler2.scale(structure, transformer="cctbx")
        assert s == 1.0
        assert k == 0.0

    def test_map_scaler_qfit_3nm0(self):
        structure = Structure.fromfile(self.PDB)
        xmap = XMap.fromfile(self.MTZ, label="2FOFCWT,PH2FOFCWT")
        scaler = MapScaler(xmap)
        (s, k) = scaler.scale(structure, transformer="qfit")
        assert s == pytest.approx(0.185, abs=0.001)
        assert k == pytest.approx(0.512, abs=0.01)

    def test_map_scaler_5c40(self):
        structure = Structure.fromfile(self.PDB2)
        xmap = XMap.fromfile(self.MTZ2, label="2FOFCWT,PH2FOFCWT")
        scaler = MapScaler(xmap)
        radius = 0.5 + xmap.resolution.high / 3.0
        (s, k) = scaler.scale(structure, radius=radius, transformer="cctbx")
        # these were 0.3287 and 0.418, see test_map_scaler_3nm0; compare
        # test_map_scaler_qfit_5c40
        assert s == pytest.approx(0.3276, abs=0.001)
        assert k == pytest.approx(0.481, abs=0.001)

    def test_map_scaler_qfit_5c40(self):
        structure = Structure.fromfile(self.PDB2)
        xmap = XMap.fromfile(self.MTZ2,
                             label="2FOFCWT,PH2FOFCWT",
                             transformer="qfit")
        scaler = MapScaler(xmap)
        (s, k) = scaler.scale(structure, transformer="qfit")
        assert s == pytest.approx(0.3228, abs=0.001)
        assert k == pytest.approx(0.488, abs=0.01)
