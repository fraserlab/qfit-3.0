import tempfile
import time
import os

import numpy as np
import pytest

from qfit.structure import Structure
from qfit.xtal.transformer import get_transformer, FFTTransformer
from qfit.xtal.volume import XMap

from .base_test_case import UnitBase


class TransformerUnitBase(UnitBase):
    """base class for core tests run with all transformer classes"""
    IMPLEMENTATION = None

    def _get_transformer(self, *args, **kwds):
        return get_transformer(self.IMPLEMENTATION, *args, **kwds)

    def _load_qfit_inputs(self, pdb_file, mtz_file):
        structure = Structure.fromfile(pdb_file)
        xmap = XMap.fromfile(mtz_file, label="FWT,PHIFWT",
                             transformer=self.IMPLEMENTATION)
        return structure, xmap

    def _get_lys_3mer_p6322_fmodel(self):
        pdb_multi = self._get_file_path("AKA_p6322_3conf.pdb")
        fmodel_mtz = self._create_fmodel(pdb_multi, high_resolution=0.8)
        return pdb_multi, fmodel_mtz

    def _run_transformer(self, structure, xmap, cc_min=0.99):
        rmask = 0.5 + xmap.resolution.high / 3.0  # from qfit.py
        xmap_orig = xmap.array.copy()
        t = self._get_transformer(structure, xmap)
        t.reset(full=True)
        t.mask(rmax=rmask)
        mask = t.get_masked_selection()
        t.reset(full=True)
        t.density()
        xmap_new = t.xmap.array
        ccs = np.corrcoef(xmap_new[mask].flatten(), xmap_orig[mask].flatten())
        assert ccs[0][1] >= cc_min

    def _run_all(self, pdb_multi, d_min, cc_min=0.99):
        fmodel_mtz = self._create_fmodel(pdb_multi, high_resolution=d_min)
        structure, xmap = self._load_qfit_inputs(pdb_multi, fmodel_mtz)
        self._run_transformer(structure, xmap, cc_min)

    def _run_3mer(self, peptide_name, d_min, cc_min=0.99):
        pdb_multi, pdb_single = self._get_start_models(peptide_name)
        self._run_all(pdb_multi, d_min, cc_min=cc_min)

    def _run_transformer_rebuilt_3mer(self, resname, d_min=1.5, cc_min=1.0):
        pdb_multi, pdb_single = self._create_mock_multi_conf_3mer(resname)
        fmodel_mtz = self._create_fmodel(pdb_multi, high_resolution=d_min)
        structure, xmap = self._load_qfit_inputs(pdb_multi, fmodel_mtz)
        ssub = structure.extract("resi", 2)
        xsub = xmap.extract(ssub.coor)
        self._run_transformer(ssub, xsub, cc_min)


class TestTransformerCctbx(TransformerUnitBase):
    IMPLEMENTATION = "cctbx"
    # TODO figure out why these values are lower than in the qfit version
    MIN_CC_GLU = 0.929
    MIN_CC_LYS = 0.928
    MIN_CC_TRP = 0.934

    @pytest.mark.fast
    def test_transformer_3mer_ser_p21(self):
        self._run_3mer("ASA", d_min=1.5)

    @pytest.mark.fast
    def test_transformer_3mer_lys_p21(self):
        self._run_3mer("AKA", d_min=1.2, cc_min=0.935)

    def test_transformer_3mer_lys_p6322(self):
        pdb_multi, fmodel_mtz = self._get_lys_3mer_p6322_fmodel()
        structure, xmap = self._load_qfit_inputs(pdb_multi, fmodel_mtz)
        self._run_transformer(structure, xmap, cc_min=0.85)

    def test_transformer_rebuilt_tripeptide_glu(self):
        self._run_transformer_rebuilt_3mer("GLU", cc_min=self.MIN_CC_GLU)

    def test_transformer_rebuilt_tripeptide_lys(self):
        self._run_transformer_rebuilt_3mer("LYS", cc_min=self.MIN_CC_LYS)

    def test_transformer_rebuilt_tripeptide_ser(self):
        self._run_transformer_rebuilt_3mer("SER", cc_min=0.899)

    def test_transformer_rebuilt_tripeptide_trp(self):
        self._run_transformer_rebuilt_3mer("TRP", cc_min=self.MIN_CC_TRP)


class TestTransformerQfit(TestTransformerCctbx):
    IMPLEMENTATION = "qfit"
    # XXX see note above
    MIN_CC_GLU = 0.94
    MIN_CC_LYS = 0.945
    MIN_CC_TRP = 0.95


@pytest.mark.skip(reason="Not applicable")
class TestFFTTransformer(TestTransformerCctbx):
    IMPLEMENTATION = "fft"

    def _run_transformer_rebuilt_3mer(self, *args, **kwds):
        pytest.skip("not applicable to this class")


class TestCctbxMasking(TransformerUnitBase):
    IMPLEMENTATION = "cctbx"

    def test_transformer_mask_water_p1(self):
        """
        Test mask calculations at different resolutions, for a single water
        molecule (without hydrogens) in an asymmetrical P1 box.
        """
        pdb_file = self._get_water_pdb()
        RESO = [1.0, 1.5, 2.0]
        SHAPES = [(18, 24, 25), (12, 15, 18), (9, 12, 15)]
        # XXX these are the original output (as number of masked grid points)
        # of the old implementation using the mask_points C extension, with
        # the rmask as determined below.  they are reproducible using the
        # CCTBX around_atoms mask implementation
        SIZES = [206, 110, 88]
        for d_min, shape, msize in zip(RESO, SHAPES, SIZES):
            fmodel_mtz = self._create_fmodel(pdb_file, high_resolution=d_min)
            structure, xmap = self._load_qfit_inputs(pdb_file, fmodel_mtz)
            assert xmap.n_real() == shape
            t = self._get_transformer(structure, xmap)
            rmask = 0.5 + d_min / 3.0  # from qfit.py
            t.reset(full=True)
            t.mask(rmax=rmask)
            mask = t.xmap.array > 0
            assert np.sum(mask) == msize
            # repeat with extracted map - masked area should have same size
            # XXX note that the padding here is less than default, to deal
            # with the artifically small unit cell
            xsub = xmap.extract(structure.coor, padding=2.0)
            assert xsub.n_real() != shape
            t2 = self._get_transformer(structure, xsub)
            t2.reset(full=True)
            t2.mask(rmax=rmask)
            mask2 = t2.xmap.array > 0
            assert np.sum(mask2) == msize

    def test_transformer_mask_p21(self):
        """
        Test mask calculation at various resolutions and radii, using the
        central Ser residue in a 3-mer in a P21 box.
        """
        pdb_multi, pdb_single = self._get_start_models("ASA")
        RESOLUTIONS = [1.0, 2.0]
        SHAPES = [(38, 36, 39), (20, 19, 22)]
        # XXX these are values if symmetry is applied
        #MASKS = [(2682, 7362, 11132), (351, 991, 1497)]
        MASKS = [(1341, 3700, 5650), (176, 495, 749)]
        RMAXES = (0.8333333333, 1.25, 1.5)
        for d_min, shape, masks in zip(RESOLUTIONS, SHAPES, MASKS):
            fmodel_mtz = self._create_fmodel(pdb_multi, high_resolution=d_min)
            structure, xmap = self._load_qfit_inputs(pdb_multi, fmodel_mtz)
            ssub = structure.extract("resi", 2)
            assert str(ssub.crystal_symmetry.space_group_info()) == "P 1 21 1"
            xsub = xmap.extract(ssub.coor)
            #xsub.tofile("ASA_extract.ccp4")
            assert xsub.n_real() == shape
            t = self._get_transformer(ssub, xsub)
            for rmax, mask_size in zip(RMAXES, masks):
                t.reset(full=True)
                t.mask(rmax=rmax)
                #t.xmap.tofile(f"ASA_mask_{impl}.ccp4")
                mask = t.xmap.array > 0
                assert np.sum(mask) == mask_size


class TestCctbxDensityResolution(TransformerUnitBase):
    """
    The CCTBX density must be the density a map at the resolution of the
    data shows: no extra B-factor left in from the sampling, and the same
    series termination.
    """
    IMPLEMENTATION = "cctbx"

    def _get_p1_inputs(self, d_min):
        # P1, so that every atom in the cell is in the model density
        pdb_multi, _ = self._get_start_models("GNNAFNS")
        pdb_p1 = tempfile.NamedTemporaryFile(suffix="-p1.pdb").name
        with open(pdb_multi) as pdb_in, open(pdb_p1, "w") as pdb_out:
            for line in pdb_in:
                if line.startswith("CRYST1"):
                    line = line[:55] + "P 1\n"
                pdb_out.write(line)
        fmodel_mtz = self._create_fmodel(pdb_p1, high_resolution=d_min)
        return self._load_qfit_inputs(pdb_p1, fmodel_mtz)

    def _get_qfit_transformer(self, structure, xmap):
        # the arguments qfit.py passes when the resolution is known
        return self._get_transformer(
            structure, xmap.zeros_like(xmap),
            smax=1 / (2 * xmap.resolution.high),
            smin=1 / (2 * xmap.resolution.low),
            simple=False)

    def _get_mask(self, transformer, d_min):
        transformer.reset(full=True)
        transformer.mask(rmax=0.5 + d_min / 3.0)
        mask = transformer.xmap.array > 0
        transformer.reset(full=True)
        return mask

    def test_density_reproduces_fmodel_map(self):
        # before the fix: 0.997, 0.936, 0.830 and 0.782
        for d_min in (1.0, 1.8, 2.5, 3.0):
            structure, xmap = self._get_p1_inputs(d_min)
            t = self._get_qfit_transformer(structure, xmap)
            mask = self._get_mask(t, d_min)
            density = t.density()
            cc = np.corrcoef(density[mask], xmap.array[mask])[0, 1]
            assert cc > 0.999, f"d_min={d_min} cc={cc}"
            # same answer when the limits come from the map itself
            t2 = self._get_transformer(structure, xmap.zeros_like(xmap))
            np.testing.assert_allclose(t2.density(), density, atol=1e-10)

    def test_density_is_on_absolute_scale(self):
        # the constant term is kept: the density integrates to the number
        # of electrons in the model
        structure, xmap = self._get_p1_inputs(1.8)
        t = self._get_qfit_transformer(structure, xmap)
        density = t.density()
        xrs = structure.to_xray_structure(active_only=True)
        xrs.scattering_type_registry(table="n_gaussian")
        n_electrons = xrs.f_000()
        voxel_volume = xrs.unit_cell().volume() / density.size
        # (the sampling drops the far tails of the atoms, about 1.5%)
        assert density.sum() * voxel_volume == pytest.approx(n_electrons, rel=0.02)

    def test_density_full_cell_includes_symmetry_copies(self):
        # a map of the whole unit cell holds every symmetry copy of the
        # model; before the fix only the input copy was in the model map
        # (cc 0.975 for this case, masked around the input copy alone)
        pdb_multi, _ = self._get_start_models("GNNAFNS")
        fmodel_mtz = self._create_fmodel(pdb_multi, high_resolution=1.8)
        structure, xmap = self._load_qfit_inputs(pdb_multi, fmodel_mtz)
        assert str(structure.crystal_symmetry.space_group_info()) == "P 1 21 1"
        assert xmap.is_canonical_unit_cell()
        t = self._get_qfit_transformer(structure, xmap)
        mask = self._get_mask(t, 1.8)
        density = t.density()
        # the whole map, not only the region around the atoms
        cc = np.corrcoef(density.ravel(), xmap.array.ravel())[0, 1]
        assert cc > 0.999, cc
        xrs = structure.to_xray_structure(active_only=True)
        xrs.scattering_type_registry(table="n_gaussian")
        voxel_volume = xrs.unit_cell().volume() / density.size
        assert density.sum() * voxel_volume == pytest.approx(
            xrs.f_000(), rel=0.02)
        # the mask covers both copies
        n_one_copy = self._get_mask_one_copy(structure, xmap, 1.8).sum()
        assert mask.sum() > 1.9 * n_one_copy
        # conformers go through the same expansion
        (density2,) = t.get_conformers_densities(
            [structure.coor], [structure.b])
        np.testing.assert_allclose(density2, density, atol=1e-10)
        mask2 = t.get_conformers_mask([structure.coor], 0.5 + 1.8 / 3.0)
        assert np.array_equal(mask2, mask)

    def _get_mask_one_copy(self, structure, xmap, d_min):
        # mask of the input copy alone, from a box that is not the unit cell
        box = xmap.extract(structure.coor, padding=3.0)
        t = self._get_qfit_transformer(structure, box)
        return self._get_mask(t, d_min)

    def test_density_in_extracted_map(self):
        # qFit computes densities on a box cut out of the map; the result
        # must be the density of the same atoms in the full cell
        for d_min in (1.0, 1.8, 3.0):
            structure, xmap = self._get_p1_inputs(d_min)
            residue = structure.extract("resi", 5)
            t_full = self._get_qfit_transformer(residue, xmap)
            t_full.density()
            expected = t_full.xmap.extract(residue.coor, padding=8.0).array
            t_box = self._get_qfit_transformer(
                residue, xmap.extract(residue.coor, padding=8.0))
            mask = self._get_mask(t_box, d_min)
            density = t_box.density()
            cc = np.corrcoef(density[mask], expected[mask])[0, 1]
            assert cc > 0.997, f"d_min={d_min} cc={cc}"
            # and get_conformers_densities gives the same array
            (density2,) = t_box.get_conformers_densities(
                [residue.coor], [residue.b])
            np.testing.assert_allclose(density2, density, atol=1e-10)

    def test_conformers_local_densities(self):
        # qFit reads the density of a conformer only inside the mask of the
        # conformers, so it is computed on the part of the box that holds
        # them; there it must be what the whole box gives
        for d_min in (1.0, 1.8, 3.0):
            structure, xmap = self._get_p1_inputs(d_min)
            residue = structure.extract("resi", 5)
            t = self._get_qfit_transformer(
                residue, xmap.extract(residue.coor, padding=8.0))
            rmask = 0.5 + d_min / 3.0
            rng = np.random.default_rng(0)
            coor_set = [residue.coor + rng.normal(0, 0.2, residue.coor.shape)
                        for _ in range(3)]
            b_set = [residue.b, residue.b * 0.5, residue.b * 1.5]
            mask = t.get_conformers_mask(coor_set, rmask)
            assert t._get_local_fft_box(coor_set, rmask) is not None
            full = list(t.get_conformers_densities(coor_set, b_set))
            local = list(t.get_conformers_local_densities(
                coor_set, b_set, rmask))
            assert len(local) == 3
            for d_full, d_local in zip(full, local):
                assert d_local.shape == d_full.shape == mask.shape
                # the two differ by what comes back in through the faces of
                # their periodic grids, which the margin keeps small
                np.testing.assert_allclose(
                    d_local[mask], d_full[mask], atol=0.03)
                cc = np.corrcoef(d_local[mask], d_full[mask])[0, 1]
                assert cc > 0.999, f"d_min={d_min} cc={cc}"
                assert d_full[mask].max() > 1.0
            # nothing is computed far from the atoms
            assert (local[0] == 0).mean() > 0.3

    def test_conformers_local_densities_whole_cell(self):
        # in a map of the whole unit cell the grid is the crystal's, and
        # the density is computed on all of it
        pdb_multi, _ = self._get_start_models("GNNAFNS")
        fmodel_mtz = self._create_fmodel(pdb_multi, high_resolution=1.8)
        structure, xmap = self._load_qfit_inputs(pdb_multi, fmodel_mtz)
        assert xmap.is_canonical_unit_cell()
        t = self._get_qfit_transformer(structure, xmap)
        (full,) = t.get_conformers_densities([structure.coor], [structure.b])
        (local,) = t.get_conformers_local_densities(
            [structure.coor], [structure.b], 1.1)
        np.testing.assert_array_equal(local, full)

    def test_density_in_extracted_map_below_first_reflection(self):
        # The crystal has no Fourier terms between F(000) and its first
        # reflection, so the low-resolution limit must not take anything
        # out of a box there.  A 6 A cell with data from 6 A makes the
        # effect large: with the limit applied to every term of the box
        # beyond 6 A, the density of the box is about 0.3 e/A^3 below that
        # of the full cell around the atoms.
        pdb_multi, _ = self._get_serine_monomer_inputs()
        d_min = 1.5
        fmodel_mtz = self._create_fmodel(pdb_multi, high_resolution=d_min)
        structure, xmap = self._load_qfit_inputs(pdb_multi, fmodel_mtz)
        assert xmap.resolution.low == pytest.approx(6.0, abs=0.01)
        t_full = self._get_qfit_transformer(structure, xmap)
        t_full.density()
        expected = t_full.xmap.extract(structure.coor, padding=8.0).array
        t_box = self._get_qfit_transformer(
            structure, xmap.extract(structure.coor, padding=8.0))
        mask = self._get_mask(t_box, d_min)
        density = t_box.density()
        difference = density[mask] - expected[mask]
        # what is left are the copies in the neighbouring cells, which the
        # box does not have
        assert abs(difference.mean()) < 0.03, difference.mean()
        assert np.abs(difference).max() < 0.15, np.abs(difference).max()

    def test_density_in_extracted_map_keeps_low_resolution_limit(self):
        # reflections that the crystal has but the map lacks are still
        # removed from a box
        structure, xmap = self._get_p1_inputs(1.8)
        residue = structure.extract("resi", 5)
        box = xmap.extract(residue.coor, padding=8.0)
        t_all = self._get_qfit_transformer(residue, box)
        density_all = t_all.density().copy()
        first = 1 / np.sqrt(t_all._get_first_reflection_d_star_sq())
        uc = xmap.unit_cell.to_cctbx()
        assert first == pytest.approx(
            max(uc.d(hkl) for hkl in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]),
            rel=1e-3)
        box.resolution.low = 4.0
        t_cut = self._get_qfit_transformer(residue, box)
        density_cut = t_cut.density()
        _, fourier_filter = t_cut._get_fourier_filter(
            t_cut._get_xray_structure_in_box(fft_grid=True)[0].unit_cell(),
            t_cut._get_fft_n_real())
        # the constant term and its neighbours below the first reflection
        # are kept, the range from there to 4 A is not
        assert fourier_filter[0, 0, 0] == 1.0
        assert fourier_filter[1, 0, 0] > 0
        assert (fourier_filter == 0).sum() > (
            t_all._get_fourier_filter(
                t_all._get_xray_structure_in_box(fft_grid=True)[0].unit_cell(),
                t_all._get_fft_n_real())[1] == 0).sum()
        assert not np.allclose(density_cut, density_all, atol=1e-3)

    def test_density_without_resolution(self):
        # nothing to limit the density to: plain sum of the atoms
        structure, xmap = self._get_p1_inputs(1.8)
        xmap.resolution.high = None
        xmap.resolution.low = None
        t = self._get_transformer(structure, xmap.zeros_like(xmap))
        density = t.density()
        assert density.min() >= 0
        reference = self._get_qfit_like_simple(structure, xmap)
        cc = np.corrcoef(density.ravel(), reference.ravel())[0, 1]
        assert cc > 0.999

    def _get_qfit_like_simple(self, structure, xmap):
        t = get_transformer("qfit", structure, xmap.zeros_like(xmap),
                            simple=True)
        t.initialize()
        t.reset(full=True)
        t.density()
        return t.xmap.array


@pytest.mark.skip(reason="Incompatible map gridding")
class TestCompareTransformers(TransformerUnitBase):
    # TODO change this to "cctbx"
    IMPLEMENTATION = "qfit"

    def _run_fft_transformer(self, pdb_multi, mtz_file, cc_min=0.9):
        structure, xmap = self._load_qfit_inputs(pdb_multi, mtz_file)
        map_data = xmap.array.copy().flatten()
        transformer = FFTTransformer(structure, xmap)
        assert transformer.hkl is not None
        transformer.reset(full=True)
        transformer.density()
        map_data2 = xmap.array.copy().flatten()
        assert np.corrcoef(map_data, map_data2)[0][1] > cc_min
        return transformer

    def _run_all_fft(self, peptide_name, d_min, cc_min=0.99):
        pdb_multi, pdb_single = self._get_start_models(peptide_name)
        fmodel_mtz = self._create_fmodel(pdb_multi, high_resolution=d_min)
        self._run_fft_transformer(pdb_multi, fmodel_mtz, cc_min)

    @pytest.mark.fast
    def test_fft_transformer_water_p1(self):
        pdb_file = self._get_water_pdb()
        fmodel_mtz = self._create_fmodel(pdb_file, high_resolution=1.5)
        t1 = self._run_fft_transformer(pdb_file, fmodel_mtz)
        structure, xmap = self._load_qfit_inputs(pdb_file, fmodel_mtz)
        t2 = self._get_transformer(structure, xmap)
        t2.reset(full=True)
        t2.density()
        ccs = np.corrcoef(t1.xmap.array.flatten(), t2.xmap.array.flatten())
        assert ccs[0][1] > 0.969

    @pytest.mark.fast
    def test_fft_transformer_3mer_ser_p21(self):
        self._run_all_fft("ASA", 1.5, cc_min=0.992)

    @pytest.mark.fast
    def test_fft_transformer_3mer_lys_p21(self):
        self._run_all_fft("AKA", 1.2, cc_min=0.915)

    def test_fft_transformer_3mer_lys_p6322(self):
        pdb_multi, fmodel_mtz = self._get_lys_3mer_p6322_fmodel()
        self._run_fft_transformer(pdb_multi, fmodel_mtz, cc_min=0.88)

    # TODO figure out why this works much worse with cctbx transform
    @pytest.mark.fast
    def test_fft_transformer_3mer_trp_3conf_p21(self):
        pdb_multi = self._get_file_path("AWA_3conf.pdb")
        pdb_single = self._get_file_path("AWA_single.pdb")
        fmodel_mtz = self._create_fmodel(pdb_multi, high_resolution=2.0)
        self._run_fft_transformer(pdb_multi, fmodel_mtz)
        structure, xmap = self._load_qfit_inputs(pdb_multi, fmodel_mtz)
        assert np.all(xmap.unit_cell_shape == [30, 20, 40])
        assert xmap.n_real() == (30, 20, 40)
        ssub = structure.extract("resi", 1)
        coor = ssub.coor
        assert len(coor) == 5
        xsub = xmap.extract(coor)
        assert np.all(xsub.unit_cell_shape == xmap.unit_cell_shape)
        assert xsub.n_real() == (18, 17, 18)
        assert np.all(xsub.offset == [-4, -3, -5])
        xsub_orig = xsub.array.copy()
        MASKED_MIN_CC = 0.79
        self._run_transformer(ssub, xsub, MASKED_MIN_CC)

    def test_fft_transformer_ser_monomer_space_groups(self):
        """
        Test transformer behavior with a Ser monomer in several different
        space groups.
        """
        for pdb_multi, pdb_single in self._get_all_serine_monomer_crystals():
            fmodel_mtz = self._create_fmodel(pdb_multi, high_resolution=1.4)
            self._run_fft_transformer(pdb_multi, fmodel_mtz, 0.86)


class TestTransformerBenchmark(TransformerUnitBase):
    """
    Supplemental tests for performance-tuning the Transformer class.
    """
    IMPLEMENTATION = "cctbx"
    # NOTE The choice of cutoffs here is arbitrary: the point is to
    # get sufficiently long runtimes that we can test implementation
    # differences, but short enough that don't waste too much time
    # waiting for tests to run, and enough flexibility to trigger
    # failures deliberately for benchmarking purposes.  500 to 2000
    # conformers seems like a good target for manual testing of code
    # improvements.  The current defaults are deliberately very
    # generous to avoid test noise, but could be made much stricter.
    PEPTIDE = "AFA"
    NCONFS = int(os.environ.get("QFIT_TEST_NCONFS", 50))
    T_MAX = float(os.environ.get("QFIT_TEST_MAX_RUNTIME_SECONDS", 10))
    D_MIN = float(os.environ.get("QFIT_TEST_DMIN", 1.0))

    def _get_inputs_for_benchmark(self):
        pdb_multi, pdb_single = self._get_start_models(self.PEPTIDE)
        fmodel_mtz = self._create_fmodel(pdb_multi, high_resolution=self.D_MIN)
        structure, xmap = self._load_qfit_inputs(pdb_single, fmodel_mtz)
        residue = list(structure.residues)[1]
        xsub = xmap.extract(residue.coor, padding=8.0)
        tf = self._get_transformer(residue, xsub)
        return tf

    def test_transformer_get_conformers_mask_runtime(self):
        """
        Test runtime of Transformer.get_conformers_mask()
        """
        tf = self._get_inputs_for_benchmark()
        coor_set = [tf.structure.coor for i in range(self.NCONFS)]
        t1 = time.time()
        tf.get_conformers_mask(coor_set, 1.0)
        t2 = time.time()
        t_elapsed = t2 - t1
        assert t_elapsed < self.T_MAX, \
            f"Transformer.get_conformers_mask(): {t_elapsed:.3f} seconds"

    def test_transformer_get_conformers_densities_runtime(self):
        """
        Test runtime of Transformer.get_conformers_densities()
        """
        tf = self._get_inputs_for_benchmark()
        coor_set = [tf.structure.coor for i in range(self.NCONFS)]
        bs = [tf.structure.b for i in range(self.NCONFS)]
        t1 = time.time()
        for _ in tf.get_conformers_densities(coor_set, bs):
            pass
        t2 = time.time()
        t_elapsed = t2 - t1
        assert t_elapsed < self.T_MAX, \
            f"Transformer.get_conformers_densities(): {t_elapsed:.3f} seconds"


class TestLegacyTransformerOriginCheck(UnitBase):

    def test_origin_is_zero_matches_allclose(self):
        # _coor_to_grid_coor tested np.allclose(xmap.origin, 0) on every call
        from types import SimpleNamespace
        from qfit.xtal.legacy_transformer import Transformer
        transformer = Transformer.__new__(Transformer)
        origins = [
            np.zeros(3), np.array([0.0, 0.0, 1e-8]), np.array([1e-8, -1e-8, 0]),
            np.array([0.0, np.nextafter(1e-8, 1), 0.0]),
            np.array([-np.nextafter(1e-8, 1), 0.0, 0.0]),
            np.array([1.0, 0.0, 0.0]), np.array([0.0, -12.5, 3.0]),
            np.array([np.nan, 0.0, 0.0]), np.array([0.0, np.inf, 0.0]),
            np.array([0.0, 0.0, -np.inf]), np.array([-0.0, 5e-324, -5e-324]),
            # other kinds of origin go to np.allclose itself
            np.zeros(3, dtype=np.float32), np.array([0, 0, 1]), (0, 0, 0),
            [0.0, 2.0, 0.0], np.zeros((1, 3)), np.float64(0.0),
        ]
        for origin in origins:
            transformer.xmap = SimpleNamespace(origin=origin)
            result = transformer._origin_is_zero()
            assert bool(result) == bool(np.allclose(origin, 0)), origin
        # the origin is read on every call, not remembered
        transformer.xmap = SimpleNamespace(origin=np.zeros(3))
        assert transformer._origin_is_zero()
        transformer.xmap.origin[1] = 4.0
        assert not transformer._origin_is_zero()


class TestConvertMaskedValues(UnitBase):

    def test_models_match_boolean_mask_extraction(self):
        # _convert takes the masked grid points of each density by flat
        # index; this must give what density[mask] gave
        from types import SimpleNamespace
        from qfit.qfit import _BaseQFit
        rng = np.random.default_rng(0)
        shape = (7, 9, 11)
        mask = rng.random(shape) < 0.3
        target = rng.normal(size=shape)
        densities = [rng.normal(size=shape) for _ in range(4)]
        # one density that is not C-contiguous
        densities.append(np.asfortranarray(rng.normal(size=shape)))
        densities.append(rng.normal(size=shape[::-1]).T)
        nconf = len(densities)

        class _Transformer:
            def get_conformers_mask(self, coor_set, rmask):
                return mask

            def get_conformers_densities(self, coor_set, b_set):
                yield from densities

        for bulk in (0.3, -10.0):
            fake = SimpleNamespace(
                _coor_set=[np.zeros((2, 3))] * nconf,
                _bs=[np.zeros(2)] * nconf,
                _occupancies=[1.0] * nconf,
                _transformer=_Transformer(),
                _rmask=1.0,
                xmap=SimpleNamespace(array=target),
                options=SimpleNamespace(bulk_solvent_level=bulk),
            )
            _BaseQFit._convert(fake)
            assert np.array_equal(fake._target, target[mask])
            expected = np.array([np.maximum(d[mask], bulk) for d in densities])
            assert fake._models.dtype == expected.dtype
            assert np.array_equal(fake._models, expected)


class TestRadialDensityEquivalence(UnitBase):

    @staticmethod
    def _reference_radial_density(transformer, element, bfactor):
        """Transformer._radial_density when it called fixed_quad per radius."""
        from scipy.integrate import fixed_quad
        r = np.arange(0, transformer.rmax + transformer.rstep + 1,
                      transformer.rstep)
        density = np.zeros_like(r)
        for n, x in enumerate(r):
            asf = transformer._asf[element.capitalize()]
            args = (x, asf, bfactor, transformer.em)
            integrand, _ = fixed_quad(
                transformer._scattering_integrand, transformer.smin,
                transformer.smax, args=args, n=50)
            density[n] = integrand
        return r, density

    def test_tables_identical_to_fixed_quad_per_radius(self):
        from qfit.xtal import legacy_transformer
        from qfit.xtal.legacy_transformer import Transformer
        from qfit.xtal.atomsf import (ATOM_STRUCTURE_FACTORS,
                                      ELECTRON_SCATTERING_FACTORS)
        rng = np.random.default_rng(0)
        cases = []
        for em, table in ((False, ATOM_STRUCTURE_FACTORS),
                          (True, ELECTRON_SCATTERING_FACTORS)):
            for element in ("C", "N", "O", "S", "H", "SE", "Fe"):
                if element.capitalize() not in table:
                    continue
                for smin, smax in ((0.0005, 0.36), (0.01, 0.25), (0.0, 0.5)):
                    for rmax, rstep in ((3.0, 0.01), (2.0, 0.013)):
                        bfactor = np.float64(rng.uniform(2, 80))
                        cases.append((em, table, element, smin, smax, rmax,
                                      rstep, bfactor))
        cases.append((False, ATOM_STRUCTURE_FACTORS, "C", 0.0005, 0.36, 3.0,
                      0.01, np.float64(0.0)))
        cases.append((False, ATOM_STRUCTURE_FACTORS, "O", 0.0005, 0.36, 3.0,
                      0.01, np.float32(17.25)))
        legacy_transformer._RADIAL_DENSITY_CACHE.clear()
        for em, table, element, smin, smax, rmax, rstep, bfactor in cases:
            transformer = Transformer.__new__(Transformer)
            transformer.em = em
            transformer._asf = table
            transformer.smin, transformer.smax = smin, smax
            transformer.rmax, transformer.rstep = rmax, rstep
            r_ref, ref = self._reference_radial_density(
                transformer, element, bfactor)
            # computed, then served from the cache
            for _ in range(2):
                r, density = transformer._radial_density(element, bfactor)
                assert np.array_equal(r, r_ref)
                assert density.dtype == ref.dtype
                assert np.array_equal(density, ref)
            assert transformer._radial_density(element, bfactor)[1] is density
            assert not density.flags.writeable
        assert len(legacy_transformer._RADIAL_DENSITY_CACHE) == len(cases)
        # every input of the integrand is part of the key
        transformer.smax = 0.3
        assert not np.array_equal(
            transformer._radial_density(element, bfactor)[1], density)



class TestConformerDensitiesDependOnB(TransformerUnitBase):
    """
    The density that get_conformers_densities() yields for a conformer must
    reflect the B-factors passed for that conformer, not the B-factors the
    structure had when the transformer was set up.
    """
    IMPLEMENTATION = "cctbx"
    FACTORS = [1.0, 1.3, 1.5, 0.9, 0.5]  # as in _BaseQFit.sample_b()

    def _get_residue_transformer(self):
        pdb_multi, pdb_single = self._get_start_models("AFA")
        fmodel_mtz = self._create_fmodel(pdb_multi, high_resolution=1.5)
        structure, xmap = self._load_qfit_inputs(pdb_single, fmodel_mtz)
        residue = list(structure.residues)[1]
        xsub = xmap.extract(residue.coor, padding=8.0)
        tf = self._get_transformer(residue, xsub)
        tf.initialize()
        return tf

    def _get_densities(self, tf, coor, bs):
        return [d.copy()
                for d in tf.get_conformers_densities([coor] * len(bs), bs)]

    @pytest.mark.fast
    def test_get_conformers_densities_uses_b_set(self):
        tf = self._get_residue_transformer()
        coor = tf.structure.coor.copy()
        b_start = tf.structure.b.copy()
        bs = [b_start * f for f in self.FACTORS]
        densities = self._get_densities(tf, coor, bs)
        # A larger B-factor spreads the same electrons over more volume, so
        # the peak height must fall monotonically as B rises.
        peaks = [d.max() for d in densities]
        by_b = [peaks[i] for i in np.argsort(self.FACTORS)]
        assert all(lo > hi for lo, hi in zip(by_b, by_b[1:])), peaks
        for i in range(len(bs)):
            for j in range(i + 1, len(bs)):
                assert not np.allclose(densities[i], densities[j]), (i, j)

    @pytest.mark.fast
    def test_get_conformers_densities_matches_fresh_transformer(self):
        """The result must not depend on which B-factors came before."""
        tf = self._get_residue_transformer()
        coor = tf.structure.coor.copy()
        b_start = tf.structure.b.copy()
        b_high = b_start * 1.5
        stale = self._get_densities(tf, coor, [b_start, b_high])[1]
        tf.structure.b = b_high
        tf_new = self._get_transformer(tf.structure, tf.xmap)
        tf_new.initialize()
        fresh = self._get_densities(tf_new, coor, [b_high])[0]
        np.testing.assert_allclose(stale, fresh, rtol=0, atol=1e-12)


class TestConformerDensitiesDependOnBQfit(TestConformerDensitiesDependOnB):
    IMPLEMENTATION = "qfit"
