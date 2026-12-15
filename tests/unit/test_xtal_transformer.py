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

