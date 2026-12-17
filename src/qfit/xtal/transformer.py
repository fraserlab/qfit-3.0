"""
CCTBX-based implementations of map coefficients FFT and model-based map
calculation.  The old qFit transformer functions have been moved to
legacy_transformers.py.
"""

from abc import ABC, abstractmethod
import logging

import numpy as np
import scipy.fft
from cctbx import maptbx, masks, miller
from cctbx.sgtbx import space_group_info
from cctbx.uctbx import unit_cell
from cctbx.xray import structure_factors
from cctbx.array_family import flex as flex_array
from cctbx.xray import ext as xray_ext
from mmtbx.utils import shift_origin

logger = logging.getLogger(__name__)


# XXX test only
def get_naive_shape(map_coeffs, nyquist):
    """
    Get map gridding parameters equivalent to the legacy transformer behavior,
    where the shape is as close as possible to strict d_min/4, regardless of
    crystal symmetry.
    """
    import qfit.xtal.legacy_transformer
    logger.debug("Running legacy QFit FFT to get naive map shape")
    xmap = qfit.xtal.legacy_transformer.fft_map_coefficients(
        map_coeffs=map_coeffs,
        nyquist=nyquist)
    shape = xmap.shape[::-1]
    logger.debug("Naive shape from qfit: %s", shape)
    crystal_gridding = maptbx.crystal_gridding(
        unit_cell             = map_coeffs.unit_cell(),
        space_group_info      = map_coeffs.space_group_info(),
        pre_determined_n_real = shape)
    logger.debug("Using pre-determined gridding: %s",
                 crystal_gridding.n_real())
    return crystal_gridding


def fft_map_coefficients(map_coeffs,
                         nyquist=2,
                         transformer="cctbx",
                         use_naive_shape=False):
    """
    Transform CCTBX map coefficients (e.g. from an MTZ file) to a real map,
    using symmetry-aware FFT gridding; alternately, use the legacy Qfit
    transformer.  Returns the equivalent 3D numpy array with the X,Z axes
    swapped.
    """
    # TODO experiment with effect of transformer behavior - how essential is
    # the old FFT gridding to reproduce previous results?
    import qfit.xtal.legacy_transformer
    if transformer == "cctbx":
        crystal_gridding = symmetry_flags = None
        if use_naive_shape:
            crystal_gridding = get_naive_shape(map_coeffs, nyquist)
        else:
            symmetry_flags = maptbx.use_space_group_symmetry
        fft_map = map_coeffs.fft_map(
            resolution_factor=1/(2*nyquist),
            crystal_gridding=crystal_gridding,
            symmetry_flags=symmetry_flags)
        real_map = fft_map.apply_sigma_scaling().real_map_unpadded()
        logger.info(f"FFT map dimensions from CCTBX: {real_map.focus()}")
        return np.swapaxes(real_map.as_numpy_array(), 0, 2)
    elif transformer == "qfit":
        return qfit.xtal.legacy_transformer.fft_map_coefficients(
            map_coeffs=map_coeffs,
            nyquist=nyquist)
    else:
        raise NotImplementedError(f"No transformer for '{transformer}'")


class _BaseTransformer(ABC):
    """
    Abstract base class for all transformer implementations.
    
    Includes caching for expensive xray structure computations.
    """
    def __init__(
        self,
        structure,
        xmap,
        rmax=3.0,
        em=False,
        smin=None,
        smax=None,
        simple=False,
    ):
        self.structure = structure
        self.xmap = xmap
        self.rmax = rmax
        self.em = em
        self.smin = smin
        self.smax = smax
        self.simple = simple
        # Cache for xray structure computations
        self._xrs_cache = None
        self._xrs_box_cache = None
        self._xrs_fft_box_cache = None
        self._dxyz_cache = None
        self._filter_cache = None

    def get_masked_selection(self):
        return self.xmap.array > 0

    # not abstract, just no-op by default
    def initialize(self):
        ...
    
    def invalidate_cache(self):
        """Invalidate cached xray structure data. Call when structure changes."""
        self._xrs_cache = None
        self._xrs_box_cache = None
        self._xrs_fft_box_cache = None
        self._dxyz_cache = None

    def reset(self, rmax=None, full=False):
        """Reset map data to zero.
        
        Args:
            rmax: Radius for masked reset. If None, uses default rmax.
            full: If True, reset entire map and invalidate caches.
        """
        if full:
            self.xmap.array.fill(0)
            self.invalidate_cache()
        else:
            self.mask(rmax=rmax, value=0.0)

    @abstractmethod
    def density(self):
        ...

    @abstractmethod
    def get_conformers_densities(self, coor_set, b_set):
        ...

    def mask(self, rmax=None, value=1.0):
        """
        Compute an atom mask around the current structure.  Modifies
        self.xmap in place by adding values of 1 for masked points, 0 for
        points outside the mask.  Assumes that the map has previously
        been reset to 0 with self.reset(full=True).
        """
        if rmax is None:
            rmax = self.rmax
        xrs, _ = self._get_xray_structure_in_box()
        mask_sel = self._get_cctbx_mask(xrs, rmax)
        self.xmap.mask_with_value(mask_sel, value)

    def _get_xray_structure(self, use_cache=True):
        """Get xray structure, with optional caching.
        
        Args:
            use_cache: If True, use cached xrs if available. Set to False
                      when structure has been modified.
        """
        if use_cache and self._xrs_cache is not None:
            return self._xrs_cache
            
        symm = self.structure.crystal_symmetry
        if not symm:
            symm = self.xmap.get_p1_crystal_symmetry()
        xrs = self.structure.to_xray_structure(
            active_only=True,
            crystal_symmetry=symm)
        if self.em:
            #logger.debug("Switching to electron structure factor table")
            xrs.discard_scattering_type_registry()
            xrs.scattering_type_registry(table="electron")
        else:
            xrs.scattering_type_registry(table="n_gaussian")
        
        if use_cache:
            self._xrs_cache = xrs
        return xrs

    def _get_fft_n_real(self):
        """
        Grid on which the model density is computed.  This is the grid of
        the map, unless the density is computed on a box cut out of the map
        (see Transformer._get_fft_n_real).
        """
        return self.xmap.n_real()

    def _get_xray_structure_in_box(self, use_cache=True, fft_grid=False):
        """Get xray structure transformed to box coordinates.
        
        Args:
            use_cache: If True, use cached result if available. Set to False
                      when structure has been modified.
            fft_grid: If True, the unit cell of the result is the one that
                      spans the grid of _get_fft_n_real(), not the map.
        
        Returns:
            tuple: (xray_structure, delta_xyz_cart) where delta_xyz_cart is the
                   coordinate shift applied to the structure
        """
        if fft_grid:
            if use_cache and self._xrs_fft_box_cache is not None:
                return self._xrs_fft_box_cache
            xrs, delta_xyz_cart = self._get_xray_structure_in_box(use_cache)
            n_real = self.xmap.n_real()
            n_fft = self._get_fft_n_real()
            if tuple(n_fft) != tuple(n_real):
                ucp = xrs.unit_cell().parameters()
                uc_fft = unit_cell(
                    [ucp[i] * n_fft[i] / n_real[i] for i in range(3)]
                    + list(ucp)[3:])
                sites_cart = xrs.sites_cart()
                xrs = xrs.customized_copy(unit_cell=uc_fft)
                xrs.set_sites_cart(sites_cart)
            result = (xrs, delta_xyz_cart)
            if use_cache:
                self._xrs_fft_box_cache = result
            return result
        if use_cache and self._xrs_box_cache is not None:
            return self._xrs_box_cache
        
        # XXX the logic in here is a simplified version of the approach in
        # mmtbx.utils.extract_box_around_model_and_map.  in the future it
        # would be better to use that wrapper directly in qfit, in place
        # of the calls to xmap.extract()
        xrs = self._get_xray_structure(use_cache=use_cache)
        if self.xmap.is_canonical_unit_cell():
            # the map covers the unit cell, so every symmetry copy of the
            # model is in it.  Without the copies the model density lacks
            # most of the cell's electrons, and with them its low-resolution
            # terms, which the resolution limits treat as those of a crystal.
            result = (xrs.expand_to_p1(), (0.0, 0.0, 0.0))
            if use_cache:
                self._xrs_box_cache = result
            return result
        # XXX note that a lot of this math is technically unnecessary if the
        # map is already a canonical P1 box, but dealing with this up front
        # allows us to modify the extracted cctbx.xray.structure object in
        # place with new coordinates and/or Bs
        origin = tuple(int(x) for x in self.xmap.grid_parameters.offset)
        uc_grid = tuple(int(x) for x in self.xmap.unit_cell_shape)
        n_real = self.xmap.n_real()
        #logger.debug(f"Computing mask with n_real={n_real} origin={origin} uc_grid={uc_grid}")
        ucp = xrs.unit_cell().parameters()
        box_cell_abc = [ucp[i]*(n_real[i]/uc_grid[i]) for i in range(3)]
        uc_box = unit_cell(box_cell_abc + list(ucp)[3:])
        #logger.debug(f"New unit cell: {uc_box.parameters()}")
        sg_p1 = space_group_info("P1")
        # XXX unlike the original qFit implementation, I am not even
        # attempting to deal with space group symmetry right now.  weirdly,
        # it's not clear if this even matters, since the old implementation
        # seems slightly buggy
        # (this is the case of a box cut out of the map; for a map of the
        # whole unit cell, see above)
        xrs_p1_box = xrs.customized_copy(space_group_info=sg_p1)
        sites_start = xrs_p1_box.sites_cart()
        # this applies the shift to the xrs_p1_box object
        soo = shift_origin(
            xray_structure=xrs_p1_box,
            n_xyz=uc_grid,
            origin_grid_units=origin)
        sites_cart = soo.xray_structure.sites_cart()
        delta_xyz_cart = sites_cart - sites_start
        sites_frac = uc_box.fractionalize(sites_cart)
        xrs_shifted = xrs_p1_box.customized_copy(unit_cell=uc_box)
        xrs_shifted.set_sites_frac(sites_frac)
        
        result = (xrs_shifted, delta_xyz_cart)
        if use_cache:
            self._xrs_box_cache = result
            self._dxyz_cache = delta_xyz_cart
        return result

    def _iter_conformer_structures(self, coor_set, b_set=None,
                                   fft_grid=False):
        """
        Iterate over the xray structures for a series of coordinates (and
        optionally B-factors) of the current structure, placed in the map
        like the result of _get_xray_structure_in_box.  The object yielded
        is reused or replaced on the next iteration.
        """
        xrs, dxyz = self._get_xray_structure_in_box(fft_grid=fft_grid)
        active_flag = self.structure.active
        n_active = int(np.sum(active_flag))
        # in a map of the whole unit cell the structure is expanded to P1;
        # each conformer then has to be expanded from the asymmetric unit
        xrs_asu = None
        if xrs.scatterers().size() != n_active:
            xrs_asu = self._get_xray_structure().deep_copy_scatterers()
        for i_conf, coor in enumerate(coor_set):
            # XXX the active selection may be smaller the coordinate array!
            if len(coor) != n_active:
                coor = coor[active_flag]
            sites_cart = flex_array.vec3_double(np.asarray(coor).tolist())
            target = xrs if xrs_asu is None else xrs_asu
            target.set_sites_cart(sites_cart + dxyz)
            if b_set is not None:
                b = b_set[i_conf]
                if len(b) != n_active:
                    b = b[active_flag]
                target.set_b_iso(values=flex_array.double(b))
            if xrs_asu is None:
                yield xrs
            else:
                yield xrs_asu.expand_to_p1()

    def _get_cctbx_mask(self, xrs, rmax, sites_cart=None):
        """
        Compute an atom mask using cctbx.masks.  This method assumes that
        translations to account for boxed maps have already been performed.
        """
        n_real = self.xmap.n_real()
        if sites_cart is not None:
            sites_frac = xrs.unit_cell().fractionalize(sites_cart)
        else:
            sites_frac = xrs.sites_frac()
        if isinstance(rmax, (float, int)):
            rmax = flex_array.double(sites_frac.size(), float(rmax))
        # this mask is inverted, i.e. the region of interest has value 0
        mask_sel = masks.around_atoms(
            xrs.unit_cell(),
            1,
            sites_frac,
            rmax,
            n_real,
            0,
            0).data == 0
        return mask_sel

    def get_conformers_mask(self, coor_set, rmax):
        """
        Get the combined map mask (as a numpy boolean array) for a series of
        coordinates for the current structure.
        """
        if len(coor_set) == 0:
            logger.warning(
                "No conformers provided for mask; using input conformer."
            )
            coor_set = [self.structure.coor]
        self.reset(full=True)
        logger.debug(f"Masking {len(coor_set)} conformations")
        total_sel = None
        for xrs in self._iter_conformer_structures(coor_set):
            mask_sel = self._get_cctbx_mask(xrs, rmax)
            if total_sel is None:
                total_sel = mask_sel
            else:
                total_sel |= mask_sel
        self.xmap.mask_with_value(total_sel, 1.0)
        mask = self.xmap.array > 0
        self.reset(full=True)
        return mask


class Transformer(_BaseTransformer):

    """
    Manager to transform a structure to a density or equivalent atom mask,
    using CCTBX map sampling functions.  Modifies the xmap object in place.
    """

    def get_conformers_densities(self, coor_set, b_set):
        """
        Iterate over paired lists of candidate conformation coordinates and
        B-factors and compute the density for each, without modifying the
        internal data structures.
        """
        if len(coor_set) == 0:
            logger.warning(
                "No conformers provided for densities; using input conformer."
            )
            coor_set = [self.structure.coor]
            b_set = [self.structure.b]
        if len(coor_set) != len(b_set):
            raise RuntimeError(
                "Coordinate and B-factor sets have different lengths."
            )
        for xrs in self._iter_conformer_structures(coor_set, b_set,
                                                   fft_grid=True):
            # FIXME workaround to match behavior in volume.py
            yield np.swapaxes(self._get_density_array(xrs), 0, 2)

    # Distance (in Angstrom, and in units of d_min) added to a box cut out of
    # the map before the model density is computed on it, see
    # _get_fft_n_real
    FFT_MARGIN = 8.0
    FFT_MARGIN_D_MIN = 4.0

    def _get_fft_n_real(self):
        """
        Grid on which the model density is computed.

        The resolution limit is applied by FFT, which treats the grid as
        periodic.  For a map of the whole unit cell that is the crystal.  A
        box cut out of the map is not periodic: the series termination
        ripples of an atom would come back in from the opposite face.  The
        box is therefore extended at the far end of each axis (and rounded
        up to a size the FFT handles quickly); the extension is discarded
        afterwards.
        """
        n_real = self.xmap.n_real()
        d_min, _ = self._get_resolution_limits()
        if d_min is None or self.xmap.is_canonical_unit_cell():
            return n_real
        margin = max(self.FFT_MARGIN, self.FFT_MARGIN_D_MIN * d_min)
        return tuple(
            scipy.fft.next_fast_len(
                int(n + np.ceil(margin / spacing)), real=True)
            for n, spacing in zip(n_real, self.xmap.voxelspacing))

    def _get_resolution_limits(self):
        """
        Resolution range (d_min, d_max) of the map the model density is
        compared with: smax/smin when the caller passed them (as qfit.py
        does), otherwise the resolution recorded for the map.  Either value
        is None when it is not known.
        """
        d_min = d_max = None
        if self.smax:
            d_min = 1 / (2 * self.smax)
        elif self.xmap.resolution.high:
            d_min = self.xmap.resolution.high
        if self.smin:
            d_max = 1 / (2 * self.smin)
        elif self.xmap.resolution.low:
            d_max = self.xmap.resolution.low
        return d_min, d_max

    def _get_first_reflection_d_star_sq(self):
        """
        1/d^2 of the lowest-resolution reflection the crystal can have,
        ignoring systematic absences: the longest of the spacings of (100),
        (010) and (001).
        """
        g = self.xmap.unit_cell.to_cctbx().reciprocal_metrical_matrix()
        return min(g[0], g[1], g[2]) * (1 - 1e-6)

    def _get_fourier_filter(self, unit_cell, n_real):
        """
        Set up what turns the sampled density into the density that a map
        computed from structure factors shows.

        cctbx.xray.sampled_model_density is the first step of the CCTBX FFT
        structure factor calculation.  For that purpose it adds an extra
        displacement (u_extra) to every atom, so that the density can be
        sampled on the FFT grid without aliasing; the structure factors are
        multiplied by exp(2 pi^2 u_extra d*^2) afterwards to take it out
        again, and only reflections inside the resolution limits are kept.
        Used on its own, the sampled density is therefore the model density
        with a B-factor of roughly d_min^2 added to every atom, and without
        the series termination of the map it is compared with.  The filter
        returned here completes the calculation: it holds, for every Fourier
        coefficient of the grid, the factor that removes u_extra, or zero if
        the coefficient is outside the resolution range.  The constant term
        is kept, so the density stays on an absolute scale; so are, for a box
        cut out of the map, the coefficients below the first reflection of
        the crystal.

        Returns (u_extra, filter); the filter is None if the resolution is
        unknown, in which case the density is summed without u_extra.
        """
        key = (tuple(n_real), unit_cell.parameters())
        if self._filter_cache is not None and self._filter_cache[0] == key:
            return self._filter_cache[1]
        d_min, d_max = self._get_resolution_limits()
        if d_min is None:
            result = (0.0, None)
        else:
            nx, ny, nz = n_real
            g = unit_cell.reciprocal_metrical_matrix()
            h = np.fft.fftfreq(nx, 1.0 / nx).reshape(nx, 1, 1)
            k = np.fft.fftfreq(ny, 1.0 / ny).reshape(1, ny, 1)
            l = np.fft.rfftfreq(nz, 1.0 / nz).reshape(1, 1, nz // 2 + 1)
            d_star_sq = (g[0] * h * h + g[1] * k * k + g[2] * l * l
                         + 2 * (g[3] * h * k + g[4] * h * l + g[5] * k * l))
            # grid spacing relative to d_min, as CCTBX defines it; the upper
            # limit keeps u_base finite for grids coarser than d_min/3
            spacing = max(1 / (np.sqrt(g[i]) * n_real[i]) for i in range(3))
            grid_resolution_factor = min(spacing / d_min, 1 / 3.)
            u_extra = xray_ext.calc_u_base(
                d_min=d_min,
                grid_resolution_factor=grid_resolution_factor)
            keep = d_star_sq <= (1 / d_min**2) * (1 + 1e-6)
            if d_max is not None:
                too_low = d_star_sq < (1 / d_max**2) * (1 - 1e-6)
                if not self.xmap.is_canonical_unit_cell():
                    # A box cut out of the map has Fourier coefficients where
                    # the crystal has none: below its first reflection.  The
                    # map lacks nothing there except F(000), which the map
                    # scaling puts back; in the box these coefficients hold
                    # the slowly varying part of every atom, which adds up to
                    # F(000) over the crystal.  They stay, as F(000) does in
                    # the unit cell, and only the range of the reflections
                    # that are missing from the map is removed.
                    too_low &= d_star_sq >= self._get_first_reflection_d_star_sq()
                keep &= ~too_low
            keep[0, 0, 0] = True
            fourier_filter = np.where(
                keep, np.exp(2 * np.pi**2 * u_extra * np.where(keep, d_star_sq, 0)), 0.0)
            result = (u_extra, fourier_filter)
        self._filter_cache = (key, result)
        return result

    def _get_density_array(self, xrs=None):
        """
        Compute the model density on the map grid as a numpy array indexed
        (x, y, z).  Does not modify the internal data structures.
        """
        if not xrs:
            xrs, _ = self._get_xray_structure_in_box(fft_grid=True)
        nx, ny, nz = self.xmap.n_real()
        n_real = self._get_fft_n_real()
        fft_cell = self._get_xray_structure_in_box(fft_grid=True)[0].unit_cell()
        if not xrs.unit_cell().is_similar_to(fft_cell):
            # a structure set up for the grid of the map itself
            n_real = (nx, ny, nz)
        return self._sample_density(xrs, n_real)[:nx, :ny, :nz]

    def _sample_density(self, xrs, n_real):
        """
        Density of an xray structure on a grid of n_real points over its
        unit cell, limited to the resolution of the map (see
        _get_fourier_filter), as a numpy array indexed (x, y, z).
        """
        u_extra, fourier_filter = self._get_fourier_filter(
            xrs.unit_cell(), n_real)
        sampled_density = xray_ext.sampled_model_density(
            unit_cell=xrs.unit_cell(),
            scatterers=xrs.scatterers(),
            scattering_type_registry=xrs.scattering_type_registry(),
            fft_n_real=n_real,
            fft_m_real=n_real,
            u_base=u_extra,
            wing_cutoff=1e-3,
            exp_table_one_over_step_size=-100,
            force_complex=False,
            use_u_base_as_u_extra=True,
            sampled_density_must_be_positive=False,
            tolerance_positive_definite=1e-5)
        density = sampled_density.real_map_unpadded().as_numpy_array()
        if fourier_filter is not None:
            coeffs = scipy.fft.rfftn(density)
            coeffs *= fourier_filter
            density = scipy.fft.irfftn(coeffs, s=density.shape)
        return density

    def _get_local_fft_box(self, coor_set, rmax):
        """
        The part of the map grid that holds every point within rmax of an
        atom of the conformers, and the grid to compute their density on.

        Returns (lo, size, n_fft, shift): first grid point and number of
        grid points of the part along each axis, the periodic grid for the
        FFT (the part plus the margin of _get_fft_n_real, rounded up), and
        the Cartesian shift that puts grid point lo at the origin.  None if
        that grid would not be smaller than the one for the whole map.
        """
        xrs, dxyz = self._get_xray_structure_in_box()
        uc_box = xrs.unit_cell()
        n_real = np.array(self.xmap.n_real())
        active = self.structure.active
        n_active = int(np.sum(active))
        coor = np.concatenate([
            np.asarray(c) if len(c) == n_active else np.asarray(c)[active]
            for c in coor_set])
        coor = coor + np.array(dxyz[0])
        frac_matrix = np.array(uc_box.fractionalization_matrix()).reshape(3, 3)
        grid = (coor @ frac_matrix.T) * n_real
        # grid planes per Angstrom along each axis
        g = uc_box.reciprocal_metrical_matrix()
        planes = np.sqrt(np.array(g[:3])) * n_real
        d_min, _ = self._get_resolution_limits()
        margin = max(self.FFT_MARGIN, self.FFT_MARGIN_D_MIN * d_min)
        pad = np.ceil(rmax * planes).astype(int) + 1
        lo = np.floor(grid.min(axis=0)).astype(int) - pad
        hi = np.ceil(grid.max(axis=0)).astype(int) + pad
        size = hi - lo + 1
        n_fft = tuple(
            scipy.fft.next_fast_len(int(n), real=True)
            for n in size + np.ceil(margin * planes).astype(int))
        if np.prod(n_fft) >= np.prod(self._get_fft_n_real()):
            return None
        shift = -np.array(uc_box.orthogonalize(tuple(lo / n_real)))
        return lo, size, n_fft, shift

    def get_conformers_local_densities(self, coor_set, b_set, rmax):
        """
        Like get_conformers_densities, for a caller that reads the densities
        only within rmax of the atoms of the conformers: the values there
        are the same, the rest of each array is zero.

        The cost of a density is that of the FFTs that apply the resolution
        limits, and it grows with the grid.  The conformers of one residue
        or ligand fill a small part of the map that was cut out for them
        (which also holds their surroundings), so the density is computed on
        that part alone, with the same margin as for the whole map.
        """
        d_min, _ = self._get_resolution_limits()
        local = None
        if (len(coor_set) > 0 and d_min is not None
                and not self.xmap.is_canonical_unit_cell()):
            local = self._get_local_fft_box(coor_set, rmax)
        if local is None:
            yield from self.get_conformers_densities(coor_set, b_set)
            return
        if len(coor_set) != len(b_set):
            raise RuntimeError(
                "Coordinate and B-factor sets have different lengths."
            )
        lo, size, n_fft, shift = local
        xrs_box, dxyz = self._get_xray_structure_in_box()
        n_real = self.xmap.n_real()
        ucp = xrs_box.unit_cell().parameters()
        uc_local = unit_cell(
            [ucp[i] * n_fft[i] / n_real[i] for i in range(3)] + list(ucp)[3:])
        xrs = xrs_box.customized_copy(unit_cell=uc_local)
        shift = np.array(dxyz[0]) + shift
        active = self.structure.active
        n_active = int(np.sum(active))
        # where the part lies in the map, and the same points in the part
        start = np.maximum(lo, 0)
        stop = np.minimum(lo + size, n_real)
        in_map = tuple(slice(a, b) for a, b in zip(start, stop))
        in_part = tuple(slice(a - l, b - l) for a, b, l in zip(start, stop, lo))
        for coor, b in zip(coor_set, b_set):
            coor = np.asarray(coor)
            if len(coor) != n_active:
                coor = coor[active]
            if len(b) != n_active:
                b = b[active]
            xrs.set_sites_cart(
                flex_array.vec3_double((coor + shift).tolist()))
            xrs.set_b_iso(values=flex_array.double(b))
            density = np.zeros(n_real, dtype=np.float64)
            density[in_map] = self._sample_density(xrs, n_fft)[in_part]
            # FIXME workaround to match behavior in volume.py
            yield np.swapaxes(density, 0, 2)

    def get_density(self, xrs=None):
        """
        Compute the current model electron density on the map grid, limited
        to the resolution of the map (see _get_fourier_filter), and return
        it as a 3D flex array.  Does not modify the internal data structures.
        """
        density = self._get_density_array(xrs)
        return flex_array.double(np.ascontiguousarray(density))

    def density(self, xrs=None):
        """Compute the electron density and update the internal map object"""
        map_array = self.get_density(xrs)
        self.xmap.set_values_from_flex_array(map_array)
        return self.xmap.array


class FFTTransformer(Transformer):
    """
    Alternative transformer for cases where we want to use the same set of
    reflections (h,k,l) as the input map coefficients, and can tolerate the
    overhead of running two FFTs.  Currently this is only used in scaler.py.
    """

    def __init__(self, structure, xmap, hkl=None, em=False, **kwds):
        super().__init__(structure, xmap, em=em)
        if hkl is None:
            hkl = self.xmap.hkl
        assert hkl is not None
        self.hkl = hkl

    def density(self):
        """
        Compute the electron density using via CCTBX structure factor FFT.
        """
        xrs = self.structure.to_xray_structure(active_only=True)
        if self.em:
            logger.debug("Switching to electron structure factor table")
            xrs.discard_scattering_type_registry()
            xrs.scattering_type_registry(table="electron")
        assert self.structure.crystal_symmetry is not None
        reflections = miller.set(xrs.crystal_symmetry(),
                                 flex_array.miller_index(self.hkl),
                                 anomalous_flag=False)
        # XXX This is currently in closer agreement with the old "legacy"
        # implementation, which does not use FFT, but it is much slower
        sfs = structure_factors.from_scatterers(
            crystal_symmetry=xrs.crystal_symmetry(),
            d_min=reflections.d_min(),
            cos_sin_table=False,
            quality_factor=None,
            u_base=None,
            b_base=None,
            wing_cutoff=None)(
                xray_structure=xrs,
                miller_set=reflections,
                algorithm="fft")
        grid = maptbx.crystal_gridding(
            unit_cell = xrs.unit_cell(),
            space_group_info = xrs.space_group_info(),
            pre_determined_n_real = self.xmap.n_real())
        fcalc_map = miller.fft_map(
            crystal_gridding = grid,
            fourier_coefficients = sfs.f_calc())
        # FIXME This does not end up on the desired scale
        real_map = fcalc_map.apply_volume_scaling().real_map_unpadded()
        negative_sel = real_map < 0
        real_map.set_selected(negative_sel, 0)
        self.xmap.set_values_from_flex_array(real_map)
        return self.xmap.array


def get_transformer(impl_name="cctbx", *args, **kwds):
    """
    Instantiate a Transformer class using the specified implementation.
    """
    if impl_name == "qfit":
        from qfit.xtal.legacy_transformer import Transformer as QfitTransformer
        return QfitTransformer(*args, **kwds)
    elif impl_name == "cctbx":
        return Transformer(*args, **kwds)
    else:
        raise NotImplementedError(f"No transformer for '{impl_name}'")


def get_fft_transformer(impl_name="cctbx", *args, **kwds):
    if impl_name == "qfit":
        from qfit.xtal.legacy_transformer import FFTTransformer as QfitFFTTransformer
        return QfitFFTTransformer(*args, **kwds)
    elif impl_name == "cctbx":
        return FFTTransformer(*args, **kwds)
    else:
        raise NotImplementedError(f"No transformer for '{impl_name}'")
