"""
Tests for qfit_protein / qfit_segment helpers that were rewritten for speed.

Each new implementation is compared against a verbatim copy of the previous
implementation (the `_reference_*` functions).
"""

import itertools
import os
import tempfile

import numpy as np

from qfit.command_line.qfit_protein import (
    QFitProtein,
    QFitOptions,
    _estimated_sampling_cost,
    _select_residues_to_run,
)
from qfit.qfit import _build_unique_fragments
from qfit.structure import Structure
from qfit.structure.math import calc_rmsd

from .base_test_case import UnitBase


def _reference_backbone_coor_dict(structure, residues):
    """Previous inline construction in QFitProtein._run_qfit_residue_parallel."""
    backbone_coor_dict = {}
    for residue in residues:
        grouped_coords = {}
        grouped_u_matrices = {}
        residue_chain_key = (
            residue.chain[0].replace('"', ""),
            residue.resi[0],
            residue.id[1],
        )
        if residue_chain_key not in backbone_coor_dict:
            backbone_coor_dict[residue_chain_key] = {}
        for altloc in np.unique(
            structure.extract("chain", residue.chain[0], "==")
            .extract("resi", residue.resi[0], "==")
            .extract("icode", residue.id[1], "==")
            .altloc
        ):
            grouped_coords[altloc] = (
                structure.extract("chain", residue.chain[0], "==")
                .extract("resi", residue.resi[0], "==")
                .extract("icode", residue.id[1], "==")
                .extract("altloc", altloc)
                .coor
            )
            atom_name = "O" if residue.resn[0] == "GLY" else "CB"
            atom = (
                structure.extract("chain", residue.chain[0], "==")
                .extract("resi", residue.resi[0], "==")
                .extract("icode", residue.id[1], "==")
                .extract("name", atom_name)
                .extract("altloc", altloc)
            )
            try:
                u_matrix = atom.extract_anisous()[0]
            except Exception:
                u_matrix = None
            grouped_u_matrices[altloc] = u_matrix
        backbone_coor_dict[residue_chain_key]["coords"] = grouped_coords
        backbone_coor_dict[residue_chain_key]["u_matrices"] = grouped_u_matrices
    return backbone_coor_dict


def _reference_unique_fragments(fragment_multiconformer):
    """Previous fragment construction loop in QFitSegment.find_paths."""
    fragments = []
    for fragment_conformer in itertools.product(*fragment_multiconformer):
        fragment = fragment_conformer[0].set_backbone_occ()
        for element in fragment_conformer[1:]:
            fragment = fragment.combine(element.set_backbone_occ())
        combine = True
        for fragment2 in fragments:
            if calc_rmsd(fragment.coor, fragment2.coor) < 0.05:
                combine = False
                break
        if combine:
            fragments.append(fragment)
    return fragments


def _residue_conformers(structure):
    """Per residue group, the list of alternate conformers (as in
    QFitSegment.__call__)."""
    out = []
    for rg in structure.residue_groups:
        altlocs = np.unique(rg.altloc)
        confs = [Structure.fromstructurelike(rg.extract("altloc", (altloc, "")))
                 for altloc in altlocs if not (altloc == "" and len(altlocs) > 1)]
        out.append(confs)
    return out


def _with_anisou(pdb_in, pdb_out, altloc="A"):
    """Copy a PDB, adding ANISOU records for atoms with the given altloc."""
    with open(pdb_in) as f_in, open(pdb_out, "w") as f_out:
        for n, line in enumerate(f_in):
            f_out.write(line)
            if line.startswith("ATOM") and line[16] == altloc:
                u = [100 + n, 200 + n, 300 + n, 10 + n, 20 + n, 30 + n]
                f_out.write("ANISOU" + line[6:28] +
                            "".join(f"{x:7d}" for x in u) + line[70:])


def _assert_same_atoms(a, b):
    assert a.natoms == b.natoms
    assert np.allclose(a.coor, b.coor)
    for attr in ("name", "altloc", "resi", "chain", "resn"):
        assert np.array_equal(getattr(a, attr), getattr(b, attr)), attr
    assert np.allclose(a.q, b.q)
    assert np.allclose(a.b, b.b)


class TestBackboneCoorDict(UnitBase):

    def _compare(self, pdb_file):
        structure = Structure.fromfile(pdb_file).reorder()
        residues = _select_residues_to_run(structure)
        qfit = QFitProtein(structure, None, QFitOptions())
        new = qfit._build_backbone_coor_dict(residues)
        ref = _reference_backbone_coor_dict(structure, residues)
        assert new.keys() == ref.keys()
        for key in ref:
            assert new[key]["coords"].keys() == ref[key]["coords"].keys()
            for altloc in ref[key]["coords"]:
                assert np.allclose(new[key]["coords"][altloc],
                                   ref[key]["coords"][altloc])
                u_new = new[key]["u_matrices"][altloc]
                u_ref = ref[key]["u_matrices"][altloc]
                if u_ref is None:
                    assert u_new is None
                else:
                    assert np.allclose(u_new, u_ref)
        return new

    def test_multiconformer_structure(self):
        result = self._compare(self._get_file_path("SKH_multiconf.pdb"))
        assert any(len(v["coords"]) > 1 for v in result.values())

    def test_anisotropic_structure(self):
        with tempfile.TemporaryDirectory() as tmp:
            pdb = os.path.join(tmp, "aniso.pdb")
            _with_anisou(self._get_file_path("SKH_multiconf.pdb"), pdb)
            result = self._compare(pdb)
        u_matrices = [u for v in result.values()
                      for u in v["u_matrices"].values()]
        assert any(u is not None for u in u_matrices)
        assert any(u is None for u in u_matrices)


class TestCombine(UnitBase):

    def test_combine_many_matches_chained_combine(self):
        structure = Structure.fromfile(
            self._get_file_path("GNNAFNS_multiconf.pdb")).reorder()
        parts = list(structure.residue_groups)
        # As in QFitSegment: an (empty) Structure, combined with residue groups
        start = Structure.fromstructurelike(structure.extract("altloc", "Z"))
        chained = start
        for part in parts:
            chained = chained.combine(part)
        _assert_same_atoms(start.combine(*parts), chained)

    def test_combine_single_argument_unchanged(self):
        structure = Structure.fromfile(
            self._get_file_path("GNNAFNS_multiconf.pdb")).reorder()
        a, b = [Structure.fromstructurelike(rg)
                for rg in list(structure.residue_groups)[:2]]
        combined = a.combine(b)
        assert combined.natoms == a.natoms + b.natoms


class TestUniqueFragments(UnitBase):

    def test_matches_reference(self):
        structure = Structure.fromfile(
            self._get_file_path("SKH_multiconf.pdb")).reorder()
        segment = [c for c in _residue_conformers(structure) if len(c) > 1]
        assert len(segment) == 3
        for length in (1, 2, 3):
            fragment_multiconformer = segment[:length]
            new = _build_unique_fragments(fragment_multiconformer)
            ref = _reference_unique_fragments(fragment_multiconformer)
            assert len(new) == len(ref) > 0
            for a, b in zip(new, ref):
                _assert_same_atoms(a, b)

    def test_duplicates_are_removed(self):
        structure = Structure.fromfile(
            self._get_file_path("SKH_multiconf.pdb")).reorder()
        segment = [c for c in _residue_conformers(structure) if len(c) > 1]
        # Repeat every conformer of the first residue: no new fragments.
        doubled = [segment[0] + segment[0]] + segment[1:]
        assert (len(_build_unique_fragments(doubled)) ==
                len(_build_unique_fragments(segment)))

    def test_input_conformers_not_modified(self):
        structure = Structure.fromfile(
            self._get_file_path("SKH_multiconf.pdb")).reorder()
        segment = [c for c in _residue_conformers(structure) if len(c) > 1]
        q_before = [[c.q.copy() for c in confs] for confs in segment]
        _build_unique_fragments(segment)
        for confs, qs in zip(segment, q_before):
            for c, q in zip(confs, qs):
                assert np.array_equal(c.q, q)


class TestResidueSelection(UnitBase):

    def test_all_residues(self):
        structure = Structure.fromfile(
            self._get_file_path("GNNAFNS_multiconf.pdb")).reorder()
        residues = _select_residues_to_run(structure)
        assert [r.id[0] for r in residues] == [1, 2, 3, 4, 5, 6, 7]

    def test_single_residue(self):
        structure = Structure.fromfile(
            self._get_file_path("GNNAFNS_multiconf.pdb")).reorder()
        chain = structure.chain[0]
        for option in (f"{chain},5", f"{chain},5:", f"{chain},5_"):
            residues = _select_residues_to_run(structure, option)
            assert [r.id for r in residues] == [(5, "")]

    def test_cost_ordering_puts_large_residues_first(self):
        structure = Structure.fromfile(
            self._get_file_path("GNNAFNS_multiconf.pdb")).reorder()
        residues = _select_residues_to_run(structure)
        ordered = sorted(residues, key=_estimated_sampling_cost, reverse=True)
        assert ordered[0].resn[0] == "PHE"
        assert ordered[-1].resn[0] in ("GLY", "ALA")


class TestUniqueCoordinateSet(UnitBase):

    def test_matches_list_based_check(self):
        from qfit.qfit import (_UniqueCoordinateSet, _is_new_conformer_unique,
                               DEFAULT_RMSD_CUTOFF)
        rng = np.random.default_rng(0)
        base = rng.random((300, 12, 3)) * 5
        candidates = []
        for coor in base:
            candidates.append(coor)
            # near-duplicates either side of the 0.01 A cutoff
            candidates.append(coor + 0.005 / np.sqrt(3))
            candidates.append(coor + 0.02 / np.sqrt(3))
        rng.shuffle(candidates)

        reference = []
        decisions_ref = []
        for coor in candidates:
            keep = _is_new_conformer_unique(coor, reference, DEFAULT_RMSD_CUTOFF)
            decisions_ref.append(keep)
            if keep:
                reference.append(coor)

        unique = _UniqueCoordinateSet(DEFAULT_RMSD_CUTOFF)
        decisions = [unique.add(coor) for coor in candidates]
        assert decisions == decisions_ref
        assert len(unique) == len(reference) < len(candidates)
        for a, b in zip(unique.coor_list, reference):
            assert a is b

    @staticmethod
    def _reference_add(accepted, coor, cutoff):
        """The check add() made before it dropped distant conformers early."""
        if accepted:
            delta = np.stack(accepted) - coor
            rmsds = np.sqrt((delta ** 2).sum(axis=(1, 2)) / coor.shape[0])
            if not np.all(rmsds >= cutoff):
                return False
        accepted.append(coor)
        return True

    def _assert_same_decisions(self, candidates, cutoff):
        from qfit.qfit import _UniqueCoordinateSet
        reference = []
        decisions_ref = [self._reference_add(reference, coor, cutoff)
                         for coor in candidates]
        unique = _UniqueCoordinateSet(cutoff)
        decisions = [unique.add(coor) for coor in candidates]
        assert decisions == decisions_ref
        assert len(unique) == len(reference)
        for a, b in zip(unique.coor_list, reference):
            assert a is b
        return decisions

    def test_early_exit_matches_full_check_sidechain_like(self):
        # Like side chain sampling: conformers share the first atoms and
        # differ towards the tip, with near-duplicates either side of cutoff
        from qfit.qfit import DEFAULT_RMSD_CUTOFF
        rng = np.random.default_rng(1)
        natoms = 12
        backbone = rng.random((5, 3)) * 5
        candidates = []
        for _ in range(400):
            coor = np.empty((natoms, 3))
            coor[:5] = backbone
            coor[5:] = rng.random((natoms - 5, 3)) * 5
            candidates.append(coor)
            for scale in (0.5, 0.999999, 1.000001, 2.0):
                # RMSD of the copy is scale * cutoff, carried by one atom
                for atom in (0, 6, natoms - 1):
                    near = coor.copy()
                    near[atom, 0] += scale * DEFAULT_RMSD_CUTOFF * np.sqrt(natoms)
                    candidates.append(near)
            # spread over all atoms
            candidates.append(coor + 0.999999 * DEFAULT_RMSD_CUTOFF / np.sqrt(3))
            candidates.append(coor + 1.000001 * DEFAULT_RMSD_CUTOFF / np.sqrt(3))
        rng.shuffle(candidates)
        decisions = self._assert_same_decisions(candidates, DEFAULT_RMSD_CUTOFF)
        assert True in decisions[1:] and False in decisions

    def test_early_exit_matches_full_check_edge_cases(self):
        from qfit.qfit import DEFAULT_RMSD_CUTOFF
        rng = np.random.default_rng(2)
        # exact duplicates, a single atom, and a cutoff of zero
        base = list(rng.random((100, 9, 3)) * 5)
        self._assert_same_decisions(base + base, DEFAULT_RMSD_CUTOFF)
        single = list(rng.random((200, 1, 3)) * 0.05)
        self._assert_same_decisions(single, DEFAULT_RMSD_CUTOFF)
        self._assert_same_decisions(base + base, 0.0)
        # NaN/inf coordinates never compare as ">= cutoff": a candidate with
        # one is rejected, and an accepted first one blocks every later add
        for bad in (np.nan, np.inf):
            for position in (0, 20):
                broken = [c.copy() for c in base[:40]]
                broken[position][3, 1] = bad
                decisions = self._assert_same_decisions(
                    broken, DEFAULT_RMSD_CUTOFF)
                if bad is np.nan:
                    assert not any(decisions[max(position, 1):position + 1])
        both_inf = [c.copy() for c in base[:40]]
        both_inf[0][3, 1] = both_inf[7][3, 1] = np.inf
        self._assert_same_decisions(both_inf, DEFAULT_RMSD_CUTOFF)
        # more accepted conformers than the full check is applied to directly
        many = list(rng.random((500, 14, 3)) * 0.02)
        self._assert_same_decisions(many, DEFAULT_RMSD_CUTOFF)

    def test_grid_lookup_matches_full_check(self):
        # add() only compares against accepted conformers whose last atom is
        # in a neighbouring grid cell; the decisions must not change
        from qfit.qfit import _UniqueCoordinateSet, DEFAULT_RMSD_CUTOFF
        cutoff = DEFAULT_RMSD_CUTOFF
        rng = np.random.default_rng(4)
        natoms = 7
        reach = cutoff * np.sqrt(natoms)  # largest tip distance within cutoff
        candidates = []
        # tips packed within a few cells of each other, on both sides of zero,
        # so many pairs straddle cell boundaries at every distance around
        # the cutoff
        for _ in range(1500):
            coor = np.zeros((natoms, 3))
            coor[-1] = rng.uniform(-4 * reach, 4 * reach, 3)
            candidates.append(coor)
        # pairs exactly around the cutoff along each axis and the diagonal,
        # placed at multiples of the reach (where cell boundaries are)
        for k in range(-20, 20):
            for direction in np.vstack([np.eye(3), np.ones((1, 3)) / np.sqrt(3)]):
                base = np.zeros((natoms, 3))
                base[-1] = 10 + k * reach * direction
                candidates.append(base)
                for scale in (0.999999, 1.0, 1.000001, 1.0009, 1.0011, 2.0):
                    near = base.copy()
                    near[-1] += scale * reach * direction
                    candidates.append(near)
        # same tip, difference carried by another atom
        for _ in range(200):
            coor = np.zeros((natoms, 3))
            coor[2] = rng.uniform(-2 * reach, 2 * reach, 3)
            candidates.append(coor)
        rng.shuffle(candidates)
        decisions = self._assert_same_decisions(candidates, cutoff)
        assert True in decisions[1:] and False in decisions
        unique = _UniqueCoordinateSet(cutoff)
        for coor in candidates[:50]:
            unique.add(coor)
        assert unique._cells  # the grid was in use

    def test_grid_lookup_falls_back(self):
        from qfit.qfit import _UniqueCoordinateSet, DEFAULT_RMSD_CUTOFF
        rng = np.random.default_rng(5)
        base = list(rng.random((60, 6, 3)) * 0.05)
        # far from the origin a cell index is not reliable; such coordinates
        # (first, or in the middle) switch to the check over all rows
        far = [c + 3e15 for c in base[:20]]
        for candidates in (far + far, base[:30] + far + base + far):
            self._assert_same_decisions(candidates, DEFAULT_RMSD_CUTOFF)
        unique = _UniqueCoordinateSet(DEFAULT_RMSD_CUTOFF)
        for coor in base[:10] + far[:1] + base:
            unique.add(coor)
        assert unique._cells is None
        # cutoffs for which no cell size exists
        for cutoff in (0.0, -0.01, np.nan, np.inf, 1e-200, 1e150):
            self._assert_same_decisions(base + base, cutoff)
        # NaN/inf in the last atom, as first or as a later candidate
        for bad in (np.nan, np.inf, -np.inf):
            for position in (0, 25):
                broken = [c.copy() for c in base]
                broken[position][-1, 2] = bad
                self._assert_same_decisions(broken + base, DEFAULT_RMSD_CUTOFF)
        # no atoms at all
        empty = _UniqueCoordinateSet(DEFAULT_RMSD_CUTOFF)
        assert empty.add(np.zeros((0, 3)))

    def test_differing_atom_counts_use_generic_check(self):
        from qfit.qfit import (_UniqueCoordinateSet, _is_new_conformer_unique,
                               DEFAULT_RMSD_CUTOFF)
        rng = np.random.default_rng(3)
        first = list(rng.random((30, 8, 3)) * 5)
        unique = _UniqueCoordinateSet(DEFAULT_RMSD_CUTOFF)
        for coor in first:
            assert unique.add(coor)
        assert not unique.add(first[3] + 1e-4)
        # a different atom count is left to the generic check, whatever it
        # does with it (it cannot broadcast these shapes)
        other = rng.random((10, 3))

        def outcome(check):
            try:
                return bool(check())
            except Exception as err:  # pylint: disable=broad-except
                return type(err)

        expected = outcome(lambda: _is_new_conformer_unique(
            other, list(first), DEFAULT_RMSD_CUTOFF))
        assert outcome(lambda: unique.add(other)) == expected
        assert unique._stacked is None
