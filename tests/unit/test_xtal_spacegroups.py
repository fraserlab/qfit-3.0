import pytest
from libtbx.utils import Sorry

from qfit.xtal.spacegroups import getSpaceGroup

from .base_test_case import UnitBase


class TestSpaceGroups(UnitBase):
    # https://www.rcsb.org/stats/distribution-space-group
    PDB_SPACE_GROUPS = [
        "P 21 21 21",
        "P 1 21 1",
        "C 1 2 1",
        "C 2 2 21",
        "P 21 21 2",
        "P 1",
        "P 43 21 2",
        "P 41 21 2",
        "P 32 2 1",
        "P 31 2 1",
        "I 2 2 2",
        "P 61 2 2",
        "P 65 2 2",
        "H 3 2",
        "H 3",
        "P 61",
        "P 65",
        "P 63",
        "P 43",
        "P 2 21 21",
        "P 41",
        "I 4 2 2",
        "P 32",
        "P 31",
        "I 41 2 2",
        "P 42 21 2",
        "P 63 2 2",
        "I 4",
        "P 21 3",
        "I 2 3",
        "P 3 2 1",
        "P 4 21 2",
        "P 62 2 2",
        "P 64 2 2",
        "I 1 2 1",
        "I 41",
        "P 41 2 2",
        "P 43 2 2",
        "P 21 2 21",
        "I 21 3",
        "C 2 2 2",
        "I 21 21 21",
        "P 64",
        "P 6",
        "P 1 2 1",
        "P 62",
        "F 4 3 2",
        "P 3",
        "P 41 3 2",
        "F 2 2 2",
        "P 2 2 21",
        "I 4 3 2",
        "P 32 1 2",
        "P 31 1 2",
        "P 43 3 2",
        "P 6 2 2",
        "P 4",
        "F 2 3",
        "P 42",
        "I 41 3 2",
        "F 41 3 2",
        "P 2 3",
        "P 42 2 2",
        "P 4 3 2",
        "P 4 2 2",
        "P -1",
        "P 42 3 2",
        "B 1 1 2",
        "P 3 1 2",
        "P 2 2 2",
        "P 1 1 21",
        "P 21 2 2",
        "P 1 21/c 1",
        "P 1 21/n 1",
        "R 3",
        "R 3 2",
        "C 1 2/c 1",
        "P 2 21 2",
        "I 41/a",
        "H -3",
        "A 1 2 1",
        "P -3",
        "P 1 1 2",
        "P b c a",
        "B 2 21 2",
        "I -4 2 d",
        "I -4 c 2",
        "P 3 1 c",
        "P c a b",
        "P n n a",
    ]
    # XXX these are in the PDB list but CCTBX does not know about them
    PDB_UNKNOWN = ["I 1 21 1", "C 1 21 1", "P 21 21 2 A", "C 4 21 2", "F 4 2 2", "A 1"]

    def test_from_cctbx(self):
        for name in self.PDB_SPACE_GROUPS:
            g1 = getSpaceGroup(name)
        with pytest.raises(Sorry):
            group = getSpaceGroup("ABC123")

    def test_from_symbol_cached_matches_cctbx(self):
        # from_symbol keeps one SpaceGroup per symbol; it must describe the
        # same group as a new conversion from cctbx
        import numpy as np
        from cctbx.sgtbx import space_group_info
        from qfit.xtal.spacegroups import SpaceGroup
        for symbol in ("P1", "P 1 21 1", "P21", 4, "P212121", 19, "P6322",
                       "C 1 2 1", "I 41 2 2", "F 4 3 2", "R 3 :H"):
            for _ in range(2):
                cached = SpaceGroup.from_symbol(symbol)
                fresh = SpaceGroup.from_cctbx(space_group_info(symbol))
                for name in ("number", "num_sym_equiv",
                             "num_primitive_sym_equiv", "short_name",
                             "point_group_name", "crystal_system", "pdb_name"):
                    assert getattr(cached, name) == getattr(fresh, name)
                assert len(cached.symop_list) == len(fresh.symop_list)
                for a, b in zip(cached.symop_list, fresh.symop_list):
                    assert np.array_equal(a.R, b.R)
                    assert np.array_equal(a.t, b.t)
                    assert a.R.dtype == b.R.dtype and a.t.dtype == b.t.dtype
            assert SpaceGroup.from_symbol(symbol) is cached
            assert getSpaceGroup(symbol) is cached
            # shared, so not writable
            with pytest.raises(ValueError):
                cached.symop_list[0].R[0, 0] = 2.0
        # a number and the equal string are different lookups for cctbx
        assert SpaceGroup.from_symbol(4).number == 4
        with pytest.raises(Sorry):
            getSpaceGroup("not a space group")
        with pytest.raises(Sorry):
            getSpaceGroup("not a space group")

    # Settings other than the standard one of their space-group number
    NON_STANDARD_SETTINGS = [
        "P 2 21 21",
        "P 21 2 21",
        "P 1 1 21",
        "I 1 2 1",
        "P 1 21/n 1",
        "R 3 :R",
    ]

    def test_to_cctbx_keeps_setting(self):
        from cctbx.sgtbx import space_group_info
        from qfit.xtal.spacegroups import SpaceGroup
        for symbol in self.NON_STANDARD_SETTINGS + self.PDB_SPACE_GROUPS:
            info = space_group_info(symbol)
            for group in (SpaceGroup.from_cctbx(info), getSpaceGroup(symbol)):
                assert group.number == info.type().number()
                assert str(group.to_cctbx()) == str(info)
                assert group.to_cctbx().group() == info.group()
                assert group.as_cctbx_group() == info.group()
                # and back again: same symmetry operations, in the same order
                again = SpaceGroup.from_cctbx(group.to_cctbx())
                assert again.short_name == group.short_name
                assert len(again.symop_list) == len(group.symop_list)
                for a, b in zip(again.symop_list, group.symop_list):
                    assert a == (b.R, b.t)
        # the non-standard settings really differ from the standard ones
        for symbol in self.NON_STANDARD_SETTINGS:
            info = space_group_info(symbol)
            assert space_group_info(info.type().number()).group() != info.group()

    def test_pdb_name_is_the_space_group_name(self):
        from cctbx.sgtbx import space_group_info
        from qfit.xtal.spacegroups import SpaceGroup
        for symbol in ("P 2 21 21", "P 21 21 2", "P 1", "C 1 2 1"):
            assert SpaceGroup.from_cctbx(space_group_info(symbol)).pdb_name == symbol
            assert getSpaceGroup(symbol).pdb_name == symbol

    def test_get_space_group_returns_instance_unchanged(self):
        group = getSpaceGroup("P 2 21 21")
        assert getSpaceGroup(group) is group
