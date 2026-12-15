"""The occupancy constraints written for phenix.refine.

phenix.refine makes the occupancies of the selections inside one
constrained_group sum to one, so a multiconformer segment has to be written as
one group with one selection per altloc. One group per altloc ties nothing
together and lets the sum drift above one.
"""

import importlib.util
import re
from pathlib import Path

import pytest

from qfit import Structure

SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "post"
SCRIPT = SCRIPT / "create_restraints_file.py"
BACKBONE = (("N", "N"), ("CA", "C"), ("C", "C"), ("O", "O"), ("CB", "C"))


@pytest.fixture(scope="module")
def script():
    spec = importlib.util.spec_from_file_location("create_restraints_file", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _model(tmp_path, residues):
    """Writes a poly-ALA model; residues are (chain, resseq, icode, altlocs)."""
    lines = ["CRYST1   50.000   50.000   50.000  90.00  90.00  90.00 P 1"]
    serial = 0
    for index, (chain, resseq, icode, altlocs) in enumerate(residues):
        for name, element in BACKBONE:
            for shift, altloc in enumerate(altlocs or " "):
                serial += 1
                x = 3.8 * index + 0.3 * shift
                y = 1.5 * BACKBONE.index((name, element))
                occupancy = 1.0 / len(altlocs or " ")
                lines.append(
                    f"ATOM  {serial:5d}  {name:<3s}{altloc}ALA {chain}{resseq:4d}"
                    f"{icode or ' '}   {x:8.3f}{y:8.3f}{0.0:8.3f}"
                    f"{occupancy:6.2f}{20.0:6.2f}          {element:>2s}"
                )
    lines.append("END")
    path = tmp_path / "model.pdb"
    path.write_text("\n".join(lines) + "\n")
    return Structure.fromfile(str(path)).reorder()


def _groups(script, tmp_path, residues):
    """Returns the constrained groups as lists of (altloc, residue selection)."""
    out = tmp_path / "qFit_occupancy.params"
    script.create_refine_restraints(_model(tmp_path, residues), str(out))
    text = out.read_text()
    assert text.count("{") == text.count("}")
    assert text.startswith("refinement {\n  refine {\n    occupancies {\n")
    groups = []
    for body in re.findall(r"constrained_group \{(.*?)\n\s*\}", text, re.S):
        selections = re.findall(r"selection = altid (\S+) and \((.*)\)$", body, re.M)
        assert len(selections) == body.count("selection")
        groups.append(selections)
    assert len(groups) == text.count("constrained_group")
    return groups


def test_segment_is_one_group_with_one_selection_per_altloc(script, tmp_path):
    groups = _groups(
        script,
        tmp_path,
        [
            ("A", 1, "", ""),
            ("A", 2, "", "AB"),
            ("A", 3, "", "AB"),
            ("A", 4, "", ""),
        ],
    )
    residues = "(chain A and resid 2) or (chain A and resid 3)"
    assert groups == [[("A", residues), ("B", residues)]]


def test_default_output_file_is_in_working_directory(script, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    script.create_refine_restraints(_model(tmp_path, [("A", 1, "", "AB")]))
    text = (tmp_path / "qFit_occupancy.params").read_text()
    assert text == (
        "refinement {\n"
        "  refine {\n"
        "    occupancies {\n"
        "      constrained_group {\n"
        "        selection = altid A and ((chain A and resid 1))\n"
        "        selection = altid B and ((chain A and resid 1))\n"
        "      }\n"
        "    }\n"
        "  }\n"
        "}\n"
    )


def test_segment_at_end_of_chain_and_file_is_written(script, tmp_path):
    groups = _groups(
        script,
        tmp_path,
        [
            ("A", 1, "", ""),
            ("A", 2, "", "AB"),
            ("B", 1, "", ""),
            ("B", 2, "", "AB"),
            ("B", 3, "", "AB"),
        ],
    )
    chain_a = "(chain A and resid 2)"
    chain_b = "(chain B and resid 2) or (chain B and resid 3)"
    assert groups == [
        [("A", chain_a), ("B", chain_a)],
        [("A", chain_b), ("B", chain_b)],
    ]


def test_segments_of_adjacent_chains_keep_their_own_chain(script, tmp_path):
    groups = _groups(
        script,
        tmp_path,
        [("A", 5, "", "AB"), ("B", 5, "", "AB"), ("B", 6, "", "")],
    )
    assert groups == [
        [("A", "(chain A and resid 5)"), ("B", "(chain A and resid 5)")],
        [("A", "(chain B and resid 5)"), ("B", "(chain B and resid 5)")],
    ]


def test_segment_ends_where_altloc_set_changes(script, tmp_path):
    groups = _groups(
        script,
        tmp_path,
        [
            ("A", 1, "", "AB"),
            ("A", 2, "", "AB"),
            ("A", 3, "", "ABC"),
            ("A", 4, "", "AB"),
        ],
    )
    first = "(chain A and resid 1) or (chain A and resid 2)"
    assert groups == [
        [("A", first), ("B", first)],
        [(alt, "(chain A and resid 3)") for alt in "ABC"],
        [("A", "(chain A and resid 4)"), ("B", "(chain A and resid 4)")],
    ]


def test_insertion_codes_are_kept(script, tmp_path):
    groups = _groups(
        script,
        tmp_path,
        [
            ("A", 51, "", ""),
            ("A", 52, "", "AB"),
            ("A", 52, "A", "AB"),
            ("A", 53, "", ""),
        ],
    )
    residues = "(chain A and resid 52) or (chain A and resid 52A)"
    assert groups == [[("A", residues), ("B", residues)]]


def test_single_conformer_model_has_no_groups(script, tmp_path):
    assert _groups(script, tmp_path, [("A", 1, "", ""), ("A", 2, "", "")]) == []
