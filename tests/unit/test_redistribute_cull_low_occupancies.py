"""The count printed by redistribute_cull_low_occupancies.

The final-refinement scripts read the last line of output and repeat their
refine-and-cull loop while it is greater than 1, so it has to be the number of
residues that lost atoms, not the number of residues in the model.
"""

import shutil
import sys
from pathlib import Path

import pytest

from qfit import Structure
from qfit.command_line import redistribute_cull_low_occupancies as cull

# ALA-LYS-ALA; LYS 2 has altlocs A, B, C at occupancy 0.35, 0.35, 0.30.
MODEL = Path(__file__).resolve().parents[1] / "data" / "AKA_p6322_3conf.pdb"


def _set_occupancies(text, occupancies):
    """Returns PDB text with the occupancy of each listed altloc replaced."""
    lines = []
    for line in text.splitlines():
        if line.startswith("ATOM") and line[16] in occupancies:
            line = f"{line[:54]}{occupancies[line[16]]:6.2f}{line[60:]}"
        lines.append(line)
    return "\n".join(lines) + "\n"


def _run(tmp_path, monkeypatch, capsys, occupancies=None):
    model = tmp_path / "model.pdb"
    if occupancies is None:
        shutil.copy(MODEL, model)
    else:
        model.write_text(_set_occupancies(MODEL.read_text(), occupancies))
    monkeypatch.chdir(tmp_path)
    argv = ["redistribute_cull_low_occupancies", "-occ", "0.09", "model.pdb"]
    monkeypatch.setattr(sys, "argv", argv)
    cull.main()
    last_line = capsys.readouterr().out.strip().splitlines()[-1]
    return int(last_line), Structure.fromfile(str(tmp_path / "model_norm.pdb"))


def _altloc_occupancies(structure):
    lys = structure.extract("resi", 2, "==")
    return {alt: round(float(q), 2) for alt, q in zip(lys.altloc, lys.q)}


def test_count_is_zero_when_nothing_is_below_cutoff(tmp_path, monkeypatch, capsys):
    count, out = _run(tmp_path, monkeypatch, capsys)
    assert count == 0
    assert out.natoms == Structure.fromfile(str(MODEL)).natoms
    assert _altloc_occupancies(out) == {"A": 0.35, "B": 0.35, "C": 0.30}


def test_count_is_one_when_one_residue_loses_a_conformer(
    tmp_path, monkeypatch, capsys
):
    count, out = _run(
        tmp_path, monkeypatch, capsys, occupancies={"A": 0.50, "B": 0.45, "C": 0.05}
    )
    assert count == 1
    occupancies = _altloc_occupancies(out)
    assert set(occupancies) == {"A", "B"}
    assert sum(occupancies.values()) == pytest.approx(1.0)


def test_count_ignores_residues_that_are_only_renormalized(
    tmp_path, monkeypatch, capsys
):
    """Occupancies that do not sum to 1 are rescaled, but nothing is culled."""
    count, out = _run(
        tmp_path, monkeypatch, capsys, occupancies={"A": 0.30, "B": 0.30, "C": 0.30}
    )
    assert count == 0
    occupancies = _altloc_occupancies(out)
    assert set(occupancies) == {"A", "B", "C"}
    assert sum(occupancies.values()) == pytest.approx(1.0)
