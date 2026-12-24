"""Issue 11: the 1G8A benchmark (scripts/benchmarks/bench_qfit_protein.py)
with two builds, compared.

Run the benchmark once per build:

    python scripts/benchmarks/bench_qfit_protein.py --out <build>.json --save-model <build>.pdb

then

    benchmark_report.py <repository root> <main.json> <main.pdb> <fix.json> <fix.pdb> <output directory>

writes benchmark_times.csv (seconds per stage and per residue) and
benchmark_model.csv (every residue whose conformers differ between the two
output models, and all residues of the residue stage).
"""

import csv
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "issue-22"))
import fit_report  # pylint: disable=wrong-import-position


def _residues(structure):
    """{(chain, resi): [conformer structures]} for the protein residues."""
    out = {}
    for rg in structure.extract("record", "ATOM").residue_groups:
        altlocs = sorted(set(rg.altloc) - {""}) or [""]
        out[(rg.chain[0], int(rg.resi[0]))] = [
            rg.extract("altloc", ("", a)) for a in altlocs]
    return out


def _shift(conformers, others):
    """Largest distance of a conformer to the nearest one of the other
    model (rms over the atoms they share by name)."""
    worst = 0.0
    for conf in conformers:
        best = np.inf
        for other in others:
            names = [n for n in conf.name if n in set(other.name)]
            a = np.array([conf.coor[list(conf.name).index(n)] for n in names])
            b = np.array([other.coor[list(other.name).index(n)]
                          for n in names])
            best = min(best, float(np.sqrt(np.mean(np.sum((a - b) ** 2, 1)))))
        worst = max(worst, best)
    return worst


def _b_ratio(conformer, start):
    """Mean over the atoms of B in the output model / B in the input."""
    b_start = dict(zip(start.name, start.b))
    return float(np.mean([b / b_start[n] for n, b in
                          zip(conformer.name, conformer.b) if n in b_start]))


def _fmt(values, digits=2):
    return " ".join(f"{v:.{digits}f}" for v in values)


def main(root, main_json, main_pdb, fix_json, fix_pdb, out_dir):
    from qfit.structure import Structure
    with open(main_json) as f:
        t_main = json.load(f)
    with open(fix_json) as f:
        t_fix = json.load(f)
    rows = []
    for key in t_main["residues"]:
        rows.append({"stage": "residue " + key,
                     "main_seconds": round(t_main["residues"][key]["seconds"], 1),
                     "fix_seconds": round(t_fix["residues"][key]["seconds"], 1)})
    rows.append({"stage": "residues total",
                 "main_seconds": round(t_main["residues_total_seconds"], 1),
                 "fix_seconds": round(t_fix["residues_total_seconds"], 1)})
    for stage in ("overhead", "segment"):
        rows.append({"stage": stage,
                     "main_seconds": round(t_main[stage]["seconds"], 1),
                     "fix_seconds": round(t_fix[stage]["seconds"], 1)})
    rows.append({"stage": "total",
                 "main_seconds": round(sum(
                     r["main_seconds"] for r in rows[-3:]), 1),
                 "fix_seconds": round(sum(
                     r["fix_seconds"] for r in rows[-3:]), 1)})
    for row in rows:
        row["fix_over_main"] = round(
            row["fix_seconds"] / row["main_seconds"], 2)
    _write(os.path.join(out_dir, "benchmark_times.csv"), rows)

    data = os.path.join(root, "tests", "basic_qfit_protein_test")
    start = _residues(Structure.fromfile(
        os.path.join(data, "1G8A_refined.pdb")))
    m_main = _residues(Structure.fromfile(main_pdb))
    m_fix = _residues(Structure.fromfile(fix_pdb))
    fitted = {int(k.split("_")[1]) for k in t_main["residues"]}
    rows = []
    for key in sorted(m_main):
        a, b = m_main[key], m_fix.get(key)
        if b is None:
            continue
        input_b = float(start[key][0].b.mean())
        qa = [float(c.q.max()) for c in a]
        qb = [float(c.q.max()) for c in b]
        ba = [_b_ratio(c, start[key][0]) for c in a]
        bb = [_b_ratio(c, start[key][0]) for c in b]
        shift = max(_shift(a, b), _shift(b, a))
        same = (len(a) == len(b) and np.allclose(qa, qb, atol=0.005)
                and np.allclose(ba, bb, atol=0.005) and shift < 0.005)
        if same and key[1] not in fitted:
            continue
        rows.append({
            "residue": f"{a[0].resn[0]}{key[1]}",
            "in_residue_stage": key[1] in fitted,
            "input_b": round(input_b, 2),
            "main_n_conformers": len(a), "fix_n_conformers": len(b),
            "main_occupancies": _fmt(qa), "fix_occupancies": _fmt(qb),
            "main_b_over_input": _fmt(ba), "fix_b_over_input": _fmt(bb),
            "largest_shift": round(shift, 2), "identical": same})
    _write(os.path.join(out_dir, "benchmark_model.csv"), rows)


def _write(path, rows):
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main(*sys.argv[1:])
