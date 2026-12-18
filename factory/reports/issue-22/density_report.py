"""Model density of the CCTBX transformer against the map it models (issue 22).

Measure, once per build:

    python density_report.py measure <repository root> <out.json>

- "p1": the peptide tests/data/GNNAFNS_multiconf.pdb with its cell declared
  P1, model structure factors from phenix.fmodel at several resolutions, and
  the correlation (CC) and real-space R of the transformer's model density
  with the map from those structure factors, at the grid points within
  0.5 + d_min/3 A of an atom. Transformers are set up as qfit.py does it.
- "symmetry": the same in the peptide's real space group (P 1 21 1) and for
  tests/data/AKA_p6322_3conf.pdb, over the whole map.
- "box": the density of one residue computed on a box cut out of the map
  (padding 8 A), against the same density computed in the full cell.
- "scaling": S and k from MapScaler for the ligand test data.

Then combine two measurements into the CSV files and the figure:

    python density_report.py report <before.json> <after.json> <output dir>
"""

import csv
import json
import os
import sys
import tempfile

import numpy as np


def _to_p1(pdb_file):
    out = tempfile.NamedTemporaryFile(suffix="-p1.pdb", delete=False).name
    with open(pdb_file) as pdb_in, open(out, "w") as pdb_out:
        for line in pdb_in:
            if line.startswith("CRYST1"):
                line = line[:55] + "P 1\n"
            pdb_out.write(line)
    return out


def _agreement(model, reference, mask):
    m, r = model[mask], reference[mask]
    cc = np.corrcoef(m, r)[0, 1]
    a, b = np.polyfit(m, r, 1)
    rsr = np.abs(a * m + b - r).sum() / np.abs(r).sum()
    return round(float(cc), 4), round(float(rsr), 4)


def _transformer(impl, structure, xmap):
    from qfit.xtal.transformer import get_transformer
    t = get_transformer(
        impl, structure, xmap.zeros_like(xmap),
        smax=1 / (2 * xmap.resolution.high),
        smin=1 / (2 * xmap.resolution.low),
        simple=False)
    t.initialize()
    t.reset(full=True)
    return t


def _mask(t, d_min):
    t.mask(rmax=0.5 + d_min / 3.0)
    mask = t.xmap.array > 0
    t.reset(full=True)
    return mask


def measure(root, out_file):
    from qfit.structure import Structure
    from qfit.utils.mock_utils import create_fmodel
    from qfit.xtal.scaler import MapScaler
    from qfit.xtal.volume import XMap

    data = os.path.join(root, "tests", "data")
    peptide = os.path.join(data, "GNNAFNS_multiconf.pdb")
    results = {"p1": [], "symmetry": [], "box": [], "scaling": []}

    peptide_p1 = _to_p1(peptide)
    for d_min in (1.0, 1.2, 1.5, 1.8, 2.0, 2.2, 2.5, 3.0):
        mtz = create_fmodel(peptide_p1, high_resolution=d_min)
        structure = Structure.fromfile(peptide_p1)
        xmap = XMap.fromfile(mtz, label="FWT,PHIFWT")
        for impl in ("cctbx", "qfit"):
            t = _transformer(impl, structure, xmap)
            mask = _mask(t, d_min)
            t.density()
            cc, rsr = _agreement(t.xmap.array, xmap.array, mask)
            results["p1"].append(dict(
                d_min=d_min, transformer=impl, cc=cc, rsr=rsr))
        if d_min in (1.0, 1.8, 3.0):
            residue = structure.extract("resi", 5)
            full = _transformer("cctbx", residue, xmap)
            full.density()
            expected = full.xmap.extract(residue.coor, padding=8.0).array
            box = _transformer(
                "cctbx", residue, xmap.extract(residue.coor, padding=8.0))
            mask = _mask(box, d_min)
            box.density()
            cc, rsr = _agreement(box.xmap.array, expected, mask)
            results["box"].append(dict(
                d_min=d_min, grid="x".join(str(n) for n in box.xmap.shape),
                cc=cc, rsr=rsr))

    for name, pdb_file, d_min in (
            ("GNNAFNS P 1 21 1", peptide, 1.8),
            ("AKA P 63 2 2", os.path.join(data, "AKA_p6322_3conf.pdb"), 1.5)):
        mtz = create_fmodel(pdb_file, high_resolution=d_min)
        structure = Structure.fromfile(pdb_file)
        xmap = XMap.fromfile(mtz, label="FWT,PHIFWT")
        for impl in ("cctbx", "qfit"):
            t = _transformer(impl, structure, xmap)
            t.density()
            everywhere = np.ones(xmap.array.shape, dtype=bool)
            cc, rsr = _agreement(t.xmap.array, xmap.array, everywhere)
            results["symmetry"].append(dict(
                case=name, d_min=d_min, transformer=impl, cc=cc, rsr=rsr))

    ligand = os.path.join(root, "tests", "qfit_ligand_test")
    for name in ("3NM0", "5C40"):
        structure = Structure.fromfile(os.path.join(ligand, name + ".pdb"))
        for impl in ("cctbx", "qfit"):
            xmap = XMap.fromfile(
                os.path.join(ligand, name + "_composite_omit_map.mtz"),
                label="2FOFCWT,PH2FOFCWT")
            radius = 0.5 + xmap.resolution.high / 3.0
            s, k = MapScaler(xmap).scale(
                structure, radius=radius, transformer=impl)
            results["scaling"].append(dict(
                case=name, d_min=round(xmap.resolution.high, 2),
                transformer=impl, S=round(float(s), 4), k=round(float(k), 4)))

    with open(out_file, "w") as out:
        json.dump(results, out, indent=1)


def report(before_file, after_file, out_dir):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    with open(before_file) as f:
        before = json.load(f)
    with open(after_file) as f:
        after = json.load(f)

    def rows(section, keys):
        out = []
        for b, a in zip(before[section], after[section]):
            assert all(b[key] == a[key] for key in keys)
            row = {key: b[key] for key in keys}
            for key in b:
                if key not in keys:
                    row[key + "_before"] = b[key]
                    row[key + "_after"] = a[key]
            out.append(row)
        return out

    def write(name, table):
        with open(os.path.join(out_dir, name), "w", newline="") as out:
            writer = csv.DictWriter(out, fieldnames=list(table[0]))
            writer.writeheader()
            writer.writerows(table)

    p1 = rows("p1", ("d_min", "transformer"))
    write("density_vs_fmodel_map.csv", p1)
    write("density_full_cell_symmetry.csv",
          rows("symmetry", ("case", "d_min", "transformer")))
    # the reference here is the build's own full-cell density, so only the
    # build with the resolution limit has something to compare
    write("density_extracted_box.csv", after["box"])
    write("scaling_before_after.csv",
          rows("scaling", ("case", "d_min", "transformer")))

    cctbx = [row for row in p1 if row["transformer"] == "cctbx"]
    qfit = [row for row in p1 if row["transformer"] == "qfit"]
    d_min = [row["d_min"] for row in cctbx]
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.6))
    for ax, key, label in ((axes[0], "cc", "correlation with the fmodel map"),
                           (axes[1], "rsr", "real-space R against the fmodel map")):
        ax.plot(d_min, [row[key + "_before"] for row in cctbx], "o-",
                color="#c44e52", label="cctbx transformer, before")
        ax.plot(d_min, [row[key + "_after"] for row in cctbx], "o-",
                color="#4c72b0", label="cctbx transformer, after")
        ax.plot(d_min, [row[key + "_after"] for row in qfit], "s--",
                color="#888888", label="qfit transformer (unchanged)")
        ax.set_xlabel("resolution of the map (Å)")
        ax.set_ylabel(label)
        ax.grid(alpha=0.3)
    axes[0].legend(frameon=False, fontsize=8, loc="lower left")
    fig.suptitle("Model density near the atoms, GNNAFNS peptide in P1",
                 fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "density_vs_fmodel_map.png"), dpi=150)


if __name__ == "__main__":
    if len(sys.argv) == 4 and sys.argv[1] == "measure":
        measure(sys.argv[2], sys.argv[3])
    elif len(sys.argv) == 5 and sys.argv[1] == "report":
        report(sys.argv[2], sys.argv[3], sys.argv[4])
    else:
        sys.exit(__doc__)
