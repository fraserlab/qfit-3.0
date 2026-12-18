"""Before/after evidence for issue 22: what qFit fits with each build.

Every subcommand measures the build it is run with and writes JSON; run it
once per build (PYTHONPATH and PATH pointing at that build), then combine the
files with "report".

    fit_report.py synthetic <case> <transformer> <work dir> <out.json>
        qfit_protein on synthetic data with known truth: the tripeptides of
        tests/test_qfit_protein_synth.py (A-X-A, two conformers of X at
        occupancy 0.5 and one B-factor) and the serine monomer in a 6 A cell.
        Records the conformers of the output model.
    fit_report.py truth <case> <transformer> <work dir> <out.json>
        Sets a residue job up as qfit_protein does, gives it the two true
        conformers and scans their B-factor: QP occupancies and residual.
    fit_report.py scaling <repository root> <out.json>
        S and k of MapScaler for the real data in tests/.
    fit_report.py protein <repository root> <transformer> <work dir> <out.json>
        The residue stage of the 1G8A benchmark; conformers per residue.
    fit_report.py ligand <repository root> <name> <transformer> <work dir> <out.json>
        qfit_ligand on a ligand test set; conformers of the output.
    fit_report.py report <directory with the JSON files> <output directory>
"""

import csv
import glob
import json
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np

# residue: (d_min, B) as in TestQfitProteinSidechainRebuild
SYNTHETIC = {
    "ARG": (1.4, 10), "ASP": (1.5, 10), "CYS": (1.5, 10), "GLN": (1.3, 10),
    "GLU": (1.2, 8), "HIS": (1.3, 10), "ILE": (1.35, 10), "LEU": (1.4, 10),
    "LYS": (1.3, 10), "MET": (1.3, 10), "PHE": (1.3, 10), "SER": (1.3, 10),
    "THR": (1.5, 10), "TRP": (1.5, 10), "TYR": (1.3, 10), "VAL": (1.3, 10),
    "SERBOX": (1.5, 8),
}
# cases whose test in tests/test_qfit_protein_synth.py is marked skip (the
# SER test, also skipped, uses B = 2)
SKIPPED_TESTS = ("PHE", "SER", "TRP", "TYR")
SAMPLING_ARGS = ["--backbone-amplitude", "0.1", "--rotamer-neighborhood", "10"]
LIGANDS = {
    "3NM0": ("3NM0.pdb", "3NM0_composite_omit_map.mtz", "A,800",
             "C[C@H]1C[C@H](N=C(C1)N)C[C@@H]2CNC[C@@H]2OCCNCC(c3ccccc3)(F)F",
             ["-nc", "100"]),
    "5C40": ("5C40.pdb", "5C40_composite_omit_map.mtz", "A,401",
             "c1nc(c2c(n1)n(cn2)[C@H]3[C@@H]([C@@H]([C@H](O3)CO[P@@](=O)(O)O"
             "[P@](=O)(CP(=O)(O)O)O)O)O)N",
             ["-nc", "5000"]),
    "5AGK": ("5AGK.pdb", "5AGK_composite_omit_map.mtz", "B,801",
             r"[H]/N=C(\CS(=O)C)/NCCC[C@@H](C(=O)O)N",
             ["-nc", "500"]),
}
SCALING = [
    ("3NM0", "qfit_ligand_test/3NM0.pdb",
     "qfit_ligand_test/3NM0_composite_omit_map.mtz"),
    ("5C40", "qfit_ligand_test/5C40.pdb",
     "qfit_ligand_test/5C40_composite_omit_map.mtz"),
    ("5AGK", "qfit_ligand_test/5AGK.pdb",
     "qfit_ligand_test/5AGK_composite_omit_map.mtz"),
    ("4MS6", "qfit_ligand_test/4ms6.pdb",
     "qfit_ligand_test/4ms6_composite_map.mtz"),
    ("1G8A", "basic_qfit_protein_test/1G8A_refined.pdb",
     "basic_qfit_protein_test/composite_omit_map.mtz"),
]
BENCHMARK_RESIDUES = [62, 63, 64, 65, 66, 67, 68, 69, 97, 109, 167]


def _runner():
    from qfit.utils.mock_utils import BaseTestRunner

    class Runner(BaseTestRunner):
        def runTest(self):
            pass

    return Runner()


def _synthetic_inputs(case, work_dir):
    """The models are made once and shared by every build."""
    multi = os.path.join(work_dir, f"{case}_multi.pdb")
    single = os.path.join(work_dir, f"{case}_single.pdb")
    if not os.path.exists(multi):
        runner = _runner()
        if case == "SERBOX":
            made = runner._get_serine_monomer_inputs()
        else:
            made = runner._create_mock_multi_conf_3mer(
                case, set_b_iso=SYNTHETIC[case][1])
        shutil.copy(made[0], multi)
        shutil.copy(made[1], single)
    return multi, single, (1 if case == "SERBOX" else 2)


def _conformers(structure, chain, resi):
    """Occupancy, mean B and chi angles of each conformer of a residue."""
    out = []
    sel = structure.extract("chain", chain, "==").extract("resi", resi, "==")
    altlocs = sorted(set(sel.altloc) - {""}) or [""]
    for altloc in altlocs:
        conf = sel.extract("altloc", ("", altloc))
        entry = {"altloc": altloc,
                 "q": round(float(conf.q.max()), 3),
                 "b": round(float(conf.b.mean()), 2)}
        try:
            residue = conf.chains[0].conformers[0].residues[0]
            entry["chi"] = [round(float(residue.get_chi(i)), 1)
                            for i in range(1, residue.nchi + 1)]
        except Exception:  # not a rotamer residue
            pass
        out.append(entry)
    return out


def synthetic(case, transformer, work_dir, out_file):
    from qfit.structure import Structure
    multi, single, resi = _synthetic_inputs(case, work_dir)
    d_min = SYNTHETIC[case][0]
    runner = _runner()
    run_dir = tempfile.mkdtemp(prefix=f"{case}-{transformer}-")
    os.chdir(run_dir)
    mtz = runner._create_fmodel(multi, high_resolution=d_min)
    subprocess.check_call(
        ["qfit_protein", mtz, single, "--resolution", str(d_min),
         "--label", "FWT,PHIFWT", "--transformer", transformer]
        + SAMPLING_ARGS,
        stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    model = "multiconformer_model2.pdb"
    mtz_out = runner._create_fmodel(model, high_resolution=d_min,
                                    reference_file=mtz)
    from iotbx.file_reader import any_file
    from cctbx.array_family import flex
    f1 = any_file(mtz).file_object.as_miller_arrays()[0].data()
    f2 = any_file(mtz_out).file_object.as_miller_arrays()[0].data()
    cc = flex.linear_correlation(flex.abs(f1), flex.abs(f2)).coefficient()
    truth = _conformers(Structure.fromfile(multi), "A", resi)
    found = _conformers(Structure.fromfile(model), "A", resi)
    rot_in = runner._get_model_rotamers(multi, 15)
    rot_out = runner._get_model_rotamers(model, 15)
    result = {
        "case": case, "transformer": transformer, "d_min": d_min,
        "true_b": SYNTHETIC[case][1], "truth": truth, "found": found,
        "map_cc": round(float(cc), 4),
        "same_rotamers": all(rot_in[k] == rot_out[k] for k in rot_in),
    }
    with open(out_file, "w") as f:
        json.dump(result, f, indent=1)


def truth(case, transformer, work_dir, out_file,
          factors=(0.25, 0.5, 0.75, 0.9, 1.0, 1.1, 1.3, 1.5, 2.0)):
    from qfit.command_line.qfit_protein import (
        build_argparser, prepare_qfit_protein)
    from qfit.qfit import QFitOptions, QFitRotamericResidue
    from qfit.structure import Structure
    multi, single, resi = _synthetic_inputs(case, work_dir)
    d_min = SYNTHETIC[case][0]
    mtz = _runner()._create_fmodel(multi, high_resolution=d_min)
    args = build_argparser().parse_args(
        [mtz, single, "--resolution", str(d_min), "--label", "FWT,PHIFWT",
         "--transformer", transformer, "-d", tempfile.mkdtemp()])
    options = QFitOptions()
    options.apply_command_args(args)
    job = prepare_qfit_protein(options)
    residue = (job.structure.extract("resi", resi, "==")["A"]
               .conformers[0][(resi, "")])
    qfit = QFitRotamericResidue(
        residue, job.structure.copy(),
        job.get_map_around_substructure(residue), options)
    true_residue = Structure.fromfile(multi).extract("resi", resi, "==")
    confs = [true_residue.extract("altloc", ("", a))
             for a in sorted(set(true_residue.altloc) - {""})]
    scan = []
    for factor in factors:
        qfit._coor_set = [c.coor for c in confs]
        qfit._bs = [c.b * factor for c in confs]
        qfit._convert()
        residual = qfit._solve_qp()
        scan.append({"b": round(float(confs[0].b[0] * factor), 2),
                     "occupancies": [round(float(q), 3)
                                     for q in qfit._occupancies],
                     "residual": round(float(residual), 3)})
    # the target against the true model
    qfit._coor_set = [c.coor for c in confs]
    qfit._bs = [c.b for c in confs]
    qfit._convert()
    model = sum(0.5 * m for m in qfit._models)
    slope, intercept = np.polyfit(model, qfit._target, 1)
    best = min(scan, key=lambda s: s["residual"])
    at_truth = [s for s in scan if s["b"] == SYNTHETIC[case][1]][0]
    result = {"case": case, "transformer": transformer, "d_min": d_min,
              "true_b": SYNTHETIC[case][1], "scan": scan,
              "best_b": best["b"],
              "occupancies_at_true_b": at_truth["occupancies"],
              "residual_at_true_b": at_truth["residual"],
              "target_slope": round(float(slope), 3),
              "target_intercept": round(float(intercept), 3)}
    with open(out_file, "w") as f:
        json.dump(result, f, indent=1)


def scaling(root, out_file):
    from qfit.structure import Structure
    from qfit.xtal.scaler import MapScaler
    from qfit.xtal.volume import XMap
    results = []
    for name, pdb, mtz in SCALING:
        for transformer in ("cctbx", "qfit"):
            structure = Structure.fromfile(os.path.join(root, "tests", pdb))
            xmap = XMap.fromfile(os.path.join(root, "tests", mtz),
                                 label="2FOFCWT,PH2FOFCWT",
                                 transformer=transformer)
            xmap = xmap.canonical_unit_cell()
            radius = 0.5 + xmap.resolution.high / 3.0
            s, k = MapScaler(xmap).scale(structure, radius=radius,
                                         transformer=transformer)
            results.append({"data": name, "transformer": transformer,
                            "d_min": round(float(xmap.resolution.high), 2),
                            "S": round(float(s), 4), "k": round(float(k), 4)})
    with open(out_file, "w") as f:
        json.dump(results, f, indent=1)


def protein(root, transformer, work_dir, out_file):
    from qfit.command_line.qfit_protein import (
        QFitOptions, build_argparser, prepare_qfit_protein, _run_qfit_residue)
    from qfit.structure import Structure

    class NullQueue:
        def put_nowait(self, record):
            pass

        def put(self, record, *args, **kwargs):
            pass

    data = os.path.join(root, "tests", "basic_qfit_protein_test")
    args = build_argparser().parse_args([
        os.path.join(data, "composite_omit_map.mtz"),
        os.path.join(data, "1G8A_refined.pdb"),
        "-l", "2FOFCWT,PH2FOFCWT", "-d", work_dir,
        "--transformer", transformer])
    options = QFitOptions()
    options.apply_command_args(args)
    job = prepare_qfit_protein(options)
    lookup = {r.id[0]: r for r in (
        job.structure.extract("record", "HETATM", "!=")
        .extract("resn", "HOH", "!=").single_conformer_residues)}
    residues = [lookup[i] for i in BENCHMARK_RESIDUES]
    backbone = job._build_backbone_coor_dict(residues)
    results = []
    for residue in residues:
        _run_qfit_residue(
            residue=residue, structure=job.structure,
            xmap=job.get_map_around_substructure(residue),
            options=job.options, logqueue=NullQueue(),
            backbone_coor_dict=backbone)
        fname = os.path.join(work_dir, residue.shortcode,
                             "multiconformer_residue.pdb")
        model = Structure.fromfile(fname)
        results.append({
            "residue": f"{residue.resn[0]}{residue.resi[0]}",
            "input_b": round(float(residue.b.mean()), 2),
            "conformers": _conformers(model, residue.chain[0],
                                      int(residue.resi[0]))})
    with open(out_file, "w") as f:
        json.dump({"transformer": transformer, "residues": results}, f,
                  indent=1)


def ligand(root, name, transformer, work_dir, out_file):
    from qfit.structure import Structure
    pdb, mtz, selection, smiles, extra = LIGANDS[name]
    data = os.path.join(root, "tests", "qfit_ligand_test")
    result = {"data": name, "transformer": transformer}
    # qfit_ligand reads the ligand.pdb it writes from the current directory
    os.makedirs(work_dir, exist_ok=True)
    os.chdir(work_dir)
    try:
        subprocess.check_call(
            ["qfit_ligand", os.path.join(data, mtz), os.path.join(data, pdb),
             selection, "--smiles", smiles, "-l", "2FOFCWT,PH2FOFCWT",
             "--transformer", transformer] + extra,
            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        chain, resi = selection.split(",")
        model_file = os.path.join(work_dir, "multiconformer_ligand_only.pdb")
        if not os.path.exists(model_file):
            raise RuntimeError("qfit_ligand wrote no model")
        model = Structure.fromfile(model_file)
        input_ligand = (Structure.fromfile(os.path.join(data, pdb))
                        .extract("chain", chain, "==")
                        .extract("resi", int(resi), "=="))
        result["input_b"] = round(float(input_ligand.b.mean()), 2)
        found = model.extract("chain", chain, "==").extract(
            "resi", int(resi), "==")
        if found.natoms == 0:
            # seen after "No matching found" in the qfit_ligand log
            raise RuntimeError("the model qfit_ligand wrote is not the ligand")
        result["conformers"] = _conformers(model, chain, int(resi))
    except subprocess.CalledProcessError as e:
        result["error"] = f"qfit_ligand exited with {e.returncode}"
    except RuntimeError as e:
        result["error"] = str(e)
    with open(out_file, "w") as f:
        json.dump(result, f, indent=1)


def _load(directory, pattern):
    out = {}
    for fname in sorted(glob.glob(os.path.join(directory, pattern))):
        build = os.path.basename(fname).split("-")[0]
        with open(fname) as f:
            out.setdefault(build, []).append(json.load(f))
    return out


def _fmt(values):
    return " ".join(f"{v:g}" for v in values)


def report(directory, out_dir):
    builds = ("before", "after")
    # synthetic: output models
    data = _load(directory, "*-synthetic-*.json")
    rows = []
    index = {(b, r["case"], r["transformer"]): r
             for b in data for r in data[b]}
    for case in SYNTHETIC:
        for transformer in ("cctbx", "qfit"):
            row = {"case": case, "transformer": transformer,
                   "d_min": SYNTHETIC[case][0], "true_b": SYNTHETIC[case][1],
                   "true_occupancies": "0.5 0.5",
                   "test_is_skipped": case in SKIPPED_TESTS}
            for build in builds:
                r = index.get((build, case, transformer))
                if r is None:
                    continue
                row[f"{build}_n_conformers"] = len(r["found"])
                row[f"{build}_occupancies"] = _fmt(
                    c["q"] for c in r["found"])
                row[f"{build}_b"] = _fmt(c["b"] for c in r["found"])
                row[f"{build}_map_cc"] = r["map_cc"]
                # the two true rotamers and no other, chi within 15 degrees
                row[f"{build}_rotamers_match"] = r["same_rotamers"]
            rows.append(row)
    _write_csv(os.path.join(out_dir, "synthetic_output_models.csv"), rows)
    # synthetic: true conformers
    data = _load(directory, "*-truth-*.json")
    index = {(b, r["case"], r["transformer"]): r
             for b in data for r in data[b]}
    rows = []
    for case in SYNTHETIC:
        for transformer in ("cctbx", "qfit"):
            row = {"case": case, "transformer": transformer,
                   "d_min": SYNTHETIC[case][0], "true_b": SYNTHETIC[case][1]}
            for build in builds:
                r = index.get((build, case, transformer))
                if r is None:
                    continue
                # B-factors have no effect on the density of the qfit
                # transformer, so there is no best one
                row[f"{build}_best_b"] = (
                    r["best_b"] if transformer == "cctbx" else "")
                row[f"{build}_occupancies_at_true_b"] = _fmt(
                    r["occupancies_at_true_b"])
                row[f"{build}_residual_at_true_b"] = r["residual_at_true_b"]
                row[f"{build}_target_slope"] = r["target_slope"]
                row[f"{build}_target_intercept"] = r["target_intercept"]
            if len(row) > 4:
                rows.append(row)
    _write_csv(os.path.join(out_dir, "synthetic_true_conformers.csv"), rows)
    # scaling
    data = _load(directory, "*-scaling.json")
    rows = []
    for i, r in enumerate(data["before"][0]):
        after = data["after"][0][i]
        rows.append({"data": r["data"], "transformer": r["transformer"],
                     "d_min": r["d_min"], "S_before": r["S"],
                     "S_after": after["S"], "k_before": r["k"],
                     "k_after": after["k"]})
    _write_csv(os.path.join(out_dir, "real_data_scaling.csv"), rows)
    # 1G8A residues and ligands
    rows = []
    data = _load(directory, "*-protein-*.json")
    index = {(b, r["transformer"]): r for b in data for r in data[b]}
    for transformer in ("cctbx", "qfit"):
        if not all((b, transformer) in index for b in builds):
            continue
        before = index[("before", transformer)]["residues"]
        after = index[("after", transformer)]["residues"]
        for rb, ra in zip(before, after):
            rows.append(_model_row("1G8A " + rb["residue"], transformer,
                                   rb["input_b"], rb["conformers"],
                                   ra["conformers"]))
    data = _load(directory, "*-ligand-*.json")
    index = {(b, r["data"], r["transformer"]): r
             for b in data for r in data[b]}
    for name in LIGANDS:
        for transformer in ("cctbx", "qfit"):
            rb = index.get(("before", name, transformer))
            ra = index.get(("after", name, transformer))
            if rb is None or ra is None:
                continue
            rows.append(_model_row(name + " ligand", transformer,
                                   rb.get("input_b", ra.get("input_b", "")),
                                   rb.get("conformers"),
                                   ra.get("conformers"),
                                   rb.get("error"), ra.get("error")))
    _write_csv(os.path.join(out_dir, "real_data_output_models.csv"), rows)


def _model_row(name, transformer, input_b, before, after,
               error_before=None, error_after=None):
    row = {"model": name, "transformer": transformer, "input_b": input_b}
    for build, confs, error in (("before", before, error_before),
                                ("after", after, error_after)):
        if confs is None:
            row[f"{build}_n_conformers"] = error
            row[f"{build}_occupancies"] = row[f"{build}_b"] = ""
            continue
        row[f"{build}_n_conformers"] = len(confs)
        row[f"{build}_occupancies"] = _fmt(c["q"] for c in confs)
        row[f"{build}_b"] = _fmt(c["b"] for c in confs)
    return row


def _write_csv(fname, rows):
    fields = []
    for row in rows:
        for key in row:
            if key not in fields:
                fields.append(key)
    with open(fname, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
