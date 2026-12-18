"""Evidence for the conformer selection change of issue 22 (noise level in
the BIC) and the faster CCTBX conformer densities.

Like fit_report.py, every measuring subcommand measures the build it is run
with (PYTHONPATH and PATH pointing at that build) and writes JSON whose name
starts with the build ("before-" is the branch of pull request 34 at
45b79b4, "after-" is this branch); "report" combines them.

    selection_report.py synthetic <case> <transformer> <work dir> <out.json> [d_min]
        fit_report.py synthetic (qfit_protein on a case with known truth),
        optionally at another resolution than that of the case's test.
    selection_report.py noise <case> <transformer> <level> <work dir> <out.json>
        The residue job of a synthetic case with --bic-noise-level <level>
        (after build only): the conformers it returns.
    selection_report.py protein <repository root> <transformer> <work dir> <out.json>
        The residue stage of the 1G8A benchmark, one residue after another:
        conformers and seconds per residue.
    selection_report.py ligand <repository root> <name> <transformer> <work dir> <out.json>
        qfit_ligand on a ligand test set: conformers and seconds.
    selection_report.py density <repository root> <out.json>
        Seconds per conformer density of the CCTBX transformer for three
        residues of 1G8A, and how far the densities on the part of the box
        are from those on the whole box (after build only).
    selection_report.py report <directory with the JSON files> <output directory>
"""

import json
import os
import sys
import tempfile
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fit_report  # pylint: disable=wrong-import-position


def synthetic(case, transformer, work_dir, out_file, d_min=None):
    if d_min is not None:
        fit_report.SYNTHETIC[case] = (float(d_min),
                                      fit_report.SYNTHETIC[case][1])
    fit_report.synthetic(case, transformer, work_dir, out_file)


def noise(case, transformer, level, work_dir, out_file):
    from qfit.command_line.qfit_protein import (
        build_argparser, prepare_qfit_protein)
    from qfit.qfit import QFitOptions, QFitRotamericResidue
    multi, single, resi = fit_report._synthetic_inputs(case, work_dir)
    d_min = fit_report.SYNTHETIC[case][0]
    os.chdir(tempfile.mkdtemp(prefix=f"{case}-{transformer}-"))
    mtz = fit_report._runner()._create_fmodel(multi, high_resolution=d_min)
    args = build_argparser().parse_args(
        [mtz, single, "--resolution", str(d_min), "--label", "FWT,PHIFWT",
         "--transformer", transformer, "-d", tempfile.mkdtemp(),
         "--bic-noise-level", level] + fit_report.SAMPLING_ARGS)
    options = QFitOptions()
    options.apply_command_args(args)
    job = prepare_qfit_protein(options)
    residue = (job.structure.extract("resi", resi, "==")["A"]
               .conformers[0][(resi, "")])
    qfit = QFitRotamericResidue(
        residue, job.structure.copy(),
        job.get_map_around_substructure(residue), options)
    qfit.run()
    found = []
    for q, coor, b in zip(qfit._occupancies, qfit._coor_set, qfit._bs):
        qfit.residue.coor = coor
        found.append({
            "q": round(float(q), 3), "b": round(float(np.mean(b)), 2),
            "chi": [round(float(qfit.residue.get_chi(i)), 1)
                    for i in range(1, qfit.residue.nchi + 1)]})
    with open(out_file, "w") as f:
        json.dump({"case": case, "transformer": transformer,
                   "d_min": d_min, "noise_level": float(level),
                   "found": found}, f, indent=1)


def _protein_job(root, transformer, work_dir):
    from qfit.command_line.qfit_protein import (
        QFitOptions, build_argparser, prepare_qfit_protein)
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
    return job, lookup


def protein(root, transformer, work_dir, out_file):
    from qfit.command_line.qfit_protein import _run_qfit_residue
    from qfit.structure import Structure

    class NullQueue:
        def put_nowait(self, record):
            pass

        def put(self, record, *args, **kwargs):
            pass

    job, lookup = _protein_job(root, transformer, work_dir)
    residues = [lookup[i] for i in fit_report.BENCHMARK_RESIDUES]
    backbone = job._build_backbone_coor_dict(residues)
    results = []
    for residue in residues:
        start = time.perf_counter()
        _run_qfit_residue(
            residue=residue, structure=job.structure,
            xmap=job.get_map_around_substructure(residue),
            options=job.options, logqueue=NullQueue(),
            backbone_coor_dict=backbone)
        seconds = time.perf_counter() - start
        fname = os.path.join(work_dir, residue.shortcode,
                             "multiconformer_residue.pdb")
        model = Structure.fromfile(fname)
        results.append({
            "residue": f"{residue.resn[0]}{residue.resi[0]}",
            "input_b": round(float(residue.b.mean()), 2),
            "seconds": round(seconds, 1),
            "conformers": fit_report._conformers(
                model, residue.chain[0], int(residue.resi[0]))})
        with open(out_file, "w") as f:
            json.dump({"transformer": transformer, "residues": results}, f,
                      indent=1)


def ligand(root, name, transformer, work_dir, out_file):
    start = time.perf_counter()
    fit_report.ligand(root, name, transformer, work_dir, out_file)
    with open(out_file) as f:
        result = json.load(f)
    result["seconds"] = round(time.perf_counter() - start, 1)
    with open(out_file, "w") as f:
        json.dump(result, f, indent=1)


def density(root, out_file, n_conformers=50):
    from qfit.qfit import QFitRotamericResidue
    job, lookup = _protein_job(root, "cctbx", tempfile.mkdtemp())
    results = []
    for resi in (64, 67, 109):
        residue = lookup[resi]
        qfit = QFitRotamericResidue(
            residue, job.structure,
            job.get_map_around_substructure(residue), job.options)
        t = qfit._transformer
        rng = np.random.default_rng(0)
        coor_set = [residue.coor + rng.normal(0, 0.3, residue.coor.shape)
                    for _ in range(n_conformers)]
        b_set = [residue.b * f for f in rng.uniform(0.5, 1.5, n_conformers)]
        mask = t.get_conformers_mask(coor_set, qfit._rmask)
        start = time.perf_counter()
        whole = np.array([d[mask] for d in
                          t.get_conformers_densities(coor_set, b_set)])
        seconds_whole = (time.perf_counter() - start) / n_conformers
        row = {"residue": f"{residue.resn[0]}{resi}",
               "map_grid": list(t.xmap.n_real()),
               "whole_box_fft_grid": list(t._get_fft_n_real()),
               "whole_box_ms": round(seconds_whole * 1e3, 2),
               "max_density": round(float(whole.max()), 2)}
        if hasattr(t, "get_conformers_local_densities"):
            start = time.perf_counter()
            part = np.array([d[mask] for d in t.get_conformers_local_densities(
                coor_set, b_set, qfit._rmask)])
            seconds_part = (time.perf_counter() - start) / n_conformers
            row.update({
                "part_fft_grid": list(
                    t._get_local_fft_box(coor_set, qfit._rmask)[2]),
                "part_ms": round(seconds_part * 1e3, 2),
                "rms_difference": round(float(
                    np.sqrt(np.mean((whole - part) ** 2))), 4),
                "max_difference": round(float(
                    np.abs(whole - part).max()), 4)})
        results.append(row)
    with open(out_file, "w") as f:
        json.dump(results, f, indent=1)


def report(directory, out_dir):
    builds = ("before", "after")
    data = fit_report._load(directory, "*-synthetic-*.json")
    index = {(b, r["case"], r["transformer"]): r
             for b in data for r in data[b]}
    rows = []
    for case in fit_report.SYNTHETIC:
        for transformer in ("cctbx", "qfit"):
            row = {"case": case, "transformer": transformer,
                   "d_min": fit_report.SYNTHETIC[case][0],
                   "true_b": fit_report.SYNTHETIC[case][1],
                   "true_occupancies": "0.5 0.5"}
            for build in builds:
                r = index.get((build, case, transformer))
                if r is None:
                    continue
                row[f"{build}_n_conformers"] = len(r["found"])
                row[f"{build}_occupancies"] = fit_report._fmt(
                    c["q"] for c in r["found"])
                row[f"{build}_b"] = fit_report._fmt(
                    c["b"] for c in r["found"])
                row[f"{build}_chi"] = " | ".join(
                    fit_report._fmt(c.get("chi", [])) for c in r["found"])
                row[f"{build}_map_cc"] = r["map_cc"]
                row[f"{build}_rotamers_match"] = r["same_rotamers"]
            rows.append(row)
    fit_report._write_csv(
        os.path.join(out_dir, "selection_synthetic.csv"), rows)

    rows = []
    data = fit_report._load(directory, "*-protein-*.json")
    index = {(b, r["transformer"]): r for b in data for r in data[b]}
    for transformer in ("cctbx", "qfit"):
        if not all((b, transformer) in index for b in builds):
            continue
        before = index[("before", transformer)]["residues"]
        after = index[("after", transformer)]["residues"]
        total = {"model": "1G8A total", "transformer": transformer,
                 "before_n_conformers": 0, "after_n_conformers": 0,
                 "before_seconds": 0, "after_seconds": 0}
        for rb, ra in zip(before, after):
            row = fit_report._model_row(
                "1G8A " + rb["residue"], transformer, rb["input_b"],
                rb["conformers"], ra["conformers"])
            row["before_seconds"] = rb["seconds"]
            row["after_seconds"] = ra["seconds"]
            rows.append(row)
            for build, r in (("before", rb), ("after", ra)):
                total[f"{build}_n_conformers"] += len(r["conformers"])
                total[f"{build}_seconds"] = round(
                    total[f"{build}_seconds"] + r["seconds"], 1)
        rows.append(total)
    data = fit_report._load(directory, "*-ligand-*.json")
    index = {(b, r["data"], r["transformer"]): r
             for b in data for r in data[b]}
    for name in fit_report.LIGANDS:
        for transformer in ("cctbx", "qfit"):
            rb = index.get(("before", name, transformer))
            ra = index.get(("after", name, transformer))
            if rb is None or ra is None:
                continue
            row = fit_report._model_row(
                name + " ligand", transformer,
                rb.get("input_b", ra.get("input_b", "")),
                rb.get("conformers"), ra.get("conformers"),
                rb.get("error"), ra.get("error"))
            row["before_seconds"] = rb.get("seconds", "")
            row["after_seconds"] = ra.get("seconds", "")
            rows.append(row)
    fit_report._write_csv(
        os.path.join(out_dir, "selection_real_data.csv"), rows)

    # HIS over resolution: files <build>-scan-<case>-<d_min>-<transformer>
    data = fit_report._load(directory, "*-scan-*.json")
    index = {(b, r["case"], r["d_min"], r["transformer"]): r
             for b in data for r in data[b]}
    rows = []
    for case, d_min, transformer in sorted({k[1:] for k in index}):
        row = {"case": case, "d_min": d_min, "transformer": transformer}
        for build in builds:
            r = index.get((build, case, d_min, transformer))
            if r is None:
                continue
            row[f"{build}_n_conformers"] = len(r["found"])
            row[f"{build}_occupancies"] = fit_report._fmt(
                c["q"] for c in r["found"])
            row[f"{build}_chi"] = " | ".join(
                fit_report._fmt(c.get("chi", [])) for c in r["found"])
            row[f"{build}_map_cc"] = r["map_cc"]
            row[f"{build}_rotamers_match"] = r["same_rotamers"]
        rows.append(row)
    if rows:
        fit_report._write_csv(
            os.path.join(out_dir, "selection_his_resolution.csv"), rows)

    # noise level: files after-noise-<case>-<transformer>-<level>
    data = fit_report._load(directory, "after-noise-*.json")
    rows = []
    for r in sorted(data.get("after", []), key=lambda r: (
            list(fit_report.SYNTHETIC).index(r["case"]), r["transformer"],
            r["noise_level"])):
        rows.append({
            "case": r["case"], "transformer": r["transformer"],
            "d_min": r["d_min"], "noise_level": r["noise_level"],
            "n_conformers": len(r["found"]),
            "occupancies": fit_report._fmt(c["q"] for c in r["found"]),
            "b": fit_report._fmt(c["b"] for c in r["found"]),
            "chi": " | ".join(fit_report._fmt(c["chi"]) for c in r["found"])})
    if rows:
        fit_report._write_csv(
            os.path.join(out_dir, "selection_noise_level.csv"), rows)

    rows = []
    for fname in ("before-density.json", "after-density.json"):
        path = os.path.join(directory, fname)
        if not os.path.exists(path):
            continue
        with open(path) as f:
            for r in json.load(f):
                r = dict(r, build=fname.split("-")[0])
                for key in ("map_grid", "whole_box_fft_grid", "part_fft_grid"):
                    if key in r:
                        r[key] = "x".join(str(v) for v in r[key])
                rows.append(r)
    if rows:
        fit_report._write_csv(
            os.path.join(out_dir, "density_timing.csv"), rows)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
