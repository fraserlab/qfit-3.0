"""Issue 42: bulk-solvent floor 0 against 0.3 in _convert.

Every subcommand measures the build it is run with (PYTHONPATH and PATH
pointing at that build) and passes the floor explicitly as
--bulk-solvent-level, so the default of the build does not matter.  The jobs
are those of issues 22 and 11 (fit_report.py, selection_report.py,
synthetic_report.py, solvent_floor.py); this file only adds the floor to
them.

    floor_report.py inputs <work dir>
        Make the models of the 17 synthetic cases once (the jobs share them).
    floor_report.py noise <case> <transformer> <noise level> <floor> <work dir> <out.json>
        The residue job of one synthetic case at one --bic-noise-level (the
        check that chose 0.15 e/A^3 in issue 22).
    floor_report.py synth <case> <transformer> <input B factor> <floor> <solvent: 0 or 1> <work dir> <out.json>
        qfit_protein on one synthetic case; with solvent 1 the calculated
        structure factors contain a flat bulk solvent (issue 11).
    floor_report.py residue <data set> <chain> <resi> <floor> <work dir> <out.json>
        The residue stage of qfit_protein for one residue of real data
        (solvent_floor.py residue of issue 11, which no longer runs as it is:
        it hooks a method that the fix of issue 41 removed).
    floor_report.py levels <directory with the "residue" JSON files> <out.json>
        No sampling: for every residue run that returned two or more
        conformers, keep their coordinates and B-factors, and for each level
        of SCAN_LEVELS raise the conformer densities to it, solve the QP for
        the occupancies and record the squared residual.  The level with the
        lowest total over the residues of a data set is what a level
        "estimated from the map" would be.
    floor_report.py models <input.pdb> <floor 0.3 model.pdb> <floor 0 model.pdb> <output prefix>
        Two output models of the same input compared residue by residue:
        conformers, occupancies, B over the input B, and the largest distance
        of a conformer to the nearest conformer of the other model.
    floor_report.py background <data set> <every n-th residue> <out.json>
        No sampling either, and nothing but the input model: for the input
        conformer of every n-th residue, what the map (neighbours subtracted,
        as the residue job sees it) holds above the density of the residue
        itself in the shell between one and two mask radii from its atoms.
        That is where another conformer of the residue would be, and so
        where the floor adds density.  Tested as a level that could be
        estimated from a map before anything is sampled.
    floor_report.py report <directory with the JSON files> <output directory>
"""

import csv
import glob
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "issue-22"))
sys.path.insert(0, os.path.join(HERE, "..", "issue-11"))
import fit_report  # pylint: disable=wrong-import-position


def inputs(work_dir):
    os.makedirs(work_dir, exist_ok=True)
    for case in fit_report.SYNTHETIC:
        fit_report._synthetic_inputs(case, work_dir)


def _annotate(out_file, **values):
    with open(out_file) as f:
        result = json.load(f)
    result.update(values)
    with open(out_file, "w") as f:
        json.dump(result, f, indent=1)


def noise(case, transformer, level, floor, work_dir, out_file):
    import selection_report
    fit_report.SAMPLING_ARGS = fit_report.SAMPLING_ARGS + [
        "--bulk-solvent-level", floor]
    selection_report.noise(case, transformer, level, work_dir, out_file)
    _annotate(out_file, floor=float(floor))


def synth(case, transformer, factor, floor, solvent, work_dir, out_file):
    import solvent_floor
    import synthetic_report
    if int(solvent):
        solvent_floor._add_solvent()
    synthetic_report.run(case, transformer, factor, work_dir, out_file,
                         "--bulk-solvent-level", floor)
    _annotate(out_file, floor=float(floor), solvent=int(solvent))


def residue(data, chain, resi, floor, work_dir, out_file):
    import solvent_floor
    from qfit import qfit as qfit_module
    cls = qfit_module.QFitRotamericResidue
    if not hasattr(cls, "reset_residue"):
        cls.reset_residue = lambda self, *args, **kwargs: None
    errors = []
    run = cls.run

    def traced_run(self):
        try:
            return run(self)
        except Exception as e:
            errors.append(f"{e.__class__.__name__}: {e}")
            raise

    cls.run = traced_run
    solvent_floor.residue(data, chain, resi, floor, work_dir, out_file)
    _annotate(out_file, failed=bool(errors), error=errors[0] if errors else "")
def models(input_pdb, pdb_a, pdb_b, prefix):
    import benchmark_report
    from qfit.structure import Structure
    start = benchmark_report._residues(Structure.fromfile(input_pdb))
    model_a = benchmark_report._residues(Structure.fromfile(pdb_a))
    model_b = benchmark_report._residues(Structure.fromfile(pdb_b))
    rows = []
    for key in sorted(model_a):
        a, b = model_a[key], model_b.get(key)
        if b is None or key not in start:
            continue
        qa = np.array([float(c.q.max()) for c in a])
        qb = np.array([float(c.q.max()) for c in b])
        ba = np.array([benchmark_report._b_ratio(c, start[key][0])
                       for c in a])
        bb = np.array([benchmark_report._b_ratio(c, start[key][0])
                       for c in b])
        shift = max(benchmark_report._shift(a, b),
                    benchmark_report._shift(b, a))
        same = (len(a) == len(b) and np.allclose(qa, qb, atol=0.005)
                and np.allclose(ba, bb, atol=0.005) and shift < 0.005)
        rows.append({
            "chain": key[0], "resi": key[1], "resn": a[0].resn[0],
            "n_conformers_floor_0.3": len(a), "n_conformers_floor_0": len(b),
            "occupancies_floor_0.3": _fmt(qa, 2),
            "occupancies_floor_0": _fmt(qb, 2),
            "b_over_input_floor_0.3": _fmt(ba, 2),
            "b_over_input_floor_0": _fmt(bb, 2),
            "b_over_input_weighted_floor_0.3": round(
                float((qa * ba).sum() / qa.sum()), 4),
            "b_over_input_weighted_floor_0": round(
                float((qb * bb).sum() / qb.sum()), 4),
            "largest_shift": round(shift, 2), "identical": int(same)})
    _write(prefix + "_residues.csv", rows)
    na = np.array([r["n_conformers_floor_0.3"] for r in rows])
    nb = np.array([r["n_conformers_floor_0"] for r in rows])
    ra = np.array([r["b_over_input_weighted_floor_0.3"] for r in rows])
    rb = np.array([r["b_over_input_weighted_floor_0"] for r in rows])
    shifts = np.array([r["largest_shift"] for r in rows])
    _write(prefix + "_summary.csv", [{
        "residues": len(rows),
        "identical": int(sum(r["identical"] for r in rows)),
        "conformers_floor_0.3": int(na.sum()),
        "conformers_floor_0": int(nb.sum()),
        "multiconformer_residues_floor_0.3": int((na > 1).sum()),
        "multiconformer_residues_floor_0": int((nb > 1).sum()),
        "same_conformer_count": int((na == nb).sum()),
        "more_conformers_at_0.3": int((na > nb).sum()),
        "more_conformers_at_0": int((na < nb).sum()),
        "b_over_input_floor_0.3": round(float(ra.mean()), 3),
        "b_over_input_floor_0": round(float(rb.mean()), 3),
        "b_lower_at_0.3": int((ra - rb < -0.005).sum()),
        "b_higher_at_0.3": int((ra - rb > 0.005).sum()),
        "residues_shift_above_0.5": int((shifts > 0.5).sum()),
        "residues_shift_above_1.0": int((shifts > 1.0).sum())}])


def background(data, step, out_file):
    import solvent_floor
    job = solvent_floor._job(data, level=0)
    residues = [t for t in solvent_floor._residues(job) if not t.id[1]]
    results = []
    for target in residues[::int(step)]:
        try:
            qfit = solvent_floor._residue_job(job, target)
        except Exception as e:  # e.g. incomplete residue
            print("skipped", target.shortcode, e, flush=True)
            continue
        coor = qfit.residue.coor.copy()
        b = np.array(qfit.residue.b, dtype=float)
        inner = qfit._transformer.get_conformers_mask([coor], qfit._rmask)
        outer = qfit._transformer.get_conformers_mask([coor], 2 * qfit._rmask)
        shell = outer & ~inner
        density = next(iter(
            qfit._transformer.get_conformers_densities([coor], [b])))
        difference = qfit.xmap.array - density
        results.append({
            "data": data, "chain": target.chain[0],
            "resi": int(target.resi[0]), "resn": target.resn[0],
            "rmask": float(qfit._rmask),
            "n_inner": int(inner.sum()), "n_shell": int(shell.sum()),
            "excess_inner": float(difference[inner].mean()),
            "excess_shell": float(difference[shell].mean()),
            "excess_shell_median": float(np.median(difference[shell])),
            "model_shell": float(density[shell].mean()),
            "map_shell": float(qfit.xmap.array[shell].mean())})
    with open(out_file, "w") as f:
        json.dump(results, f)
    print(data, len(results),
          round(float(np.mean([r["excess_shell"] for r in results])), 3),
          flush=True)


SCAN_LEVELS = [round(0.05 * i, 2) for i in range(0, 13)]


def levels(result_dir, out_file):
    import solvent_floor
    records = []
    for path in sorted(glob.glob(os.path.join(result_dir, "*.json"))):
        with open(path) as f:
            r = json.load(f)
        if len(r["conformers"]) >= 2 and not r["failed"]:
            records.append(r)
    results = []
    for data in sorted({r["data"] for r in records}):
        job = solvent_floor._job(data)
        lookup = {(t.chain[0], int(t.resi[0])): t
                  for t in solvent_floor._residues(job) if not t.id[1]}
        for r in [r for r in records if r["data"] == data]:
            qfit = solvent_floor._residue_job(
                job, lookup[(r["chain"], r["resi"])])
            names = qfit.residue.name.tolist()
            if any(sorted(c["names"]) != sorted(names)
                   for c in r["conformers"]):
                continue
            coor_set, bs = [], []
            for c in r["conformers"]:
                index = [c["names"].index(n) for n in names]
                coor_set.append(np.array(c["coor"])[index])
                bs.append(np.array(c["b"])[index])
            entry = {"data": data, "chain": r["chain"], "resi": r["resi"],
                     "resn": r["resn"], "run_floor": r["level"],
                     "n_conformers": len(coor_set), "scan": []}
            for level in SCAN_LEVELS:
                qfit.options.bulk_solvent_level = level
                qfit._coor_set = list(coor_set)
                qfit._bs = list(bs)
                qfit._convert()
                qfit._solve_qp()
                q = np.asarray(qfit._occupancies, dtype=float)
                difference = qfit._target - q @ qfit._models
                entry["scan"].append({
                    "level": level, "n": int(len(difference)),
                    "ss": float(difference @ difference),
                    "q_sum": round(float(q.sum()), 3)})
            results.append(entry)
            print(data, r["resn"], r["resi"], r["level"],
                  min(entry["scan"], key=lambda x: x["ss"])["level"],
                  flush=True)
    with open(out_file, "w") as f:
        json.dump(results, f)


def _level_tables(directory, out_dir):
    path = os.path.join(directory, "levels.json")
    if not os.path.exists(path):
        return
    with open(path) as f:
        entries = json.load(f)
    exposure = {}
    with open(os.path.join(HERE, "..", "issue-11",
                           "solvent_floor_exposure.csv")) as f:
        for r in csv.DictReader(f):
            if not r["icode"]:
                exposure[(r["data"], r["chain"], int(r["resi"]))] = r
    for e in entries:
        e["exposure"] = exposure[(e["data"], e["chain"], e["resi"])]["exposure"]
    groups = [("all", entries)]
    groups += [(d, [e for e in entries if e["data"] == d])
               for d in DATA_ORDER]
    groups += [(x, [e for e in entries if e["exposure"] == x])
               for x in ("buried", "exposed")]
    groups += [(f"1G8A {x}", [e for e in entries if e["exposure"] == x
                              and e["data"] == "1G8A"])
               for x in ("buried", "exposed")]
    rows = []
    for name, group in groups:
        if not group:
            continue
        n = sum(e["scan"][0]["n"] for e in group)
        rms = {}
        for i, level in enumerate(SCAN_LEVELS):
            rms[level] = float(np.sqrt(sum(e["scan"][i]["ss"]
                                           for e in group) / n))
        best = min(rms, key=rms.get)
        each = [min(e["scan"], key=lambda x: x["ss"])["level"]
                for e in group]
        row = {"group": name, "conformer_sets": len(group),
               "residues": len({(e["data"], e["resi"]) for e in group}),
               "best_level": best,
               "rms_at_best": round(rms[best], 4),
               "rms_at_0": round(rms[0.0], 4),
               "rms_at_0.3": round(rms[0.3], 4),
               "best_level_per_set_median": float(np.median(each)),
               "best_level_per_set_quartiles": _fmt(
                   np.percentile(each, [25, 75]), 2),
               "sets_best_at_or_below_0": sum(x <= 0 for x in each),
               "sets_best_at_0.25_or_above": sum(x >= 0.25 for x in each)}
        rows.append(row)
    _write(os.path.join(out_dir, "level_scan_summary.csv"), rows)
    _level_figure(groups, os.path.join(out_dir, "level_scan.png"))
    _write(os.path.join(out_dir, "level_scan_rms.csv"), [
        dict({"group": name}, **{
            f"{level:g}": round(float(np.sqrt(
                sum(e["scan"][i]["ss"] for e in group)
                / sum(e["scan"][0]["n"] for e in group))), 4)
            for i, level in enumerate(SCAN_LEVELS)})
        for name, group in groups if group])


MAP_KIND = {"1G8A": "composite omit map (2FOFCWT)",
            "4MS6": "composite omit map (2FOFCWT)",
            "3NM0": "composite omit map (2FOFCWT)",
            "5ORL": "REFMAC 2mFo-DFc (FWT)", "4E3Y": "REFMAC 2mFo-DFc (FWT)"}


def _background_tables(directory, out_dir):
    rows = []
    for data in DATA_ORDER:
        path = os.path.join(directory, "bg", f"{data}.json")
        if not os.path.exists(path):
            continue
        with open(path) as f:
            r = json.load(f)
        shell = np.array([x["excess_shell"] for x in r])
        rows.append({
            "data": data, "map": MAP_KIND[data], "residues": len(r),
            "shell_excess_mean": round(float(shell.mean()), 3),
            "shell_excess_median": round(float(np.median(shell)), 3),
            "shell_excess_quartiles": _fmt(np.percentile(shell, [25, 75])),
            "residues_shell_excess_above_0.1": int((shell > 0.1).sum()),
            "inner_excess_mean": round(float(np.mean(
                [x["excess_inner"] for x in r])), 3),
            "model_in_shell_mean": round(float(np.mean(
                [x["model_shell"] for x in r])), 3),
            "map_in_shell_mean": round(float(np.mean(
                [x["map_shell"] for x in r])), 3)})
    if rows:
        _write(os.path.join(out_dir, "map_background.csv"), rows)


def _level_figure(groups, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    groups = dict(groups)
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    styles = {"1G8A buried": ("#1f77b4", "-"), "1G8A exposed": ("#1f77b4", "--"),
              "4E3Y": ("#d62728", "-"), "3NM0": ("#2ca02c", "-"),
              "5ORL": ("#9467bd", "-")}
    for name, (color, line) in styles.items():
        group = groups.get(name)
        if not group:
            continue
        n = sum(e["scan"][0]["n"] for e in group)
        rms = np.array([np.sqrt(sum(e["scan"][i]["ss"] for e in group) / n)
                        for i in range(len(SCAN_LEVELS))])
        ax.plot(SCAN_LEVELS, 100 * (rms / rms[0] - 1), line, color=color,
                marker="o", ms=3,
                label=f"{name} (n = {len(group)})")
    ax.axhline(0, color="0.6", lw=0.8)
    ax.axvline(0.3, color="0.6", lw=0.8, ls=":")
    ax.set_xlabel("level the conformer densities are raised to (e/A^3)")
    ax.set_ylabel("rms residual relative to level 0 (%)")
    ax.set_ylim(-15, 20)
    ax.set_title("Residual of the selected conformer sets (n) against the floor level")
    ax.legend(fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


# --------------------------------------------------------------------------
# report
# --------------------------------------------------------------------------

LEVELS = (0.3, 0.0)
# the last chi of these residues turns a group that is the same after 180
# degrees (two equal oxygens, a ring)
SYMMETRIC_LAST_CHI = {"ASP": 2, "GLU": 3, "PHE": 2, "TYR": 2}
CHI_TOLERANCE = 15.0


def _chi_difference(a, b, symmetric):
    d = abs((a - b + 180.0) % 360.0 - 180.0)
    return min(d, 180.0 - d) if symmetric else d


def _same_conformer(resn, chi_a, chi_b):
    if len(chi_a) != len(chi_b):
        # a model without the side chain atoms has no chi angles
        return False
    return all(
        _chi_difference(a, b, SYMMETRIC_LAST_CHI.get(resn) == i + 1)
        <= CHI_TOLERANCE for i, (a, b) in enumerate(zip(chi_a, chi_b)))


def _fmt(values, digits=3):
    return " ".join(f"{round(float(v), digits):g}" for v in values)


def _load(directory, pattern):
    out = []
    for path in sorted(glob.glob(os.path.join(directory, pattern))):
        with open(path) as f:
            r = json.load(f)
        r["_file"] = os.path.basename(path)
        out.append(r)
    return out


def _noise_tables(directory, out_dir):
    cases = list(fit_report.SYNTHETIC)
    rows = []
    for r in _load(directory, "noise-*.json"):
        rows.append({
            "transformer": r["transformer"], "floor": r["floor"],
            "noise_level": r["noise_level"], "case": r["case"],
            "n_conformers": len(r["found"]),
            "occupancies": _fmt(c["q"] for c in r["found"]),
            "b": _fmt(c["b"] for c in r["found"]),
            "chi": " | ".join(_fmt(c["chi"]) for c in r["found"])})
    if not rows:
        return
    rows.sort(key=lambda r: (r["transformer"], -r["floor"],
                             cases.index(r["case"]), r["noise_level"]))
    _write(os.path.join(out_dir, "noise_level_cases.csv"), rows)
    summary = {}
    for r in rows:
        s = summary.setdefault(
            (r["transformer"], r["floor"], r["noise_level"]),
            {"cases": 0, "two": 0, "other": []})
        s["cases"] += 1
        if r["n_conformers"] == 2:
            s["two"] += 1
        elif r["n_conformers"] == 0:
            # "No conformers could be generated"
            s["other"].append(f"{r['case']} (failed)")
        else:
            s["other"].append(f"{r['case']} ({r['n_conformers']})")
    _write(os.path.join(out_dir, "noise_level_summary.csv"), [
        {"transformer": t, "floor": f, "noise_level": n, "cases": s["cases"],
         "cases_with_two_conformers": s["two"],
         "other_cases": ", ".join(s["other"])}
        for (t, f, n), s in sorted(summary.items(),
                                   key=lambda i: (i[0][0], -i[0][1], i[0][2]))])


def _synthetic_tables(directory, out_dir):
    cases = list(fit_report.SYNTHETIC)
    rows = []
    summary = {}
    for r in _load(directory, "synth*-*.json"):
        build = "window fix" if r["_file"].startswith("synthfix") else "main"
        resn = "SER" if r["case"] == "SERBOX" else r["case"]
        true_b = r["true_b"]
        found = r["found"]
        truth = r["truth"]
        matched = [any(_same_conformer(resn, t["chi"], c.get("chi", []))
                       for c in found) for t in truth]
        extra = sum(not any(_same_conformer(resn, t["chi"], c.get("chi", []))
                            for t in truth) for c in found)
        error = sum(abs(c["b"] - true_b) for c in found) / len(found)
        signed = sum(c["b"] - true_b for c in found) / len(found)
        q_sum = sum(c["q"] for c in found)
        q_error = max(abs(c["q"] - 0.5) for c in found)
        rows.append({
            "build": build, "transformer": r["transformer"],
            "solvent_in_map": r["solvent"],
            "input_b_factor": r["input_b_factor"], "floor": r["floor"],
            "case": r["case"], "d_min": r["d_min"], "true_b": true_b,
            "n_conformers": len(found),
            "occupancies": _fmt(c["q"] for c in found),
            "occupancy_sum": round(q_sum, 3),
            "b": _fmt(c["b"] for c in found),
            "mean_abs_b_error": round(error, 2),
            "chi": " | ".join(_fmt(c.get("chi", [])) for c in found),
            "true_chi": " | ".join(_fmt(c["chi"]) for c in truth),
            "true_conformers_found": sum(matched),
            "conformers_off_truth": extra,
            "rotamers_match_test_helper": r["same_rotamers"],
            "map_cc": r["map_cc"]})
        s = summary.setdefault(
            (build, r["transformer"], r["solvent"], r["input_b_factor"],
             r["floor"]),
            {"cases": 0, "two": 0, "helper": 0, "both": 0, "extra": 0,
             "error": 0.0, "signed": 0.0, "qsum": 0.0, "qerr": 0.0,
             "below": 0, "at": 0, "above": 0, "cc": [], "not": []})
        s["cases"] += 1
        s["two"] += len(found) == 2
        s["helper"] += bool(r["same_rotamers"])
        s["both"] += all(matched)
        s["extra"] += extra
        s["error"] += error
        s["signed"] += signed
        s["qsum"] += q_sum
        s["qerr"] += q_error
        for c in found:
            ratio = c["b"] / true_b
            s["below" if ratio < 0.95 else "above" if ratio > 1.05
              else "at"] += 1
        s["cc"].append(r["map_cc"])
        if len(found) != 2 or not all(matched) or extra:
            s["not"].append(r["case"])
    if not rows:
        return
    rows.sort(key=lambda r: (r["build"], r["transformer"],
                             r["solvent_in_map"], r["input_b_factor"],
                             cases.index(r["case"]), -r["floor"]))
    _write(os.path.join(out_dir, "synthetic_cases.csv"), rows)
    _write(os.path.join(out_dir, "synthetic_summary.csv"), [
        {"build": b, "transformer": t, "solvent_in_map": sol,
         "input_b_factor": f, "floor": fl, "cases": s["cases"],
         "cases_with_two_conformers": s["two"],
         "cases_with_both_true_conformers": s["both"],
         "conformers_off_truth": s["extra"],
         "cases_rotamers_match_test_helper": s["helper"],
         "mean_occupancy_sum": round(s["qsum"] / s["cases"], 3),
         "mean_largest_occupancy_error": round(s["qerr"] / s["cases"], 3),
         "mean_abs_b_error": round(s["error"] / s["cases"], 2),
         "mean_b_error": round(s["signed"] / s["cases"], 2),
         "conformers_b_below": s["below"], "conformers_b_at": s["at"],
         "conformers_b_above": s["above"],
         "median_map_cc": round(sorted(s["cc"])[len(s["cc"]) // 2], 4),
         "cases_not_two_true_conformers": " ".join(s["not"])}
        for (b, t, sol, f, fl), s in sorted(
            summary.items(),
            key=lambda i: (i[0][0], i[0][1], i[0][2], i[0][3], -i[0][4]))])


def _b_ratio(conformer, names, input_b):
    reference = dict(zip(names, input_b))
    ratios = [b / reference[n] for n, b in zip(conformer["names"],
                                               conformer["b"])
              if reference.get(n)]
    return float(np.median(ratios))


def _residue_tables(directory, out_dir):
    from scipy.stats import wilcoxon
    exposure = {}
    with open(os.path.join(HERE, "..", "issue-11",
                           "solvent_floor_exposure.csv")) as f:
        for r in csv.DictReader(f):
            if not r["icode"]:
                exposure[(r["data"], r["chain"], int(r["resi"]))] = r
    runs = {}
    for r in _load(os.path.join(directory, "res"), "*.json"):
        runs[(r["data"], r["chain"], r["resi"], r["level"])] = r
    keys = sorted({k[:3] for k in runs},
                  key=lambda k: (list(DATA_ORDER).index(k[0]),
                                 float(exposure[k]["solvent_fraction"]),
                                 k[2]))
    rows = []
    for key in keys:
        if any(key + (level,) not in runs for level in LEVELS):
            continue
        e = exposure[key]
        row = {"data": key[0], "chain": key[1], "resi": key[2],
               "resn": runs[key + (0.3,)]["resn"],
               "solvent_fraction": e["solvent_fraction"],
               "exposure": e["exposure"]}
        for level in LEVELS:
            r = runs[key + (level,)]
            tag = f"floor_{level:g}"
            confs = r["conformers"]
            q = np.array([c["q"] for c in confs])
            ratios = np.array([_b_ratio(c, r["names"], r["input_b"])
                               for c in confs])
            miqp = r["last_miqp"] or {}
            row.update({
                f"failed_{tag}": int(r["failed"]),
                f"n_conformers_{tag}": len(confs),
                f"occupancies_{tag}": _fmt(q, 2),
                f"occupancy_sum_{tag}": round(float(q.sum()), 3),
                f"b_ratio_{tag}": _fmt(ratios, 2),
                f"b_ratio_weighted_{tag}": round(
                    float((q * ratios).sum() / q.sum()), 4),
                f"rms_scored_with_floor_{tag}": round(
                    miqp.get("rms_floor_0.3", float("nan")), 4),
                f"rms_scored_without_floor_{tag}": round(
                    miqp.get("rms_floor_0", float("nan")), 4),
                f"seconds_{tag}": r["seconds"]})
        rows.append(row)
    if not rows:
        return
    _write(os.path.join(out_dir, "real_residues.csv"), rows)

    rng = np.random.default_rng(42)
    groups = [("all", rows),
              ("buried", [r for r in rows if r["exposure"] == "buried"]),
              ("exposed", [r for r in rows if r["exposure"] == "exposed"])]
    groups += [(d, [r for r in rows if r["data"] == d]) for d in DATA_ORDER]
    summary = []
    for name, group in groups:
        group = [r for r in group
                 if not r["failed_floor_0.3"] and not r["failed_floor_0"]]
        if not group:
            continue
        a = np.array([r["b_ratio_weighted_floor_0.3"] for r in group])
        b = np.array([r["b_ratio_weighted_floor_0"] for r in group])
        d = a - b
        boot = [d[rng.integers(0, len(d), len(d))].mean()
                for _ in range(10000)]
        na = np.array([r["n_conformers_floor_0.3"] for r in group])
        nb = np.array([r["n_conformers_floor_0"] for r in group])
        qa = np.array([r["occupancy_sum_floor_0.3"] for r in group])
        qb = np.array([r["occupancy_sum_floor_0"] for r in group])
        better = [(r["rms_scored_with_floor_floor_0.3"]
                   < r["rms_scored_with_floor_floor_0"],
                   r["rms_scored_without_floor_floor_0.3"]
                   < r["rms_scored_without_floor_floor_0"]) for r in group]
        summary.append({
            "group": name, "residues": len(group),
            "conformers_floor_0.3": int(na.sum()),
            "conformers_floor_0": int(nb.sum()),
            "same_conformer_count": int((na == nb).sum()),
            "more_conformers_at_0.3": int((na > nb).sum()),
            "more_conformers_at_0": int((na < nb).sum()),
            "b_ratio_floor_0.3": round(float(a.mean()), 3),
            "b_ratio_floor_0": round(float(b.mean()), 3),
            "difference": round(float(d.mean()), 3),
            "difference_95_low": round(float(np.percentile(boot, 2.5)), 3),
            "difference_95_high": round(float(np.percentile(boot, 97.5)), 3),
            "b_lower_at_0.3": int((d < -1e-6).sum()),
            "b_equal": int((abs(d) <= 1e-6).sum()),
            "b_higher_at_0.3": int((d > 1e-6).sum()),
            "wilcoxon_p": (round(float(wilcoxon(d).pvalue), 3)
                           if len(d) >= 20 and np.any(d != 0) else ""),
            "occupancy_sum_floor_0.3": round(float(qa.mean()), 3),
            "occupancy_sum_floor_0": round(float(qb.mean()), 3),
            "residues_sum_below_0.95_floor_0.3": int((qa < 0.95).sum()),
            "residues_sum_below_0.95_floor_0": int((qb < 0.95).sum()),
            "median_rms_floor_0.3_scored_without_floor": round(float(
                np.median([r["rms_scored_without_floor_floor_0.3"]
                           for r in group])), 4),
            "median_rms_floor_0_scored_without_floor": round(float(
                np.median([r["rms_scored_without_floor_floor_0"]
                           for r in group])), 4),
            "floor_0.3_lower_rms_scored_with_floor": sum(
                x[0] for x in better),
            "floor_0.3_lower_rms_scored_without_floor": sum(
                x[1] for x in better),
            "seconds_floor_0.3": round(sum(r["seconds_floor_0.3"]
                                           for r in group), 1),
            "seconds_floor_0": round(sum(r["seconds_floor_0"]
                                         for r in group), 1)})
    _write(os.path.join(out_dir, "real_residues_summary.csv"), summary)


DATA_ORDER = ("1G8A", "4MS6", "3NM0", "5ORL", "4E3Y")


def report(directory, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    _noise_tables(os.path.join(directory, "out"), out_dir)
    _synthetic_tables(os.path.join(directory, "out"), out_dir)
    _residue_tables(directory, out_dir)
    _level_tables(directory, out_dir)
    _background_tables(directory, out_dir)


def _write(path, rows):
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
