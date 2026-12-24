"""Issue 11 on synthetic data with known truth: the 17 two-conformer cases
of issue 22 (factory/reports/issue-22/fit_report.py), run with the build on
PYTHONPATH and PATH.

    synthetic_report.py run <case> <transformer> <input B factor> <work dir> <out.json> [qfit_protein arguments]
        qfit_protein on the case (with further arguments, if given: the
        builds "mainbulk0" and "fixbulk0" are main and the fix run with
        --bulk-solvent-level 0). The B-factors of the residue being fitted
        are multiplied by <input B factor> in the input model (1 = the input
        model has the true B, as in issue 22), so that a factor other than 1
        shows whether B-factor sampling moves a wrong input B to the truth.
    synthetic_report.py noise <case> <transformer> <level> <work dir> <out.json>
        selection_report.py noise of issue 22 (the residue job at one
        --bic-noise-level).
    synthetic_report.py report <directory with the JSON files> <output directory>
        Files are named <build>-run-<case>-<transformer>-<factor>.json and
        <build>-noise-<case>-<transformer>-<level>.json.
"""

import csv
import glob
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "issue-22"))
import fit_report  # pylint: disable=wrong-import-position
import selection_report  # pylint: disable=wrong-import-position

BUILDS = ("main", "pr12", "fix", "mainbulk0", "fixbulk0")


def run(case, transformer, factor, work_dir, out_file, *extra_args):
    factor = float(factor)
    fit_report.SAMPLING_ARGS = fit_report.SAMPLING_ARGS + list(extra_args)
    original = fit_report._synthetic_inputs

    def inputs(case, work_dir):
        multi, single, resi = original(case, work_dir)
        if factor == 1.0:
            return multi, single, resi
        scaled = os.path.join(work_dir, f"{case}_single_b{factor:g}.pdb")
        with open(single) as f, open(scaled, "w") as out:
            for line in f:
                if (line.startswith(("ATOM", "HETATM"))
                        and int(line[22:26]) == resi):
                    b = float(line[60:66]) * factor
                    line = f"{line[:60]}{b:6.2f}{line[66:]}"
                out.write(line)
        return multi, scaled, resi

    fit_report._synthetic_inputs = inputs
    fit_report.synthetic(case, transformer, work_dir, out_file)
    with open(out_file) as f:
        result = json.load(f)
    result["input_b_factor"] = factor
    with open(out_file, "w") as f:
        json.dump(result, f, indent=1)


def noise(case, transformer, level, work_dir, out_file):
    selection_report.noise(case, transformer, level, work_dir, out_file)


def _fmt(values):
    return " ".join(f"{v:g}" for v in values)


def report(directory, out_dir):
    rows = []
    summary = {}
    for path in sorted(glob.glob(os.path.join(directory, "*-run-*.json"))):
        build = os.path.basename(path).split("-")[0]
        with open(path) as f:
            r = json.load(f)
        true_b = r["true_b"]
        found = r["found"]
        error = sum(abs(c["b"] - true_b) for c in found) / len(found)
        rows.append({
            "case": r["case"], "transformer": r["transformer"],
            "input_b_factor": r["input_b_factor"], "build": build,
            "d_min": r["d_min"], "true_b": true_b,
            "input_b": round(r["truth"][0]["b"] * r["input_b_factor"], 2),
            "n_conformers": len(found),
            "occupancies": _fmt(c["q"] for c in found),
            "b": _fmt(c["b"] for c in found),
            "mean_abs_b_error": round(error, 2),
            "chi": " | ".join(_fmt(c.get("chi", [])) for c in found),
            "map_cc": r["map_cc"], "rotamers_match": r["same_rotamers"]})
        s = summary.setdefault(
            (r["transformer"], r["input_b_factor"], build),
            {"cases": 0, "two": 0, "rotamers": 0, "error": 0.0, "signed": 0.0,
             "cc": []})
        s["cases"] += 1
        s["two"] += len(found) == 2
        s["rotamers"] += bool(r["same_rotamers"])
        s["error"] += error
        s["signed"] += sum(c["b"] - true_b for c in found) / len(found)
        s["cc"].append(r["map_cc"])
    cases = list(fit_report.SYNTHETIC)
    rows.sort(key=lambda r: (r["transformer"], r["input_b_factor"],
                             cases.index(r["case"]),
                             BUILDS.index(r["build"])))
    _write(os.path.join(out_dir, "synthetic_cases.csv"), rows)
    _write(os.path.join(out_dir, "synthetic_summary.csv"), [
        {"transformer": t, "input_b_factor": f, "build": b,
         "cases": s["cases"], "cases_with_two_conformers": s["two"],
         "cases_with_true_rotamers": s["rotamers"],
         "mean_abs_b_error": round(s["error"] / s["cases"], 2),
         "mean_b_error": round(s["signed"] / s["cases"], 2),
         "median_map_cc": round(sorted(s["cc"])[len(s["cc"]) // 2], 4)}
        for (t, f, b), s in sorted(
            summary.items(),
            key=lambda i: (i[0][0], i[0][1], BUILDS.index(i[0][2])))])

    rows = []
    for path in sorted(glob.glob(os.path.join(directory, "*-noise-*.json"))):
        build = os.path.basename(path).split("-")[0]
        with open(path) as f:
            r = json.load(f)
        rows.append({
            "case": r["case"], "transformer": r["transformer"],
            "build": build, "d_min": r["d_min"],
            "noise_level": r["noise_level"],
            "n_conformers": len(r["found"]),
            "occupancies": _fmt(c["q"] for c in r["found"]),
            "b": _fmt(c["b"] for c in r["found"]),
            "chi": " | ".join(_fmt(c["chi"]) for c in r["found"])})
    rows.sort(key=lambda r: (r["transformer"], BUILDS.index(r["build"]),
                             cases.index(r["case"]), r["noise_level"]))
    if rows:
        _write(os.path.join(out_dir, "synthetic_noise_level.csv"), rows)


def _write(path, rows):
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
