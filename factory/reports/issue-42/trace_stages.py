"""Issue 42: what each sampling stage of a synthetic residue job keeps.

    trace_stages.py <case> <transformer> <floor> <input B factor> <work dir> <out.json> [qfit_protein arguments]

    trace_stages.py summary <directory with the JSON files> <out.csv>
        One row per QP or MIQP of every trace; the files are named
        <build>-<case>-<transformer>-<floor>-<input B factor>.json.

<case> is one of the 17 synthetic cases of issue 22 or ARA_REBUILD (the input
of test_qfit_protein_3mer_arg_rebuild).

Runs the residue job of one synthetic case (as selection_report.py noise of
issue 22 does, on the box cut out of the map) and records, after every QP and
MIQP, the conformers that are kept: occupancy, mean B relative to the input,
the chi angles, and which true conformer each is nearest to (chi angles
within 15 degrees up to the chi being sampled, 180-degree flips of the last
chi of ASP, GLU, PHE and TYR counted as the same).  For every MIQP it also
records the candidates of the threshold scan (number of conformers, rms
residual, BIC).  A job that ends with "No conformers could be generated"
(qfit_protein then writes the input conformer) is recorded with that error.
"""

import json
import os
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "issue-22"))
import fit_report  # pylint: disable=wrong-import-position

SYMMETRIC_LAST_CHI = {"ASP": 2, "GLU": 3, "PHE": 2, "TYR": 2}


def _difference(a, b, symmetric):
    d = abs((a - b + 180.0) % 360.0 - 180.0)
    return min(d, 180.0 - d) if symmetric else d


def main(case, transformer, floor, factor, work_dir, out_file, *extra):
    from qfit import qfit as qfit_module
    from qfit.command_line.qfit_protein import (
        build_argparser, prepare_qfit_protein)
    from qfit.qfit import QFitOptions, QFitRotamericResidue
    from qfit.structure import Structure

    factor = float(factor)
    run_dir = tempfile.mkdtemp(prefix=f"{case}-{transformer}-")
    if case == "ARA_REBUILD":
        # tests/test_qfit_protein_synth.py, test_qfit_protein_3mer_arg_rebuild:
        # ALA-ARG-ALA from tests/data, the ARG side chain cut back to CB
        data = os.path.join(HERE, "..", "..", "..", "tests", "data")
        multi = os.path.abspath(os.path.join(data, "ARA_multiconf.pdb"))
        single = os.path.join(run_dir, "ara_single_partial.pdb")
        (Structure.fromfile(os.path.join(data, "ARA_single.pdb"))
         .extract("name", ("N", "CA", "CB", "C", "O")).copy().tofile(single))
        resi, d_min = 2, 1.2
    else:
        multi, single, resi = fit_report._synthetic_inputs(case, work_dir)
        d_min = fit_report.SYNTHETIC[case][0]
    os.chdir(run_dir)
    if factor != 1.0:
        scaled = os.path.join(run_dir, "single.pdb")
        with open(single) as f, open(scaled, "w") as out:
            for line in f:
                if (line.startswith(("ATOM", "HETATM"))
                        and int(line[22:26]) == resi):
                    b = float(line[60:66]) * factor
                    line = f"{line[:60]}{b:6.2f}{line[66:]}"
                out.write(line)
        single = scaled
    mtz = fit_report._runner()._create_fmodel(multi, high_resolution=d_min)
    args = build_argparser().parse_args(
        [mtz, single, "--resolution", str(d_min), "--label", "FWT,PHIFWT",
         "--transformer", transformer, "-d", tempfile.mkdtemp(),
         "--bulk-solvent-level", floor]
        + fit_report.SAMPLING_ARGS + list(extra))
    options = QFitOptions()
    options.apply_command_args(args)
    job = prepare_qfit_protein(options)
    residue = (job.structure.extract("resi", resi, "==")["A"]
               .conformers[0][(resi, "")])
    qfit = QFitRotamericResidue(
        residue, job.structure.copy(),
        job.get_map_around_substructure(residue), options)

    truth = fit_report._conformers(Structure.fromfile(multi), "A", resi)
    true_chi = [c["chi"] for c in truth]
    resn = residue.resn[0]
    nchi = qfit.residue.nchi
    input_b = float(np.mean(qfit._input_b))
    stages = []

    def kept(self, solver_name, scan=None):
        weights = np.asarray(self._occupancies, dtype=float)
        active = np.asarray(self.residue.active, dtype=bool)
        names = self.residue.name[active].tolist()
        # the chi angles that are defined by the active atoms
        n_built = 0
        for i in range(1, nchi + 1):
            needed = self.residue.get_residue_info("chi")[i]
            if all(a in names for a in needed):
                n_built = i
        rows = []
        for w, coor, b in zip(weights, self._coor_set, self._bs):
            if w < qfit_module.MIN_OCCUPANCY:
                continue
            self.residue.coor = coor
            chi = [round(float(self.residue.get_chi(i)), 1)
                   for i in range(1, nchi + 1)]
            nearest = None
            for t, tchi in enumerate(true_chi):
                if all(_difference(chi[i], tchi[i],
                                   SYMMETRIC_LAST_CHI.get(resn) == i + 1) <= 15
                       for i in range(n_built)):
                    nearest = t
            rows.append({"q": round(float(w), 3),
                         "b_ratio": round(float(np.mean(b)) / input_b, 2),
                         "chi": chi, "true_conformer": nearest})
        true_found = sorted({r["true_conformer"] for r in rows
                             if r["true_conformer"] is not None})
        stages.append({
            "solver": solver_name, "n_active_atoms": int(active.sum()),
            "chi_built": n_built, "n_candidates": int(len(weights)),
            "n_target": int(len(self._target)),
            "rms_target": round(float(np.sqrt(np.mean(self._target ** 2))), 4),
            "n_kept": len(rows), "true_conformers_kept": true_found,
            "q_on_true": round(sum(r["q"] for r in rows
                                   if r["true_conformer"] is not None), 3),
            "q_off_true": round(sum(r["q"] for r in rows
                                    if r["true_conformer"] is None), 3),
            "kept": rows, "scan": scan})

    solve_qp = qfit_module._BaseQFit._solve_qp
    solve_miqp = qfit_module._BaseQFit._solve_miqp
    get_bic = qfit_module._BaseQFit._get_bic
    scans = []

    def traced_bic(self, objective_value, n, k):
        rss, bic = get_bic(self, objective_value, n, k)
        scans.append({"k": round(float(k), 1),
                      "rms": round(float(np.sqrt(objective_value / n)), 4),
                      "bic": round(float(bic), 1)})
        return rss, bic

    def traced_qp(self):
        value = solve_qp(self)
        kept(self, "qp")
        return value

    def traced_miqp(self, *a, **kw):
        del scans[:]
        value = solve_miqp(self, *a, **kw)
        kept(self, "miqp", scan=list(scans))
        return value

    qfit_module._BaseQFit._solve_qp = traced_qp
    qfit_module._BaseQFit._solve_miqp = traced_miqp
    qfit_module._BaseQFit._get_bic = traced_bic
    error = None
    try:
        qfit.run()
    except RuntimeError as e:  # "No conformers could be generated"
        error = str(e)
    with open(out_file, "w") as f:
        json.dump({"case": case, "transformer": transformer,
                   "floor": float(floor), "input_b_factor": factor,
                   "d_min": d_min, "true_chi": true_chi, "extra": list(extra),
                   "error": error, "stages": stages}, f, indent=1)


def summary(directory, out_file):
    import csv
    import glob
    rows = []
    for path in sorted(glob.glob(os.path.join(directory, "*.json"))):
        with open(path) as f:
            r = json.load(f)
        build = os.path.basename(path).split("-")[0]
        for i, s in enumerate(r["stages"]):
            last = i == len(r["stages"]) - 1
            rows.append({
                "case": r["case"], "input_b_factor": r["input_b_factor"],
                "build": build, "floor": r["floor"], "step": i + 1,
                "solver": s["solver"], "chi_built": s["chi_built"],
                "candidates": s["n_candidates"], "kept": s["n_kept"],
                "true_conformers_kept": len(s["true_conformers_kept"]),
                "occupancy_on_true": s["q_on_true"],
                "occupancy_off_true": s["q_off_true"],
                "rms_residual_selected": (s["scan"] and min(
                    s["scan"], key=lambda x: x["bic"])["rms"]) or "",
                "kept_conformers": " | ".join(
                    f"q {k['q']} B x{k['b_ratio']} chi "
                    + " ".join(f"{c:g}" for c in k["chi"])
                    for k in s["kept"]) if s["n_kept"] <= 4 else "",
                "job_error": (r.get("error") or "") if last else ""})
    with open(out_file, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    if sys.argv[1] == "summary":
        summary(*sys.argv[2:])
    else:
        main(*sys.argv[1:])
