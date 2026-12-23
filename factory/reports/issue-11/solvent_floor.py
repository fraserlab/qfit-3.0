"""Issue 11, run of 2026-12-23: does the solvent floor in _convert bias B?

_convert raises every conformer density to --bulk-solvent-level (0.3 e/A^3)
before the QP/MIQP.  On solvent-free synthetic maps that floor made the
B-factor sampling prefer B below the truth.  This script measures the same
thing where the map does contain solvent.  Every subcommand measures the
build it is run with (PYTHONPATH and PATH pointing at that build) and writes
JSON; "report" combines the files.

    solvent_floor.py select <data set> <out.csv>
        Solvent exposure of every single-conformer residue qfit_protein
        would sample: the fraction of grid points within 4 A of the side
        chain atoms that are in the flat bulk-solvent mask of the crystal
        (mmtbx.masks, symmetry copies included).  The residues to run are
        chosen from this file alone; see chosen().
    solvent_floor.py residue <data set> <chain> <resi> <level> <work dir> <out.json>
        The residue stage of qfit_protein for one residue at one
        --bulk-solvent-level.  Records the output conformers and the
        residual of the last MIQP solution.
    solvent_floor.py scan <data set> <out.json>
        No sampling: for every single-conformer residue, the conformer of
        the input model alone with its B-factors scaled, at floor 0.3 and 0.
        Records the factor with the lowest residual and what the target is
        where the model density is below the floor.
    solvent_floor.py scan2 <directory with the "residue" JSON files> <out.json>
        The same scan for the conformer sets the residue runs returned (two
        or more conformers, all with the input B times one factor, QP
        occupancies).
    solvent_floor.py ligand <level> <work dir> <out.json>
        qfit_ligand on 3NM0 at one --bulk-solvent-level.
    solvent_floor.py synth <case> <input B factor> <work dir> <out.json> [qfit_protein arguments]
        synthetic_report.py run, with a flat bulk solvent added to the
        calculated structure factors (K_SOL, B_SOL).
    solvent_floor.py truth <case> <work dir> <out.json>
        The two true conformers of a synthetic case, B scanned, at floor 0.3
        and 0, on the map without and with bulk solvent.
    solvent_floor.py report <directory with the JSON files> <output directory>
"""

import csv
import glob
import json
import os
import sys
import tempfile
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "issue-22"))

# name: (model, map coefficients, label)
DATA = {
    "1G8A": ("tests/basic_qfit_protein_test/1G8A_refined.pdb",
             "tests/basic_qfit_protein_test/composite_omit_map.mtz",
             "2FOFCWT,PH2FOFCWT"),
    "4MS6": ("tests/qfit_ligand_test/4ms6.pdb",
             "tests/qfit_ligand_test/4ms6_composite_map.mtz",
             "2FOFCWT,PH2FOFCWT"),
    "3NM0": ("tests/qfit_ligand_test/3NM0.pdb",
             "tests/qfit_ligand_test/3NM0_composite_omit_map.mtz",
             "2FOFCWT,PH2FOFCWT"),
    "5ORL": ("tests/qfit_io_test/5orl.pdb",
             "tests/qfit_io_test/5orl_phases.mtz", "FWT,PHWT"),
    "4E3Y": ("tests/qfit_io_test/4e3y.pdb",
             "tests/qfit_io_test/4e3y_phases.mtz", "FWT,PHWT"),
}
BENCHMARK_RESIDUES = [62, 63, 64, 65, 66, 67, 68, 69, 97, 109, 167]
# residues chosen in addition to the benchmark residues (1G8A) / in all
N_CHOSEN = {"1G8A": 24, "4MS6": 8, "3NM0": 8, "5ORL": 8, "4E3Y": 8}
NO_SIDE_CHAIN_CHI = ("GLY", "ALA", "PRO")
BACKBONE = ("N", "CA", "C", "O", "OXT")
EXPOSURE_RADIUS = 4.0
K_SOL, B_SOL = 0.35, 46.0
SCAN_FACTORS = [round(0.4 + 0.1 * i, 1) for i in range(17)]
LEVELS = (0.3, 0.0)


# --------------------------------------------------------------------------
# residue selection
# --------------------------------------------------------------------------

def _job(data, level=None, work_dir=None, extra=()):
    from qfit.command_line.qfit_protein import (
        build_argparser, prepare_qfit_protein)
    from qfit.qfit import QFitOptions
    pdb, mtz, label = DATA[data]
    argv = [os.path.join(ROOT, mtz), os.path.join(ROOT, pdb), "-l", label,
            "-d", work_dir or tempfile.mkdtemp(), "--nproc", "1"]
    if level is not None:
        argv += ["--bulk-solvent-level", str(level)]
    args = build_argparser().parse_args(argv + list(extra))
    options = QFitOptions()
    options.apply_command_args(args)
    return prepare_qfit_protein(options)


def _residues(job):
    from qfit.command_line.qfit_protein import _select_residues_to_run
    from qfit.structure.rotamers import ROTAMERS
    return [r for r in _select_residues_to_run(job.structure)
            if r.resn[0] in ROTAMERS]


def select(data, out_file):
    import iotbx.pdb
    import mmtbx.masks
    job = _job(data)
    xrs = iotbx.pdb.input(
        os.path.join(ROOT, DATA[data][0])).xray_structure_simple()
    from cctbx import maptbx
    n_real = maptbx.crystal_gridding(
        unit_cell=xrs.unit_cell(), space_group_info=xrs.space_group_info(),
        step=0.5).n_real()
    mask = mmtbx.masks.mask_from_xray_structure(
        xray_structure=xrs, p1=True, for_structure_factors=False,
        n_real=n_real).mask_data.as_numpy_array()  # 1 in the solvent
    cell = xrs.unit_cell()
    frac = np.array(cell.fractionalization_matrix()).reshape(3, 3)
    orth = np.array(cell.orthogonalization_matrix()).reshape(3, 3)
    n = np.array(n_real)
    reach = np.ceil(EXPOSURE_RADIUS * np.abs(frac).sum(axis=1) * n).astype(int)
    offsets = np.stack(np.meshgrid(
        *[np.arange(-r, r + 1) for r in reach], indexing="ij"),
        axis=-1).reshape(-1, 3)
    rows = []
    for residue in _residues(job):
        side = [i for i, name in enumerate(residue.name)
                if name not in BACKBONE and residue.e[i] != "H"]
        if not side:  # glycine
            side = [i for i, name in enumerate(residue.name) if name == "CA"]
        points = set()
        for xyz in residue.coor[side]:
            centre = frac @ xyz * n
            index = np.rint(centre).astype(int) + offsets
            delta = (index - centre) / n @ orth.T
            near = index[(delta ** 2).sum(axis=1) <= EXPOSURE_RADIUS ** 2] % n
            points.update(map(tuple, near))
        points = np.array(sorted(points))
        fraction = mask[points[:, 0], points[:, 1], points[:, 2]].mean()
        rows.append({
            "data": data, "chain": residue.chain[0],
            "resi": int(residue.resi[0]), "icode": residue.id[1],
            "resn": residue.resn[0],
            "solvent_fraction": round(float(fraction), 4),
            "input_b": round(float(residue.b[side].mean()), 2)})
    median = float(np.median([r["solvent_fraction"] for r in rows]))
    for row in rows:
        row["exposure"] = ("exposed" if row["solvent_fraction"] > median
                           else "buried")
    _write(out_file, rows)


def chosen(data, select_file):
    """The residues to run, from the exposure table alone.

    1G8A: the 11 residues of the benchmark, and 24 more.  Other data: 8.
    The additional residues are taken from chain A (the first chain),
    residues with a side-chain dihedral (not GLY, ALA, PRO), no insertion
    code, ranked by solvent fraction (ties by residue number), at evenly
    spaced ranks from the most buried to the most exposed.
    """
    with open(select_file) as f:
        rows = [r for r in csv.DictReader(f) if r["data"] == data]
    first_chain = rows[0]["chain"]
    fixed = []
    if data == "1G8A":
        fixed = [r for r in rows if int(r["resi"]) in BENCHMARK_RESIDUES]
    pool = [r for r in rows
            if r["chain"] == first_chain and not r["icode"]
            and r["resn"] not in NO_SIDE_CHAIN_CHI and r not in fixed]
    pool.sort(key=lambda r: (float(r["solvent_fraction"]), int(r["resi"])))
    picks = np.rint(np.linspace(0, len(pool) - 1, N_CHOSEN[data])).astype(int)
    return fixed + [pool[i] for i in picks]


# --------------------------------------------------------------------------
# residue stage on real data
# --------------------------------------------------------------------------

class _NullQueue:
    def put_nowait(self, record):
        pass

    def put(self, record, *args, **kwargs):
        pass


def _record_last_miqp(log):
    """After every MIQP, score the selected conformers on their own mask.

    The residual is taken twice, with the conformer densities raised to 0.3
    e/A^3 and not raised, so that runs at different floors can be compared
    in the same measure.
    """
    from qfit import qfit as qfit_module
    original = qfit_module._BaseQFit._solve_miqp

    def wrapped(self, *args, **kwargs):
        objective = original(self, *args, **kwargs)
        weights = np.asarray(self._occupancies, dtype=float)
        keep = np.flatnonzero(weights >= qfit_module.MIN_OCCUPANCY)
        saved = (self._coor_set, self._bs, self._occupancies, self._models,
                 self._target, self.options.bulk_solvent_level)
        record = {"objective": float(objective),
                  "n_target": int(len(self._target)),
                  "n_models": int(len(self._models)),
                  "n_selected": int(len(keep)),
                  "weights": [round(float(w), 4) for w in weights[keep]]}
        try:
            self._coor_set = [saved[0][i] for i in keep]
            self._bs = [saved[1][i] for i in keep]
            for level in LEVELS:
                self.options.bulk_solvent_level = level
                self._convert()
                model = weights[keep] @ self._models
                difference = self._target - model
                record[f"rms_floor_{level:g}"] = float(
                    np.sqrt(np.mean(difference ** 2)))
                record[f"mean_difference_floor_{level:g}"] = float(
                    difference.mean())
            record["n_own_mask"] = int(len(self._target))
            record["rms_target"] = float(np.sqrt(np.mean(self._target ** 2)))
        finally:
            (self._coor_set, self._bs, self._occupancies, self._models,
             self._target, self.options.bulk_solvent_level) = saved
        log.append(record)
        return objective

    qfit_module._BaseQFit._solve_miqp = wrapped


def residue(data, chain, resi, level, work_dir, out_file):
    from qfit import qfit as qfit_module
    from qfit.command_line.qfit_protein import _run_qfit_residue
    from qfit.structure import Structure
    miqps = []
    failed = []
    _record_last_miqp(miqps)
    reset = qfit_module.QFitRotamericResidue.reset_residue

    def reset_residue(self, *args, **kwargs):
        failed.append(True)
        return reset(self, *args, **kwargs)

    qfit_module.QFitRotamericResidue.reset_residue = reset_residue
    os.makedirs(work_dir, exist_ok=True)
    job = _job(data, level=level, work_dir=work_dir)
    target = [r for r in _residues(job)
              if r.chain[0] == chain and int(r.resi[0]) == int(resi)
              and not r.id[1]][0]
    backbone = job._build_backbone_coor_dict([target])
    input_b = [round(float(b), 2) for b in target.b]
    names = target.name.tolist()
    start = time.perf_counter()
    message = _run_qfit_residue(
        residue=target, structure=job.structure,
        xmap=job.get_map_around_substructure(target), options=job.options,
        logqueue=_NullQueue(), backbone_coor_dict=backbone)
    seconds = time.perf_counter() - start
    model = Structure.fromfile(os.path.join(
        work_dir, target.shortcode, "multiconformer_residue.pdb"))
    conformers = []
    for altloc in sorted(set(model.altloc.tolist())):
        conf = model.extract("altloc", altloc)
        conformers.append({
            "altloc": altloc, "q": round(float(conf.q[0]), 3),
            "names": conf.name.tolist(),
            "b": [round(float(b), 2) for b in conf.b],
            "coor": np.round(conf.coor, 3).tolist()})
    with open(out_file, "w") as f:
        json.dump({
            "data": data, "chain": chain, "resi": int(resi),
            "resn": target.resn[0], "level": float(level),
            "seconds": round(seconds, 1), "message": str(message),
            "failed": bool(failed), "names": names, "input_b": input_b,
            "conformers": conformers,
            "last_miqp": miqps[-1] if miqps else None,
            "n_miqp": len(miqps)}, f, indent=1)


# --------------------------------------------------------------------------
# B scan of the input conformer
# --------------------------------------------------------------------------

def _residue_job(job, target):
    """A residue job on a private copy of the model, as _run_qfit_residue
    sets it up.  The scans below overwrite the coordinates and B-factors of
    the residue they are given; on the shared model that would change the
    neighbours and the input B of every later job.
    """
    from qfit.qfit import QFitRotamericResidue
    structure = job.structure.copy()
    chain = target.chain[0]
    selection = (structure.extract("chain", chain, "==")
                 .extract("resi", target.resi[0], "=="))
    own = selection[chain].conformers[0][target.id]
    return QFitRotamericResidue(
        own, structure, job.get_map_around_substructure(target), job.options)


def _scan_single(qfit, coor, b):
    """One conformer, B scaled: least-squares occupancy and rms residual."""
    out = {}
    for level in LEVELS:
        qfit.options.bulk_solvent_level = level
        rows = []
        for factor in SCAN_FACTORS:
            qfit._coor_set = [coor]
            qfit._bs = [b * factor]
            qfit._convert()
            model, target = qfit._models[0], qfit._target
            q = float(np.clip(model @ target / (model @ model), 0, 1))
            rows.append({
                "factor": factor, "q": round(q, 3),
                "rms": float(np.sqrt(np.mean((target - q * model) ** 2))),
                "rms_q1": float(np.sqrt(np.mean((target - model) ** 2)))})
        out[f"{level:g}"] = rows
    # the target where the unraised density of the input conformer is low
    qfit.options.bulk_solvent_level = 0.0
    qfit._coor_set = [coor]
    qfit._bs = [b]
    qfit._convert()
    model, target = qfit._models[0], qfit._target
    low = model < 0.3
    out["n_mask"] = int(len(target))
    out["n_low"] = int(low.sum())
    out["target_mean_low"] = float(target[low].mean()) if low.any() else None
    out["model_mean_low"] = float(model[low].mean()) if low.any() else None
    out["target_mean_high"] = float(target[~low].mean())
    out["model_mean_high"] = float(model[~low].mean())
    return out


def _best(rows, key="rms"):
    return min(rows, key=lambda r: r[key])["factor"]


def scan(data, out_file):
    job = _job(data)
    results = []
    for target in _residues(job):
        if target.id[1]:
            continue
        try:
            job.options.bulk_solvent_level = 0.3
            qfit = _residue_job(job, target)
            result = _scan_single(
                qfit, np.array(qfit.residue.coor),
                np.array(qfit.residue.b, dtype=float))
        except Exception as e:  # pylint: disable=broad-except
            print(f"{target.shortcode}: {e.__class__.__name__}: {e}",
                  flush=True)
            continue
        result.update({"data": data, "chain": target.chain[0],
                       "resi": int(target.resi[0]), "resn": target.resn[0]})
        results.append(result)
        print(target.shortcode, target.resn[0],
              _best(result["0.3"]), _best(result["0"]), flush=True)
    with open(out_file, "w") as f:
        json.dump(results, f)


def _floor_points(qfit, coor_set, bs, weights=None):
    """What the map holds where the floor adds density.

    At the given B-factors, without the floor: the grid points where the
    floor would add more than 0.01 e/A^3 to the weighted model (a conformer
    with weight q below 0.3 e/A^3 gets q x (0.3 - density) there), what it
    would add on average, and what the map has in excess of the unraised
    model at those points.  If the map held solvent where a conformer is
    absent, the two would agree.
    """
    qfit.options.bulk_solvent_level = 0.0
    qfit._coor_set = list(coor_set)
    qfit._bs = list(bs)
    qfit._convert()
    if weights is None:
        qfit._solve_qp()
        weights = np.asarray(qfit._occupancies, dtype=float)
    weights = np.asarray(weights, dtype=float)
    models = qfit._models
    added = weights @ np.maximum(0.3 - models, 0)
    excess = qfit._target - weights @ models
    points = added > 0.01
    if not points.any():
        return {"floor_points": 0, "mask_points": int(len(added))}
    return {"floor_points": int(points.sum()),
            "mask_points": int(len(added)),
            "floor_adds_mean": float(added[points].mean()),
            "map_excess_mean": float(excess[points].mean()),
            "map_excess_elsewhere_mean": float(excess[~points].mean())
            if (~points).any() else None}


def scan2(result_dir, out_file):
    """B scan of the conformer sets the residue runs returned.

    For every residue run that ended with two or more conformers: keep the
    coordinates, give all conformers the input B times one factor, solve the
    QP for the occupancies at floor 0.3 and at 0, and record the factor with
    the lowest residual.  This is the real-data counterpart of "truth".
    """
    records = []
    for path in sorted(glob.glob(os.path.join(result_dir, "*.json"))):
        with open(path) as f:
            r = json.load(f)
        if len(r["conformers"]) >= 2 and not r["failed"]:
            r["build"] = os.path.basename(path).split("-")[0]
            records.append(r)
    results = []
    for data in sorted({r["data"] for r in records}):
        job = _job(data)
        lookup = {(t.chain[0], int(t.resi[0])): t for t in _residues(job)
                  if not t.id[1]}
        for r in [r for r in records if r["data"] == data]:
            target = lookup[(r["chain"], r["resi"])]
            job.options.bulk_solvent_level = 0.3
            qfit = _residue_job(job, target)
            names = qfit.residue.name.tolist()
            if any(sorted(c["names"]) != sorted(names)
                   for c in r["conformers"]):
                print("atoms differ:", data, r["resn"], r["resi"], flush=True)
                continue
            coor_set = []
            for c in r["conformers"]:
                index = [c["names"].index(n) for n in names]
                coor_set.append(np.array(c["coor"])[index])
            b = np.array(qfit.residue.b, dtype=float)
            entry = {"data": data, "chain": r["chain"], "resi": r["resi"],
                     "resn": r["resn"], "build": r["build"],
                     "run_floor": r["level"],
                     "n_conformers": len(coor_set),
                     # largest distance between the same atom in two
                     # conformers
                     "separation": round(float(max(
                         np.linalg.norm(x - y, axis=1).max()
                         for i, x in enumerate(coor_set)
                         for y in coor_set[i + 1:])), 2)}
            for level in LEVELS:
                qfit.options.bulk_solvent_level = level
                rows = []
                for factor in SCAN_FACTORS:
                    qfit._coor_set = list(coor_set)
                    qfit._bs = [b * factor] * len(coor_set)
                    qfit._convert()
                    qfit._solve_qp()
                    q = np.asarray(qfit._occupancies, dtype=float)
                    difference = qfit._target - q @ qfit._models
                    rows.append({
                        "factor": factor, "q_sum": round(float(q.sum()), 3),
                        "rms": float(np.sqrt(np.mean(difference ** 2)))})
                entry[f"{level:g}"] = rows
            entry.update(_floor_points(qfit, coor_set, [b] * len(coor_set)))
            results.append(entry)
            print(data, r["resn"], r["resi"], r["build"], r["level"],
                  _best(entry["0.3"]), _best(entry["0"]), flush=True)
    with open(out_file, "w") as f:
        json.dump(results, f)


# --------------------------------------------------------------------------
# ligand
# --------------------------------------------------------------------------

def ligand(level, work_dir, out_file):
    import fit_report
    entry = fit_report.LIGANDS["3NM0"]
    fit_report.LIGANDS["3NM0"] = entry[:4] + (
        entry[4] + ["--bulk-solvent-level", str(level)],)
    fit_report.ligand(ROOT, "3NM0", "qfit", os.path.abspath(work_dir),
                      os.path.abspath(out_file))
    out_file = os.path.abspath(out_file)
    with open(out_file) as f:
        result = json.load(f)
    result["level"] = float(level)
    with open(out_file, "w") as f:
        json.dump(result, f, indent=1)


# --------------------------------------------------------------------------
# synthetic data with bulk solvent
# --------------------------------------------------------------------------

def _add_solvent():
    """Make every fmodel call of the test helpers add a flat bulk solvent."""
    from qfit.utils import mock_utils
    original = mock_utils.create_fmodel

    def create_fmodel(pdb_file_name, high_resolution, output_file=None,
                      em=False, reference_file=None, algorithm=None):
        from iotbx.cli_parser import run_program
        from libtbx.utils import null_out
        from mmtbx.programs import fmodel as fmodel_program
        if output_file is None:
            output_file = tempfile.NamedTemporaryFile(
                suffix="-fmodel.mtz").name
        args = [pdb_file_name, "r_free_flags_fraction=0.1",
                "output.label=FWT", f"output.file_name={output_file}",
                f"k_sol={K_SOL}", f"b_sol={B_SOL}"]
        args.append(reference_file or f"high_resolution={high_resolution}")
        run_program(program_class=fmodel_program.Program, args=args,
                    logger=null_out())
        return output_file

    mock_utils.create_fmodel = create_fmodel
    return original


def synth(case, factor, work_dir, out_file, *extra_args):
    import synthetic_report
    _add_solvent()
    synthetic_report.run(case, "qfit", factor, work_dir, out_file,
                         *extra_args)


def truth(case, work_dir, out_file):
    import fit_report
    from qfit.command_line.qfit_protein import (
        build_argparser, prepare_qfit_protein)
    from qfit.qfit import QFitOptions, QFitRotamericResidue
    from qfit.structure import Structure
    from qfit.utils import mock_utils
    multi, single, resi = fit_report._synthetic_inputs(case, work_dir)
    d_min, true_b = fit_report.SYNTHETIC[case]
    result = {"case": case, "d_min": d_min, "true_b": true_b}
    plain = mock_utils.create_fmodel
    for name in ("no_solvent", "solvent"):
        if name == "solvent":
            _add_solvent()
        mtz = mock_utils.create_fmodel(multi, high_resolution=d_min)
        args = build_argparser().parse_args(
            [mtz, single, "--resolution", str(d_min), "--label",
             "FWT,PHIFWT", "-d", tempfile.mkdtemp()])
        options = QFitOptions()
        options.apply_command_args(args)
        job = prepare_qfit_protein(options)
        target = (job.structure.extract("resi", resi, "==")["A"]
                  .conformers[0][(resi, "")])
        qfit = QFitRotamericResidue(
            target, job.structure.copy(),
            job.get_map_around_substructure(target), options)
        true_residue = Structure.fromfile(multi).extract("resi", resi, "==")
        confs = [true_residue.extract("altloc", ("", a))
                 for a in sorted(set(true_residue.altloc) - {""})]
        entry = {}
        for level in LEVELS:
            qfit.options.bulk_solvent_level = level
            rows = []
            for factor in SCAN_FACTORS:
                qfit._coor_set = [c.coor for c in confs]
                qfit._bs = [c.b * factor for c in confs]
                qfit._convert()
                residual = qfit._solve_qp()
                rows.append({
                    "factor": factor,
                    "q": [round(float(q), 3) for q in qfit._occupancies],
                    "rms": float(np.sqrt(residual / len(qfit._target)))})
            entry[f"{level:g}"] = rows
        entry.update(_floor_points(
            qfit, [c.coor for c in confs], [c.b for c in confs],
            weights=[0.5, 0.5]))
        qfit.options.bulk_solvent_level = 0.0
        qfit._coor_set = [c.coor for c in confs]
        qfit._bs = [c.b for c in confs]
        qfit._convert()
        model = 0.5 * qfit._models[0] + 0.5 * qfit._models[1]
        low = model < 0.3
        entry["n_mask"] = int(len(model))
        entry["n_low"] = int(low.sum())
        entry["target_mean_low"] = float(qfit._target[low].mean())
        entry["model_mean_low"] = float(model[low].mean())
        # the scaled map far from every atom of the crystal (2.5 A)
        import iotbx.pdb
        from scipy.spatial import cKDTree
        xmap = job.xmap
        to_orth = np.asarray(xmap.unit_cell.frac_to_orth)
        grid = np.stack(np.meshgrid(
            *[np.arange(s) for s in xmap.array.shape], indexing="ij"),
            axis=-1).reshape(-1, 3)[:, ::-1]  # the array is z, y, x
        xyz = (grid + xmap.offset) / xmap.unit_cell_shape @ to_orth.T
        sites = iotbx.pdb.input(multi).xray_structure_simple().expand_to_p1(
            sites_mod_positive=True).sites_frac().as_numpy_array()
        shifts = np.stack(np.meshgrid(
            *[(-1, 0, 1)] * 3, indexing="ij"), axis=-1).reshape(-1, 1, 3)
        atoms = (sites + shifts).reshape(-1, 3) @ to_orth.T
        distance, _ = cKDTree(atoms).query(xyz)
        far = distance > 2.5
        entry["map_far_from_atoms_mean"] = float(
            xmap.array.reshape(-1)[far].mean()) if far.any() else None
        entry["map_far_fraction"] = float(far.mean())
        result[name] = entry
    mock_utils.create_fmodel = plain
    with open(out_file, "w") as f:
        json.dump(result, f)


# --------------------------------------------------------------------------
# report
# --------------------------------------------------------------------------

SETTINGS = (("fix", 0.3, "branch, floor 0.3"), ("fix", 0.0, "branch, floor 0"),
            ("main", 0.3, "main, floor 0.3"))
GRID = (0.5, 0.9, 1.0, 1.3, 1.5)


def _b_ratio(conformer, names, input_b):
    """B of a conformer over the input B (one factor for all its atoms)."""
    reference = dict(zip(names, input_b))
    ratios = [b / reference[n] for n, b in zip(conformer["names"],
                                               conformer["b"])
              if reference.get(n)]
    return float(np.median(ratios))


def _quartiles(values):
    if not len(values):
        return "", "", ""
    return tuple(round(float(v), 2)
                 for v in np.percentile(values, [50, 25, 75]))


def _exposure(directory):
    out = {}
    for path in glob.glob(os.path.join(directory, "sel", "*.csv")):
        with open(path) as f:
            for r in csv.DictReader(f):
                if not r["icode"]:
                    out[(r["data"], r["chain"], int(r["resi"]))] = r
    return out


def _residue_tables(directory, out_dir, exposure):
    rows = []
    for path in sorted(glob.glob(os.path.join(directory, "res", "*.json"))):
        build = os.path.basename(path).split("-")[0]
        with open(path) as f:
            r = json.load(f)
        e = exposure[(r["data"], r["chain"], r["resi"])]
        ratios = [_b_ratio(c, r["names"], r["input_b"])
                  for c in r["conformers"]]
        occupancies = [c["q"] for c in r["conformers"]]
        last = r["last_miqp"] or {}
        rows.append({
            "data": r["data"], "residue": f"{r['resn']}{r['resi']}",
            "chain": r["chain"], "resi": r["resi"],
            "solvent_fraction": e["solvent_fraction"],
            "exposure": e["exposure"], "build": build, "floor": r["level"],
            "failed": int(r["failed"]),
            "n_conformers": len(occupancies),
            "occupancies": " ".join(f"{q:.2f}" for q in occupancies),
            "occupancy_sum": round(sum(occupancies), 2),
            "b_over_input_b": " ".join(f"{x:.2f}" for x in ratios),
            "b_over_input_b_weighted": round(
                float(np.dot(ratios, occupancies) / sum(occupancies)), 3),
            "rms_floor_0.3": round(last.get("rms_floor_0.3", np.nan), 4),
            "rms_floor_0": round(last.get("rms_floor_0", np.nan), 4),
            "mean_difference_floor_0.3": round(
                last.get("mean_difference_floor_0.3", np.nan), 4),
            "mean_difference_floor_0": round(
                last.get("mean_difference_floor_0", np.nan), 4),
            "miqp_selected": last.get("n_selected", ""),
            "seconds": r["seconds"]})
    order = {(b, l): i for i, (b, l, _) in enumerate(SETTINGS)}
    rows.sort(key=lambda r: (r["data"] != "1G8A", r["data"], r["resi"],
                             order[(r["build"], r["floor"])]))
    _write(os.path.join(out_dir, "solvent_floor_residues.csv"), rows)

    # only residues that ran with every setting
    complete = {}
    for r in rows:
        complete.setdefault((r["data"], r["chain"], r["resi"]), set()).add(
            (r["build"], r["floor"]))
    failed = {(r["data"], r["chain"], r["resi"]) for r in rows if r["failed"]}
    # residues that ran with every setting and fell back in none
    complete = {k for k, v in complete.items()
                if len(v) == len(SETTINGS) and k not in failed}
    summary = []
    groups = [("1G8A", lambda r: r["data"] == "1G8A"),
              ("other data", lambda r: r["data"] != "1G8A"),
              ("all", lambda r: True)]
    for group, in_group in groups:
        for exposure_class in ("all", "buried", "exposed"):
            for build, level, label in SETTINGS:
                sel = [r for r in rows if in_group(r)
                       and (r["data"], r["chain"], r["resi"]) in complete
                       and (r["build"], r["floor"]) == (build, level)
                       and exposure_class in ("all", r["exposure"])]
                if not sel:
                    continue
                ratios = np.array([float(x) for r in sel
                                   for x in r["b_over_input_b"].split()])
                weighted = [r["b_over_input_b_weighted"] for r in sel]
                median, q1, q3 = _quartiles(ratios)
                wmedian, wq1, wq3 = _quartiles(weighted)
                entry = {
                    "data": group, "exposure": exposure_class,
                    "setting": label, "residues": len(sel),
                    "failed": sum(r["failed"] for r in sel),
                    "conformers": len(ratios),
                    "b_ratio_median": median, "b_ratio_q1": q1,
                    "b_ratio_q3": q3,
                    "b_ratio_mean": round(float(ratios.mean()), 3),
                    "b_ratio_per_residue_median": wmedian,
                    "b_ratio_per_residue_q1": wq1,
                    "b_ratio_per_residue_q3": wq3,
                    "b_ratio_per_residue_mean": round(
                        float(np.mean(weighted)), 3)}
                for factor in GRID:
                    entry[f"conformers_at_{factor:g}"] = int(
                        np.isclose(ratios, factor, atol=0.02).sum())
                entry["conformers_elsewhere"] = int(len(ratios) - sum(
                    entry[f"conformers_at_{f:g}"] for f in GRID))
                sums = [r["occupancy_sum"] for r in sel]
                entry["occupancy_sum_mean"] = round(float(np.mean(sums)), 3)
                entry["occupancy_sum_min"] = min(sums)
                entry["residues_with_sum_below_0.95"] = sum(
                    s < 0.95 for s in sums)
                entry["rms_floor_0.3_median"] = round(float(np.nanmedian(
                    [r["rms_floor_0.3"] for r in sel])), 4)
                entry["rms_floor_0_median"] = round(float(np.nanmedian(
                    [r["rms_floor_0"] for r in sel])), 4)
                entry["seconds_total"] = round(sum(r["seconds"] for r in sel))
                summary.append(entry)
    _write(os.path.join(out_dir, "solvent_floor_summary.csv"), summary)

    # floor 0.3 against floor 0, residue by residue (the branch)
    from scipy import stats
    index = {}
    for r in rows:
        key = (r["data"], r["chain"], r["resi"])
        if key in complete:
            index.setdefault(key, {})[(r["build"], r["floor"])] = r
    classes = groups + [
        ("buried", lambda r: r["exposure"] == "buried"),
        ("exposed", lambda r: r["exposure"] == "exposed")] + [
        (d, lambda r, d=d: r["data"] == d) for d in DATA if d != "1G8A"]
    paired = []
    rng = np.random.default_rng(0)
    for name, test in classes:
        sel = [v for v in index.values() if test(v[("fix", 0.3)])]
        if not sel:
            continue
        with_floor = np.array([v[("fix", 0.3)]["b_over_input_b_weighted"]
                               for v in sel])
        without = np.array([v[("fix", 0.0)]["b_over_input_b_weighted"]
                            for v in sel])
        difference = with_floor - without
        boot = [rng.choice(difference, len(difference)).mean()
                for _ in range(10000)]
        changed = difference[np.abs(difference) > 1e-6]
        n3 = np.array([v[("fix", 0.3)]["n_conformers"] for v in sel])
        n0 = np.array([v[("fix", 0.0)]["n_conformers"] for v in sel])
        nm = np.array([v[("main", 0.3)]["n_conformers"] for v in sel])
        q3 = np.array([v[("fix", 0.3)]["occupancy_sum"] for v in sel])
        q0 = np.array([v[("fix", 0.0)]["occupancy_sum"] for v in sel])
        paired.append({
            "class": name, "residues": len(sel),
            "b_ratio_mean_floor_0.3": round(float(with_floor.mean()), 3),
            "b_ratio_mean_floor_0": round(float(without.mean()), 3),
            "difference_mean": round(float(difference.mean()), 3),
            "difference_ci95_low": round(float(np.percentile(boot, 2.5)), 3),
            "difference_ci95_high": round(
                float(np.percentile(boot, 97.5)), 3),
            "floor_0.3_lower_B": int((difference < -1e-6).sum()),
            "same_B": int((np.abs(difference) <= 1e-6).sum()),
            "floor_0.3_higher_B": int((difference > 1e-6).sum()),
            "wilcoxon_p": round(float(stats.wilcoxon(changed).pvalue), 3)
            if len(changed) > 5 else "",
            "conformers_floor_0.3": int(n3.sum()),
            "conformers_floor_0": int(n0.sum()),
            "conformers_main": int(nm.sum()),
            "same_conformer_count": int((n3 == n0).sum()),
            "more_conformers_with_floor_0.3": int((n3 > n0).sum()),
            "fewer_conformers_with_floor_0.3": int((n3 < n0).sum()),
            "same_conformer_count_as_main_floor_0.3": int((n3 == nm).sum()),
            "occupancy_sum_mean_floor_0.3": round(float(q3.mean()), 3),
            "occupancy_sum_mean_floor_0": round(float(q0.mean()), 3),
            "largest_occupancy_sum_change": round(
                float(np.abs(q3 - q0).max()), 2)})
    _write(os.path.join(out_dir, "solvent_floor_paired.csv"), paired)
    return rows


def _scan_tables(directory, out_dir, exposure):
    rows = []
    for path in sorted(glob.glob(os.path.join(directory, "scan", "*.json"))):
        with open(path) as f:
            results = json.load(f)
        for r in results:
            e = exposure[(r["data"], r["chain"], r["resi"])]
            row = {"data": r["data"], "chain": r["chain"], "resi": r["resi"],
                   "resn": r["resn"],
                   "solvent_fraction": e["solvent_fraction"],
                   "exposure": e["exposure"], "input_b": e["input_b"]}
            for level in ("0.3", "0"):
                best = min(r[level], key=lambda x: x["rms"])
                at_one = [x for x in r[level] if x["factor"] == 1.0][0]
                row[f"best_factor_floor_{level}"] = best["factor"]
                row[f"q_at_best_floor_{level}"] = best["q"]
                row[f"q_at_input_b_floor_{level}"] = at_one["q"]
                row[f"rms_at_best_floor_{level}"] = round(best["rms"], 4)
                row[f"rms_at_input_b_floor_{level}"] = round(
                    at_one["rms"], 4)
            row["mask_points"] = r["n_mask"]
            row["points_below_0.3"] = r["n_low"]
            row["target_mean_below_0.3"] = (
                "" if r["target_mean_low"] is None
                else round(r["target_mean_low"], 3))
            row["model_mean_below_0.3"] = (
                "" if r["model_mean_low"] is None
                else round(r["model_mean_low"], 3))
            rows.append(row)
    if not rows:
        return
    _write(os.path.join(out_dir, "solvent_floor_b_scan.csv"), rows)
    summary = []
    for data in sorted({r["data"] for r in rows}) + ["all"]:
        for exposure_class in ("all", "buried", "exposed"):
            sel = [r for r in rows if data in ("all", r["data"])
                   and exposure_class in ("all", r["exposure"])]
            entry = {"data": data, "exposure": exposure_class,
                     "residues": len(sel)}
            for level in ("0.3", "0"):
                best = np.array([r[f"best_factor_floor_{level}"]
                                 for r in sel])
                median, q1, q3 = _quartiles(best)
                entry[f"best_factor_median_floor_{level}"] = median
                entry[f"best_factor_q1_floor_{level}"] = q1
                entry[f"best_factor_q3_floor_{level}"] = q3
                entry[f"best_factor_mean_floor_{level}"] = round(
                    float(best.mean()), 3)
                entry[f"q_at_best_median_floor_{level}"] = round(float(
                    np.median([r[f"q_at_best_floor_{level}"]
                               for r in sel])), 3)
                entry[f"rms_at_best_median_floor_{level}"] = round(float(
                    np.median([r[f"rms_at_best_floor_{level}"]
                               for r in sel])), 4)
            difference = np.array([r["best_factor_floor_0.3"]
                                   - r["best_factor_floor_0"] for r in sel])
            entry["floor_0.3_lower_B"] = int((difference < -0.01).sum())
            entry["same_B"] = int((np.abs(difference) <= 0.01).sum())
            entry["floor_0.3_higher_B"] = int((difference > 0.01).sum())
            entry["mean_shift_of_best_factor"] = round(
                float(difference.mean()), 3)
            entry["floor_0_fits_better"] = sum(
                r["rms_at_best_floor_0"] < r["rms_at_best_floor_0.3"]
                for r in sel)
            low = [r for r in sel if r["points_below_0.3"]]
            entry["fraction_of_mask_below_0.3"] = round(
                sum(r["points_below_0.3"] for r in sel)
                / sum(r["mask_points"] for r in sel), 3)
            entry["points_below_0.3"] = sum(
                r["points_below_0.3"] for r in sel)
            for key in ("target_mean_below_0.3", "model_mean_below_0.3"):
                entry[key] = "" if not low else round(float(np.average(
                    [r[key] for r in low],
                    weights=[r["points_below_0.3"] for r in low])), 3)
            summary.append(entry)
    _write(os.path.join(out_dir, "solvent_floor_b_scan_summary.csv"), summary)


def _weighted(rows, key):
    """Mean of a per-set mean over all its floor points."""
    points = sum(r["floor_points"] for r in rows)
    if not points:
        return ""
    return round(sum(r[key] * r["floor_points"] for r in rows) / points, 3)


def _scan2_tables(directory, out_dir, exposure):
    path = os.path.join(directory, "scan2", "all.json")
    if not os.path.exists(path):
        return
    with open(path) as f:
        results = json.load(f)
    label = {(b, l): name for b, l, name in SETTINGS}
    rows = []
    for r in results:
        e = exposure[(r["data"], r["chain"], r["resi"])]
        row = {"data": r["data"], "residue": f"{r['resn']}{r['resi']}",
               "solvent_fraction": e["solvent_fraction"],
               "exposure": e["exposure"],
               "conformers_from": label[(r["build"], r["run_floor"])],
               "n_conformers": r["n_conformers"],
               "separation": r["separation"]}
        for level in ("0.3", "0"):
            best = min(r[level], key=lambda x: x["rms"])
            row[f"best_factor_floor_{level}"] = best["factor"]
            row[f"occupancy_sum_at_best_floor_{level}"] = best["q_sum"]
            row[f"rms_at_best_floor_{level}"] = round(best["rms"], 4)
        row["mask_points"] = r["mask_points"]
        row["floor_points"] = r["floor_points"]
        row["floor_adds_mean"] = round(r.get("floor_adds_mean", 0.0), 3)
        row["map_excess_mean"] = round(r.get("map_excess_mean", 0.0), 3)
        rows.append(row)
    _write(os.path.join(out_dir, "solvent_floor_b_scan_conformers.csv"), rows)
    summary = []
    classes = [("all", lambda r: True),
               ("buried", lambda r: r["exposure"] == "buried"),
               ("exposed", lambda r: r["exposure"] == "exposed"),
               ("separation below 1.5 A", lambda r: r["separation"] < 1.5),
               ("separation 1.5 A or more", lambda r: r["separation"] >= 1.5),
               ("1G8A", lambda r: r["data"] == "1G8A"),
               ("other data", lambda r: r["data"] != "1G8A")]
    for source in ["any"] + [name for _, _, name in SETTINGS]:
        for name, test in classes:
            sel = [r for r in rows if test(r)
                   and source in ("any", r["conformers_from"])]
            if not sel:
                continue
            with_floor = np.array([r["best_factor_floor_0.3"] for r in sel])
            without = np.array([r["best_factor_floor_0"] for r in sel])
            summary.append({
                "conformers_from": source, "class": name,
                "conformer_sets": len(sel),
                "best_factor_mean_floor_0.3": round(
                    float(with_floor.mean()), 3),
                "best_factor_mean_floor_0": round(float(without.mean()), 3),
                "best_factor_median_floor_0.3": float(np.median(with_floor)),
                "best_factor_median_floor_0": float(np.median(without)),
                "floor_0.3_lower_B": int((with_floor < without - 0.01).sum()),
                "same_B": int((np.abs(with_floor - without) <= 0.01).sum()),
                "floor_0.3_higher_B": int(
                    (with_floor > without + 0.01).sum()),
                "floor_0.3_fits_better": sum(
                    r["rms_at_best_floor_0.3"]
                    < r["rms_at_best_floor_0"] - 1e-4 for r in sel),
                "floor_0_fits_better": sum(
                    r["rms_at_best_floor_0"]
                    < r["rms_at_best_floor_0.3"] - 1e-4 for r in sel),
                "rms_median_change_percent": round(float(np.median(
                    [100 * (r["rms_at_best_floor_0.3"]
                            / r["rms_at_best_floor_0"] - 1) for r in sel])),
                    2),
                "rms_at_best_median_floor_0.3": round(float(np.median(
                    [r["rms_at_best_floor_0.3"] for r in sel])), 4),
                "rms_at_best_median_floor_0": round(float(np.median(
                    [r["rms_at_best_floor_0"] for r in sel])), 4),
                "occupancy_sum_mean_floor_0.3": round(float(np.mean(
                    [r["occupancy_sum_at_best_floor_0.3"] for r in sel])), 3),
                "occupancy_sum_mean_floor_0": round(float(np.mean(
                    [r["occupancy_sum_at_best_floor_0"] for r in sel])), 3),
                "fraction_of_mask_where_floor_adds": round(
                    sum(r["floor_points"] for r in sel)
                    / sum(r["mask_points"] for r in sel), 3),
                "floor_adds_mean": _weighted(sel, "floor_adds_mean"),
                "map_excess_mean": _weighted(sel, "map_excess_mean")})
    _write(os.path.join(out_dir,
                        "solvent_floor_b_scan_conformers_summary.csv"),
           summary)


def _synthetic_tables(directory, out_dir):
    import synthetic_report
    if glob.glob(os.path.join(directory, "synres", "*.json")):
        tmp = tempfile.mkdtemp()
        synthetic_report.report(os.path.join(directory, "synres"), tmp)
        for name in ("synthetic_cases.csv", "synthetic_summary.csv"):
            os.replace(os.path.join(tmp, name),
                       os.path.join(out_dir, "solvent_floor_" + name))
    rows = []
    for path in sorted(glob.glob(os.path.join(directory, "truth", "*.json"))):
        with open(path) as f:
            r = json.load(f)
        row = {"case": r["case"], "d_min": r["d_min"], "true_b": r["true_b"]}
        for name in ("no_solvent", "solvent"):
            e = r[name]
            row[f"map_far_from_atoms_{name}"] = round(
                e["map_far_from_atoms_mean"], 3)
            row[f"fraction_of_mask_where_floor_adds_{name}"] = round(
                e["floor_points"] / e["mask_points"], 3)
            row[f"floor_adds_mean_{name}"] = round(
                e.get("floor_adds_mean", 0.0), 3)
            row[f"map_excess_mean_{name}"] = round(
                e.get("map_excess_mean", 0.0), 3)
            for level in ("0.3", "0"):
                best = min(e[level], key=lambda x: x["rms"])
                at_one = [x for x in e[level] if x["factor"] == 1.0][0]
                row[f"best_factor_{name}_floor_{level}"] = best["factor"]
                row[f"rms_at_true_b_{name}_floor_{level}"] = round(
                    at_one["rms"], 4)
                row[f"q_at_true_b_{name}_floor_{level}"] = " ".join(
                    f"{q:.3f}" for q in at_one["q"])
        rows.append(row)
    if rows:
        _write(os.path.join(out_dir, "solvent_floor_synthetic_truth.csv"),
               rows)


def report(directory, out_dir):
    exposure = _exposure(directory)
    all_rows = [r for path in sorted(glob.glob(
        os.path.join(directory, "sel", "*.csv")))
        for r in csv.DictReader(open(path))]
    picked = set()
    for data in DATA:
        path = os.path.join(directory, "sel", f"{data}.csv")
        if os.path.exists(path):
            picked.update((r["data"], r["chain"], r["resi"])
                          for r in chosen(data, path))
    for r in all_rows:
        r["chosen"] = int((r["data"], r["chain"], r["resi"]) in picked)
    _write(os.path.join(out_dir, "solvent_floor_exposure.csv"), all_rows)
    _residue_tables(directory, out_dir, exposure)
    _scan_tables(directory, out_dir, exposure)
    _scan2_tables(directory, out_dir, exposure)
    _synthetic_tables(directory, out_dir)
    ligands = []
    for path in sorted(glob.glob(os.path.join(directory, "lig", "*.json"))):
        with open(path) as f:
            r = json.load(f)
        found = r.get("conformers", [])
        ligands.append({
            "data": r["data"], "build": os.path.basename(path).split("-")[0],
            "floor": r["level"], "error": r.get("error", ""),
            "input_b": r.get("input_b", ""), "n_conformers": len(found),
            "occupancies": " ".join(f"{c['q']:.2f}" for c in found),
            "occupancy_sum": round(sum(c["q"] for c in found), 2),
            "b": " ".join(f"{c['b']:.2f}" for c in found)})
    if ligands:
        _write(os.path.join(out_dir, "solvent_floor_ligand.csv"), ligands)


def _write(path, rows):
    if not rows:
        return
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
