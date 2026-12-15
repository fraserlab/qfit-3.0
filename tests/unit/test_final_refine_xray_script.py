"""Run scripts/post/qfit_final_refine_xray.sh against stub Phenix/qFit programs.

The stubs record the arguments of every ``phenix.refine`` call, so the tests
can check that each call reaches Phenix as one complete command.
"""

import os
import shutil
import stat
import subprocess
from pathlib import Path

import pytest

SCRIPT = (
    Path(__file__).resolve().parents[2]
    / "scripts"
    / "post"
    / "qfit_final_refine_xray.sh"
)

SEP = "\x1f"

STUBS = {
    "phenix.mtz.dump": """\
echo "Resolution range: 50.0 1.80"
echo "FP 100.0% 1.0 2.0 F: amplitude"
echo "SIGFP 100.0% 1.0 2.0 Q: standard deviation"
echo "FREE 100.0% 0 1 I: integer"
""",
    "phenix.refine": """\
printf '%s\\x1f' "$@" >> "${REFINE_LOG}"
echo >> "${REFINE_LOG}"
""",
    # Writes the normalised model the script expects and reports no zeroes.
    "redistribute_cull_low_occupancies": """\
for last; do :; done
touch "${last%.pdb}_norm.pdb"
echo 0
""",
    "remove_duplicates": "",
    "phenix.pdbtools": "",
    "phenix.ready_set": "",
    "phenix.elbow": "",
    "create_restraints_file.py": "",
}


def _run_script(tmp_path, *, reduce_failure, ligand_cif):
    bash = shutil.which("bash")
    if bash is None:
        pytest.skip("bash is not available")
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    for name, body in STUBS.items():
        stub = bin_dir / name
        stub.write_text("#!/bin/bash\n" + body)
        stub.chmod(stub.stat().st_mode | stat.S_IXUSR)
    work = tmp_path / "work"
    work.mkdir()
    for name in ("xtal.mtz", "multiconformer_model2.pdb", "xtal_002.pdb"):
        (work / name).touch()
    if reduce_failure:
        (work / "reduce_failure.pdb").touch()
    if ligand_cif:
        (work / "elbow.xtal_004_pdb.all.cif").touch()
    log = tmp_path / "refine.log"
    env = {
        "PATH": f"{bin_dir}{os.pathsep}/usr/bin{os.pathsep}/bin",
        "PHENIX": "stub",
        "REFINE_LOG": str(log),
    }
    result = subprocess.run(
        [bash, str(SCRIPT), "xtal.mtz"],
        cwd=work,
        env=env,
        capture_output=True,
        text=True,
        timeout=60,
    )
    calls = [line.split(SEP)[:-1] for line in log.read_text().splitlines()]
    return result, calls


def test_reduce_fallback_with_ligand_cif_is_one_complete_call(tmp_path):
    """The reduce-fallback call with a ligand CIF gets all 16 arguments."""
    result, calls = _run_script(tmp_path, reduce_failure=True, ligand_cif=True)
    assert "command not found" not in result.stderr
    final = calls[-1]
    assert final == [
        "xtal_002.pdb",
        "xtal_002.mtz",
        "refinement.input.monomers.file_name=elbow.xtal_004_pdb.all.cif",
        "refine.strategy=*individual_sites *individual_adp *occupancies",
        "output.prefix=xtal",
        "output.serial=5",
        "refinement.main.number_of_macro_cycles=5",
        "refinement.main.nqh_flips=False",
        "refinement.refine.adp.individual.isotropic=all",
        "refinement.hydrogens.refine=riding",
        "refinement.main.ordered_solvent=True",
        "ordered_solvent.mode=every_macro_cycle",
        "refinement.target_weights.optimize_xyz_weight=true",
        "refinement.target_weights.optimize_adp_weight=true",
        "optimize_mask=True",
        "--overwrite",
    ]


@pytest.mark.parametrize("reduce_failure", [False, True])
@pytest.mark.parametrize("ligand_cif", [False, True])
def test_every_refine_call_is_complete(tmp_path, reduce_failure, ligand_cif):
    """No branch splits a phenix.refine command across two shell commands."""
    result, calls = _run_script(
        tmp_path, reduce_failure=reduce_failure, ligand_cif=ligand_cif
    )
    assert "command not found" not in result.stderr
    # coordinate refinement, one occupancy round, final, optional fallback
    assert len(calls) == (4 if reduce_failure else 3)
    for call in calls:
        assert call[-1] == "--overwrite"
        assert any(arg.startswith("output.serial=") for arg in call)
