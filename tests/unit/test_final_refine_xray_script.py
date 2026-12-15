"""Run scripts/post/qfit_final_refine_xray.sh against stub Phenix/qFit programs.

The stubs record the arguments of every ``phenix.refine`` call, so the tests
can check that each call reaches Phenix as one complete command.
"""

import os
import shutil
import stat
import subprocess
import sys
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


def _run_script(tmp_path, *, reduce_failure, ligand_cif, mtz_dump=None):
    bash = shutil.which("bash")
    if bash is None:
        pytest.skip("bash is not available")
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    stubs = dict(STUBS)
    if mtz_dump is not None:
        stubs["phenix.mtz.dump"] = mtz_dump
    for name, body in stubs.items():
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


def test_occupancy_loop_stops_when_nothing_is_culled(tmp_path):
    """With the real cull tool and no low-occupancy conformer: one round.

    The loop repeats while the tool's count is greater than 1. The model has
    three residues and no conformer below the cutoff, so the count must be 0.
    """
    bash = shutil.which("bash")
    if bash is None:
        pytest.skip("bash is not available")
    stubs = dict(STUBS)
    # phenix.refine "writes" the occupancy-refined model by copying its input.
    stubs["phenix.refine"] += """\
case "$*" in
  *output.serial=3*) cp "$1" "${1%_002.pdb}_003.pdb" ;;
esac
"""
    stubs["redistribute_cull_low_occupancies"] = (
        f'exec "{sys.executable}" -c "from'
        " qfit.command_line.redistribute_cull_low_occupancies import main;"
        ' main()" "$@"\n'
    )
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    for name, body in stubs.items():
        stub = bin_dir / name
        stub.write_text("#!/bin/bash\n" + body)
        stub.chmod(stub.stat().st_mode | stat.S_IXUSR)
    work = tmp_path / "work"
    work.mkdir()
    (work / "xtal.mtz").touch()
    model = Path(__file__).resolve().parents[1] / "data" / "AKA_p6322_3conf.pdb"
    for name in (
        "multiconformer_model2.pdb",
        "multiconformer_model2.pdb.fixed",
        "xtal_002.pdb",
    ):
        shutil.copy(model, work / name)
    log = tmp_path / "refine.log"
    env = {
        "PATH": f"{bin_dir}{os.pathsep}/usr/bin{os.pathsep}/bin",
        "PHENIX": "stub",
        "REFINE_LOG": str(log),
    }
    for name in ("PYTHONPATH", "HOME"):
        if name in os.environ:
            env[name] = os.environ[name]
    result = subprocess.run(
        [bash, str(SCRIPT), "xtal.mtz"],
        cwd=work,
        env=env,
        capture_output=True,
        text=True,
        timeout=600,
    )
    assert "Post refinement zeroes: 0" in result.stdout, result.stderr
    assert "Aborting refinement loop" not in result.stdout
    rounds = [
        line for line in log.read_text().splitlines() if "output.serial=3" in line
    ]
    assert len(rounds) == 1


# Output of phenix.mtz.dump, in the layout of the real program.
DUMP_HEAD = """\
Processing: xtal.mtz
Title: {title}
Number of Miller indices: 43002
Resolution range: 19.5909 1.80
History:
Crystal 1:
  Dataset 1:
    Number of columns: 6
    label        #valid  %valid     min       max type
    H             43002 100.00%  -37.00     36.00 H: index h,k,l
    K             43002 100.00%    0.00     31.00 H: index h,k,l
    L             43002 100.00%    0.00     36.00 H: index h,k,l
    FOBS          43002 100.00%    0.00    468.94 F: amplitude
    SIGFOBS       43002 100.00%    0.00     10.51 Q: standard deviation
"""
FLAG_ROW = "    {label}  43002 100.00%    0.00      1.00 I: integer\n"


def _dump_stub(flag_label=None, title="phenix.cif_as_mtz"):
    text = DUMP_HEAD.format(title=title)
    if flag_label is not None:
        text += FLAG_ROW.format(label=flag_label)
    return f"cat <<'EOF'\n{text}EOF\n"


def _generate_args(calls):
    return [
        [arg for arg in call if "r_free_flags.generate" in arg] for call in calls
    ]


@pytest.mark.parametrize(
    "flag_label",
    ["R-free-flags", "FREE", "FreeR_flag", "R-free-flags-1", "FreeRflag", "TEST"],
)
def test_free_set_in_mtz_is_reused(tmp_path, flag_label):
    """With a flag column in the MTZ, no refinement generates a new free set.

    ``generate=True`` makes phenix.refine ignore the column, and every later
    round reads the flags written by the first one.
    """
    result, calls = _run_script(
        tmp_path,
        reduce_failure=False,
        ligand_cif=False,
        mtz_dump=_dump_stub(flag_label),
    )
    assert len(calls) == 3
    assert calls[0][1] == "xtal.mtz"
    assert _generate_args(calls) == [
        ["xray_data.r_free_flags.generate=False"],
        [],
        [],
    ]
    assert f"Rfree column: {flag_label} " in result.stdout
    assert "Generating a NEW free set" not in result.stderr
    params = (tmp_path / "work" / "xtal_refine.params").read_text()
    assert "xray_data.r_free_flags.generate=False" in params
    assert "labels.name=\n" not in params


@pytest.mark.parametrize("title", ["phenix.cif_as_mtz", "data with FREE R-free-flags"])
def test_free_set_is_generated_with_warning_when_mtz_has_none(tmp_path, title):
    """Without a flag column the first refinement generates one and says so.

    A flag label that only appears in the title is not a column.
    """
    result, calls = _run_script(
        tmp_path,
        reduce_failure=False,
        ligand_cif=False,
        mtz_dump=_dump_stub(None, title=title),
    )
    assert _generate_args(calls) == [
        ["xray_data.r_free_flags.generate=True"],
        [],
        [],
    ]
    assert "[WARNING]" in result.stderr
    assert "Generating a NEW free set" in result.stderr
    assert "Rfree column" not in result.stdout


def test_free_set_of_example_mtz_is_reused(tmp_path):
    """The real mtz dump of the example data (which has R-free-flags)."""
    dump = shutil.which("phenix.mtz.dump") or shutil.which(
        "iotbx.mtz.dump", path=str(Path(sys.executable).parent)
    )
    if dump is None:
        pytest.skip("no mtz dump program available")
    mtz = SCRIPT.parents[2] / "example" / "qfit_protein_example" / "1G8A.mtz"
    result, calls = _run_script(
        tmp_path,
        reduce_failure=False,
        ligand_cif=False,
        mtz_dump=f'exec "{dump}" "{mtz}"\n',
    )
    assert "Rfree column: R-free-flags " in result.stdout, result.stderr
    assert _generate_args(calls)[0] == ["xray_data.r_free_flags.generate=False"]
