"""Which free set does a Phenix 2.0 style program use? (issue #18)

Phenix is not installed here, but cctbx is, and phenix.refine 2.0 reads its
data through the cctbx DataManager (iotbx.cli_parser + get_fmodel). This probe
runs that same input path with the reflection arguments the first
phenix.refine call of scripts/post/qfit_final_refine_xray.sh passes, before
and after the fix, and compares the free set that reaches fmodel with the one
stored in the MTZ.

Usage: python probe_free_flags.py <mtz> <pdb> <data labels> <out.json>
(run it from the directory that holds the two files)
"""

import json
import sys

from iotbx import mtz
from iotbx.cli_parser import run_program
from iotbx.reflection_file_utils import guess_r_free_flag_value
from libtbx.program_template import ProgramTemplate
from libtbx.utils import null_out
import libtbx.version


class Probe(ProgramTemplate):
    datatypes = ["model", "phil", "miller_array"]
    data_manager_options = ["model_skip_expand_with_mtrix"]
    master_phil_str = ""

    def validate(self):
        pass

    def run(self):
        self.flags = self.data_manager.get_fmodel(
            scattering_table="n_gaussian"
        ).r_free_flags()

    def get_results(self):
        return self.flags


def stored_flags(mtz_file):
    """Free flags in the MTZ as a bool array (True = free)."""
    for array in mtz.object(mtz_file).as_miller_arrays():
        if "free" in array.info().label_string().lower():
            test_value = guess_r_free_flag_value(array)
            return array.customized_copy(data=array.data() == test_value)
    raise SystemExit("no free-flag column in " + mtz_file)


def compare(stored, used):
    stored, used = stored.common_sets(used.average_bijvoet_mates())
    s, u = stored.data(), used.data()
    return {
        "reflections": u.size(),
        "free_in_mtz": s.count(True),
        "free_used": u.count(True),
        "free_used_percent": round(100.0 * u.count(True) / u.size(), 2),
        "free_used_that_were_free_in_mtz": (s & u).count(True),
        "flags_identical": (s == u).count(True),
    }


def main(mtz_file, pdb_file, labels, out):
    data = f"data_manager.miller_array.labels.name={labels}"
    cases = {
        "before (xray_data.r_free_flags.generate=True)": [
            data,
            "xray_data.r_free_flags.generate=True",
        ],
        "after (no generate argument)": [data],
    }
    stored = stored_flags(mtz_file)
    results = {"cctbx": libtbx.version.get_version(), "mtz": mtz_file}
    for name, extra in cases.items():
        used = run_program(
            program_class=Probe,
            args=[pdb_file, mtz_file] + extra,
            logger=null_out(),
        )
        results[name] = compare(stored, used)
    with open(out, "w") as handle:
        json.dump(results, handle, indent=2)
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main(*sys.argv[1:5])
