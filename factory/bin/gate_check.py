#!/usr/bin/env python
"""Decide whether a factory branch passes the merge gate.

Reads the artifacts gate.sh collected in --dir and writes the verdict, with
every number that went into it, to --out. Exit status 0 means pass.
Standard library only.
"""
import argparse
import glob
import json
import os
import statistics
import sys
import xml.etree.ElementTree as ET

STAGES = ("residues", "overhead", "segment")


def read_junit(path):
    """Return {test id: 'pass' | 'fail' | 'skip'}."""
    out = {}
    for case in ET.parse(path).getroot().iter("testcase"):
        tid = f"{case.get('classname')}::{case.get('name')}"
        tags = {child.tag for child in case}
        if tags & {"failure", "error"}:
            out[tid] = "fail"
        elif "skipped" in tags:
            out[tid] = "skip"
        else:
            out[tid] = "pass"
    return out


def check_tests(d, mode, reasons):
    base = read_junit(os.path.join(d, "base-junit.xml"))
    head = read_junit(os.path.join(d, "head-junit.xml"))
    count = lambda r, s: sum(1 for v in r.values() if v == s)
    base_pass = {t for t, s in base.items() if s == "pass"}
    regressed = sorted(t for t in base_pass if head.get(t) in ("fail", "skip"))
    removed = sorted(t for t in base_pass if t not in head)
    new_fail = sorted(t for t, s in head.items() if s == "fail" and t not in base)
    if regressed:
        reasons.append(f"{len(regressed)} test(s) pass on base but fail or are skipped on the branch")
    if new_fail:
        reasons.append(f"{len(new_fail)} new test(s) fail")
    if removed and mode == "optimize":
        reasons.append(f"{len(removed)} test(s) that pass on base were removed")
    return {
        "base": {s: count(base, s) for s in ("pass", "fail", "skip")},
        "branch": {s: count(head, s) for s in ("pass", "fail", "skip")},
        "regressed": regressed, "new_failures": new_fail, "removed": removed,
        "known_base_failures": sorted(t for t, s in base.items() if s == "fail"),
    }


def stage_seconds(path):
    with open(path) as f:
        r = json.load(f)
    t = {"residues": r["residues_total_seconds"],
         "overhead": r["overhead"]["seconds"],
         "segment": r["segment"]["seconds"]}
    t["total"] = sum(t.values())
    return t


def atom_records(path):
    with open(path) as f:
        return [ln.rstrip() for ln in f if ln.startswith(("ATOM", "HETATM"))]


def check_bench(d, a, reasons):
    runs = {}
    for side in ("base", "head"):
        files = sorted(glob.glob(os.path.join(d, f"bench-{side}-*.json")))
        try:
            runs[side] = [stage_seconds(f) for f in files]
        except (KeyError, ValueError) as e:
            reasons.append(f"benchmark on {side} did not complete ({e!r})")
            return {}
        if len(runs[side]) < a.repeats:
            reasons.append(f"benchmark on {side} completed {len(runs[side])} of {a.repeats} runs")
            return {}
    med = {side: {k: statistics.median(r[k] for r in runs[side]) for k in STAGES + ("total",)}
           for side in runs}
    speedup = 1.0 - med["head"]["total"] / med["base"]["total"]
    if speedup < a.min_speedup:
        reasons.append(f"median total time improved {speedup:.1%}, below the required {a.min_speedup:.0%}")
    for k in STAGES:
        slower = med["head"][k] - med["base"][k]
        if slower > a.stage_slack_abs and slower > a.stage_slack * med["base"][k]:
            reasons.append(f"stage '{k}' got slower: {med['base'][k]:.2f}s -> {med['head'][k]:.2f}s")

    models = {side: [atom_records(f) for f in sorted(glob.glob(os.path.join(d, f"model-{side}-*.pdb")))]
              for side in ("base", "head")}
    identical = None
    if any(len(m) < a.repeats or not all(m) for m in models.values()):
        reasons.append("benchmark did not write an output model on every run")
    elif any(m != models["base"][0] for m in models["base"][1:]):
        reasons.append("base output differs between its own runs, so identical output cannot be verified")
    else:
        identical = all(m == models["base"][0] for m in models["head"])
        if not identical:
            ref, bad = models["base"][0], next(m for m in models["head"] if m != models["base"][0])
            ndiff = sum(1 for x, y in zip(ref, bad) if x != y) + abs(len(ref) - len(bad))
            reasons.append(f"output model differs from base ({ndiff} of {len(ref)} atom records)")
    return {"runs": runs, "median_seconds": med, "speedup_fraction": speedup,
            "output_identical": identical}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--mode", required=True, choices=("optimize", "issue", "docs"))
    p.add_argument("--head", required=True)
    p.add_argument("--base", required=True)
    p.add_argument("--dir", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--early-failure")
    p.add_argument("--repeats", type=int, default=3)
    p.add_argument("--min-speedup", type=float, default=0.05)
    p.add_argument("--stage-slack", type=float, default=0.05)
    p.add_argument("--stage-slack-abs", type=float, default=0.5)
    a = p.parse_args()

    reasons, result = [], {"mode": a.mode, "head": a.head, "base": a.base}
    if a.early_failure:
        reasons.append(a.early_failure)
    elif a.mode != "docs":
        result["tests"] = check_tests(a.dir, a.mode, reasons)
        if a.mode == "optimize":
            result["bench"] = check_bench(a.dir, a, reasons)
    result["pass"] = not reasons
    result["reasons"] = reasons
    with open(a.out, "w") as f:
        json.dump(result, f, indent=2)
    print(("PASS" if result["pass"] else "FAIL") + f" ({a.mode})")
    for r in reasons:
        print("  - " + r)
    return 0 if result["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
