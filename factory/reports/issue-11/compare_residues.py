#!/usr/bin/env python
"""
Issue #11: tabulate two run_residues.py results (current code vs candidate fix).

Usage: python compare_residues.py base.json fix.json --csv out.csv --md out.md
"""
import argparse
import csv
import json

import numpy as np


def _b_scale(conf, input_b):
    """Mean ratio of output B to input B over the atoms of one conformer."""
    r = [b / input_b[n] for n, b in zip(conf["names"], conf["b"])
         if input_b.get(n, 0) > 0]
    return float(np.mean(r))


def _rmsd(c1, c2):
    idx = {n: i for i, n in enumerate(c2["names"])}
    common = [n for n in c1["names"] if n in idx]
    a = np.array([c1["coor"][c1["names"].index(n)] for n in common])
    b = np.array([c2["coor"][idx[n]] for n in common])
    return float(np.sqrt(((a - b) ** 2).sum(axis=1).mean()))


def _summ(res):
    confs = sorted(res["conformers"], key=lambda c: -c["q"])
    return {
        "nconf": len(confs),
        "occ": "/".join(f"{c['q']:.2f}" for c in confs),
        "bscale": "/".join(f"{_b_scale(c, res['input_b']):.2f}" for c in confs),
        "miqp": " ".join(f"{v}/{n}" for n, v in res["miqp_in_valid"]),
        "seconds": res["seconds"],
        "confs": confs,
    }


def main():
    p = argparse.ArgumentParser()
    p.add_argument("base")
    p.add_argument("fix")
    p.add_argument("--csv")
    p.add_argument("--md")
    a = p.parse_args()
    base = json.load(open(a.base))
    fix = json.load(open(a.fix))
    header = ["residue", "nconf_current", "nconf_fix", "occ_current", "occ_fix",
              "b_scale_current", "b_scale_fix",
              "max_rmsd_fix_conf_to_nearest_current",
              "max_rmsd_current_conf_to_nearest_fix",
              "miqp_valid_over_in_current", "miqp_valid_over_in_fix",
              "seconds_current", "seconds_fix"]
    rows = []
    for key in base:
        b, f = _summ(base[key]), _summ(fix[key])
        d_fb = max(min(_rmsd(cf, cb) for cb in b["confs"]) for cf in f["confs"])
        d_bf = max(min(_rmsd(cb, cf) for cf in f["confs"]) for cb in b["confs"])
        rows.append([key, b["nconf"], f["nconf"], b["occ"], f["occ"],
                     b["bscale"], f["bscale"], f"{d_fb:.2f}", f"{d_bf:.2f}",
                     b["miqp"], f["miqp"],
                     f"{b['seconds']:.1f}", f"{f['seconds']:.1f}"])
    if a.csv:
        with open(a.csv, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(header)
            w.writerows(rows)
    lines = ["| " + " | ".join(header) + " |",
             "|" + "---|" * len(header)]
    lines += ["| " + " | ".join(str(x) for x in r) + " |" for r in rows]
    md = "\n".join(lines)
    if a.md:
        open(a.md, "w").write(md + "\n")
    print(md)


if __name__ == "__main__":
    main()
