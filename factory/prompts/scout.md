# Job: scout for optimization opportunities

Find places where qFit could be made faster or use less memory **without
changing its output**, and record them in `factory/OPTIMIZATIONS.md`. You do
not implement anything in this job.

1. Read `factory/OPTIMIZATIONS.md` in full. Entries with any status (open,
   merged, rejected) are already known; do not add them again. A rejected idea
   may be re-added only if you have new evidence, and the entry must say what
   is different this time.
2. Measure before you read. Build the worktree, then profile
   `scripts/benchmarks/bench_qfit_protein.py` (for example with `cProfile`,
   sorted by cumulative time, one stage at a time using `--stages`). The gate
   judges optimizations on this benchmark's `residues`, `overhead` and
   `segment` stages, so opportunities that show up here come first.
3. Read the hot paths the profile points to. Likely places: `src/qfit/qfit.py`,
   `src/qfit/samplers.py`, `src/qfit/solvers.py`, `src/qfit/structure/`,
   `src/qfit/xtal/`, `src/_extensions.c`. Look for repeated work inside loops,
   per-residue costs that scale with protein size, Python loops over atoms that
   could be vectorized, redundant copies, and repeated file or map parsing.
4. Append at most 5 new entries, best expected payoff first, using the entry
   format described at the top of the backlog. Each needs evidence from the
   profile (how many seconds, what share of which stage). Leave out anything
   you cannot tie to a measurement, and anything that would change results
   (different sampling, tolerances, solver settings).
5. If you found nothing worth adding, change nothing and say so.
6. Otherwise commit, push the branch, open a pull request titled
   `factory: backlog update <date>`, request the gate in `docs` mode, and when it has passed
   merge with `$FACTORY_MERGE`.
