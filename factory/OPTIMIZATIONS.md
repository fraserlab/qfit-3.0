# Optimization backlog

Maintained by the software factory (see `factory/README.md`). The scout job
appends entries; the optimize job takes the first entry whose status is `open`,
tries it in its own worktree, and records the outcome here.

An optimization is merged only if the gate (`factory/bin/gate.sh`) shows that
tests still pass, `scripts/benchmarks/bench_qfit_protein.py` is at least 5%
faster than `main` (median of 3 runs), and the benchmark's output model is
identical to `main`'s.

## Entry format

Entries are numbered in the order they are added and never renumbered. The
status line must be written exactly as shown, because the job runner parses it.

```
## OPT-007: Short description of the idea
- **Status:** open            (open | merged | rejected)
- **Where:** path/to/file.py, function or class
- **Evidence:** what the profile showed (seconds, share of which stage)
- **Idea:** what to change, in a sentence or two
- **Expected gain:** rough estimate, and which benchmark stage it should move
- **Output risk:** why results should stay identical, and what could break that
- **Result:** filled in when tried: median seconds before -> after per stage,
  speedup, PR number; or the reason it was rejected
```

## Entries


## OPT-001: Early-exit duplicate check in _UniqueCoordinateSet.add
- **Status:** merged
- **Where:** src/qfit/qfit.py, `_UniqueCoordinateSet.add` (called from `QFitRotamericResidue._sample_sidechain`)
- **Evidence:** Scout 2026-12-10, cProfile of `--stages residues` (479.2 s under
  the profiler): `add` is 84.9 s cumulative, 70.6 s own time, 130,401 calls =
  17.7% of the stage, second only to the OSQP solver. Without the profiler,
  PHE69 alone spends 22.4 s of 131.9 s in `add` (38,502 calls, 17,127 accepted,
  329 million stored-conformer comparisons); TYR167 + TRP97 spend 63.2 s in it.
  Every call subtracts the candidate from all accepted conformers over all
  atoms (`self._stacked[:n] - coor`, n up to 17,100) before reducing.
- **Idea:** Accumulate the squared deviation one atom at a time, side-chain tip
  first, and drop stored conformers from the candidate set as soon as their
  partial sum already exceeds `cutoff**2 * natoms` (a partial sum of
  non-negative terms is a lower bound on the full sum). Only the few survivors
  get the existing full-row RMSD expression, which makes the final decision.
- **Expected gain:** A Python prototype run side by side with the current code
  on TYR167 + TRP97 took 19.1 s where the current check took 63.2 s (3.3x), so
  roughly 12-15% of the `residues` stage; a C helper in `_extensions.c` could
  take most of the remainder. No effect on `overhead` or `segment`.
- **Output risk:** Accept/reject decisions must not change, since they decide
  which conformers reach the QP. The prototype matched the current code on all
  72,801 calls for TYR167 + TRP97 (0 mismatches; 38,481 rows needed the full
  check). Keep a small relative margin on the lower bound (prototype used
  1e-9) and make the final comparison with the unchanged
  `sqrt(sum / natoms) >= cutoff` expression, so rounding in the partial sums
  cannot flip a borderline case. The fallback path for differing atom counts
  must stay.
- **Result:** Gate 2026-12-10, median of 3 runs, main -> branch:
  `residues` 478.08 s -> 396.77 s, `overhead` 4.00 s -> 3.79 s, `segment`
  8.31 s -> 7.95 s, total 490.39 s -> 408.44 s (16.7% faster, 1.20x). Output
  model identical. Pure Python (no C helper). Coordinates containing NaN/inf
  take the old full check, because dropping rows early would otherwise change
  how they are rejected. PR #4.

## OPT-002: Compute radial density tables without a Python loop per radius
- **Status:** rejected
- **Where:** src/qfit/xtal/legacy_transformer.py, `_radial_density` and `initialize`
  (reached from `_BaseQFit._subtract_transformer` in src/qfit/qfit.py)
- **Evidence:** Scout 2026-12-10. Constructing `QFitRotamericResidue` for the 11
  benchmark residues takes 15.95 s without the profiler, of which 15.30 s is
  `_radial_density` (1,630 calls, 9.4 ms each: one `scipy.integrate.fixed_quad`
  call per radius, 653,630 in total). That is about 3% of the `residues` stage
  but a fixed ~1.4 s per residue, i.e. 10-25% of each of the eight
  non-aromatic residues (3.5-17 s each). Only 764 of the 1,630
  (element, B-factor, smin, smax, rmax, rstep, em) keys are distinct, because
  neighbouring residues subtract density for the same surrounding atoms.
- **Idea:** Evaluate the 50-node Gauss-Legendre rule for all radii of an atom
  in one array expression (nodes x radii) instead of one `fixed_quad` call per
  radius, and/or memoize the table per key in a module-level dict so repeated
  atoms are free within a worker process.
- **Expected gain:** About 15 s -> under 1 s on the `residues` stage (~3%).
  On its own this is below the gate's 5% threshold on the benchmark total, so
  expect a gate rejection unless it lands together with something else; the
  gain for whole-protein runs, where most residues are small, is larger than
  the benchmark shows.
- **Output risk:** Memoization returns the very same numbers, so it is exact as
  long as the key includes every input of the integrand. The vectorized form
  must use the same nodes, weights and operation order per element (including
  the `r > 1e-4` Taylor branch) and should be checked for bitwise equality
  against the current tables; summation order inside `np.sum` is the thing
  that could differ.
- **Result:** Rejected. Gate 2026-12-11, median of 3 runs, main -> branch:
  `residues` 402.82 s -> 392.06 s, `overhead` 4.05 s -> 4.13 s, `segment`
  8.08 s -> 8.08 s, total 414.96 s -> 404.51 s (2.5% faster), below the
  required 5%. Both the vectorized 50-node rule and the per-key memoization
  were implemented (9.4 ms -> 0.31 ms per table), the output model was
  identical and tests passed (198 passed, 0 failed), so the change is correct
  but, as predicted, removes only the ~10-15 s this hot spot costs on the
  benchmark; nothing more can be gained within the idea. Code not merged.

## OPT-003: Hand the conformer QP to OSQP without rebuilding it through cvxpy
- **Status:** rejected
- **Where:** src/qfit/solvers.py, `solve_qp`
- **Evidence:** Scout 2026-12-10, cProfile of `--stages residues`: of the 45
  QP solves, cvxpy's canonicalization costs 9.4 s in
  `qp_matrix_stuffing.stuffed_objective` (dense 2,600 x 2,600 Gram matrix ->
  sparse, including 5.8 s in `csr_sort_indices`), inside 14.0 s of
  `get_problem_data` for all 225 problems. Without the profiler, PHE69 spends
  92.1 s in `prob.solve()` for its QPs while OSQP itself reports 88.2 s
  (setup 7.7 s + solve 80.4 s), leaving 3.9 s of wrapper cost per aromatic
  residue.
- **Idea:** Build the upper-triangular CSC `P`, `q`, `A`, `l`, `u` directly from
  `quad_obj`/`lin_obj` and call `osqp.OSQP().setup/solve` with the settings
  cvxpy passes today (eps_abs = eps_rel = 1e-5, max_iter = 10000, polishing
  on), skipping the cvxpy expression tree for this fixed problem shape.
- **Expected gain:** About 4 s per aromatic residue, ~12 s or 2.5-3% of the
  `residues` stage. Below the gate's 5% threshold on its own. The OSQP
  iterations themselves (about 60% of the stage) are not touched: any
  reformulation of the problem would change the iterates and so the output.
- **Output risk:** OSQP's result depends on the exact matrices, constraint row
  order and settings. The replacement has to reproduce what cvxpy sends (dump
  one problem with `prob.get_problem_data("OSQP")` and compare arrays
  bit for bit) and the same weight/objective post-processing; a different row
  order or scaling changes the ADMM iterates and can change which conformers
  survive.
- **Result:** Rejected. Gate 2026-12-12, median of 3 runs, main -> branch:
  `residues` 489.60 s -> 476.01 s, `overhead` 3.33 s -> 4.07 s, `segment`
  7.89 s -> 7.91 s, total 500.73 s -> 487.30 s (2.7% faster), below the
  required 5%; the gate also flagged `overhead` as slower (branch runs 3.34,
  4.07 and 6.83 s; that stage does not solve QPs). `solve_qp` built the
  upper-triangular CSC `P`, `q`, `A`, `l`, `u` itself and called
  `osqp.OSQP().setup/solve` with cvxpy's settings, falling back to cvxpy when
  OSQP did not report "solved"; arrays, weights and objective matched cvxpy
  bit for bit, the output model was identical and tests passed (220 passed,
  0 failed). Note for anyone retrying: `prob.value` is not OSQP's `obj_val`
  but the objective re-evaluated at the solution. As predicted, the change
  removes only the ~13 s of wrapper cost; the OSQP iterations are untouched,
  so nothing more can be gained within the idea. Code not merged.

