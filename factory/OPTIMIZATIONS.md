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


## OPT-004: Bundle the remaining exact savings outside the QP/MIQP solvers
- **Status:** merged
- **Where:** src/qfit/qfit.py, `_UniqueCoordinateSet.add` (A);
  src/qfit/relabel.py, `Relabeller.SimulatedAnnealing` (B);
  src/qfit/samplers.py, `BackboneRotator.__call__`, called from
  `NullSpaceOptimizer.target_and_gradient` in src/qfit/backbone.py (C);
  src/qfit/xtal/legacy_transformer.py, `Transformer._coor_to_grid_coor`, and
  src/qfit/qfit.py, `_BaseQFit._convert` (D);
  src/qfit/structure/base_structure.py, `BaseStructure.set_crystal_symmetry`
  with src/qfit/xtal/spacegroups.py, `SpaceGroup.from_symbol` (E)
- **Evidence:** Scout 2026-12-14. Full benchmark without the profiler, with
  wall-clock timers around the functions named here: `residues` 481.9 s,
  `overhead` 3.5 s, `segment` 8.2 s, total 493.6 s, so the gate's 5% is 24.7 s.
  `solve_qp` (265.8 s) and `solve_miqp` (147.9 s) are 85.8% of `residues`;
  cProfile of `--stages residues` (498.9 s) puts 223.5 s inside OSQP's solve,
  24.0 s in its setup and 148.1 s inside SCIP. That time is solver iterations
  (a 2,583-variable QP from PHE69 runs 3,900 OSQP iterations at 6.5 ms plus
  three refactorizations of about 2 s), so it cannot be reduced without
  changing the iterates. What is left outside the solvers is spread over
  hot spots that are each below 5% of the total, which is why this entry is a
  bundle; every part is a separate, independent change:
  - A: `add` is still 15.9 s (130,401 calls; 16.7 s cumulative, 11.8 s own
    under cProfile), the largest non-solver item, 3.3% of `residues`. For
    TYR167 the 38,475 recorded calls take 5.11 s.
  - B: `SimulatedAnnealing` is 6.2 s of the 8.2 s `segment` stage (10 chains x
    10,000 steps; 11.1 s of 13.8 s under cProfile). The stitched benchmark
    model has 4 multiconformer residues out of 227, and a step only does
    something if one of its 5 random residues is multiconformer: 8,844
    shuffles in 100,000 steps, so over 90% of the steps copy the permutation,
    rebuild the clusters and recompute an unchanged energy.
  - C: `_sample_backbone` is 8.2 s (0.5-0.9 s for every residue), of which
    7.4 s is 70,610 `BackboneRotator.__call__` calls: each
    `target_and_gradient` (2,428 calls) runs the rotator 29 times for a
    central-difference gradient, and every run rebuilds all 13 rotation
    matrices (913,696 `Rz` calls) and re-rotates the whole segment although
    only one torsion differs from the previous run.
  - D: `_convert` is 17.9 s for 59,438 conformers. Under cProfile (20.2 s),
    `np.allclose(self.xmap.origin, 0)` inside `_coor_to_grid_coor` is 2.7 s
    (118,889 calls, once per mask and once per density of every conformer),
    and the boolean-mask extraction `density[mask]` is most of `_convert`'s
    2.5 s own time.
  - E: `_iter_chain_segments` is 3.9 s (0.35 s for every residue, rebuilding
    all residues and segments of the chain). Each of those objects runs
    `set_crystal_symmetry`, which builds a new `UnitCell` and looks the space
    group up in cctbx again: 36,795 `sgtbx...type()` calls, 1.8 s, in the
    `residues` profile, and 6,101 calls, 0.9 s, in a profile of
    `--stages overhead segment`.
- **Idea:** A: keep the accepted conformers in a dict keyed by the grid cell of
  their last atom (cell edge `cutoff * sqrt(natoms)` with the existing 1e-9
  margin and a little extra) and run the existing full-row RMSD expression
  only on the rows in the 27 cells around the candidate; rows elsewhere are
  exactly the ones the current first early-exit step discards. Keep the
  NaN/inf and differing-atom-count paths as they are. B: draw the 5 random
  residue indices as now, and if none of them is multiconformer go straight
  to the next step. C: inside one `target_and_gradient` call, cache the
  combined rotation matrix per (torsion index, exact torsion value) and the
  coordinates after each rotation, and restart from the last unchanged
  state. D: evaluate the origin test once per transformer, and extract masked
  values with precomputed flat indices. E: memoize `SpaceGroup.from_symbol`
  (or the `UnitCell` built per crystal symmetry) so sub-structures share it.
- **Expected gain:** A: 14-15 s on `residues` (a prototype replaying the
  recorded TYR167 calls took 0.41 s where the current code took 5.11 s).
  B: about 5.5 s on `segment`. C: about 4.5 s, D: about 3 s, E: 2-3 s on
  `residues` (E also about 0.5 s on `overhead` + `segment`). C, D and E are
  estimates from call counts, not prototypes. Together about 30 s, 6% of the
  total, which leaves little margin over the gate's 5%. If the margin is too
  thin, the two changes that were rejected only for being below 5% on their
  own, OPT-002 (gate: 10.45 s) and OPT-003 (gate: 13.43 s), can be added:
  the gate found both output-identical, their hot spots are still there
  (`_radial_density` 14.3 s, `get_problem_data` 13.1 s in this run), they
  touch code no part of this entry touches, and their Result notes describe
  the implementations. That is the only thing different from when they were
  rejected: they would land as part of a change that clears the threshold.
  With them the estimate is about 54 s, 11%. Parts A, C, D and E are per
  conformer or per residue and carry over to whole-protein runs. B does not
  carry over well: the share of skippable steps is `(1 - f)**5` for a
  fraction `f` of multiconformer residues, so it is 90% here but under 20%
  once a third of the residues are multiconformer.
- **Output risk:** A: the accept/reject decision is made by the unchanged
  expression on a subset of rows, and each row's RMSD does not depend on
  which other rows are evaluated; the prototype matched the current code on
  all 38,475 TYR167 calls (17,100 accepted, 0 mismatches). The cell edge must
  not be smaller than the bound, or a row within the cutoff could be missed.
  B: when no multiconformer residue is drawn, the trial permutation equals
  the current one, the recomputed energies are bit-identical, the step is
  accepted by the first half of the `or` (so `prng.uniform()` is not called)
  and nothing changes; the random stream stays the same as long as the
  `integers` call is still made every step. C: reuse is exact only if the
  cache key is the exact float (the loop's `+= delta`, `-= 2 * delta`,
  `+= delta` does not always restore a torsion bit for bit) and the cached
  matrix is the same `forward @ Rz(t) @ backward` product; any reordering of
  the arithmetic can move the L-BFGS-B path and with it every backbone
  conformer. D: the origin must really be constant for the transformer's
  lifetime, and `take` with flat indices returns the same values in the same
  order as boolean indexing. E: a shared `SpaceGroup`/`UnitCell` must not be
  mutated by any holder (`UnitCell.set_space_group` replaces, check that
  nothing edits `symop_list` in place). Drop any part that cannot be shown
  identical rather than weakening it.
- **Result:** Gate 2026-12-15, median of 3 runs, main -> branch:
  `residues` 486.01 s -> 451.88 s, `overhead` 3.66 s -> 3.59 s, `segment`
  7.76 s -> 2.37 s, total 497.43 s -> 459.10 s (7.7% faster, 1.08x). Output
  model identical; tests 250 passed, 0 failed. All five parts landed, plus
  the OPT-002 change (radial density tables in one array expression, kept
  per key), because one local run of A-E alone was 4.6% faster (495.66 s ->
  472.94 s), under the threshold. OPT-003 was not needed and is not included.
  As implemented: A falls back to the previous early-exit check for
  coordinates beyond 1e6 A, NaN/inf, or a cutoff with no usable cell size;
  B takes the long way when the energy is NaN (that step draws a uniform
  number); C keeps the state of the previous call in `BackboneRotator` and
  compares torsions bit for bit; D does not remember the origin test but
  replaces `np.allclose` by three scalar comparisons on every call; E shares
  one `SpaceGroup` per symbol (symmetry operations read-only) and still
  builds a `UnitCell` per structure, since unit cells are modified in place.
  PR #30.

## OPT-005: Solve the independent QP splits of solve_qp concurrently
- **Status:** merged
- **Where:** src/qfit/solvers.py, `CVXPYSolver.solve_qp`
- **Evidence:** Scout 2026-12-14 (second run of the day). `--stages residues`
  without the profiler, with wall-clock timers around the solver calls:
  398.4 s, of which `solve_qp` is 273.5 s (68.6%; 39 calls) and `solve_miqp`
  51.9 s. Six of the 39 calls take 266.4 s (61.8, 39.8, 40.6, 55.3, 32.8 and
  36.1 s): the two chi iterations of PHE69, TRP97 and TYR167, each with 8,550
  sampled conformers of which 5,166-5,168 are non-redundant. That is above
  `split_threshold=3000`, so `solve_qp` builds two interleaved problems of
  2,583-2,584 variables and solves them one after the other; neither uses
  anything from the other. cProfile of the same stage (412.8 s) has 230.4 s
  inside `osqp.solve` and 24.8 s inside `osqp.setup` for all 45 problems. All
  other QP calls have at most 1,026 variables, a single split, and take under
  2 s each.
- **Idea:** When there is more than one split, build every split's cvxpy
  problem and call `prob.get_problem_data(cp.OSQP)` in the main thread as
  now, run only `chain.solve_via_data(...)` for each split in its own thread
  (`ThreadPoolExecutor(max_workers=splits)`; osqp 1.1.3 releases the GIL while
  it solves), then call `prob.unpack_results(...)` and do the existing
  `_objective_value` / `_weights` updates in split order. A single split
  keeps the current code path.
- **Expected gain:** A prototype doing exactly this, run on TYR167, took
  20.5 s and 25.3 s for the two big calls where the current code took 32.5 s
  and 36.0 s in the same session (thread section 17.8 s and 22.6 s; the
  residue went from 90.1 s to 67.2 s). The same ratio on the six big calls is
  about 85 s; allowing for the slower split of each pair setting the pace,
  expect 65-85 s, 16-21% of `residues`. Nothing on `overhead` or `segment`.
  The gain needs a second idle core: `qfit_protein --nproc N` on an N-core
  machine already keeps every core busy with other residues, so there the
  gain shrinks towards zero (two threads then share one core while both big
  splits run). The benchmark runs residues serially, so it shows the full
  gain; this should be said in the pull request.
- **Output risk:** The problems, their data and the solver settings are the
  ones built today, each OSQP instance is separate and deterministic, and the
  results are applied in the same order, so the arithmetic is unchanged. In
  the prototype the SHA-256 of the returned weights and the objective value
  were equal to the serial run's for all 4 QP calls of TYR167 (2 of them
  split). Things that could break it: cvxpy's canonicalization is not
  documented as thread-safe, so only `solve_via_data` may run in the threads;
  `prob.solve()` picks its solver by default, so check that it is OSQP with
  the same options as the explicit `cp.OSQP` path (compare `data` from both
  for one problem); an exception or a non-optimal status in a thread must
  surface the way it does now. No change to tolerances, problem formulation
  or split rule.
- **Result:** Gate 2026-12-16, median of 3 runs, main -> branch:
  `residues` 453.69 s -> 377.46 s, `overhead` 4.05 s -> 3.88 s, `segment`
  2.38 s -> 2.35 s, total 460.18 s -> 383.69 s (16.6% faster, 1.20x). Output
  model identical; tests 270 passed, 0 failed (main: 258 passed). Implemented
  as described, except that `get_problem_data` is called with `solver=None`,
  the argument `prob.solve()` itself passes, so the solver choice and data
  are the default path's by construction. A single split still goes through
  `prob.solve()`. The benchmark runs residues serially on an otherwise idle
  machine; with `qfit_protein --nproc N` keeping every core busy, the gain
  shrinks towards zero. PR #33.

## OPT-006: Solve the MIQPs of the BIC threshold scan in worker processes
- **Status:** merged
- **Where:** src/qfit/qfit.py, `_BaseQFit._solve_miqp` (the `for threshold in
  loop_range` loop); src/qfit/solvers.py, `CVXPYSolver.solve_miqp`
- **Evidence:** Scout 2026-12-21. Full benchmark without the profiler, with
  wall-clock timers around the solver calls: `residues` 362.8 s, `overhead`
  3.5 s, `segment` 8.9 s, total 375.2 s, so the gate's 5% is 18.8 s.
  `solve_miqp` is 197.7 s in 183 calls: 191.8 s (52.9%) of `residues` and
  5.9 s (66%) of `segment`. cProfile of the same benchmark has 206.7 s of own
  time in cvxpy's `scip_conif._solve`, i.e. inside SCIP's `optimize()`; cvxpy's
  share of `solve_miqp` is about 2 s. The problems are tiny: after
  `find_redundant_conformers` they have 1 to 42 variables (the five B-factor
  copies made by `sample_b` come out as redundant every time, e.g. 55 models
  -> 11 variables), yet a single solve takes up to 10.5 s. 36 of the 39
  `_solve_miqp` calls scan the five thresholds 1.0, 0.5, 0.33, 0.25, 0.2 one
  after the other (21.4, 35.2, 51.1, 45.2 and 44.8 s in total per threshold;
  the last figure includes the three single-threshold solves of `segment`);
  the five solves share `quad_obj`/`lin_obj` and nothing else. Since OPT-005
  the MIQP is the largest item of the benchmark, ahead of the QP (139.5 s).
- **Idea:** Keep a small process pool (5 workers, created on first use, one
  per process) and send the five threshold problems of one `_solve_miqp` call
  to it together; each worker builds the same cvxpy problem from
  (`quad_obj`, `lin_obj`, threshold, cardinality) and returns `w.value` and
  `prob.value`; the BIC bookkeeping stays in the parent, in threshold order.
  Threads do not work here: pyscipopt 5.1.1 holds the GIL in `optimize()` (it
  has no `optimizeNogil`; a five-solve group took 26.1 s serially and 30.2 s
  in five threads). Fall back to the present loop when the process may not
  have children (`multiprocessing.current_process().daemon`, which is the case
  for the `ctx.Pool` workers of `qfit_protein --nproc N`) or when the pool
  cannot be started.
- **Expected gain:** A prototype replayed all 183 recorded problems: 198.4 s
  one after the other in one process, 94.2 s with each group of five sent to a
  `ProcessPoolExecutor(5)` (plus 1.3 s to start the pool, once), so about
  100 s, 27% of `residues`. `overhead` and `segment` do not change (the
  segment solves are single-threshold). As with OPT-005, the gain needs idle
  cores and the benchmark, which runs residues serially, shows all of it;
  `qfit_protein --nproc N` runs residues in daemonic pool workers, which
  cannot start the pool, so production runs with N > 1 gain nothing unless
  that pool is replaced too. Say so in the pull request.
- **Output risk:** Each worker solves exactly the problem `solve_miqp` builds
  today with the same SCIP defaults, and SCIP does not depend on what runs
  beside it: in the prototype the weights and the objective value of all 183
  pool solves were bit-identical to the benchmark's. (A second in-process
  replay matched for 182 of 183; one objective differed in the last digit, so
  SCIP through cvxpy is not perfectly reproducible from run to run on `main`
  either.) Things that could break it: the arrays must reach the worker
  unchanged (pickling float64 arrays is exact; do not send views with
  another dtype or memory order, because cvxpy's factorization of `P` could
  then differ); a `SolverError` in a worker must surface in the parent as it
  does now, since `QFitSegment.find_paths` catches it; `solver.weights` and
  `solver.objective_value` must end up as after the last threshold of the
  serial loop. Not part of this entry: an exact enumeration of the supports
  (at most 1/threshold conformers can be non-zero) solved the 168 recorded
  problems with up to 22 variables in 1.1 s instead of about 170 s, but its
  weights differ from SCIP's by up to 0.008 (SCIP's solutions are only that
  accurate; the enumeration's objective was lower every time), so it would
  change occupancies and is a question for the owner, not an optimization.
- **Result:** Gate 2026-12-22, median of 3 runs, main -> branch:
  `residues` 373.96 s -> 167.09 s, `overhead` 3.25 s -> 3.23 s, `segment`
  9.84 s -> 9.41 s, total 386.98 s -> 179.15 s (53.7% faster, 2.16x). Output
  model identical; tests 294 passed, 0 failed (main: 287 passed). Implemented
  as described: `CVXPYSolver.solve_miqp_thresholds` sends the thresholds of
  one scan to a `ProcessPoolExecutor(5)` with the `spawn` start method (the
  parent has the threads of `solve_qp`), a scan of one threshold and
  `solve_miqp` itself stay in the calling process, and a daemonic process, a
  pool that cannot start or a pool that breaks fall back to the serial loop.
  The gain (207 s on `residues`) is about twice the prototype's estimate of
  100 s; why the solves are that much faster in the workers than the replay
  predicted was not investigated. The benchmark runs residues serially on an
  otherwise idle machine; `qfit_protein --nproc N` with N > 1 runs residues
  in daemonic pool workers, which keep the serial loop and gain nothing.
  PR #38.

## OPT-007: Solve the QPs of both halves of an oversized conformer set at once
- **Status:** merged
- **Where:** src/qfit/qfit.py, `QFitRotamericResidue._sample_sidechain` (the
  `len(self._coor_set) > MAX_CONFORMERS` branch); src/qfit/solvers.py,
  `CVXPYSolver.solve_qp`
- **Evidence:** Scout 2026-12-21, same timed benchmark run as OPT-006
  (`residues` 362.8 s). `solve_qp` is 139.5 s in 42 calls, and six of them are
  132.9 s (36.6% of the stage): 32.8, 22.0, 21.3, 20.2, 19.0 and 17.6 s, the
  two halves of the 17,100 conformers that PHE69, TRP97 and TYR167 each
  generate once. `_sample_sidechain` cuts such a set in two sections of 8,550
  and runs `_convert`, `_solve_qp`, `_update_conformers` on section 1, then on
  section 2; the results are concatenated afterwards and neither section uses
  anything from the other. Inside each call `solve_qp` already runs its two
  interleaved splits (2,583-2,584 variables each) in two threads (OPT-005),
  so two OSQP solves run at a time, twice in a row.
- **Idea:** In the oversized branch, convert both sections first (keeping
  each section's target and models), build and canonicalize the four cvxpy
  problems in the main thread as `solve_qp` does now, run the four
  `chain.solve_via_data` calls in one thread pool, then unpack the results
  and do `_update_conformers` for section 1 and section 2 in the present
  order. The single-section path and the split rule stay as they are.
- **Expected gain:** A prototype on TYR167 replayed the residue's two big QP
  calls from their recorded `quad_obj`/`lin_obj`: 34.95 s one section after
  the other (the benchmark's own calls took 17.95 + 18.88 s), 25.24 s with
  all four splits in one pool, 9.7 s or 28% less. The same ratio on the six
  calls is about 37 s, 10% of `residues`; nothing on `overhead` or `segment`.
  It needs four idle cores instead of two, and the same remark as OPT-005
  applies to `qfit_protein --nproc N` on a busy machine. Peak memory rises,
  because the models (8,550 x about 1,700 float64, 116 MB), the Gram matrix
  (8,550 x 8,550, 585 MB) and `quad_obj` (213 MB) of both sections are alive
  together, about 0.9 GB more for such a residue; give that number in the
  pull request.
- **Output risk:** The four problems, their data and the solver settings are
  the ones built today and every OSQP instance is separate; in the prototype
  the weights of all four splits were bit-identical between the two orders
  and to the weights the benchmark computed. What could break it: `_convert`
  for section 2 now runs before section 1 is solved, so it must not read
  anything `_solve_qp`/`_update_conformers` of section 1 writes
  (`self._occupancies`, `self._coor_set`, `self._bs`), and each section's
  `_update_conformers` must see its own coordinates, B-factors and
  occupancies; `_save_intermediate` files (debug output) should keep their
  names and content. cvxpy's canonicalization stays in the main thread, as in
  OPT-005.
- **Result:** Gate 2026-12-23, median of 3 runs, main -> branch:
  `residues` 177.38 s -> 143.54 s, `overhead` 3.45 s -> 3.81 s, `segment`
  8.75 s -> 8.65 s, total 189.74 s -> 155.59 s (18.0% faster, 1.22x). Output
  model identical; tests 305 passed, 0 failed (main: 294 passed). Implemented
  as described: `_BaseQFit._qp_score_sections` converts both sections, then
  `CVXPYSolver.solve_qp_together` builds and canonicalizes the problems of
  all solvers in the calling thread and runs every split in one thread pool
  (`solve_qp` is that call with one solver); each section is then filtered
  and saved in the previous order. Peak memory for such a residue rises by
  about 0.9 GB (estimate of the entry, not measured by the gate). PR #39.

## OPT-008: Do not start a manager process for the log queue when it is not needed
- **Status:** rejected
- **Where:** src/qfit/command_line/qfit_protein.py,
  `QFitProtein._run_qfit_residue_parallel` (`mgr = mp.Manager()`)
- **Evidence:** Scout 2026-12-21. `--stages overhead` without the profiler,
  with a timer around the call: `mp.Manager()` takes 2.15 s and 2.13 s of an
  `overhead` stage of 3.39 s and 3.33 s (63%). On macOS the manager is a
  spawned process that imports the main module again (qfit, cctbx, cvxpy)
  before it answers; under cProfile, where the main module is the profiler,
  the same stage took 1.35 s. The manager only provides the queue that
  carries log records from pool workers to the `QueueListener` thread; the
  benchmark's stage has every residue checkpointed, so nothing is sampled
  and no worker exists.
- **Idea:** Use a plain `queue.Queue()` for the listener when no pool is
  going to be started (`nproc == 1`, or no residues left to sample) and
  create the manager only on the `nproc > 1` path that hands the queue to
  pool workers.
- **Expected gain:** About 2.1 s, 60% of `overhead`, on macOS (less where the
  default start method is fork). That is 0.6% of the benchmark total, far
  below the gate's 5%, so on its own this will be rejected: try it together
  with OPT-006 or OPT-007, whichever is taken first; it touches code neither
  of them touches. Applies to every `qfit_protein` run with `--nproc 1` and
  to restarts where all residues are already done.
- **Output risk:** Only the transport of log records changes; the model does
  not depend on it. `QueueListener` needs `get`/`put_nowait` semantics, which
  `queue.Queue` has; `poolworker_setup_logging(logqueue)` is also called in
  the main process on the `nproc == 1` path and must keep working with the
  plain queue (check that log lines are neither lost nor duplicated).
- **Result:** Rejected. Gate 2026-12-24, median of 3 runs, main -> branch:
  `residues` 140.85 s -> 139.66 s, `overhead` 3.09 s -> 1.10 s (64% faster),
  `segment` 9.08 s -> 9.35 s, total 152.78 s -> 150.16 s (1.7% faster), below
  the required 5%. Output identical; tests 312 passed, 0 failed on the branch
  (305 on main, plus the 7 new ones). The change does what was expected (a
  `queue.Queue` and no pool unless `nproc > 1` and there are residues to
  sample; the manager only on that path), but `overhead` is 2% of the
  benchmark, so it cannot pass on its own, and OPT-006 and OPT-007 were
  merged before it could ride along. Worth folding into a larger change to
  `_run_qfit_residue_parallel`; keep a reference to the manager for as long
  as its queue is in use.

## OPT-009: Solve the QP splits of an oversized conformer set in worker processes, each section as soon as it is converted
- **Status:** merged
- **Where:** src/qfit/qfit.py, `_BaseQFit._qp_score_sections`; src/qfit/solvers.py,
  `CVXPYSolver.solve_qp_together` (and the worker pool that
  `solve_miqp_thresholds` already uses, `_get_miqp_pool`)
- **Evidence:** Scout 2026-12-28. Full benchmark without the profiler, with
  wall-clock timers around the steps: `residues` 297.95 s, `overhead` 3.60 s,
  `segment` 7.69 s, total 309.2 s (a run without the timers: 299.37 / 4.20 /
  7.96 s), so the gate's 5% is about 15.5 s. The machine was not idle (load
  average about 5 from other processes throughout), so read every figure here
  as approximate. Where the `residues` stage goes now: the MIQP threshold
  scans 164.4 s (55%, 36 scans), the three `_qp_score_sections` calls of
  PHE69, TRP97 and TYR167 109.5 s (37%), everything else about 24 s
  (`_convert` outside those calls, the 33 single-split QPs 6.2 s, backbone
  sampling 4.1 s, the sampling loops). cProfile of `--stages residues` agrees:
  164.4 s waiting for the MIQP workers, 136.0 s in `solve_qp_together`.
  The MIQP scans have nothing exact left: six scans are 142.2 s (75 to 210
  variables, now that the five B-factor copies of `sample_b` differ), and a
  replay of four of them in the pool showed each scan waiting for one
  single-core SCIP solve (e.g. 0.46, 1.81, 12.7, 33.8 and 19.1 s for the five
  thresholds of a 90-variable problem; CPU time equal to wall time, the same
  on a second replay).
  The QP step does have slack. A timeline of `_qp_score_sections` for TYR167
  (34.0 s; `time.perf_counter` and `time.thread_time` around each call):
  `_convert` of section 1 and of section 2, 1.97 s each; `compute_quadratic_coeffs`
  0.9 s each; four `get_problem_data` calls one after the other, 3.6 s; then
  the four threads. `osqp.setup` of the four splits ended 1.9, 4.0, 7.1 and
  10.8 s after the threads started, with 1.9, 2.2, 3.3 and 3.8 s of CPU time
  each: the setups hold the GIL and run one after the other, only
  `osqp.solve` (12.3 to 15.6 s of CPU each) runs side by side, and the last
  solve, which decides when the step ends, starts 10.8 s late. During all of
  the 9.4 s before the threads start, and while the parent waits for them, the
  five MIQP worker processes are idle.
- **Idea:** For the oversized branch, give each split to a worker process
  instead of a thread, and do it per section: convert section 1, compute its
  `quad_obj`/`lin_obj`, submit its two splits (the sliced `P`, `q`) to the
  pool, then convert section 2 and submit its two splits, then collect the
  four results in the present order and continue as now (`_set_qp_solution`,
  `_update_conformers`, `_save_intermediate` for section 1, then section 2).
  A worker builds the problem `_build_qp_problems` builds and calls
  `prob.solve()`, so canonicalization and OSQP's setup also run in parallel.
  When the process has no pool (daemonic pool workers of `qfit_protein
  --nproc N`, or a pool that cannot start) keep today's thread path. The
  single-split QPs stay where they are (0.7 to 1.2 s each for 855 to 1,026
  conformers, less than the cost of shipping them is worth).
- **Expected gain:** Prototype on the two recorded `quad_obj`/`lin_obj` pairs of
  TYR167, same session: today's way (canonicalize in the parent, four
  threads) 25.3 s and 28.2 s; four worker processes given all four splits at
  once 23.1 s and 21.7 s; staggered as described, with a stand-in for the
  parent's work on each section (2 s of single-thread work and an
  8,550 x 8,550 Gram matrix, 2.5 to 2.6 s per section) 25.9 s and 24.9 s for
  the whole step, against the 34.0 s `_qp_score_sections` takes now. That is
  about 8 s for TYR167; if PHE69 and TRP97 gain in proportion, about 25 s of
  the 109.5 s, 8% of `residues` and of the total. The stand-in is the weak
  point of the estimate (the real `_convert` is 1.97 s and the real
  coefficients 0.9 s per section). Nothing on `overhead` or `segment`. As with
  OPT-005 to OPT-007 the gain needs idle cores and does not reach
  `qfit_protein --nproc N` with N > 1. If the measured gain comes out close to
  the 5% line, OPT-010 below and the change of OPT-008 (rejected only for
  being 1.7% on its own; the gate found it output-identical, and its Result
  describes the implementation) touch other code and can go into the same
  pull request: about 3.7 s and 2.0 s more.
- **Output risk:** Each worker solves the problem that is solved today with
  cvxpy's defaults. In the prototype the weights of all four splits were
  bit-identical between threads and processes (two runs), and the interleaved
  weights of both sections were equal to the ones the benchmark itself
  computed in all four runs with processes. What differed is `prob.value`, in the last digits: it
  is the objective re-evaluated at the solution (see OPT-003), and a pickled
  `P[split::splits, split::splits]` is a contiguous copy where the parent has
  a strided view, so the products are summed in another order. No caller
  uses the value `_solve_qp` returns or the QP's `objective_value`, but
  `_set_qp_solution` stores it; to keep it identical too, evaluate it in the
  parent as now (set the variable's value from the worker's weights and take
  `prob.objective.value`) or check that nothing reads it and say so in the
  pull request. Other points: an error or a non-optimal status in a worker
  must surface as it does now; section 2 must be converted without reading
  anything that section 1's solution writes (already true since OPT-007);
  memory: each split's `P` (2,583 x 2,583, 53 MB) is pickled to a worker and
  canonicalized there, so the parent's peak does not rise but four workers
  hold a few hundred MB each while they solve.
- **Result:** Gate 2026-12-29, median of 3 runs, main -> branch:
  `residues` 302.83 s -> 281.08 s, `overhead` 3.37 s -> 3.68 s, `segment`
  7.24 s -> 7.21 s, total 313.61 s -> 292.01 s (6.9% faster, 1.07x). Output
  model identical. `CVXPYSolver.start_qp` submits the splits of a section to
  the MIQP pool right after its `_convert`, `finish_qp` collects them; the
  objective value is evaluated in the parent on the strided views, so it is
  bit-identical too. A single split, a process without a pool and a pool
  that breaks keep the thread path. OPT-010 and the change of OPT-008 were
  not needed to pass and are not included. PR #47.

## OPT-010: Solve the single MIQPs of the parent process in a pool worker
- **Status:** rejected
- **Where:** src/qfit/solvers.py, `CVXPYSolver.solve_miqp` (reached from
  `QFitSegment.find_paths` through `_BaseQFit._solve_miqp` with
  `do_BIC_selection=False`); cause in src/qfit/command_line/qfit_protein.py,
  `os.environ["OMP_NUM_THREADS"] = "1"` (line 29, after the imports)
- **Evidence:** Scout 2026-12-28, same timed benchmark run as OPT-009. The
  `segment` stage is 7.69 s, of which 4.49 s (58%) is four `solve_miqp` calls
  with 17, 7, 1 and 11 variables: 1.53, 0.92, 0.63 and 1.41 s. Problems of
  that size take 0.01 to 0.2 s in the pool workers of the threshold scan.
  The difference is the OpenMP thread count. `qfit_protein.py` sets
  `OMP_NUM_THREADS=1` after numpy, scipy and cctbx are imported, which is
  too late for the process itself (its OpenMP runtime is already running
  with all cores) but is inherited by every spawned worker. Replays of
  recorded problems: a 20-variable MIQP takes 2.4 to 2.5 s in a process with
  the default thread count (1.1 s of CPU, the rest waiting) and 0.19 s with
  one thread; a 70-variable one 11.8 to 12.3 s against 2.3 s; with
  `qfit_protein` imported first, as the benchmark does, the parent still
  takes 2.46 s and 12.3 s while its workers take 0.23 s and 2.3 s. With
  `OMP_NUM_THREADS=1` exported before Python starts, the same four solves of
  the benchmark take 0.77 s and `segment` 3.85 s. Exporting it for the whole
  process is not the fix, though: the parent's BLAS then has one thread too
  and the Gram matrices get slower (`_gram_matrix` 3.0 s -> 16.4 s,
  `residues` 297.95 s -> 308.70 s in that run). `threadpoolctl` is not
  installed in the environment.
- **Idea:** When the process has a pool (`_get_miqp_pool()`), let
  `solve_miqp` submit its one problem to it and wait for the result, as
  `solve_miqp_thresholds` does for a scan; otherwise solve in the calling
  process as now. The pool's workers get the thread setting from the
  environment they are started with.
- **Expected gain:** About 3.7 s of the 7.7 s `segment` stage (48%) on the
  benchmark, which is 1.2% of the total: below the gate's 5% on its own, so
  do it in the same pull request as OPT-009 (both are in `solvers.py` and use
  the same pool). The benchmark understates it, because its stitched model
  has four multiconformer residues: `--stages overhead segment
  --checkpoints-from example/qfit_protein_example/multiconformer_model2.pdb`
  (a whole multiconformer model, `segment` 22.31 s) has 16 such solves with 2
  to 17 variables taking 9.07 s in the parent, and the same 16 problems took
  0.61 s through one pool worker, submit and result included. In the
  benchmark the pool already exists when `segment` runs; a `qfit_protein` run
  whose parent has not started one pays about 1.3 s once (OPT-006) to start
  it, which a run with few segment solves does not earn back: start the pool
  for this only when it is already there, or accept that cost knowingly.
- **Output risk:** The problem, SCIP and its settings are the same; only the
  process and its thread count change. The weights were bit-identical
  between the parent and a worker for all 16 recorded segment problems, and
  between a default-thread process and single-thread workers for the 5
  thresholds of 4 replayed scans (5, 20, 25 and 70
  variables); `prob.value` was not compared bit for bit
  and should be. A `SolverError` raised in the worker must reach
  `QFitSegment.find_paths`, which catches it, as it does now, and a broken
  pool must fall back to the in-process solve. `solver.weights` and
  `solver.objective_value` must be set by `_set_miqp_solution` exactly as
  after an in-process solve.
- **Result:** Rejected. Gate 2026-12-30, median of 3 runs, main -> branch:
  `residues` 281.43 s -> 282.49 s, `overhead` 3.66 s -> 3.83 s, `segment`
  7.73 s -> 3.51 s (55% faster), total 292.74 s -> 289.97 s (0.9% faster),
  below the required 5%. Output identical; tests 354 passed, 0 failed on the
  branch (347 on main, plus the 7 new ones). The change does what was
  expected: `CVXPYSolver.solve_miqp` submitted its problem to the MIQP pool
  when the process already had one (`_miqp_pool` set and `_miqp_pool_pid`
  equal to `os.getpid()`; no pool was started for it) and took the result,
  falling back to the in-process solve after discarding a broken pool; the
  weights and `prob.value` from a worker were bit-identical to the
  in-process ones in the unit test (1, 7 and 17 variables, with threshold,
  cardinality, both and neither). But `segment` is 2.6% of the benchmark, so
  the idea cannot pass on its own, and OPT-009 was merged before it could
  ride along. Worth folding into a larger change to `solvers.py`. PR #48.
