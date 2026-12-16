"""solve_qp with several splits must give what solving them one by one gave."""

import threading

import cvxpy as cp
import numpy as np
import pytest

from qfit.solvers import CVXPYSolver


def _reference_solve_qp(solver, split_threshold):
    """Previous CVXPYSolver.solve_qp (one prob.solve() per split, in order)."""
    solver.compute_quadratic_coeffs()
    valid_conformers = len(solver.valid_indices)
    solver._weights = np.zeros(valid_conformers)
    splits = valid_conformers // split_threshold + 1
    for split in range(splits):
        P = solver.quad_obj[split::splits, split::splits]
        q = solver.lin_obj[split::splits]
        m = len(P)
        w = cp.Variable(m)
        objective = cp.Minimize(0.5 * cp.quad_form(w, cp.psd_wrap(P)) + q.T @ w)
        constraints = [w >= np.zeros(m), np.ones(m).T @ w <= 1]
        prob = cp.Problem(objective, constraints)
        prob.solve()
        solver._objective_value += 2 * prob.value + solver.target.T @ solver.target
        solver._objective_value /= splits
        solver._weights[split::splits] = w.value / splits
    solver.construct_weights()


def _problem(n, nvoxels=400, seed=0):
    rng = np.random.default_rng(seed)
    models = rng.random((n, nvoxels))
    models[n // 2] = models[1]  # one redundant conformer
    true_weights = np.zeros(n)
    true_weights[rng.choice(n, 4, replace=False)] = [0.4, 0.3, 0.2, 0.1]
    target = true_weights @ models + rng.normal(0, 0.01, nvoxels)
    return target, models


@pytest.mark.parametrize(
    "n,split_threshold,splits",
    [(61, 3000, 1), (61, 60, 2), (61, 35, 2), (61, 25, 3), (90, 20, 5)],
)
@pytest.mark.parametrize("seed", [0, 1])
def test_solve_qp_matches_serial_reference(n, split_threshold, splits, seed):
    target, models = _problem(n, seed=seed)
    assert (n - 1) // split_threshold + 1 == splits

    expected = CVXPYSolver(target, models)
    _reference_solve_qp(expected, split_threshold)

    solver = CVXPYSolver(target, models)
    solver.solve_qp(split_threshold=split_threshold)

    assert solver.valid_indices == expected.valid_indices
    assert np.array_equal(solver.weights, expected.weights)
    assert solver.objective_value == expected.objective_value
    assert solver.weights[n // 2] == 0
    assert solver.weights.sum() > 0


def test_only_the_solver_runs_outside_the_calling_thread(monkeypatch):
    """Canonicalization and unpacking stay in the caller's thread."""
    target, models = _problem(61)
    seen = {"compile": set(), "unpack": set(), "solve": set()}

    def record(cls, name, key):
        original = getattr(cls, name)

        def wrapper(self, *args, **kwargs):
            seen[key].add(threading.get_ident())
            return original(self, *args, **kwargs)

        monkeypatch.setattr(cls, name, wrapper)

    from cvxpy.reductions.solvers.solving_chain import SolvingChain

    record(cp.Problem, "get_problem_data", "compile")
    record(cp.Problem, "unpack_results", "unpack")
    record(SolvingChain, "solve_via_data", "solve")

    CVXPYSolver(target, models).solve_qp(split_threshold=25)

    main = {threading.get_ident()}
    assert seen["compile"] == main
    assert seen["unpack"] == main
    assert seen["solve"] and not seen["solve"] & main


def test_solver_failure_in_a_split_is_raised(monkeypatch):
    target, models = _problem(61)
    from cvxpy.reductions.solvers.solving_chain import SolvingChain

    def fail(self, *args, **kwargs):
        raise cp.error.SolverError("boom")

    monkeypatch.setattr(SolvingChain, "solve_via_data", fail)
    with pytest.raises(cp.error.SolverError, match="boom"):
        CVXPYSolver(target, models).solve_qp(split_threshold=25)
