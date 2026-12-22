"""The threshold scan in worker processes must give what the loop over
solve_miqp() gave."""

import multiprocessing
import os

import cvxpy as cp
import numpy as np
import pytest

from qfit import solvers
from qfit.solvers import CVXPYSolver

THRESHOLDS = [1.0, 0.5, 0.33, 0.25, 0.2]


def _reference_solve_miqp(solver, threshold=0, cardinality=0):
    """Previous CVXPYSolver.solve_miqp."""
    if solver.quad_obj is None or solver.lin_obj is None:
        solver.compute_quadratic_coeffs()

    m = len(solver.valid_indices)
    P = solver.quad_obj
    q = solver.lin_obj

    w = cp.Variable(m)
    z = cp.Variable(m, boolean=True)
    objective = cp.Minimize(0.5 * cp.quad_form(w, cp.psd_wrap(P)) + q.T @ w)
    constraints = [np.ones(m).T @ w <= 1]
    if threshold:
        constraints += [w - z <= 0, w >= threshold * z]
    if cardinality:
        constraints += [w - z <= 0, np.ones(m).T @ z <= cardinality]
    prob = cp.Problem(objective, constraints)
    prob.solve(solver="SCIP")
    solver.objective_value = prob.value
    solver._objective_value = 2 * prob.value + solver.target.T @ solver.target
    solver._weights = w.value
    solver.construct_weights()


def _reference_scan(solver, thresholds):
    """Previous loop of _BaseQFit._solve_miqp: what it kept per threshold."""
    solver.compute_quadratic_coeffs()
    solutions = []
    for threshold in thresholds:
        _reference_solve_miqp(solver, cardinality=None, threshold=threshold)
        solutions.append((solver.weights.copy(), solver.objective_value.copy()))
    return solutions


def _problem(n, nvoxels=300, seed=0):
    rng = np.random.default_rng(seed)
    models = rng.random((n, nvoxels))
    models[n // 2] = models[1]  # one redundant conformer
    true_weights = np.zeros(n)
    true_weights[rng.choice(n, 4, replace=False)] = [0.4, 0.3, 0.2, 0.1]
    target = true_weights @ models + rng.normal(0, 0.01, nvoxels)
    return target, models


def _assert_same(solver, solutions, expected, expected_solutions):
    assert len(solutions) == len(expected_solutions)
    for (weights, value), (ref_weights, ref_value) in zip(solutions, expected_solutions):
        assert np.array_equal(weights, ref_weights)
        assert value == ref_value
    # the solver is left as after the last threshold of the loop
    assert solver.valid_indices == expected.valid_indices
    assert np.array_equal(solver.weights, expected.weights)
    assert np.array_equal(solver._weights, expected._weights)
    assert solver.objective_value == expected.objective_value
    assert solver._objective_value == expected._objective_value


@pytest.fixture
def fresh_pool():
    """Each test starts without a pool and leaves none behind."""
    solvers._discard_miqp_pool()
    solvers._miqp_pool_pid = None
    yield
    solvers._discard_miqp_pool()
    solvers._miqp_pool_pid = None


@pytest.mark.parametrize("n,seed", [(8, 0), (20, 2)])
def test_scan_in_worker_processes_matches_serial_reference(fresh_pool, n, seed):
    target, models = _problem(n, seed=seed)
    expected = CVXPYSolver(target, models)
    expected_solutions = _reference_scan(expected, THRESHOLDS)

    solver = CVXPYSolver(target, models)
    solutions = solver.solve_miqp_thresholds(THRESHOLDS)

    # the problems were solved in other processes
    assert solvers._miqp_pool is not None
    assert solvers._miqp_pool_pid == os.getpid()
    _assert_same(solver, solutions, expected, expected_solutions)
    assert solver.weights[n // 2] == 0
    assert solutions[0][0].sum() > 0

    # the pool is kept for the next scan
    pool = solvers._miqp_pool
    again = CVXPYSolver(target, models)
    _assert_same(again, again.solve_miqp_thresholds(THRESHOLDS), expected, expected_solutions)
    assert solvers._miqp_pool is pool


def test_solve_miqp_matches_reference():
    target, models = _problem(12, seed=3)
    for kwargs in (
        {"threshold": 0.2},
        {"cardinality": 2},
        {"threshold": 0.3, "cardinality": 2},
        {},
    ):
        expected = CVXPYSolver(target, models)
        _reference_solve_miqp(expected, **kwargs)
        solver = CVXPYSolver(target, models)
        solver.solve_miqp(**kwargs)
        assert np.array_equal(solver.weights, expected.weights)
        assert solver.objective_value == expected.objective_value


def test_daemonic_process_scans_serially(fresh_pool, monkeypatch):
    """qfit_protein --nproc N runs residues in daemonic workers: no children."""
    monkeypatch.setattr(multiprocessing.current_process(), "_config", {"daemon": True})
    assert multiprocessing.current_process().daemon

    def no_pool(*args, **kwargs):
        raise AssertionError("a daemonic process must not start a pool")

    monkeypatch.setattr(solvers, "ProcessPoolExecutor", no_pool)
    target, models = _problem(8)
    expected = CVXPYSolver(target, models)
    expected_solutions = _reference_scan(expected, [0.5, 0.2])
    solver = CVXPYSolver(target, models)
    solutions = solver.solve_miqp_thresholds([0.5, 0.2])
    assert solvers._miqp_pool is None
    _assert_same(solver, solutions, expected, expected_solutions)


def test_pool_that_cannot_start_scans_serially(fresh_pool, monkeypatch):
    calls = []

    def broken(*args, **kwargs):
        calls.append(1)
        raise OSError("no processes")

    monkeypatch.setattr(solvers, "ProcessPoolExecutor", broken)
    target, models = _problem(8)
    expected = CVXPYSolver(target, models)
    expected_solutions = _reference_scan(expected, [0.5, 0.2])
    for _ in range(2):
        solver = CVXPYSolver(target, models)
        solutions = solver.solve_miqp_thresholds([0.5, 0.2])
        _assert_same(solver, solutions, expected, expected_solutions)
    assert calls == [1]  # not tried again for every scan


def test_single_threshold_does_not_start_a_pool(fresh_pool):
    target, models = _problem(8)
    expected = CVXPYSolver(target, models)
    expected_solutions = _reference_scan(expected, [0.2])
    solver = CVXPYSolver(target, models)
    solutions = solver.solve_miqp_thresholds([0.2])
    assert solvers._miqp_pool is None
    _assert_same(solver, solutions, expected, expected_solutions)


def _raise_solver_error(P, q, threshold, cardinality):
    if threshold == 0.33:
        raise cp.error.SolverError("no solution")
    return solvers._solve_miqp_problem(P, q, threshold, cardinality)


def test_error_in_a_worker_is_raised_in_the_parent(fresh_pool, monkeypatch):
    """QFitSegment.find_paths catches the solver's error around _solve_miqp."""
    target, models = _problem(8)
    solver = CVXPYSolver(target, models)
    solver.compute_quadratic_coeffs()
    pool = solvers._get_miqp_pool()
    assert pool is not None
    submit = pool.submit

    def submit_failing(fn, *args):
        return submit(_raise_solver_error, *args)

    monkeypatch.setattr(pool, "submit", submit_failing)
    with pytest.raises(cp.error.SolverError, match="no solution"):
        solver.solve_miqp_thresholds(THRESHOLDS)
    # the pool survives an error of a solve
    monkeypatch.undo()
    assert solvers._miqp_pool is pool
    assert len(CVXPYSolver(target, models).solve_miqp_thresholds(THRESHOLDS)) == 5
