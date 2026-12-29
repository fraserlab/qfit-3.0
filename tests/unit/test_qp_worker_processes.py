"""The splits of a QP solved in worker processes, each section from the
moment it is converted, must give what solving them in the parent gave
(OPT-009)."""

import os
import warnings
from concurrent.futures.process import BrokenProcessPool

import cvxpy as cp
import numpy as np
import pytest

from qfit import solvers
from qfit.solvers import CVXPYSolver

from .test_qp_score_sections import (
    _conformers,
    _previous_oversized_branch,
    _Sections,
)
from .test_solve_miqp_thresholds import fresh_pool  # pylint: disable=unused-import
from .test_solve_qp_splits import _problem, _reference_solve_qp


def _assert_same(solver, expected):
    assert solver.valid_indices == expected.valid_indices
    assert np.array_equal(solver.weights, expected.weights)
    assert solver.objective_value == expected.objective_value
    assert solver._objective_value == expected._objective_value
    assert solver.weights.sum() > 0


@pytest.mark.parametrize(
    "n,split_threshold,splits",
    [(61, 60, 2), (61, 35, 2), (61, 25, 3), (90, 20, 5), (240, 100, 3)],
)
@pytest.mark.parametrize("seed", [0, 1])
def test_qp_in_worker_processes_matches_serial_reference(
    fresh_pool, n, split_threshold, splits, seed
):
    target, models = _problem(n, seed=seed)
    assert (n - 1) // split_threshold + 1 == splits
    expected = CVXPYSolver(target, models)
    _reference_solve_qp(expected, split_threshold)

    solver = CVXPYSolver(target, models)
    assert solver.start_qp(split_threshold=split_threshold) is True
    # the splits were given to other processes, nothing is solved here yet
    assert solvers._miqp_pool is not None
    assert solvers._miqp_pool_pid == os.getpid()
    assert solver.weights is None
    solver.finish_qp()
    _assert_same(solver, expected)


def test_worker_solves_the_problem_of_the_parent():
    """A worker gets contiguous copies of the strided views of a split."""
    target, models = _problem(61)
    solver = CVXPYSolver(target, models)
    (prob, w), _ = solver._build_qp_problems(35)
    prob.solve()
    weights, status = solvers._solve_qp_split(
        np.ascontiguousarray(solver.quad_obj[0::2, 0::2]),
        np.ascontiguousarray(solver.lin_obj[0::2]),
    )
    assert status == prob.status == cp.OPTIMAL
    assert np.array_equal(weights, w.value)


def test_single_split_is_left_to_solve_qp(fresh_pool):
    target, models = _problem(61)
    expected = CVXPYSolver(target, models)
    _reference_solve_qp(expected, 3000)

    solver = CVXPYSolver(target, models)
    assert solver.start_qp() is False
    assert solvers._miqp_pool is None  # no pool is started for it
    solver.solve_qp()
    _assert_same(solver, expected)


def test_without_worker_processes_nothing_is_started(fresh_pool, monkeypatch):
    """The daemonic workers of qfit_protein --nproc N keep the threads."""
    monkeypatch.setattr(solvers, "_get_miqp_pool", lambda: None)
    target, models = _problem(61)
    expected = CVXPYSolver(target, models)
    _reference_solve_qp(expected, 25)

    solver = CVXPYSolver(target, models)
    assert solver.start_qp(split_threshold=25) is False
    solver.solve_qp(split_threshold=25)
    _assert_same(solver, expected)


def _raise_solver_error(P, q):
    raise cp.error.SolverError("boom")


def _exit_worker(P, q):
    os._exit(1)


def _inaccurate(P, q):
    weights, _ = solvers._solve_qp_split(P, q)
    return weights, cp.OPTIMAL_INACCURATE


def _replace_worker_function(monkeypatch, pool, function):
    submit = pool.submit

    def submit_other(fn, *args):
        return submit(function, *args)

    monkeypatch.setattr(pool, "submit", submit_other)


def test_error_in_a_worker_is_raised_in_the_parent(fresh_pool, monkeypatch):
    pool = solvers._get_miqp_pool()
    assert pool is not None
    _replace_worker_function(monkeypatch, pool, _raise_solver_error)
    target, models = _problem(61)
    solver = CVXPYSolver(target, models)
    assert solver.start_qp(split_threshold=25)
    with pytest.raises(cp.error.SolverError, match="boom"):
        solver.finish_qp()
    # the pool survives an error of a solve
    monkeypatch.undo()
    assert solvers._miqp_pool is pool
    expected = CVXPYSolver(target, models)
    _reference_solve_qp(expected, 25)
    again = CVXPYSolver(target, models)
    assert again.start_qp(split_threshold=25)
    again.finish_qp()
    _assert_same(again, expected)


def test_inaccurate_solution_warns_in_the_parent(fresh_pool, monkeypatch):
    pool = solvers._get_miqp_pool()
    _replace_worker_function(monkeypatch, pool, _inaccurate)
    target, models = _problem(61)
    expected = CVXPYSolver(target, models)
    _reference_solve_qp(expected, 25)
    solver = CVXPYSolver(target, models)
    assert solver.start_qp(split_threshold=25)
    with pytest.warns(UserWarning, match="Solution may be inaccurate"):
        solver.finish_qp()
    _assert_same(solver, expected)


def test_lost_workers_fall_back_to_threads(fresh_pool, monkeypatch):
    pool = solvers._get_miqp_pool()
    _replace_worker_function(monkeypatch, pool, _exit_worker)
    target, models = _problem(61)
    expected = CVXPYSolver(target, models)
    _reference_solve_qp(expected, 25)

    solver = CVXPYSolver(target, models)
    assert solver.start_qp(split_threshold=25)
    solver.finish_qp()
    _assert_same(solver, expected)
    # the pool is given up; the next QP is not started in processes
    assert solvers._miqp_pool is None
    again = CVXPYSolver(target, models)
    assert again.start_qp(split_threshold=25) is False


def test_pool_broken_at_submit_falls_back(fresh_pool, monkeypatch):
    pool = solvers._get_miqp_pool()

    def broken(*args):
        raise BrokenProcessPool("gone")

    monkeypatch.setattr(pool, "submit", broken)
    target, models = _problem(61)
    solver = CVXPYSolver(target, models)
    assert solver.start_qp(split_threshold=25) is False
    assert solvers._miqp_pool is None
    expected = CVXPYSolver(target, models)
    _reference_solve_qp(expected, 25)
    solver.solve_qp(split_threshold=25)
    _assert_same(solver, expected)


class _RecordingSections(_Sections):
    def _solve_qp(self):
        raise AssertionError("not used by _qp_score_sections")


@pytest.mark.parametrize("n", [41, 60])
@pytest.mark.parametrize("with_pool", [True, False])
def test_qp_score_sections_in_processes_matches_previous_branch(
    fresh_pool, monkeypatch, n, with_pool
):
    split_threshold = 12
    for method in (
        CVXPYSolver.solve_qp,
        CVXPYSolver.solve_qp_together,
        CVXPYSolver.start_qp,
    ):
        monkeypatch.setattr(method, "__defaults__", (split_threshold,))
    if not with_pool:
        monkeypatch.setattr(solvers, "_get_miqp_pool", lambda: None)
    coor_set, bs = _conformers(n)

    expected = _Sections()
    _previous_oversized_branch(expected, coor_set, bs, iteration=2)

    fit = _RecordingSections()
    start_qp = CVXPYSolver.start_qp
    finish_qp = CVXPYSolver.finish_qp

    def recording_start(self, *args, **kwargs):
        started = start_qp(self, *args, **kwargs)
        fit.events.append("start" if started else "not started")
        return started

    def recording_finish(self):
        fit.events.append("finish")
        return finish_qp(self)

    monkeypatch.setattr(CVXPYSolver, "start_qp", recording_start)
    monkeypatch.setattr(CVXPYSolver, "finish_qp", recording_finish)

    half_index = len(coor_set) // 2
    with warnings.catch_warnings():
        # an optimal solution does not warn of an inaccurate one
        warnings.simplefilter("error", UserWarning)
        sections = fit._qp_score_sections(
            [
                (coor_set[:half_index], bs[:half_index]),
                (coor_set[half_index:], bs[half_index:]),
            ],
            "sample_sidechain_iter2_qp_part",
        )
    fit._coor_set = [c for coor, _ in sections for c in coor]
    fit._bs = [b for _, section_bs in sections for b in section_bs]

    if with_pool:
        # section 1 is with the workers while section 2 is converted
        assert fit.events == ["convert", "start", "convert", "start"] + ["finish"] * 2
    else:
        assert fit.events == ["convert", "not started"] * 2

    assert 0 < len(fit._coor_set) < n
    assert len(fit._coor_set) == len(expected._coor_set)
    for got, want in zip(fit._coor_set, expected._coor_set):
        assert np.array_equal(got, want)
    for got, want in zip(fit._bs, expected._bs):
        assert np.array_equal(got, want)
    assert np.array_equal(fit._occupancies, expected._occupancies)
    assert np.array_equal(fit._target, expected._target)
    assert np.array_equal(fit._models, expected._models)

    assert [name for name, _, _ in fit.saved] == [name for name, _, _ in expected.saved]
    for (_, coors, occ), (_, ecoors, eocc) in zip(fit.saved, expected.saved):
        assert len(coors) == len(ecoors)
        assert all(np.array_equal(a, b) for a, b in zip(coors, ecoors))
        assert np.array_equal(occ, eocc)


def test_section_with_a_single_split_is_solved_in_the_parent(fresh_pool, monkeypatch):
    """One section in the workers, the other small enough for one problem."""
    for method in (
        CVXPYSolver.solve_qp,
        CVXPYSolver.solve_qp_together,
        CVXPYSolver.start_qp,
    ):
        monkeypatch.setattr(method, "__defaults__", (25,))
    coor_set, bs = _conformers(50)
    parts = [(coor_set[:20], bs[:20]), (coor_set[20:], bs[20:])]

    expected = _Sections()
    wanted = []
    for part_coor, part_bs in parts:
        expected._coor_set, expected._bs = part_coor, part_bs
        expected._convert()
        expected._solve_qp()
        expected._update_conformers()
        wanted.append((list(expected._coor_set), expected._occupancies.copy()))

    fit = _Sections()
    sections = fit._qp_score_sections(parts, "part")
    assert solvers._miqp_pool is not None
    for (coor, _), (_, _, occ), (ecoor, eocc) in zip(sections, fit.saved, wanted):
        assert len(coor) == len(ecoor)
        assert all(np.array_equal(a, b) for a, b in zip(coor, ecoor))
        assert np.array_equal(occ, eocc)
