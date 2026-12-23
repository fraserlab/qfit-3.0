"""QP scoring the sections of an oversized conformer set together must give
what scoring one section after the other gave (OPT-007)."""

import threading
from types import SimpleNamespace

import cvxpy as cp
import numpy as np
import pytest

from qfit.qfit import _BaseQFit
from qfit.solvers import CVXPYSolver, available_qp_solvers

from .test_solve_qp_splits import _problem, _reference_solve_qp


@pytest.mark.parametrize(
    "sizes,split_threshold",
    [
        ((61, 70), 25),  # 3 + 3 splits
        ((61, 90), 35),  # 2 + 3 splits
        ((61, 30), 35),  # 2 splits + a single problem
        ((30, 40), 3000),  # two single problems
        ((61, 70, 50), 25),
    ],
)
def test_solve_qp_together_matches_one_after_the_other(sizes, split_threshold):
    data = [_problem(n, seed=seed) for seed, n in enumerate(sizes)]

    expected = []
    for target, models in data:
        solver = CVXPYSolver(target, models)
        _reference_solve_qp(solver, split_threshold)
        expected.append(solver)

    solvers = [CVXPYSolver(target, models) for target, models in data]
    CVXPYSolver.solve_qp_together(solvers, split_threshold=split_threshold)

    for solver, reference in zip(solvers, expected):
        assert solver.valid_indices == reference.valid_indices
        assert np.array_equal(solver.weights, reference.weights)
        assert solver.objective_value == reference.objective_value
        assert solver.weights.sum() > 0


def test_splits_of_all_solvers_are_in_the_pool_together(monkeypatch):
    """Every split of every solver is submitted before any result is taken."""
    from cvxpy.reductions.solvers.solving_chain import SolvingChain

    data = [_problem(61, seed=0), _problem(70, seed=1)]
    nsplits = 6
    barrier = threading.Barrier(nsplits, timeout=60)
    original = SolvingChain.solve_via_data
    threads = set()

    def wrapper(self, *args, **kwargs):
        barrier.wait()  # passes only when all six solves are running
        threads.add(threading.get_ident())
        return original(self, *args, **kwargs)

    monkeypatch.setattr(SolvingChain, "solve_via_data", wrapper)
    solvers = [CVXPYSolver(target, models) for target, models in data]
    CVXPYSolver.solve_qp_together(solvers, split_threshold=25)
    assert len(threads) == nsplits
    assert threading.get_ident() not in threads


def test_solver_failure_is_raised(monkeypatch):
    from cvxpy.reductions.solvers.solving_chain import SolvingChain

    def fail(self, *args, **kwargs):
        raise cp.error.SolverError("boom")

    monkeypatch.setattr(SolvingChain, "solve_via_data", fail)
    solvers = [CVXPYSolver(*_problem(61, seed=seed)) for seed in (0, 1)]
    with pytest.raises(cp.error.SolverError, match="boom"):
        CVXPYSolver.solve_qp_together(solvers, split_threshold=25)


class _Sections(_BaseQFit):
    """Only the QP scoring; the density of a conformer is made up from its
    coordinates and B-factors, and the target depends on the section."""

    NVOXELS = 300

    def __init__(self):  # pylint: disable=super-init-not-called
        self.options = SimpleNamespace(
            qp_solver=next(iter(available_qp_solvers.keys())),
            write_intermediate_conformers=True,
        )
        self._occupancies = None
        self.saved = []
        self.events = []

    def run(self):
        raise NotImplementedError

    def _convert(self, save_debug_maps_prefix=None):
        self.events.append("convert")
        grid = np.linspace(0, 1, self.NVOXELS)
        self._models = np.array(
            [
                np.exp(-((grid - coor[0, 0]) ** 2) / (0.001 * b[0]))
                for coor, b in zip(self._coor_set, self._bs)
            ]
        )
        centers = [coor[0, 0] for coor in self._coor_set]
        picks = np.argsort(centers)[:: max(1, len(centers) // 3)][:3]
        self._target = self._models[picks].sum(axis=0) / 4

    def _solve_qp(self):
        self.events.append("solve")
        return super()._solve_qp()

    def _save_intermediate(self, prefix):
        self.saved.append(
            (prefix, [c.copy() for c in self._coor_set], self._occupancies.copy())
        )


def _conformers(n, seed=0):
    rng = np.random.default_rng(seed)
    coor_set = [rng.random((4, 3)) for _ in range(n)]
    bs = [np.full(4, b) for b in rng.uniform(5, 40, n)]
    return coor_set, bs


def _previous_oversized_branch(fit, coor_set, bs, iteration):
    """The oversized branch of _sample_sidechain before OPT-007."""
    temp_coor_set = coor_set
    temp_bs = bs
    half_index = len(temp_coor_set) // 2
    section_1_coor = temp_coor_set[:half_index]
    section_1_bs = temp_bs[:half_index]
    section_2_coor = temp_coor_set[half_index:]
    section_2_bs = temp_bs[half_index:]

    fit._coor_set = section_1_coor
    fit._bs = section_1_bs
    fit._convert()
    fit._solve_qp()
    fit._update_conformers()
    fit._save_intermediate(f"sample_sidechain_iter{iteration}_qp_part1")
    qp_temp_coor = list(fit._coor_set)
    qp_temp_bs = list(fit._bs)

    fit._coor_set = section_2_coor
    fit._bs = section_2_bs
    fit._convert()
    fit._solve_qp()
    fit._update_conformers()
    fit._save_intermediate(f"sample_sidechain_iter{iteration}_qp_part2")

    fit._coor_set = qp_temp_coor + list(fit._coor_set)
    fit._bs = qp_temp_bs + list(fit._bs)


@pytest.mark.parametrize("n", [41, 60])
@pytest.mark.parametrize("split_threshold", [3000, 12])
def test_qp_score_sections_matches_previous_branch(monkeypatch, n, split_threshold):
    # a small threshold, so that each section's QP has several splits as the
    # sections of 8,550 conformers have with the default
    monkeypatch.setattr(CVXPYSolver.solve_qp, "__defaults__", (split_threshold,))
    monkeypatch.setattr(
        CVXPYSolver.solve_qp_together, "__defaults__", (split_threshold,)
    )
    coor_set, bs = _conformers(n)

    expected = _Sections()
    _previous_oversized_branch(expected, coor_set, bs, iteration=2)

    fit = _Sections()
    half_index = len(coor_set) // 2
    sections = fit._qp_score_sections(
        [
            (coor_set[:half_index], bs[:half_index]),
            (coor_set[half_index:], bs[half_index:]),
        ],
        "sample_sidechain_iter2_qp_part",
    )
    fit._coor_set = [c for coor, _ in sections for c in coor]
    fit._bs = [b for _, section_bs in sections for b in section_bs]

    # both sections are converted before anything is solved
    assert fit.events == ["convert", "convert"]
    assert expected.events == ["convert", "solve", "convert", "solve"]

    assert 0 < len(fit._coor_set) < n
    assert len(fit._coor_set) == len(expected._coor_set)
    for got, want in zip(fit._coor_set, expected._coor_set):
        assert np.array_equal(got, want)
    for got, want in zip(fit._bs, expected._bs):
        assert np.array_equal(got, want)
    # what the object is left with for the code that follows
    assert np.array_equal(fit._occupancies, expected._occupancies)
    assert np.array_equal(fit._target, expected._target)
    assert np.array_equal(fit._models, expected._models)

    # intermediate files: same names, same conformers, same occupancies
    assert [name for name, _, _ in fit.saved] == [
        "sample_sidechain_iter2_qp_part1",
        "sample_sidechain_iter2_qp_part2",
    ]
    for (name, coors, occ), (ename, ecoors, eocc) in zip(fit.saved, expected.saved):
        assert name == ename
        assert len(coors) == len(ecoors)
        assert all(np.array_equal(a, b) for a, b in zip(coors, ecoors))
        assert np.array_equal(occ, eocc)
