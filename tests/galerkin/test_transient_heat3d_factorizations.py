# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The 3D transient heat solver's factorization cache: counts against the previous cache, and its arithmetic.

The previous cache (before this change) was functools.lru_cache(maxsize=8) keyed on the exact
step size. A float grid such as linspace(0, 7, 201) has seven step sizes that differ in the last
bits, so it was factored seven times, and a geometric grid kept eight factorizations it never
reused. Now a step reuses a held factorization of step size k within 1e-12 k + 8 eps
max(|t_0|, |t_end|) (while that is at most 1e-8 k), with one refinement solve; at most four
factorizations that have not been reused (by a later step, or by matching one of the last 64
factored sizes) are held, and eight in all. With thermal contact, and wherever the tolerance
exceeds its cap, the keys are exact and the cache behaves as before.

PREVIOUS holds the factorization counts of the previous cache, measured once with a splu spy
on commit 2b101aa (integers: the counts depend only on the time grid, built here from
np.linspace and np.cumsum, whose basic operations are correctly rounded on every platform).
The new rule can factor more often than the previous one: new step sizes that each return after
four newer ones are factored on every step (PATTERNS: 20 sizes in 33 steps, 20 factorizations
under the previous rule and 33 now; the family tends to 9/5). With exact step sizes the count is
at most twice the previous rule's (the property test below, with the argument).

Peak memory and wall time are not asserted here; studies/transient_heat3d_factorizations.py
reports them.
"""

import gc
import re
import warnings
import weakref
from collections import OrderedDict

import numpy as np
import pytest
from galerkin.core.solve import spd_splu

import galerkin._thermal3d as thermal
from galerkin import box_mesh
from galerkin.kernels import dirichlet_from_faces
from galerkin.mesh3d import Mesh3D
from galerkin.transient_heat3d import solve_transient_heat_3d, transient_heat_3d_factorization_plan


def train(durations, steps, periods, t0=0.0):
    """Each segment is t_start + linspace(0, duration, steps + 1)[:-1]: rise, hold, fall, rest."""
    period, out = sum(durations), []
    for k in range(periods):
        start = t0 + k * period
        for duration in durations:
            out.append(start + np.linspace(0, duration, steps + 1)[:-1])
            start = start + duration
    out.append([t0 + periods * period])
    return np.concatenate(out)


def cycle(sizes, repeats, t0=0.0):
    return np.concatenate([[t0], t0 + np.cumsum(np.tile(sizes, repeats))])


FOUR, MICRO = (1e-3, 20e-3, 2e-3, 50e-3), (1e-6, 20e-6, 2e-6, 50e-6)
# Ends a 1e-3 s step just inside the cap: 8 eps t = 0.99e-8 x 1e-3.
T_WIDE = 0.99e-8 * 1e-3 / (8 * np.finfo(float).eps)
# name: (time grid, thermal contact, factorizations of the previous cache, factorizations now, peak alive now)
GRIDS = {
    "pulse train from 10 s": (train(FOUR, 4, 25, 10.0), False, 8, 4, 4),
    "microsecond pulse train from 10 s": (train(MICRO, 4, 25, 10.0), False, 8, 6, 6),
    "pulse train from 1e5 s (beyond the cap)": (train(FOUR, 4, 25, 1e5), False, 50, 50, 8),
    "pulse train crossing the cap": (train((0.1, 2.0, 0.2, 5.0), 4, 100, 1.404e5), False, 7, 5, 5),
    "three-size cycle": (cycle([0.02, 0.035, 0.05], 67)[:201], False, 15, 3, 3),
    "five-size cycle": (cycle([1e-3, 0.02, 2e-3, 0.05, 0.1], 40), False, 22, 6, 5),
    "six-size cycle": (cycle([1e-3, 0.02, 2e-3, 0.05, 0.1, 0.035], 40), False, 32, 8, 6),
    "eight-size cycle": (cycle([1e-3, 0.02, 2e-3, 0.05, 0.1, 0.035, 0.007, 0.013], 30), False, 31, 12, 8),
    "exact five-size cycle": (cycle([k / 32 for k in range(1, 6)], 40), False, 5, 6, 5),
    "exact six-size cycle": (cycle([k / 32 for k in range(1, 7)], 40), False, 6, 8, 6),
    "exact eight-size cycle": (cycle([k / 32 for k in range(1, 9)], 30), False, 8, 12, 8),
    "linspace(0, 7, 201)": (np.linspace(0, 7, 201), False, 7, 1, 1),
    "binary": (np.arange(41) / 32.0, False, 1, 1, 1),
    "refinement probe": (T_WIDE + cycle([1e-3, 1e-3 * (1 + 0.9e-8)], 60), False, 4, 1, 1),
    "within the relative term only": (1.0 + cycle([0.01, 0.01 * (1 + 5e-13)], 20), False, 5, 1, 1),
    "beyond the relative term": (1.0 + cycle([0.01, 0.01 * (1 + 3e-12)], 20), False, 4, 2, 2),
    "contact: pulse train from 10 s": (train(FOUR, 4, 25, 10.0), True, 8, 8, 8),
    "contact: three-segment train": (train((1e-3, 20e-3, 52e-3), 4, 30, 10.0), True, 6, 6, 6),
    # exact keys count as reused at once, so five sizes in rotation never thrash (6 otherwise)
    "contact: exact five-size cycle": (cycle([k / 32 for k in range(1, 6)], 8), True, 5, 5, 5),
}


class _Factor:
    """A weak-referenceable stand-in for SuperLU that counts live factorizations and solves."""

    live = weakref.WeakSet()

    def __init__(self, lu, record):
        self.lu, self.record = lu, record

    def solve(self, rhs):
        self.record["solves"] += 1
        return self.lu.solve(rhs)


@pytest.fixture
def counted(monkeypatch):
    record = {"made": 0, "alive": 0, "solves": 0, "calls": []}
    inner = thermal.splu

    def splu(matrix, *args, **kwargs):
        record["made"] += 1
        record["calls"].append((matrix.copy(), args, kwargs))
        factor = _Factor(inner(matrix, *args, **kwargs), record)
        _Factor.live.add(factor)
        # Counted with the new one built: what is alive at the peak. Without a collection the
        # count can only be higher (unreachable cycles not yet freed), so a collection is needed
        # only when that count would raise the peak; a full collection costs time in proportion
        # to every object the test process holds.
        if len(_Factor.live) > record["alive"]:
            gc.collect()
            record["alive"] = max(record["alive"], len(_Factor.live))
        return factor

    monkeypatch.setattr(thermal, "splu", splu)
    # What the process held before the test is left out of the collections, so their cost does
    # not grow with the rest of the suite. Garbage is collected first, so that no factorization
    # an earlier test left in a cycle is frozen and counted. A factorization kept by a cycle
    # through an object older than the test would stay counted, which can only raise the count.
    gc.collect()
    gc.freeze()
    yield record
    gc.unfreeze()


def exact_keys(monkeypatch):
    """Exact step keys with eight held: the cache before this change."""
    monkeypatch.setattr(thermal, "_GROUPING_CAP", -1.0)


def solve(times, n=2):
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    return solve_transient_heat_3d(mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1e6, time=times,
                                   initial_temperature=np.full(mesh.num_nodes, 300.0),
                                   prescribed_temperature=dirichlet_from_faces(mesh, {"z0": 300.0}),
                                   heat_source_density=1e3)


def contact_pair(n=(4, 2, 2)):
    slab = box_mesh(1, 0.25, 0.25, *n)
    faces = {"left_" + tag: tris for tag, tris in slab.tagged_faces.items()}
    faces.update({"right_" + tag: tris + slab.num_nodes for tag, tris in slab.tagged_faces.items()})
    return Mesh3D(np.vstack([slab.nodes, slab.nodes + [1, 0, 0]]), np.vstack([slab.tets, slab.tets + slab.num_nodes]),
                  regions=np.repeat([0, 1], slab.num_tets), region_names=["left", "right"], tagged_faces=faces)


def solve_contact(times):
    mesh = contact_pair()
    return solve_transient_heat_3d(mesh, time=times, initial_temperature=np.repeat([330.0, 300.0], mesh.num_nodes // 2),
                                   thermal_conductivity={"left": 2.0, "right": 4.0},
                                   volumetric_heat_capacity={"left": 2.0, "right": 4.0},
                                   thermal_contact_conductance={("left_x1", "right_x0"): 1.5})


def previous_cache(steps):
    """The step sizes the previous lru_cache(maxsize=8) factored, in order."""
    held, built = OrderedDict(), []
    for dt in map(float, steps):
        if dt in held:
            held.move_to_end(dt)
            continue
        built.append(dt)
        held[dt] = None
        if len(held) > 8:
            held.popitem(last=False)
    return built


@pytest.mark.parametrize("name", GRIDS)
def test_each_grid_factors_as_counted_and_no_more_than_the_previous_cache_allows(name, counted):
    times, contact, previous, now, alive = GRIDS[name]
    (solve_contact if contact else solve)(times)
    assert (counted["made"], counted["alive"]) == (now, alive), name
    assert counted["alive"] <= thermal._FACTORIZATIONS == 8


def quantized(sizes, t0=0.0):
    """Steps in units of 1/4096 s: every step size and time is exact."""
    return np.concatenate([[t0], t0 + np.cumsum(np.asarray(sizes) / 4096.0)])


# name: (step sizes in 1/4096 s, factorizations of the previous cache measured on 2b101aa, factorizations now)
PATTERNS = {
    # ten successive sets of five new sizes, three periods each: one extra per set
    "successive five-size sets": (sum(([10 * p + j for j in range(1, 6)] * 3 for p in range(1, 11)), []), 50, 60),
    # three kept sizes and five changed per phase
    "three kept, five changed": (sum((([1, 2, 3] + [10 * p + j for j in range(1, 6)]) * 3 for p in range(1, 11)), []),
                                 53, 66),
    # five consecutive sizes, sliding by one: needs a hit to count as reuse (40 without)
    "sliding window": (sum(([5 + r, 1 + r, 2 + r, 3 + r, 4 + r, 5 + r] for r in range(20)), []), 24, 25),
    # four sizes used 50 times stay held while four new ones arrive (12 without)
    "reused sizes stay": ([1, 2, 3, 4] * 50 + [5, 6, 7, 8] + [1, 2, 3, 4], 8, 8),
    # sizes 1-5 return after twelve others: recognised as built before by the last 64 sizes (23 with 8)
    "sizes return after twelve others": ([1, 2, 3, 4, 5] + list(range(10, 22)) + [1, 2, 3, 4, 5] * 2, 22, 22),
    # the oldest fresh factorization is dropped first (9 when the newest is)
    "oldest fresh dropped first": ([3, 8, 8, 2, 4, 5, 6, 6, 1, 4, 1, 8, 2, 4, 8, 5, 6, 4, 7, 5, 6, 4, 4, 5, 5, 7, 5, 4, 7],
                                   8, 8),
    # new sizes each returning after four newer ones (every fifth return left out): a factorization on every step
    "new sizes return after four newer": ([1, 2, 3, 4, 5, 1, 6, 2, 7, 3, 8, 4, 9, 10, 6, 11, 7, 12, 8, 13, 9, 14, 15, 11, 16,
                                           12, 17, 13, 18, 14, 19, 20, 16], 20, 33),
}


def returning_after_four(n):
    """Sizes 1..n; after each new size k >= 5 the size k - 4 returns, except every fifth time."""
    sizes = [1, 2, 3, 4]
    for k in range(5, n + 1):
        sizes.append(k)
        if (k - 4) % 5:
            sizes.append(k - 4)
    return sizes


@pytest.mark.parametrize("name", PATTERNS)
def test_a_step_pattern_factors_as_counted(name, counted):
    sizes, _, now = PATTERNS[name]      # the previous count is documentation, not asserted
    solve(quantized(sizes))
    assert counted["made"] == now, (name, counted["made"])


def test_with_exact_step_sizes_the_count_is_at_most_twice_the_previous_rule(counted):
    """With exact keys a factorization the previous lru_cache(8) would not make can only follow the
    drop of a fresh factorization: one dropped by the limit of eight had eight more recently used
    sizes after it and was dropped by the previous cache too. Every fresh build is also a
    factorization under the previous rule (its size is not held and is not among the last 64
    built, so eight or more other sizes were used since its last use), and each fresh build causes
    at most one such extra, since the size is rebuilt as reused. So the count is at most twice the
    previous one; the families below (fixed seed) and the 9/5 family check it on the solver."""
    assert PATTERNS["new sizes return after four newer"][0] == returning_after_four(20)
    rng = np.random.default_rng(20261201)
    patterns = [returning_after_four(n) for n in (20, 40, 60)]
    for _ in range(12):                                      # uniform over a few sizes
        patterns.append(list(rng.integers(1, rng.integers(5, 13) + 1, size=60)))
    for _ in range(12):                                      # a stream of new sizes and returns
        sizes, new = [], 1
        for _ in range(60):
            if not sizes or rng.random() < 0.5:
                sizes.append(new)
                new += 1
            else:
                sizes.append(sizes[-int(rng.integers(1, min(10, len(sizes)) + 1))])
        patterns.append(sizes)
    for sizes in patterns:
        before = counted["made"]
        times = quantized(sizes)
        solve(times)
        made, previous = counted["made"] - before, len(previous_cache(np.diff(times)))
        assert made <= 2 * previous, (sizes, made, previous)


def test_the_tolerance_follows_the_step_end_time(counted):
    # The third step differs from the second by more than the tolerance at its start time and
    # by less than at its end time, so it reuses the second step's factorization: two in all
    # (three if the tolerance were taken at the start time; the previous cache made three).
    solve(np.array([0.0, 66.07662125088078, 93.80268469222308, 121.52874813353745]))
    assert counted["made"] == 2


def test_a_grid_from_a_negative_origin_keeps_one_key_per_nominal_step(counted):
    # From -10 s the times keep ulp(10 s) of rounding near t = 0; the previous cache made 544.
    times = train(FOUR, 4, 200, -10.0)
    assert times[0] < 0 < times[-1]
    solve(times)
    assert (counted["made"], counted["alive"]) == (4, 4)


def test_a_geometric_grid_holds_at_most_four_factorizations(counted):
    times = np.concatenate([[0.0], np.geomspace(1e-3, 7, 40)])
    solve(times)
    assert counted["made"] == len(np.unique(np.diff(times))) == 40
    assert counted["alive"] <= thermal._FRESH == 4


def solve_from_zero(times, n=3):
    """From 0 K with 0 K on z0, so the temperature keeps every bit of the increments."""
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    return solve_transient_heat_3d(mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1e6, time=times,
                                   initial_temperature=np.zeros(mesh.num_nodes),
                                   prescribed_temperature=dirichlet_from_faces(mesh, {"z0": 0.0}),
                                   heat_source_density=1e3)


@pytest.mark.parametrize("name", [name for name, grid in GRIDS.items() if not grid[1] and grid[3] < grid[2]])
def test_a_grouped_grid_agrees_with_exact_step_keys(name, monkeypatch):
    # Relative to the rise (from 0 K) and on the storage rate, which sees each increment. With the
    # refinement the two agree to rounding (at most 1.2e-15 here); skipping it leaves a first-order
    # error |dt - k| / dt of the increment (2e-14 to 6e-13 on these grids), so 1e-14 separates them.
    times = GRIDS[name][0]
    grouped = solve_from_zero(times)
    exact_keys(monkeypatch)
    exact = solve_from_zero(times)
    for field in ("temperature", "heat_storage_rate"):
        a, b = getattr(grouped, field), getattr(exact, field)
        assert np.max(np.abs(a - b)) <= 1e-14 * np.max(np.abs(b)), (name, field)


def test_the_refinement_solve_runs_on_a_grouped_step(counted):
    # Two step sizes 0.9e-8 apart share one factorization; without the refinement solve the
    # grouped steps fail the solver's free residual tolerance.
    times = GRIDS["refinement probe"][0]
    solve(times, n=3)
    steps = np.diff(times)
    assert counted["made"] == 1
    assert counted["solves"] == len(steps) + np.count_nonzero(steps != steps[0])


EXACT_KEY_GRIDS = {"binary": np.arange(41) / 32.0, "geometric": np.concatenate([[0.0], np.geomspace(1e-3, 7, 40)]),
                   "beyond the cap": GRIDS["pulse train from 1e5 s (beyond the cap)"][0]}


@pytest.mark.parametrize("name", EXACT_KEY_GRIDS)
def test_on_exact_key_grids_the_integration_does_what_the_previous_cache_did(name, counted, monkeypatch):
    """Without grouping, each step is the previous code's step: the same splu call on the same matrix
    M_ff/dt + K_ff, in the previous lru_cache(8)'s order, and one triangular solve per step with no
    refinement. The results are then the previous bits by construction, on any BLAS or NumPy."""
    captured = {}
    inner = thermal._integrate

    def spy(*args):
        captured["args"] = args
        return inner(*args)

    monkeypatch.setattr(thermal, "_integrate", spy)
    times = EXACT_KEY_GRIDS[name]
    solve(times, n=3)
    mesh, _, steps, _, _, free, _, mass, stiffness = captured["args"][:9]
    assert counted["solves"] == len(steps)                                  # (iv) no refinement solve
    built = previous_cache(steps)
    assert counted["made"] == len(built)                                    # (ii)
    mass_free, stiffness_free = mass[free][:, free], stiffness[free][:, free]
    for dt, (matrix, args, kwargs) in zip(built, counted["calls"]):
        assert args == () and kwargs == {}                                  # (i) the previous call
        expected = (mass_free / dt + stiffness_free).tocsc()                # (iii)
        assert all(np.array_equal(getattr(matrix, a), getattr(expected, a)) for a in ("data", "indices", "indptr"))


def test_an_exact_key_grid_reproduces_the_previous_step_arithmetic_bit_for_bit(monkeypatch):
    """A reference loop with the previous code's expressions (commit 2b101aa: rhs = load - outward +
    ambient - K T, increment by one splu solve of M_ff/dt + K_ff, storage rate M delta / dt, residual
    storage + K delta - rhs, T = shifted + reference) on the
    solver's own assembled arrays, factored as the solver factors (``core.solve.spd_splu``, the symmetric
    ordering of an SPD step matrix without contact), gives the solver's temperatures exactly. The grid is exact-key
    (one step size), so no grouping or refinement enters."""
    captured = {}
    inner = thermal._integrate

    def spy(*args):
        captured["args"] = args
        return inner(*args)

    monkeypatch.setattr(thermal, "_integrate", spy)
    times = np.arange(41) / 32.0
    mesh = box_mesh(1.0, 1.0, 1.0, 3, 3, 3)
    # A flux on x0 and convection on y0 make every term of the right-hand side nonzero, and the
    # free nodes on their common edge carry both.
    result = solve_transient_heat_3d(mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1e6, time=times,
                                     initial_temperature=np.full(mesh.num_nodes, 300.0),
                                     prescribed_temperature=dirichlet_from_faces(mesh, {"z0": 300.0}),
                                     heat_source_density=1e3, inward_heat_flux={"x0": 8.0},
                                     convection={"y0": (2.0, 302.0)})
    (mesh, _, steps, initial, reference, free, fixed, mass, stiffness, _, outward, ambient, source) = captured["args"][:13]
    assert np.any((outward[free] != 0) & (ambient[free] != 0))
    mass_free, stiffness_free = mass[free][:, free], stiffness[free][:, free]
    load = thermal.source_load(mesh, source)
    shifted = initial - reference
    temperature, storage, residual = [initial], [], []
    factors = {}
    for dt in steps:
        conducted = stiffness @ shifted
        rhs = load - outward + ambient - conducted
        delta = np.zeros(mesh.num_nodes)
        dt = float(dt)
        if dt not in factors:
            factors[dt] = spd_splu((mass_free / dt + stiffness_free).tocsc())
        delta[free] = factors[dt].solve(rhs[free])
        storage.append((mass @ delta) / dt)
        residual.append(storage[-1] + stiffness @ delta - rhs)
        shifted += delta
        step = shifted + reference
        step[fixed] = initial[fixed]
        temperature.append(step)
    # T = shifted + 300 K rounds away the last bits of each increment, so the rates, which see
    # the increment itself, are compared too.
    assert np.array_equal(result.temperature, np.array(temperature))
    assert np.array_equal(result.heat_storage_rate, np.array(storage))
    assert np.array_equal(result.residual_heat_rate, np.array(residual))


def _plan_grids():
    """Every grid of this file whose counts the plan must reproduce: (times, thermal contact)."""
    grids = [(times, contact) for times, contact, *_ in GRIDS.values()]
    grids += [(quantized(sizes), False) for sizes, *_ in PATTERNS.values()]
    grids.append((np.concatenate([[0.0], np.geomspace(1e-3, 7, 40)]), False))
    grids.append((train(FOUR, 4, 200, -10.0), False))
    grids.append((np.array([0.0, 66.07662125088078, 93.80268469222308, 121.52874813353745]), False))
    grids += [(quantized(returning_after_four(n)), False) for n in (20, 40, 60)]
    return grids


def test_the_factorization_plan_gives_the_solver_counts(counted, monkeypatch):
    for times, contact in _plan_grids():
        plan = transient_heat_3d_factorization_plan(time=times, thermal_contact=contact)
        before = counted["made"]
        counted["alive"] = 0
        (solve_contact if contact else solve)(times)
        assert (plan.factorizations, plan.held_at_most) == (counted["made"] - before, counted["alive"]), times[:4]
    # step_size_groups: the factorizations with the fresh and total limits lifted
    monkeypatch.setattr(thermal, "_FRESH", 10 ** 9)
    monkeypatch.setattr(thermal, "_FACTORIZATIONS", 10 ** 9)
    for times, contact in _plan_grids():
        plan = transient_heat_3d_factorization_plan(time=times, thermal_contact=contact)
        before = counted["made"]
        (solve_contact if contact else solve)(times)
        assert plan.step_size_groups == counted["made"] - before, times[:4]


def test_the_factorization_plan_on_the_documented_grids():
    expect = {"linspace(0, 7, 201)": (1, 1, 1), "binary": (1, 1, 1), "three-size cycle": (3, 3, 3),
              "contact: pulse train from 10 s": (8, 8, 8)}
    for name, counts in expect.items():
        times, contact, *_ = GRIDS[name]
        plan = transient_heat_3d_factorization_plan(time=times, thermal_contact=contact)
        assert (plan.step_size_groups, plan.factorizations, plan.held_at_most) == counts, name
    geometric = transient_heat_3d_factorization_plan(time=np.concatenate([[0.0], np.geomspace(1e-3, 7, 40)]))
    assert (geometric.step_size_groups, geometric.factorizations, geometric.held_at_most) == (40, 40, 4)
    nine = transient_heat_3d_factorization_plan(time=cycle([k / 32 for k in range(1, 10)], 30))
    assert (nine.step_size_groups, nine.factorizations, nine.held_at_most) == (9, 270, 8)
    returning = transient_heat_3d_factorization_plan(time=quantized(returning_after_four(20)))
    assert (returning.step_size_groups, returning.factorizations) == (20, 33)
    single = transient_heat_3d_factorization_plan(time=[0.0, 0.5])
    assert (single.step_size_groups, single.factorizations, single.held_at_most) == (1, 1, 1)


def test_with_every_node_prescribed_the_solver_factors_nothing_and_the_plan_does_not_know(counted):
    mesh = box_mesh(1.0, 1.0, 1.0, 1, 1, 1)
    times = np.linspace(0, 7, 201)
    solve_transient_heat_3d(mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1e6, time=times,
                            initial_temperature=np.full(mesh.num_nodes, 300.0),
                            prescribed_temperature=dirichlet_from_faces(
                                mesh, {face: 300.0 for face in ("x0", "x1", "y0", "y1", "z0", "z1")}),
                            heat_source_density=1e3)
    assert counted["made"] == 0
    plan = transient_heat_3d_factorization_plan(time=times)
    assert (plan.step_size_groups, plan.factorizations, plan.held_at_most) == (1, 1, 1)


@pytest.mark.parametrize("time", [[0.0], [[0.0, 1.0]], [0.0, 0.0], [0.0, np.nan], [1.0, 0.5], "1"])
def test_the_factorization_plan_checks_time_as_the_solver_does(time):
    mesh = box_mesh(1.0, 1.0, 1.0, 1, 1, 1)
    with pytest.raises((TypeError, ValueError)) as solver:
        solve_transient_heat_3d(mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1e6, time=time,
                                initial_temperature=np.full(mesh.num_nodes, 300.0))
    with pytest.raises(solver.type, match=f"^{re.escape(str(solver.value))}$"):
        transient_heat_3d_factorization_plan(time=time)


def test_the_factorization_plan_takes_thermal_contact_as_a_switch():
    with pytest.raises(TypeError, match="thermal_contact must be True or False"):
        transient_heat_3d_factorization_plan(time=[0.0, 1.0], thermal_contact={("a", "b"): 1.0})


def _groups_by_lifted_limits(times, contact):
    """The reference: the cache's own factor() with its limits lifted, counting builds."""
    reference = thermal.StepFactorizations(times[0], contact, limits=False)
    steps = np.diff(times)
    for i, dt in enumerate(steps):
        reference.factor(float(dt), float(times[i + 1]))
    return reference.made


def _generated_grids(seed=20261201, count=240):
    rng = np.random.default_rng(seed)
    grids = [(times, contact) for times, contact in _plan_grids()]
    for k in range(count):
        n = int(rng.integers(5, 200))
        origin = float(rng.choice([0.0, 1.0, -10.0, 1e3, -1e3, 5.6e3, 1e5]))
        base = 10 ** rng.uniform(-4, 0)
        kind = k % 4
        if kind == 0:      # a few nominal sizes, each spread by a relative 1e-16 ... 1e-7 (around the tolerance and the cap)
            nominal = base * rng.uniform(0.5, 2, size=int(rng.integers(1, 9)))
            sizes = rng.choice(nominal, size=n) * (1 + rng.choice([0, 1e-16, 1e-14, 1e-12, 3e-12, 1e-10, 1e-9, 1e-8, 1e-7], size=n)
                                                   * rng.choice([-1, 1], size=n))
            times = origin + np.concatenate([[0.0], np.cumsum(sizes)])
        elif kind == 1:    # segments t_start + linspace(...), as pulse trains are written
            durations = tuple(base * rng.uniform(1, 50, size=int(rng.integers(1, 5))))
            times = train(durations, int(rng.integers(1, 6)), int(rng.integers(1, 12)), origin)
        elif kind == 2:    # a geometric grid
            times = origin + np.concatenate([[0.0], np.geomspace(base, base * 1e3, n)])
        else:              # sizes clustered within a relative 1e-8 of one size, many in one window
            sizes = base * (1 + rng.uniform(-1e-8, 1e-8, size=n))
            times = origin + np.concatenate([[0.0], np.cumsum(sizes)])
        if np.all(np.diff(times) > 0):
            grids.append((times, bool(rng.random() < 0.1)))
    largest = np.finfo(float).max
    for times in ([0.0, largest], [-largest / 2, largest / 2], [0.0, 5e-324], [0.0, 5e-324, 1e-323]):
        grids += [(np.array(times), False), (np.array(times), True)]
    return grids


def test_the_step_size_groups_equal_the_cache_with_its_limits_lifted():
    grids = _generated_grids()
    assert len(grids) > 250
    for times, contact in grids:
        plan = transient_heat_3d_factorization_plan(time=times, thermal_contact=contact)
        assert plan.step_size_groups == _groups_by_lifted_limits(times, contact), (times[:3], contact)


def test_a_step_as_large_as_a_double_is_one_group():
    # Its grouping window, taken as dt / (1 - cap), would overflow to infinity.
    plan = transient_heat_3d_factorization_plan(time=[0.0, np.finfo(float).max])
    assert (plan.step_size_groups, plan.factorizations, plan.held_at_most) == (1, 1, 1)


def test_the_factorization_plan_takes_a_numpy_bool():
    times = GRIDS["contact: pulse train from 10 s"][0]
    assert (transient_heat_3d_factorization_plan(time=times, thermal_contact=np.True_)
            == transient_heat_3d_factorization_plan(time=times, thermal_contact=True))


@pytest.mark.parametrize("time", [[0.0, 0.0], [1.0, 0.5], [-1.7e308, 1.7e308]])
def test_both_functions_refuse_bad_intervals_with_the_same_words(time):
    # [-1.7e308, 1.7e308] overflows in the difference; with warnings as errors the overflow is
    # still reported as this error, not as a RuntimeWarning.
    mesh = box_mesh(1.0, 1.0, 1.0, 1, 1, 1)
    words = "^time intervals must be finite and strictly positive$"
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        with pytest.raises(ValueError, match=words):
            solve_transient_heat_3d(mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1e6, time=time,
                                    initial_temperature=np.full(mesh.num_nodes, 300.0))
        with pytest.raises(ValueError, match=words):
            transient_heat_3d_factorization_plan(time=time)
