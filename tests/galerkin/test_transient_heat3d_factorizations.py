# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The 3D transient heat solver factors each step size once and holds few factorizations.

A float time grid such as linspace(0, 7, 201) has step sizes that differ in the last bits
(seven distinct values within 2.5e-14). Each got its own sparse factorization, and the
cache kept up to eight: on a 15,625-node box the peak RSS was 2128 MiB against 549 MiB for
an exactly binary grid, and a geometric grid, which never reuses a step, held eight dead
factorizations (2953 MiB). Steps within 1e-12 of an already factored one now reuse it with
one refinement solve, and at most four factorizations are cached.

Checks (pre-registered):

- linspace(0, 7, 201): one factorization, and the temperature within 1e-12 max|T| of the
  same solve with exact step keys;
- a geometric grid holds at most four factorizations at any time;
- equal steps give the same bits as exact step keys.

The pre-registered design held two. A grid cycling through three step sizes then refactored at
every step (200 factorizations, 323 s against 28 s on main for the 15,625-node box), so the cache
holds four. The pre-registered geometric bound (<= 1300 MiB there) fails with four (1753 MiB).
Review of #488, findings 2 and 5: far from t = 0, a pulse train written as t_start +
linspace(...) gives one nominal step a spread of a few ulp(t), more than 1e-12 relative, so four
nominal sizes became six to eight keys and four slots thrashed (100 periods of a four-step train:
383 factorizations against main's 53); and five factorizations were alive at the peak, because
the cache evicted only after building. The tolerance now adds 8 eps |t_end| (used only while it
is at most 1e-8 k), the cache evicts before building, and the counter samples after each build.
Every pulse train below must factor no more often than exact keys with eight held, and agree
with them to 1e-12 max|T|; beyond the cap the keys are exact.

Guards set after that result, from formulas, are regression guards and not new evidence:
(c') a geometric grid's peak RSS <= binary RSS + 4 x the per-factorization share measured with
two held, x 1.1, and (e) a grid cycling through three step sizes factoring <= 3 times in <= 1.1 x
the previous time. Memory and wall-clock are not asserted in required CI (review of #488,
finding 4): studies/transient_heat3d_factorizations.py measures and reports them.
"""

import gc
import weakref

import numpy as np
import pytest

import galerkin._thermal3d as thermal
from galerkin import box_mesh
from galerkin.kernels import dirichlet_from_faces
from galerkin.transient_heat3d import solve_transient_heat_3d


class _Factor:
    """A weak-referenceable stand-in for SuperLU that counts the live factorizations."""

    live = weakref.WeakSet()

    def __init__(self, lu):
        self.lu = lu

    def solve(self, rhs):
        return self.lu.solve(rhs)


@pytest.fixture
def counted(monkeypatch):
    record = {"made": 0, "held": 0}
    inner = thermal.splu

    def splu(matrix, *args, **kwargs):
        record["made"] += 1
        factor = _Factor(inner(matrix, *args, **kwargs))
        _Factor.live.add(factor)
        gc.collect()                    # counted with the new one built: what is alive at the peak
        record["held"] = max(record["held"], len(_Factor.live))
        return factor

    monkeypatch.setattr(thermal, "splu", splu)
    return record


def exact_keys(monkeypatch, held=None):
    """The previous behaviour: exact step keys (no grouping), optionally with more held."""
    monkeypatch.setattr(thermal, "_STEP_GROUPING", 0.0)
    monkeypatch.setattr(thermal, "_TIME_ROUNDING", 0.0, raising=False)
    if held is not None:
        monkeypatch.setattr(thermal, "_FACTORIZATIONS", held)


def solve(times, n=4):
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    return solve_transient_heat_3d(mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1e6, time=times,
                                   initial_temperature=np.full(mesh.num_nodes, 300.0),
                                   prescribed_temperature=dirichlet_from_faces(mesh, {"z0": 300.0}),
                                   heat_source_density=1e3)


def test_a_float_linspace_grid_is_factored_once(counted, monkeypatch):
    times = np.linspace(0, 7, 201)
    assert len(np.unique(np.diff(times))) == 7
    grouped = solve(times)
    assert counted["made"] == 1
    exact_keys(monkeypatch)
    exact = solve(times)
    assert counted["made"] == 1 + 7
    assert np.max(np.abs(grouped.temperature - exact.temperature)) <= 1e-12 * np.max(np.abs(exact.temperature))


def test_a_geometric_grid_holds_at_most_four_factorizations(counted):
    times = np.concatenate([[0.0], np.geomspace(1e-3, 7, 40)])
    solve(times)
    assert counted["made"] == 40
    assert counted["held"] <= thermal._FACTORIZATIONS == 4


def test_equal_steps_keep_their_bits(monkeypatch):
    times = np.arange(41) / 32.0
    grouped = solve(times)
    exact_keys(monkeypatch)
    assert np.array_equal(grouped.temperature, solve(times).temperature)


def train(durations, steps, periods, t0=0.0):
    """Each segment is t_start + linspace(0, duration, steps + 1)[:-1]: rise, hold, fall, rest."""
    period = sum(durations)
    out = []
    for k in range(periods):
        start = t0 + k * period
        for duration in durations:
            out.append(start + np.linspace(0, duration, steps + 1)[:-1])
            start = start + duration
    out.append([t0 + periods * period])
    return np.concatenate(out)


def train3(period, offsets, count):
    return np.concatenate([k * period + np.asarray(offsets) for k in range(count)] + [[count * period]])


SEGMENTS = (1e-3, 20e-3, 2e-3, 50e-3)
# Pulse trains a user would write; far from t = 0 one nominal step spreads over a few ulp(t).
PULSE_TRAINS = {
    "train-100": train(SEGMENTS, 4, 100), "train-400": train(SEGMENTS, 4, 400),
    "train-25-from-10s": train(SEGMENTS, 4, 25, 10.0), "train-2-sizes-from-60s": train((10e-3, 90e-3), 5, 40, 60.0),
    "train-3-sizes-from-10s": train((1e-3, 20e-3, 52e-3), 4, 30, 10.0),
    "cumsum-from-100s": np.concatenate([[100.0], 100 + np.cumsum(np.tile([1e-3, 0.02, 2e-3, 0.05], 50))]),
    "offsets-4": train3(0.073, [0, 1e-3, 0.021, 0.023], 300), "offsets-2": train3(0.1, [0, 0.01], 2000),
    "offsets-3": train3(0.105, [0, 0.02, 0.055], 3000)}


@pytest.mark.parametrize("name", PULSE_TRAINS)
def test_a_pulse_train_factors_no_more_than_exact_keys_and_agrees_with_them(name, counted, monkeypatch):
    times = PULSE_TRAINS[name]
    grouped = solve(times, n=3)
    made, held = counted["made"], counted["held"]
    exact_keys(monkeypatch, held=8)              # the previous cache: exact keys, eight held
    exact = solve(times, n=3)
    assert made <= counted["made"] - made, (name, made, counted["made"] - made)
    assert held <= 4, (name, held)
    assert np.max(np.abs(grouped.temperature - exact.temperature)) <= 1e-12 * np.max(np.abs(exact.temperature))


def test_a_three_size_cycle_factors_each_size_once(counted, monkeypatch):
    # The pre-registered design (two held) refactored this grid at every step; main factored it 15 times.
    times = np.concatenate([[0.0], np.cumsum(np.tile([0.02, 0.035, 0.05], 67)[:200])])
    grouped = solve(times, n=3)
    made = counted["made"]
    exact_keys(monkeypatch, held=8)
    exact = solve(times, n=3)
    assert made <= 3 and made <= counted["made"] - made, (made, counted["made"] - made)
    assert np.max(np.abs(grouped.temperature - exact.temperature)) <= 1e-12 * np.max(np.abs(exact.temperature))

def test_beyond_the_grouping_cap_steps_keep_exact_keys_and_their_bits(monkeypatch):
    # dt = 1e-6 s at t = 1e6 s: 8 eps t (1.8e-9) exceeds 1e-8 dt (1e-14), so no grouping.
    times = 1e6 + np.arange(41) * 1e-6
    grouped = solve(times, n=3)
    exact_keys(monkeypatch)
    assert np.array_equal(grouped.temperature, solve(times, n=3).temperature)
