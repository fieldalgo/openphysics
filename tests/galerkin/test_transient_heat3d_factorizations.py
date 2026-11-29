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
Guards set after that result, from formulas, are regression guards and not new evidence:
(c') a geometric grid's peak RSS <= binary RSS + 4 x the per-factorization share measured with
two held, x 1.1, and (e) a grid cycling through three step sizes factoring <= 3 times in <= 1.1 x
the previous time. Memory and wall-clock are not asserted in required CI (review of #488,
finding 4): studies/transient_heat3d_factorizations.py measures and reports them.
"""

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
        import gc
        gc.collect()
        record["held"] = max(record["held"], len(_Factor.live))
        record["made"] += 1
        factor = _Factor(inner(matrix, *args, **kwargs))
        _Factor.live.add(factor)
        return factor

    monkeypatch.setattr(thermal, "splu", splu)
    return record


def solve(times):
    mesh = box_mesh(1.0, 1.0, 1.0, 4, 4, 4)
    return solve_transient_heat_3d(mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1e6, time=times,
                                   initial_temperature=np.full(mesh.num_nodes, 300.0),
                                   prescribed_temperature=dirichlet_from_faces(mesh, {"z0": 300.0}),
                                   heat_source_density=1e3)


def test_a_float_linspace_grid_is_factored_once(counted, monkeypatch):
    times = np.linspace(0, 7, 201)
    assert len(np.unique(np.diff(times))) == 7
    grouped = solve(times)
    assert counted["made"] == 1
    monkeypatch.setattr(thermal, "_STEP_GROUPING", 0.0)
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
    monkeypatch.setattr(thermal, "_STEP_GROUPING", 0.0)
    assert np.array_equal(grouped.temperature, solve(times).temperature)

