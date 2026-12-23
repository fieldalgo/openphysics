# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Topology optimization does not call a design converged only because its steps are small.

Registered 2026-12-23, before the change:
- K1: move_limit at or below relative_tolerance is refused before the solve, naming both values; before, the
  first update stopped the run as "converged", 32 % above the optimum of the convex bar.
- K2: move_limit 1.01 times the tolerance is accepted.
- K7: with move_limit 1.01, 1.5 and 2 times the tolerance, a run that answers "converged" within 400 updates
  has a compliance at most 1.05 times that of the run with move_limit 0.2.
"""
from functools import lru_cache

import pytest

import galerkin.topology_optimization as two
import galerkin.topology_optimization3d as three
from test_topology_optimization import MBB, mbb_problem
from test_topology_optimization3d import CANTILEVER, cantilever

TOLERANCE = 1e-2


@lru_cache(maxsize=None)
def problem(kind):
    if kind == "2d":
        mesh, bc = mbb_problem(30, 10)
        return two.optimize_compliance, mesh, dict(MBB, prescribed_displacement=bc, volume_fraction=0.5,
                                                   filter_radius=0.15)
    mesh, bc = cantilever(12, 4, 2)
    return three.optimize_compliance_3d, mesh, dict(CANTILEVER, prescribed_displacement=bc, volume_fraction=0.3,
                                                    filter_radius=0.3, method=kind)


@lru_cache(maxsize=None)
def solved(kind, move):
    optimize, mesh, kw = problem(kind)
    r = optimize(mesh, move_limit=move, relative_tolerance=TOLERANCE, iteration_limit=400, **kw)
    c = r.compliance_per_depth if kind == "2d" else r.compliance
    print(f"{kind} move_limit {move:g}: {r.reason} after {r.iteration_count}, compliance {c[0]:.5g} to {c[-1]:.5g}")
    return r.reason, float(c[-1])


@pytest.mark.parametrize("factor", [0.5, 1.0])
@pytest.mark.parametrize("kind", ["2d", "oc", "mma"])
def test_k1_a_step_within_the_tolerance_is_refused_before_the_solve(kind, factor, monkeypatch):
    def solve(*_a, **_k):
        raise AssertionError("the solve ran")
    monkeypatch.setattr(two, "_elastic_problem", solve)
    monkeypatch.setattr(three, "_elastic_problem_3d", solve)
    optimize, mesh, kw = problem(kind)
    with pytest.raises(ValueError, match=rf"move_limit {factor*TOLERANCE:g} must be above relative_tolerance 0.01"):
        optimize(mesh, move_limit=factor*TOLERANCE, relative_tolerance=TOLERANCE, **kw)


@pytest.mark.parametrize("factor", [1.01, 1.5, 2.0])
@pytest.mark.parametrize("kind", ["2d", "oc", "mma"])
def test_k2_k7_a_step_just_above_the_tolerance_does_not_stop_early(kind, factor):
    reason, compliance = solved(kind, factor*TOLERANCE)
    assert reason != "converged" or compliance <= 1.05*solved(kind, 0.2)[1]
