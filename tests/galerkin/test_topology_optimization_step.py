# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Topology optimization does not call a design converged only because its steps are small.

Registered 2026-12-23, before the change:
- K1: move_limit at or below relative_tolerance is refused before the solve, naming both values; before, the
  first update stopped the run as "converged", 32 % above the optimum of the convex bar.
- K2: move_limit 1.01 times the tolerance is accepted.
- K7: with move_limit 1.01, 1.5 and 2 times the tolerance, a run that answers "converged" within 400 updates
  has a compliance at most 1.05 times that of the run with move_limit 0.2.
- K5: the convex bar on 28 x 7 x 7 and 32 x 8 x 8 (meshes not run before the registration) with
  optimality_tolerance=5e-3: "optimal" within 300 updates, compliance within 1e-4 of the closed form. This does
  not replace M9 of test_topology_optimization_mma.py, which stays not met.
"""
from functools import lru_cache

import pytest

import galerkin.topology_optimization as two
import galerkin.topology_optimization3d as three
from galerkin.mesh3d import box_mesh
from test_topology_optimization import MBB, mbb_problem
from test_topology_optimization3d import CANTILEVER, cantilever, clamped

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


@pytest.mark.slow
@pytest.mark.parametrize("nx", [28, 32])
def test_k5_the_optimality_stop_ends_the_convex_bar_at_its_optimum(nx):
    load, area, length, fraction, stiffness = 1e6, 0.25, 2.0, 0.5, 200e9
    mesh = box_mesh(length, 0.5, 0.5, nx, nx//4, nx//4)
    r = three.optimize_compliance_3d(
        mesh, youngs_modulus=stiffness, poisson_ratio=0.0, prescribed_displacement=clamped(mesh),
        body_force_density=(load, 0.0, 0.0), volume_fraction=fraction, filter_radius=2*length/nx,
        penalization_exponent=1.0, minimum_stiffness_ratio=1e-9, move_limit=0.2, relative_tolerance=1e-7,
        iteration_limit=300, method="mma", optimality_tolerance=5e-3)
    error = abs(r.compliance[-1]/(load**2*area*length**3/(4*stiffness*fraction)) - 1)
    print(f"K5 nx = {nx}: {r.reason} after {r.iteration_count}, residual {r.optimality_residual[-1]:.2e}, C {error:.1e}")
    assert r.reason == "optimal" and r.optimality_residual[-1] <= 5e-3
    assert error <= 1e-4
