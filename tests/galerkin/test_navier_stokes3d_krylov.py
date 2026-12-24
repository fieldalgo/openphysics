# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D steady Navier-Stokes with solver="gmres": accuracy against the direct solve (K1 a, b), the injected
discrimination (K4 b), the out-of-range paths (K6) and the structure (K7).

The criteria were registered before any code or result; see docs/packages/galerkin/navier_stokes3d.md. The mesh
(K2), Reynolds-number (K3, K4 a) and order (K1 c) checks are in test_navier_stokes3d_krylov_mesh.py,
test_navier_stokes3d_krylov_reynolds.py, test_navier_stokes3d_krylov_pressure_mass.py,
test_navier_stokes3d_krylov_orders.py and test_navier_stokes3d_krylov_orders_beltrami.py.
"""
import sys

import numpy as np
import pytest

import test_navier_stokes3d as t
from galerkin import _navier_stokes3d_krylov as kr
from galerkin import navier_stokes3d as ns3d
from galerkin.navier_stokes import NavierStokesConvergenceError
from galerkin.navier_stokes3d import solve_navier_stokes_3d

pytest.importorskip("pyamg")


def _cases(**kwargs):
    """K1 cases: name -> (result with kwargs, the same with the direct solver)."""
    out = {}
    out["M n4"] = (t.solve_m(4, 20.0, **kwargs)[0], t.solve_m(4, 20.0)[0])
    out["B n4"] = (t.solve_b(4, 10.0, **kwargs)[0], t.solve_b(4, 10.0)[0])
    for name in ("developing_duct", "lid_cavity"):
        mesh = t.case_mesh(name)
        out[name] = (_solve_case(name, mesh, **kwargs), t.solve_case(name, mesh))
    for label, rho in (("P", 100.0), ("D", 100.0)):
        mesh, base = t._stokes_pairs(rho)[label]
        out[label] = (solve_navier_stokes_3d(mesh, mass_density=rho, **base, **kwargs),
                      solve_navier_stokes_3d(mesh, mass_density=rho, **base))
    return out


def _solve_case(name, mesh, **kwargs):
    if name == "developing_duct":
        walls = {"x0": t._inflow, **{w: (0.0, 0.0, 0.0) for w in ("y0", "y1", "z0", "z1")}}
        return solve_navier_stokes_3d(mesh, mass_density=1.0, dynamic_viscosity=0.02, prescribed_velocity=walls,
                                      **kwargs)
    walls = {w: t._lid if w == "y1" else (0.0, 0.0, 0.0) for w in t.ALL_FACES}
    return solve_navier_stokes_3d(mesh, mass_density=1.0, dynamic_viscosity=0.01, prescribed_velocity=walls, **kwargs)


def test_k1_gmres_matches_direct(record_property):
    # Registered: final normalized residual <= 1e-10 and velocity, pressure within 1e-7 (max |diff| / max |direct|).
    out = {}
    for name, (gm, direct) in _cases(solver="gmres").items():
        velocity = float(np.max(np.abs(gm.velocity - direct.velocity))/np.max(np.abs(direct.velocity)))
        pressure = float(np.max(np.abs(gm.pressure - direct.pressure))/np.max(np.abs(direct.pressure)))
        final = gm.newton_residuals[-1] if gm.newton_residuals else 0.0
        out[name] = {"velocity": velocity, "pressure": pressure, "final_residual": final}
    record_property("k1", out)
    assert all(v["final_residual"] <= 1e-10 for v in out.values()), out
    assert all(v["velocity"] <= 1e-7 and v["pressure"] <= 1e-7 for v in out.values()), out


def test_k4b_identity_schur_hits_the_cap(record_property, monkeypatch):
    # Discrimination: with S^-1 replaced by the identity the linear solves must reach the 1,000-iteration cap.
    monkeypatch.setitem(kr.INJECT, "schur_identity", True)
    with pytest.raises(NavierStokesConvergenceError, match="iterative linear solve") as info:
        t.solve_m(8, 20.0, solver="gmres")
    record_property("k4b", str(info.value))


def test_k6_iteration_cap_raises_with_history(monkeypatch):
    monkeypatch.setitem(kr.INJECT, "max_iterations", 10)
    with pytest.raises(NavierStokesConvergenceError, match="solver=\"direct\"") as info:
        t.solve_m(4, 20.0, solver="gmres")
    assert isinstance(info.value.history, tuple)


def _plane_poiseuille(aspect):
    """The extruded plane Poiseuille flow in a 2 x 1 x 1/aspect box with (8, 8, 8) cells (y/z cell ratio aspect)."""
    from galerkin.mesh3d import box_mesh

    def traction(sign):
        def f(x):
            p = 2.0 - x[:, 0]
            shear = (1 - 2*x[:, 1])/2
            return np.column_stack([p, -shear, 0*p]) if sign < 0 else np.column_stack([-p, shear, 0*p])
        return f
    walls = {"y0": (0.0, 0.0, 0.0), "y1": (0.0, 0.0, 0.0), "z0": (None, None, 0.0), "z1": (None, None, 0.0)}
    return box_mesh(2.0, 1.0, 1.0/aspect, 8, 8, 8), dict(
        mass_density=1.0, dynamic_viscosity=0.05, prescribed_velocity=walls,
        traction={"x0": traction(-1), "x1": traction(+1)})


def test_cell_stretch_is_the_largest_edge_ratio():
    from galerkin.mesh3d import box_mesh
    assert kr.cell_stretch(box_mesh(1.0, 1.0, 1.0, 2, 2, 2)) == pytest.approx(np.sqrt(3.0), rel=1e-12)
    assert kr.cell_stretch(_plane_poiseuille(16)[0]) > kr.STRETCH_LIMIT > kr.cell_stretch(_plane_poiseuille(1)[0])


def test_a_stall_on_stretched_cells_names_the_cell_shape(monkeypatch):
    # The stall on cells stretched beyond 4:1 is reported as such, not as a Reynolds-number problem.
    monkeypatch.setitem(kr.INJECT, "max_iterations", 10)
    mesh, kwargs = _plane_poiseuille(16)
    with pytest.raises(NavierStokesConvergenceError) as info:
        solve_navier_stokes_3d(mesh, solver="gmres", **kwargs)
    message = str(info.value)
    assert "times its shortest (above 4)" in message and 'use solver="direct"' in message
    assert "Reynolds" not in message


def test_a_stall_on_regular_cells_keeps_the_reynolds_advice(monkeypatch):
    monkeypatch.setitem(kr.INJECT, "max_iterations", 10)
    mesh, kwargs = _plane_poiseuille(1)
    with pytest.raises(NavierStokesConvergenceError, match="raise the Reynolds number gradually"):
        solve_navier_stokes_3d(mesh, solver="gmres", **kwargs)


@pytest.mark.parametrize("side", [1.0, 1e-3])
@pytest.mark.parametrize("kwargs", [dict(solver="gmres"), dict(solver="gmres", schur_complement="pressure_mass"),
                                    dict(solver="gmres", velocity_block="two_level")], ids=["lsc", "pm", "two_level"])
def test_a_liquid_at_rest_under_gravity_stays_at_rest(side, kwargs, record_property):
    # A closed box of water under gravity: the load is balanced by the pressure -rho g z alone and the exact velocity
    # is zero. Before the pressure-balance check GMRES left a velocity error of order eta ||b|| / |F| that the
    # continuity part of the normalized residual never accepted ("Newton stagnated" at side 1e-3, a GMRES stall at 1).
    from galerkin.mesh3d import box_mesh
    rho, mu, g = 1000.0, 1e-3, 9.81
    mesh = t.cases.split_locked(box_mesh(side, side, side, 3, 3, 3), t.ALL_FACES)
    case = dict(mass_density=rho, dynamic_viscosity=mu, prescribed_velocity={w: (0.0, 0.0, 0.0) for w in t.ALL_FACES},
                body_force_density=(0.0, 0.0, -rho*g))
    direct = solve_navier_stokes_3d(mesh, **case)
    result = solve_navier_stokes_3d(mesh, **case, **kwargs)
    velocity_scale, pressure_scale = rho*g*side**2/mu, rho*g*side
    z = result.mesh.linear_mesh.nodes[:, 2]
    hydrostatic = -rho*g*z + np.mean(result.pressure + rho*g*z)          # the gauge: the same vertex mean
    row = {"velocity": float(np.max(np.abs(result.velocity)))/velocity_scale,
           "velocity_direct": float(np.max(np.abs(direct.velocity)))/velocity_scale,
           "pressure_direct": float(np.max(np.abs(result.pressure - direct.pressure)))/pressure_scale,
           "pressure_hydrostatic": float(np.max(np.abs(result.pressure - hydrostatic)))/pressure_scale}
    record_property(f"rest_{side:g}", row)
    assert row["velocity"] <= 1e-12 and row["pressure_direct"] <= 1e-10 and row["pressure_hydrostatic"] <= 1e-10, row


def test_without_the_pressure_balance_check_the_box_at_rest_stops(monkeypatch):
    # Discrimination of the check above: with it off, the 1 mm box stops as before.
    from galerkin.mesh3d import box_mesh
    monkeypatch.setitem(kr.INJECT, "pressure_balance", False)
    mesh = t.cases.split_locked(box_mesh(1e-3, 1e-3, 1e-3, 3, 3, 3), t.ALL_FACES)
    with pytest.raises(NavierStokesConvergenceError):
        solve_navier_stokes_3d(mesh, mass_density=1000.0, dynamic_viscosity=1e-3, solver="gmres",
                               prescribed_velocity={w: (0.0, 0.0, 0.0) for w in t.ALL_FACES},
                               body_force_density=(0.0, 0.0, -9810.0))


def test_k6_iterative_unknown_limit(monkeypatch):
    assert ns3d.MAX_ITERATIVE_UNKNOWNS == 1_000_000
    monkeypatch.setattr(ns3d, "MAX_ITERATIVE_UNKNOWNS", 10)
    with pytest.raises(ValueError, match="iterative-solve limit"):
        solve_navier_stokes_3d(t.cases.cube(2), mass_density=1.0, dynamic_viscosity=1.0, solver="gmres")


def test_k7_refusals_and_determinism(monkeypatch):
    mesh = t.cases.cube(2)
    kwargs = dict(mass_density=1.0, dynamic_viscosity=1.0)
    with pytest.raises(ValueError, match="solver must be"):
        solve_navier_stokes_3d(mesh, **kwargs, solver="minres")
    with pytest.raises(ValueError, match="gmres' only"):
        solve_navier_stokes_3d(mesh, **kwargs, schur_complement="lsc")
    with pytest.raises(ValueError, match="schur_complement must be"):
        solve_navier_stokes_3d(mesh, **kwargs, solver="gmres", schur_complement="pcd")
    first, _ = t.solve_m(2, 20.0, solver="gmres")
    second, _ = t.solve_m(2, 20.0, solver="gmres")
    assert np.array_equal(first.velocity, second.velocity) and np.array_equal(first.pressure, second.pressure)
    third, _ = t.solve_m(2, 20.0, solver="gmres", schur_complement="pressure_mass")
    assert third.newton_residuals[-1] <= 1e-10
    monkeypatch.setitem(sys.modules, "pyamg", None)
    from galerkin._amg import AMGUnavailableError
    with pytest.raises(AMGUnavailableError, match="galerkin\\[amg\\]"):
        t.solve_m(2, 20.0, solver="gmres")
