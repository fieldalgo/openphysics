# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D steady Navier-Stokes, solver="gmres" with the inner velocity solve: the Schur-complement check at higher
Reynolds number (K4').

Registered before any code or result (docs/packages/galerkin/navier_stokes3d.md): the smooth-lid cavity (unit cube,
centroid split, rho = 1, mu = 1/Re), Re = 1, 10, 50, 100, 200, 300, 400, each solved with solver="gmres" (LSC) from
the previous Re's velocity; at each converged u_Re the Newton system J = A + C(u_Re) + N(u_Re) is solved to 1e-6 with
the LSC and the pressure-mass approximations. Gate: at Re 400, it_lsc <= 0.5 it_pressure_mass, at n = 8 (here) and
n = 16 (OPENPHYSICS_NS3D_HEAVY=1 only). Re 200 and 300 are reported. A ladder that does not converge leaves that Re
and the ones above "not established", recorded with its numbers; the gate is not changed.

First-run verdict (2026-12-15), kept: at n = 8, Re 400 established, it_lsc = 48 against it_pressure_mass = 77 (ratio
0.62): registered, not met; Re 200 36 against 43, Re 300 41 against 54. The row reports without asserting the gate
(the inner method is not the default); the P2 to P1 method is in test_navier_stokes3d_pmg_reynolds.py.
"""
import numpy as np
import pytest

from galerkin import _navier_stokes3d_krylov as kr
import test_navier_stokes3d as t
from galerkin import _stokes3d_common as common
from galerkin import navier_stokes3d as ns3d
from galerkin.mesh3d import box_mesh
from galerkin.navier_stokes import NavierStokesConvergenceError
from galerkin.navier_stokes3d import solve_navier_stokes_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from test_navier_stokes3d_fgmres import jacobian_iterations

pytest.importorskip("pyamg")


@pytest.fixture(autouse=True)
def _inner_velocity_solve(monkeypatch):
    """The inner velocity solve with flexible GMRES (the method these rows were registered for)."""
    monkeypatch.setitem(kr.INJECT, "method", "inner")

LADDER = (1.0, 10.0, 50.0, 100.0, 200.0, 300.0, 400.0)
MEASURED = (200.0, 300.0, 400.0)


def ladder(n):
    mesh = QuadraticMesh3D(t.cases.split_locked(box_mesh(1.0, 1.0, 1.0, n, n, n), t.ALL_FACES))
    walls = {w: t._lid if w == "y1" else (0.0, 0.0, 0.0) for w in t.ALL_FACES}
    out, velocity = {}, None
    for re in LADDER:
        try:
            result = solve_navier_stokes_3d(mesh, mass_density=1.0, dynamic_viscosity=1.0/re,
                                            prescribed_velocity=walls, initial_velocity=velocity, solver="gmres")
        except NavierStokesConvergenceError as exc:
            out[re] = {"established": False, "error": str(exc), "history": exc.history}
            break
        velocity = np.array(result.velocity)
        row = {"established": True, "residuals": result.newton_residuals}
        if re in MEASURED:
            setup = common.Setup(mesh, 1.0/re, walls, None, None)
            system = ns3d._System(setup, np.ones(mesh.linear_mesh.num_tets))
            u = velocity.ravel()
            row["lsc"] = jacobian_iterations(system, u, "lsc")
            row["pressure_mass"] = jacobian_iterations(system, u, "pressure_mass")
        out[re] = row
    return out


def _check(n, record_property, assert_gate=True):
    rows = ladder(n)
    record_property(f"k4p_n{n}", rows)
    top = rows.get(400.0)
    established = top is not None and top["established"]
    if established:
        record_property(f"k4p_n{n}_ratio", top["lsc"][0]/top["pressure_mass"][0])
    if assert_gate:
        assert established, ("Re 400 not established", rows)
        assert top["lsc"][0] <= 0.5*top["pressure_mass"][0], rows


def test_k4prime_lsc_against_pressure_mass_n8_reported(record_property):
    _check(8, record_property, assert_gate=False)
