# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Amendment 3 of the flow residual-scale registration: the 3D GMRES solves weigh the continuity rows by
max|F| / max|B| (galerkin._navier_stokes3d_krylov), so a small mu / L no longer leaves the momentum rows
unresolved. split_locked 4^3 unit cube, U = 1.

R1: closed Couette u = (y, 0, 0) on every face, rho = 10 mu, mu = 1e-6 and 1e-8, zero and Stokes start: converges,
velocity within 1e-7 of the direct solve. The transient version (dt 0.1, 3 steps, zero start) within 1e-8.
R2: the lid cavity (16 x(1-x) z(1-z) on y1, rho = 100 mu), the same mu and starts, within 1e-7 of direct.

Before (one bound over the residual's parts, then per-part stop without the row weight): the Couette zero start
at mu = 1e-6 and every Couette start at 1e-8 were refused (Newton stagnated at 2.3e-2), or, before the per-part
stop, accepted 3.0e-5 from direct; the lid zero start stopped 4.6e-6 and 3.1e-6 from direct; the transient Couette
from rest was refused at every mu (GMRES reached 1000 iterations). With the row weight removed (c = 1), R1 fails.

Registered, not met: the transient Couette started from its exact (steady Stokes) solution is refused before and
after, at every mu including 1 (GMRES reached 1000 iterations, relative residual 0.2, target 1.0e-12). The step's
residual is then at rounding level, and the forcing floor 1e-12 is relative to that right-hand side. The test
asserts the named refusal, so a change shows.
"""
import numpy as np
import pytest

import flow_scaling_cases as fc
import test_stokes3d
from galerkin.mesh3d import box_mesh
from galerkin.navier_stokes3d import solve_navier_stokes_3d
from galerkin.transient_navier_stokes3d import TransientNavierStokes3DConvergenceError, solve_transient_navier_stokes_3d

pytest.importorskip("pyamg")


def _couette(x, *t):
    return np.column_stack([x[:, 1], 0 * x[:, 0], 0 * x[:, 0]])


CASES = {"couette": ({f: _couette for f in fc.FACES}, 10.0), "lid": (fc._lid3d(1.0, 1.0), 100.0)}


@pytest.fixture(scope="module")
def mesh():
    return test_stokes3d.split_locked(box_mesh(1.0, 1.0, 1.0, 4, 4, 4), fc.FACES)


def _steady(mesh, case, mu, solver, start=None):
    walls, ratio = CASES[case]
    kw = {} if start is None else {"initial_velocity": start}
    return solve_navier_stokes_3d(mesh, mass_density=ratio * mu, dynamic_viscosity=mu, prescribed_velocity=walls,
                                  solver=solver, **kw)


@pytest.mark.parametrize("start", ["zero", "stokes"])
@pytest.mark.parametrize("mu", [1e-6, 1e-8], ids=str)
@pytest.mark.parametrize("case", ["couette", pytest.param("lid", marks=pytest.mark.slow)])   # lid: slow list
def test_a3_steady_gmres_resolves_momentum_at_small_viscosity(mesh, case, mu, start, record_property):
    direct = _steady(mesh, case, mu, "direct")
    gmres = _steady(mesh, case, mu, "gmres", np.zeros(direct.velocity.shape) if start == "zero" else None)
    difference = float(np.max(np.abs(gmres.velocity - direct.velocity)))
    record_property("difference", difference)
    record_property("newton_residuals", list(gmres.newton_residuals))
    print(case, mu, start, difference, len(gmres.newton_residuals))
    assert difference <= fc.PROMISE["steady"] and fc.final_residual(gmres) <= 1e-10


def _transient(mesh, mu, solver, start):
    return solve_transient_navier_stokes_3d(mesh, mass_density=10.0 * mu, dynamic_viscosity=mu,
                                            time=np.linspace(0.0, 0.3, 4), initial_velocity=start,
                                            prescribed_velocity=CASES["couette"][0], solver=solver)


def _rest(x):
    return np.zeros((len(x), 3))


@pytest.mark.slow
@pytest.mark.parametrize("mu", [1e-6, 1e-8], ids=str)
def test_a3_transient_gmres_couette_from_rest(mesh, mu, record_property):
    direct, gmres = _transient(mesh, mu, "direct", _rest), _transient(mesh, mu, "gmres", _rest)
    difference = float(np.max(np.abs(gmres.velocity - direct.velocity)))
    record_property("difference", difference)
    print(mu, difference)
    assert difference <= fc.PROMISE["transient"] and max(gmres.newton_residuals) <= 1e-10


@pytest.mark.slow
def test_a3_transient_gmres_couette_from_its_solution_registered_not_met(mesh, record_property):
    direct = _transient(mesh, 1e-6, "direct", _couette)
    assert float(np.max(np.abs(direct.velocity[-1] - direct.velocity[0]))) <= 1e-12        # the start is steady
    with pytest.raises(TransientNavierStokes3DConvergenceError, match="GMRES reached") as info:
        _transient(mesh, 1e-6, "gmres", _couette)
    record_property("registered_not_met", str(info.value))
    print("registered, not met:", info.value)
