# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.transient_navier_stokes3d with solver="gmres" against the direct solve (registered before the code).

T1, per case: every step's normalized residual <= 1e-10; velocity, pressure and wall-force max differences against
the direct solve, at every instant, <= 1e-8 of their scales. Cases: the Beltrami flow TB of
test_transient_navier_stokes3d.py at n = 4 (8 steps of T/8) and n = 8 (4 steps of T/16), and a new channel start-up K
(2 x 1 x 0.5, no-slip on y, slip on z, rho = 1, mu = 0.1, the plane Poiseuille tractions of G = 1 from rest, 6 steps
of 0.05). The pressure clause was first registered, not met on TB (1.2e-8 and 1.7e-8, when each Newton system was
solved for the whole iterate); since the Newton systems are solved for the correction it is met and asserted (see
docs/packages/galerkin/transient_navier_stokes3d.md). T5: the identity Schur complement needs at least 3 times the LSC iterations (the cap is set to 3 times the LSC
mean, so a stall shows it). The iteration growth (T3), time orders (T2) and size (T4) are study runs.
"""
import numpy as np
import pytest

import test_navier_stokes3d as steady
import test_transient_navier_stokes3d as tb
from galerkin import _amg
from galerkin import _navier_stokes3d_krylov as krylov
from galerkin import transient_navier_stokes3d as tns
from galerkin.mesh3d import box_mesh
from galerkin.transient_navier_stokes3d import TransientNavierStokes3DConvergenceError, solve_transient_navier_stokes_3d

pytest.importorskip("pyamg")


def _tb(n, steps, k):
    dt = 1.0/steps
    return tb.tb_mesh(n), dict(mass_density=tb.RHO, dynamic_viscosity=tb.MU, time=np.linspace(0.0, k*dt, k + 1),
                               initial_velocity=steady.beltrami_velocity, prescribed_velocity={"walls": tb.tb_velocity},
                               traction={"z1": tb.tb_traction_z1})


def _channel_traction(sign):
    def t(x, _t):
        p = 2.0 - x[:, 0]
        return sign*np.column_stack([-p, (1 - 2*x[:, 1])/2, 0*p])
    return t


def _k(n=4, steps=6):
    walls = {"y0": (0.0, 0.0, 0.0), "y1": (0.0, 0.0, 0.0), "z0": (None, None, 0.0), "z1": (None, None, 0.0)}
    return box_mesh(2.0, 1.0, 0.5, 2*n, n, max(1, n//2)), dict(
        mass_density=1.0, dynamic_viscosity=0.1, time=np.linspace(0.0, 0.05*steps, steps + 1),
        initial_velocity=lambda x: np.zeros((len(x), 3)), prescribed_velocity=walls,
        traction={"x0": _channel_traction(-1.0), "x1": _channel_traction(+1.0)})


CASES = {"TB n4 8 x T/8": lambda: _tb(4, 8, 8), "TB n8 4 x T/16": lambda: _tb(8, 16, 4), "K n4 6 x 0.05": _k}
#: the TB n = 8 case runs in test_transient_navier_stokes3d_gmres_n8.py (each file under two minutes)
HERE = ("TB n4 8 x T/8", "K n4 6 x 0.05")


def compare(name):
    mesh, kwargs = CASES[name]()
    direct = solve_transient_navier_stokes_3d(mesh, **kwargs)
    iterate = solve_transient_navier_stokes_3d(mesh, solver="gmres", **kwargs)
    v_scale, p_scale = np.max(np.abs(direct.velocity)), np.max(np.abs(direct.pressure))
    wall = max((float(np.max(np.abs(direct.wall_force[t] - iterate.wall_force[t]))/np.max(np.abs(direct.wall_force[t])))
                for t in direct.wall_force), default=0.0)
    return {"max_residual": max(iterate.newton_residuals),
            "velocity": float(np.max(np.abs(direct.velocity - iterate.velocity))/v_scale),
            "pressure": float(np.max(np.abs(direct.pressure - iterate.pressure))/p_scale),
            "wall_force": wall, "newton_direct": direct.iteration_count, "newton_gmres": iterate.iteration_count,
            "gmres": list(tns.LAST["gmres_iterations"])}


@pytest.mark.parametrize("name", HERE)
def test_t1_agreement_with_the_direct_solve(name, record_property):
    row = compare(name)
    record_property(name, row)
    assert row["max_residual"] <= 1e-10, row
    assert row["newton_gmres"] <= row["newton_direct"] + len(CASES[name]()[1]["time"]) - 1, row   # FT2
    assert row["velocity"] <= 1e-8 and row["wall_force"] <= 1e-8, row
    assert row["pressure"] <= 1e-8, row


def test_t5_identity_schur_needs_three_times_the_iterations(monkeypatch, record_property):
    mesh, kwargs = _tb(8, 16, 2)
    solve_transient_navier_stokes_3d(mesh, solver="gmres", **kwargs)
    lsc = float(np.mean(tns.LAST["gmres_iterations"]))
    monkeypatch.setitem(krylov.INJECT, "schur_identity", True)
    monkeypatch.setitem(krylov.INJECT, "max_iterations", int(np.ceil(3*lsc)))
    stalled = False
    try:
        solve_transient_navier_stokes_3d(mesh, solver="gmres", **kwargs)
        identity = float(np.mean(tns.LAST["gmres_iterations"]))
    except TransientNavierStokes3DConvergenceError as exc:
        stalled, identity = True, None
        assert "iterative linear solve did not converge" in str(exc) and exc.time_index == 1
    record_property("t5", {"lsc_mean": lsc, "identity_mean": identity, "stalled_at_3x": stalled})
    assert stalled or identity >= 3*lsc


def test_a_stall_on_stretched_cells_names_the_cell_shape(monkeypatch):
    # The K channel with its cells squeezed 16 times in z: the stall names the cell shape, not the time step.
    monkeypatch.setitem(krylov.INJECT, "max_iterations", 10)
    _, kwargs = _k()
    mesh = box_mesh(2.0, 1.0, 0.5/16, 8, 4, 2)
    with pytest.raises(TransientNavierStokes3DConvergenceError) as info:
        solve_transient_navier_stokes_3d(mesh, solver="gmres", **kwargs)
    message = str(info.value)
    assert "times its shortest (above 4)" in message and 'use solver="direct"' in message
    assert "smaller time step" not in message


def test_gmres_refusals(monkeypatch):
    mesh, kwargs = _tb(2, 8, 1)
    monkeypatch.setattr(tns, "MAX_GMRES_UNKNOWNS", 10)
    with pytest.raises(ValueError, match="above the gmres limit of 10"):
        solve_transient_navier_stokes_3d(mesh, solver="gmres", **kwargs)
    monkeypatch.undo()
    with pytest.raises(ValueError, match="'direct' or 'gmres'"):
        solve_transient_navier_stokes_3d(mesh, solver="minres", **kwargs)
    with pytest.raises(ValueError, match="applies to solver='gmres' only"):
        solve_transient_navier_stokes_3d(mesh, schur_complement="lsc", **kwargs)
    with pytest.raises(ValueError, match="schur_complement must be one of"):
        solve_transient_navier_stokes_3d(mesh, solver="gmres", schur_complement="identity", **kwargs)

    def missing(option='preconditioner="amg"'):
        raise _amg.AMGUnavailableError(f'{option} needs PyAMG, an optional dependency: pip install "galerkin[amg]"')

    monkeypatch.setattr(_amg, "require", missing)
    with pytest.raises(_amg.AMGUnavailableError, match='solver="gmres"'):
        solve_transient_navier_stokes_3d(mesh, solver="gmres", **kwargs)


def test_pressure_mass_schur_agrees_with_the_direct_solve():
    mesh, kwargs = _tb(4, 8, 2)
    direct = solve_transient_navier_stokes_3d(mesh, **kwargs)
    iterate = solve_transient_navier_stokes_3d(mesh, solver="gmres", schur_complement="pressure_mass", **kwargs)
    assert max(iterate.newton_residuals) <= 1e-10
    assert np.max(np.abs(direct.velocity - iterate.velocity)) <= 1e-8*np.max(np.abs(direct.velocity))
