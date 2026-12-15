# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D steady Navier-Stokes, solver="gmres": the velocity-block variants tried after the single V-cycle, as test
hooks; this file holds the first, an inner right-preconditioned GMRES with flexible GMRES outside
(_navier_stokes3d_krylov.INJECT["method"] = "inner"), and the shared measures; test_navier_stokes3d_pmg.py holds the
P2 to P1 two-level variant. Neither variant met the registered mesh-independence gate, so solver="gmres" keeps the
single V-cycle and these rows report.

Registered before any code or result (docs/packages/galerkin/navier_stokes3d.md). The mesh-independence measure (K2'):
the outer FGMRES iterations to solve one Jacobian system to a relative residual of 1e-6, the Jacobian taken at the
problem's direct Stokes solution u_S (J = A + C(u_S) + N(u_S), right side f + C(u_S) u_S), for the manufactured case
at rho = 20 and the Beltrami case at rho = 10; gates it(8)/it(4) <= 1.3 and it(16)/it(8) <= 1.2; discrimination: with
a weaker velocity preconditioner the gate must break for at least one case. Accuracy (K1'): the six cases of the
earlier K1 within 1e-7 of direct and the V1 orders within 0.01. Schur check (K4'): the smooth-lid cavity, Re 1 to 400
by continuation with solver="gmres", the Newton system at Re 400 solved with LSC in at most half the iterations of the
pressure-mass approximation. The rows beyond K2' at n = 4, 8 are defined only when OPENPHYSICS_NS3D_HEAVY=1.

First-run verdicts (2026-12-15), kept, for this inner variant: K2' registered, not met: it(8)/it(4) = 84/29 = 2.90
(manufactured) and 55/29 = 1.90 (Beltrami). Discrimination with one inner iteration: the manufactured case broke the
gate (79/37 = 2.14); the Beltrami case ended in an exception (outer cap 1,000 reached at 1.78e-6 > 1e-6). K1' met
(3.6e-9 at most; orders within 1.4e-8). K4' at n = 8: Re 400 established, 48 against 77 (0.62): registered, not met.
"""
import numpy as np
import pytest

import test_navier_stokes3d as t
from galerkin import _navier_stokes3d_krylov as kr
from galerkin import _stokes3d_common as common
from galerkin import navier_stokes3d as ns3d
from galerkin.mesh3d import box_mesh
from galerkin.navier_stokes import NavierStokesConvergenceError
from galerkin.navier_stokes3d import solve_navier_stokes_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D

pytest.importorskip("pyamg")


@pytest.fixture(autouse=True)
def _inner_velocity_solve(monkeypatch):
    """The inner velocity solve with flexible GMRES (the method these rows were registered for)."""
    monkeypatch.setitem(kr.INJECT, "method", "inner")

ETA = 1e-6


def _problem(case, n):
    """(mesh, density, prescribed, traction, force) of the manufactured (rho 20) or Beltrami (rho 10) case."""
    if case == "m":
        velocity, _, _, force, traction = t.manufactured_ns(20.0)
        return QuadraticMesh3D(t.cases.cube(n)), 20.0, {w: velocity for w in t.cases.MANUFACTURED_WALLS}, \
            {"z1": traction}, force
    velocity, _, _, force, traction = t.beltrami(10.0)
    return QuadraticMesh3D(t.beltrami_mesh(n)), 10.0, {w: velocity for w in t.B_WALLS}, {"z1": traction}, force


def jacobian_iterations(system, u, schur="lsc"):
    """Outer iterations (and inner total) to solve the Newton system at u to ETA."""
    problem, setup = system.problem, system.setup
    C = system.oseen(u)
    krylov = kr.Krylov(system, schur)
    _, _, _, outer = krylov.solve(problem.A + C + system.newton_part(u), setup.load + C @ u, ETA)
    return outer, krylov.inner_iterations


def stokes_jacobian_iterations(case, n):
    mesh, rho, prescribed, traction, force = _problem(case, n)
    setup = common.Setup(mesh, 1.0, prescribed, traction, force)
    system = ns3d._System(setup, np.full(mesh.linear_mesh.num_tets, rho))
    u_s, _, _ = system.solve(system.problem.A, setup.load)
    return jacobian_iterations(system, u_s)


def _ratios(case, levels, record_property, label):
    rows = {n: stokes_jacobian_iterations(case, n) for n in levels}
    record_property(label, rows)
    return {n: rows[n][0] for n in levels}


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


def k1prime(record_property, label):
    """K1': the six cases of the earlier K1 against the direct solve; the measured values."""
    from test_navier_stokes3d_krylov import _cases
    out = {}
    for name, (gm, direct) in _cases(solver="gmres").items():
        velocity = float(np.max(np.abs(gm.velocity - direct.velocity))/np.max(np.abs(direct.velocity)))
        pressure = float(np.max(np.abs(gm.pressure - direct.pressure))/np.max(np.abs(direct.pressure)))
        final = gm.newton_residuals[-1] if gm.newton_residuals else 0.0
        out[name] = {"velocity": velocity, "pressure": pressure, "final_residual": final}
    record_property(label, out)
    return out


def k1prime_orders(case, record_property, label):
    from test_navier_stokes3d_krylov_orders import _orders
    solve, rho = (t.solve_m, 20.0) if case == "m" else (t.solve_b, 10.0)
    gm, direct = _orders(solve, rho, solver="gmres"), _orders(solve, rho)
    record_property(label, {"gmres": gm.tolist(), "direct": direct.tolist()})
    return gm, direct


@pytest.mark.parametrize("case", ["m", "b"])
def test_k2prime_iterations_from_n4_to_n8_reported(case, record_property):
    # Registered gate it(8)/it(4) <= 1.3: not met (module docstring); reported.
    it = _ratios(case, (4, 8), record_property, f"k2p_{case}")
    record_property(f"k2p_{case}_ratio", it[8]/it[4])
    assert it[8]/it[4] <= 1.3, it                              # as registered; fails (not for landing)


def test_k2prime_one_inner_iteration_reported(record_property, monkeypatch):
    # Discrimination row (one inner iteration), reported: a linear stall is recorded with its numbers.
    monkeypatch.setitem(kr.INJECT, "inner_max", 1)
    ratios = {}
    for case in ("m", "b"):
        try:
            it = _ratios(case, (4, 8), record_property, f"k2p_discrimination_{case}")
            ratios[case] = it[8]/it[4]
        except kr.LinearStall as exc:
            ratios[case] = {"stall": str(exc)}
    record_property("k2p_discrimination_ratios", ratios)


def test_k2prime_as_first_written_reported(record_property, monkeypatch):
    # Report only (registration-3 addendum 1): the inner solve as first written, SciPy's left-preconditioned GMRES
    # (its rtol bounds the preconditioned residual), on the same measure.
    monkeypatch.setitem(kr.INJECT, "inner", "scipy_left")
    for case in ("m", "b"):
        _ratios(case, (4, 8), record_property, f"k2p_scipy_left_{case}")


if t.HEAVY:
    @pytest.mark.parametrize("case", ["m", "b"])
    def test_k2prime_iterations_to_n16_reported(case, record_property):
        # Not run for the inner method (its n = 4 -> 8 gate was not met); defined for the record.
        it = _ratios(case, (4, 8, 16), record_property, f"k2p_{case}_n16")
        record_property(f"k2p_{case}_n16_ratios", (it[8]/it[4], it[16]/it[8]))

    def test_k1prime_inner(record_property):
        out = k1prime(record_property, "k1p")
        assert all(v["final_residual"] <= 1e-10 and v["velocity"] <= 1e-7 and v["pressure"] <= 1e-7
                   for v in out.values()), out

    @pytest.mark.parametrize("case", ["m", "b"])
    def test_k1prime_inner_orders(case, record_property):
        gm, direct = k1prime_orders(case, record_property, f"k1p_orders_{case}")
        assert gm[0] >= 2.8 and gm[1] >= 1.8 and gm[2] >= 1.8 and np.max(np.abs(gm - direct)) <= 0.01, (gm, direct)

    def test_k4prime_inner_n8_reported(record_property):
        _check(8, record_property)                             # as registered; fails (not for landing)

    @pytest.mark.parametrize("n", [16, 24])
    def test_k5prime_size_time_and_accuracy(n, record_property):
        # Registered: n = 16 <= 3.0 GiB and <= 20 min, n = 24 <= 8 GiB and <= 120 min (the per-row child wrapper
        # measures memory and time); errors and iteration counts are recorded here.
        import time
        t0 = time.perf_counter()
        result, exact = t.solve_m(n, 20.0, solver="gmres")
        counts = list(ns3d.LAST["gmres_iterations"])
        (eu, eg, ep), (nu, ng, np_) = t.cases.errors(result, *exact)
        record_property(f"k5p_n{n}", {
            "unknowns": 3*result.mesh.num_nodes + result.mesh.linear_mesh.num_nodes,
            "seconds": time.perf_counter() - t0, "iterations": counts,
            "start_iterations": ns3d.LAST["gmres_start_iterations"], "nonlinear_steps": result.iteration_count,
            "errors": (eu/nu, eg/ng, ep/np_)})
        assert result.newton_residuals[-1] <= 1e-10
