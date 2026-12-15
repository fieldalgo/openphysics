# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D steady Navier-Stokes, solver="gmres" with the inner velocity solve and flexible GMRES: mesh independence of
the fixed-tolerance iteration count (K2'), its discrimination check, and, with OPENPHYSICS_NS3D_HEAVY=1 only, the
n = 16 rows and the size, time and accuracy rows (K5').

Registered before any code or result (docs/packages/galerkin/navier_stokes3d.md). The measured quantity: the outer
FGMRES iterations to solve one Jacobian system to a relative residual of 1e-6, the Jacobian taken at the problem's
direct Stokes solution u_S (J = A + C(u_S) + N(u_S), right side f + C(u_S) u_S), for the manufactured case at
rho = 20 and the Beltrami case at rho = 10. Gates: it(8)/it(4) <= 1.3 and it(16)/it(8) <= 1.2. Discrimination: with
one inner iteration the gate it(8)/it(4) <= 1.3 must break for at least one case.

First-run verdicts (2026-12-15), kept: K2' registered, not met: it(8)/it(4) = 84/29 = 2.90 (manufactured) and 55/29 =
1.90 (Beltrami). The discrimination row broke the gate for the manufactured case (79/37 = 2.14) and ended in an
exception for the Beltrami case (the outer solve reached its 1,000-iteration cap at 1.78e-6 > 1e-6). The inner method
is therefore not the default (solver="gmres" keeps the single V-cycle) and these rows report without asserting the
gates; the P2 to P1 method that followed is in test_navier_stokes3d_pmg.py.
"""
import numpy as np
import pytest

import test_navier_stokes3d as t
from galerkin import _navier_stokes3d_krylov as kr
from galerkin import _stokes3d_common as common
from galerkin import navier_stokes3d as ns3d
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


@pytest.mark.parametrize("case", ["m", "b"])
def test_k2prime_iterations_from_n4_to_n8_reported(case, record_property):
    # Registered gate it(8)/it(4) <= 1.3: not met (module docstring); reported.
    it = _ratios(case, (4, 8), record_property, f"k2p_{case}")
    record_property(f"k2p_{case}_ratio", it[8]/it[4])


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
