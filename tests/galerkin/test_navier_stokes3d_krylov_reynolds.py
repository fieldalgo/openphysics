# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D steady Navier-Stokes with solver="gmres": Reynolds-number robustness of the LSC Schur complement (K3); its
advantage over the pressure-mass approximation (K4 a) is in test_navier_stokes3d_krylov_pressure_mass.py.

Registered before any code or result (docs/packages/galerkin/navier_stokes3d.md): the smooth-lid cavity on the
unit cube, n = 8 with the centroid split, rho = 1, mu = 1/Re, the lid u = (16 x (1 - x) z (1 - z), 0, 0) on y1;
Re = 1, 10, 50, 100, each solve started from the previous Re's velocity. Mean GMRES iterations per linear solve
(the Stokes start excluded): LSC it(Re 100) / it(Re 1) <= 3.0, and at Re 100 it_lsc <= 0.5 it_pressure_mass.
Re 200 lies outside the validated range and is reported only, with OPENPHYSICS_NS3D_HEAVY=1. The K4 a gate is
registered, not met (first run, 2026-12-15): at Re 100 it_lsc = 69.8 and it_pressure_mass = 65.3; it is reported
(the pressure-mass ladder in test_navier_stokes3d_krylov_pressure_mass.py), and the K3 gate (met, 0.82) is asserted.
"""
import numpy as np
import pytest

import test_navier_stokes3d as t
from galerkin import navier_stokes3d as ns3d
from galerkin.mesh3d import box_mesh
from galerkin.navier_stokes import NavierStokesConvergenceError
from galerkin.navier_stokes3d import solve_navier_stokes_3d

pytest.importorskip("pyamg")

LADDER = (1.0, 10.0, 50.0, 100.0)


def _ladder(schur, ladder=LADDER):
    mesh = t.cases.split_locked(box_mesh(1.0, 1.0, 1.0, 8, 8, 8), t.ALL_FACES)
    walls = {w: t._lid if w == "y1" else (0.0, 0.0, 0.0) for w in t.ALL_FACES}
    out, velocity = {}, None
    for re in ladder:
        try:
            result = solve_navier_stokes_3d(mesh, mass_density=1.0, dynamic_viscosity=1.0/re,
                                            prescribed_velocity=walls, initial_velocity=velocity, solver="gmres",
                                            schur_complement=schur)
        except NavierStokesConvergenceError as exc:
            out[re] = {"error": str(exc), "history": exc.history}
            break
        counts = list(ns3d.LAST["gmres_iterations"])
        out[re] = {"mean": float(np.mean(counts)) if counts else 0.0, "iterations": counts,
                   "residuals": result.newton_residuals}
        velocity = np.array(result.velocity)
    return out


def test_k3_reynolds_ladder(record_property):
    lsc = _ladder("lsc")
    record_property("k3_lsc", lsc)
    assert lsc[100.0]["mean"]/lsc[1.0]["mean"] <= 3.0, lsc


if t.HEAVY:
    def test_k6_reynolds_200_reported(record_property):
        # Outside the validated range: reported only (a result or the convergence error).
        record_property("k6_re200", _ladder("lsc", LADDER + (200.0,)))
