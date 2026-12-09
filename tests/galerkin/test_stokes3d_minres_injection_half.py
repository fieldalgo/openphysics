# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Registered injection that breaks the spectral equivalence of the pressure block (a new design made after the
uniform x 100 injection failed its gate).

Scaling the whole lumped pressure mass by 100 raised the D2 n = 8 count only 1.59 times (gate: at least 2, not
met; that clause stays failing in its own test). A constant scale moves the negative eigenvalue cluster of the
preconditioned system toward zero without widening it, which MINRES barely feels. This injection scales the lumped
pressure diagonal by 100 only on the P1 vertices with x < 0.5 - 1e-12 (vertices on x = 0.5 are not scaled), which
widens the cluster about a hundredfold.

Case: D2, mu = 1, n = 8, mesh hash checked first. Velocity block: the default factor. In one process and in this
order: no injection (the denominator), half x 100, uniform x 100; np.random.seed(0) before each solve; counts are
restart-rule totals; one BLAS thread for judgement runs.

Gate: half x 100 total >= 2 times the base total. Reported only: uniform x 100; the same three runs with the first
incomplete factor (drop 1e-4, fill 10); and, on D2 with the region table mu = (1, 3), a pressure block built with
mu = 1 everywhere (a realistic bug, expected to stay nearly undetected).
"""
import numpy as np
import pytest

import test_stokes3d_minres as m
from galerkin import _stokes3d_iterative as iterative
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.stokes3d import solve_stokes_3d

D2_N8 = ("07e997c9fa333963311ae3ca5cd5be663e3d0fa1692bd2fc666d33fdeef6f93d",
         "024005f1da2d94db86ad8e07517d9748065cc2993c7c67c89f4fb257ce85c385",
         "b65437f7b90198828bbfe70d23bc0b1d7267d818ab3a1225abcd2c294a746e7a")


def _total(mesh, kwargs, scale):
    iterative.INJECT["pressure_scale"] = scale
    try:
        np.random.seed(0)
        solve_stokes_3d(mesh, solver="minres", relative_tolerance=m.TOLERANCE, **kwargs)
        return iterative.LAST["iterations"]
    finally:
        iterative.INJECT["pressure_scale"] = 1.0


def _half(mesh):
    x = QuadraticMesh3D(mesh).linear_mesh.nodes[:, 0]
    return np.where(x < 0.5 - 1e-12, 100.0, 1.0)


def _three(mesh, kwargs):
    return {"base": _total(mesh, kwargs, 1.0), "half_x100": _total(mesh, kwargs, _half(mesh)),
            "uniform_x100": _total(mesh, kwargs, 100.0)}


def test_half_domain_pressure_injection_is_detected(record_property):
    mesh, kwargs = m._manufactured(8, False)
    assert m._hashes(mesh) == D2_N8
    out = _three(mesh, kwargs)
    out["factor"] = [iterative.DROP_TOLERANCE, iterative.FILL_FACTOR]
    out["scaled_vertices"] = int(np.sum(_half(mesh) > 1))
    record_property("default_factor", out)
    assert out["half_x100"] >= 2*out["base"], out


@pytest.mark.slow
def test_injection_variants_reported(record_property):
    mesh, kwargs = m._manufactured(8, False)
    assert m._hashes(mesh) == D2_N8
    saved = iterative.DROP_TOLERANCE, iterative.FILL_FACTOR
    iterative.DROP_TOLERANCE, iterative.FILL_FACTOR = 1e-4, 10
    try:
        record_property("first_factor", _three(mesh, kwargs))
    finally:
        iterative.DROP_TOLERANCE, iterative.FILL_FACTOR = saved
    mesh, kwargs = m._manufactured(8, True)
    assert m._hashes(mesh) == D2_N8
    *_, problem = m.system_of(mesh, kwargs)
    tets = QuadraticMesh3D(mesh).linear_mesh.tets.ravel()
    weight = np.repeat(problem.volumes/4, 4)
    right = np.bincount(tets, weights=weight/np.repeat(problem.viscosity, 4), minlength=problem.nv)
    mu_one = np.bincount(tets, weights=weight, minlength=problem.nv)
    record_property("region_table_mu_one", {"base": _total(mesh, kwargs, 1.0),
                                            "mu_one": _total(mesh, kwargs, mu_one/right)})
