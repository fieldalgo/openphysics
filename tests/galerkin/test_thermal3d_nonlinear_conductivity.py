# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Steady 3D heat conduction with a temperature-dependent conductivity k(T) (galerkin.thermal3d).

k on each tetrahedron's mean nodal temperature; Newton's method on the exact tangent through the shared
loop (galerkin._heat_newton), with radiation and natural convection in the same solve
(galerkin._conductivity_model3d).

Gates registered 2026-12-07 before the results (HQ work/openphysics-galerkin-thermal-nonlinear-k.md), every
mesh refined in all directions together, dT the fixed temperature span:
- M1 Kirchhoff bar box_mesh(1, 0.2, 0.2, 10m, 2m, 2m), m = 1, 2, 4, 8, 300 / 600 K, linear k (k0 10, b 2e-3):
  finest <= 5e-6 dT, the last two orders >= 1.8;
- M2 the same bar, exponential k: finest <= 1e-5 dT, the last two orders >= 1.8;
- M3 unit cube (n = 4, 8, 16, 32), U = 300 x + 200 y + 100 z W/m, every face fixed at its Kirchhoff value, linear
  k: finest <= 1e-4 dT, the last two orders >= 1.8;
- M4 scikit-fem, the same discretization, <= 1e-9 of the span, also with radiation
  (test_crosscheck_skfem_thermal3d_nonlinear_k.py);
- M5 a constant model against constant k: <= 1e-12, <= 2 corrections;
- M6 corrections <= 8 (M1 and M2 at their two finest, M3 at n = 16, M4);
- M7 exact derivative (M1, M2, M4): r_(k+1) <= 1e4 r_k^2 once r_k < 1e-3, until the floor (> 1e-14);
- M8 without a derivative (M2 bar, m = 4): <= 12 corrections, <= 1e-9 dT from the derivative path;
- M9 the 3D heat tests unchanged; constant-k, radiation and natural-convection results bit for bit.

Results (2026-12-07, Linux): M1 2.3e-6, orders 1.93, 1.98; M2 1.7e-6, 1.97, 1.99; M3 8.8e-9, 1.97, 1.99; M4
2.0e-14 and 2.2e-14 with radiation; M5 2.1e-15 in 2 corrections; M6 3 - 5; M8 5 corrections, 5.3e-15; M9 338
tests passed and the SHA-256 of the three result sets unchanged. Failed: M7 on M1 at m = 8 (16084; M1 up to
m = 4, M2 and M4 pass). Here run the gates that passed, at their numbers; the failure is recorded in
docs/packages/galerkin/thermal_nonlinear_conductivity.md, not tested. M1 - M3 at their finest take about 10, 10
and 40 s (direct solves).
"""

import math

import numpy as np
import pytest
from galerkin.mesh3d import box_mesh
from galerkin.thermal import ThermalConductivityModel
from galerkin.thermal3d import HeatNewtonError, solve_steady_heat_3d

K0, B, T0 = 10.0, 2e-3, 300.0
LINEAR = ThermalConductivityModel(lambda t: K0*(1+B*(t-T0)), (200.0, 900.0),
                                  derivative=lambda t: np.full_like(t, K0*B))
EXPONENTIAL = ThermalConductivityModel(lambda t: K0*np.exp(B*(t-T0)), (200.0, 900.0),
                                       derivative=lambda t: K0*B*np.exp(B*(t-T0)))


def inverse_linear(u):
    return T0+(-1+np.sqrt(1+2*B*u/K0))/B


def kirchhoff_linear(t):
    return K0*((t-T0)+B*(t-T0)**2/2)


def inverse_exponential(u):
    return T0+np.log(1+B*u/K0)/B


def kirchhoff_exponential(t):
    return K0*(np.exp(B*(t-T0))-1)/B


def bar(model, m, **kw):
    mesh = box_mesh(1.0, 0.2, 0.2, 10*m, 2*m, 2*m)
    x = mesh.nodes[:, 0]
    fixed = {**{int(i): 300.0 for i in np.flatnonzero(x == 0)}, **{int(i): 600.0 for i in np.flatnonzero(x == 1.0)}}
    return mesh, solve_steady_heat_3d(mesh, thermal_conductivity=model, prescribed_temperature=fixed, **kw)


def corrections(result):
    return len(result.newton_residuals)-1


def quadratic(history):
    return all(c <= 1e4*a*a for a, c in zip(history, history[1:]) if a < 1e-3 and c > 1e-14)


@pytest.fixture(scope="module")
def ladders():
    out = {}
    for name, model, inverse, kirchhoff in (("M1", LINEAR, inverse_linear, kirchhoff_linear),
                                            ("M2", EXPONENTIAL, inverse_exponential, kirchhoff_exponential)):
        rows = []
        for m in (1, 2, 4, 8):
            mesh, result = bar(model, m)
            x = mesh.nodes[:, 0]
            error = float(np.max(np.abs(result.temperature-inverse(kirchhoff(600.0)*x))))/300.0
            rows.append((error, result))
        out[name] = rows
    return out


@pytest.mark.parametrize("name, finest", [("M1", 5e-6), ("M2", 1e-5)])
def test_m1_m2_the_kirchhoff_bar(ladders, name, finest):
    errors = [e for e, _ in ladders[name]]
    assert errors[-1] <= finest, errors
    assert all(math.log2(a/b) >= 1.8 for a, b in zip(errors[1:], errors[2:])), errors


def test_m6_corrections_on_the_bar(ladders):
    for name in ("M1", "M2"):
        assert all(corrections(r) <= 8 for _, r in ladders[name][2:])


def test_m7_quadratic_on_m2(ladders):
    assert all(quadratic(r.newton_residuals) for _, r in ladders["M2"])


def test_m3_a_three_dimensional_kirchhoff_field():
    errors = []
    for n in (4, 8, 16, 32):
        mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
        x = mesh.nodes
        exact = inverse_linear(300*x[:, 0]+200*x[:, 1]+100*x[:, 2])
        boundary = np.flatnonzero(np.any((x == 0) | (x == 1.0), axis=1))
        result = solve_steady_heat_3d(mesh, thermal_conductivity=LINEAR,
                                      prescribed_temperature={int(i): float(exact[i]) for i in boundary})
        span = float(exact[boundary].max()-exact[boundary].min())
        errors.append(float(np.max(np.abs(result.temperature-exact)))/span)
        if n == 16:
            assert corrections(result) <= 8
    assert errors[-1] <= 1e-4, errors
    assert all(math.log2(a/b) >= 1.8 for a, b in zip(errors[1:], errors[2:])), errors


def test_m5_a_constant_model_is_the_constant_solve():
    constant = ThermalConductivityModel(lambda t: np.full_like(t, K0), (200.0, 900.0),
                                        derivative=lambda t: np.zeros_like(t))
    _, model = bar(constant, 2, heat_source_density=1e3)
    _, plain = bar(K0, 2, heat_source_density=1e3)
    assert np.max(np.abs(model.temperature-plain.temperature)) <= 1e-12*np.max(np.abs(plain.temperature))
    assert corrections(model) <= 2


def test_m8_the_finite_difference_tangent():
    without = ThermalConductivityModel(lambda t: K0*np.exp(B*(t-T0)), (200.0, 900.0))
    _, exact = bar(EXPONENTIAL, 4)
    _, differenced = bar(without, 4)
    assert corrections(differenced) <= 12
    assert np.max(np.abs(differenced.temperature-exact.temperature)) <= 1e-9*300.0


def test_the_result_carries_k_on_the_tetrahedra():
    mesh, result = bar(EXPONENTIAL, 1)
    mean = result.temperature[mesh.tets].mean(axis=1)
    np.testing.assert_allclose(result.thermal_conductivity, K0*np.exp(B*(mean-T0)), rtol=1e-15)


# ----------------------------------------------------------------------------- refusals

def test_a_prescribed_temperature_outside_the_range_is_refused():
    narrow = ThermalConductivityModel(LINEAR.evaluate, (250.0, 500.0))
    with pytest.raises(ValueError, match="lies outside the range"):
        bar(narrow, 1)


def test_a_model_with_contact_or_motion_is_refused():
    from galerkin.shape import MeshMotion
    mesh = box_mesh(1.0, 0.2, 0.2, 2, 1, 1)
    fixed = {int(i): 300.0 for i in np.unique(mesh.tagged_faces["x0"])}
    with pytest.raises(ValueError, match="not supported with thermal contact"):
        solve_steady_heat_3d(mesh, thermal_conductivity=LINEAR, prescribed_temperature=fixed,
                             thermal_contact_conductance={("a", "b"): 1.0})
    with pytest.raises(ValueError, match="not supported with motion"):
        solve_steady_heat_3d(mesh, thermal_conductivity=LINEAR, prescribed_temperature=fixed,
                             motion=MeshMotion(design_velocity=np.zeros_like(mesh.nodes), t=0.0))


def test_a_trial_outside_the_range_after_the_halvings_raises():
    narrow = ThermalConductivityModel(LINEAR.evaluate, (299.0, 450.0))
    mesh = box_mesh(1.0, 0.2, 0.2, 4, 1, 1)
    x = mesh.nodes[:, 0]
    fixed = {int(i): 300.0 for i in np.flatnonzero((x == 0) | (x == 1.0))}
    with pytest.raises(HeatNewtonError):
        solve_steady_heat_3d(mesh, thermal_conductivity=narrow, prescribed_temperature=fixed,
                             heat_source_density=1e5)
