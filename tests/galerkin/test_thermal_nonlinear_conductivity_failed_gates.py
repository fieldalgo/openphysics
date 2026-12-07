# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The registered gates of tests/galerkin/test_thermal_nonlinear_conductivity.py that FAIL, asserted as registered.

Registered 2026-12-07 before the results (HQ work/openphysics-galerkin-thermal-nonlinear-k.md), dT the fixed
temperature difference, rectangle_mesh with 2 cells across:
- N1 Kirchhoff slab, linear k, (n, 2), n = 8, 16, 32, 64: finest <= 1e-6 dT and every successive order
  >= 1.8, or <= 1e-9 dT at every n (measured 3.4e-6; orders 0.95, 0.92, 0.99);
- N2 the same slab, exponential k: every successive order >= 1.8 (1.52, 1.28, 1.13);
- N4 axisymmetric shell (n, 2): every successive order >= 1.8 (1.51, 1.31, 1.17);
- N7 with the exact derivative, on N1, N2 and N5 with radiation: r_(k+1) <= 10 r_k^2 once r_k < 1e-2, until the
  floor (> 1e-14) (constants up to 3650 on N1, 19 with radiation).
The meshes refine x only (the documented cause). This file fails; it is kept as its own commit outside the landing
batch (the coordinating session's rule for failed gates). Do not change the numbers here.
"""

import math

import numpy as np

from galerkin.mesh import rectangle_mesh
from galerkin.thermal import ThermalConductivityModel, solve_steady_heat

K0, B, T0 = 10.0, 2e-3, 300.0
LINEAR = ThermalConductivityModel(lambda t: K0*(1+B*(t-T0)), (200.0, 800.0),
                                  derivative=lambda t: np.full_like(t, K0*B))
EXPONENTIAL = ThermalConductivityModel(lambda t: K0*np.exp(B*(t-T0)), (200.0, 800.0),
                                       derivative=lambda t: K0*B*np.exp(B*(t-T0)))


def _linear_exact(x):
    u = K0*((600.0-T0)+B*(600.0-T0)**2/2)*x
    return T0+(-1+np.sqrt(1+2*B*u/K0))/B


def _exponential_exact(x):
    u = K0*(np.exp(B*(600.0-T0))-1)/B*x
    return T0+np.log(1+B*u/K0)/B


def _slab(model, n):
    mesh = rectangle_mesh(1.0, 0.1, n, 2)
    x = mesh.nodes[:, 0]
    fixed = {**{int(i): 300.0 for i in np.flatnonzero(x == 0)}, **{int(i): 600.0 for i in np.flatnonzero(x == 1.0)}}
    return mesh, solve_steady_heat(mesh, thermal_conductivity=model, prescribed_temperature=fixed)


def _ladder(model, exact):
    errors = []
    for n in (8, 16, 32, 64):
        mesh, result = _slab(model, n)
        errors.append(float(np.max(np.abs(np.asarray(result.temperature)-exact(mesh.nodes[:, 0]))))/300.0)
    return errors


def _orders(errors):
    return [math.log2(a/b) for a, b in zip(errors, errors[1:])]


def test_n1_kirchhoff_slab_linear_k():
    errors = _ladder(LINEAR, _linear_exact)
    assert (errors[-1] <= 1e-6 and min(_orders(errors)) >= 1.8) or max(errors) <= 1e-9, errors


def test_n2_kirchhoff_slab_exponential_k_order():
    assert min(_orders(_ladder(EXPONENTIAL, _exponential_exact))) >= 1.8


def test_n4_axisymmetric_shell_order():
    errors = []
    for n in (8, 16, 32, 64):
        mesh = rectangle_mesh(0.5, 0.1, n, 2)
        mesh.nodes[:, 0] += 0.5
        r = mesh.nodes[:, 0]
        fixed = {**{int(i): 600.0 for i in np.flatnonzero(r == 0.5)}, **{int(i): 300.0 for i in np.flatnonzero(r == 1.0)}}
        result = solve_steady_heat(mesh, thermal_conductivity=LINEAR, prescribed_temperature=fixed,
                                   coordinate_system="axisymmetric")
        u = K0*((600.0-T0)+B*(600.0-T0)**2/2)*np.log(r)/np.log(0.5)
        exact = T0+(-1+np.sqrt(1+2*B*u/K0))/B
        errors.append(float(np.max(np.abs(np.asarray(result.temperature)-exact)))/300.0)
    assert min(_orders(errors)) >= 1.8, errors


def _quadratic(history):
    return all(c <= 10*a*a for a, c in zip(history, history[1:]) if a < 1e-2 and c > 1e-14)


def test_n7_quadratic_on_n1_n2_and_n5_with_radiation():
    for model in (LINEAR, EXPONENTIAL):
        for n in (8, 16, 32, 64):
            assert _quadratic(_slab(model, n)[1].newton_residuals)
    mesh = rectangle_mesh(1.0, 0.5, 16, 8)
    fixed = {int(i): 300.0 for i in np.flatnonzero(mesh.nodes[:, 0] == 0)}
    result = solve_steady_heat(mesh, thermal_conductivity=EXPONENTIAL, prescribed_temperature=fixed,
                               heat_source_density=5e3, convection={"right": (20.0, 280.0)},
                               radiation={"top": (0.7, 280.0)})
    assert _quadratic(result.newton_residuals)
