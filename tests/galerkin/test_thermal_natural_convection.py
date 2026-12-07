# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Steady 2D heat with natural convection h(T) = h0 |T - T_ambient|^n, planar and axisymmetric.

Registered on 2026-12-07 before the results (HQ
``work/openphysics-galerkin-thermal2d-convection-nonlinear.md``). k = 2 W/(m K), h0 = 5 W/(m^2 K^(5/4)),
n = 1/4 (the default); closed forms are roots of scalar equations found with brentq (rtol 1e-15).
Every convergence case refines both directions by the same ratio (rectangle_mesh n x n, n = 4, 8, 16,
32; registered before the results). The L2 error is sqrt(int e^2 w / int w) over the rise, e the P1
interpolant of the nodal error, w = 1 (planar) or 2 pi r (axisymmetric), integrated with the seven-point
degree-5 triangle rule.

- M1: planar 1 cm plate, 350 K on the left edge, natural convection to 300 K on the right: linear and
  exact; nodes to 1e-10 of T0 - Ta, outward rate 1e-10 relative, balance 1e-10, <= 10 iterations,
  Newton order >= 1.8.
- M2: M1 with radiation (emissivity 0.8, 300 K) on the right edge: nodes 1e-10, <= 10, order >= 1.8.
- M3: axisymmetric solid cylinder R = 1 cm, length 1 cm, ends insulated, source 1e6 W/m^3, natural
  convection on the side only: T = Ts + Q (R^2 - r^2)/(4k), Q R/2 = h0 (Ts - Ta)^(5/4). L2 orders >= 1.8,
  finest <= 2e-3, <= 20 iterations.
- M4: axisymmetric hollow cylinder 0.5-1 cm, 400 K inside, natural convection outside, no source:
  T = Ti + (Ts - Ti) ln(r/ri)/ln(ro/ri), k (Ti - Ts)/(ro ln(ro/ri)) = h0 (Ts - Ta)^(5/4). M3's criteria,
  <= 10 iterations.
- M5: planar manufactured T = 320 + 20 sin(pi x/2L) cos(pi y/2L): natural convection and the correcting
  flux on the right edge, the field fixed on the others. M3's criteria (<= 20 iterations).
- M6: M1 with the left edge at Ta + 0.01 K: nodes to 1e-10 of 0.01 K, <= 20 iterations (order recorded only).

The Newton order: log r_{k+1} / log r_k over the last two steps whose residuals both exceed 1e-13 (one
step if only one does), as in the 3D test.
"""

import numpy as np
import pytest
from scipy.constants import Stefan_Boltzmann as SIGMA
from scipy.optimize import brentq

from galerkin._radiation3d import RULE_POINTS, RULE_WEIGHTS
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.thermal import solve_steady_heat

K, L, H0, N = 2.0, 1e-2, 5.0, 0.25
T0, TA = 350.0, 300.0
FLOOR = 1e-13
SIZES = (4, 8, 16, 32)


def g(dt):
    return H0 * np.abs(dt) ** N * dt


def root(f, lo, hi):
    return brentq(f, lo, hi, xtol=1e-14, rtol=1e-15, maxiter=500)


def edge_nodes(mesh, tag):
    return np.unique(mesh.boundary_edges[tag])


def newton_record(result, label):
    r = np.asarray(result.newton_residuals, dtype=float)
    pairs = [(r[i], r[i + 1]) for i in range(len(r) - 1) if r[i] > FLOOR and r[i + 1] > FLOOR and r[i] < 1]
    orders = [np.log(b) / np.log(a) for a, b in pairs][-2:]
    print(f"{label}: Newton residuals {[f'{x:.2e}' for x in r]}; iterations {len(r) - 1}; orders {orders}")
    return len(r) - 1, orders


def l2_of_rise(mesh, error, rise, axisymmetric):
    tri = mesh.nodes[mesh.triangles]
    a = tri[:, 1] - tri[:, 0]
    b = tri[:, 2] - tri[:, 0]
    area = 0.5 * np.abs(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0])
    e = error[mesh.triangles] @ RULE_POINTS.T                    # (M, 7)
    r = tri[:, :, 0] @ RULE_POINTS.T
    w = 2 * np.pi * r if axisymmetric else np.ones_like(r)
    num = np.sum(area[:, None] * RULE_WEIGHTS[None, :] * w * e ** 2)
    den = np.sum(area[:, None] * RULE_WEIGHTS[None, :] * w)
    return float(np.sqrt(num / den)) / rise


def balance(result, axisymmetric):
    suffix = "" if axisymmetric else "_per_depth"
    rates = [getattr(result, f"{name}{suffix}") for name in
             ("generated_heat_rate", "reaction_heat_rate", "outward_prescribed_heat_rate",
              "outward_convective_heat_rate", "outward_natural_convective_heat_rate")]
    radiative = getattr(result, f"outward_radiative_heat_rate{suffix}")
    signed = rates[0] + rates[1] - rates[2] - rates[3] - rates[4]
    scale = sum(np.abs(x).sum() for x in rates)
    if radiative is not None:
        signed = signed - radiative
        scale += np.abs(radiative).sum()
    return abs(float(signed.sum())) / scale


def plate(n):
    return rectangle_mesh(L, L, n, n)


def test_m1_planar_plate_is_exact():
    ts = root(lambda s: K * (T0 - s) / L - g(s - TA), TA, T0)
    mesh = plate(4)
    result = solve_steady_heat(mesh, thermal_conductivity=K,
                               prescribed_temperature={int(i): T0 for i in edge_nodes(mesh, "left")},
                               natural_convection={"right": (H0, TA)})
    exact = T0 + (ts - T0) * mesh.nodes[:, 0] / L
    error = np.abs(result.temperature - exact).max() / (T0 - TA)
    rate = float(result.outward_natural_convective_heat_rate_per_depth.sum())
    closed = g(ts - TA) * L
    print(f"M1: nodes {error:.3e}; rate {rate!r} W/m vs {closed!r}; balance {balance(result, False):.3e}")
    assert error <= 1e-10
    assert abs(rate - closed) <= 1e-10 * abs(closed)
    assert balance(result, False) <= 1e-10
    iterations, orders = newton_record(result, "M1")
    assert iterations <= 10 and orders and min(orders) >= 1.8


def test_m2_with_radiation_on_the_same_edge():
    eps = 0.8
    ts = root(lambda s: K * (T0 - s) / L - g(s - TA) - eps * SIGMA * (s ** 4 - TA ** 4), TA, T0)
    mesh = plate(4)
    result = solve_steady_heat(mesh, thermal_conductivity=K,
                               prescribed_temperature={int(i): T0 for i in edge_nodes(mesh, "left")},
                               natural_convection={"right": (H0, TA)}, radiation={"right": (eps, TA)})
    error = np.abs(result.temperature - (T0 + (ts - T0) * mesh.nodes[:, 0] / L)).max() / (T0 - TA)
    print(f"M2: nodes {error:.3e}; balance {balance(result, False):.3e}")
    assert error <= 1e-10
    assert balance(result, False) <= 1e-10
    iterations, orders = newton_record(result, "M2")
    assert iterations <= 10 and orders and min(orders) >= 1.8


def _convergence(label, exact, solve, axisymmetric, max_iterations, rise):
    errors = []
    for n in SIZES:
        mesh, result = solve(n)
        errors.append(l2_of_rise(mesh, result.temperature - exact(mesh.nodes), rise, axisymmetric))
        b = balance(result, axisymmetric)
        print(f"{label} n={n}: L2 / rise {errors[-1]:.3e}; balance {b:.3e}")
        assert b <= 1e-10
        iterations, _orders = newton_record(result, f"{label} n={n}")
        assert iterations <= max_iterations
    observed = [float(np.log2(errors[i] / errors[i + 1])) for i in range(len(SIZES) - 1)]
    print(f"{label}: observed orders {observed}")
    assert min(observed) >= 1.8
    assert errors[-1] <= 2e-3


Q = 1e6


def test_m3_solid_cylinder_held_by_natural_convection_alone():
    R = L
    ts = TA + (Q * R / 2 / H0) ** 0.8
    rise = Q * R ** 2 / (4 * K)

    def solve(n):
        mesh = rectangle_mesh(R, L, n, n)
        return mesh, solve_steady_heat(mesh, thermal_conductivity=K, heat_source_density=Q,
                                       prescribed_temperature={}, natural_convection={"right": (H0, TA)},
                                       coordinate_system="axisymmetric")
    _convergence("M3", lambda x: ts + Q * (R ** 2 - x[:, 0] ** 2) / (4 * K), solve, True, 20, rise)


def _annulus(n, ri, ro, height):
    base = rectangle_mesh(ro - ri, height, n, n)
    nodes = base.nodes.copy()
    nodes[:, 0] += ri
    return Mesh(nodes, base.triangles, base.boundary, base.boundary_edges)


def test_m4_hollow_cylinder_logarithmic_field():
    ri, ro, ti = 0.5 * L, L, 400.0
    ts = root(lambda s: K * (ti - s) / (ro * np.log(ro / ri)) - g(s - TA), TA, ti)

    def solve(n):
        mesh = _annulus(n, ri, ro, L)
        return mesh, solve_steady_heat(mesh, thermal_conductivity=K,
                                       prescribed_temperature={int(i): ti for i in edge_nodes(mesh, "left")},
                                       natural_convection={"right": (H0, TA)}, coordinate_system="axisymmetric")
    exact = lambda x: ti + (ts - ti) * np.log(x[:, 0] / ri) / np.log(ro / ri)
    _convergence("M4", exact, solve, True, 10, ti - ts)


def _mms(x, y):
    return 320 + 20 * np.sin(np.pi * x / (2 * L)) * np.cos(np.pi * y / (2 * L))


def test_m5_planar_manufactured_field():
    c = (np.pi / (2 * L)) ** 2

    def source(points):
        return K * 2 * c * 20 * np.sin(np.pi * points[:, 0] / (2 * L)) * np.cos(np.pi * points[:, 1] / (2 * L))

    def inward(points, normals):
        t = _mms(points[:, 0], points[:, 1])
        dtdx = 20 * (np.pi / (2 * L)) * np.cos(np.pi * points[:, 0] / (2 * L)) * np.cos(np.pi * points[:, 1] / (2 * L))
        return g(t - TA) + K * dtdx * normals[:, 0]

    def solve(n):
        mesh = plate(n)
        fixed = np.unique(np.concatenate([edge_nodes(mesh, t) for t in ("left", "bottom", "top")]))
        return mesh, solve_steady_heat(mesh, thermal_conductivity=K, heat_source_density=source,
                                       prescribed_temperature={int(i): float(_mms(*mesh.nodes[i])) for i in fixed},
                                       natural_convection={"right": (H0, TA)}, inward_heat_flux={"right": inward})
    _convergence("M5", lambda x: _mms(x[:, 0], x[:, 1]), solve, False, 20, 20.0)


def test_m6_near_equilibrium():
    t0 = TA + 0.01
    ts = root(lambda s: K * (t0 - s) / L - g(s - TA), TA, t0)
    mesh = plate(4)
    result = solve_steady_heat(mesh, thermal_conductivity=K,
                               prescribed_temperature={int(i): t0 for i in edge_nodes(mesh, "left")},
                               natural_convection={"right": (H0, TA)})
    error = np.abs(result.temperature - (t0 + (ts - t0) * mesh.nodes[:, 0] / L)).max() / 0.01
    print(f"M6: nodes {error:.3e} of 0.01 K")
    assert error <= 1e-10
    iterations, _orders = newton_record(result, "M6 (order recorded only)")
    assert iterations <= 20


# ----------------------------------------------------------------------------- inputs

def _left(mesh):
    return {int(i): T0 for i in edge_nodes(mesh, "left")}


def test_every_h0_zero_is_the_plain_solve_bit_for_bit():
    for system in ("cartesian", "axisymmetric"):
        mesh = plate(4)
        # the bottom edge: a prescribed temperature on the symmetry axis alone is refused
        common = dict(thermal_conductivity=K, heat_source_density=Q,
                      prescribed_temperature={int(i): T0 for i in edge_nodes(mesh, "bottom")},
                      convection={"right": (10.0, TA)}, coordinate_system=system)
        plain = solve_steady_heat(mesh, **common)
        zero = solve_steady_heat(mesh, **common, natural_convection={"right": (0.0, TA)})
        assert np.array_equal(plain.temperature, zero.temperature)
        suffix = "" if system == "axisymmetric" else "_per_depth"
        assert np.array_equal(getattr(plain, f"reaction_heat_rate{suffix}"), getattr(zero, f"reaction_heat_rate{suffix}"))
        assert not np.any(getattr(zero, f"outward_natural_convective_heat_rate{suffix}"))


def test_the_exponent_defaults_to_a_quarter_and_callbacks_match_constants():
    mesh = plate(4)
    default = solve_steady_heat(mesh, thermal_conductivity=K, prescribed_temperature=_left(mesh),
                                natural_convection={"right": (H0, TA)})
    given = solve_steady_heat(mesh, thermal_conductivity=K, prescribed_temperature=_left(mesh),
                              natural_convection={"right": (lambda p, n: np.full(len(p), H0),
                                                            lambda p, n: np.full(len(p), TA), 0.25)})
    assert np.array_equal(default.temperature, given.temperature)


@pytest.mark.parametrize("value, words", [
    ((-1.0, TA), "h0 must be >= 0"),
    ((H0, TA, 1.5), "exponent must lie in [0, 1]"),
    ((H0,), "must be an (h0, ambient_temperature) or"),
    ((H0, TA, 0.25, 1), "must be an (h0, ambient_temperature) or"),
])
def test_bad_values_are_refused(value, words):
    mesh = plate(4)
    with pytest.raises(ValueError) as err:
        solve_steady_heat(mesh, thermal_conductivity=K, prescribed_temperature=_left(mesh),
                          natural_convection={"right": value})
    assert words in str(err.value)


def test_a_nonzero_h0_on_the_symmetry_axis_and_an_unknown_tag_are_refused():
    mesh = plate(4)
    with pytest.raises(ValueError, match="symmetry axis"):
        solve_steady_heat(mesh, thermal_conductivity=K, prescribed_temperature={int(i): T0 for i in edge_nodes(mesh, "right")},
                          natural_convection={"left": (H0, TA)}, coordinate_system="axisymmetric")
    with pytest.raises(ValueError, match="unknown boundary edge tag"):
        solve_steady_heat(mesh, thermal_conductivity=K, prescribed_temperature=_left(mesh),
                          natural_convection={"nope": (H0, TA)})
    with pytest.raises(ValueError, match="overlaps an edge whose two nodes"):
        solve_steady_heat(mesh, thermal_conductivity=K, prescribed_temperature=_left(mesh),
                          natural_convection={"left": (H0, TA)})
