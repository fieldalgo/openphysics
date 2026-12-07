# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Steady 3D heat with natural convection h(T) = h0 |T - T_ambient|^n, against 1D closed forms.

Registered on 2026-12-07 before the results (HQ
``work/openphysics-galerkin-thermal3d-convection-nonlinear.md``). Every case is a box_mesh plate
1 x 1 x 1 cm with insulated sides, so the answer is 1D in z; k = 2 W/(m K), h0 = 5 W/(m^2 K^(5/4)),
n = 1/4 (the default). Closed forms are roots of scalar equations found with brentq (rtol 1e-15).

- N1: no source, z0 at 350 K, natural convection on z1 to 300 K: k (T0 - Ts) / L = h0 (Ts - Ta)^(5/4).
  The field is linear and uniform on z1, so P1 and the seven-point rule are exact: nodes to 1e-10 of
  T0 - Ta; the outward rate against the closed form to a relative 1e-10; balance 1e-10.
- N2: N1 plus radiation (emissivity 0.8, 300 K) on z1, one Newton solve: nodes 1e-10, balance 1e-10.
- N3: a source of 1e6 W/m^3 (T quadratic): no nodal exactness is expected. The L2 error of the rise
  (sqrt(e^T M e / V) with the P1 mass matrix M and e the nodal error, over the rise) on box_mesh
  n = 4, 8, 16, 32: observed order >= 1.8 for every neighbouring pair and the finest <= 2e-3; balance 1e-10.
  The cells are n x n x n. This reading is a judgement made after the results: the test written before
  them used 2 x 2 x n cells (refined along z only), where the L2 orders were 1.006, 1.002, 1.001 (N3) and
  1.011, 1.004, 1.001 (N4). The cause is the fixed in-plane element size: the same meshes with the exact
  heat flux instead of natural convection give 1.005 and 1.002, and with both faces fixed they are exact.
  The gates 1.8 and 2e-3 are unchanged.
- N4: natural convection on both faces (300 K on z0, 320 K on z1), no fixed temperature, with N3's
  source: the 1 K start rule; the N3 criteria.
- N5: z0 at Ta + 0.01 K, no source: nodes to 1e-10 of 0.01 K; it must converge.

Newton: the observed order log r_{k+1} / log r_k (r the normalized free residuals of the record) over
the last two steps whose residuals both exceed 1e-13 (the rounding floor; one step if only one does)
must be >= 1.8 in N1-N3 with at most 10 iterations; N4 at most 20 iterations; N5 at most 20, its order
recorded only (q is not C^2 at T = Ta).
"""

import numpy as np
import pytest
from scipy.constants import Stefan_Boltzmann as SIGMA
from scipy.optimize import brentq

from galerkin.assembly3d import assemble_mass_3d
from galerkin.mesh3d import box_mesh
from galerkin.thermal3d import solve_steady_heat_3d

K, L, H0, N = 2.0, 1e-2, 5.0, 0.25
T0, TA = 350.0, 300.0
AREA = L * L
FLOOR = 1e-13


def g(dt, h0=H0):
    """Outward natural convection per area for T - Ta = dt."""
    return h0 * np.abs(dt) ** N * dt


def plate(n):
    return box_mesh(L, L, L, n, n, n)


def fixed_z0(mesh, value):
    return {int(i): value for i in mesh.boundary["z0"]}


def root(f, lo, hi):
    return brentq(f, lo, hi, xtol=1e-14, rtol=1e-15, maxiter=500)


def newton_record(result, label):
    r = np.asarray(result.newton_residuals, dtype=float)
    pairs = [(r[i], r[i + 1]) for i in range(len(r) - 1) if r[i] > FLOOR and r[i + 1] > FLOOR and r[i] < 1]
    orders = [np.log(b) / np.log(a) for a, b in pairs][-2:]
    print(f"{label}: Newton residuals {[f'{x:.2e}' for x in r]}; iterations {len(r) - 1}; orders {orders}")
    return len(r) - 1, orders


def l2_of_rise(mesh, error, rise):
    mass = assemble_mass_3d(mesh, np.ones(mesh.num_tets))
    return float(np.sqrt(error @ (mass @ error) / L ** 3)) / rise


def test_n1_linear_plate_is_exact():
    ts = root(lambda s: K * (T0 - s) / L - g(s - TA), TA, T0)
    mesh = plate(4)
    result = solve_steady_heat_3d(mesh, thermal_conductivity=K, prescribed_temperature=fixed_z0(mesh, T0),
                                  natural_convection={"z1": (H0, TA)})
    exact = T0 + (ts - T0) * mesh.nodes[:, 2] / L
    error = np.abs(result.temperature - exact).max() / (T0 - TA)
    rate = float(result.outward_natural_convective_heat_rate.sum())
    closed = g(ts - TA) * AREA
    print(f"N1: nodes {error:.3e}; rate {rate!r} W vs {closed!r} W; balance {result.relative_conservation_residual:.3e}")
    assert error <= 1e-10
    assert abs(rate - closed) <= 1e-10 * abs(closed)
    assert result.relative_conservation_residual <= 1e-10
    iterations, orders = newton_record(result, "N1")
    assert iterations <= 10 and orders and min(orders) >= 1.8


def test_n2_with_radiation_on_the_same_face():
    eps = 0.8
    ts = root(lambda s: K * (T0 - s) / L - g(s - TA) - eps * SIGMA * (s ** 4 - TA ** 4), TA, T0)
    mesh = plate(4)
    result = solve_steady_heat_3d(mesh, thermal_conductivity=K, prescribed_temperature=fixed_z0(mesh, T0),
                                  natural_convection={"z1": (H0, TA)}, radiation={"z1": (eps, TA)})
    exact = T0 + (ts - T0) * mesh.nodes[:, 2] / L
    error = np.abs(result.temperature - exact).max() / (T0 - TA)
    print(f"N2: nodes {error:.3e}; balance {result.relative_conservation_residual:.3e}; radiative "
          f"{result.outward_radiative_heat_rate.sum():.6g} W, natural {result.outward_natural_convective_heat_rate.sum():.6g} W")
    assert error <= 1e-10
    assert result.relative_conservation_residual <= 1e-10
    iterations, orders = newton_record(result, "N2")
    assert iterations <= 10 and orders and min(orders) >= 1.8


Q = 1e6


def _n3_exact():
    def at(ts):
        a = (Q * L - g(ts - TA)) / K
        return T0 + a * L - Q * L ** 2 / (2 * K) - ts
    ts = root(at, TA, T0 + Q * L ** 2 / K + 100)
    a = (Q * L - g(ts - TA)) / K
    return lambda z: T0 + a * z - Q * z ** 2 / (2 * K)


def _n4_exact():
    t1, t2 = 300.0, 320.0

    def top(c):
        a = g(c - t1) / K
        return c + a * L - Q * L ** 2 / (2 * K)

    c = root(lambda c: Q * L - g(c - t1) - g(top(c) - t2), t1, t1 + 1e4)
    a = g(c - t1) / K
    return lambda z: c + a * z - Q * z ** 2 / (2 * K)


def _convergence(label, exact, solve, max_iterations, check_order):
    errors = []
    for n in (4, 8, 16, 32):
        mesh = plate(n)
        result = solve(mesh)
        z = mesh.nodes[:, 2]
        rise = float(np.ptp(exact(np.linspace(0, L, 2001))))
        errors.append(l2_of_rise(mesh, result.temperature - exact(z), rise))
        print(f"{label} n={n}: L2 / rise {errors[-1]:.3e}; balance {result.relative_conservation_residual:.3e}")
        assert result.relative_conservation_residual <= 1e-10
        iterations, orders = newton_record(result, f"{label} n={n}")
        assert iterations <= max_iterations
        if check_order:
            assert orders and min(orders) >= 1.8
    observed = [float(np.log2(errors[i] / errors[i + 1])) for i in range(3)]
    print(f"{label}: observed orders {observed}")
    assert min(observed) >= 1.8
    assert errors[-1] <= 2e-3


def test_n3_a_source_converges_at_second_order():
    _convergence("N3", _n3_exact(),
                 lambda mesh: solve_steady_heat_3d(mesh, thermal_conductivity=K, heat_source_density=Q,
                                                   prescribed_temperature=fixed_z0(mesh, T0),
                                                   natural_convection={"z1": (H0, TA)}), 10, True)


def test_n4_natural_convection_alone_holds_the_plate():
    _convergence("N4", _n4_exact(),
                 lambda mesh: solve_steady_heat_3d(mesh, thermal_conductivity=K, heat_source_density=Q,
                                                   prescribed_temperature={},
                                                   natural_convection={"z0": (H0, 300.0), "z1": (H0, 320.0)}),
                 20, False)


def test_n5_near_equilibrium():
    t0 = TA + 0.01
    ts = root(lambda s: K * (t0 - s) / L - g(s - TA), TA, t0)
    mesh = plate(4)
    result = solve_steady_heat_3d(mesh, thermal_conductivity=K, prescribed_temperature=fixed_z0(mesh, t0),
                                  natural_convection={"z1": (H0, TA)})
    exact = t0 + (ts - t0) * mesh.nodes[:, 2] / L
    error = np.abs(result.temperature - exact).max() / 0.01
    print(f"N5: nodes {error:.3e} of 0.01 K")
    assert error <= 1e-10
    iterations, _orders = newton_record(result, "N5 (order recorded only)")
    assert iterations <= 20


# ----------------------------------------------------------------------------- inputs

def test_every_h0_zero_is_the_plain_solve_bit_for_bit():
    mesh = plate(4)
    common = dict(thermal_conductivity=K, heat_source_density=Q, prescribed_temperature=fixed_z0(mesh, T0),
                  convection={"z1": (10.0, TA)})
    plain = solve_steady_heat_3d(mesh, **common)
    zero = solve_steady_heat_3d(mesh, **common, natural_convection={"z1": (0.0, TA)})
    assert np.array_equal(plain.temperature, zero.temperature)
    assert np.array_equal(plain.reaction_heat_rate, zero.reaction_heat_rate)
    assert np.array_equal(zero.outward_natural_convective_heat_rate, np.zeros(mesh.num_nodes))


def test_the_exponent_defaults_to_a_quarter():
    mesh = plate(4)
    common = dict(thermal_conductivity=K, prescribed_temperature=fixed_z0(mesh, T0))
    default = solve_steady_heat_3d(mesh, **common, natural_convection={"z1": (H0, TA)})
    given = solve_steady_heat_3d(mesh, **common, natural_convection={"z1": (H0, TA, 0.25)})
    assert np.array_equal(default.temperature, given.temperature)


@pytest.mark.parametrize("value, words", [
    ((-1.0, TA), "coefficient h0 must be >= 0"),
    ((H0, TA, 1.5), "exponent must lie in [0, 1]"),
    ((H0, TA, -0.1), "exponent must lie in [0, 1]"),
    ((H0,), "must be an (h0, ambient_temperature) or"),
    ((H0, float("nan")), "ambient temperature"),
])
def test_bad_values_are_refused(value, words):
    mesh = plate(4)
    with pytest.raises(ValueError, match=words.replace("(", r"\(").replace(")", r"\)").replace("[", r"\[")
                       .replace("]", r"\]")):
        solve_steady_heat_3d(mesh, thermal_conductivity=K, prescribed_temperature=fixed_z0(mesh, T0),
                             natural_convection={"z1": value})


def test_an_unknown_tag_and_a_fully_prescribed_face_are_refused():
    mesh = plate(4)
    with pytest.raises(ValueError, match="needs a nonempty exterior face tag"):
        solve_steady_heat_3d(mesh, thermal_conductivity=K, prescribed_temperature=fixed_z0(mesh, T0),
                             natural_convection={"nope": (H0, TA)})
    with pytest.raises(ValueError, match="lies entirely on prescribed-temperature nodes"):
        solve_steady_heat_3d(mesh, thermal_conductivity=K, prescribed_temperature=fixed_z0(mesh, T0),
                             natural_convection={"z0": (H0, TA)})
