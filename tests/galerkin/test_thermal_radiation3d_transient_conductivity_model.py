# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Transient 3D heat with a ThermalConductivityModel k(T) together with surface radiation.

Checks fixed before measuring (docs/packages/galerkin/thermal_radiation.md#transient-3d):

- B0: (a) every emissivity 0 gives the model solve without radiation bit for bit, with a zero
  radiative rate; (b) a constant model k(T) = k0 with radiation equals the constant-k radiating solve
  to 1e-12 relative (temperature and radiative rate histories).
- B1: a lumped 1 cm cube (k(T) >= 1.2e6 W/(m K), Bi <= 1.1e-7), emissivity 0.8 on six faces to 300 K,
  from 1000 K to the exact 500 K of the lumped closed form t(T) = rho c (V/A)/(eps sigma) [F(T0) - F(T)],
  F(T) = (ln((T - a)/(T + a)) - 2 atan(T/a))/(4 a^3), a the ambient; 50, 100, 200, 400 steps. Error of the
  mean nodal temperature at the end over the drop: <= 2e-3 at 400 steps; order ln(e_a/e_b)/ln(b/a) >= 0.9
  per pair; first-order Richardson on the last pair <= 2e-4.
- B2: a manufactured slab, T = T_s(x) + g(t) phi(x) with phi(L) = phi'(L) = 0, so the radiating face
  x1 sees a constant flux matched by a constant ambient (420.767 K); k(T) linear; the source Q(x, t) at
  each tetrahedron's centroid and the interval midpoint; nx = 10, 20, 40 with 20, 80, 320 steps (dt ~ h^2).
  Max nodal error at 2000 s over the perturbation amplitude (25.62 K): decreasing, order >= 1.8 per pair,
  finest <= 1e-2. Registered, not met: the order clause (measured 0.99 and 1.06, 2026-12-15). The test
  gates the decreasing and finest clauses and prints the orders; the order clause stays recorded as not
  met (docs/packages/galerkin/thermal_radiation.md#transient-3d-with-a-conductivity-model).
- B2' (registered after B2 as a separate retry; B2 stays recorded as not met): the B2 case refined in x, y
  and z together, (nx, ny = nz) = (10, 1), (20, 2), (40, 4), (80, 8) with 20, 80, 320, 1280 steps: decreasing,
  order >= 1.8 per pair, finest <= 1e-2. Registered, not met: the order clause (1.35, 1.56, 1.66, measured
  2026-12-15); the rows gate the decreasing and finest clauses and print the orders. The finest level takes
  about 460 s, so its row is defined only with OPENPHYSICS_RADIATION3D_KT_GATES=1 (as registered); the
  main-only job galerkin-order-gates sets it on main pushes and manual dispatch, and pull request CI runs
  the three coarser levels only.
- B3: 40 geometric steps to 1e7 s against galerkin.thermal3d.solve_steady_heat_3d with the same model and
  boundaries: max nodal |T - T_steady| / max |T_steady| <= 1e-8.
- B4: the B3 run's balance per interval, storage - generated - reaction + prescribed + convective +
  radiative, <= 1e-10 of the interval's gross rate (sum over nodes of the absolute terms).
- B5: a strongly nonlinear interval (1500 K body, emissivity 1, dk/dT = 1e-2 W/(m K^2)): from its Newton
  residuals r_j, p_j = ln(r_{j+1}/r_j)/ln(r_j/r_{j-1}), counting the triples with r_{j+1} > 16 eps r_0; at
  least two counted, and the last counted p_j >= 1.8 (amendment 2 of the registration, read after the
  results: the exclusion and last-pair rule are stricter than the first reading, and B5 still meets them).
- B7: refusals: thermal contact with a model and radiation, a callable ambient with a model, a callable
  emissivity, an initial temperature outside the model's range, a radiating node at 0 K.
- Fault injections (each must make its gate fail): F1 the dk/dT term dropped from the tangent (B5);
  F2 the radiation sign flipped (B1 and B2); F3 the exponent 4 -> 3 (B1).

B6 (scikit-fem) is test_crosscheck_skfem_thermal_radiation3d_transient_conductivity_model.py.
"""

import os

import numpy as np
import pytest
from scipy.constants import Stefan_Boltzmann as SIGMA
from scipy.optimize import brentq

from galerkin.mesh3d import box_mesh
from galerkin.thermal import ThermalConductivityModel
from galerkin.thermal3d import HeatNewtonError, solve_steady_heat_3d
from galerkin.transient_heat3d import solve_transient_heat_3d


def linear_model(k0, beta, low, high):
    return ThermalConductivityModel(lambda t: k0 * (1.0 + beta * (np.asarray(t) - 300.0)), (low, high),
                                    derivative=lambda t: k0 * beta + 0.0 * np.asarray(t))


def fixed_nodes(mesh, tag, value):
    return {int(i): value for i in np.unique(mesh.tagged_faces[tag])}


# ----------------------------------------------------------------------------- B0

BOX = dict(rc=1e6, Q=5e4, T0=400.0, convection={"x1": (20.0, 300.0)},
           radiation={"x1": (0.8, 290.0), "y1": (0.4, 320.0)})


def _box(conductivity, radiation, times=np.linspace(0.0, 500.0, 6)):
    mesh = box_mesh(0.1, 0.05, 0.05, 6, 3, 3)
    b = BOX
    return solve_transient_heat_3d(
        mesh, thermal_conductivity=conductivity, volumetric_heat_capacity=b["rc"], time=times,
        initial_temperature=np.full(mesh.num_nodes, b["T0"]), prescribed_temperature=fixed_nodes(mesh, "x0", b["T0"]),
        heat_source_density=b["Q"], inward_heat_flux={"z0": 800.0}, convection=b["convection"], radiation=radiation)


def test_b0_zero_emissivity_is_the_model_solve_bit_for_bit():
    model = linear_model(3.0, 1e-3, 100.0, 2000.0)
    plain = _box(model, None)
    zero = _box(model, {"x1": (0.0, 290.0), "y1": (0.0, 320.0)})
    for name in ("temperature", "stored_heat", "generated_heat_rate", "reaction_heat_rate",
                 "outward_convective_heat_rate", "heat_storage_rate", "thermal_conductivity"):
        assert np.array_equal(getattr(plain, name), getattr(zero, name)), name
    assert not np.any(zero.outward_radiative_heat_rate)


def test_b0_a_constant_model_equals_the_constant_conductivity_solve():
    constant = ThermalConductivityModel(lambda t: 3.0 + 0.0 * np.asarray(t), (100.0, 2000.0),
                                        derivative=lambda t: 0.0 * np.asarray(t))
    ours, theirs = _box(constant, BOX["radiation"]), _box(3.0, BOX["radiation"])
    t = np.max(np.abs(ours.temperature - theirs.temperature)) / np.max(np.abs(theirs.temperature))
    r = (np.max(np.abs(ours.outward_radiative_heat_rate - theirs.outward_radiative_heat_rate))
         / np.max(np.abs(theirs.outward_radiative_heat_rate)))
    print(f"B0(b): temperature {t:.3e}, radiative rate {r:.3e}")
    assert t <= 1e-12 and r <= 1e-12


# ----------------------------------------------------------------------------- B1

CUBE = dict(side=0.01, rc=1e6, emissivity=0.8, ambient=300.0, start=1000.0)


def _cube_time(T):
    c = CUBE
    a = c["ambient"]

    def F(t):
        return (np.log((t - a) / (t + a)) - 2.0 * np.arctan(t / a)) / (4.0 * a ** 3)
    return (F(c["start"]) - F(T)) / (c["emissivity"] * SIGMA * 6.0 / c["side"] / c["rc"])


def _cube_errors(steps=(50, 100, 200, 400)):
    c = CUBE
    end = _cube_time(500.0)
    exact = brentq(lambda T: _cube_time(T) - end, 400.0, 999.0, xtol=1e-13)
    drop = c["start"] - exact
    mesh = box_mesh(c["side"], c["side"], c["side"], 2, 2, 2)
    model = linear_model(1e6, 1e-3, 100.0, 2000.0)
    face = (c["emissivity"], c["ambient"])
    errors = {}
    for n in steps:
        result = solve_transient_heat_3d(
            mesh, thermal_conductivity=model, volumetric_heat_capacity=c["rc"], time=np.linspace(0.0, end, n + 1),
            initial_temperature=np.full(mesh.num_nodes, c["start"]),
            radiation={t: face for t in ("x0", "x1", "y0", "y1", "z0", "z1")})
        errors[n] = (float(np.mean(result.temperature[-1])) - exact) / drop
    return errors


def _b1_gates(errors):
    steps = sorted(errors)
    orders = [np.log(abs(errors[a] / errors[b])) / np.log(b / a) for a, b in zip(steps, steps[1:])]
    a, b = steps[-2], steps[-1]
    richardson = errors[b] + (errors[b] - errors[a]) / (b / a - 1.0)
    return orders, richardson, (abs(errors[b]) <= 2e-3 and all(o >= 0.9 for o in orders) and abs(richardson) <= 2e-4)


def test_b1_a_lumped_cube_cools_as_the_closed_form():
    errors = _cube_errors()
    orders, richardson, passed = _b1_gates(errors)
    print(f"B1 errors over the drop {[f'{e:.4e}' for e in errors.values()]}; orders {[round(o, 4) for o in orders]}; "
          f"Richardson {richardson:.3e}")
    assert passed


# ----------------------------------------------------------------------------- B2

SLAB = dict(L=0.1, k0=5.0, beta=1e-3, rc=2e6, eps=0.7, tau=1000.0, A=200.0, end=2000.0)


def _slab_exact(x, t):
    s = SLAB
    u = x / s["L"]
    return 660.0 - 600.0 * x + s["A"] * (1.0 - np.exp(-t / s["tau"])) * (u - 2 * u * u + u ** 3)


def _slab_source(x, t):
    s = SLAB
    L, u = s["L"], x / s["L"]
    g, dg = s["A"] * (1.0 - np.exp(-t / s["tau"])), s["A"] * np.exp(-t / s["tau"]) / s["tau"]
    phi, dphi, ddphi = u - 2 * u * u + u ** 3, (1 - 4 * u + 3 * u * u) / L, (-4 + 6 * u) / L ** 2
    T = 660.0 - 600.0 * x + g * phi
    Tx, Txx = -600.0 + g * dphi, g * ddphi
    k, dk = s["k0"] * (1 + s["beta"] * (T - 300.0)), s["k0"] * s["beta"]
    return s["rc"] * dg * phi - (dk * Tx * Tx + k * Txx)


def _slab_ambient():
    s = SLAB
    q = s["k0"] * (1 + s["beta"] * 300.0) * 600.0                     # -k(600 K) dT/dx at x = L
    fourth = 600.0 ** 4 - q / (s["eps"] * SIGMA)
    assert fourth > 0
    return fourth ** 0.25


def _slab_error(nx, steps, ny=1):
    s = SLAB
    mesh = box_mesh(s["L"], 0.01, 0.01, nx, ny, ny)
    x = mesh.nodes[:, 0]
    centroids = mesh.nodes[mesh.tets].mean(axis=1)[:, 0]
    result = solve_transient_heat_3d(
        mesh, thermal_conductivity=linear_model(s["k0"], s["beta"], 100.0, 2000.0), volumetric_heat_capacity=s["rc"],
        time=np.linspace(0.0, s["end"], steps + 1), initial_temperature=_slab_exact(x, 0.0),
        prescribed_temperature=fixed_nodes(mesh, "x0", 660.0),
        heat_source_density=lambda t: _slab_source(centroids, t), radiation={"x1": (s["eps"], _slab_ambient())})
    amplitude = s["A"] * (1.0 - np.exp(-s["end"] / s["tau"])) * 4.0 / 27.0
    return float(np.max(np.abs(result.temperature[-1] - _slab_exact(x, s["end"])))) / amplitude, result


def _b2(levels=((10, 20), (20, 80), (40, 320))):
    """(errors, orders, the met clauses (decreasing, finest <= 1e-2), the order clause)."""
    errors = [_slab_error(nx, steps)[0] for nx, steps in levels]
    orders = [np.log2(a / b) for a, b in zip(errors, errors[1:])]
    met = all(b < a for a, b in zip(errors, errors[1:])) and errors[-1] <= 1e-2
    return errors, orders, met, all(o >= 1.8 for o in orders)


def test_b2_a_manufactured_slab_converges():
    print(f"B2 ambient {_slab_ambient():.6f} K")
    errors, orders, met, order_clause = _b2()
    print(f"B2 errors over the amplitude {[f'{e:.4e}' for e in errors]}; orders {[round(o, 3) for o in orders]}; "
          f"order clause (>= 1.8) {'met' if order_clause else 'registered, not met'}")
    assert met


# ----------------------------------------------------------------------------- B2' (registered retry)

UNIFORM = ((10, 1, 20), (20, 2, 80), (40, 4, 320), (80, 8, 1280))       # (nx, ny = nz, steps): h = 10 ... 1.25 mm


def _b2_prime(levels):
    errors = [_slab_error(nx, steps, ny)[0] for nx, ny, steps in levels]
    orders = [np.log2(a / b) for a, b in zip(errors, errors[1:])]
    print(f"B2' errors {[f'{e:.4e}' for e in errors]}; orders {[round(o, 3) for o in orders]}; order clause "
          f"(>= 1.8) {'met' if all(o >= 1.8 for o in orders) else 'registered, not met'}")
    return errors


def test_b2_prime_uniform_refinement_three_coarser_levels():
    errors = _b2_prime(UNIFORM[:3])
    assert all(b < a for a, b in zip(errors, errors[1:])) and errors[-1] <= 1e-2


if os.environ.get("OPENPHYSICS_RADIATION3D_KT_GATES") == "1":
    def test_b2_prime_uniform_refinement_all_levels():
        errors = _b2_prime(UNIFORM)
        assert all(b < a for a, b in zip(errors, errors[1:])) and errors[-1] <= 1e-2


# ----------------------------------------------------------------------------- B3, B4

def _long_box():
    times = np.concatenate(([0.0], np.geomspace(1.0, 1e7, 40)))
    model = linear_model(3.0, 1e-3, 100.0, 2000.0)
    return model, _box(model, BOX["radiation"], times)


def test_b3_the_long_time_state_is_the_steady_model_solve():
    model, transient = _long_box()
    mesh = box_mesh(0.1, 0.05, 0.05, 6, 3, 3)
    steady = solve_steady_heat_3d(mesh, thermal_conductivity=model, prescribed_temperature=fixed_nodes(mesh, "x0", 400.0),
                                  heat_source_density=BOX["Q"], inward_heat_flux={"z0": 800.0},
                                  convection=BOX["convection"], radiation=BOX["radiation"])
    relative = float(np.max(np.abs(transient.temperature[-1] - steady.temperature)) / np.max(np.abs(steady.temperature)))
    print(f"B3: {relative:.3e}")
    assert relative <= 1e-8


def test_b4_every_interval_balances_with_the_radiative_rate():
    _model, r = _long_box()
    terms = (r.heat_storage_rate, -r.generated_heat_rate, -r.reaction_heat_rate, r.outward_prescribed_heat_rate,
             r.outward_convective_heat_rate, r.outward_radiative_heat_rate)
    imbalance = np.abs(sum(t.sum(axis=1) for t in terms))
    gross = sum(np.abs(t).sum(axis=1) for t in terms)
    worst = float(np.max(imbalance / gross))
    print(f"B4: {worst:.3e}")
    assert worst <= 1e-10


# ----------------------------------------------------------------------------- B5

def _hot_wall():
    mesh = box_mesh(0.02, 0.02, 0.02, 4, 4, 4)
    fixed = fixed_nodes(mesh, "x0", 300.0)
    initial = np.full(mesh.num_nodes, 1500.0)
    initial[list(fixed)] = 300.0
    return solve_transient_heat_3d(
        mesh, thermal_conductivity=linear_model(2.0, 5e-3, 100.0, 3000.0), volumetric_heat_capacity=1e6,
        time=[0.0, 100.0], initial_temperature=initial, prescribed_temperature=fixed,
        radiation={t: (1.0, 300.0) for t in ("x1", "y1", "z1")})


def newton_orders(history):
    """p_j over the counted triples: r_{j+1} > 16 eps r_0 (no residual at the rounding floor enters)."""
    r = list(history)
    floor = 16 * np.finfo(float).eps * r[0]
    return [np.log(r[j + 1] / r[j]) / np.log(r[j] / r[j - 1]) for j in range(1, len(r) - 1) if r[j + 1] > floor]


def _b5():
    history = _hot_wall().newton_residuals[0]
    orders = newton_orders(history)
    return history, orders, len(orders) >= 2 and orders[-1] >= 1.8


def test_b5_newton_is_quadratic_on_a_strongly_nonlinear_interval():
    history, orders, passed = _b5()
    print(f"B5 residuals {[f'{r:.2e}' for r in history]}; orders {[round(o, 3) for o in orders]}")
    assert passed


# ----------------------------------------------------------------------------- B7

def test_b7_refusals():
    mesh = box_mesh(0.1, 0.05, 0.05, 2, 1, 1)
    model = linear_model(3.0, 1e-3, 100.0, 2000.0)
    base = dict(thermal_conductivity=model, volumetric_heat_capacity=1e6, time=[0.0, 1.0],
                initial_temperature=np.full(mesh.num_nodes, 400.0))
    with pytest.raises(ValueError, match="callback"):
        solve_transient_heat_3d(mesh, **base, radiation={"x1": (0.8, lambda t: 300.0)})
    with pytest.raises((ValueError, TypeError)):
        solve_transient_heat_3d(mesh, **base, radiation={"x1": (lambda t: 0.8, 300.0)})
    with pytest.raises(ValueError, match="initial_temperature"):
        solve_transient_heat_3d(mesh, **{**base, "initial_temperature": np.full(mesh.num_nodes, 2500.0)},
                                radiation={"x1": (0.8, 300.0)})
    with pytest.raises(ValueError):
        solve_transient_heat_3d(mesh, **{**base, "initial_temperature": np.zeros(mesh.num_nodes)},
                                radiation={"x1": (0.8, 300.0)})
    with pytest.raises(ValueError, match="thermal contact"):
        solve_transient_heat_3d(mesh, **base, radiation={"x1": (0.8, 300.0)},
                                thermal_contact_conductance={("x0", "x1"): 1e3})


def test_b7_a_failed_interval_raises_heat_newton_error(monkeypatch):
    import galerkin._heat_newton as hn
    monkeypatch.setattr(hn, "MAX_ITERATIONS", 0)
    with pytest.raises(HeatNewtonError, match="interval 0"):
        _hot_wall()


# ----------------------------------------------------------------------------- fault injections

def _gate_fails(run):
    try:
        return not run()[-1]
    except (HeatNewtonError, ValueError):
        return True


def test_f1_dropping_dk_dt_from_the_tangent_fails_b5(monkeypatch):
    import galerkin._conductivity_law as law
    monkeypatch.setattr(law.ConductivityLaw, "slopes", lambda self, temperature: 0.0 * self.values(temperature))
    history, orders, passed = _b5()
    print(f"F1 residuals {[f'{r:.2e}' for r in history]}; orders {[round(o, 3) for o in orders]}")
    assert not passed


def _flip_sign(monkeypatch):
    import galerkin._radiation3d as r3
    outward, tangent = r3.SurfaceRadiation3D.outward, r3.SurfaceRadiation3D.tangent
    monkeypatch.setattr(r3.SurfaceRadiation3D, "outward", lambda self, T: -outward(self, T))
    monkeypatch.setattr(r3.SurfaceRadiation3D, "tangent", lambda self, T: -tangent(self, T))


def test_f2_a_flipped_radiation_sign_fails_b1_and_b2(monkeypatch):
    _flip_sign(monkeypatch)
    assert _gate_fails(lambda: _b1_gates(_cube_errors()))
    assert _gate_fails(lambda: _b2()[:3])           # the B2 clauses the unfaulted run meets


def test_f3_exponent_three_fails_b1(monkeypatch):
    import galerkin._radiation3d as r3
    monkeypatch.setattr(r3.SurfaceRadiation3D, "outward", lambda self, T: self._vector(
        self.emissivity * SIGMA * (self._at_points(T) ** 3 - self.ambient ** 3)))
    monkeypatch.setattr(r3.SurfaceRadiation3D, "tangent", lambda self, T: self._matrix(
        3 * self.emissivity * SIGMA * self._at_points(T) ** 2))
    assert _gate_fails(lambda: _b1_gates(_cube_errors()))
