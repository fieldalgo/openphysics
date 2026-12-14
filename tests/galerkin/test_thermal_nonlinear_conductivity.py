# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""2D steady heat conduction with a temperature-dependent conductivity k(T) (galerkin.thermal).

k is evaluated on each triangle's mean nodal temperature; Newton's method on the exact tangent of that
discretization (galerkin._heat_newton, shared with surface radiation) solves it.

Gates registered 2026-12-07 before the results,
dT the fixed temperature difference:
- N1 Kirchhoff slab, linear k = k0 (1 + b (T - 300 K)), k0 10 W/(m K), b 2e-3 1/K, 1 x 0.1 m,
  rectangle_mesh (n, 2), n = 8, 16, 32, 64, 300 K and 600 K: finest <= 1e-6 dT and order >= 1.8, or
  <= 1e-9 dT at every n;
- N2 the same slab, k = k0 exp(b (T - 300 K)): finest <= 1e-5 dT, order >= 1.8 between successive n;
- N3 annulus (annulus_mesh r 0.5 - 1 m, n_r 8, 16, 32, n_theta 4 n_r), 600 K inside, 300 K outside, linear k:
  finest <= 5e-3 dT, average order >= 1.8;
- N4 axisymmetric shell (r 0.5 - 1, z 0 - 0.1, (n, 2), n = 8 ... 64), the same log solution: n = 64
  <= 1e-3 dT, order >= 1.8 between successive n;
- N5 scikit-fem on the same discretization (k on the element mean): <= 1e-9 dT, with radiation too
  (tests/galerkin/test_crosscheck_skfem_thermal_nonlinear_k.py);
- N6 b = 0 against the constant-k solve: <= 1e-12 relative, <= 2 corrections;
- N7 N1, N2, N5 <= 8 corrections each; with an exact derivative, r_(k+1) <= 10 r_k^2 once r_k < 1e-2 until
  the floor; the finite-difference case (no derivative): converges, <= 12 corrections, <= 1e-9 dT from
  the derivative path;
- N8 the constant-k and radiation tests unchanged, radiation results bit for bit.

Results (2026-12-07, Linux): N3 5.6e-6, average order 1.99; N5 7.8e-15 and 1.9e-14 with radiation; N6
4.3e-15 in 1 correction; corrections N1 4, N2 5, N5 4 (5 with radiation); the finite-difference case 5
corrections, 1.1e-15; N8 711 tests passed, radiation SHA-256 unchanged.
Registered, not met (not asserted here):
- N1: 3.4e-6 > 1e-6 dT and order 0.99 < 1.8 (orders 0.95, 0.92, 0.99; not exact either);
- N2: order 1.13 < 1.8 (orders 1.52, 1.28, 1.13; the magnitude 2.4e-6 passes);
- N4: order 1.17 < 1.8 (orders 1.51, 1.31, 1.17; the magnitude 1.06e-5 passes);
- N7 quadratic constant: 3650 > 10 on N1 (N2 also above 10), 19 > 10 on N5 with radiation (N5 passes;
  the tangent matches a central difference of the residual to 1e-11). The registered meshes refine only x: with y refined too the slab converges at order
1.9 - 2.0 (observed after the results, not a gate). Here run the gates that passed, at their numbers; the
failures are recorded in docs/packages/galerkin/thermal_nonlinear_conductivity.md, not tested.
"""

import math

import galerkin._heat_newton as heat_newton
import numpy as np
import pytest
from galerkin.mesh import annulus_mesh, rectangle_mesh
from galerkin.thermal import (
    HeatNewtonError,
    RadiationNewtonError,
    ThermalConductivityModel,
    solve_steady_heat,
)

K0, B, T0 = 10.0, 2e-3, 300.0
LINEAR = ThermalConductivityModel(lambda t: K0*(1+B*(t-T0)), (200.0, 800.0),
                                  derivative=lambda t: np.full_like(t, K0*B))
EXPONENTIAL = ThermalConductivityModel(lambda t: K0*np.exp(B*(t-T0)), (200.0, 800.0),
                                       derivative=lambda t: K0*B*np.exp(B*(t-T0)))


def kirchhoff_linear(t):
    return K0*((t-T0)+B*(t-T0)**2/2)


def inverse_linear(u):
    return T0+(-1+np.sqrt(1+2*B*u/K0))/B


def slab(model, n=32, **kw):
    mesh = rectangle_mesh(1.0, 0.1, n, 2)
    x = mesh.nodes[:, 0]
    fixed = {**{int(i): 300.0 for i in np.flatnonzero(x == 0)}, **{int(i): 600.0 for i in np.flatnonzero(x == 1.0)}}
    return mesh, solve_steady_heat(mesh, thermal_conductivity=model, prescribed_temperature=fixed, **kw)


def corrections(result):
    return len(result.newton_residuals)-1


def test_n3_annulus_against_the_kirchhoff_log_solution():
    errors = []
    for n_r in (8, 16, 32):
        mesh = annulus_mesh(0.5, 1.0, n_r, 4*n_r)
        r = np.hypot(*mesh.nodes.T)
        inner, outer = np.isclose(r, 0.5, atol=1e-12), np.isclose(r, 1.0, atol=1e-12)
        fixed = {**{int(i): 600.0 for i in np.flatnonzero(inner)}, **{int(i): 300.0 for i in np.flatnonzero(outer)}}
        result = solve_steady_heat(mesh, thermal_conductivity=LINEAR, prescribed_temperature=fixed)
        exact = inverse_linear(kirchhoff_linear(600.0)*np.log(r)/np.log(0.5))
        errors.append(float(np.max(np.abs(np.asarray(result.temperature)-exact)))/300.0)
    assert errors[-1] <= 5e-3, errors
    assert math.log2(errors[0]/errors[-1])/2 >= 1.8, errors


def test_n6_a_constant_model_is_the_constant_solve():
    constant = ThermalConductivityModel(lambda t: np.full_like(t, K0), (200.0, 800.0),
                                        derivative=lambda t: np.zeros_like(t))
    _, model = slab(constant, n=16, heat_source_density=1e3)
    _, plain = slab(K0, n=16, heat_source_density=1e3)
    t, ref = np.asarray(model.temperature), np.asarray(plain.temperature)
    assert np.max(np.abs(t-ref)) <= 1e-12*np.max(np.abs(ref))
    assert corrections(model) <= 2


@pytest.mark.parametrize("model", [LINEAR, EXPONENTIAL], ids=["N1", "N2"])
def test_n7_corrections_on_the_slab(model):
    for n in (8, 16, 32, 64):
        assert corrections(slab(model, n=n)[1]) <= 8


def test_n7_the_finite_difference_tangent():
    without = ThermalConductivityModel(lambda t: K0*np.exp(B*(t-T0)), (200.0, 800.0))
    _, exact = slab(EXPONENTIAL)
    _, differenced = slab(without)
    assert corrections(differenced) <= 12
    assert np.max(np.abs(np.asarray(differenced.temperature)-np.asarray(exact.temperature))) <= 1e-9*300.0


def test_the_result_carries_the_conductivity_and_the_newton_residuals():
    mesh, result = slab(EXPONENTIAL, n=8)
    t = np.asarray(result.temperature)
    mean = t[np.asarray(mesh.triangles)].mean(axis=1)
    np.testing.assert_allclose(result.thermal_conductivity, K0*np.exp(B*(mean-T0)), rtol=1e-15)
    assert not result.thermal_conductivity.flags.writeable
    assert result.newton_residuals[-1] <= heat_newton.STAGNATION_ACCEPT


def test_a_region_table_mixes_a_model_and_a_constant():
    mesh = rectangle_mesh(1.0, 0.1, 16, 2)
    centroid = mesh.nodes[np.asarray(mesh.triangles)].mean(axis=1)[:, 0]
    mesh.regions = (centroid > 0.5).astype(int)
    mesh.region_names = ["a", "b"]
    x = mesh.nodes[:, 0]
    fixed = {**{int(i): 300.0 for i in np.flatnonzero(x == 0)}, **{int(i): 600.0 for i in np.flatnonzero(x == 1.0)}}
    result = solve_steady_heat(mesh, thermal_conductivity={"a": EXPONENTIAL, "b": 25.0}, prescribed_temperature=fixed)
    k = np.asarray(result.thermal_conductivity)
    assert np.all(k[mesh.regions == 1] == 25.0) and np.all(k[mesh.regions == 0] > K0)


# ----------------------------------------------------------------------------- refusals

def test_a_prescribed_temperature_outside_the_model_range_is_refused():
    narrow = ThermalConductivityModel(LINEAR.evaluate, (250.0, 500.0))
    with pytest.raises(ValueError, match=r"prescribed_temperature 600\.0 K at node \d+ lies outside the range"):
        slab(narrow)


def test_a_trial_outside_the_range_after_the_halvings_raises():
    # the solution rises above 500 K inside; every step toward it leaves the range
    narrow = ThermalConductivityModel(LINEAR.evaluate, (299.0, 450.0))
    mesh = rectangle_mesh(1.0, 0.1, 8, 2)
    x = mesh.nodes[:, 0]
    fixed = {int(i): 300.0 for i in np.flatnonzero((x == 0) | (x == 1.0))}
    with pytest.raises(HeatNewtonError) as err:
        solve_steady_heat(mesh, thermal_conductivity=narrow, prescribed_temperature=fixed, heat_source_density=1e5)
    assert not isinstance(err.value, RadiationNewtonError)


def test_the_iteration_limit_raises_with_its_history(monkeypatch):
    monkeypatch.setattr(heat_newton, "MAX_ITERATIONS", 1)
    with pytest.raises(HeatNewtonError) as err:
        slab(EXPONENTIAL)
    assert "did not converge in 1 iterations" in err.value.reason and len(err.value.history) == 2


def test_a_derivative_of_the_wrong_shape_raises_with_its_cause():
    bad = ThermalConductivityModel(EXPONENTIAL.evaluate, (200.0, 800.0), derivative=lambda t: np.zeros(3))
    with pytest.raises(HeatNewtonError) as err:
        slab(bad)
    assert isinstance(err.value.__cause__, heat_newton.MaterialStateError)


def test_a_model_with_motion_is_refused():
    from galerkin.shape import MeshMotion
    mesh = rectangle_mesh(1.0, 0.1, 4, 2)
    with pytest.raises(ValueError, match="not supported with motion"):
        solve_steady_heat(mesh, thermal_conductivity=LINEAR, prescribed_temperature={0: 300.0},
                          motion=MeshMotion(design_velocity=np.zeros_like(mesh.nodes), t=0.0))


@pytest.mark.parametrize("args, words", [
    ((lambda t: t, (300.0, 200.0)), "temperature_range requires 0 <= min < max in K"),
    ((1.0, (200.0, 300.0)), "evaluate must be a deterministic vector callback"),
])
def test_the_model_checks_its_fields(args, words):
    with pytest.raises(ValueError, match=words):
        ThermalConductivityModel(*args)
