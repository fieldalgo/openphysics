# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Unit checks of galerkin.buckling3d: the quadrature rule, the prestress, the refusals and the result form.

The registered acceptance cases (Euler columns, plates, the restrained bar, the stored scikit-fem
values) are in ``test_buckling3d_columns.py``, ``test_buckling3d_plates.py``,
``test_buckling3d_thermal.py``, ``test_buckling3d_skfem_values.py`` and ``test_buckling3d_refusals.py``;
the cases here use other geometry and material.
"""
import math

import numpy as np
import pytest

from galerkin.buckling3d import RULE14, solve_linear_buckling_3d
from galerkin import buckling3d
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.thermoelasticity3d import solve_thermoelasticity_3d

B, L = 1.0, 8.0
TRACTION = {"z1": (0, 0, -1.0), "z0": (0, 0, 1.0)}


def column(quadratic, n=1, cells=12):
    mesh = box_mesh(B, B, L, n, n, cells)
    return QuadraticMesh3D.from_mesh(mesh) if quadratic else mesh


def at(mesh, x, y, z):
    d = np.linalg.norm(mesh.nodes - np.array([x, y, z]), axis=1)
    i = int(np.argmin(d))
    assert d[i] < 1e-12
    return i


def supports(mesh):
    """(buckling: pinned ends, prestress: the uniform-field point set)."""
    nodes = mesh.nodes
    ends = np.flatnonzero((np.abs(nodes[:, 2]) < 1e-12) | (np.abs(nodes[:, 2] - L) < 1e-12))
    pinned = {(int(i), c): 0.0 for i in ends for c in (0, 1)}
    pinned[(at(mesh, 0, 0, 0), 2)] = 0.0
    o = at(mesh, 0, 0, 0)
    pre = {(o, 0): 0.0, (o, 1): 0.0, (o, 2): 0.0, (at(mesh, 0, 0, L), 0): 0.0, (at(mesh, 0, 0, L), 1): 0.0,
           (at(mesh, B, 0, 0), 1): 0.0, (at(mesh, 0, B, 0), 0): 0.0}
    return pinned, pre


def test_rule14_has_positive_weights_and_is_exact_to_degree_five():
    points, weights = RULE14
    assert points.shape == (14, 4) and weights.shape == (14,)
    assert np.all(weights > 0) and abs(weights.sum() - 1) <= 1e-15
    assert np.all(points >= 0) and np.allclose(points.sum(axis=1), 1, atol=1e-15)
    xyz = points[:, 1:]
    inexact_six = 0
    for degree in range(7):
        for a in range(degree + 1):
            for b in range(degree + 1 - a):
                c = degree - a - b
                exact = math.factorial(a) * math.factorial(b) * math.factorial(c) / math.factorial(degree + 3)
                got = np.sum(weights * xyz[:, 0] ** a * xyz[:, 1] ** b * xyz[:, 2] ** c) / 6
                if degree <= 5:
                    assert abs(got - exact) <= 1e-14 * exact, (a, b, c)
                elif abs(got - exact) > 1e-12 * exact:
                    inexact_six += 1
    assert inexact_six > 0      # the check can tell a degree-5 rule from a degree-6 one


@pytest.mark.parametrize("quadratic", [False, True])
def test_the_prestress_is_the_static_solution_s_stress(quadratic):
    mesh = column(quadratic)
    _, pre = supports(mesh)
    sigma, static = buckling3d.prestress_state(
        mesh, youngs_modulus=3.0, poisson_ratio=0.27, prestress_displacement=pre, traction=TRACTION,
        body_force_density=None, temperature=None, stress_free_temperature=None, linear_expansion_coefficient=None)
    if quadratic:
        mean = np.einsum("q,tqij->tij", RULE14[1], sigma)     # RULE14 is exact for the linear P2 stress
    else:
        mean = sigma[:, 0]
    assert np.allclose(mean, static.stress, rtol=0, atol=1e-12)
    assert np.allclose(sigma[..., 2, 2], -1.0, atol=1e-12)    # the uniform field: -P/A with P = A = 1


def test_the_thermal_prestress_matches_the_thermoelastic_solution():
    mesh = column(True)
    _, pre = supports(mesh)
    temperature = 300.0 + 2.0 * mesh.nodes[:, 0] + 0.5 * mesh.nodes[:, 2]
    sigma, static = buckling3d.prestress_state(
        mesh, youngs_modulus=3.0, poisson_ratio=0.27, prestress_displacement=pre, traction=None,
        body_force_density=None, temperature=temperature, stress_free_temperature=300.0,
        linear_expansion_coefficient=1e-3)
    mean = np.einsum("q,tqij->tij", RULE14[1], sigma)
    assert np.allclose(mean, static.stress, rtol=0, atol=1e-12 * np.abs(static.stress).max())


@pytest.mark.parametrize("quadratic", [False, True])
def test_a_compressed_column_buckles_with_normalized_modes(quadratic):
    mesh = column(quadratic)
    pinned, pre = supports(mesh)
    result = solve_linear_buckling_3d(mesh, youngs_modulus=1.0, poisson_ratio=0.3, prescribed_displacement=pinned,
                                      prestress_displacement=pre, traction=TRACTION, mode_count=3)
    assert np.all(np.diff(result.load_factor) >= 0) and np.all(result.load_factor > 0)
    assert np.all(result.relative_residual <= 1e-6)
    for mode in result.buckling_displacement:
        assert np.max(np.abs(mode)) == 1.0 and mode.ravel()[np.argmax(np.abs(mode))] == 1.0
    assert result.buckling_displacement.shape == (3, mesh.num_nodes, 3)
    for (node, component) in pinned:
        assert np.all(result.buckling_displacement[:, node, component] == 0)
    # twice the load halves the factor
    double = solve_linear_buckling_3d(mesh, youngs_modulus=1.0, poisson_ratio=0.3, prescribed_displacement=pinned,
                                      prestress_displacement=pre,
                                      traction={k: tuple(2 * x for x in v) for k, v in TRACTION.items()})
    assert abs(double.load_factor[0] * 2 / result.load_factor[0] - 1) <= 1e-9


def test_no_load_is_refused_before_any_solve(monkeypatch):
    mesh = column(False)
    pinned, _ = supports(mesh)
    monkeypatch.setattr(buckling3d, "prestress_state", lambda *a, **k: pytest.fail("the prestress was solved"))
    with pytest.raises(ValueError, match="the prestress is zero: there is no buckling load"):
        solve_linear_buckling_3d(mesh, youngs_modulus=1.0, poisson_ratio=0.3, prescribed_displacement=pinned)


def test_a_zero_load_is_refused_before_the_eigensolve(monkeypatch):
    mesh = column(False)
    pinned, pre = supports(mesh)
    monkeypatch.setattr(buckling3d, "_largest_theta", lambda *a, **k: pytest.fail("the eigensolver ran"))
    with pytest.raises(ValueError, match="the prestress is zero: there is no buckling load"):
        solve_linear_buckling_3d(mesh, youngs_modulus=1.0, poisson_ratio=0.3, prescribed_displacement=pinned,
                                 prestress_displacement=pre, traction={"z1": (0, 0, 0.0)})


def test_tension_has_no_positive_load_factor():
    mesh = column(False)
    pinned, pre = supports(mesh)
    with pytest.raises(ValueError, match="no positive load factor: the prestress does not compress any mode"):
        solve_linear_buckling_3d(mesh, youngs_modulus=1.0, poisson_ratio=0.3, prescribed_displacement=pinned,
                                 prestress_displacement=pre,
                                 traction={k: tuple(-x for x in v) for k, v in TRACTION.items()})


def test_fewer_positive_factors_than_asked_is_refused_by_count():
    mesh = box_mesh(1.0, 1.0, 1.0, 1, 1, 1)      # 8 nodes, 12 free components: a small pencil, solved densely
    nodes = mesh.nodes
    bottom = np.flatnonzero(np.abs(nodes[:, 2]) < 1e-12)
    fixed = {(int(i), c): 0.0 for i in bottom for c in range(3)}
    # a shear prestress: theta of both signs, so the positive count is below the free count
    shear = {"z1": (1.0, 0, 0)}
    sigma, _ = buckling3d.prestress_state(mesh, youngs_modulus=1.0, poisson_ratio=0.3, prestress_displacement=fixed,
                                     traction=shear, body_force_density=None, temperature=None,
                                     stress_free_temperature=None, linear_expansion_coefficient=None)
    free = np.setdiff1d(np.arange(3 * mesh.num_nodes), [3 * n + c for n, c in fixed])
    k = buckling3d.elastic_stiffness(mesh, 1.0, 0.3)[free][:, free]
    ks = buckling3d.geometric_stiffness(mesh, sigma)[free][:, free]
    theta, _ = buckling3d._largest_theta(-ks, k, free.size)
    positive = int(np.sum(theta > buckling3d.ZERO_THETA * np.max(np.abs(theta))))
    assert 0 < positive < free.size
    result = solve_linear_buckling_3d(mesh, youngs_modulus=1.0, poisson_ratio=0.3, prescribed_displacement=fixed,
                                      traction=shear, mode_count=positive)
    assert len(result.load_factor) == positive and np.all(result.load_factor > 0)
    with pytest.raises(ValueError, match=rf"only {positive} positive load factor\(s\) found, fewer than "
                                         rf"mode_count = {positive + 1}"):
        solve_linear_buckling_3d(mesh, youngs_modulus=1.0, poisson_ratio=0.3, prescribed_displacement=fixed,
                                 traction=shear, mode_count=positive + 1)


def test_nonzero_buckling_supports_are_refused():
    mesh = column(False)
    pinned, pre = supports(mesh)
    pinned[next(iter(pinned))] = 1e-3
    with pytest.raises(ValueError, match="buckling supports \\(prescribed_displacement\\) must be zero"):
        solve_linear_buckling_3d(mesh, youngs_modulus=1.0, poisson_ratio=0.3, prescribed_displacement=pinned,
                                 prestress_displacement=pre, traction=TRACTION)


def test_temperature_options_need_a_temperature():
    mesh = column(False)
    pinned, pre = supports(mesh)
    with pytest.raises(ValueError, match="need a temperature"):
        solve_linear_buckling_3d(mesh, youngs_modulus=1.0, poisson_ratio=0.3, prescribed_displacement=pinned,
                                 prestress_displacement=pre, traction=TRACTION, stress_free_temperature=300.0)


def test_tension_on_a_large_pencil_is_refused_by_the_words_not_by_arpack():
    mesh = column(True, n=2, cells=20)     # P2, about 3000 free components: the ARPACK path
    pinned, pre = supports(mesh)
    assert 3 * mesh.num_nodes - len(pinned) > 96
    with pytest.raises(ValueError, match="^no positive load factor: the prestress does not compress any mode"):
        solve_linear_buckling_3d(mesh, youngs_modulus=1.0, poisson_ratio=0.3, prescribed_displacement=pinned,
                                 prestress_displacement=pre,
                                 traction={k: tuple(-x for x in v) for k, v in TRACTION.items()})


def test_the_fallback_search_gives_the_same_factors_as_the_direct_one(monkeypatch):
    mesh = column(True, n=2, cells=20)
    pinned, pre = supports(mesh)
    kw = dict(youngs_modulus=1.0, poisson_ratio=0.3, prescribed_displacement=pinned, prestress_displacement=pre,
              traction=TRACTION, mode_count=3)
    direct = solve_linear_buckling_3d(mesh, **kw).load_factor
    monkeypatch.setattr(buckling3d, "LA_ITERATIONS", 1)      # the largest-algebraic search gives up at once
    fallback = solve_linear_buckling_3d(mesh, **kw).load_factor
    assert np.allclose(fallback, direct, rtol=1e-10, atol=0)
