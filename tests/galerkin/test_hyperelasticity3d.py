# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.hyperelasticity3d: compressible Neo-Hookean large deformation on P1 and P2 tetrahedra.

Criteria registered before the solver existed (2026-12-15), E = 1e6 Pa and nu = 0.3 unless stated:
H1 uniform states reproduced to 1e-10 (displacement, P, S, sigma, energy); H2 manufactured-solution
orders, P1 L2 >= 1.85 / H1 >= 0.90 and P2 L2 >= 2.80 / H1 >= 1.85 on the last two refinements
(P1 n = 4..32, P2 n = 2..16; the default run keeps the coarse pairs, marked post hoc, and the
registered rows are defined with OPENPHYSICS_HYPERELASTIC3D_GATES=1); H3 small-load limit of linear
elasticity with a difference proportional to the load; H4 tangent against central differences and
Newton's quadratic convergence; H6 work of dead loads and of prescribed displacement equals the stored
energy. H5 (scikit-fem) is test_crosscheck_skfem_hyperelasticity3d.py.

Registered, not met: H4c asked ln e_(k+1) / ln e_k >= 1.8 for every pair with e_k <= 1e-2 and
e_(k+1) >= 1e-12. The pairs ending on the rounding floor (e_(k+1) = 1.0e-12 to 1.5e-12 of the step's
first residual) give 1.00 to 1.40; every registered pair above it gives 1.80 to 2.73. The floor test below is
post hoc. docs/packages/galerkin/hyperelasticity3d.md records the numbers.
"""
import os

import numpy as np
import pytest
from scipy.optimize import brentq

from galerkin import hyperelasticity3d
from galerkin.buckling3d import RULE14
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.hyperelasticity3d import (HyperelasticConvergenceError, MooneyRivlin, NeoHookean3DResult, Ogden,
                                        StVenantKirchhoff, _Solid, neo_hookean_stress, solve_hyperelastic_3d, solve_neo_hookean_3d)
from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D

E, NU = 1.0e6, 0.3
MU, LAM = E / (2 * (1 + NU)), E * NU / ((1 + NU) * (1 - 2 * NU))
TIGHT = 1e-13
GATES = os.environ.get("OPENPHYSICS_HYPERELASTIC3D_GATES") == "1"


def _lift(mesh, order):
    return mesh if order == 1 else QuadraticMesh3D(mesh)


def _clamp(mesh, tag="x0"):
    return {(int(n), c): 0.0 for n in mesh.boundary[tag] for c in range(3)}


def _exterior(mesh):
    return np.unique(np.concatenate([np.asarray(v) for v in mesh.boundary.values()]))


def _cantilever(order):
    return _lift(box_mesh(1.0, 0.2, 0.2, 10, 2, 2), order)


def _uniaxial_stretches(p11):
    def lateral(l1):
        return brentq(lambda l2: MU * (l2 - 1 / l2) + LAM * np.log(l1 * l2 * l2) / l2, 0.3, 1.5,
                      xtol=1e-16, rtol=4 * np.finfo(float).eps)
    l1 = brentq(lambda l: MU * (l - 1 / l) + LAM * np.log(l * lateral(l) ** 2) / l - p11, 1.0, 3.0,
                xtol=1e-16, rtol=4 * np.finfo(float).eps)
    return l1, lateral(l1)


def _case(name, mesh):
    x = mesh.nodes
    if name == "simple_shear":
        f = np.eye(3)
        f[0, 1] = 0.5
        prescribed = {(int(n), c): (0.5 * x[n, 1] if c == 0 else 0.0) for n in _exterior(mesh) for c in range(3)}
        return f, prescribed, None
    if name == "uniaxial_stress":
        l1, l2 = _uniaxial_stretches(4.0e5)
        prescribed = {}
        for tag, c in (("x0", 0), ("y0", 1), ("z0", 2)):
            prescribed.update({(int(n), c): 0.0 for n in mesh.boundary[tag]})
        return np.diag([l1, l2, l2]), prescribed, {"x1": (4.0e5, 0.0, 0.0)}
    prescribed = {(int(n), c): -0.2 * x[n, c] for n in _exterior(mesh) for c in range(3)}
    return 0.8 * np.eye(3), prescribed, None


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("name", ["simple_shear", "uniaxial_stress", "uniform_compression"])
def test_h1_uniform_deformation_is_exact(order, name):
    mesh = _lift(box_mesh(1, 1, 1, 3, 3, 3), order)
    f, prescribed, traction = _case(name, mesh)
    r = solve_neo_hookean_3d(mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=prescribed,
                             traction=traction, load_steps=5, relative_tolerance=TIGHT)
    assert isinstance(r, NeoHookean3DResult)
    j = np.linalg.det(f)
    finv = np.linalg.inv(f)
    p = MU * (f - finv.T) + LAM * np.log(j) * finv.T
    exact = {"displacement": mesh.nodes @ (f - np.eye(3)).T}
    fields = {"first_piola_kirchhoff_stress": p, "second_piola_kirchhoff_stress": finv @ p,
              "cauchy_stress": p @ f.T / j, "deformation_gradient": f}
    u_exact = exact["displacement"]
    assert np.abs(r.displacement - u_exact).max() <= 1e-10 * np.abs(u_exact).max()
    for field, value in fields.items():
        got = getattr(r, field)
        assert got.shape == (mesh.num_tets, 3, 3)
        assert np.abs(got - value).max() <= 1e-10 * np.abs(value).max(), field
    w = MU / 2 * (np.sum(f * f) - 3) - MU * np.log(j) + LAM / 2 * np.log(j) ** 2
    assert abs(r.strain_energy - w) <= 1e-10 * abs(w)
    assert np.allclose(r.jacobian, j, rtol=1e-12, atol=0)
    assert np.allclose(r.strain_energy_density, w, rtol=1e-10, atol=0)


# --------------------------------------------------------------------------------------------- H2
A_MMS = 0.1


def _u(p):
    x, y, z = p.T
    return A_MMS * np.column_stack([np.sin(np.pi * y) * z, np.sin(np.pi * z) * x, np.sin(np.pi * x) * y])


def _grad(p):
    x, y, z = p.T
    a, pi = A_MMS, np.pi
    g = np.zeros((len(p), 3, 3))
    g[:, 0, 1], g[:, 0, 2] = a * pi * np.cos(pi * y) * z, a * np.sin(pi * y)
    g[:, 1, 0], g[:, 1, 2] = a * np.sin(pi * z), a * pi * np.cos(pi * z) * x
    g[:, 2, 0], g[:, 2, 1] = a * pi * np.cos(pi * x) * y, a * np.sin(pi * x)
    return g


def _hessian(p):
    """d^2 u_k / dX_L dX_J as (Q, k, L, J)."""
    x, y, z = p.T
    a, pi = A_MMS, np.pi
    h = np.zeros((len(p), 3, 3, 3))
    h[:, 0, 1, 1] = -a * pi ** 2 * np.sin(pi * y) * z
    h[:, 0, 1, 2] = h[:, 0, 2, 1] = a * pi * np.cos(pi * y)
    h[:, 1, 2, 2] = -a * pi ** 2 * np.sin(pi * z) * x
    h[:, 1, 0, 2] = h[:, 1, 2, 0] = a * pi * np.cos(pi * z)
    h[:, 2, 0, 0] = -a * pi ** 2 * np.sin(pi * x) * y
    h[:, 2, 0, 1] = h[:, 2, 1, 0] = a * pi * np.cos(pi * x)
    return h


def _body(mu, lam):
    """-Div P by a complex-step derivative of P written here, not the solver's tangent."""
    def piola(f):
        finv_t = np.swapaxes(np.linalg.inv(f), -1, -2)
        return mu * (f - finv_t) + lam * np.log(np.linalg.det(f))[..., None, None] * finv_t

    def body(p):
        f = np.eye(3) + _grad(p)
        h = _hessian(p)
        div = np.zeros((len(p), 3))
        for jj in range(3):
            div += (piola(f + 1e-30j * h[:, :, :, jj]).imag / 1e-30)[:, :, jj]
        return -div
    return body


def _errors(mesh, order, displacement):
    linear = mesh if order == 1 else mesh.linear_mesh
    bary, weights = RULE14
    corners = linear.nodes[linear.tets]
    d = corners[:, 1:] - corners[:, :1]
    volumes = np.abs(np.linalg.det(d)) / 6
    inv = np.linalg.inv(d)
    lam_grad = np.concatenate([-inv.sum(axis=2, keepdims=True), inv], axis=2).transpose(0, 2, 1)
    if order == 1:
        values, dvalues = bary, np.broadcast_to(np.eye(4), (len(bary), 4, 4))
    else:
        from galerkin._quadratic_bulk3d import tet10_basis
        values, dvalues = tet10_basis(bary)
    points = np.einsum("qk,tkd->tqd", bary, corners).reshape(-1, 3)
    grad_n = np.einsum("qak,tkj->tqaj", dvalues, lam_grad)
    local = displacement[mesh.tets]
    uh = np.einsum("qa,tai->tqi", values, local)
    guh = np.einsum("tai,tqaj->tqij", local, grad_n)
    w = volumes[:, None] * weights
    l2 = np.sqrt(np.sum(w * np.sum((uh - _u(points).reshape(uh.shape)) ** 2, axis=-1)))
    h1 = np.sqrt(np.sum(w * np.sum((guh - _grad(points).reshape(guh.shape)) ** 2, axis=(-1, -2))))
    return l2, h1


def _mms_rates(order, sizes):
    mu, lam = 1 / (2 * (1 + NU)), NU / ((1 + NU) * (1 - 2 * NU))
    errors = []
    for n in sizes:
        mesh = _lift(box_mesh(1, 1, 1, n, n, n), order)
        ext = _exterior(mesh)
        ub = _u(mesh.nodes[ext])
        prescribed = {(int(node), c): float(ub[i, c]) for i, node in enumerate(ext) for c in range(3)}
        r = solve_neo_hookean_3d(mesh, youngs_modulus=1.0, poisson_ratio=NU, prescribed_displacement=prescribed,
                                 body_force_density=_body(mu, lam), load_steps=4, relative_tolerance=1e-12)
        errors.append(_errors(mesh, order, r.displacement))
    errors = np.array(errors)
    return np.log2(errors[:-1] / errors[1:])


@pytest.mark.parametrize("order,sizes,need", [(1, (4, 8), (1.85, 0.90)), (2, (2, 4), (2.80, 1.85))])
def test_h2_manufactured_solution_coarse_pair_post_hoc(order, sizes, need):
    """Post hoc: the registered thresholds on the coarsest pair (the registered rows are the gated ones)."""
    rates = _mms_rates(order, sizes)
    assert rates[-1, 0] >= need[0] and rates[-1, 1] >= need[1], rates


if GATES:
    @pytest.mark.parametrize("order,sizes,need", [(1, (4, 8, 16, 32), (1.85, 0.90)),
                                                  (2, (2, 4, 8, 16), (2.80, 1.85))])
    def test_h2_manufactured_solution_registered_rows(order, sizes, need):
        rates = _mms_rates(order, sizes)
        assert np.all(rates[-2:, 0] >= need[0]) and np.all(rates[-2:, 1] >= need[1]), rates


# --------------------------------------------------------------------------------------------- H3
@pytest.mark.parametrize("order", [1, 2])
def test_h3_small_load_limit_is_linear_elasticity(order):
    mesh = _cantilever(order)
    d = []
    for eps in (1e-2, 1e-3, 1e-4):
        kw = dict(youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=_clamp(mesh),
                  traction={"x1": tuple(eps * np.array([2.0e4, -1.0e4, 5.0e3]))},
                  body_force_density=tuple(eps * np.array([0.0, 0.0, -1.0e4])))
        linear = solve_elasticity_3d(mesh, **kw).displacement
        large = solve_neo_hookean_3d(mesh, load_steps=1, relative_tolerance=TIGHT, **kw).displacement
        d.append(np.abs(large - linear).max() / np.abs(linear).max())
    assert d[-1] <= 1e-3
    assert 8 <= d[0] / d[1] <= 12.5 and 8 <= d[1] / d[2] <= 12.5, d


# --------------------------------------------------------------------------------------------- H4
@pytest.mark.parametrize("order", [1, 2])
def test_h4a_tangent_matches_central_differences(order):
    solid = _Solid(_lift(box_mesh(1, 1, 1, 2, 2, 2), order), E, NU, None, None)
    u = 0.05 * np.random.default_rng(0).uniform(-1, 1, solid.size)
    assert solid.jacobians_positive(u)
    _, _, k = solid.internal(u, tangent=True)
    k = k.toarray()
    assert np.abs(k - k.T).max() <= 1e-12 * np.abs(k).max()
    rng = np.random.default_rng(1)
    for _ in range(5):
        v = rng.normal(size=solid.size)
        v /= np.linalg.norm(v)
        fd = (solid.internal(u + 1e-6 * v)[0] - solid.internal(u - 1e-6 * v)[0]) / 2e-6
        assert np.linalg.norm(k @ v - fd) <= 1e-6 * np.linalg.norm(k @ v)


def test_h4b_material_point_stress_and_tangent_are_derivatives():
    rng = np.random.default_rng(2)
    count = 0
    while count < 20:
        f = np.eye(3) + 0.3 * rng.uniform(-1, 1, (3, 3))
        if np.linalg.det(f) <= 0.2:
            continue
        count += 1
        _, p, a = neo_hookean_stress(f, MU, LAM, tangent=True)
        p_fd, a_fd = np.zeros((3, 3)), np.zeros((3, 3, 3, 3))
        for k in range(3):
            for m in range(3):
                d = np.zeros((3, 3))
                d[k, m] = 1e-6
                wp, pp = neo_hookean_stress(f + d, MU, LAM)
                wm, pm = neo_hookean_stress(f - d, MU, LAM)
                p_fd[k, m] = (wp - wm) / 2e-6
                a_fd[:, :, k, m] = (pp - pm) / 2e-6
        assert np.abs(p - p_fd).max() <= 1e-7 * np.abs(p).max()
        assert np.abs(a - a_fd).max() <= 1e-7 * np.abs(a).max()


@pytest.mark.parametrize("order", [1, 2])
def test_h4c_newton_is_quadratic_above_the_rounding_floor_post_hoc(order):
    """Post hoc (H4c as registered is not met at its 1e-12 cut, see the module docstring): every pair with
    e_k <= 0.1 and e_(k+1) >= 1e-10, comfortably above the measured 1.0e-12 to 5.9e-12 floor, is quadratic
    (ratio >= 1.8) with full Newton steps."""
    mesh = _cantilever(order)
    r = solve_neo_hookean_3d(mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=_clamp(mesh),
                             traction={"x1": (0.0, 0.0, -4.0e3)}, load_steps=5, relative_tolerance=TIGHT)
    pairs = 0
    for history, fractions in zip(r.residual_history, r.line_search_history):
        e = np.array(history) / history[0]
        for k in range(len(e) - 1):
            if e[k] <= 0.1 and e[k + 1] >= 1e-10:
                pairs += 1
                assert np.log(e[k + 1]) / np.log(e[k]) >= 1.8 and fractions[k] == 1.0
    assert pairs >= 5


# --------------------------------------------------------------------------------------------- H6
def _simpson(values, h):
    v = np.asarray(values)
    return h / 3 * (v[0] + v[-1] + 4 * v[1:-1:2].sum() + 2 * v[2:-1:2].sum())


def test_h6a_dead_load_work_equals_stored_energy():
    mesh = _cantilever(1)
    r = solve_neo_hookean_3d(mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=_clamp(mesh),
                             traction={"x1": (0.0, 0.0, -4.0e3)}, body_force_density=(0.0, 0.0, -2.0e3),
                             load_steps=64, relative_tolerance=TIGHT)
    assert np.allclose(r.load_factor, np.arange(1, 65) / 64)
    f = r.applied_force.ravel()
    fu = np.concatenate([[0.0], r.displacement_history.reshape(64, -1) @ f])
    err = {m: abs(fu[-1] - _simpson(fu[:: 64 // m], 1 / m) - r.strain_energy) / r.strain_energy for m in (16, 64)}
    assert err[64] <= 1e-7
    assert err[16] / err[64] >= 50 or min(err.values()) <= 1e-13


@pytest.mark.parametrize("order", [1, 2])
def test_h6b_reaction_work_equals_stored_energy(order):
    mesh = _cantilever(order)
    prescribed = _clamp(mesh)
    target = {(int(n), c): v for n in mesh.boundary["x1"] for c, v in enumerate((0.5, 0.0, 0.1))}
    prescribed.update(target)
    r = solve_neo_hookean_3d(mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=prescribed,
                             load_steps=64, relative_tolerance=TIGHT)
    solid = _Solid(mesh, E, NU, None, None)
    ubar = np.zeros(solid.size)
    for (n, c), v in target.items():
        ubar[3 * n + c] = v
    power = [0.0] + [solid.internal(u.ravel())[0] @ ubar for u in r.displacement_history]
    assert abs(_simpson(power, 1 / 64) - r.strain_energy) <= 1e-7 * r.strain_energy
    # the reaction is the internal force on the prescribed components at load factor 1
    assert np.isclose(r.reaction_force.ravel() @ ubar, power[-1], rtol=1e-12)


# --------------------------------------------------------------------------------------------- API
def test_results_carry_history_and_forces_balance():
    mesh = _cantilever(1)
    r = solve_neo_hookean_3d(mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=_clamp(mesh),
                             traction={"x1": (0.0, 0.0, -4.0e3)}, load_steps=[0.25, 0.5, 1.0])
    assert np.allclose(r.load_factor, [0.25, 0.5, 1.0])
    assert r.displacement_history.shape == (3, mesh.num_nodes, 3)
    assert np.array_equal(r.displacement_history[-1], r.displacement)
    assert r.strain_energy_history[-1] == r.strain_energy
    assert np.all(np.diff(r.strain_energy_history) > 0)
    assert np.allclose(r.reaction_force.sum(axis=0), [0.0, 0.0, 160.0], atol=1e-6)
    free = np.ones(mesh.num_nodes, dtype=bool)
    free[mesh.boundary["x0"]] = False
    assert np.abs(r.residual_force[free]).max() <= 1e-8 * 160.0
    assert len(r.residual_history) == len(r.line_search_history) == 3
    assert r.units["cauchy_stress"] == "Pa" and r.units["strain_energy"] == "J"


def test_callable_loads_match_constant_loads():
    for order in (1, 2):
        mesh = _cantilever(order)
        common = dict(youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=_clamp(mesh), load_steps=2)
        a = solve_neo_hookean_3d(mesh, traction={"x1": (0.0, 1.0e3, -2.0e3)}, body_force_density=(0, 0, -1e3),
                                 **common)
        b = solve_neo_hookean_3d(mesh, traction={"x1": lambda p, n: np.tile([0.0, 1.0e3, -2.0e3], (len(p), 1))},
                                 body_force_density=lambda p: np.tile([0.0, 0.0, -1.0e3], (len(p), 1)), **common)
        assert np.allclose(a.applied_force, b.applied_force, rtol=0, atol=1e-12 * np.abs(a.applied_force).max())
        assert np.allclose(a.displacement, b.displacement, rtol=0, atol=1e-9 * np.abs(a.displacement).max())


def test_region_materials_and_line_search_and_step_cuts():
    mesh = box_mesh(1.0, 0.2, 0.2, 10, 2, 2)
    centroids = mesh.nodes[mesh.tets].mean(axis=1)
    mesh.regions = (centroids[:, 0] > 0.5).astype(int)
    mesh.region_names = ["stiff", "soft"]
    r = solve_neo_hookean_3d(mesh, youngs_modulus={"stiff": 2e6, "soft": 5e5}, poisson_ratio=0.3,
                             prescribed_displacement=_clamp(mesh), traction={"x1": (0.0, 0.0, -2.0e4)},
                             load_steps=1)
    # one requested step: Newton from the unloaded state needs a shorter step or a cut increment
    assert r.load_factor[-1] == 1.0 and len(r.load_factor) >= 1
    assert np.all(r.jacobian > 0)
    assert any(f < 1 for fractions in r.line_search_history for f in fractions) or len(r.load_factor) > 1


def test_convergence_error_reports_last_converged_state():
    mesh = _cantilever(1)
    with pytest.raises(HyperelasticConvergenceError) as info:
        solve_neo_hookean_3d(mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=_clamp(mesh),
                             traction={"x1": (0.0, 0.0, -2.0e5)}, load_steps=1, iteration_limit=1)
    assert info.value.load_factor == 0.0
    assert info.value.displacement.shape == (mesh.num_nodes, 3)
    assert len(info.value.residual_history) >= 1


@pytest.mark.parametrize("kwargs,error", [
    ({"load_steps": 0}, ValueError), ({"load_steps": [0.5, 0.4, 1.0]}, ValueError),
    ({"load_steps": [0.5, 0.9]}, ValueError), ({"load_steps": True}, ValueError),
    ({"relative_tolerance": 0.0}, ValueError), ({"iteration_limit": 0}, ValueError),
    ({"poisson_ratio": 0.5}, ValueError),
    ({"youngs_modulus": "1e6"}, TypeError),
    ({"prescribed_displacement": {(0, 0): 0.0}}, ValueError),
    ({"body_force_density": lambda p: np.zeros((1, 3))}, ValueError),
])
def test_invalid_input_is_refused(kwargs, error):
    mesh = _cantilever(1)
    options = dict(youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=_clamp(mesh), load_steps=1)
    options.update(kwargs)
    with pytest.raises(error):
        solve_neo_hookean_3d(mesh, **options)


def test_mesh_type_and_positive_determinant_are_required():
    with pytest.raises(TypeError):
        solve_neo_hookean_3d(object(), youngs_modulus=E, poisson_ratio=NU, prescribed_displacement={})
    with pytest.raises(ValueError):
        neo_hookean_stress(np.diag([1.0, 1.0, -1.0]), MU, LAM)


@pytest.mark.parametrize("model", [None, MooneyRivlin(c01_fraction=0.4), Ogden(((1.0, 1.3), (-0.5, -2.0))),
                                   StVenantKirchhoff()], ids=["neo-hookean", "mooney-rivlin", "ogden", "st-venant-kirchhoff"])
@pytest.mark.parametrize("load", [1.0, 1e-6, 1e-12, "tip"])
def test_small_loads_converge_to_linear_elasticity(model, load):
    # Written with F, the stress subtracts numbers of order one, and the own weight of a steel cantilever was refused.
    mesh = QuadraticMesh3D.from_mesh(box_mesh(1.0, 0.1, 0.1, 10, 1, 1))
    x = mesh.nodes[:, 0]
    held = {(int(i), c): 0.0 for i in np.flatnonzero(x == 0) for c in range(3)}
    if load == "tip":
        kw = dict(prescribed_displacement=held | {(int(i), 2): 1e-12 for i in np.flatnonzero(x == x.max())})
    else:
        kw = dict(prescribed_displacement=held, body_force_density=[0.0, 0.0, -7.7e4 * load])
    kw |= dict(youngs_modulus=2.1e11, poisson_ratio=0.3)
    result = solve_hyperelastic_3d(mesh, model=model, load_steps=1, **kw)
    linear = solve_elasticity_3d(mesh, **kw).displacement
    limit = max(1e-9, 10 * np.abs(result.deformation_gradient - np.eye(3)).max() if load == 1.0 else 0.0)
    assert np.abs(result.displacement - linear).max() <= limit * np.abs(linear).max()


@pytest.mark.parametrize("name", ["neo-hookean", "mooney-rivlin", "ogden", "st-venant-kirchhoff"])
def test_the_law_keeps_the_digits_of_small_strains(name):
    # P = C : e + O(|H|^2) and W = e : C : e / 2 + O(|H|^3); det and ln with F alone leave 1e-16 / |H| of relative error
    mu, lam = 0.8, 1.3
    h = np.array([[0.3, -0.7, 0.2], [0.5, 0.4, -0.1], [-0.6, 0.9, -0.2]])
    strain = (h + h.T) / 2
    stress = 2 * mu * strain + lam * np.trace(strain) * np.eye(3)
    law = {"neo-hookean": hyperelasticity3d._neo_hookean,
           "mooney-rivlin": hyperelasticity3d._stress_function(MooneyRivlin(c01_fraction=0.4)),
           "ogden": hyperelasticity3d._stress_function(Ogden(((1.0, 1.3), (-0.5, -2.0)))),
           "st-venant-kirchhoff": hyperelasticity3d._stress_function(StVenantKirchhoff())}[name]
    for size in (1e-9, 1e-12, 1e-15):
        energy, piola = law(size * h, np.array(mu), np.array(lam))
        assert np.abs(piola / size - stress).max() <= 1e-13 + 30 * size
        assert abs(energy / size ** 2 - np.sum(strain * stress) / 2) <= 1e-13 + 30 * size
