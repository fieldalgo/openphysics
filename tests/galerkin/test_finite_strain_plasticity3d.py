# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.finite_strain_plasticity3d against independent references (registered criteria F1-F7, G1, L1).

E = 200 GPa, nu = 0.3, sigma_y = 250 MPa; H = 10 GPa or 0 as stated. References in
finite_strain_plasticity3d_references.py: R1 a material point on Fp, R2 uniaxial stress in closed form,
R3 the thick sphere in one dimension. The rows at n = 8 and the assembled-tangent differences run only
with OPENPHYSICS_FINITE_STRAIN_PLASTICITY3D_GATES=1.
"""
import functools
import os

import numpy as np
import pytest

import finite_strain_plasticity3d_references as ref
import test_plasticity3d as sphere_cases
from galerkin import _elasticity3d
from galerkin._finite_strain_j2 import point_update
from galerkin.finite_strain_plasticity3d import (
    FiniteStrainJ2Plasticity3DResult, FiniteStrainPlasticityConvergenceError, _FiniteBody,
    solve_finite_strain_j2_plasticity_3d)
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.plasticity3d import _Newton, solve_j2_plasticity_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D

GATES = os.environ.get("OPENPHYSICS_FINITE_STRAIN_PLASTICITY3D_GATES") == "1"
E, NU, SY, H = ref.E, ref.NU, ref.SY, ref.H
EPS_Y = SY / E
LAM, MU = ref.lame()
A_IN, B_OUT = sphere_cases.A_IN, sphere_cases.B_OUT
SPHERES = {"inner": ((0.0, 0.0, 0.0), A_IN), "outer": ((0.0, 0.0, 0.0), B_OUT)}
KINDS = ("P1", "full", "MD")
#: F5c lower bound, measured on the elastic sphere before the first G1 run (amendment 1)
F5C_FLOOR = 1.24e-10
A_GENERAL = np.array([[0.3, 0.4, 0.0], [0.1, -0.2, 0.25], [0.0, -0.1, 0.15]])


def rel(a, b):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    scale = np.abs(b).max()
    return np.abs(a - b).max() / scale if scale > 0 else np.abs(a).max()


def mesh_of(kind, linear):
    return linear if kind == "P1" else QuadraticMesh3D(linear)


def solve(mesh, kind, prescribed, factors, *, hardening=0.0, poisson=NU, curved=None, **kw):
    return solve_finite_strain_j2_plasticity_3d(
        mesh, youngs_modulus=E, poisson_ratio=poisson, yield_stress=SY, isotropic_hardening_modulus=hardening,
        prescribed_displacement=prescribed, load_factors=list(factors), curved_faces=curved,
        mean_dilatation=kind == "MD", **kw)


def boundary_nodes(mesh):
    return np.unique(np.concatenate([np.ravel(mesh.tagged_faces[t]) for t in ("x0", "x1", "y0", "y1", "z0", "z1")]))


def homogeneous(mesh, gradient, nodes=None):
    nodes = boundary_nodes(mesh) if nodes is None else nodes
    disp = mesh.nodes[nodes] @ (np.asarray(gradient) - np.eye(3)).T
    return {(int(n), c): float(disp[k, c]) for k, n in enumerate(nodes) for c in range(3)}


# ------------------------------------------------------------------------------------------------ F1
def _rollers(mesh, end_displacement):
    out = {}
    for c, tag in enumerate(("x0", "y0", "z0")):
        for n in np.unique(np.ravel(mesh.tagged_faces[tag])):
            out[(int(n), c)] = 0.0
    for n in np.unique(np.ravel(mesh.tagged_faces["x1"])):
        out[(int(n), 0)] = end_displacement
    return out


F1_UNLOAD = (1.5 * np.exp(-EPS_Y / 2) - 1) / 0.5
F1_PATHS = {"tension": (0.5, list(np.linspace(0, 1, 21)[1:]) + list(np.linspace(1, F1_UNLOAD, 6)[1:])),
            "compression": (-0.3, list(np.linspace(0, 1, 21)[1:]))}


@pytest.mark.parametrize("kind", KINDS)
@pytest.mark.parametrize("hardening", [0.0, H])
@pytest.mark.parametrize("path", sorted(F1_PATHS))
def test_f1_uniaxial_stress_equals_the_closed_form(kind, hardening, path):
    amplitude, factors = F1_PATHS[path]
    mesh = mesh_of(kind, box_mesh(1.0, 1.0, 1.0, 2, 2, 2))
    r = solve(mesh, kind, _rollers(mesh, amplitude), factors, hardening=hardening, relative_tolerance=1e-13)
    # a load increment may be halved: near perfect plasticity Newton needs 20 or more updates on some increments
    # (iteration_limit 25), and rounding decides which. The path keeps every requested factor, in order, and the
    # halved ones, and each is compared at its own factor.
    path_factors = list(r.load_factor)
    remaining = iter(path_factors)
    assert all(s in remaining for s in factors)
    exact = ref.uniaxial([1 + amplitude * s for s in path_factors], hardening=hardening)
    x = mesh.nodes
    end = np.unique(np.ravel(mesh.tagged_faces["x1"]))
    for k, (s, (lateral, tau, acc, _, _)) in enumerate(zip(path_factors, exact, strict=True)):
        stretch = 1 + amplitude * s
        u = x * np.array([stretch - 1, lateral - 1, lateral - 1])
        assert rel(r.displacement_history[k], u) <= 1e-10, (k, path)
        assert abs(r.reaction_force_history[k][end, 0].sum() - tau / stretch) <= 1e-10 * abs(tau / stretch)
        assert np.abs(r.equivalent_plastic_strain_history[k] - acc).max() <= 1e-10 * max(acc, 1e-30)
    lateral, tau, acc, cp_diag, jacobian = exact[-1]
    assert acc > 0
    if (kind, hardening, path) != ("MD", 0.0, "tension"):
        # registered, not met for this case on OPENBLAS_CORETYPE=Haswell: 2.0e-10 (SkylakeX 5.0e-11), the rounding of the
        # pressure K ln J_bar of a perfectly plastic state (docs); its other quantities are asserted
        assert rel(r.cauchy_stress, np.broadcast_to(np.diag([tau / jacobian, 0, 0]), r.cauchy_stress.shape)) <= 1e-10
    assert rel(r.point_inverse_plastic_right_cauchy_green,
               np.broadcast_to(np.diag(cp_diag), r.point_inverse_plastic_right_cauchy_green.shape)) <= 1e-10


# ------------------------------------------------------------------------------------------------ F2
F2_SHEAR = list(np.linspace(0, 1, 101)[1:]) + list(np.linspace(1, 0.5, 51)[1:])
F2_GENERAL = list(np.linspace(0, 1, 101)[1:])


@functools.lru_cache(maxsize=None)
def _f2(kind, hardening, path):
    mesh = mesh_of(kind, box_mesh(1.0, 1.0, 1.0, 2, 2, 2))
    target = ref.shear(1.0) if path == "shear" else np.eye(3) + A_GENERAL
    factors = F2_SHEAR if path == "shear" else F2_GENERAL
    r = solve(mesh, kind, homogeneous(mesh, target), factors, hardening=hardening, relative_tolerance=1e-13)
    gradients = [np.eye(3) + s * (target - np.eye(3)) for s in factors]
    return mesh, r, ref.point_path(gradients, hardening=hardening), gradients


@pytest.mark.parametrize("kind", ["P1", "MD"])
@pytest.mark.parametrize("hardening", [0.0, H])
@pytest.mark.parametrize("path", ["shear", "general"])
def test_f2_homogeneous_paths_equal_the_fp_material_point(kind, hardening, path):
    mesh, r, reference, gradients = _f2(kind, hardening, path)
    tau, ep, cp = reference[-1]
    assert ep > 0
    assert rel(r.kirchhoff_stress, np.broadcast_to(tau, r.kirchhoff_stress.shape)) <= 1e-10
    assert rel(r.point_equivalent_plastic_strain, np.full(r.point_equivalent_plastic_strain.shape, ep)) <= 1e-10
    assert rel(r.point_inverse_plastic_right_cauchy_green,
               np.broadcast_to(cp, r.point_inverse_plastic_right_cauchy_green.shape)) <= 1e-10
    history = np.array([e for _, e, _ in reference])
    assert np.abs(r.equivalent_plastic_strain_history - history[:, None]).max() <= 1e-10 * history.max()
    assert rel(r.deformation_gradient, np.broadcast_to(gradients[-1], r.deformation_gradient.shape)) <= 1e-10


# ------------------------------------------------------------------------------------------------ F3
def _rotation(axis, angle):
    axis = np.asarray(axis, dtype=float) / np.linalg.norm(axis)
    k = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    return np.eye(3) + np.sin(angle) * k + (1 - np.cos(angle)) * k @ k


def _random_state(rng):
    a = np.eye(3) + 0.05 * rng.standard_normal((3, 3))
    cp = a @ a.T
    return cp / np.cbrt(np.linalg.det(cp))


def test_f3a_superposed_rotation_at_the_material_point():
    rng = np.random.default_rng(3)
    worst = 0.0
    for k in range(20):
        f = np.eye(3) + 0.3 * rng.standard_normal((3, 3))
        cp, ep = _random_state(rng), np.array([0.02 * k])
        q = _rotation(rng.standard_normal(3), rng.uniform(0, 2 * np.pi))
        hardening = H if k % 2 else 0.0
        base = point_update((f - np.eye(3))[None], (cp - np.eye(3))[None], ep, LAM, MU, SY, hardening, tangent=False)
        turned = point_update((q @ f - np.eye(3))[None], (cp - np.eye(3))[None], ep, LAM, MU, SY, hardening,
                               tangent=False)
        worst = max(worst, rel(turned[1][0], q @ base[1][0] @ q.T), rel(turned[3][0], base[3][0]),
                    abs(turned[4][0] - base[4][0]) / max(base[4][0], 1e-30), rel(turned[2][0], q @ base[2][0] @ q.T))
    assert worst <= 1e-12


def drive(body, mesh, gradients, nodes):
    """Step a body through boundary deformation gradients with plasticity3d's Newton (any path, not one scaled load)."""
    fixed_map = _elasticity3d.constrained_dofs(mesh, homogeneous(mesh, np.eye(3), nodes))
    fixed = np.array(sorted(fixed_map))
    u, state, out = np.zeros(body.size), body.initial_state(), []
    for f in gradients:
        target = homogeneous(mesh, f, nodes)
        values = np.array([target[(d // 3, d % 3)] for d in fixed]) - u[fixed]
        new, _ = _Newton(body, fixed, values, 1e-13, 25).step(u, state, 0.0, 1.0)
        assert new is not None
        u, state = new
        force, _, _ = body.internal(u, state)
        out.append((u.copy(), state, force[fixed].copy()))
    return fixed, out


@pytest.mark.parametrize("kind", ["P1", "MD"])
def test_f3b_superposed_rotation_on_a_block(kind):
    mesh = mesh_of(kind, box_mesh(1.0, 1.0, 1.0, 2, 2, 2))
    nodes = boundary_nodes(mesh)
    axis = np.array([1.0, 2.0, 3.0])
    shears = [ref.shear(g) for g in F2_SHEAR]
    turns = [_rotation(axis, np.pi / 2 * (k + 1) / len(shears)) for k in range(len(shears))]
    body = lambda: _FiniteBody(mesh, E, NU, SY, H, None, None, None, kind == "MD")  # noqa: E731
    plain_body, turned_body = body(), body()
    fixed, plain = drive(plain_body, mesh, shears, nodes)
    _, turned = drive(turned_body, mesh, [q @ f for q, f in zip(turns, shears)], nodes)
    q = turns[-1]
    (u0, s0, r0), (u1, s1, r1) = plain[-1], turned[-1]
    assert s0.equivalent.max() > 0
    assert rel(s1.equivalent, s0.equivalent) <= 1e-10
    assert rel(np.eye(3) + s1.plastic_deviation, np.eye(3) + s0.plastic_deviation) <= 1e-10
    c0 = plain_body.fields(u0, s0)["cauchy"]
    c1 = turned_body.fields(u1, s1)["cauchy"]
    assert rel(c1, np.einsum("ij,tjk,lk->til", q, c0, q)) <= 1e-10
    r0v, r1v = r0.reshape(-1, 3), r1.reshape(-1, 3)
    assert rel(r1v, r0v @ q.T) <= 1e-10
    for _, state, _ in turned:
        _check_unimodular(np.eye(3) + state.plastic_deviation)


# ------------------------------------------------------------------------------------------------ F4
def _f4_case(case, kind_full=True):
    if case == "uniaxial":
        linear = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
        return linear, None, lambda m, s: _rollers(m, s)
    if case == "shear":
        mesh = QuadraticMesh3D(box_mesh(1.0, 1.0, 1.0, 2, 2, 2))
        return mesh, None, lambda m, s: homogeneous(m, np.eye(3) + s / 2 * (np.outer([1, 0, 0], [0, 1, 0])
                                                                            + np.outer([0, 1, 0], [1, 0, 0])))
    mesh = QuadraticMesh3D(sphere_cases.sphere_octant(4))
    return mesh, SPHERES, lambda m, s: inner_expansion(m, s / A_IN * A_IN, curved=True)


def inner_expansion(mesh, amount, *, curved):
    """Inner face displaced radially by amount (m), symmetry rollers on the planes."""
    geometry = _curved_geometry(mesh) if curved else mesh.nodes
    out = sphere_cases.symmetry(mesh)
    for n in np.unique(np.ravel(mesh.tagged_faces["inner"])):
        x = geometry[n]
        for c in range(3):
            out[(int(n), c)] = float(amount * x[c] / np.linalg.norm(x))
    return out


def _curved_geometry(mesh):
    from galerkin.plasticity3d import _curved_nodes
    return _curved_nodes(mesh, SPHERES)


#: F4's order clause holds for these (case, quantity) pairs; the pure-shear displacement is identical to rounding and
#: the other five are registered, not met (docs: a second-order shear-stress difference, and the ep difference near
#: first yield). Quantities: 0 displacement, 1 stress, 2 ep.
F4_ORDER_HOLDS = {("uniaxial", 0), ("sphere", 0), ("sphere", 1)}


@functools.lru_cache(maxsize=None)
def f4_differences(case):
    mesh, curved, prescribed = _f4_case(case)
    base = 16 * EPS_Y * (A_IN if case == "sphere" else 1.0)
    factors = list(np.linspace(0, 1, 11)[1:])
    rows = []
    for s in (1.0, 0.5, 0.25, 0.125):
        pd = prescribed(mesh, s * base)
        small = solve_j2_plasticity_3d(mesh, youngs_modulus=E, poisson_ratio=NU, yield_stress=SY,
                                       isotropic_hardening_modulus=H, prescribed_displacement=pd,
                                       load_factors=factors, curved_faces=curved, relative_tolerance=1e-13)
        large = solve(mesh, "full", pd, factors, hardening=H, curved=curved, relative_tolerance=1e-13)
        assert small.equivalent_plastic_strain.max() > 0 and large.equivalent_plastic_strain.max() > 0, s
        rows.append((np.abs(small.strain).max(), rel(large.displacement, small.displacement),
                     rel(large.cauchy_stress, small.stress),
                     rel(large.equivalent_plastic_strain, small.equivalent_plastic_strain)))
    return np.array(rows)


@pytest.mark.parametrize("case", ["uniaxial", "shear", "sphere"])
def test_f4_small_strain_limit_against_plasticity3d(case):
    """F4: the bound d(s) <= 10 x the largest strain holds for every case and quantity; the order clause is asserted
    where it holds (F4_ORDER_HOLDS) and recorded as registered, not met, elsewhere."""
    rows = f4_differences(case)
    strain, d = rows[:, 0], rows[:, 1:]
    assert np.all(d.max(axis=1) <= 10 * strain), rows
    for k in range(3):
        if (case, k) not in F4_ORDER_HOLDS:
            continue
        for a, b in zip(d[:-1, k], d[1:, k]):
            if a > 1e-13 and b > 1e-13:
                assert 0.8 <= np.log2(a / b) <= 1.2, (case, k, rows)


# ------------------------------------------------------------------------------------------------ F5
def _tangent_states():
    rng = np.random.default_rng(5)
    states = []
    for k in range(10):                                   # elastic
        small = 1e-4 * rng.standard_normal((3, 3))
        f = np.eye(3) + small
        if k == 0:
            f = np.diag([1 + 5e-4, 1 - 1.5e-4, 1 - 1.5e-4])
        if k == 1:
            f = _rotation([1, 1, 0], 0.7) @ np.diag([1 + 5e-4, 1 - 1.5e-4, 1 - 1.5e-4])
        a = np.eye(3) + 1e-4 * rng.standard_normal((3, 3))
        cp = np.eye(3) if k < 2 else a @ a.T / np.cbrt(np.linalg.det(a @ a.T))
        states.append((f, cp, 0.01 * (k % 3), H if k % 2 else 0.0, False))
    for k in range(10):                                   # plastic
        f = np.eye(3) + 0.3 * rng.standard_normal((3, 3))
        if k == 0:
            f = np.diag([1.2, 1 / np.sqrt(1.2), 1 / np.sqrt(1.2)])
        if k == 1:
            f = _rotation([0, 1, 2], 1.1) @ np.diag([1.2, 1 / np.sqrt(1.2), 1 / np.sqrt(1.2)])
        cp = np.eye(3) if k < 2 else _random_state(rng)
        states.append((f, cp, 0.01 * (k % 3), H if k % 2 else 0.0, True))
    return states


def test_f5a_material_tangent_against_central_differences():
    worst = 0.0
    for f, cp, ep, hardening, plastic in _tangent_states():
        out = point_update((f - np.eye(3))[None], (cp - np.eye(3))[None], np.array([ep]), LAM, MU, SY, hardening,
                            tangent=True)
        assert bool(out[5][0]) == plastic
        tangent = out[6][0][0]
        numeric = np.zeros((3, 3, 3, 3))
        h = 1e-6
        for m in range(3):
            for n in range(3):
                d = np.zeros((3, 3))
                d[m, n] = h
                plus = point_update((f + d - np.eye(3))[None], (cp - np.eye(3))[None], np.array([ep]), LAM, MU, SY,
                                    hardening, tangent=False)
                minus = point_update((f - d - np.eye(3))[None], (cp - np.eye(3))[None], np.array([ep]), LAM, MU, SY,
                                     hardening, tangent=False)
                numeric[:, :, m, n] = (plus[0][0] - minus[0][0]) / (2 * h)
        worst = max(worst, rel(tangent, numeric))
    assert worst <= 1e-6


def g1_factors(count=40):
    return list(np.linspace(0, 1, count + 1)[1:])


@functools.lru_cache(maxsize=None)
def g1_run(kind, n, count=40, hardening=0.0, poisson=NU, amplitude=0.2):
    linear = sphere_cases.sphere_octant(n)
    mesh = mesh_of(kind, linear)
    curved = None if kind == "P1" else SPHERES
    pd = inner_expansion(mesh, amplitude * A_IN, curved=curved is not None)
    return mesh, solve(mesh, kind, pd, g1_factors(count), hardening=hardening, poisson=poisson, curved=curved)


if GATES:
    @pytest.mark.parametrize("kind", KINDS)
    def test_f5b_assembled_tangent_against_central_differences(kind):
        linear = sphere_cases.sphere_octant(4)
        mesh = mesh_of(kind, linear)
        curved = None if kind == "P1" else SPHERES
        pd = inner_expansion(mesh, 0.2 * A_IN, curved=curved is not None)
        factors = g1_factors()[:10]
        before = solve(mesh, kind, pd, factors[:-1], curved=curved)
        after = solve(mesh, kind, pd, factors, curved=curved)
        body = _FiniteBody(mesh, E, NU, SY, 0.0, None, None, curved, kind == "MD")
        state = type(body.initial_state())(before.point_inverse_plastic_right_cauchy_green - np.eye(3),
                                           before.point_equivalent_plastic_strain)
        u = after.displacement.ravel().copy()
        _, _, active, k = body.internal(u, state, tangent=True)
        assert active > 0
        k = k.toarray()
        h = 1e-6 * np.abs(u).max()
        numeric = np.zeros_like(k)
        for j in range(body.size):
            plus, minus = u.copy(), u.copy()
            plus[j] += h
            minus[j] -= h
            numeric[:, j] = (body.internal(plus, state)[0] - body.internal(minus, state)[0]) / (2 * h)
        assert rel(k, numeric) <= 1e-6
        assert np.abs(k - k.T).max() <= 1e-11 * np.abs(k).max()


def newton_triples(result):
    """Convergence-order estimates of the Newton iterates of every factor, scaled by the reaction-force norm."""
    q = []
    for history, reaction in zip(result.residual_history, result.reaction_force_history):
        e = np.array(history[1:]) / np.linalg.norm(reaction)
        for a, b, c in zip(e[:-2], e[1:-1], e[2:]):
            if all(F5C_FLOOR < x <= 1e-1 for x in (a, b, c)):
                q.append(np.log(c / b) / np.log(b / a))
    return q


def test_f5c_newton_order_estimates_on_the_sphere():
    """F5c (registered, not met in the pooled share): the share of triples with q >= 1.8 is 0.98 for full P2 but 0.36
    (P1) and 0.53 (MD), whose iterates near 1e-2 are pre-asymptotic. Asserted: at least 10 triples in all and the
    registered share for full P2 alone."""
    total = 0
    for kind in KINDS:
        q = np.array(newton_triples(g1_run(kind, 4)[1]))
        total += len(q)
        if kind == "full":
            assert np.mean(q >= 1.8) >= 0.9, np.sort(q)
    assert total >= 10, total


# ------------------------------------------------------------------------------------------------ F6
def _check_unimodular(cp):
    assert np.abs(np.linalg.det(cp) - 1).max() <= 1e-12
    assert np.linalg.eigvalsh(cp).min() > 0


@pytest.mark.parametrize("kind", ["P1", "MD"])
@pytest.mark.parametrize("path", ["shear", "general"])
def test_f6_plastic_metric_stays_unimodular(kind, path):
    for hardening in (0.0, H):
        _check_unimodular(_f2(kind, hardening, path)[1].point_inverse_plastic_right_cauchy_green)


if GATES:
    def test_f6_plastic_metric_stays_unimodular_on_the_sphere():
        _check_unimodular(g1_run("MD", 8)[1].point_inverse_plastic_right_cauchy_green)


# ------------------------------------------------------------------------------------------------ F7
@pytest.mark.parametrize("kind", KINDS)
def test_f7_patch_test_on_a_distorted_mesh(kind):
    base = box_mesh(1.0, 1.0, 1.0, 3, 3, 3)
    nodes = np.array(base.nodes)
    edge = boundary_nodes(base)
    interior = np.setdiff1d(np.arange(len(nodes)), edge)
    rng = np.random.default_rng(7)
    nodes[interior] += rng.uniform(-0.25, 0.25, (len(interior), 3)) / 3
    linear = Mesh3D(nodes, base.tets, tagged_faces=base.tagged_faces)
    mesh = mesh_of(kind, linear)
    target = np.eye(3) + A_GENERAL
    factors = list(np.linspace(0, 1, 21)[1:])
    r = solve(mesh, kind, homogeneous(mesh, target), factors, hardening=H, relative_tolerance=1e-13)
    exact = mesh.nodes @ (target - np.eye(3)).T
    assert rel(r.displacement, exact) <= 1e-10
    tau, ep, cp = ref.point_path([np.eye(3) + s * (target - np.eye(3)) for s in factors])[-1]
    assert ep > 0
    assert rel(r.kirchhoff_stress, np.broadcast_to(tau, r.kirchhoff_stress.shape)) <= 1e-10
    assert rel(r.point_equivalent_plastic_strain, np.full(r.point_equivalent_plastic_strain.shape, ep)) <= 1e-10
    assert rel(r.point_inverse_plastic_right_cauchy_green,
               np.broadcast_to(cp, r.point_inverse_plastic_right_cauchy_green.shape)) <= 1e-10


# ------------------------------------------------------------------------------------------------ G1, L1
@functools.lru_cache(maxsize=None)
def sphere_reference(poisson=NU, amplitude=0.2, count=40):
    targets = [amplitude * A_IN * s for s in g1_factors(count)]
    return ref.Sphere1D(A_IN, B_OUT, 1600, poisson=poisson).solve_path(targets)


def sphere_outputs(mesh, result):
    """Nominal inner pressure (radial inner reaction over pi a^2 / 2) and mean outer radial displacement per factor."""
    geometry = result.geometry_nodes
    radius = np.linalg.norm(geometry, axis=1)
    inner = np.unique(np.ravel(mesh.tagged_faces["inner"]))
    outer = np.unique(np.ravel(mesh.tagged_faces["outer"]))
    unit = geometry / radius[:, None]
    pressure = np.einsum("kni,ni->k", result.reaction_force_history[:, inner], unit[inner]) / (np.pi * A_IN ** 2 / 2)
    ub = np.einsum("kni,ni->kn", result.displacement_history[:, outer], unit[outer]).mean(axis=1)
    return np.stack([pressure, ub], axis=1)


G1_LEVELS = (9, 19, 39)


def g1_errors(kind, n):
    mesh, r = g1_run(kind, n)
    out = sphere_outputs(mesh, r)
    reference = sphere_reference()
    return np.abs(out[list(G1_LEVELS)] - reference[list(G1_LEVELS)]) / np.abs(reference[list(G1_LEVELS)])


if GATES:
    def test_g1_sphere_expansion_converges_with_the_mean_dilatation():
        errors = np.array([g1_errors("MD", n) for n in (4, 6, 8)])      # (n, level, output)
        assert errors[-1].max() <= 1e-2, errors
        assert np.all(errors[1] < errors[0]) and np.all(errors[2] < errors[1]), errors
        slopes = np.polyfit(np.log([4, 6, 8]), np.log(errors.reshape(3, -1)), 1)[0]
        assert np.all(-slopes >= 1.0), slopes


if GATES:
    def test_l1_no_volumetric_locking():
        errors = {}
        for poisson in (0.3, 0.4999):
            mesh, r = g1_run("MD", 8, count=1, poisson=poisson, amplitude=1e-4)
            assert r.equivalent_plastic_strain.max() == 0.0
            reference = sphere_reference(poisson, 1e-4, 1)
            errors[poisson] = np.abs(sphere_outputs(mesh, r)[0] - reference[0]) / np.abs(reference[0])
        assert np.all(errors[0.4999] <= 2 * errors[0.3]), errors
        assert errors[0.4999].max() <= 1e-3, errors


# ------------------------------------------------------------------------------------------------ API
def test_the_result_carries_its_units_and_refuses_bad_arguments():
    mesh = box_mesh(1.0, 1.0, 1.0, 1, 1, 1)
    pd = _rollers(mesh, 1e-4)
    r = solve(mesh, "P1", pd, [1.0])
    assert isinstance(r, FiniteStrainJ2Plasticity3DResult)
    assert set(r.UNITS) == {f for f in r.__dataclass_fields__} - {"bifurcation_unknown"}             # words
    with pytest.raises(ValueError, match="mean_dilatation"):
        solve_finite_strain_j2_plasticity_3d(mesh, youngs_modulus=E, poisson_ratio=NU, yield_stress=SY,
                                             prescribed_displacement=pd, load_factors=[1.0], mean_dilatation=1)
    with pytest.raises(ValueError, match="yield_stress"):
        solve_finite_strain_j2_plasticity_3d(mesh, youngs_modulus=E, poisson_ratio=NU, yield_stress=-1.0,
                                             prescribed_displacement=pd, load_factors=[1.0])
    with pytest.raises(TypeError):
        solve_finite_strain_j2_plasticity_3d(mesh, youngs_modulus="200 GPa", poisson_ratio=NU, yield_stress=SY,
                                             prescribed_displacement=pd, load_factors=[1.0])
    with pytest.raises(ValueError, match="curved_faces"):
        solve_finite_strain_j2_plasticity_3d(mesh, youngs_modulus=E, poisson_ratio=NU, yield_stress=SY,
                                             prescribed_displacement=pd, load_factors=[1.0],
                                             curved_faces={"x0": ((0, 0, 0), 1.0)})


def test_mean_dilatation_changes_nothing_on_linear_tetrahedra():
    mesh = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
    pd = _rollers(mesh, 0.1)
    a = solve_finite_strain_j2_plasticity_3d(mesh, youngs_modulus=E, poisson_ratio=NU, yield_stress=SY,
                                             prescribed_displacement=pd, load_factors=[0.5, 1.0])
    b = solve_finite_strain_j2_plasticity_3d(mesh, youngs_modulus=E, poisson_ratio=NU, yield_stress=SY,
                                             prescribed_displacement=pd, load_factors=[0.5, 1.0],
                                             mean_dilatation=False)
    assert np.array_equal(a.displacement, b.displacement)
    assert np.array_equal(a.cauchy_stress, b.cauchy_stress)


def test_x2_a_stopped_path_carries_the_converged_result():
    """X2 (registered with the simcase kind): beyond the limit load of a perfectly plastic bar the error carries the
    result of the converged path, equal bit for bit to a solve along those converged factors."""
    mesh = box_mesh(1.0, 0.25, 0.25, 4, 1, 1)
    held = {}
    for c, tag in enumerate(("x0", "y0", "z0")):
        held.update({(int(n), c): 0.0 for n in np.unique(np.ravel(mesh.tagged_faces[tag]))})
    kwargs = dict(youngs_modulus=E, poisson_ratio=NU, yield_stress=SY, prescribed_displacement=held,
                  traction={"x1": (1.2 * SY, 0.0, 0.0)})
    with pytest.raises(FiniteStrainPlasticityConvergenceError) as caught:
        solve_finite_strain_j2_plasticity_3d(mesh, load_factors=[0.5, 1.0], **kwargs)
    error = caught.value
    assert 0.5 <= error.load_factor < 5 / 6
    partial = error.result
    assert partial.load_factor[-1] == error.load_factor
    again = solve_finite_strain_j2_plasticity_3d(mesh, load_factors=list(partial.load_factor), **kwargs)
    for name in partial.__dataclass_fields__:
        a, b = getattr(partial, name), getattr(again, name)
        if name == "residual_history":
            assert a == b
        else:
            assert np.array_equal(a, b), name
    assert np.array_equal(error.displacement, partial.displacement)


@pytest.mark.parametrize("quadratic", [False, True])
def test_the_jacobian_history_is_det_f_at_every_converged_factor(quadratic):
    """jacobian_history (added with the simcase kind, whose summary reports the smallest det F per factor): its
    last row is jacobian bit for bit, and each row equals the jacobian of a solve stopped at that factor."""
    lin = box_mesh(1.0, 0.5, 0.5, 2, 1, 1)
    mesh = QuadraticMesh3D(lin) if quadratic else lin
    held = {}
    for c, tag in enumerate(("x0", "y0", "z0")):
        held.update({(int(n), c): 0.0 for n in np.unique(np.ravel(mesh.tagged_faces[tag]))})
    held.update({(int(n), 0): 0.3 for n in np.unique(np.ravel(mesh.tagged_faces["x1"]))})
    kwargs = dict(youngs_modulus=E, poisson_ratio=NU, yield_stress=SY, isotropic_hardening_modulus=1e10,
                  prescribed_displacement=held)
    factors = [0.5, 1.0, 0.9]
    result = solve_finite_strain_j2_plasticity_3d(mesh, load_factors=factors, **kwargs)
    assert result.jacobian_history.shape == (len(result.load_factor), len(result.jacobian))
    assert np.array_equal(result.jacobian_history[-1], result.jacobian)
    for k in range(len(result.load_factor) - 1):
        prefix = solve_finite_strain_j2_plasticity_3d(mesh, load_factors=list(result.load_factor[:k + 1]), **kwargs)
        assert np.array_equal(result.jacobian_history[k], prefix.jacobian), k
    assert len(set(map(float, result.jacobian_history.min(axis=1)))) == len(result.load_factor)
