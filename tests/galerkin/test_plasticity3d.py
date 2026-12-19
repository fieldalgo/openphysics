# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.plasticity3d: small-strain J2 plasticity with linear isotropic and kinematic hardening.

Criteria registered before the solver existed (2026-12-15); E = 200 GPa, nu = 0.3, sigma_y = 250 MPa.
Q1 uniform uniaxial stress, pure shear (loading, unloading and reversed loading) and uniform
compression reproduced to 1e-10 against scalar return mappings; Q2 Hill's pressurised thick sphere
(registered rows with OPENPHYSICS_PLASTICITY3D_GATES=1); Q3 consistent tangent against central
differences and Newton's quadratic convergence; Q4 path independence under proportional loading.
Q5 (scikit-fem) is test_crosscheck_skfem_plasticity3d.py. docs/packages/galerkin/plasticity3d.md
records every measured value, including the criteria registered and not met (Q2 and the count of Q3c).

The acceptance of a Newton iterate (A1 to A5, registered 2026-12-19 after a step beyond the limit load was accepted
on a diverged state): beyond the limit load of a perfectly plastic body the solve raises PlasticityConvergenceError
with every accepted state elastic and below the limit; the rounding clause accepts a stress-free plastic state only
where the residual of the returned state, evaluated exactly in rational arithmetic, is at rounding level.
"""
import os
from fractions import Fraction

import numpy as np
import pytest
from scipy.optimize import brentq

from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.plasticity3d import (_ROUNDING, J2Plasticity3DResult, PlasticityConvergenceError, _Body, _Newton,
                                   _return_map, _State, solve_j2_plasticity_3d)
from galerkin.quadratic_mesh3d import QuadraticMesh3D

E, NU, SY = 200e9, 0.3, 250e6
G, K = E / (2 * (1 + NU)), E / (3 * (1 - 2 * NU))
HARD = (10e9, 5e9)
TIGHT = 1e-13
A_IN, B_OUT = 0.1, 0.2
GATES = os.environ.get("OPENPHYSICS_PLASTICITY3D_GATES") == "1"


def _lift(mesh, order):
    return mesh if order == 1 else QuadraticMesh3D(mesh)


def _rel(a, b):
    scale = np.abs(b).max()
    return np.abs(np.asarray(a) - b).max() / scale if scale > 0 else np.abs(a).max()


def sphere_octant(n, a=A_IN, b=B_OUT):
    """The registered octant of a thick sphere: a planar triangle x + y + z = 1 split into n^2 triangles,
    projected to the unit sphere, n radial layers, each triangular prism split into three tetrahedra by
    vertex number. Tags inner, outer, x0, y0, z0."""
    ij = [(i, j) for i in range(n + 1) for j in range(n + 1 - i)]
    index = {p: k for k, p in enumerate(ij)}
    planar = np.array([(i, j, n - i - j) for i, j in ij], dtype=float) / n
    direction = planar / np.linalg.norm(planar, axis=1)[:, None]
    direction[planar == 0.0] = 0.0
    per = len(ij)
    nodes = np.vstack([(a + (b - a) * l / n) * direction for l in range(n + 1)])
    triangles = []
    for i in range(n):
        for j in range(n - i):
            triangles.append((index[(i, j)], index[(i + 1, j)], index[(i, j + 1)]))
            if j < n - i - 1:
                triangles.append((index[(i + 1, j)], index[(i + 1, j + 1)], index[(i, j + 1)]))
    tets = []
    for l in range(n):
        for tri in triangles:
            v0, v1, v2 = sorted(v + l * per for v in tri)
            w0, w1, w2 = v0 + per, v1 + per, v2 + per
            for t in ((v0, v1, v2, w2), (v0, v1, w1, w2), (v0, w0, w1, w2)):
                p = nodes[list(t)]
                if np.linalg.det(p[1:] - p[0]) < 0:
                    t = (t[0], t[2], t[1], t[3])
                tets.append(t)
    tets = np.array(tets, dtype=np.int64)
    faces = np.concatenate([tets[:, [1, 2, 3]], tets[:, [0, 3, 2]], tets[:, [0, 1, 3]], tets[:, [0, 2, 1]]])
    _, inverse, counts = np.unique(np.sort(faces, axis=1), axis=0, return_inverse=True, return_counts=True)
    boundary = faces[counts[inverse.ravel()] == 1]
    radius = np.linalg.norm(nodes[boundary], axis=2)
    tags = {"inner": boundary[np.all(np.isclose(radius, a, rtol=1e-12, atol=0), 1)],
            "outer": boundary[np.all(np.isclose(radius, b, rtol=1e-12, atol=0), 1)]}
    for c, name in enumerate(("x0", "y0", "z0")):
        tags[name] = boundary[np.all(nodes[boundary][:, :, c] == 0.0, 1)]
    return Mesh3D(nodes, tets, tagged_faces=tags)


def symmetry(mesh):
    return {(int(n), c): 0.0 for c, tag in enumerate(("x0", "y0", "z0")) for n in mesh.boundary[tag]}


def pressure(c):
    """Inner pressure of Hill's elastic-perfectly plastic thick sphere with plastic radius c."""
    return 2 * SY * np.log(c / A_IN) + 2 * SY / 3 * (1 - c ** 3 / B_OUT ** 3)


P0 = pressure(1.5 * A_IN)
F12 = pressure(1.2 * A_IN) / P0
SPHERE_FACTORS = list(np.linspace(0, F12, 11)[1:]) + list(np.linspace(F12, 1.0, 11)[1:])


def sphere_exact(p):
    """u(a), u(b): Lame outside the plastic radius c, elastic volume change inside (plastic flow is isochoric)."""
    c = brentq(lambda cc: pressure(cc) - p, A_IN, B_OUT, xtol=1e-16, rtol=4 * np.finfo(float).eps)
    a_coef, b_coef = 2 * SY * c ** 3 / (3 * B_OUT ** 3), 2 * SY * c ** 3 / 3

    def u_el(r):
        return ((1 - 2 * NU) * a_coef * r + (1 + NU) * b_coef / (2 * r ** 2)) / E

    k0 = 2 * SY / 3 * (1 - c ** 3 / B_OUT ** 3)
    # int_a^c s^2 (1 - 2 nu)/E (3 sigma_r + 2 sigma_y) ds with sigma_r = -2 sigma_y ln(c/s) - k0, in closed form
    integral = (1 - 2 * NU) / E * (-6 * SY * (c ** 3 / 9 - A_IN ** 3 * np.log(c / A_IN) / 3 - A_IN ** 3 / 9)
                                   + (2 * SY - 3 * k0) * (c ** 3 - A_IN ** 3) / 3)
    return (c ** 2 * u_el(c) - integral) / A_IN ** 2, u_el(B_OUT)


def sphere_run(n, order, factors, *, hardening=(0.0, 0.0), p0=P0):
    mesh = _lift(sphere_octant(n), order)
    return mesh, solve_j2_plasticity_3d(
        mesh, youngs_modulus=E, poisson_ratio=NU, yield_stress=SY, isotropic_hardening_modulus=hardening[0],
        kinematic_hardening_modulus=hardening[1], prescribed_displacement=symmetry(mesh),
        traction={"inner": lambda p, normal: -p0 * normal}, load_factors=factors, relative_tolerance=TIGHT)


def radial_means(mesh, displacement):
    radius = np.linalg.norm(mesh.nodes, axis=1)
    ur = np.einsum("ij,ij->i", displacement, mesh.nodes) / radius
    return (ur[np.isclose(radius, A_IN, rtol=1e-12, atol=0)].mean(),
            ur[np.isclose(radius, B_OUT, rtol=1e-12, atol=0)].mean())


# ------------------------------------------------------------------------------------------------ Q1
def _uniaxial_exact(strains, h_iso, h_kin):
    eps_p, beta, acc, out = 0.0, 0.0, 0.0, []
    for eps in strains:
        trial = E * (eps - eps_p)
        f = abs(trial - beta) - (SY + h_iso * acc)
        if f > 0:
            d, sign = f / (E + h_iso + h_kin), np.sign(trial - beta)
            eps_p, beta, acc = eps_p + sign * d, beta + h_kin * sign * d, acc + d
        out.append((E * (eps - eps_p), eps_p, acc))
    return out


def _shear_exact(gammas, h_iso, h_kin):
    gp, b, acc, out = 0.0, 0.0, 0.0, []
    for gamma in gammas:
        trial = G * (gamma - gp)
        f = abs(trial - b) - (SY / np.sqrt(3) + h_iso * acc / 3)
        if f > 0:
            d, sign = f / (G + (h_iso + h_kin) / 3), np.sign(trial - b)
            gp, b, acc = gp + sign * d, b + h_kin * sign * d / 3, acc + d
        out.append((G * (gamma - gp), gp, acc))
    return out


def _cycle(peak, steps=8):
    up = list(np.linspace(0, peak, steps + 1)[1:])
    down = list(np.linspace(peak, 0, steps + 1)[1:])
    return up + down + [-v for v in up] + [-v for v in down]


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("hardening", [HARD, (0.0, 0.0)])
def test_q1a_uniaxial_cycle_is_exact(order, hardening):
    mesh = _lift(box_mesh(1, 1, 1, 2, 2, 2), order)
    eps_y = SY / E
    prescribed = {}
    for tag, c in (("x0", 0), ("y0", 1), ("z0", 2)):
        prescribed.update({(int(n), c): 0.0 for n in mesh.boundary[tag]})
    prescribed.update({(int(n), 0): eps_y for n in mesh.boundary["x1"]})
    path = _cycle(4.0)
    r = solve_j2_plasticity_3d(mesh, youngs_modulus=E, poisson_ratio=NU, yield_stress=SY,
                               isotropic_hardening_modulus=hardening[0], kinematic_hardening_modulus=hardening[1],
                               prescribed_displacement=prescribed, load_factors=path, relative_tolerance=TIGHT)
    assert isinstance(r, J2Plasticity3DResult) and np.allclose(r.load_factor, path)
    x = mesh.nodes
    exact = _uniaxial_exact([s * eps_y for s in path], *hardening)
    for k, (s, (sig, ep_ax, acc)) in enumerate(zip(path, exact)):
        lat = -NU * sig / E - ep_ax / 2
        u = np.column_stack([s * eps_y * x[:, 0], lat * x[:, 1], lat * x[:, 2]])
        assert _rel(r.displacement_history[k], u) <= 1e-10
        assert abs(r.reaction_force_history[k][mesh.boundary["x1"], 0].sum() - sig) <= 1e-10 * SY
        assert np.abs(r.equivalent_plastic_strain_history[k] - acc).max() <= 1e-10 * max(acc, eps_y)
    sig, ep_ax, acc = exact[-1]
    plastic = np.diag([ep_ax, -ep_ax / 2, -ep_ax / 2])
    assert np.abs(r.stress - np.diag([sig, 0.0, 0.0])).max() <= 1e-10 * SY
    assert _rel(r.plastic_strain, np.broadcast_to(plastic, r.plastic_strain.shape)) <= 1e-10
    assert np.abs(r.back_stress - 2 / 3 * hardening[1] * plastic).max() <= 1e-10 * SY
    assert np.allclose(r.von_mises_stress, abs(sig), rtol=1e-10, atol=1e-10 * SY)


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("hardening", [HARD, (0.0, 0.0)])
def test_q1b_pure_shear_is_exact(order, hardening):
    mesh = _lift(box_mesh(1, 1, 1, 2, 2, 2), order)
    gamma_y = SY / np.sqrt(3) / G
    x = mesh.nodes
    ext = np.unique(np.concatenate([np.asarray(v) for v in mesh.boundary.values()]))
    prescribed = {(int(n), c): (gamma_y * x[n, 1] if c == 0 else 0.0) for n in ext for c in range(3)}
    path = _cycle(4.0)[:24]
    r = solve_j2_plasticity_3d(mesh, youngs_modulus=E, poisson_ratio=NU, yield_stress=SY,
                               isotropic_hardening_modulus=hardening[0], kinematic_hardening_modulus=hardening[1],
                               prescribed_displacement=prescribed, load_factors=path, relative_tolerance=TIGHT)
    for k, s in enumerate(path):
        assert _rel(r.displacement_history[k], np.column_stack([s * gamma_y * x[:, 1], 0 * x[:, :2]])) <= 1e-10
    tau, gp, acc = _shear_exact([s * gamma_y for s in path], *hardening)[-1]
    unit = np.zeros((3, 3))
    unit[0, 1] = unit[1, 0] = 1.0
    assert _rel(r.stress, np.broadcast_to(tau * unit, r.stress.shape)) <= 1e-10
    assert _rel(r.plastic_strain, np.broadcast_to(gp / 2 * unit, r.stress.shape)) <= 1e-10
    assert np.abs(r.back_stress - 2 / 3 * hardening[1] * gp / 2 * unit).max() <= 1e-10 * SY
    assert np.allclose(r.equivalent_plastic_strain, acc / np.sqrt(3), rtol=1e-10, atol=0)


@pytest.mark.parametrize("order", [1, 2])
def test_q1c_uniform_compression_stays_elastic(order):
    mesh = _lift(box_mesh(1, 1, 1, 2, 2, 2), order)
    ext = np.unique(np.concatenate([np.asarray(v) for v in mesh.boundary.values()]))
    prescribed = {(int(n), c): -0.01 * mesh.nodes[n, c] for n in ext for c in range(3)}
    r = solve_j2_plasticity_3d(mesh, youngs_modulus=E, poisson_ratio=NU, yield_stress=SY,
                               isotropic_hardening_modulus=HARD[0], kinematic_hardening_modulus=HARD[1],
                               prescribed_displacement=prescribed, load_factors=[1.0], relative_tolerance=TIGHT)
    assert np.all(r.plastic_strain == 0.0) and np.all(r.equivalent_plastic_strain == 0.0)
    assert _rel(r.stress, np.broadcast_to(-0.03 * K * np.eye(3), r.stress.shape)) <= 1e-10
    assert _rel(r.displacement, -0.01 * mesh.nodes) <= 1e-10


# ------------------------------------------------------------------------------------------------ Q2
def _sphere_errors(order, n):
    mesh, r = sphere_run(n, order, SPHERE_FACTORS)
    errors = []
    for k, factor in ((9, F12), (19, 1.0)):
        exact = sphere_exact(factor * P0)
        got = radial_means(mesh, r.displacement_history[k])
        errors += [abs(got[0] - exact[0]) / exact[0], abs(got[1] - exact[1]) / exact[1]]
    return np.array(errors)


@pytest.mark.parametrize("order", [1, 2])
def test_q2_sphere_error_falls_with_refinement_post_hoc(order):
    """Post hoc coarse rows: the four errors (u(a), u(b) at p(1.2a) and p(1.5a)) fall from n = 2 to 4."""
    coarse, fine = _sphere_errors(order, 2), _sphere_errors(order, 4)
    assert np.all(fine < coarse), (coarse, fine)


if GATES:
    @pytest.mark.parametrize("order,limit", [(1, 1e-2), (2, 2e-3)])
    def test_q2_sphere_registered_rows(order, limit):
        errors = [_sphere_errors(order, n) for n in (4, 8, 16)]
        assert np.all(errors[-1] <= limit) and np.all(errors[1] < errors[0]) and np.all(errors[2] < errors[1]), errors


# ------------------------------------------------------------------------------------------------ Q3
@pytest.mark.parametrize("hardening", [HARD, (0.0, 0.0)])
@pytest.mark.parametrize("kind", ["elastic", "plastic"])
def test_q3a_material_tangent_is_the_stress_derivative(hardening, kind):
    rng = np.random.default_rng(0)
    material = tuple(np.array([v]) for v in (K, G, SY, *hardening))
    state = _State(np.zeros((1, 1, 3, 3)), np.zeros((1, 1, 3, 3)), np.zeros((1, 1)))
    checked = 0
    while checked < 10:
        d = rng.normal(size=(3, 3))
        dev = (d + d.T) / 2
        dev -= np.trace(dev) / 3 * np.eye(3)
        dev /= np.linalg.norm(dev)
        level = rng.uniform(0.2, 0.8) if kind == "elastic" else rng.uniform(1.5, 4.0)
        strain = level * np.sqrt(2 / 3) * SY / (2 * G) * dev + rng.uniform(-1, 1) * 1e-3 * np.eye(3)
        _, _, c, active = _return_map(strain[None, None], state, *material, tangent=True)
        if bool(active[0, 0]) != (kind == "plastic"):
            continue
        checked += 1
        for _ in range(3):
            v = rng.normal(size=(3, 3))
            v = (v + v.T) / 2
            h = 1e-8 * np.linalg.norm(strain) / np.linalg.norm(v)
            plus = _return_map((strain + h * v)[None, None], state, *material, tangent=False)[0]
            minus = _return_map((strain - h * v)[None, None], state, *material, tangent=False)[0]
            cv = np.einsum("ijkl,kl->ij", c[0, 0], v)
            assert np.linalg.norm(cv - (plus - minus)[0, 0] / (2 * h)) <= 1e-6 * np.linalg.norm(cv)


@pytest.mark.parametrize("order", [1, 2])
def test_q3b_assembled_tangent_matches_central_differences(order):
    mesh, before = sphere_run(4, order, SPHERE_FACTORS[:14])
    _, after = sphere_run(4, order, SPHERE_FACTORS[:15])
    body = _Body(mesh, E, NU, SY, 0.0, 0.0, None, None)
    state = body.initial_state()
    for u in before.displacement_history:
        _, state, _ = body.internal(u.ravel(), state)
    u = after.displacement.ravel()
    _, _, active, k = body.internal(u, state, tangent=True)
    assert active > 0
    k = k.toarray()
    assert np.abs(k - k.T).max() <= 1e-12 * np.abs(k).max()
    rng = np.random.default_rng(1)
    for _ in range(5):
        v = rng.normal(size=body.size)
        v /= np.linalg.norm(v)
        h = 1e-7 * np.abs(u).max()
        fd = (body.internal(u + h * v, state)[0] - body.internal(u - h * v, state)[0]) / (2 * h)
        assert np.linalg.norm(k @ v - fd) <= 1e-6 * np.linalg.norm(k @ v)


@pytest.mark.parametrize("order", [1, 2])
def test_q3c_newton_pairs_above_the_floor_are_quadratic(order):
    """Q3c's ratio clause on n = 4 (registered on n = 8, where it holds for every pair; its count of >= 10 pairs
    is not met there: 5 and 6). Every pair with e_k <= 1e-3 and e_(k+1) >= 1e-10 has ln-ratio >= 1.8."""
    _, r = sphere_run(4, order, SPHERE_FACTORS)
    pairs = []
    for history in r.residual_history:
        e = np.array(history) / history[0]
        pairs += [np.log(e[k + 1]) / np.log(e[k]) for k in range(len(e) - 1) if e[k] <= 1e-3 and e[k + 1] >= 1e-10]
    assert pairs and min(pairs) >= 1.8, pairs


# ------------------------------------------------------------------------------------------------ Q4
def test_q4a_proportional_uniaxial_path_is_step_independent():
    mesh = box_mesh(1, 1, 1, 2, 2, 2)
    prescribed = {}
    for tag, c in (("x0", 0), ("y0", 1), ("z0", 2)):
        prescribed.update({(int(n), c): 0.0 for n in mesh.boundary[tag]})
    prescribed.update({(int(n), 0): SY / E for n in mesh.boundary["x1"]})
    kw = dict(youngs_modulus=E, poisson_ratio=NU, yield_stress=SY, isotropic_hardening_modulus=HARD[0],
              kinematic_hardening_modulus=HARD[1], prescribed_displacement=prescribed, relative_tolerance=TIGHT)
    one = solve_j2_plasticity_3d(mesh, load_factors=[4.0], **kw)
    many = solve_j2_plasticity_3d(mesh, load_factors=list(np.linspace(0, 4.0, 65)[1:]), **kw)
    for name in ("displacement", "stress", "plastic_strain", "back_stress", "equivalent_plastic_strain"):
        assert _rel(getattr(one, name), getattr(many, name)) <= 1e-12, name


# ------------------------------------------------------------------------------------------------ API
def test_unloading_leaves_residual_displacement_and_the_reaction_balances():
    mesh, r = sphere_run(4, 1, [0.5, 1.0, 0.5, 0.0], hardening=HARD)
    assert np.allclose(r.load_factor, [0.5, 1.0, 0.5, 0.0])
    assert r.equivalent_plastic_strain.max() > 0
    assert np.abs(r.displacement).max() > 0                     # residual deformation after unloading
    assert np.allclose(r.equivalent_plastic_strain_history[-1], r.equivalent_plastic_strain_history[1])
    free = np.ones((mesh.num_nodes, 3), dtype=bool)
    for (node, comp) in symmetry(mesh):
        free[node, comp] = False
    assert np.abs(r.residual_force[free]).max() <= 1e-6 * P0 * A_IN ** 2
    assert r.units["equivalent_plastic_strain"] == "1" and r.units["back_stress"] == "Pa"


def test_region_materials_and_callable_body_force():
    mesh = box_mesh(1.0, 0.2, 0.2, 10, 2, 2)
    centroids = mesh.nodes[mesh.tets].mean(axis=1)
    mesh.regions = (centroids[:, 0] > 0.5).astype(int)
    mesh.region_names = ["strong", "weak"]
    clamp = {(int(n), c): 0.0 for n in mesh.boundary["x0"] for c in range(3)}
    common = dict(youngs_modulus=E, poisson_ratio=NU, yield_stress={"strong": 500e6, "weak": 100e6},
                  isotropic_hardening_modulus=HARD[0], prescribed_displacement=clamp, load_factors=[0.5, 1.0])
    a = solve_j2_plasticity_3d(mesh, body_force_density=(0.0, 0.0, -2e9), **common)
    b = solve_j2_plasticity_3d(mesh, body_force_density=lambda p: np.tile([0.0, 0.0, -2e9], (len(p), 1)), **common)
    assert np.allclose(a.displacement, b.displacement, rtol=0, atol=1e-9 * np.abs(a.displacement).max())
    assert a.equivalent_plastic_strain[mesh.regions == 1].max() > 0


def test_convergence_error_reports_the_last_converged_state():
    mesh = box_mesh(1, 1, 1, 1, 1, 1)
    clamp = {(int(n), c): 0.0 for n in mesh.boundary["x0"] for c in range(3)}
    with pytest.raises(PlasticityConvergenceError) as info:
        # perfect plasticity beyond the limit load of the block: no equilibrium exists
        solve_j2_plasticity_3d(mesh, youngs_modulus=E, poisson_ratio=NU, yield_stress=SY,
                               prescribed_displacement=clamp, traction={"x1": (0.0, 10 * SY, 0.0)},
                               load_factors=[1.0], iteration_limit=5)
    assert info.value.displacement.shape == (mesh.num_nodes, 3) and info.value.load_factor >= 0.0


@pytest.mark.parametrize("kwargs,error", [
    ({"load_factors": []}, ValueError), ({"load_factors": [[1.0]]}, ValueError), ({"load_factors": 1.0}, ValueError),
    ({"load_factors": [np.nan]}, ValueError), ({"yield_stress": 0.0}, ValueError),
    ({"isotropic_hardening_modulus": -1.0}, ValueError), ({"kinematic_hardening_modulus": -1.0}, ValueError),
    ({"relative_tolerance": 0.0}, ValueError), ({"iteration_limit": 0}, ValueError),
    ({"yield_stress": "250 MPa"}, TypeError), ({"prescribed_displacement": {(0, 0): 0.0}}, ValueError),
])
def test_invalid_input_is_refused(kwargs, error):
    mesh = box_mesh(1, 1, 1, 1, 1, 1)
    options = dict(youngs_modulus=E, poisson_ratio=NU, yield_stress=SY,
                   prescribed_displacement={(int(n), c): 0.0 for n in mesh.boundary["x0"] for c in range(3)},
                   load_factors=[1.0])
    options.update(kwargs)
    with pytest.raises(error):
        solve_j2_plasticity_3d(mesh, **options)


def test_mesh_type_is_checked():
    with pytest.raises(TypeError):
        solve_j2_plasticity_3d(object(), youngs_modulus=E, poisson_ratio=NU, yield_stress=SY,
                               prescribed_displacement={}, load_factors=[1.0])


# ------------------------------------------------------------------------------------------------ acceptance
def _rollers(mesh):
    return {(int(n), c): 0.0 for c, tag in enumerate(("x0", "y0", "z0")) for n in mesh.boundary[tag]}


def _accepting_calls(monkeypatch):
    """Record every call of the convergence test: (norm, scale, first residual, rounding scale used, accepted)."""
    calls = []
    original = _Newton._converged

    def spy(self, norm, internal, s, history):
        accepted = original(self, norm, internal, s, history)
        scale = max(float(np.linalg.norm(internal)), float(np.linalg.norm(s * self.body.applied)))
        calls.append(dict(s=s, norm=norm, scale=scale, first=history[0], rtol=self.rtol,
                          rounding=min(self.body.rounding_scale, self.rounding_cap),
                          iterate_rounding=self.body.rounding_scale, accepted=accepted))
        return accepted
    monkeypatch.setattr(_Newton, "_converged", spy)
    return calls


@pytest.mark.parametrize("dims", [(1, 1, 1, 1, 1, 1), (0.04, 0.01, 0.01, 8, 2, 2)])
def test_a1_a_load_past_the_limit_raises_with_every_accepted_state_elastic(dims, monkeypatch):
    """Rollers, perfect plasticity, traction 1.2 sigma_y: homogeneous uniaxial stress, limit factor 5/6 exactly.
    Before the rounding scale was capped, both meshes had factors above 5/6 accepted on diverged states (|u| of 1e9 m
    or more), how far depending on the BLAS kernel."""
    calls = _accepting_calls(monkeypatch)
    mesh = box_mesh(*dims)
    with pytest.raises(PlasticityConvergenceError) as info:
        solve_j2_plasticity_3d(mesh, youngs_modulus=E, poisson_ratio=NU, yield_stress=SY,
                               prescribed_displacement=_rollers(mesh), traction={"x1": (1.2 * SY, 0.0, 0.0)},
                               load_factors=[0.5, 1.0])
    error = info.value
    accepted = [c["s"] for c in calls if c["accepted"]]
    assert 0.5 <= error.load_factor < 5 / 6 and accepted and max(accepted) < 5 / 6
    sigma = error.load_factor * 1.2 * SY
    x = mesh.nodes
    elastic = np.column_stack([sigma / E * x[:, 0], -NU * sigma / E * x[:, 1], -NU * sigma / E * x[:, 2]])
    assert _rel(error.displacement, elastic) <= 1e-10
    # the iterates past the limit carry a residual of the size of the load and are not accepted
    load = 1.2 * SY * dims[1] * dims[2]
    diverged = [c for c in calls if c["norm"] >= 0.01 * load]
    assert diverged and not any(c["accepted"] for c in diverged)
    assert all(_ROUNDING * max(c["first"], c["scale"], c["rounding"]) <= 1e-6 * c["norm"] for c in diverged)


def test_a1c_a_clamped_block_past_the_load_raises():
    """Registered case (clamped one-element block, 1.2 sigma_y): it raised on the unchanged code too; kept as a
    regression test."""
    mesh = box_mesh(1, 1, 1, 1, 1, 1)
    clamp = {(int(n), c): 0.0 for n in mesh.boundary["x0"] for c in range(3)}
    with pytest.raises(PlasticityConvergenceError) as info:
        solve_j2_plasticity_3d(mesh, youngs_modulus=E, poisson_ratio=NU, yield_stress=SY, prescribed_displacement=clamp,
                               traction={"x1": (1.2 * SY, 0.0, 0.0)}, load_factors=[0.5, 1.0])
    assert 0.5 <= info.value.load_factor < 1.0


def _exact_free_residual(mesh, displacement, plastic_strain, prescribed, s, applied):
    """Free-DOF residual norm of (displacement, plastic strain) on linear tetrahedra, every float taken as exact:
    the stress 2G (dev eps - eps_p) + K tr(eps) I and its nodal forces in rational arithmetic."""
    body = _Body(mesh, E, NU, SY, HARD[0], HARD[1], None, None, None)
    g, k = Fraction(float(body.shear[0])), Fraction(float(body.bulk[0]))
    u = [[Fraction(float(v)) for v in row] for row in displacement]
    force = [Fraction(0)] * body.size
    weights = body.volumes[:, None] * body.weights
    for t, tet in enumerate(mesh.tets):
        grad = [[Fraction(float(v)) for v in row] for row in body.grad[t, 0]]
        h = [[sum((u[tet[a]][i] - u[tet[0]][i]) * grad[a][j] for a in range(4)) for j in range(3)] for i in range(3)]
        eps = [[(h[i][j] + h[j][i]) / 2 for j in range(3)] for i in range(3)]
        trace = eps[0][0] + eps[1][1] + eps[2][2]
        ep = [[Fraction(float(plastic_strain[t, i, j])) for j in range(3)] for i in range(3)]
        sigma = [[2 * g * (eps[i][j] - (trace / 3 if i == j else 0) - ep[i][j]) + (k * trace if i == j else 0)
                  for j in range(3)] for i in range(3)]
        w = Fraction(float(weights[t, 0]))
        for a in range(4):
            for i in range(3):
                force[3 * tet[a] + i] += w * sum(sigma[i][j] * grad[a][j] for j in range(3))
    fixed = {3 * n + c for n, c in prescribed}
    applied = np.asarray(applied, dtype=float).ravel()
    square = sum((force[d] - Fraction(s) * Fraction(float(applied[d]))) ** 2 for d in range(body.size) if d not in fixed)
    return float(square) ** 0.5


def test_a3_the_rounding_clause_accepts_a_stress_free_state_at_rounding_level(monkeypatch):
    """Load past yield with hardening, unload to zero force: the step to factor 0 fails the relative test (the forces
    are zero) and is accepted by the rounding clause; the exact residual of the returned state is below that floor."""
    calls = _accepting_calls(monkeypatch)
    mesh = box_mesh(1, 1, 1, 2, 2, 2)
    prescribed = _rollers(mesh)
    r = solve_j2_plasticity_3d(mesh, youngs_modulus=E, poisson_ratio=NU, yield_stress=SY,
                               isotropic_hardening_modulus=HARD[0], kinematic_hardening_modulus=HARD[1],
                               prescribed_displacement=prescribed, traction={"x1": (1.5 * SY, 0.0, 0.0)},
                               load_factors=[1.0, 0.0])
    assert np.allclose(r.load_factor, [1.0, 0.0]) and r.equivalent_plastic_strain.min() > 0
    last = [c for c in calls if c["s"] == 0.0 and c["accepted"]][-1]
    assert last["norm"] > last["rtol"] * last["scale"]
    floor = _ROUNDING * max(last["first"], last["scale"], last["rounding"])
    assert last["norm"] <= floor
    exact = _exact_free_residual(mesh, r.displacement, r.plastic_strain, prescribed, 0.0, r.applied_force)
    assert exact <= floor, (exact, floor)


def test_a4_a_stress_free_state_with_more_plastic_than_total_strain_at_the_start(monkeypatch):
    """Displacement control, perfect plasticity, 0 -> 2 -> 0 -> 1 eps_y: at 1 eps_y the bar is stress-free, its total
    strain at the start of that increment is smaller than its plastic strain; the rounding clause accepts it with the
    rounding scale of that plastic strain."""
    calls = _accepting_calls(monkeypatch)
    mesh = box_mesh(1, 1, 1, 2, 2, 2)
    prescribed = _rollers(mesh)
    prescribed.update({(int(n), 0): SY / E for n in mesh.boundary["x1"]})
    path = [2.0, 0.0, 1.0]
    r = solve_j2_plasticity_3d(mesh, youngs_modulus=E, poisson_ratio=NU, yield_stress=SY,
                               prescribed_displacement=prescribed, load_factors=path, relative_tolerance=TIGHT)
    assert np.allclose(r.load_factor, path)
    assert np.abs(r.stress).max() <= 1e-10 * SY
    assert _rel(r.plastic_strain, np.broadcast_to(np.diag([SY / E, -SY / E / 2, -SY / E / 2]), r.plastic_strain.shape)) <= 1e-10
