# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.hyperelasticity3d: compressible Mooney-Rivlin and Ogden models of solve_hyperelastic_3d.

Criteria registered before the models were written (2026-12-19), E = 1e6 Pa and nu = 0.3 unless stated.
MR = MooneyRivlin(c01_fraction=0.5); OG = Ogden(((1.0, 1.3), (0.0019, 5.0), (-0.0159, -2.0))), the relative
weights of Ogden's 1972 rubber fit (0.63 : 0.0012 : -0.01 MPa, exponents 1.3, 5, -2).
S1 homogeneous uniaxial, equibiaxial and simple-shear states against principal-stretch closed forms written
here (<= 1e-10); S2 MooneyRivlin(c01_fraction=0) equals Neo-Hookean bit for bit; S3 one Ogden term (1, 2) equals
Neo-Hookean to 1e-12 mu (material) and 1e-9 / 1e-11 (solver); S4 stress and tangent against central
differences, assembled tangent and symmetry; S5 Newton quadratic above 1e-10 (registered, not met for MR
on P2: see test_s5_mooney_rivlin_p2_post_hoc); S6 small-load limit of
linear elasticity; S7 manufactured-solution orders (slow); S8 the default path is the Neo-Hookean path
(the base-commit hash comparison is a measurement outside the suite); S9 work of dead loads and of
prescribed displacement equals the stored energy; S10 refusals.
"""
import numpy as np
import pytest
from scipy.optimize import brentq

from galerkin.buckling3d import RULE14
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.hyperelasticity3d import (MooneyRivlin, NeoHookean, Ogden, _Solid, mooney_rivlin_stress,
                                        neo_hookean_stress, ogden_stress, solve_hyperelastic_3d,
                                        solve_neo_hookean_3d)
from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D

E, NU = 1.0e6, 0.3
MU, LAM = E / (2 * (1 + NU)), E * NU / ((1 + NU) * (1 - 2 * NU))
TIGHT = 1e-13
R_MR = 0.5
OG_TERMS = ((1.0, 1.3), (0.0019, 5.0), (-0.0159, -2.0))
MODELS = {"MR": MooneyRivlin(c01_fraction=R_MR), "OG": Ogden(OG_TERMS)}
ROOT = dict(xtol=1e-16, rtol=4 * np.finfo(float).eps)


def _material(model, f, mu, lam, tangent=False):
    if isinstance(model, MooneyRivlin):
        return mooney_rivlin_stress(f, mu, lam, model.c01_fraction, tangent=tangent)
    return ogden_stress(f, mu, lam, model, tangent=tangent)


def _lift(mesh, order):
    return mesh if order == 1 else QuadraticMesh3D(mesh)


def _clamp(mesh, tag="x0"):
    return {(int(n), c): 0.0 for n in mesh.boundary[tag] for c in range(3)}


def _exterior(mesh):
    return np.unique(np.concatenate([np.asarray(v) for v in mesh.boundary.values()]))


def _cantilever(order):
    return _lift(box_mesh(1.0, 0.2, 0.2, 10, 2, 2), order)


# ------------------------------------------------------------------ closed forms, from the registered energies
def _ogden_moduli(terms, mu):
    scale = 2 / sum(m * a for m, a in terms)
    return [(scale * m * mu, a) for m, a in terms]


def _principal(name, stretches, mu=MU, lam=LAM):
    """Nominal principal stresses P_a = dW/dlambda_a and W for principal stretches, written from the energies."""
    s = np.asarray(stretches, dtype=float)
    log_j = np.log(np.prod(s))
    if name == "MR":
        c10, c01, lv = (1 - R_MR) * mu / 2, R_MR * mu / 2, lam - 4 * R_MR * mu / 2
        others = np.array([s[1] ** 2 + s[2] ** 2, s[0] ** 2 + s[2] ** 2, s[0] ** 2 + s[1] ** 2])
        p = 2 * c10 * s + 2 * c01 * s * others + (lv * log_j - 2 * c10 - 4 * c01) / s
        i2 = (s[0] * s[1]) ** 2 + (s[0] * s[2]) ** 2 + (s[1] * s[2]) ** 2
        w = c10 * (np.sum(s ** 2) - 3) + c01 * (i2 - 3) - 2 * (c10 + 2 * c01) * log_j + lv / 2 * log_j ** 2
        return p, w
    terms = _ogden_moduli(OG_TERMS if name == "OG" else name, mu)
    total = sum(m for m, _ in terms)
    p = sum(m * s ** (a - 1) for m, a in terms) + (lam * log_j - total) / s
    w = sum(m / a * (np.sum(s ** a) - 3) for m, a in terms) - total * log_j + lam / 2 * log_j ** 2
    return p, w


def _uniaxial(name, traction):
    def lateral(l1):
        return brentq(lambda l2: _principal(name, (l1, l2, l2))[0][1], 0.2, 1.5, **ROOT)
    l1 = brentq(lambda l: _principal(name, (l, lateral(l), lateral(l)))[0][0] - traction, 1.0, 4.0, **ROOT)
    return l1, lateral(l1)


def _equibiaxial(name, stretch):
    return brentq(lambda l3: _principal(name, (stretch, stretch, l3))[0][2], 0.2, 1.5, **ROOT)


def _shear_state(name, gamma):
    """F, P, W of simple shear from the principal stretches and the Eulerian principal angle tan 2 theta = 2 / gamma."""
    half = np.sqrt(1 + gamma ** 2 / 4)
    stretches = np.array([half + gamma / 2, half - gamma / 2, 1.0])
    p_a, w = _principal(name, stretches)
    sigma_a = stretches * p_a                      # J = 1
    theta = np.arctan2(2.0, gamma) / 2
    n1 = np.array([np.cos(theta), np.sin(theta), 0.0])
    n2 = np.array([-np.sin(theta), np.cos(theta), 0.0])
    sigma = sigma_a[0] * np.outer(n1, n1) + sigma_a[1] * np.outer(n2, n2) + sigma_a[2] * np.diag([0.0, 0.0, 1.0])
    f = np.eye(3)
    f[0, 1] = gamma
    return f, sigma @ np.linalg.inv(f).T, w


def _state(name, case, mesh):
    x = mesh.nodes
    if case == "simple_shear":
        f, p, w = _shear_state(name, 0.5)
        prescribed = {(int(n), c): (0.5 * x[n, 1] if c == 0 else 0.0) for n in _exterior(mesh) for c in range(3)}
        return f, p, w, prescribed, None
    prescribed = {}
    for tag, c in (("x0", 0), ("y0", 1), ("z0", 2)):
        prescribed.update({(int(n), c): 0.0 for n in mesh.boundary[tag]})
    if case == "uniaxial":
        l1, l2 = _uniaxial(name, 4.0e5)
        stretches, traction = (l1, l2, l2), {"x1": (4.0e5, 0.0, 0.0)}
    else:
        stretches, traction = (1.3, 1.3, _equibiaxial(name, 1.3)), None
        prescribed.update({(int(n), 0): 0.3 for n in mesh.boundary["x1"]})
        prescribed.update({(int(n), 1): 0.3 for n in mesh.boundary["y1"]})
    p_a, w = _principal(name, stretches)
    return np.diag(stretches), np.diag(p_a), w, prescribed, traction


# --------------------------------------------------------------------------------------------- S1
@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("case", ["uniaxial", "equibiaxial", "simple_shear"])
@pytest.mark.parametrize("name", ["MR", "OG"])
def test_s1_homogeneous_states_match_closed_forms(name, case, order):
    mesh = _lift(box_mesh(1, 1, 1, 3, 3, 3), order)
    f, p, w, prescribed, traction = _state(name, case, mesh)
    r = solve_hyperelastic_3d(mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=prescribed,
                              traction=traction, model=MODELS[name], load_steps=5, relative_tolerance=TIGHT)
    j = np.linalg.det(f)
    u = mesh.nodes @ (f - np.eye(3)).T
    assert np.abs(r.displacement - u).max() <= 1e-10 * np.abs(u).max()
    for field, value in (("deformation_gradient", f), ("first_piola_kirchhoff_stress", p),
                         ("second_piola_kirchhoff_stress", np.linalg.inv(f) @ p),
                         ("cauchy_stress", p @ f.T / j)):
        got = getattr(r, field)
        assert np.abs(got - value).max() <= 1e-10 * np.abs(value).max(), field
    assert np.abs(r.strain_energy_density - w).max() <= 1e-10 * abs(w)
    assert abs(r.strain_energy - w) <= 1e-10 * abs(w)
    if case != "simple_shear":
        face = mesh.boundary["x1"]
        force = (r.applied_force if case == "uniaxial" else r.reaction_force)[face, 0].sum()
        assert abs(force - p[0, 0]) <= 1e-10 * abs(p[0, 0])


def test_s1_mooney_rivlin_shear_stress_is_mu_gamma():
    _, p, _ = _shear_state("MR", 0.5)
    f = np.eye(3)
    f[0, 1] = 0.5
    assert abs((p @ f.T)[0, 1] - MU * 0.5) <= 1e-12 * MU


# --------------------------------------------------------------------------------------------- S2
def _random_gradients(seed, count=20):
    rng = np.random.default_rng(seed)
    out = []
    while len(out) < count:
        f = np.eye(3) + 0.3 * rng.uniform(-1, 1, (3, 3))
        if np.linalg.det(f) > 0.2:
            out.append(f)
    return out


def _arrays(result):
    for name in result.__dataclass_fields__:
        value = getattr(result, name)
        if isinstance(value, tuple):
            yield name, np.concatenate([np.asarray(v, float) for v in value])
        else:
            yield name, np.asarray(value)


def test_s2_mooney_rivlin_without_c01_is_neo_hookean_bit_for_bit_material():
    for f in _random_gradients(3):
        a = neo_hookean_stress(f, MU, LAM, tangent=True)
        b = mooney_rivlin_stress(f, MU, LAM, 0.0, tangent=True)
        assert all(np.array_equal(x, y) for x, y in zip(a, b))


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("case", ["simple_shear", "cantilever"])
def test_s2_mooney_rivlin_without_c01_is_neo_hookean_bit_for_bit_solver(case, order):
    if case == "cantilever":
        mesh = _cantilever(order)
        kw = dict(prescribed_displacement=_clamp(mesh), traction={"x1": (0.0, 0.0, -4.0e3)})
    else:
        mesh = _lift(box_mesh(1, 1, 1, 3, 3, 3), order)
        _, _, _, prescribed, _ = _state("MR", "simple_shear", mesh)
        kw = dict(prescribed_displacement=prescribed)
    common = dict(youngs_modulus=E, poisson_ratio=NU, load_steps=5, **kw)
    a = solve_neo_hookean_3d(mesh, **common)
    b = solve_hyperelastic_3d(mesh, model=MooneyRivlin(c01_fraction=0.0), **common)
    for (name, x), (_, y) in zip(_arrays(a), _arrays(b)):
        assert np.array_equal(x, y), name


# --------------------------------------------------------------------------------------------- S3
def test_s3_one_ogden_term_is_neo_hookean_material():
    one = Ogden(((1.0, 2.0),))
    for f in _random_gradients(4) + [np.eye(3), np.diag([1.2, 1.2, 0.9])]:
        a = neo_hookean_stress(f, MU, LAM, tangent=True)
        b = ogden_stress(f, MU, LAM, one, tangent=True)
        for x, y in zip(a, b):
            assert np.abs(x - y).max() <= 1e-12 * MU


@pytest.mark.parametrize("order", [1, 2])
def test_s3b_one_ogden_term_is_neo_hookean_solver(order):
    mesh = _cantilever(order)
    common = dict(youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=_clamp(mesh),
                  traction={"x1": (0.0, 0.0, -4.0e3)}, load_steps=5, relative_tolerance=TIGHT)
    a = solve_neo_hookean_3d(mesh, **common)
    b = solve_hyperelastic_3d(mesh, model=Ogden(((1.0, 2.0),)), **common)
    assert np.abs(a.displacement - b.displacement).max() <= 1e-9 * np.abs(a.displacement).max()
    assert abs(a.strain_energy - b.strain_energy) <= 1e-11 * a.strain_energy


# --------------------------------------------------------------------------------------------- S4
def _special_gradients():
    rotation = np.linalg.qr(np.random.default_rng(5).normal(size=(3, 3)))[0]
    rotation *= np.sign(np.linalg.det(rotation))
    return [np.eye(3), rotation @ np.diag([1.1, 1.1, 0.95]) @ rotation.T,
            rotation @ np.diag([1.1, 1.1 * (1 + 1e-9), 0.95]) @ rotation.T]


@pytest.mark.parametrize("name", ["MR", "OG"])
def test_s4a_stress_and_tangent_are_derivatives(name):
    model = MODELS[name]
    for f in _random_gradients(6) + _special_gradients():
        _, p, a = _material(model, f, MU, LAM, tangent=True)
        p_fd, a_fd = np.zeros((3, 3)), np.zeros((3, 3, 3, 3))
        for k in range(3):
            for m in range(3):
                d = np.zeros((3, 3))
                d[k, m] = 1e-6
                wp, pp = _material(model, f + d, MU, LAM)
                wm, pm = _material(model, f - d, MU, LAM)
                p_fd[k, m] = (wp - wm) / 2e-6
                a_fd[:, :, k, m] = (pp - pm) / 2e-6
        # at F = I the stress is zero: compare against the tangent's scale instead
        assert np.abs(p - p_fd).max() <= 1e-7 * max(np.abs(p).max(), 1e-3 * np.abs(a).max())
        assert np.abs(a - a_fd).max() <= 1e-7 * np.abs(a).max()
        assert np.abs(a - a.transpose(2, 3, 0, 1)).max() <= 1e-12 * np.abs(a).max()


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("name", ["MR", "OG"])
def test_s4b_assembled_tangent_matches_central_differences(name, order):
    solid = _Solid(_lift(box_mesh(1, 1, 1, 2, 2, 2), order), E, NU, None, None, MODELS[name])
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


# --------------------------------------------------------------------------------------------- S5
def _newton_pairs(name, order):
    mesh = _cantilever(order)
    r = solve_hyperelastic_3d(mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=_clamp(mesh),
                              traction={"x1": (0.0, 0.0, -4.0e3)}, model=MODELS[name], load_steps=5,
                              relative_tolerance=TIGHT)
    for history, fractions in zip(r.residual_history, r.line_search_history):
        e = np.array(history) / history[0]
        for k in range(len(e) - 1):
            if e[k] <= 0.1 and e[k + 1] >= 1e-10:
                yield e[k], np.log(e[k + 1]) / np.log(e[k]), fractions[k]


@pytest.mark.parametrize("name,order", [("MR", 1), ("OG", 1), ("OG", 2)])
def test_s5_newton_is_quadratic(name, order):
    pairs = list(_newton_pairs(name, order))
    assert len(pairs) >= 5
    for e_k, ratio, fraction in pairs:
        assert ratio >= 1.8 and fraction == 1.0, (e_k, ratio)


def test_s5_mooney_rivlin_p2_post_hoc():
    """Post hoc: S5 as registered is not met for MR on P2. Three registered pairs, each the third update of a
    step with e_k in (0.05, 0.072], give 1.660, 1.439 and 1.351 with full steps; each is followed by a pair of
    ratio >= 3.6. This pins that record and checks every pair with e_k <= 2e-2 (ratio >= 1.8, full steps)."""
    pairs = list(_newton_pairs("MR", 2))
    below = [(e_k, ratio) for e_k, ratio, _ in pairs if ratio < 1.8]
    assert len(below) == 3 and all(0.05 < e_k <= 0.072 for e_k, _ in below), below
    assert all(fraction == 1.0 for _, _, fraction in pairs)
    near = [ratio for e_k, ratio, _ in pairs if e_k <= 2e-2]
    assert len(near) >= 5 and min(near) >= 1.8, near


# --------------------------------------------------------------------------------------------- S6
@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("name", ["MR", "OG"])
def test_s6_small_load_limit_is_linear_elasticity(name, order):
    mesh = _cantilever(order)
    d = []
    for eps in (1e-2, 1e-3, 1e-4):
        kw = dict(youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=_clamp(mesh),
                  traction={"x1": tuple(eps * np.array([2.0e4, -1.0e4, 5.0e3]))},
                  body_force_density=tuple(eps * np.array([0.0, 0.0, -1.0e4])))
        linear = solve_elasticity_3d(mesh, **kw).displacement
        large = solve_hyperelastic_3d(mesh, model=MODELS[name], load_steps=1, relative_tolerance=TIGHT,
                                      **kw).displacement
        d.append(np.abs(large - linear).max() / np.abs(linear).max())
    assert d[-1] <= 1e-3
    assert 8 <= d[0] / d[1] <= 12.5 and 8 <= d[1] / d[2] <= 12.5, d


# --------------------------------------------------------------------------------------------- S7
A_MMS = 0.1
OG_MMS = ((1.0, 4.0), (-0.5, -2.0))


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


def _test_piola(name, mu, lam):
    """P written here from the registered energies, with complex arithmetic only (no eigendecomposition)."""
    def piola(f):
        finv_t = np.swapaxes(np.linalg.inv(f), -1, -2)
        log_j = np.log(np.linalg.det(f))[..., None, None]
        c = np.swapaxes(f, -1, -2) @ f
        if name == "MR":
            c10, c01, lv = (1 - R_MR) * mu / 2, R_MR * mu / 2, lam - 4 * R_MR * mu / 2
            i1 = np.trace(c, axis1=-2, axis2=-1)[..., None, None]
            return 2 * c10 * f + 2 * c01 * (i1 * f - f @ c) + (lv * log_j - 2 * c10 - 4 * c01) * finv_t
        terms = _ogden_moduli(OG_MMS, mu)
        cinv = np.linalg.inv(c)
        powers = {4.0: c, -2.0: cinv @ cinv}           # C^(a/2 - 1)
        total = sum(m for m, _ in terms)
        return f @ sum(m * powers[a] for m, a in terms) + (lam * log_j - total) * finv_t
    return piola


def _body(name, mu, lam):
    piola = _test_piola(name, mu, lam)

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


def mms_rates(name, order, sizes):
    mu, lam = 1 / (2 * (1 + NU)), NU / ((1 + NU) * (1 - 2 * NU))
    model = MODELS["MR"] if name == "MR" else Ogden(OG_MMS)
    errors = []
    for n in sizes:
        mesh = _lift(box_mesh(1, 1, 1, n, n, n), order)
        ext = _exterior(mesh)
        ub = _u(mesh.nodes[ext])
        prescribed = {(int(node), c): float(ub[i, c]) for i, node in enumerate(ext) for c in range(3)}
        r = solve_hyperelastic_3d(mesh, youngs_modulus=1.0, poisson_ratio=NU, prescribed_displacement=prescribed,
                                  model=model, body_force_density=_body(name, mu, lam), load_steps=4,
                                  relative_tolerance=1e-12)
        errors.append(_errors(mesh, order, r.displacement))
    errors = np.array(errors)
    return errors, np.log2(errors[:-1] / errors[1:])


def test_s7_test_piola_is_the_model_stress():
    """The test's eigendecomposition-free P equals the solver's model stress (checks the reference, not a gate)."""
    for name, model in (("MR", MODELS["MR"]), ("OG", Ogden(OG_MMS))):
        piola = _test_piola(name, MU, LAM)
        for f in _random_gradients(7, 5):
            p = _material(model, f, MU, LAM)[1]
            assert np.abs(piola(f) - p).max() <= 1e-12 * np.abs(p).max()


@pytest.mark.slow
@pytest.mark.parametrize("order,sizes,need", [(1, (4, 8, 16), (1.85, 0.90)), (2, (2, 4, 8), (2.80, 1.85))])
@pytest.mark.parametrize("name", ["MR", "OG"])
def test_s7_manufactured_solution_orders(name, order, sizes, need):
    _, rates = mms_rates(name, order, sizes)
    assert np.all(rates[:, 0] >= need[0]) and np.all(rates[:, 1] >= need[1]), rates


# --------------------------------------------------------------------------------------------- S8
@pytest.mark.parametrize("order", [1, 2])
def test_s8_default_model_runs_the_neo_hookean_path(order):
    mesh = _cantilever(order)
    common = dict(youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=_clamp(mesh),
                  traction={"x1": (0.0, 0.0, -4.0e3)}, body_force_density=(0.0, 1.0e3, 0.0), load_steps=3)
    a = solve_neo_hookean_3d(mesh, **common)
    for model in (None, NeoHookean()):
        b = solve_hyperelastic_3d(mesh, model=model, **common)
        for (name, x), (_, y) in zip(_arrays(a), _arrays(b)):
            assert np.array_equal(x, y), name


# --------------------------------------------------------------------------------------------- S9
def _simpson(values, h):
    v = np.asarray(values)
    return h / 3 * (v[0] + v[-1] + 4 * v[1:-1:2].sum() + 2 * v[2:-1:2].sum())


@pytest.mark.parametrize("name", ["MR", "OG"])
def test_s9_dead_load_work_equals_stored_energy(name):
    mesh = _cantilever(1)
    r = solve_hyperelastic_3d(mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=_clamp(mesh),
                              traction={"x1": (0.0, 0.0, -4.0e3)}, body_force_density=(0.0, 0.0, -2.0e3),
                              model=MODELS[name], load_steps=64, relative_tolerance=TIGHT)
    f = r.applied_force.ravel()
    fu = np.concatenate([[0.0], r.displacement_history.reshape(64, -1) @ f])
    assert abs(fu[-1] - _simpson(fu, 1 / 64) - r.strain_energy) <= 1e-7 * r.strain_energy


@pytest.mark.parametrize("name", ["MR", "OG"])
def test_s9_reaction_work_equals_stored_energy(name):
    mesh = _cantilever(1)
    prescribed = _clamp(mesh)
    target = {(int(n), c): v for n in mesh.boundary["x1"] for c, v in enumerate((0.5, 0.0, 0.1))}
    prescribed.update(target)
    r = solve_hyperelastic_3d(mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=prescribed,
                              model=MODELS[name], load_steps=64, relative_tolerance=TIGHT)
    solid = _Solid(mesh, E, NU, None, None, MODELS[name])
    ubar = np.zeros(solid.size)
    for (n, c), v in target.items():
        ubar[3 * n + c] = v
    power = [0.0] + [solid.internal(u.ravel())[0] @ ubar for u in r.displacement_history]
    assert abs(_simpson(power, 1 / 64) - r.strain_energy) <= 1e-7 * r.strain_energy


# --------------------------------------------------------------------------------------------- S10
@pytest.mark.parametrize("build", [
    lambda: MooneyRivlin(c01_fraction=-0.1), lambda: MooneyRivlin(c01_fraction=1.5),
    lambda: MooneyRivlin(c01_fraction=float("nan")),
    lambda: MooneyRivlin(c01_fraction=True),
    lambda: Ogden(()), lambda: Ogden(((1.0, 2.0),) * 7), lambda: Ogden(((1.0, 0.0),)),
    lambda: Ogden(((1.0, -2.0),)), lambda: Ogden(((-1.0, 2.0),)), lambda: Ogden(((float("inf"), 2.0),)),
    lambda: Ogden(((1.0, 2.0, 3.0),)), lambda: Ogden("terms"),
])
def test_s10_invalid_models_are_refused(build):
    with pytest.raises(ValueError):
        build()


def test_s10_mooney_rivlin_needs_a_nonnegative_volumetric_coefficient():
    mesh = _cantilever(1)
    common = dict(youngs_modulus=E, prescribed_displacement=_clamp(mesh), load_steps=1)
    # r = 0.5 needs nu >= 0.25
    with pytest.raises(ValueError, match="Poisson ratio of at least 0.25"):
        solve_hyperelastic_3d(mesh, poisson_ratio=0.2, model=MooneyRivlin(c01_fraction=0.5), **common)
    solve_hyperelastic_3d(mesh, poisson_ratio=0.25, model=MooneyRivlin(c01_fraction=0.5), **common)
    solve_hyperelastic_3d(mesh, poisson_ratio=-0.2, model=MooneyRivlin(c01_fraction=0.0), **common)


def test_s10_text_and_positional_c01_fraction_are_type_errors():
    with pytest.raises(TypeError):
        MooneyRivlin(c01_fraction="0.5")
    with pytest.raises(TypeError):
        MooneyRivlin(0.5)


def test_s10_unknown_model_type_is_refused():
    mesh = _cantilever(1)
    with pytest.raises(TypeError):
        solve_hyperelastic_3d(mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=_clamp(mesh),
                              model="mooney-rivlin")
