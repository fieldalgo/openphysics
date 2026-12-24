# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.contact2d finite strain: the plane-strain Neo-Hookean bulk, the current-configuration segment-pair
geometry and the finite-strain contact solvers, against the pre-registered criteria (registration and amendment 1
of the finite-strain 2D contact piece).

- Bulk: B1 (uniform stretch and simple shear, P exact to 1e-10; alone and through the solver), Q0 for P and dP/dF
  (central differences at 50 seeded F with J in [0.3, 3]). B2 as registered (one-cell-thick Kuhn extrusion against
  hyperelasticity3d, 1e-9) is not met by design: a Kuhn split is not mirror symmetric through the thickness, so
  the 3D discrete solution of a non-uniform state differs between the two layers (1.7e-2 relative for a clamped
  block sheared by its top). The post hoc checks here are the exact identities that do hold: the 3D internal force
  and tangent of the lifted 2D field, summed through the thickness, are the depth times the 2D ones; and a uniform
  state agrees to 1e-9.
- Q0 for the segment-pair gap, D, M, weights and slip (200 seeded pairs, half within 1e-6 of an end crossing).
- P_f and P_s as amended (exact homogeneous states to 1e-9; the references by bisection), P_s also in the full-slip
  branch at every step after pressing; R1 (elastic pair rotated to 30, 60, 90 degrees), R2 (a common translation
  of 100 block widths); Q1 (the assembled Newton matrix against central differences of the frozen-set residual);
  L1 (the small-strain limit, CM and Hertz); C at every step of these runs; the refusals and the step halving.
"""
import warnings
from functools import partial

import numpy as np
import pytest
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from galerkin import _neo_hookean2d as nh
from galerkin.core.triangles import triangle_geometry
from galerkin.mesh import rectangle_mesh

EPSILONS = (1e-3, 1e-4, 1e-5, 1e-6, 1e-7)


def _slope(errors, eps=EPSILONS):
    """Least-squares slope of log error against log eps where the error is above 1e3 x its floor (inf if fewer than
    two such points)."""
    eps, errors = np.asarray(eps), np.asarray(errors)
    use = errors > 1e3 * errors.min()
    if use.sum() < 2:
        return np.inf
    return np.polyfit(np.log(eps[use]), np.log(errors[use]), 1)[0]


def _bulk(mesh, e=1e6, nu=0.3):
    p, t, area, *_ = triangle_geometry(mesh, counterclockwise=False)
    return nh.Bulk2D(p, t, area, e, nu)


# ----------------------------------------------------------------------------- B1, Q0 (bulk)

def _newton_bulk(bulk, fixed_dofs, values, u=None, steps=1):
    """The bulk alone: Newton on the free DOFs with the prescribed values (a test helper, exact tangent)."""
    free = np.setdiff1d(np.arange(bulk.size), fixed_dofs)
    u = np.zeros(bulk.size) if u is None else u.copy()
    start = u[fixed_dofs].copy()
    for s in np.linspace(0, 1, steps + 1)[1:]:
        u[fixed_dofs] = start + s * (values - start)
        for _ in range(40):
            f, _, k, _ = bulk.internal(u, tangent=True)
            if np.abs(f[free]).max(initial=0) <= 1e-14 * np.abs(f).max():
                break
            u[free] -= spla.spsolve(k[free][:, free].tocsc(), f[free])
    return u


@pytest.mark.parametrize("case", ["stretch", "shear"])
def test_b1_uniform_finite_deformation_is_exact(case):
    """B1: every boundary node prescribed to a uniform F (stretch 1.5 x 0.8, simple shear gamma = 1), the interior
    solved: P exact to 1e-10 relative to the closed form, and the displacement exact."""
    e, nu = 2e6, 0.35
    lam, mu = e * nu / ((1 + nu) * (1 - 2 * nu)), e / (2 * (1 + nu))
    if case == "stretch":
        F = np.diag([1.5, 0.8])
        exact_p = np.diag([mu * 1.5 + (lam * np.log(1.2) - mu) / 1.5, mu * 0.8 + (lam * np.log(1.2) - mu) / 0.8])
    else:
        F = np.array([[1.0, 1.0], [0.0, 1.0]])
        exact_p = mu * np.array([[0.0, 1.0], [1.0, 0.0]])           # J = 1: P = mu (F - F^-T)
    mesh = rectangle_mesh(1.0, 0.6, 5, 4)
    bulk = _bulk(mesh, e, nu)
    exact_u = bulk.p @ (F - np.eye(2)).T
    edge = np.unique(np.concatenate([mesh.boundary[k] for k in ("left", "right", "bottom", "top")]))
    fixed = (2 * edge[:, None] + np.arange(2)).ravel()
    u = _newton_bulk(bulk, fixed, exact_u.ravel()[fixed], steps=4)
    fields = bulk.fields(u)
    assert np.abs(fields["p"] - exact_p).max() <= 1e-10 * np.abs(exact_p).max()
    assert np.abs(u - exact_u.ravel()).max() <= 1e-10 * np.abs(exact_u).max()
    assert np.allclose(fields["j"], np.linalg.det(F), rtol=1e-12)


def _random_f(rng):
    """A random 2 x 2 F with J uniform in [0.3, 3]."""
    while True:
        f = np.eye(2) + 0.6 * rng.standard_normal((2, 2))
        j = np.linalg.det(f)
        if j > 0.05:
            return f * np.sqrt(rng.uniform(0.3, 3.0) / j)


def test_q0_bulk_stress_and_tangent_match_finite_differences():
    """Q0 (bulk): P against central differences of W and dP/dF against central differences of P at 50 seeded F with
    J in [0.3, 3]: smallest relative error <= 1e-8 (gradient) and <= 1e-6 (Hessian), slope >= 1.8 where the error is
    above 1e3 x its floor."""
    rng = np.random.default_rng(31)
    mu, lam = 0.7, 2.3
    for _ in range(50):
        f = _random_f(rng)
        assert 0.3 - 1e-12 <= np.linalg.det(f) <= 3 + 1e-12
        _, p, a = nh.neo_hookean_plane_strain(f, mu, lam, tangent=True)
        eg, eh = [], []
        for eps in EPSILONS:
            gp, ga = np.zeros((2, 2)), np.zeros((2, 2, 2, 2))
            for k in range(2):
                for L in range(2):
                    d = np.zeros((2, 2))
                    d[k, L] = eps
                    wp, pp = nh.neo_hookean_plane_strain(f + d, mu, lam)
                    wm, pm = nh.neo_hookean_plane_strain(f - d, mu, lam)
                    gp[k, L] = (wp - wm) / (2 * eps)
                    ga[:, :, k, L] = (pp - pm) / (2 * eps)
            eg.append(np.abs(gp - p).max() / np.abs(p).max())
            eh.append(np.abs(ga - a).max() / np.abs(a).max())
        assert min(eg) <= 1e-8, eg
        assert min(eh) <= 1e-6, eh
        assert _slope(eg) >= 1.8 and _slope(eh) >= 1.8, (eg, eh)
    # major symmetry of the exact tangent (a hyperelastic law)
    assert np.allclose(a, np.einsum("iJkL->kLiJ", a), rtol=0, atol=1e-13 * np.abs(a).max())


def test_q0_assembled_bulk_tangent_matches_finite_differences():
    """Q0 (bulk, assembled; post hoc): the sparse tangent against central differences of the internal force at a
    non-uniform field, 5 seeded directions; smallest error <= 1e-8, slope >= 1.8."""
    rng = np.random.default_rng(5)
    bulk = _bulk(rectangle_mesh(1.0, 0.5, 4, 3))
    u = 0.03 * rng.standard_normal(bulk.size)
    assert np.all(bulk.jacobian(u) > 0)
    _, _, k, _ = bulk.internal(u, tangent=True)
    for _ in range(5):
        v = rng.standard_normal(bulk.size)
        kv = k @ v
        errors = [np.linalg.norm((bulk.internal(u + e * v)[0] - bulk.internal(u - e * v)[0]) / (2 * e) - kv)
                  / np.linalg.norm(kv) for e in EPSILONS]
        assert min(errors) <= 1e-8 and _slope(errors) >= 1.8, errors


# ----------------------------------------------------------------------------- B2 (post hoc identities)

def _extruded(mesh, depth):
    """A one-cell-thick extrusion (bottom nodes 0..N-1, top N..2N-1), each prism split into the three Kuhn
    tetrahedra of its sorted node indices (a conforming split)."""
    from galerkin.mesh3d import Mesh3D
    p, t, *_ = triangle_geometry(mesh, counterclockwise=False)
    n = len(p)
    nodes = np.vstack([np.column_stack([p, np.zeros(n)]), np.column_stack([p, np.full(n, depth)])])
    tets = []
    for tri in t:
        i, j, k = sorted(int(v) for v in tri)
        tets += [[i, j, k, k + n], [i, j, j + n, k + n], [i, i + n, j + n, k + n]]
    tets = np.array(tets)
    q = nodes[tets]
    vol = np.einsum("ti,ti->t", np.cross(q[:, 1] - q[:, 0], q[:, 2] - q[:, 0]), q[:, 3] - q[:, 0])
    tets[vol < 0] = tets[vol < 0][:, [0, 2, 1, 3]]
    # exterior faces, outward wound (each tet face opposite its fourth node, oriented away from it)
    local = np.array([[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]])
    faces = tets[:, local].reshape(-1, 3)
    key = np.sort(faces, axis=1)
    _, inverse, count = np.unique(key, axis=0, return_inverse=True, return_counts=True)
    faces = faces[count[inverse.ravel()] == 1]
    on_right = np.all(np.isclose(nodes[faces][:, :, 0], p[:, 0].max()), axis=1)
    return Mesh3D(nodes, tets, tagged_faces={"right": faces[on_right], "rest": faces[~on_right]}), n


def _lift(n):
    """The (6N, 2N) matrix of a 2D field copied to both layers with u_z = 0."""
    rows = np.concatenate([3 * np.arange(n)[:, None] + np.arange(2), 3 * (np.arange(n) + n)[:, None] + np.arange(2)])
    cols = np.concatenate([2 * np.arange(n)[:, None] + np.arange(2)] * 2)
    return sp.csr_array((np.ones(rows.size), (rows.ravel(), cols.ravel())), shape=(6 * n, 2 * n))


def test_b2_post_hoc_lifted_force_and_tangent_equal_hyperelasticity3d():
    """B2, post hoc: at a non-uniform field lifted to the Kuhn extrusion (u_z = 0), hyperelasticity3d's internal
    force and tangent, summed through the thickness (L^T f, L^T K L), are the depth times the 2D ones (1e-12)."""
    from galerkin.hyperelasticity3d import _Solid
    mesh = rectangle_mesh(1.0, 0.5, 5, 3)
    bulk = _bulk(mesh, 3e6, 0.42)
    depth = 0.1
    mesh3, n = _extruded(mesh, depth)
    solid = _Solid(mesh3, 3e6, 0.42, None, None)
    rng = np.random.default_rng(3)
    u = 0.03 * rng.standard_normal(bulk.size)
    assert np.all(bulk.jacobian(u) > 0)
    L = _lift(n)
    f2, w2, k2, _ = bulk.internal(u, tangent=True)
    f3, w3, k3 = solid.internal(L @ u, tangent=True)
    assert abs(w3 - depth * w2) <= 1e-12 * abs(w3)
    assert np.abs(L.T @ f3 - depth * f2).max() <= 1e-12 * np.abs(f3).max()
    diff = (L.T @ k3 @ L).toarray() - depth * k2.toarray()
    assert np.abs(diff).max() <= 1e-12 * np.abs(k3).max()


def test_b2_post_hoc_uniform_state_agrees_with_hyperelasticity3d():
    """B2, post hoc: a uniaxial dead traction (sigma_xx side load, bottom and left on rollers): the 2D and the
    extruded 3D solve agree to 1e-9 relative (the state is uniform, so the lifted 2D solution is a 3D one)."""
    from galerkin.hyperelasticity3d import solve_neo_hookean_3d
    mesh = rectangle_mesh(1.0, 0.5, 4, 2)
    bulk = _bulk(mesh, 1e6, 0.3)
    mesh3, n = _extruded(mesh, 0.1)
    # dead nominal traction 2e5 Pa on the right side: assemble it on the 2D right edge
    right = np.asarray(mesh.boundary_edges["right"])
    load = np.zeros(bulk.size)
    for a, b in right:
        length = np.linalg.norm(bulk.p[a] - bulk.p[b])
        load[2 * a] += 2e5 * length / 2
        load[2 * b] += 2e5 * length / 2
    fixed = sorted({2 * int(i) for i in mesh.boundary["left"]} | {2 * int(i) + 1 for i in mesh.boundary["bottom"]})
    free = np.setdiff1d(np.arange(bulk.size), fixed)
    u = np.zeros(bulk.size)
    for s in np.linspace(0.1, 1, 10):
        for _ in range(40):
            f, _, k, _ = bulk.internal(u, tangent=True)
            r = f - s * load
            if np.abs(r[free]).max() <= 1e-14 * np.abs(load).max():
                break
            u[free] -= spla.spsolve(k[free][:, free].tocsc(), r[free])
    pre = {}
    for layer in (0, n):
        for i in mesh.boundary["left"]:
            pre[(int(i) + layer, 0)] = 0.0
        for i in mesh.boundary["bottom"]:
            pre[(int(i) + layer, 1)] = 0.0
    for i in range(2 * n):
        pre[(i, 2)] = 0.0
    r3 = solve_neo_hookean_3d(mesh3, youngs_modulus=1e6, poisson_ratio=0.3, prescribed_displacement=pre,
                              traction={"right": (2e5, 0.0, 0.0)}, load_steps=10, relative_tolerance=1e-14)
    u2 = u.reshape(-1, 2)
    for layer in (slice(0, n), slice(n, 2 * n)):
        assert np.abs(r3.displacement[layer, :2] - u2).max() <= 1e-9 * np.abs(u2).max()


# ----------------------------------------------------------------------------- Q0 (segment-pair geometry)

from galerkin import _contact2d_geometry as geo  # noqa: E402


def _random_segment_pair(rng, near):
    """A slave segment (outward normal -y, sign +1) and a master segment above it, random; near: one master end put
    within 1e-6 (of the slave length) of a slave end in projection, on a random side (an end crossing close by)."""
    X = np.array([[0.0, 0.0], [1.0, 0.0]]) + 0.1 * rng.standard_normal((2, 2))
    Y = np.array([[0.9, -0.05], [0.1, -0.08]]) + 0.15 * rng.standard_normal((2, 2))
    Y[:, 0] += rng.uniform(-0.6, 0.6)
    if rng.integers(2):
        Y = Y[::-1].copy()                              # either master orientation
    if near:
        d = X[1] - X[0]
        normal = np.array([d[1], -d[0]]) / np.linalg.norm(d)
        end = rng.integers(2)
        k = rng.integers(2)
        Y[k] = X[end] + rng.choice([-1.0, 1.0]) * rng.uniform(0.1, 1.0) * 1e-6 * d + rng.uniform(0.02, 0.1) * normal
    return X, Y


def _geometry_values(out):
    """(P, 15): weighted gaps, W, D, M and the slip vectors of each pair."""
    q = [out["gap"][0], out["gap"][1], out["W"][0], out["W"][1], out["D"][0][0], out["D"][0][1], out["D"][1][1],
         out["M"][0][0], out["M"][0][1], out["M"][1][0], out["M"][1][1],
         out["s"][0][0], out["s"][0][1], out["s"][1][0], out["s"][1][1]]
    return q


def _evaluate_pairs(Z, xbar, ybar, order, rigid=False, Ydata=None):
    """Segment-pair quantities at the local DOF vectors Z (K, 8) (or (K, 4) with rigid master data Ydata)."""
    X = Z[:, :4].reshape(-1, 2, 2)
    Y = Ydata if rigid else Z[:, 4:].reshape(-1, 2, 2)
    out = geo.segment_pairs(X, Y, np.ones(len(Z)), rigid=rigid, order=order, dx=X - xbar, dy=Y - ybar)
    q = _geometry_values(out)
    vals = np.stack([t.v for t in q], axis=1)
    grads = np.stack([t.g for t in q], axis=1)
    hess = np.stack([t.h for t in q], axis=1) if order == 2 else None
    return vals, grads, hess, out["labels"]


def _check_segment_pair(X, Y, rigid, rng):
    """Smallest relative errors of the closed-form gradient and Hessian against central differences (one-sided
    second-order next to a topology change), over eps = 1e-3 .. 1e-7, and how many one-sided differences were used."""
    xbar = X + 0.05 * rng.standard_normal((2, 2))
    ybar = Y + 0.05 * rng.standard_normal((2, 2))
    z = X.ravel() if rigid else np.concatenate([X.ravel(), Y.ravel()])
    nv = len(z)
    Yd = Y[None]
    v0, g0, h0, lab0 = _evaluate_pairs(z[None], xbar, ybar, 2, rigid, Yd)
    v0, g0, h0 = v0[0], g0[0], h0[0]
    label = (int(lab0[0][0]), int(lab0[1][0]))
    errors_g, errors_h, one_sided = [], [], 0
    for eps in EPSILONS:
        shifts = [(sgn * k, e) for e in range(nv) for sgn, k in ((1, 1), (-1, 1), (1, 2), (-1, 2))]
        Zs = np.array([z + s * eps * np.eye(nv)[e] for s, e in shifts])
        vals, grads, _, labs = _evaluate_pairs(Zs, xbar, ybar, 1, rigid, np.repeat(Yd, len(Zs), axis=0))
        same = (labs[0] == label[0]) & (labs[1] == label[1])
        fd_g, fd_h = np.zeros((15, nv)), np.zeros((15, nv, nv))
        for e in range(nv):
            p1, m1, p2, m2 = (4 * e + k for k in range(4))
            if same[p1] and same[m1]:
                fd_g[:, e] = (vals[p1] - vals[m1]) / (2 * eps)
                fd_h[:, :, e] = (grads[p1] - grads[m1]) / (2 * eps)
            elif same[p1] and same[p2]:
                fd_g[:, e] = (-3 * v0 + 4 * vals[p1] - vals[p2]) / (2 * eps)
                fd_h[:, :, e] = (-3 * g0 + 4 * grads[p1] - grads[p2]) / (2 * eps)
                one_sided += 1
            elif same[m1] and same[m2]:
                fd_g[:, e] = (3 * v0 - 4 * vals[m1] + vals[m2]) / (2 * eps)
                fd_h[:, :, e] = (3 * g0 - 4 * grads[m1] + grads[m2]) / (2 * eps)
                one_sided += 1
            else:
                fd_g[:, e] = fd_h[:, :, e] = np.nan       # a change within 2 eps on both sides: not probed
        ok = np.isfinite(fd_g).all(axis=0)
        errors_g.append(np.abs(fd_g[:, ok] - g0[:, ok]).max() / np.abs(g0).max())
        errors_h.append(np.abs(fd_h[:, :, ok] - h0[:, :, ok]).max() / np.abs(h0).max())
    return np.array(errors_g), np.array(errors_h), one_sided, label


@pytest.mark.parametrize("near", [False, True])
def test_q0_segment_pair_derivatives_match_finite_differences(near):
    """Q0 (100 seeded segment pairs per variant, 200 in all, the near ones within 1e-6 of an end crossing; a
    quarter with a rigid master): gap, D, M, W and slip against central differences: smallest relative error
    <= 1e-8 (gradient) and <= 1e-6 (Hessian), slope >= 1.8 where the error is above 1e3 x its floor."""
    rng = np.random.default_rng(2026 if not near else 2027)
    done, labels, one_sided = 0, set(), 0
    while done < 100:
        X, Y = _random_segment_pair(rng, near)
        alpha = geo.topology(X[None], Y[None])[2][0]
        if not (alpha.max() > 0 and alpha.min() < 1):
            continue                                     # no overlap: not a pair
        eg, eh, k, label = _check_segment_pair(X, Y, done % 4 == 3, rng)
        assert eg.min() <= 1e-8, eg
        assert eh.min() <= 1e-6, eh
        assert _slope(eg) >= 1.8 and _slope(eh) >= 1.8, (eg, eh)
        labels.add(label)
        one_sided += k
        done += 1
    assert len(labels) >= (5 if near else 7)            # the topologies of the pieces are visited
    if near:
        assert one_sided > 0                             # the near pairs do reach an end crossing within the probe


def test_segment_pair_values_match_the_large_sliding_mortar():
    """The segment-pair values equal those of the existing 2D mortar (contact2d._mortar and _assemble_pair, Gauss
    rule on the pieces) for one slave edge and one master segment (1e-13)."""
    from galerkin import contact2d as C
    rng = np.random.default_rng(8)
    count = 0
    for _ in range(40):
        X, Y = _random_segment_pair(rng, False)
        alpha = geo.topology(X[None], Y[None])[2][0]
        if not (alpha.max() > 1e-3 and alpha.min() < 1 - 1e-3):
            continue
        out = geo.segment_pairs(X[None], Y[None], np.ones(1), rigid=False, order=1)
        d = X[1] - X[0]
        n = np.array([d[1], -d[0]]) / np.linalg.norm(d)
        mn = np.array([-(Y[1] - Y[0])[1], (Y[1] - Y[0])[0]]) / np.linalg.norm(Y[1] - Y[0])
        mn = mn if mn @ n < 0 else -mn
        pieces = C._mortar(X, np.array([[0, 1]]), n[None], Y[None], mn[None])
        pr = dict(edges=np.array([[0, 1]]), normals=n[None], pieces=pieces, si=0, mi=1, medges=np.array([[0, 1]]),
                  rigid=None, _length=np.array([np.linalg.norm(d)]))
        nodes, keep, g0, weight, B = C._assemble_pair(pr, np.array([0, 4, 8]), 8)
        gap = np.array([t.v[0] for t in out["gap"]])
        W = np.array([t.v[0] for t in out["W"]])
        assert np.abs(W - weight).max() <= 1e-13 * W.max()
        assert np.abs(gap - g0).max() <= 1e-13 * max(np.abs(g0).max(), W.max())
        grad = np.stack([t.g[0] for t in out["gap"]])
        # the small-sliding coupling B is the gradient of the weighted gap without the derivatives of D, M and n
        Bd = B.toarray()
        Dm = np.array([[out["D"][j][k].v[0] for k in range(2)] for j in range(2)])
        Mm = np.array([[out["M"][j][k].v[0] for k in range(2)] for j in range(2)])
        expect = np.concatenate([-(Dm[:, :, None] * n).reshape(2, 4), (Mm[:, :, None] * n).reshape(2, 4)], axis=1)
        assert np.abs(Bd - expect).max() <= 1e-13 * W.max()
        assert grad.shape == (2, 8)
        count += 1
    assert count >= 20


# ----------------------------------------------------------------------------- the solvers

from galerkin import contact2d as C  # noqa: E402
from galerkin.contact2d import (ContactConvergenceError, ContactLoadStep2D, ContactPair2D, ElasticBody2D,  # noqa: E402
                                FiniteStrainContact2DResult, FiniteStrainFrictionalContact2DResult, NeoHookean2D,
                                RigidSurface2D, solve_finite_strain_contact_2d,
                                solve_finite_strain_frictional_contact_2d)
from galerkin.mesh import Mesh  # noqa: E402

MU = 0.3


def _lame(e, nu):
    return e * nu / ((1 + nu) * (1 - 2 * nu)), e / (2 * (1 + nu))


def _bisect(fun, a, b, rtol=1e-14):
    """A root of the increasing or decreasing fun on [a, b], bisected until the bracket is below rtol relative (or
    the floats run out)."""
    fa = fun(a)
    while b - a > rtol * max(abs(a), abs(b)):
        c = 0.5 * (a + b)
        if c in (a, b):
            break
        fc = fun(c)
        if (fc > 0) == (fa > 0):
            a, fa = c, fc
        else:
            b = c
    return 0.5 * (a + b)


def _cauchy(F, e, nu):
    """The closed-form plane-strain Cauchy stress (2 x 2) of F, written out (independent of the module)."""
    lam, mu = _lame(e, nu)
    J = np.linalg.det(F)
    return (mu * F @ F.T + (lam * np.log(J) - mu) * np.eye(2)) / J


def _block(y0, h, nx, ny, width=1.0):
    m = rectangle_mesh(width, h, nx, ny)
    return Mesh(m.nodes + np.array([0.0, y0]), m.triangles, m.boundary, m.boundary_edges)


def check_step(st, mu=None, tol_balance=1e-9):
    """C: lambda_N >= 0 with exact zeros off the set, Coulomb conditions (1e-12), gaps >= -1e-12 max|u|,
    complementarity, each body's balance (1e-9) and J > 0, at one step."""
    umax = max(np.abs(u).max() for u in st.displacement)
    for c in st.contact:
        lam_max = max(c.contact_pressure.max(initial=0.0), np.finfo(float).tiny)
        open_ = (c.state == 0) if mu is not None else ~np.isin(c.nodes, c.active)
        assert np.all(c.contact_pressure >= 0) and np.all(c.contact_pressure[open_] == 0)
        assert c.gap.min() >= -1e-12 * umax
        assert np.abs(c.contact_pressure * c.gap).max(initial=0) <= 1e-12 * lam_max * umax
        if mu is not None:
            assert np.all(c.tangential_traction[open_] == 0)
            assert np.all(np.abs(c.tangential_traction) <= mu * c.contact_pressure + 1e-12 * lam_max)
            slip = c.state == 2
            assert np.all(np.abs(np.abs(c.tangential_traction[slip]) - mu * c.contact_pressure[slip])
                          <= 1e-12 * lam_max)
    for forces in zip(st.applied_force_per_depth, st.reaction_force_per_depth, st.contact_force_per_depth):
        total = sum(f.sum(axis=0) for f in forces)
        assert np.abs(total).max() <= tol_balance * max(np.abs(f).sum() for f in forces)
    assert all(np.all(j > 0) for j in st.jacobian)


# -- P_f: two Neo-Hookean blocks, uniaxial strain (amendment A1.1)

PF_MATERIALS = ((1e6, 0.3), (3e6, 0.45))
PF_H = (0.5, 0.5)


def pf_exact(stretch):
    """The two stretches of P_f: equal Cauchy sigma_yy across the interface and the prescribed total height."""
    (e1, n1), (e2, n2) = PF_MATERIALS
    h1, h2 = PF_H
    total = stretch * (h1 + h2)
    l2 = lambda l1: (total - h1 * l1) / h2                       # noqa: E731
    syy = lambda l, e, nu: _cauchy(np.diag([1.0, l]), e, nu)[1, 1]  # noqa: E731
    l1 = _bisect(lambda l1: syy(l1, e1, n1) - syy(l2(l1), e2, n2), 1e-3, total / h1 - 1e-9)
    return l1, l2(l1)


def pf_fields(stretch, lower, upper):
    l1, l2 = pf_exact(stretch)
    h1 = PF_H[0]
    ul = np.column_stack([0 * lower.nodes[:, 0], (l1 - 1) * lower.nodes[:, 1]])
    uu = np.column_stack([0 * upper.nodes[:, 0], (l1 - 1) * h1 + (l2 - 1) * (upper.nodes[:, 1] - h1)])
    return ul, uu, (l1, l2)


def pf_meshes():
    return _block(0.0, PF_H[0], 5, 3), _block(PF_H[0], PF_H[1], 4, 3)


def pf_step(stretch, rotation=None, full_sides=False):
    """One P_f step: lower block (bottom on rollers, sides u_x = 0), upper block (top prescribed, sides u_x = 0);
    the upper bottom is the slave. rotation: the whole configuration rotated by R (meshes and data; every held face
    prescribed in both components to the rotated exact state, u = (R - I) X + R u_pressed; the reference meshes are
    those of the unrotated configuration)."""
    lower, upper = pf_meshes()
    ul, uu, _ = pf_fields(stretch, lower, upper)
    bodies = []
    for mesh, u, sides, held in ((lower, ul, ("left", "right"), "bottom"), (upper, uu, ("left", "right"), "top")):
        fixed = {}
        R = np.eye(2) if rotation is None else rotation
        if rotation is None and not full_sides:
            for tag in sides:
                for i in mesh.boundary[tag]:
                    fixed[(int(i), 0)] = 0.0
            for i in mesh.boundary[held]:
                fixed[(int(i), 1)] = float(u[i, 1])
        else:
            for tag in sides + (held,):
                for i in mesh.boundary[tag]:
                    value = (R - np.eye(2)) @ mesh.nodes[i] + R @ u[i]
                    fixed[(int(i), 0)], fixed[(int(i), 1)] = (float(v) for v in value)
        (e, nu) = PF_MATERIALS[0] if mesh is lower else PF_MATERIALS[1]
        bodies.append(ElasticBody2D(mesh, youngs_modulus=e, poisson_ratio=nu, prescribed_displacement=fixed))
    return ContactLoadStep2D(bodies, [ContactPair2D((1, "bottom"), (0, "top"))])


def check_pf(st, stretch, rotation=None, tol=1e-9):
    lower, upper = pf_meshes()
    ul, uu, (l1, l2) = pf_fields(stretch, lower, upper)
    R = np.eye(2) if rotation is None else rotation
    exact = [u @ R.T + (lower.nodes if k == 0 else upper.nodes) @ (R - np.eye(2)).T for k, u in enumerate((ul, uu))]
    scale = max(np.abs(x).max() for x in exact)
    for u, x in zip(st.displacement, exact):
        assert np.abs(u - x).max() <= tol * scale
    s1 = R @ _cauchy(np.diag([1.0, l1]), *PF_MATERIALS[0]) @ R.T
    s2 = R @ _cauchy(np.diag([1.0, l2]), *PF_MATERIALS[1]) @ R.T
    p = -s1[1, 1] if rotation is None else -_cauchy(np.diag([1.0, l1]), *PF_MATERIALS[0])[1, 1]
    for sig, s in zip(st.cauchy_stress, (s1, s2)):
        assert np.abs(sig[:, :2, :2] - s).max() <= tol * p
    c = st.contact[0]
    assert np.abs(c.contact_pressure - p).max() <= tol * p
    active = c.nodes[c.state > 0] if "state" in type(c).__dataclass_fields__ else c.active
    assert sorted(active.tolist()) == sorted(c.nodes.tolist())


@pytest.mark.parametrize("path", ["ten steps", "single step"])
def test_pf_two_blocks_exact_uniaxial_strain(path):
    """P_f (amendment A1.1): nonmatching blocks of E 1 and 3 MPa, nu 0.3 and 0.45, pressed to an overall stretch of
    0.6: displacement, Cauchy stress and multipliers exact to 1e-9 relative at the final step of a 10-step path and
    as a single step (halvings allowed); C at every step."""
    stretches = np.linspace(1.0, 0.6, 11)[1:] if path == "ten steps" else [0.6]
    result = solve_finite_strain_contact_2d([pf_step(s) for s in stretches])
    assert isinstance(result, FiniteStrainContact2DResult) and result.plane == "strain"
    assert isinstance(result.material, NeoHookean2D)
    for st in result.steps:
        check_step(st)
    check_pf(result.steps[-1], 0.6)
    assert result.steps[-1].residual_history[-1] <= 1e-12 or result.steps[-1].stopped_at_floor


# -- P_s: a block in full slip on a rigid plane (amendment A1.1)

PS_MATERIAL = (1e6, 0.3)
PS_SIZE = (1.0, 0.5)


def ps_gamma(stretch=0.8, mu=MU):
    """gamma of F = [[1, gamma], [0, stretch]] in full slip: sigma_xy = mu |sigma_yy| (bisection)."""
    F = lambda g: np.array([[1.0, g], [0.0, stretch]])           # noqa: E731
    return _bisect(lambda g: _cauchy(F(g), *PS_MATERIAL)[0, 1] + mu * _cauchy(F(g), *PS_MATERIAL)[1, 1], 0.0, 2.0)


def ps_steps(slides=6, widths=3.0, extra_shift=None):
    """Press to F (top prescribed, sides the exact dead tractions +-P e_x), then translate the top by `widths`
    block widths in `slides` steps at that F."""
    W, H = PS_SIZE
    g = ps_gamma()
    F = np.array([[1.0, g], [0.0, 0.8]])
    lam, mu = _lame(*PS_MATERIAL)
    J = np.linalg.det(F)
    P = mu * F + (lam * np.log(J) - mu) * np.linalg.inv(F).T
    mesh = _block(0.0, H, 4, 2, W)
    plane = RigidSurface2D([[-20.0, 0.0], [20.0, 0.0]])
    out = []
    for shift in [0.0] + list(np.linspace(0, widths * W, slides + 1)[1:]):
        fixed = {}
        for i in mesh.boundary["top"]:
            value = (F - np.eye(2)) @ mesh.nodes[i] + np.array([shift, 0.0])
            fixed[(int(i), 0)], fixed[(int(i), 1)] = (float(v) for v in value)
        body = ElasticBody2D(mesh, youngs_modulus=PS_MATERIAL[0], poisson_ratio=PS_MATERIAL[1],
                             prescribed_displacement=fixed, traction={"right": tuple(P[:, 0]),
                                                                      "left": tuple(-P[:, 0])})
        out.append(ContactLoadStep2D([body], [ContactPair2D((0, "bottom"), plane)]))
    return out, F, mesh


def test_ps_full_slip_at_finite_strain_is_exact():
    """P_s (amendment A1.1): F = [[1, gamma], [0, 0.8]] with gamma from sigma_xy = mu |sigma_yy| (mu = 0.3), then the
    top translated by 3 block widths in 6 steps: multipliers (normal, tangential), Cauchy stress and slip exact to
    1e-9 relative at every step; after the pressing step every bottom node slips (no node sticks); C at every step."""
    steps, F, mesh = ps_steps()
    g = F[0, 1]
    lam, mu = _lame(*PS_MATERIAL)
    assert abs(g - MU * -_cauchy(F, *PS_MATERIAL)[1, 1] / mu) <= 1e-13 * g    # sigma_yy does not depend on gamma
    with pytest.warns(C.ContactStepEquilibriumWarning):
        result = solve_finite_strain_frictional_contact_2d(steps, friction_coefficient=MU)
    assert isinstance(result, FiniteStrainFrictionalContact2DResult) and result.friction_coefficient == (MU,)
    # the press to F in one step is large; in two sub-steps the bottom slips in the first half (sigma_xy / |sigma_yy|
    # reaches 0.336 > mu at half the load), so the one-step answer is not the path's and the step is flagged
    assert result.checked_steps[0] == 0 and result.doubtful_steps == (0,)
    sigma = _cauchy(F, *PS_MATERIAL)
    p, q = -sigma[1, 1], sigma[0, 1]
    bottom = np.sort(mesh.boundary["bottom"])
    shifts = [0.0] + list(np.linspace(0, 3.0, 7)[1:])
    for k, st in enumerate(result.steps):
        check_step(st, MU)
        exact = mesh.nodes @ (F - np.eye(2)).T + np.array([shifts[k], 0.0])
        assert np.abs(st.displacement[0] - exact).max() <= 1e-9 * np.abs(exact).max()
        assert np.abs(st.cauchy_stress[0][:, :2, :2] - sigma).max() <= 1e-9 * p
        c = st.contact[0]
        assert np.array_equal(np.sort(c.nodes), bottom)
        assert np.abs(c.contact_pressure - p).max() <= 1e-9 * p
        # tangent t = (n_y, -n_x) = (-1, 0) on the bottom: the traction on the block along -x is mu p
        assert np.abs(c.tangent - [-1.0, 0.0]).max() <= 1e-12
        assert np.abs(c.tangential_traction - q).max() <= 1e-9 * p
        assert abs(q - MU * p) <= 1e-12 * p
        if k:
            # every bottom node slips (the full-slip branch), and its slip increment is the translation increment
            assert np.all(c.state == 2) and int((c.state == 1).sum()) == 0
            assert np.abs(c.slip_increment - (-(shifts[k] - shifts[k - 1]))).max() <= 1e-9 * (shifts[k] - shifts[k - 1])
            assert np.abs(c.slip - (-shifts[k])).max() <= 1e-9 * shifts[k]


# -- R1: rotation of the pressed elastic pair (amendment A1.2)

def _rotation(deg):
    t = np.deg2rad(deg)
    return np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])


def r1_steps():
    """P_f pressed to 0.6 in 4 steps (held faces prescribed in both components to the exact state), then the whole
    configuration rotated by 10 .. 90 degrees in 9 steps."""
    press = [pf_step(s, full_sides=True) for s in np.linspace(1.0, 0.6, 5)[1:]]
    return press + [pf_step(0.6, rotation=_rotation(a)) for a in range(10, 91, 10)], len(press)


@pytest.mark.parametrize("frictional", [False, True])
def test_r1_rotating_the_pressed_pair_is_objective(frictional):
    """R1 (amendment A1.2): after pressing, rotated by 30, 60 and 90 degrees (of a 9-step path to 90): the Cauchy
    stress is the rotated one (so its invariants are unchanged), the multipliers and the active (and stick) sets
    are unchanged, to 1e-9."""
    steps, n_press = r1_steps()
    if frictional:
        result = solve_finite_strain_frictional_contact_2d(steps, friction_coefficient=MU)
    else:
        result = solve_finite_strain_contact_2d(steps)
    pressed = result.steps[n_press - 1]
    check_pf(pressed, 0.6)
    p = pressed.contact[0].contact_pressure
    for k, st in enumerate(result.steps):
        check_step(st, MU if frictional else None)
    for angle in (30, 60, 90):
        st = result.steps[n_press - 1 + angle // 10]
        check_pf(st, 0.6, rotation=_rotation(angle))
        c, c0 = st.contact[0], pressed.contact[0]
        assert np.array_equal(c.nodes, c0.nodes)
        assert np.abs(c.contact_pressure - p).max() <= 1e-9 * p.max()
        for s, s0 in zip(st.cauchy_stress, pressed.cauchy_stress):
            scale = np.abs(s0).max()
            assert np.abs(np.trace(s, axis1=1, axis2=2) - np.trace(s0, axis1=1, axis2=2)).max() <= 1e-9 * scale
            assert np.abs(np.linalg.det(s) - np.linalg.det(s0)).max() <= 1e-9 * scale ** 3
        if frictional:
            assert c.state.tolist() == c0.state.tolist()
            assert np.abs(c.tangential_traction - c0.tangential_traction).max() <= 1e-9 * p.max()
        else:
            assert sorted(c.active.tolist()) == sorted(c0.active.tolist())


# -- R2: a common translation of 100 block widths

def _translated(step, shift):
    shift = np.asarray(shift, float)
    bodies = [ElasticBody2D(b.mesh, youngs_modulus=b.youngs_modulus, poisson_ratio=b.poisson_ratio,
                            prescribed_displacement={k: v + shift[k[1]] for k, v in b.prescribed_displacement.items()},
                            body_force_density=b.body_force_density, traction=b.traction) for b in step.bodies]
    pairs = [ContactPair2D(pr.slave, RigidSurface2D(pr.master.nodes,
                                                    prescribed_displacement=pr.master.prescribed_displacement + shift)
                           if isinstance(pr.master, RigidSurface2D) else pr.master) for pr in step.contact_pairs]
    return ContactLoadStep2D(bodies, pairs)


@pytest.mark.filterwarnings("ignore::galerkin.contact2d.ContactStepEquilibriumWarning")  # P_s's one-step press
@pytest.mark.parametrize("which", ["two blocks", "sliding block"])
def test_r2_common_translation_is_no_slip(which):
    """R2: an extra step translating every body (and the rigid plane) by 100 block widths: no slip (|weighted slip|
    <= 1e-12 max|u| max w), the sets unchanged, the tractions unchanged to 1e-10, in at most 2 Newton iterations."""
    if which == "two blocks":
        steps = [pf_step(s) for s in (0.8, 0.6)]
    else:
        steps = ps_steps(slides=1, widths=0.5)[0]
    steps = list(steps) + [_translated(steps[-1], (100.0, 0.0))]
    result = solve_finite_strain_frictional_contact_2d(steps, friction_coefficient=MU)
    a, b = result.steps[-2], result.steps[-1]
    ca, cb = a.contact[0], b.contact[0]
    check_step(b, MU)
    assert b.iterations <= 2
    assert np.array_equal(ca.nodes, cb.nodes) and ca.state.tolist() == cb.state.tolist()
    umax = max(np.abs(u).max() for u in b.displacement)
    wmax = cb.contact_width / (len(cb.nodes) - 1)              # the nodal weight of the uniform slave edges
    assert np.abs(cb.weighted_slip_increment).max() <= 1e-12 * umax * wmax
    scale = ca.contact_pressure.max()
    assert np.abs(cb.contact_pressure - ca.contact_pressure).max() <= 1e-10 * scale
    assert np.abs(cb.tangential_traction - ca.tangential_traction).max() <= 1e-10 * scale


# -- Q1: the assembled Newton matrix against the frozen-set residual

def _q1(steps, mu, k, result, rng, noise=1e-3):
    """Relative errors ||(F(z + e v) - F(z - e v)) / 2e - A v|| / ||A v|| over e = 1e-2 .. 1e-6 for 5 seeded
    directions, A the assembled Newton matrix and F the residual of the set equations with the sets frozen, at
    step k's state with seeded noise on the free u (the active multipliers kept, the slipping ones -mu xi lam_n)."""
    _, data = C._finite_strain_inputs(steps, "strain", NeoHookean2D)
    eng = C._FiniteStrain2D(data, None if mu is None else np.full(len(data[0]["pairs"]), mu))
    d = data[k]
    f = np.concatenate([s["load"] for s in d["systems"]])
    st = result.steps[k]
    u = np.concatenate([x.ravel() for x in st.displacement])
    dev = np.abs(eng.deviation(u)).max()
    u[eng.free] += noise * dev * rng.standard_normal(len(eng.free))
    ubar = np.zeros_like(u) if k == 0 else np.concatenate([x.ravel() for x in result.steps[k - 1].displacement])
    shift = C._rigid_shifts(d)
    shift_bar = [0 * s for s in shift] if k == 0 else C._rigid_shifts(data[k - 1])
    lam_n, lam_t = np.zeros(eng.m), np.zeros(eng.m)
    for pk, (pr, c) in enumerate(zip(eng.pairs, st.contact)):
        rows = eng.starts[pk] + pr["row"][c.nodes]
        lam_n[rows] = c.contact_pressure
        if mu is not None:
            lam_t[rows] = c.tangential_traction
    geo = eng.geometry(u, shift, ubar, shift_bar, 2, lam_n, lam_t)
    state = eng.sets(lam_n, lam_t, geo, None)[0]
    active, stick, xi = state
    lam_n = np.where(active, lam_n, 0.0)
    lam_t = np.where(active & stick, lam_t, np.where(active, -eng.mu * xi * lam_n, 0.0))
    geo = eng.geometry(u, shift, ubar, shift_bar, 2, lam_n, lam_t)
    f_int, K, _ = eng.internal(u, True)
    A, _ = eng.system(f, geo, K, f_int, state)
    free = eng.free
    nf = len(free)
    a_idx, s_idx = np.flatnonzero(active), np.flatnonzero(active & stick)
    na = len(a_idx)

    def F(z):
        uu = u.copy()
        uu[free] = z[:nf]
        ln = np.zeros(eng.m)
        ln[a_idx] = z[nf:nf + na]
        lt = np.where(active & ~stick, -eng.mu * xi * ln, 0.0)
        lt[s_idx] = z[nf + na:]
        g = eng.geometry(uu, shift, ubar, shift_bar, 1)
        parts = [(eng.internal(uu, False) - f - eng.contact_force(g, ln, lt))[free], g["gap"][a_idx]]
        if mu is not None:
            parts.append(g["slip"][s_idx])
        return np.concatenate(parts)

    z0 = np.concatenate([u[free], lam_n[a_idx], lam_t[s_idx] if mu is not None else np.zeros(0)])
    su, sl = 0.1 * dev, 0.1 * max(float(np.abs(z0[nf:]).max(initial=1.0)), 1.0)
    eps_list = np.array([1e-2, 1e-3, 1e-4, 1e-5, 1e-6])
    out = []
    for _ in range(5):
        v = rng.standard_normal(len(z0))
        v[:nf] *= su
        v[nf:] *= sl
        Av = A @ v
        out.append(np.array([np.linalg.norm((F(z0 + e * v) - F(z0 - e * v)) / (2 * e) - Av) / np.linalg.norm(Av)
                             for e in eps_list]))
    counts = (int(active.sum()), int((active & stick).sum()), int((active & ~stick).sum()))
    return out, counts


def _assert_q1(errors):
    eps = (1e-2, 1e-3, 1e-4, 1e-5, 1e-6)
    for e in errors:
        assert e.min() <= 1e-7, e
        assert _slope(e, eps) >= 1.8, e


def test_q1_tangent_pf_mid_path():
    """Q1 at P_f mid-path (frictionless, step 5 of the 10-step path)."""
    steps = [pf_step(s) for s in np.linspace(1.0, 0.6, 11)[1:6]]
    result = solve_finite_strain_contact_2d(steps)
    errors, counts = _q1(steps, None, 4, result, np.random.default_rng(1))
    assert counts[0] > 0
    _assert_q1(errors)


def test_q1_tangent_rotated_pair_at_60_degrees():
    """Q1 at R1's 60-degree state, with friction (every node stuck)."""
    steps, n_press = r1_steps()
    steps = steps[:n_press + 6]
    result = solve_finite_strain_frictional_contact_2d(steps, friction_coefficient=MU)
    errors, counts = _q1(steps, MU, n_press + 5, result, np.random.default_rng(2))
    assert counts[1] > 0
    _assert_q1(errors)


@pytest.mark.filterwarnings("ignore::galerkin.contact2d.ContactStepEquilibriumWarning")  # P_s's one-step press
def test_q1_tangent_sliding_block():
    """Q1 at P_s mid-slide (every node slipping, rigid master)."""
    steps = ps_steps()[0][:4]
    result = solve_finite_strain_frictional_contact_2d(steps, friction_coefficient=MU)
    errors, counts = _q1(steps, MU, 3, result, np.random.default_rng(3))
    assert counts[2] > 0
    _assert_q1(errors)


def test_q1_tangent_mixed_stick_slip_on_a_curved_rigid_master():
    """Q1 at the CM case of L1 (sigma = 1, last step): stick and slip nodes against a curved rigid master."""
    steps = cm_steps(1.0)
    result = solve_finite_strain_frictional_contact_2d(steps, friction_coefficient=MU)
    errors, counts = _q1(steps, MU, 2, result, np.random.default_rng(4))
    assert counts[1] > 0 and counts[2] > 0
    _assert_q1(errors)


# -- L1: the small-strain limit

def _top_block(nx):
    m = rectangle_mesh(1.0, 0.5, nx, nx // 2)
    mesh = Mesh(m.nodes + np.array([-0.5, -0.5]), m.triangles, m.boundary, m.boundary_edges)
    fixed = {(int(i), c): 0.0 for i in mesh.boundary["bottom"] for c in (0, 1)}
    return mesh, fixed


def cm_steps(sigma, nx=40, depth=3e-3, shifts=(0.0, 3e-4, 6e-4), radius=2.0):
    """The Cattaneo-Mindlin case: a rigid cylinder (profile, depth and tangential shifts all times sigma) pressed
    into a block and moved sideways in partial slip."""
    mesh, fixed = _top_block(nx)
    body = ElasticBody2D(mesh, youngs_modulus=1e6, poisson_ratio=0.3, prescribed_displacement=fixed)
    x = np.linspace(-0.45, 0.45, 181)
    nodes = np.column_stack([x, sigma * (radius - np.sqrt(radius ** 2 - x ** 2))])
    return [ContactLoadStep2D([body], [ContactPair2D((0, "top"), RigidSurface2D(
        nodes, prescribed_displacement=(sigma * s, -sigma * depth)))]) for s in shifts]


def hertz_steps(sigma, nx=48, depth=5e-3, radius=0.5):
    """The Hertz cylinder of test_contact2d (rigid_cylinder), its profile and depth times sigma."""
    mesh, fixed = _top_block(nx)
    t = np.linspace(-np.pi / 3, np.pi / 3, 401)
    circle = np.column_stack([radius * np.sin(t), sigma * (radius * (1 - np.cos(t)) - depth)])
    body = ElasticBody2D(mesh, youngs_modulus=1e9, poisson_ratio=0.3, prescribed_displacement=fixed)
    return [ContactLoadStep2D([body], [ContactPair2D((0, "top"), RigidSurface2D(circle))])]


def _difference(a, b, frictional):
    du = max(np.abs(x - y).max() for x, y in zip(a.displacement, b.displacement))
    umax = max(np.abs(y).max() for y in b.displacement)
    ca, cb = a.contact[0], b.contact[0]
    _, ia, ib = np.intersect1d(ca.nodes, cb.nodes, return_indices=True)
    p = cb.contact_pressure.max()
    out = max(du / umax, np.abs(ca.contact_pressure[ia] - cb.contact_pressure[ib]).max() / p)
    if frictional:
        out = max(out, np.abs(ca.tangential_traction[ia] - cb.tangential_traction[ib]).max() / p)
    return out


def _sets(c, frictional):
    if frictional:
        return c.nodes[c.state > 0].tolist(), c.nodes[c.state == 1].tolist()
    return sorted(int(v) for v in c.active), []


@pytest.mark.parametrize("case", ["CM", "Hertz"])
def test_l1_small_strain_limit(case):
    """L1: at sigma = 1, 0.1, 0.01 the difference to the large-sliding small-strain solver (displacement over
    max|u|, multipliers over the largest pressure) falls by >= 5x per decade of sigma or is at 1e-9, and the sets
    are the same at the three scales."""
    frictional = case == "CM"
    diffs, sets = [], []
    for sigma in (1.0, 0.1, 0.01):
        if frictional:
            steps = cm_steps(sigma)
            a = solve_finite_strain_frictional_contact_2d(steps, friction_coefficient=MU).steps
            b = C.solve_large_sliding_frictional_contact_2d(steps, plane="strain", friction_coefficient=MU).steps
        else:
            steps = hertz_steps(sigma)
            a = solve_finite_strain_contact_2d(steps).steps
            b = C.solve_large_sliding_contact_2d(steps, plane="strain").steps
        for st in a:
            check_step(st, MU if frictional else None)
        diffs.append(max(_difference(x, y, frictional) for x, y in zip(a, b)))
        sets.append([_sets(x.contact[0], frictional) for x in a])
    assert sets[0] == sets[1] == sets[2]
    if frictional:
        assert any(len(s[1]) for s in sets[0]) and any(len(s[0]) > len(s[1]) for s in sets[0])  # partial slip
    for x, y in zip(diffs[:-1], diffs[1:]):
        assert y <= x / 5 or y <= 1e-9, diffs


# -- B1 through the solver, and the refusals

@pytest.mark.parametrize("case", ["stretch", "shear"])
def test_b1_bulk_alone_through_the_solver(case):
    """B1 through solve_finite_strain_contact_2d with a pair that never touches (a far rigid line): P exact to
    1e-10 relative, as for the bulk alone."""
    e, nu = 2e6, 0.35
    lam, mu = _lame(e, nu)
    F = np.diag([1.5, 0.8]) if case == "stretch" else np.array([[1.0, 1.0], [0.0, 1.0]])
    mesh = rectangle_mesh(1.0, 0.6, 5, 4)
    J = np.linalg.det(F)
    exact_p = mu * F + (lam * np.log(J) - mu) * np.linalg.inv(F).T
    edge = np.unique(np.concatenate([mesh.boundary[k] for k in ("left", "right", "bottom", "top")]))
    fixed = {}
    for i in edge:
        v = (F - np.eye(2)) @ mesh.nodes[i]
        fixed[(int(i), 0)], fixed[(int(i), 1)] = float(v[0]), float(v[1])
    far = RigidSurface2D([[-1.0, 50.0], [2.0, 50.0]])
    body = ElasticBody2D(mesh, youngs_modulus=e, poisson_ratio=nu, prescribed_displacement=fixed)
    st = solve_finite_strain_contact_2d([ContactLoadStep2D([body], [ContactPair2D((0, "top"), far)])]).steps[0]
    assert np.abs(st.first_piola_kirchhoff_stress[0] - exact_p).max() <= 1e-10 * np.abs(exact_p).max()
    c = st.contact[0]
    assert len(c.active) == 0 and np.all(c.contact_pressure == 0) and np.all(st.contact_force_per_depth[0] == 0)
    check_step(st)


def test_refusals():
    step = pf_step(0.9)
    with pytest.raises(ValueError, match="plane stress|not offered at finite strain"):
        solve_finite_strain_contact_2d([step], plane="stress")
    with pytest.raises(ValueError, match="plane"):
        solve_finite_strain_contact_2d([step], plane="axisymmetric")
    with pytest.raises(ValueError, match="NeoHookean2D"):
        solve_finite_strain_contact_2d([step], material="rubber")
    with pytest.raises(ValueError, match="friction_coefficient"):
        solve_finite_strain_frictional_contact_2d([step], friction_coefficient=-0.1)
    with pytest.raises(ValueError, match="at least one"):
        solve_finite_strain_contact_2d([])
    with pytest.raises(ValueError, match="step 1"):
        other = pf_step(0.8, full_sides=True)
        solve_finite_strain_contact_2d([step, other])
    lower, upper = pf_meshes()
    loose = ElasticBody2D(upper, youngs_modulus=1e6, poisson_ratio=0.3, prescribed_displacement={(0, 0): 0.0})
    with pytest.raises(ValueError, match="rigid motion"):
        solve_finite_strain_contact_2d([ContactLoadStep2D([step.bodies[0], loose], step.contact_pairs)])
    with pytest.raises(ValueError, match="self contact"):
        solve_finite_strain_contact_2d([ContactLoadStep2D(step.bodies, [ContactPair2D((1, "bottom"), (1, "top"))])])
    # a doubled master: two rigid segments over each other
    doubled = RigidSurface2D([[-1.0, 0.5], [2.0, 0.5], [-1.0, 0.5 + 1e-3]])
    with pytest.raises(ValueError, match=r"contact pair 0: rigid segment 0 \(polyline nodes 0 and 1\) and rigid "
                                         r"segment 1 \(polyline nodes 1 and 2\) overlap in projection on the slave "
                                         r"edge of nodes \d+ and \d+") as info:
        solve_finite_strain_contact_2d([ContactLoadStep2D([step.bodies[0]], [ContactPair2D((0, "top"), doubled)])])
    assert "smaller gap" in str(info.value)
    # an elastic master's segments are named by their nodes (the same message path)
    edges = np.asarray(rectangle_mesh(1.0, 0.2, 2, 1).boundary_edges["bottom"])
    seg = C._NamedSegments("master edge of nodes {0} and {1}", edges)
    assert [seg[k] for k in range(len(edges))] == [f"master edge of nodes {a} and {b}" for a, b in edges]


def test_an_inverting_step_is_halved_then_refused():
    """C: a non-positive J refuses the step and halves it; a block crushed beyond its height raises
    ContactConvergenceError after 4 halvings, with the history."""
    mesh = _block(0.0, 0.5, 2, 1)
    fixed = {}
    for i in mesh.boundary["bottom"]:
        fixed[(int(i), 0)], fixed[(int(i), 1)] = 0.0, 0.0
    for i in mesh.boundary["top"]:
        fixed[(int(i), 0)], fixed[(int(i), 1)] = 0.0, -0.6           # below the bottom: J < 0 everywhere
    body = ElasticBody2D(mesh, youngs_modulus=1e6, poisson_ratio=0.3, prescribed_displacement=fixed)
    far = RigidSurface2D([[-1.0, 50.0], [2.0, 50.0]])
    with pytest.raises(ContactConvergenceError, match="after 4 halvings") as info:
        solve_finite_strain_contact_2d([ContactLoadStep2D([body], [ContactPair2D((0, "top"), far)])])
    assert "non-positive J" in str(info.value)


@pytest.mark.parametrize("mu", [None, 0.3])
def test_the_body_that_is_moved_does_not_decide_whether_a_step_settles(mu):
    """A block with a rounded top or bottom on another: pushed down, pushed up, and both carried far while they approach.
    The strains are those of one problem, so the answers are one. Until 2026-12-24 the iteration of a stiff body that
    travels converged and then never stopped: its round-off floor left the body's translation out. With friction a path
    that settles after a needless halving keeps its answer, and other sub-steps slip a little differently (2e-6 here)."""
    lower, upper = _block(0.0, 1.0, 12, 6), _block(0.0, 1.0, 14, 6)
    upper.nodes[:, 1] += (1 - upper.nodes[:, 1]) * (upper.nodes[:, 0] - upper.nodes[:, 0].mean()) ** 2 / 20 + 1.0
    solve = solve_finite_strain_contact_2d if mu is None else partial(solve_finite_strain_frictional_contact_2d, friction_coefficient=mu)

    def run(down, up, carried):
        steps = []
        for part in (0.5, 1.0):
            held = {(int(i), d): part * (carried[d] + (up if d else 0.0)) for i in lower.boundary["bottom"] for d in (0, 1)}
            moved = {(int(i), d): part * (carried[d] - (down if d else 0.0)) for i in upper.boundary["top"] for d in (0, 1)}
            steps.append(ContactLoadStep2D(
                [ElasticBody2D(lower, youngs_modulus=1e9, poisson_ratio=0.2, prescribed_displacement=held),
                 ElasticBody2D(upper, youngs_modulus=2e10, poisson_ratio=0.4, prescribed_displacement=moved)],
                [ContactPair2D((1, "bottom"), (0, "top"))]))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")                        # few elements to the edge of the contact
            warnings.simplefilter("error", C.ContactStepEquilibriumWarning)
            if mu is None:
                warnings.simplefilter("error", C.ContactStepHalvingWarning)
            result = solve(steps)
        last = result.steps[-1]
        return last.contact[0].contact_pressure, max(s.residual_floor for s in result.steps)
    push = 2e-3
    pressure, _ = run(push, 0.0, (0.0, 0.0))
    assert pressure.max() > 1e5
    for case in ((0.0, push, (0.0, 0.0)), (push / 2, push / 2, (0.0, 0.0)), (push, 0.0, (3.0, -2.0))):
        other, floor = run(*case)
        assert floor <= 1.0001e-10
        np.testing.assert_allclose(other, pressure, rtol=0, atol=(1e-7 if mu is None else 1e-5) * pressure.max())


def _small_contact_force_step(ratio, a=1.3):
    """P_f's pair stretched laterally by a (sides prescribed) and pressed so that the contact pressure is ratio
    times the lateral Cauchy stress; the exact state (bisection to the last float) and the step."""
    (e1, n1), (e2, n2) = PF_MATERIALS
    h1 = PF_H[0]
    syy = lambda b, e, nu: _cauchy(np.diag([a, b]), e, nu)[1, 1]          # noqa: E731
    sxx = _cauchy(np.diag([a, _bisect(lambda b: syy(b, e1, n1), 0.2, 2.0, 0.0)]), e1, n1)[0, 0]
    p = ratio * abs(sxx)
    b1 = _bisect(lambda b: syy(b, e1, n1) + p, 0.2, 2.0, 0.0)
    b2 = _bisect(lambda b: syy(b, e2, n2) + p, 0.2, 2.0, 0.0)
    lower, upper = pf_meshes()
    exact = [np.column_stack([(a - 1) * lower.nodes[:, 0], (b1 - 1) * lower.nodes[:, 1]]),
             np.column_stack([(a - 1) * upper.nodes[:, 0], (b1 - 1) * h1 + (b2 - 1) * (upper.nodes[:, 1] - h1)])]
    bodies = []
    for mesh, u, held, (e, nu) in ((lower, exact[0], "bottom", PF_MATERIALS[0]),
                                   (upper, exact[1], "top", PF_MATERIALS[1])):
        fixed = {}
        for tag in ("left", "right"):
            for i in mesh.boundary[tag]:
                fixed[(int(i), 0)] = float(u[i, 0])
        for i in mesh.boundary[held]:
            fixed[(int(i), 1)] = float(u[i, 1])
        bodies.append(ElasticBody2D(mesh, youngs_modulus=e, poisson_ratio=nu, prescribed_displacement=fixed))
    stresses = (_cauchy(np.diag([a, b1]), e1, n1), _cauchy(np.diag([a, b2]), e2, n2))
    return ContactLoadStep2D(bodies, [ContactPair2D((1, "bottom"), (0, "top"))]), p, stresses


def test_a_small_contact_force_under_a_large_bulk_stress_is_exact():
    """The stop rule's force scale must not mask a small contact force (stage-2 review; post hoc). P_f's pair
    stretched laterally by 1.3, pressed to a contact pressure 1e-5 of the lateral Cauchy stress: multipliers,
    contact force and sigma_yy exact to 1e-9 relative to the pressure (P_f's threshold). With one force scale for
    all rows (the largest sum_e A |P| |grad N|) a pressure 3e-6 of the stress came out 8.1e-7 wrong at a scaled
    residual below 1e-12; each free row is therefore scaled by its own load, contact force and absolute internal
    force."""
    ratio = 1e-5
    step, p, stresses = _small_contact_force_step(ratio)
    st = solve_finite_strain_contact_2d([step]).steps[0]
    check_step(st)
    c = st.contact[0]
    assert np.abs(stresses[0][0, 0]) >= 0.9 / ratio * p                # the bulk stress is 1 / ratio times p
    assert np.abs(c.contact_pressure - p).max() <= 1e-9 * p
    assert np.abs(c.contact_force_per_depth - [0.0, p * 1.3]).max() <= 1e-9 * p * 1.3
    for sig, s in zip(st.cauchy_stress, stresses):
        assert np.abs(sig[:, 1, 1] - s[1, 1]).max() <= 1e-9 * p


def test_a_smaller_contact_force_keeps_its_multipliers():
    """Post hoc, with the row scales: contact pressures 3e-6 and 1e-6 of the bulk stress keep their multipliers to
    1e-9 (measured 8.6e-11 and 4.1e-10; with one scale for all rows they were 8.1e-7 and 2.7e-7 wrong)."""
    for ratio in (3e-6, 1e-6):
        step, p, _ = _small_contact_force_step(ratio)
        st = solve_finite_strain_contact_2d([step]).steps[0]
        assert np.abs(st.contact[0].contact_pressure - p).max() <= 1e-9 * p


# -- review C1: uniform states that need an accurate linear solve

def _plain_blocks(stretch, cells):
    """Two plain blocks 1 x 0.7 (lower) and 1 x 0.5 (upper), E 1 MPa, nu 0.3: the lower bottom and the upper top
    held vertically (the upper top moved to an overall stretch), one node of each also horizontally, the sides
    free: the exact state is uniaxial stress (lateral stretch from sigma_xx = 0, bisection)."""
    (a, b), (c, d) = cells
    lower, upper = _block(0.0, 0.7, a, b), _block(0.7, 0.5, c, d)
    fl = {(int(i), 1): 0.0 for i in lower.boundary["bottom"]}
    fu = {(int(i), 1): (stretch - 1) * 1.2 for i in upper.boundary["top"]}
    fl[(int(min(lower.boundary["bottom"], key=lambda i: lower.nodes[i, 0])), 0)] = 0.0
    fu[(int(min(upper.boundary["top"], key=lambda i: upper.nodes[i, 0])), 0)] = 0.0
    bodies = [ElasticBody2D(lower, youngs_modulus=1e6, poisson_ratio=0.3, prescribed_displacement=fl),
              ElasticBody2D(upper, youngs_modulus=1e6, poisson_ratio=0.3, prescribed_displacement=fu)]
    lateral = _bisect(lambda q: _cauchy(np.diag([q, stretch]), 1e6, 0.3)[0, 0], 0.5, 2.0, 0.0)
    exact = [np.column_stack([(lateral - 1) * m.nodes[:, 0], (stretch - 1) * m.nodes[:, 1]]) for m in (lower, upper)]
    return ContactLoadStep2D(bodies, [ContactPair2D((1, "bottom"), (0, "top"))]), exact


def _stability_warnings(steps):
    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always")
        result = solve_finite_strain_contact_2d(steps)
    said = [str(w.message) for w in seen if issubclass(w.category, C.ContactStabilityWarning)]
    assert len(said) == bool(result.unstable_steps)
    return result.unstable_steps, said


def test_a_step_that_ends_in_an_unstable_state_warns():
    """The uniform state of the 7x3 / 5x2 blocks is stable at a stretch of 0.775 and unstable at 0.75 (dense eigenvalues of
    the stiffness on the motions that keep the active gaps). The answer is still the uniform state."""
    path, exact = zip(*(_plain_blocks(s, ((7, 3), (5, 2))) for s in (0.9, 0.84, 0.78)))
    assert _stability_warnings(path) == ((), [])
    path, exact = zip(*(_plain_blocks(s, ((7, 3), (5, 2))) for s in (0.9, 0.84, 0.78, 0.74)))
    steps, (said,) = _stability_warnings(path)
    assert steps == (3,) and "load step(s) [3] end in an unstable equilibrium" in said
    assert "Within about 2 % of the critical load" in said
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        last = solve_finite_strain_contact_2d(path).steps[-1]
    for u, x in zip(last.displacement, exact[-1]):
        assert np.abs(u - x).max() <= 1e-12 * max(np.abs(x).max() for x in exact[-1])


def test_a_column_under_a_flat_plate_warns_past_its_buckling_load():
    """A clamped column whose top a rigid frictionless plate keeps flat buckles sideways at the shortening
    pi^2 t^2 / (12 L^2); with 8 linear triangles across, between 1.05 and 1.08 of it (1.017 with 16, 1.005 with 32). Past
    it the solver finds the straight state, which is unstable and named, or the bent one, which is stable and is not."""
    length = 12.0
    mesh = rectangle_mesh(1.0, length, 8, 96)
    held = {(int(i), d): 0.0 for i in mesh.boundary["bottom"] for d in (0, 1)}
    body = ElasticBody2D(mesh, youngs_modulus=1e6, poisson_ratio=0.3, prescribed_displacement=held)

    def press(part):
        down = part * np.pi ** 2 / (12 * length ** 2) * length
        plate = RigidSurface2D([[-9.0, length], [10.0, length]], prescribed_displacement=[0.0, -down])
        return ContactLoadStep2D([body], [ContactPair2D((0, "top"), plate)])
    assert _stability_warnings([press(0.6), press(0.95)]) == ((), [])
    named = 0
    for part in (1.11, 1.17, 1.23, 1.29):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            result = solve_finite_strain_contact_2d([press(0.6), press(part)])
        u = np.abs(result.steps[-1].displacement[0])
        bent = u[:, 0].max() > u[:, 1].max()                        # sideways more than the shortening
        assert (1 in result.unstable_steps) == (not bent)
        named += not bent
    assert named


PLAIN_CELLS = [((7, 3), (5, 2)), ((14, 6), (10, 4)), ((28, 12), (28, 8)), ((56, 24), (40, 16))]


@pytest.mark.parametrize("cells", PLAIN_CELLS, ids=["7x3-5x2", "14x6-10x4", "28x12-28x8", "56x24-40x16"])
def test_c1_uniform_plain_blocks_converge_in_one_step(cells):
    """Review C1: the 24 uniform states (stretch 0.999, 0.98, 0.9; mu 0 and 0.3; four mesh pairs) in one step each.
    Before the Newton solve was equilibrated and refined (twice) 20 of them failed (the complementarity residual
    wandered at 5e-11 .. 7e-10, above the tolerance); now each converges, and is exact to 1e-12. Every state but
    stretch 0.9 with mu 0.3 converges without halving; that one is halved on the finer pairs (once at 28x12/28x8,
    twice at 56x24/40x16, within the registered 4): its first attempt does not settle its stick and slip sets within
    50 iterations."""
    for stretch in (0.999, 0.98, 0.9):
        for mu in (0.0, 0.3):
            step, exact = _plain_blocks(stretch, cells)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", C.ContactStepHalvingWarning)      # the halved state is checked below
                result = (solve_finite_strain_contact_2d([step]) if mu == 0.0 else
                          solve_finite_strain_frictional_contact_2d([step], friction_coefficient=mu))
            st = result.steps[0]
            check_step(st, mu if mu else None)
            assert st.halvings <= (C.MAX_HALVINGS if (stretch, mu) == (0.9, 0.3) else 0), (stretch, mu, st.halvings)
            scale = max(np.abs(x).max() for x in exact)
            for u, x in zip(st.displacement, exact):
                assert np.abs(u - x).max() <= 1e-12 * scale, (stretch, mu)



# -- review C2: frame indifference of the slip on a curved interface

def _curved_block(y0, h, nx, ny, lower):
    m = rectangle_mesh(1.0, h, nx, ny)
    x, y = m.nodes[:, 0], m.nodes[:, 1]
    w = (y / h) if lower else (1 - y / h)
    return Mesh(np.column_stack([x, y0 + y + 0.1 * np.sin(np.pi * x) * w]), m.triangles, m.boundary,
                m.boundary_edges)


def test_c2_a_curved_frictional_interface_turned_by_its_held_faces_is_unchanged():
    """Review C2: two blocks with a curved interface (y = 0.5 + 0.1 sin(pi x)), 52 / 46 cells, mu 0.3, pressed by 1 %
    in 2 steps (stick and slip nodes), then both held faces turned rigidly by 90 degrees in 3 steps. With the slip
    increment measured in the frame that turns with each slave edge the multipliers are those of the pressed state
    to 1e-9 of the peak pressure (measured 8.7e-13; with fixed-frame increments t . (D dx - M dy) the tangential
    traction changed by 8.4e-5, first order in the step angle)."""
    lower, upper = _curved_block(0.0, 0.5, 52, 13, True), _curved_block(0.5, 0.5, 46, 13, False)
    steps = []
    for Q, d in [(np.eye(2), 0.005), (np.eye(2), 0.01)] + [(_rotation(30 * k), 0.01) for k in (1, 2, 3)]:
        fl, fu = {}, {}
        for i in lower.boundary["bottom"]:
            fl[(int(i), 0)], fl[(int(i), 1)] = (float(v) for v in (Q - np.eye(2)) @ lower.nodes[i])
        for i in upper.boundary["top"]:
            v = (Q - np.eye(2)) @ upper.nodes[i] + Q @ np.array([0.0, -d])
            fu[(int(i), 0)], fu[(int(i), 1)] = float(v[0]), float(v[1])
        bodies = [ElasticBody2D(lower, youngs_modulus=1e6, poisson_ratio=0.3, prescribed_displacement=fl),
                  ElasticBody2D(upper, youngs_modulus=1e6, poisson_ratio=0.3, prescribed_displacement=fu)]
        steps.append(ContactLoadStep2D(bodies, [ContactPair2D((1, "bottom"), (0, "top"))]))
    result = solve_finite_strain_frictional_contact_2d(steps, friction_coefficient=MU)
    a, b = result.steps[1].contact[0], result.steps[-1].contact[0]
    p = a.contact_pressure.max()
    assert 0 < int((a.state == 1).sum()) < len(a.state) and int((a.state == 2).sum()) > 0
    assert np.abs(b.contact_pressure - a.contact_pressure).max() <= 1e-9 * p
    assert np.abs(b.tangential_traction - a.tangential_traction).max() <= 1e-9 * p
    # nodes that change state are on the Coulomb bound with no slip (an arrest, the tie of the set rules)
    changed = a.state != b.state
    assert np.all(np.abs(np.abs(a.tangential_traction[changed]) - MU * a.contact_pressure[changed]) <= 1e-9 * p)
    for st in result.steps:
        check_step(st, MU)


def test_q0_slip_in_the_turning_frame_matches_finite_differences():
    """Q0 for the slip measured in the frame that turns with the slave segment (post hoc, the C2 change): 50 seeded
    pairs, central differences of the value against the closed-form gradient: smallest error <= 1e-8, slope
    >= 1.8."""
    rng = np.random.default_rng(77)
    done = 0
    while done < 50:
        X, Y = _random_segment_pair(rng, False)
        alpha = geo.topology(X[None], Y[None])[2][0]
        if not (alpha.max() > 0 and alpha.min() < 1):
            continue
        Xb = X + 0.05 * rng.standard_normal((2, 2))
        Yb = Y + 0.05 * rng.standard_normal((2, 2))
        z = np.concatenate([X.ravel(), Y.ravel()])

        def slip(zz, order=1):
            out = geo.segment_pairs(zz[:, :4].reshape(-1, 2, 2), zz[:, 4:].reshape(-1, 2, 2), np.ones(len(zz)),
                                    rigid=False, order=order, datum=(np.repeat(Xb[None], len(zz), 0),
                                                                     np.repeat(Yb[None], len(zz), 0)))
            return out["s"], out["labels"]

        s0, lab = slip(z[None])
        g0 = np.stack([s0[j][c].g[0] for j in range(2) for c in range(2)])
        errors = []
        for eps in EPSILONS:
            Zs = np.array([z + sg * eps * np.eye(8)[e] for e in range(8) for sg in (1, -1)])
            sv, labs = slip(Zs)
            assert np.all(labs[0] == lab[0][0]) and np.all(labs[1] == lab[1][0])
            vals = np.stack([sv[j][c].v for j in range(2) for c in range(2)], axis=1)
            fd = ((vals[0::2] - vals[1::2]) / (2 * eps)).T
            errors.append(np.abs(fd - g0).max() / np.abs(g0).max())
        assert min(errors) <= 1e-8 and _slope(errors) >= 1.8, errors
        done += 1


# -- review C3: a halved step warns

def _stiff_flat_pair():
    """Two flat bodies, moduli 1 : 100, pressed together by 1e-6 of the width: ``(bodies, contact pairs)``."""
    lower, upper = _block(0.0, 0.7, 7, 3), _block(0.7, 0.5, 5, 2)
    held = {(int(i), 1): 0.0 for i in lower.boundary["bottom"]}
    moved = {(int(i), 1): -1e-6 for i in upper.boundary["top"]}
    held[(int(min(lower.boundary["bottom"], key=lambda i: lower.nodes[i, 0])), 0)] = 0.0
    moved[(int(min(upper.boundary["top"], key=lambda i: upper.nodes[i, 0])), 0)] = 0.0
    bodies = [ElasticBody2D(lower, youngs_modulus=1e6, poisson_ratio=0.3, prescribed_displacement=held),
              ElasticBody2D(upper, youngs_modulus=1e8, poisson_ratio=0.3, prescribed_displacement=moved)]
    return bodies, [ContactPair2D((1, "bottom"), (0, "top"))]


def test_a_stiff_flat_body_pressed_very_little_answers():
    """Moduli 1 : 100, a press of 1e-6 of the width: the contact conditions hold to 1e-14 of the pressure, but one unit in the
    last digit of the coordinates times the stiff body's modulus is 1e-7 of it, and until 2026-12-24 that floor refused the
    converged step. The reference is the small-strain solver."""
    bodies, pair = _stiff_flat_pair()
    step = solve_finite_strain_contact_2d([ContactLoadStep2D(bodies, pair)]).steps[0]
    small = C.solve_frictionless_contact_2d(bodies, pair, plane="strain")
    np.testing.assert_allclose(step.contact[0].contact_pressure, small.contact[0].contact_pressure, rtol=1e-4)
    assert max(step.residual_history[-1:]) <= 1e-10


def test_an_iteration_that_balances_the_forces_and_leaves_the_gap_is_refused(monkeypatch):
    """A fault: the Newton steps leave the gap as it is. The forces then balance to round-off and the steps
    vanish, so of the stop rule only the contact conditions can tell; without them the pressure comes out all wrong."""
    system, full = C._FiniteStrain2D.system, []

    def faulty(self, *args):
        matrix, rhs = system(self, *args)
        rhs = rhs.copy()
        rhs[len(self.free):] = 0.0
        full.append(self.full_round_off)
        return matrix, rhs
    monkeypatch.setattr(C._FiniteStrain2D, "system", faulty)
    monkeypatch.setattr(C, "MAX_ITERATIONS", 8)
    monkeypatch.setattr(C, "MAX_HALVINGS", 0)
    with pytest.raises(ContactConvergenceError, match="did not settle"):
        solve_finite_strain_contact_2d([ContactLoadStep2D(*_stiff_flat_pair())])
    assert full[-1]                                                     # it went through the rule for the full round-off too


def _turned_column(degrees, steps):
    """A column 1 x 3 (4 x 12 cells) clamped at its bottom, its top turned by ``degrees``, a wall pressed 0.05 into its side."""
    mesh, path = _block(0.0, 3.0, 4, 12), []
    for part in np.linspace(0.0, 1.0, steps + 1)[1:]:
        a = np.radians(degrees * part)
        turn = np.array([[np.cos(a) - 1, -np.sin(a)], [np.sin(a), np.cos(a) - 1]])
        held = {(int(i), d): 0.0 for i in mesh.boundary["bottom"] for d in (0, 1)}
        for i in mesh.boundary["top"]:
            held[(int(i), 0)], held[(int(i), 1)] = (float(v) for v in turn @ (mesh.nodes[i] - [0.5, 3.0]))
        wall = RigidSurface2D([[1.0, -9.0], [1.0, 20.0]], prescribed_displacement=[-0.05 * part, 0.0])
        body = ElasticBody2D(mesh, youngs_modulus=1e6, poisson_ratio=0.3, prescribed_displacement=held)
        path.append(ContactLoadStep2D([body], [ContactPair2D((0, "right"), wall)]))
    return path


def test_c3_a_halved_step_warns_and_is_listed():
    """Review C3: a large step can reach another equilibrium; a step that had to be halved raises
    ContactStepHalvingWarning and is listed in halved_steps. A column whose top is turned by 80 degrees in one step is
    halved once, and reaches the state that 10 steps reach. The plain blocks of C1 (14x6 / 10x4) pressed to a stretch of
    0.86 in 10 steps are not halved and nothing warns. Post hoc: the same pair (7x3 / 5x2) pressed to 0.7 in one step converges without halving to
    a tilted equilibrium, 55 % from the uniform one (a frictionless pair under 30 % compression can tilt); since
    the large-step check (registered before its results) the step is solved again in two sub-steps, the answers
    differ, and ContactStepEquilibriumWarning flags it (doubtful_steps); on 10 steps to 0.80 it is the uniform state.

    Post hoc, 2026-12-24: the stretches below were changed, the tolerance 1e-12 was not. The uniform state of these
    free-sided blocks becomes unstable (the lowest eigenvalue of the stiffness on the motions the contact allows turns
    negative), and past that point round-off decides which equilibrium is reached: with the Haswell and Zen kernels of
    OpenBLAS the path of the first pair left the uniform state at 0.80 and stopped at 0.75.

    | pair | stable at | unstable at | one step: first | second | now | 10 steps: first | second | now |
    |---|---|---|---|---|---|---|---|---|
    | 14x6 / 10x4 | 0.825 | 0.815 | 0.75, 2 halvings | 0.84, 1 halving | turned column, 1 halving | 0.75 | 0.82 | 0.86 |
    | 7x3 / 5x2 | 0.775 | 0.75 | 0.70, tilted | the same | the same | 0.70 | 0.78 | 0.80 |

    The second choice was changed on the same day after a review: 0.84 is not halved with the Sandybridge kernel (whether
    a free-sided block is halved at all depends on round-off), and 0.82 lies beside the point where stability is lost.
    The turned column is halved because its first attempt cannot keep J > 0; it is halved once at 75 and at 90 degrees too.
    """
    with pytest.warns(C.ContactStepHalvingWarning, match="run the path again with more load steps"):
        result = solve_finite_strain_contact_2d(_turned_column(80.0, 1))
    assert result.halved_steps == (0,) and result.steps[0].halvings == 1
    assert result.checked_steps == (0,) and result.doubtful_steps == ()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        slowly = solve_finite_strain_contact_2d(_turned_column(80.0, 10)).steps[-1]
    assert np.abs(result.steps[0].displacement[0] - slowly.displacement[0]).max() <= 1e-11
    with warnings.catch_warnings():
        warnings.simplefilter("error", C.ContactStepHalvingWarning)
        path, exact = zip(*(_plain_blocks(s, ((14, 6), (10, 4))) for s in np.linspace(1.0, 0.86, 11)[1:]))
        exact = exact[-1]
        result = solve_finite_strain_contact_2d(path)
    assert result.halved_steps == ()
    scale = max(np.abs(x).max() for x in exact)
    for u, x in zip(result.steps[-1].displacement, exact):
        assert np.abs(u - x).max() <= 1e-12 * scale
    tilted, exact = _plain_blocks(0.7, ((7, 3), (5, 2)))
    with pytest.warns(C.ContactStepEquilibriumWarning, match="may have reached another equilibrium"):
        result = solve_finite_strain_contact_2d([tilted])
    st = result.steps[0]
    scale = max(np.abs(x).max() for x in exact)
    assert st.halvings == 0 and max(np.abs(u - x).max() for u, x in zip(st.displacement, exact)) >= 0.3 * scale
    assert result.checked_steps == (0,) and result.doubtful_steps == (0,)
    path, exact = zip(*(_plain_blocks(s, ((7, 3), (5, 2))) for s in np.linspace(1.0, 0.80, 11)[1:]))
    exact = exact[-1]
    scale = max(np.abs(x).max() for x in exact)
    st = solve_finite_strain_contact_2d(path).steps[-1]
    assert max(np.abs(u - x).max() for u, x in zip(st.displacement, exact)) <= 1e-12 * scale


def test_c4_a_rigid_punch_with_walls_names_the_folding_segments():
    """Review C4: a rigid punch given with its vertical walls stops when the slave surface wraps a corner onto a
    wall; the error names the contact pair, the two rigid segments and the slave edge, and advises leaving the
    walls out."""
    m = rectangle_mesh(1.0, 0.5, 20, 10)
    fixed = {(int(i), c): 0.0 for i in m.boundary["bottom"] for c in (0, 1)}
    body = ElasticBody2D(m, youngs_modulus=1e6, poisson_ratio=0.3, prescribed_displacement=fixed)
    punch = [[0.31, 0.8], [0.31, 0.5], [0.69, 0.5], [0.69, 0.8]]
    steps = [ContactLoadStep2D([body], [ContactPair2D((0, "top"), RigidSurface2D(punch,
                                                                               prescribed_displacement=(0.0, -d)))])
             for d in np.linspace(0.0, 0.15, 16)[1:]]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", C.ContactStepHalvingWarning)
        with pytest.raises(ContactConvergenceError, match=r"contact pair 0: rigid segment \d \(polyline nodes \d and "
                                                          r"\d\) and rigid segment \d .* overlap in projection on the "
                                                          r"slave edge of nodes \d+ and \d+.*leave the walls"):
            solve_finite_strain_contact_2d(steps)


# -- Q2: the convergence rate

def _q2_tail(st):
    """Newton iterations after the sets stop changing and the line search takes full steps, and the observed orders
    log(r2/r1)/log(r1/r0) over the successive residual triples there that all lie above 1e3 x NEWTON_TOLERANCE."""
    r = np.array(st.residual_history, float)
    lengths, history = np.array(st.step_lengths), st.active_set_history
    t0 = len(r) - 1
    while t0 > 0 and history[t0 - 1] == history[-1] and lengths[t0 - 1] == 1.0:
        t0 -= 1
    tail = r[t0:]
    orders = [np.log(c / b) / np.log(b / a) for a, b, c in zip(tail, tail[1:], tail[2:])
              if np.isfinite(a) and min(a, b, c) > 1e3 * C.NEWTON_TOLERANCE]
    return len(r) - 1 - t0, orders


@pytest.mark.filterwarnings("ignore::galerkin.contact2d.ContactStepEquilibriumWarning")  # P_s's one-step press
@pytest.mark.parametrize("case", ["P_f", "R1", "P_s", "CM", "Hertz"])
def test_q2_full_steps_reach_the_tolerance_within_six_iterations(case):
    """Q2: once the sets stop changing and the line search takes full steps, the residual reaches the tolerance in
    <= 6 iterations, in every step of these runs (met); and the observed order over residual triples above 1e3 x the
    tolerance is >= 1.8 on P_f (smallest 2.21), CM (3.98) and Hertz (2.77) (met there). Registered, not met on R1
    with friction: in its rotation steps the full-step tail stalls (1.40e-4, 1.42e-4, then 1.2e-9), observed
    orders -979 and -30; P_s has no such triple. (Before the Newton solves were refined, P_f, CM and Hertz gave
    1.66 to 1.78.)"""
    runs = {"P_f": lambda: solve_finite_strain_contact_2d([pf_step(s) for s in np.linspace(1.0, 0.6, 11)[1:]]),
            "R1": lambda: solve_finite_strain_frictional_contact_2d(r1_steps()[0], friction_coefficient=MU),
            "P_s": lambda: solve_finite_strain_frictional_contact_2d(ps_steps()[0], friction_coefficient=MU),
            "CM": lambda: solve_finite_strain_frictional_contact_2d(cm_steps(1.0), friction_coefficient=MU),
            "Hertz": lambda: solve_finite_strain_contact_2d(hertz_steps(1.0))}
    for st in runs[case]().steps:
        iterations, orders = _q2_tail(st)
        assert iterations <= 6
        assert st.residual_history[-1] <= C.NEWTON_TOLERANCE or st.stopped_at_floor
        if case in ("P_f", "CM", "Hertz"):
            assert all(o >= 1.8 for o in orders), orders


def test_q2_post_hoc_order_without_end_crossings():
    """Q2, post hoc: P_f's pair with the lower block 1.3 wide (the slave footprint inside the master, no end
    crossing), pressed by 0.3 in 10 steps: every residual triple above 1e3 x the tolerance has order >= 1.8, and the
    full-step tail is <= 6 iterations."""
    m = rectangle_mesh(1.3, 0.5, 7, 3)
    lower = Mesh(m.nodes + np.array([-0.15, 0.0]), m.triangles, m.boundary, m.boundary_edges)
    upper = _block(0.5, 0.5, 4, 3)

    def step(d):
        fl = {(int(i), 1): 0.0 for i in lower.boundary["bottom"]}
        fu = {(int(i), 1): -d for i in upper.boundary["top"]}
        for fixed, mesh in ((fl, lower), (fu, upper)):
            for tag in ("left", "right"):
                fixed.update({(int(i), 0): 0.0 for i in mesh.boundary[tag]})
        bodies = [ElasticBody2D(lower, youngs_modulus=1e6, poisson_ratio=0.3, prescribed_displacement=fl),
                  ElasticBody2D(upper, youngs_modulus=3e6, poisson_ratio=0.45, prescribed_displacement=fu)]
        return ContactLoadStep2D(bodies, [ContactPair2D((1, "bottom"), (0, "top"))])

    result = solve_finite_strain_contact_2d([step(d) for d in np.linspace(0.0, 0.3, 11)[1:]])
    count = 0
    for st in result.steps:
        check_step(st)
        iterations, orders = _q2_tail(st)
        assert iterations <= 6
        assert all(o >= 1.8 for o in orders), orders
        count += len(orders)
    assert count >= 10
