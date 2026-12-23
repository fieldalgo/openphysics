# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.contact2d finite strain: the plane-strain Neo-Hookean bulk, the current-configuration segment-pair
geometry and the finite-strain contact solvers, against the pre-registered criteria (registration and amendment 1
of the finite-strain 2D contact piece).

Bulk: B1 (uniform stretch and simple shear, P exact to 1e-10), Q0 for P and dP/dF (central differences at 50
seeded F with J in [0.3, 3]). B2 as registered (one-cell-thick Kuhn extrusion against hyperelasticity3d, 1e-9) is
not met by design: a Kuhn split is not mirror symmetric through the thickness, so the 3D discrete solution of a
non-uniform state differs between the two layers (1.7e-2 relative on the block below). The post hoc checks here are
the exact identities that do hold: the 3D internal force and tangent of the lifted 2D field, summed through the
thickness, are the depth times the 2D ones; and a uniform state agrees to 1e-9.
"""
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
