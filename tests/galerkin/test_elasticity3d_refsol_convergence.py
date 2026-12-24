"""galerkin.solve_elasticity_3d against refsol.elasticity3d's Kelvin and Boussinesq fields: patch tests and
mesh convergence of P1 and ten-node P2 tetrahedra on box_mesh cubes.

Registered before any result (the registration text is kept outside the repository): Dirichlet data from the exact
field on every boundary node, E = 1, nu = 0.3, no body force. Gates on the last pair of each ladder: P1 L2 order >= 1.8,
H1 >= 0.9; P2 L2 >= 2.7, H1 >= 1.8. Necessary conditions: patch tests (1e-12), an algebraic floor from the test's own
direct solve of the same discrete system (<= 1e-3 of the error, else "not evaluable"), a quadrature check at the
finest level (6 x 6 x 6 against 5 x 5 x 5, <= 1e-3, else "not evaluable"). Each level runs in its own spawned
process so that its peak RSS is its own; P2 n = 16 runs under RLIMIT_AS = 12 GiB.

Only the public API is used: box_mesh, QuadraticMesh3D.from_mesh and solve_elasticity_3d; errors come from the
nodal displacements with the test's own shape functions.

Residual: the registered item "residual_force <= 1e-9 x max reaction_force" cannot be judged as written (on the
prescribed components the residual equals the reaction, so the ratio is 1). The assertion here uses the free
components only, a definition made after the results; it is not counted as meeting the registration.

"Not evaluable" (floor or quadrature change above 1e-3) is an assertion failure, not a skip. P2 n = 16 ran within
RLIMIT_AS = 12 GiB (peak RSS about 6.5 GB on the measuring machine), so no level is left out.
"""
from __future__ import annotations

import time

import numpy as np
import pytest
import scipy.sparse as sp
from scipy.sparse.linalg import cg, splu

from galerkin import QuadraticMesh3D, box_mesh
from galerkin.elasticity3d import solve_elasticity_3d
from refsol import elasticity3d as e3
from process_memory import limit_address_space, peak_rss_bytes, spawn_call

E, NU = 1.0, 0.3
MU, LAM = E / (2 * (1 + NU)), E * NU / ((1 + NU) * (1 - 2 * NU))
F_K, X0_K = (0.3, -0.7, 1.1), (-1.0, -1.0, -1.0)
P_B, SHIFT_B = 1.7, np.array([0.5, -0.5, 0.5])
A_PATCH = np.array([[0.3, -0.7, 0.2], [0.5, 0.1, -0.4], [-0.6, 0.8, 0.9]])
B_PATCH = np.array([0.1, -0.2, 0.3])
EDGES_LOCAL = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))


# ---- exact fields -----------------------------------------------------------------------------------------------

def exact(case, x):
    """(u (N, 3), grad u (N, 3, 3)) of the case at points x (N, 3)."""
    if case == "K1":
        f = e3.kelvin_point_force(x, youngs_modulus=E, poisson_ratio=NU, force=F_K, position=X0_K)
        return f.displacement, f.displacement_gradient
    if case == "B1":
        f = e3.boussinesq_point_load(x + SHIFT_B, youngs_modulus=E, poisson_ratio=NU, force=P_B)
        return f.displacement, f.displacement_gradient
    if case == "patch1":
        return x @ A_PATCH.T + B_PATCH, np.broadcast_to(A_PATCH, (len(x), 3, 3)).copy()
    if case == "patch2":
        X, Y, Z = x.T
        u = np.column_stack([Y * Z, X * Z, X * Y])
        g = np.zeros((len(x), 3, 3))
        g[:, 0, 1], g[:, 0, 2] = Z, Y
        g[:, 1, 0], g[:, 1, 2] = Z, X
        g[:, 2, 0], g[:, 2, 1] = Y, X
        return u, g
    raise ValueError(case)


# ---- meshes and quadrature --------------------------------------------------------------------------------------

def tet_rule(n):
    g, w = np.polynomial.legendre.leggauss(n)
    a, wa = (g + 1) / 2, w / 2
    A, B, C = np.meshgrid(a, a, a, indexing="ij")
    WA, WB, WC = np.meshgrid(wa, wa, wa, indexing="ij")
    x, y, z = A.ravel(), ((1 - A) * B).ravel(), ((1 - A) * (1 - B) * C).ravel()
    w = (WA * WB * WC * (1 - A) ** 2 * (1 - B)).ravel()
    lam = np.column_stack([1 - x - y - z, x, y, z])                    # (q, 4)
    return lam, w


def build(order, n):
    """(mesh for the engine, nodes (N, 3), element node ids (T, 4 or 10) in the test's local order, boundary ids)."""
    lin = box_mesh(1.0, 1.0, 1.0, n, n, n)
    tets = np.asarray(lin.tets, dtype=np.int64)
    if order == 1:
        nodes = np.asarray(lin.nodes, float)
        bnd = np.unique(np.concatenate([np.asarray(v, dtype=np.int64) for v in lin.boundary.values()]))
        return lin, nodes, tets, bnd
    quad = QuadraticMesh3D.from_mesh(lin)
    nodes = np.asarray(quad.nodes, float)
    edge_id = {(int(a), int(b)): k for k, (a, b) in enumerate(np.asarray(quad.edges))}
    nv = len(lin.nodes)
    elem = np.zeros((len(tets), 10), dtype=np.int64)
    elem[:, :4] = tets
    for k, (i, j) in enumerate(EDGES_LOCAL):
        a, b = np.minimum(tets[:, i], tets[:, j]), np.maximum(tets[:, i], tets[:, j])
        elem[:, 4 + k] = [nv + edge_id[(int(p), int(q))] for p, q in zip(a, b)]
    # the midpoint ids must sit at the edge midpoints (checks the numbering read from quad.edges)
    for k, (i, j) in enumerate(EDGES_LOCAL):
        mid = (nodes[elem[:, i]] + nodes[elem[:, j]]) / 2
        assert np.max(np.abs(nodes[elem[:, 4 + k]] - mid)) <= 1e-15
    bnd = np.unique(np.concatenate([np.asarray(v, dtype=np.int64) for v in quad.boundary.values()]))
    return quad, nodes, elem, bnd


def shape(order, lam):
    """Values (q, k) and barycentric derivatives (q, k, 4) of the P1 or P2 shape functions."""
    q = len(lam)
    if order == 1:
        return lam.copy(), np.broadcast_to(np.eye(4), (q, 4, 4)).copy()
    vals = [lam[:, i] * (2 * lam[:, i] - 1) for i in range(4)] + [4 * lam[:, i] * lam[:, j] for i, j in EDGES_LOCAL]
    d = np.zeros((q, 10, 4))
    for i in range(4):
        d[:, i, i] = 4 * lam[:, i] - 1
    for k, (i, j) in enumerate(EDGES_LOCAL):
        d[:, 4 + k, i] = 4 * lam[:, j]
        d[:, 4 + k, j] = 4 * lam[:, i]
    return np.column_stack(vals), d


def geometry(nodes, elem):
    """Physical gradients of the barycentric coordinates (T, 4, 3) and volumes (T,)."""
    X = nodes[elem[:, :4]]                                              # (T, 4, 3)
    J = np.stack([X[:, 1] - X[:, 0], X[:, 2] - X[:, 0], X[:, 3] - X[:, 0]], axis=2)   # columns
    det = np.linalg.det(J)
    Jinv = np.linalg.inv(J)                                             # rows: grad of lambda_1..3
    g = np.zeros((len(elem), 4, 3))
    g[:, 1:, :] = Jinv
    g[:, 0, :] = -Jinv.sum(axis=1)
    return g, np.abs(det) / 6


CHUNK = 8192
#: tetrahedra at a time where fields are evaluated at the points of a rule: the arrays stay in the processor's cache
POINTS_CHUNK = 256
#: up to this many free unknowns the discrete system is solved directly; above, only its difference from the engine's answer
DIRECT_UNKNOWNS = 20_000


def field_at_points(phi, dphi, glam, nodal):
    """Values (t, q, 3) and gradients (t, q, 3, 3), component first, of the nodal values (t, k, 3) at the points of a rule."""
    t, (q, k, _four) = len(nodal), dphi.shape
    by_node = nodal.swapaxes(1, 2)                                      # (t, 3, k)
    barycentric = by_node @ dphi.swapaxes(0, 1).reshape(k, 4 * q)       # (t, 3, q * 4)
    gradient = barycentric.reshape(t, 3 * q, 4) @ glam
    return (by_node @ phi.T).swapaxes(1, 2), gradient.reshape(t, 3, q, 3).swapaxes(1, 2)


def errors(order, nodes, elem, uh, case, n_rule=5):
    """L2 and H1-seminorm norms of u_h - u (and of u) over the mesh, in chunks of tetrahedra."""
    lam, w = tet_rule(n_rule)
    phi, dphi = shape(order, lam)
    acc = np.zeros(4)
    for s0 in range(0, len(elem), POINTS_CHUNK):
        el = elem[s0:s0 + POINTS_CHUNK]
        glam, vol = geometry(nodes, el)
        xq = lam @ nodes[el[:, :4]]
        ue, ge = exact(case, xq.reshape(-1, 3))
        ue, ge = ue.reshape(len(el), len(w), 3), ge.reshape(len(el), len(w), 3, 3)
        uq, gq = field_at_points(phi, dphi, glam, uh[el])
        wt = 6 * vol[:, None] * w[None, :]
        acc += [np.sum(wt * np.sum((uq - ue) ** 2, axis=2)), np.sum(wt * np.sum((gq - ge) ** 2, axis=(2, 3))),
                np.sum(wt * np.sum(ue ** 2, axis=2)), np.sum(wt * np.sum(ge ** 2, axis=(2, 3)))]
    l2, h1, l2u, h1u = np.sqrt(acc)
    return dict(l2=float(l2), h1=float(h1), l2u=float(l2u), h1u=float(h1u))


def norms_of(order, nodes, elem, d):
    """L2 and H1 seminorm of the discrete field d (N, 3), in chunks of tetrahedra."""
    lam, w = tet_rule(5)
    phi, dphi = shape(order, lam)
    acc = np.zeros(2)
    for s0 in range(0, len(elem), POINTS_CHUNK):
        el = elem[s0:s0 + POINTS_CHUNK]
        glam, vol = geometry(nodes, el)
        uq, gq = field_at_points(phi, dphi, glam, d[el])
        wt = 6 * vol[:, None] * w[None, :]
        acc += [np.sum(wt * np.sum(uq ** 2, axis=2)), np.sum(wt * np.sum(gq ** 2, axis=(2, 3)))]
    return float(np.sqrt(acc[0])), float(np.sqrt(acc[1]))


def stiffness(order, nodes, elem):
    """The test's own assembly of the same discrete system: isotropic stiffness, exact for P1/P2 with the 5^3 rule."""
    lam, w = tet_rule(5 if order == 2 else 2)
    _, dphi = shape(order, lam)
    glam, vol = geometry(nodes, elem)
    k = elem.shape[1]
    N = 3 * len(nodes)
    K = sp.csr_matrix((N, N))
    for s0 in range(0, len(elem), CHUNK):
        el, gl, vo = elem[s0:s0 + CHUNK], glam[s0:s0 + CHUNK], vol[s0:s0 + CHUNK]
        # int ga_i gb_j over a tetrahedron: a constant matrix of the reference element between the barycentric gradients
        reference = np.einsum("q,qal,qbm->albm", 6 * w, dphi, dphi)
        ga_gb = np.einsum("tli,albm,tmj->taibj", vo[:, None, None] * gl, reference, gl, optimize=True)
        gg = np.trace(ga_gb, axis1=2, axis2=4)
        # K[(a,i),(b,j)] = mu (delta_ij ga.gb + ga_j gb_i) + lambda ga_i gb_j
        Ke = MU * (np.einsum("tab,ij->taibj", gg, np.eye(3)) + np.swapaxes(ga_gb, 2, 4)) + LAM * ga_gb
        Ke = Ke.reshape(len(el), 3 * k, 3 * k)
        dof = (3 * el[:, :, None] + np.arange(3)[None, None, :]).reshape(len(el), 3 * k)
        rows = np.repeat(dof, 3 * k, axis=1).ravel()
        cols = np.tile(dof, (1, 3 * k)).ravel()
        K = K + sp.csr_matrix((Ke.ravel(), (rows, cols)), shape=(N, N))
    return K


def off_the_discrete_solution(K, load, fixed_nodes, uh):
    """``uh`` less the solution of the test's own system ``K u = load`` with the values of ``uh`` at ``fixed_nodes``.

    A small system is solved directly. For a large one the difference e itself is solved for, ``K e = K uh - load`` on the free
    unknowns, by conjugate gradients from zero to 1e-8 of that right side: the same e without a factorization, which took over
    nine tenths of the finest levels. ``test_the_two_ways_to_the_difference_agree`` compares both."""
    N = K.shape[0]
    free = np.setdiff1d(np.arange(N), (3 * fixed_nodes[:, None] + np.arange(3)[None, :]).ravel())
    uh, e = uh.ravel(), np.zeros(N)
    inner = K[free][:, free]
    if len(free) <= DIRECT_UNKNOWNS:
        held = uh.copy()
        held[free] = 0.0
        e[free] = uh[free] - splu(inner.tocsc()).solve((load.ravel() - K @ held)[free])
    else:
        e[free], info = cg(inner, (K @ uh - load.ravel())[free], rtol=1e-8, atol=0.0, maxiter=5000, M=sp.diags(1 / inner.diagonal()))
        assert info == 0, "the difference from the discrete solution was not found"
    return e.reshape(-1, 3)


def run_level(case, order, n, floor=False, quad_check=False):
    """One level: engine solve, errors, optional floor and quadrature check; returns a dict (run in a child)."""
    t0 = time.perf_counter()
    mesh, nodes, elem, bnd = build(order, n)
    ue, _ = exact(case, nodes)
    presc = {(int(v), c): float(ue[v, c]) for v in bnd for c in range(3)}
    res = solve_elasticity_3d(mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=presc)
    t_solve = time.perf_counter() - t0
    uh = np.asarray(res.displacement, float)
    out = dict(case=case, order=order, n=n, nodes=len(nodes), free=3 * (len(nodes) - len(bnd)), solve_s=t_solve,
               boundary_exact=bool(np.array_equal(uh[bnd], ue[bnd])))
    out.update(errors(order, nodes, elem, uh, case))
    out["max_nodal"] = float(np.max(np.abs(uh - ue)))
    out["max_u"] = float(np.max(np.abs(ue)))
    rf, rr = np.asarray(res.residual_force), np.asarray(res.reaction_force)
    # residual = internal - applied force; on prescribed components it equals the reaction, so the gate looks at the
    # free components (the interior nodes here) only
    interior = np.setdiff1d(np.arange(len(nodes)), bnd)
    out["residual_over_reaction"] = float(np.max(np.abs(rf[interior])) / max(np.max(np.abs(rr)), 1e-300)) \
        if len(interior) else 0.0
    if quad_check:
        e6 = errors(order, nodes, elem, uh, case, n_rule=6)
        out["quad_l2"], out["quad_h1"] = e6["l2"], e6["h1"]
    if floor:
        difference = off_the_discrete_solution(stiffness(order, nodes, elem), np.zeros_like(uh), bnd, uh)
        out["floor_l2"], out["floor_h1"] = norms_of(order, nodes, elem, difference)
    out["peak_rss_mb"] = peak_rss_bytes() / 2 ** 20
    out["wall_s"] = time.perf_counter() - t0
    return out


def _child(args, limit, conn):
    try:
        if limit:
            limit_address_space(limit)
        conn.send(("ok", run_level(*args)))
    except BaseException as exc:                                       # noqa: BLE001 - reported, not hidden
        conn.send(("error", f"{type(exc).__name__}: {exc}"))


def in_child(case, order, n, floor=False, quad_check=False, limit=None):
    msg, exitcode = spawn_call(_child, ((case, order, n, floor, quad_check), limit))
    if msg[0] != "ok":
        return dict(case=case, order=order, n=n, not_run=msg[1], exitcode=exitcode)
    return msg[1]


# ---- patch tests (necessary condition, before any convergence result) ---------------------------------------------

@pytest.mark.parametrize("order, case", [(1, "patch1"), (2, "patch2")])
@pytest.mark.parametrize("n", [2, 4])
def test_patch(order, case, n):
    r = run_level(case, order, n)
    print(f"\npatch P{order} n={n}: max nodal {r['max_nodal']:.3e} (max |u| {r['max_u']:.3e}), "
          f"L2 {r['l2']:.3e} (||u|| {r['l2u']:.3e})")
    assert r["max_nodal"] <= 1e-12 * r["max_u"]
    assert r["l2"] <= 1e-12 * r["l2u"]


@pytest.mark.parametrize("order, n", [(1, 8), (2, 4)])
def test_the_two_ways_to_the_difference_agree(order, n, monkeypatch):
    """An engine answer of a stiffness 1e-4 off (Poisson's ratio): the direct solve and conjugate gradients find one difference."""
    import test_elasticity3d_refsol_convergence as here
    mesh, nodes, elem, bnd = build(order, n)
    ue, _ = exact("K1", nodes)
    held = {(int(v), c): float(ue[v, c]) for v in bnd for c in range(3)}
    uh = np.asarray(solve_elasticity_3d(mesh, youngs_modulus=E, poisson_ratio=NU * (1 + 1e-4), prescribed_displacement=held).displacement)
    found = []
    for limit in (10 ** 9, 0):
        monkeypatch.setattr(here, "DIRECT_UNKNOWNS", limit)
        found.append(here.off_the_discrete_solution(stiffness(order, nodes, elem), np.zeros_like(uh), bnd, uh))
    size = np.max(np.abs(found[0]))
    assert size > 1e-7 * np.max(np.abs(ue)) and np.max(np.abs(found[0] - found[1])) <= 1e-5 * size


# ---- convergence ------------------------------------------------------------------------------------------------

GATES = {1: (1.8, 0.9), 2: (2.7, 1.8)}
DEFAULT = {1: (4, 8, 16), 2: (2, 4, 8)}
SLOW = {1: 32, 2: 16}
FLOOR_FROM = {1: 16, 2: 8}
RLIMIT_P2_16 = 12 * 1024 ** 3


def _levels(case, order, ns, limit=None):
    out = []
    for k, n in enumerate(ns):
        r = in_child(case, order, n, floor=n >= FLOOR_FROM[order], quad_check=(k == len(ns) - 1),
                     limit=limit if n == SLOW[order] else None)
        print(f"\n{case} P{order} n={n}: " + ", ".join(f"{k2}={v:.6e}" if isinstance(v, float) else f"{k2}={v}"
                                                      for k2, v in r.items() if k2 not in ("case", "order", "n")))
        out.append(r)
    return out


def _judge(order, a, b):
    """Gate the pair (a coarse, b fine) and return the observed orders. "Not evaluable" (registered: a floor above
    1e-3 of the error, or a quadrature change above 1e-3) is not a pass, so it fails here as an assertion."""
    for r in (a, b):
        assert "not_run" not in r, r
        assert r["boundary_exact"]
        # post-result definition: the free-component residual; the registered item (residual over all components)
        # cannot be judged because the residual equals the reaction on prescribed components
        assert r["residual_over_reaction"] <= 1e-9
        if "floor_l2" in r:
            assert r["floor_l2"] <= 1e-3 * r["l2"] and r["floor_h1"] <= 1e-3 * r["h1"], \
                f"not evaluable: algebraic floor {r['floor_l2']:.3e}/{r['floor_h1']:.3e} at n={r['n']}"
    if "quad_l2" in b:
        assert abs(b["quad_l2"] / b["l2"] - 1) <= 1e-3 and abs(b["quad_h1"] / b["h1"] - 1) <= 1e-3, \
            f"not evaluable: quadrature change at n={b['n']}"
    p_l2 = np.log2(a["l2"] / b["l2"])
    p_h1 = np.log2(a["h1"] / b["h1"])
    print(f"\norders P{order} {a['n']}->{b['n']}: L2 {p_l2:.4f}, H1 {p_h1:.4f}")
    return p_l2, p_h1


@pytest.mark.parametrize("case", ["K1", "B1"])
@pytest.mark.parametrize("order", [1, 2])
def test_convergence_default(case, order):
    rows = _levels(case, order, DEFAULT[order])
    p_l2, p_h1 = _judge(order, rows[-2], rows[-1])
    assert p_l2 >= GATES[order][0] and p_h1 >= GATES[order][1]


@pytest.mark.slow
@pytest.mark.parametrize("case", ["K1", "B1"])
@pytest.mark.parametrize("order", [1, 2])
def test_convergence_slow(case, order):
    prev = DEFAULT[order][-1]
    rows = _levels(case, order, (prev, SLOW[order]), limit=RLIMIT_P2_16 if order == 2 else None)
    p_l2, p_h1 = _judge(order, rows[-2], rows[-1])
    assert p_l2 >= GATES[order][0] and p_h1 >= GATES[order][1]
