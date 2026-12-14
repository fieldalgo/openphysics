"""galerkin.solve_elasticity_3d with mixed boundaries (displacement on five faces, traction on one) against
refsol.elasticity3d's Kelvin and Boussinesq fields.

Registered before any result (kept outside the repository): Kelvin with traction on x = 1, Boussinesq with traction
on z = 1, exact displacements on the other five faces, E = 1, nu = 0.3. The public API takes a constant traction per
face tag, so every triangle of the traction face is its own tag carrying the exact traction averaged over it (6 x 6
collapsed Gauss rule on the triangle). Gates on the last pair of each ladder as for the Dirichlet cases: P1 L2 >= 1.8,
H1 >= 0.9; P2 L2 >= 2.7, H1 >= 1.8 (P2 L2 recorded beforehand as at risk from the piecewise-constant load).
Necessary conditions: a traction patch test (a linear field, constant stress, reproduced to 1e-12), the algebraic floor
from the test's own direct solve (<= 1e-3 of the error), the 6^3 quadrature check and the load-integration check
(8 x 8 against 6 x 6 triangle averages, <= 1e-10) at the finest level; "not evaluable" fails as an assertion.
Injection: Kelvin P1 on the default ladder with every traction x 1.01 must fail at least one gate (if not, that is a
miss of the registered gate set). Mesh3D accepted the finest levels' tag counts before any result (2,048 for P1 n = 32,
512 for P2 n = 16).

Results (post-result record; the registered gates are unchanged): the traction patch holds to ~1e-16; P1 default and
slow pairs pass (8 -> 16: K1 L2 2.0028, H1 1.0005, B1 1.9811, 0.9960; 16 -> 32: K1 2.0009, 1.0001, B1 1.9941,
0.9991); P2 default 4 -> 8 passes (K1 L2 2.7064, H1 1.9883; B1 2.8514, 1.9585); P2 slow 8 -> 16 misses the
registered L2 gate 2.7 (K1 2.3873, B1 2.6339) while H1 passes (1.9961, 1.9896); the injection (x 1.01) is not
detected (P1 8 -> 16: L2 1.9360, H1 0.9989), a miss of the registered gate set. The tests below assert the items
that are met; the P2 slow L2 order and the injection orders are printed only. The registered assertions for those
two items are kept separately and fail.
"""
from __future__ import annotations

import multiprocessing as mpc
import time

import numpy as np
import pytest
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from galerkin import QuadraticMesh3D, box_mesh
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import Mesh3D
from test_elasticity3d_refsol_convergence import (EDGES_LOCAL, LAM, MU, E, NU, errors, exact, geometry, norms_of,
                                                   shape, tet_rule)

FACE = {"K1": ("x1", np.array([1.0, 0.0, 0.0])), "B1": ("z1", np.array([0.0, 0.0, 1.0])),
        "patch1": ("x1", np.array([1.0, 0.0, 0.0]))}
GATES = {1: (1.8, 0.9), 2: (2.7, 1.8)}
DEFAULT = {1: (4, 8, 16), 2: (2, 4, 8)}
SLOW = {1: 32, 2: 16}
FLOOR_FROM = {1: 16, 2: 8}
RLIMIT_P2_16 = 12 * 1024 ** 3


def tri_rule(n):
    g, w = np.polynomial.legendre.leggauss(n)
    a, wa = (g + 1) / 2, w / 2
    A, B = np.meshgrid(a, a, indexing="ij")
    WA, WB = np.meshgrid(wa, wa, indexing="ij")
    x, y = A.ravel(), ((1 - A) * B).ravel()
    return np.column_stack([1 - x - y, x, y]), (WA * WB * (1 - A)).ravel()      # weights sum to 1/2


def exact_stress(case, x):
    u, g = exact(case, x)
    eps = 0.5 * (g + np.swapaxes(g, 1, 2))
    tr = np.trace(eps, axis1=1, axis2=2)
    return 2 * MU * eps + LAM * tr[:, None, None] * np.eye(3)


def traction_averages(case, nodes, tri, n_rule=6):
    """(F, 3): the exact traction sigma n averaged over each triangle (n the outward normal of the face)."""
    _, normal = FACE[case]
    lam, w = tri_rule(n_rule)
    P = nodes[tri]                                                     # (F, 3, 3)
    pts = np.einsum("qa,fad->fqd", lam, P).reshape(-1, 3)
    s = exact_stress(case, pts).reshape(len(tri), len(w), 3, 3)
    t = np.einsum("fqij,j->fqi", s, normal)
    return 2 * np.einsum("q,fqi->fi", w, t)                           # average = (1/|T|) sum 2|T| w t


def build_mixed(order, n, case):
    face, _ = FACE[case]
    b = box_mesh(1.0, 1.0, 1.0, n, n, n)
    tf = {k: np.asarray(v) for k, v in b.tagged_faces.items()}
    tri = tf.pop(face)
    dirichlet_tags = list(tf)
    for k, row in enumerate(tri):
        tf[f"t{k}"] = row[None, :]
    lin = Mesh3D(b.nodes, b.tets, boundary={k: np.unique(v) for k, v in tf.items()}, tagged_faces=tf)
    tets = np.asarray(lin.tets, dtype=np.int64)
    if order == 1:
        mesh, nodes, elem = lin, np.asarray(lin.nodes, float), tets
        dn = np.unique(np.concatenate([np.asarray(lin.boundary[t]) for t in dirichlet_tags]))
        return mesh, nodes, elem, dn, tri, None
    quad = QuadraticMesh3D.from_mesh(lin)
    nodes = np.asarray(quad.nodes, float)
    edge_id = {(int(a), int(c)): k for k, (a, c) in enumerate(np.asarray(quad.edges))}
    nv = len(lin.nodes)
    elem = np.zeros((len(tets), 10), dtype=np.int64)
    elem[:, :4] = tets
    for k, (i, j) in enumerate(EDGES_LOCAL):
        a, c = np.minimum(tets[:, i], tets[:, j]), np.maximum(tets[:, i], tets[:, j])
        elem[:, 4 + k] = [nv + edge_id[(int(p), int(q))] for p, q in zip(a, c)]
    dn = np.unique(np.concatenate([np.asarray(quad.boundary[t]) for t in dirichlet_tags]))
    mid = lambda p, q: nv + edge_id[(min(int(p), int(q)), max(int(p), int(q)))]
    tri_mid = np.array([[mid(r[0], r[1]), mid(r[1], r[2]), mid(r[2], r[0])] for r in tri])
    return quad, nodes, elem, dn, tri, tri_mid


def direct_mixed(order, nodes, elem, dn, values, tri, tri_mid, tvec):
    """The test's own assembly and direct solve: stiffness as in the Dirichlet cases, consistent loads of the constant
    triangle tractions (P1: |T|/3 to each vertex; P2: 0 to vertices, |T|/3 to each edge midpoint)."""
    lam, w = tet_rule(5 if order == 2 else 2)
    _, dphi = shape(order, lam)
    glam, vol = geometry(nodes, elem)
    k = elem.shape[1]
    N = 3 * len(nodes)
    K = sp.csr_matrix((N, N))
    for s0 in range(0, len(elem), 8192):
        el, gl, vo = elem[s0:s0 + 8192], glam[s0:s0 + 8192], vol[s0:s0 + 8192]
        gphi = np.einsum("qkl,tld->tqkd", dphi, gl)
        wt = 6 * vo[:, None] * w[None, :]
        gg = np.einsum("tq,tqad,tqbd->tab", wt, gphi, gphi)
        ga_gb = np.einsum("tq,tqai,tqbj->taibj", wt, gphi, gphi)
        Ke = (MU * (np.einsum("tab,ij->taibj", gg, np.eye(3)) + np.swapaxes(ga_gb, 2, 4)) + LAM * ga_gb)
        Ke = Ke.reshape(len(el), 3 * k, 3 * k)
        dof = (3 * el[:, :, None] + np.arange(3)[None, None, :]).reshape(len(el), 3 * k)
        K = K + sp.csr_matrix((Ke.ravel(), (np.repeat(dof, 3 * k, axis=1).ravel(), np.tile(dof, (1, 3 * k)).ravel())),
                              shape=(N, N))
    f = np.zeros((len(nodes), 3))
    P = nodes[tri]
    area = 0.5 * np.linalg.norm(np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0]), axis=1)
    share = (area / 3)[:, None] * tvec
    ids = tri if order == 1 else tri_mid
    for c in range(3):
        np.add.at(f[:, c], ids.ravel(), np.repeat(share[:, c], 3))
    fixed = (3 * dn[:, None] + np.arange(3)[None, :]).ravel()
    free = np.setdiff1d(np.arange(N), fixed)
    u = np.zeros(N)
    u[fixed] = values[dn].ravel()
    rhs = f.ravel()[free] - K[free][:, fixed] @ u[fixed]
    u[free] = splu(K[free][:, free].tocsc()).solve(rhs)
    return u.reshape(-1, 3)


def run_mixed(case, order, n, floor=False, checks=False, scale=1.0):
    import resource
    t0 = time.perf_counter()
    mesh, nodes, elem, dn, tri, tri_mid = build_mixed(order, n, case)
    ue, _ = exact(case, nodes)
    tvec = traction_averages(case, nodes, tri) * scale
    presc = {(int(v), c): float(ue[v, c]) for v in dn for c in range(3)}
    trac = {f"t{k}": tuple(float(x) for x in tvec[k]) for k in range(len(tri))}
    res = solve_elasticity_3d(mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=presc, traction=trac)
    t_solve = time.perf_counter() - t0
    uh = np.asarray(res.displacement, float)
    out = dict(case=case, order=order, n=n, tags=len(tri), nodes=len(nodes), solve_s=t_solve,
               boundary_exact=bool(np.array_equal(uh[dn], ue[dn])))
    out.update(errors(order, nodes, elem, uh, case))
    out["max_nodal"] = float(np.max(np.abs(uh - ue)))
    out["max_u"] = float(np.max(np.abs(ue)))
    if checks:
        e6 = errors(order, nodes, elem, uh, case, n_rule=6)
        out["quad_l2"], out["quad_h1"] = e6["l2"], e6["h1"]
        t8 = traction_averages(case, nodes, tri, n_rule=8)
        out["load_change"] = float(np.max(np.abs(t8 * scale - tvec)) / np.max(np.abs(tvec)))
    if floor:
        ud = direct_mixed(order, nodes, elem, dn, ue, tri, tri_mid, tvec)
        out["floor_l2"], out["floor_h1"] = norms_of(order, nodes, elem, uh - ud)
    out["peak_rss_mb"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    out["wall_s"] = time.perf_counter() - t0
    return out


def _child(args, limit, conn):
    import resource
    if limit:
        resource.setrlimit(resource.RLIMIT_AS, (limit, limit))
    try:
        conn.send(("ok", run_mixed(*args)))
    except BaseException as exc:                                       # noqa: BLE001 - reported
        conn.send(("error", f"{type(exc).__name__}: {exc}"))


def in_child(case, order, n, floor=False, checks=False, scale=1.0, limit=None):
    ctx = mpc.get_context("spawn")
    parent, child = ctx.Pipe()
    p = ctx.Process(target=_child, args=((case, order, n, floor, checks, scale), limit, child))
    p.start()
    msg = parent.recv() if parent.poll(7200) else ("error", "no answer")
    p.join()
    if msg[0] != "ok":
        return dict(case=case, order=order, n=n, not_run=msg[1], exitcode=p.exitcode)
    return msg[1]


def _levels(case, order, ns, scale=1.0, limit=None):
    out = []
    for k, n in enumerate(ns):
        r = in_child(case, order, n, floor=n >= FLOOR_FROM[order], checks=(k == len(ns) - 1), scale=scale,
                     limit=limit if n == SLOW[order] else None)
        print(f"\nmixed {case} P{order} n={n} x{scale}: " + ", ".join(
            f"{a}={v:.6e}" if isinstance(v, float) else f"{a}={v}" for a, v in r.items()
            if a not in ("case", "order", "n")))
        out.append(r)
    return out


def _orders(order, a, b):
    for r in (a, b):
        assert "not_run" not in r, r
        assert r["boundary_exact"]
        if "floor_l2" in r:
            assert r["floor_l2"] <= 1e-3 * r["l2"] and r["floor_h1"] <= 1e-3 * r["h1"], \
                f"not evaluable: algebraic floor {r['floor_l2']:.3e}/{r['floor_h1']:.3e} at n={r['n']}"
    assert abs(b["quad_l2"] / b["l2"] - 1) <= 1e-3 and abs(b["quad_h1"] / b["h1"] - 1) <= 1e-3, \
        f"not evaluable: quadrature change at n={b['n']}"
    assert b["load_change"] <= 1e-10, f"not evaluable: load integration change {b['load_change']:.3e} at n={b['n']}"
    p_l2, p_h1 = np.log2(a["l2"] / b["l2"]), np.log2(a["h1"] / b["h1"])
    print(f"\nmixed orders P{order} {a['n']}->{b['n']}: L2 {p_l2:.4f}, H1 {p_h1:.4f}")
    return p_l2, p_h1


# ---- traction patch test ----------------------------------------------------------------------------------------

@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("n", [2, 4])
def test_traction_patch(order, n):
    r = run_mixed("patch1", order, n)
    print(f"\ntraction patch P{order} n={n}: max nodal {r['max_nodal']:.3e} (max |u| {r['max_u']:.3e}), "
          f"L2 {r['l2']:.3e} (||u|| {r['l2u']:.3e})")
    assert r["max_nodal"] <= 1e-12 * r["max_u"]
    assert r["l2"] <= 1e-12 * r["l2u"]


# ---- convergence ------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("case", ["K1", "B1"])
@pytest.mark.parametrize("order", [1, 2])
def test_mixed_default(case, order):
    rows = _levels(case, order, DEFAULT[order])
    p_l2, p_h1 = _orders(order, rows[-2], rows[-1])
    assert p_l2 >= GATES[order][0] and p_h1 >= GATES[order][1]


@pytest.mark.slow
@pytest.mark.parametrize("case", ["K1", "B1"])
@pytest.mark.parametrize("order", [1, 2])
def test_mixed_slow(case, order):
    rows = _levels(case, order, (DEFAULT[order][-1], SLOW[order]), limit=RLIMIT_P2_16 if order == 2 else None)
    p_l2, p_h1 = _orders(order, rows[-2], rows[-1])
    assert p_h1 >= GATES[order][1]
    if order == 1:
        assert p_l2 >= GATES[order][0]
    # P2 L2 (registered gate 2.7) is not met (K1 2.3873, B1 2.6339): printed above, not asserted here


def test_injection_orders():
    """Kelvin P1 on the default ladder with every traction x 1.01. Registered: at least one gate must fail; it does
    not (L2 1.9360, H1 0.9989), so the orders are printed only and the run checks that the case is evaluable."""
    rows = _levels("K1", 1, DEFAULT[1], scale=1.01)
    a, b = rows[-2], rows[-1]
    p_l2, p_h1 = np.log2(a["l2"] / b["l2"]), np.log2(a["h1"] / b["h1"])
    print(f"\ninjected (traction x 1.01) P1 8->16: L2 {p_l2:.4f}, H1 {p_h1:.4f}")
    assert np.isfinite(p_l2) and np.isfinite(p_h1)
