# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""scikit-fem same-discretization values for the 3D buoyant flow registration, item 10 of its amendment.

    python tests/galerkin/reference_values/scikit-fem/generate_buoyant_flow3d.py OUTPUT_DIRECTORY

writes buoyant_flow3d.json (openphysics.reference-values/1). Written from the case text and run before the
product's 3D buoyant flow solver existed.

Problem (steady, Boussinesq): in the fluid
    rho (u . grad) u - div(2 mu eps(u)) + grad p = -rho beta (T - T_ref) g + f,   div u = 0,
and rho_c u . grad T - div(k grad T) = Q, with u = 0 on every wall. Taylor-Hood P2/P1 for (u, p), P2 for T, on
the unit cube; full Newton to a max free residual of about 1e-14 relative.

Mesh: the unit cube, n = 4 cells per side, each cell split into six tetrahedra, one per axis permutation (the
vertices are the cumulative unit steps from the cell's corner along the axes in that order). Then every
tetrahedron whose four vertices lie on the cube's surface (all walls are no-slip) is split at its centroid m
into (m, b, c, d), (a, m, c, d), (a, b, m, d), (a, b, c, m).

Cases:
- g1: a manufactured solution with oblique gravity, fluid only, plain Galerkin. rho = 1, mu = 0.5, k = 1,
  rho_c = 2, beta = 0.02, T_ref = 1.5, g = (50, -75, -150); psi = sin^2(pi x) sin^2(pi y) sin^2(pi z) / 4,
  u = (d_y psi - d_z psi, d_z psi - d_x psi, d_x psi - d_y psi), p = cos(pi x) cos(pi y) cos(pi z),
  T = 1 + x y + 2 (z - 1/2) + sin(2 pi x) sin(pi y) cos(2 pi z); f and Q are the residuals of the exact fields
  (f = rho (u . grad) u - mu lap u + grad p + rho beta (T - T_ref) g, Q = rho_c u . grad T - k lap T), integrated
  with the collapsed 5 x 5 x 5 Gauss rule; T is held at its nodal values on every exterior P2 dof.
- g4 and g4_supg: the side-heated cube at Ra 1e4, Pr 0.71: rho = k = rho_c = 1, mu = 0.71, beta = 1e-3,
  T_ref = 1/2, g = (0, 0, -Ra Pr / beta); T = 1 on x = 0, T = 0 on x = 1, the other walls insulated. g4 is plain
  Galerkin; g4_supg adds the streamline upwind term tau int (u . grad phi_i)(rho_c u . grad T - k lap T - Q) with
  tau per tetrahedron from the velocity u_c at its centroid: h = 2 |u_c| / sum_a |u_c . grad lambda_a|,
  Pe = rho_c |u_c| h / (4 k), tau = h / (4 |u_c|) (coth Pe - 1/Pe) (Pe / 3 - Pe^3 / 45 below Pe = 1e-3), lagged
  (tau is evaluated at the current iterate and not differentiated). Hot and cold heat rates: the sums of the
  heat residual (all its terms) at the prescribed dofs of x = 0 and of x = 1 (positive into the fluid at x = 0).

The pressure is fixed by pinning one P1 node during the solve, and stored minus its mean int p / int 1. Values:
velocity and temperature at every P2 dof, pressure at the vertices, each case with its coordinates (the consumer
matches by coordinates rounded to 1e-12). Nothing from openphysics is imported.
"""
import hashlib
import json
import platform
import resource
import subprocess
import sys
import time
from datetime import datetime, timezone
from itertools import permutations
from pathlib import Path

import numpy as np
import scipy
import scipy.sparse as sp
from scipy.sparse.linalg import splu
import skfem
import sympy
from skfem import Basis, BilinearForm, ElementTetP1, ElementTetP2, ElementVector, LinearForm, MeshTet
from skfem.helpers import dot, grad, div, ddot, mul, sym_grad

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
GENERATOR = HERE.relative_to(ROOT).as_posix() + "/generate_buoyant_flow3d.py"
CONSUMER = "tests/galerkin/test_crosscheck_skfem_buoyant_flow3d.py"

N = 4
CASES = {
    "g1": dict(rho=1.0, mu=0.5, k=1.0, rc=2.0, beta=0.02, t_ref=1.5, g=(50.0, -75.0, -150.0), supg=False),
    "g4": dict(rho=1.0, mu=0.71, k=1.0, rc=1.0, beta=1e-3, t_ref=0.5, g=(0.0, 0.0, -1e4 * 0.71 / 1e-3), supg=False),
    "g4_supg": dict(rho=1.0, mu=0.71, k=1.0, rc=1.0, beta=1e-3, t_ref=0.5, g=(0.0, 0.0, -1e4 * 0.71 / 1e-3),
                    supg=True),
}


def collapsed_gauss(order):
    """The collapsed Gauss-Legendre rule on the reference tetrahedron: points (3, Q), weights (Q,), sum 1/6."""
    g, w = np.polynomial.legendre.leggauss(order)
    g, w = (g + 1) / 2, w / 2
    a, b, c = np.meshgrid(g, g, g, indexing="ij")
    wa, wb, wc = np.meshgrid(w, w, w, indexing="ij")
    x, y, z = a, (1 - a) * b, (1 - a) * (1 - b) * c
    weight = (wa * wb * wc * (1 - a) ** 2 * (1 - b)).ravel()
    return np.vstack([x.ravel(), y.ravel(), z.ravel()]), weight


QUADRATURE = collapsed_gauss(5)


def cube(n):
    """The unit cube in n^3 cells of six tetrahedra, positively oriented, corner tetrahedra split."""
    x = np.linspace(0.0, 1.0, n + 1)
    X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
    nodes = np.column_stack([X.ravel(), Y.ravel(), Z.ravel()])

    def nid(i, j, k):
        return (i * (n + 1) + j) * (n + 1) + k
    tets = []
    for i in range(n):
        for j in range(n):
            for k in range(n):
                for order in permutations(range(3)):
                    corner = np.array([i, j, k])
                    verts = [nid(*corner)]
                    for axis in order:
                        corner = corner + np.eye(3, dtype=int)[axis]
                        verts.append(nid(*corner))
                    tets.append(verts)
    tets = np.array(tets)
    d = nodes[tets]
    det = np.einsum("ti,ti->t", np.cross(d[:, 1] - d[:, 0], d[:, 2] - d[:, 0]), d[:, 3] - d[:, 0])
    tets[det < 0] = tets[det < 0][:, [0, 1, 3, 2]]
    on_wall = np.any((nodes == 0.0) | (nodes == 1.0), axis=1)
    out, extra = [], []
    for tet in tets.tolist():
        if all(on_wall[v] for v in tet):
            m = len(nodes) + len(extra)
            extra.append(nodes[tet].sum(axis=0) / 4)
            a, b, c, e = tet
            out += [[m, b, c, e], [a, m, c, e], [a, b, m, e], [a, b, c, m]]
        else:
            out.append(tet)
    nodes = np.vstack([nodes, np.array(extra)])
    out = np.array(out)
    d = nodes[out]
    det = np.einsum("ti,ti->t", np.cross(d[:, 1] - d[:, 0], d[:, 2] - d[:, 0]), d[:, 3] - d[:, 0])
    out[det < 0] = out[det < 0][:, [0, 1, 3, 2]]
    return nodes, out


def manufactured(c):
    """The g1 forcing f (3 callables) and source Q, and the exact T, as NumPy callables of (x, y, z)."""
    x, y, z = sympy.symbols("x y z", real=True)
    s, co, pi = sympy.sin, sympy.cos, sympy.pi
    psi = s(pi * x) ** 2 * s(pi * y) ** 2 * s(pi * z) ** 2 / 4
    u = [sympy.diff(psi, y) - sympy.diff(psi, z), sympy.diff(psi, z) - sympy.diff(psi, x),
         sympy.diff(psi, x) - sympy.diff(psi, y)]
    p = co(pi * x) * co(pi * y) * co(pi * z)
    T = 1 + x * y + 2 * (z - sympy.Rational(1, 2)) + s(2 * pi * x) * s(pi * y) * co(2 * pi * z)
    X = (x, y, z)
    lap = lambda f: sum(sympy.diff(f, v, 2) for v in X)                       # noqa: E731
    f = [c["rho"] * sum(u[j] * sympy.diff(u[i], X[j]) for j in range(3)) - c["mu"] * lap(u[i])
         + sympy.diff(p, X[i]) + c["rho"] * c["beta"] * (T - c["t_ref"]) * c["g"][i] for i in range(3)]
    Q = c["rc"] * sum(u[j] * sympy.diff(T, X[j]) for j in range(3)) - c["k"] * lap(T)
    return ([sympy.lambdify(X, fi, "numpy") for fi in f], sympy.lambdify(X, Q, "numpy"),
            sympy.lambdify(X, T, "numpy"))


def solve(case):
    c = CASES[case]
    nodes, tets = cube(N)
    mesh = MeshTet(nodes.T, tets.T)
    ub = Basis(mesh, ElementVector(ElementTetP2()), quadrature=QUADRATURE)
    pb = Basis(mesh, ElementTetP1(), quadrature=QUADRATURE)
    tb = Basis(mesh, ElementTetP2(), quadrature=QUADRATURE)
    nu, npr, nt = ub.N, pb.N, tb.N
    rho, mu, k, rc, beta, t_ref = (c[key] for key in ("rho", "mu", "k", "rc", "beta", "t_ref"))
    g = np.array(c["g"])
    if case == "g1":
        force, source, T_exact = manufactured(c)
    else:
        force = source = T_exact = None
    xq = tb.global_coordinates().value                                          # (3, E, Q)
    f_q = (np.zeros((3,) + xq.shape[1:]) if force is None else
           np.stack([np.broadcast_to(fi(*xq), xq.shape[1:]) for fi in force]))
    q_q = np.zeros(xq.shape[1:]) if source is None else np.broadcast_to(source(*xq), xq.shape[1:]).copy()

    boundary = mesh.boundary_facets()
    wall_u = ub.get_dofs(facets=boundary).all()
    if case == "g1":
        fixed_t = tb.get_dofs(facets=boundary).all()
        hot = cold = np.array([], dtype=int)
    else:
        hot = tb.get_dofs(facets=mesh.facets_satisfying(lambda p: p[0] == 0.0, boundaries_only=True)).all()
        cold = tb.get_dofs(facets=mesh.facets_satisfying(lambda p: p[0] == 1.0, boundaries_only=True)).all()
        fixed_t = np.union1d(hot, cold)
    pin = np.array([0])

    # barycentric gradients per element (E, 4, 3) and the P2 local dofs' Laplacians (E, 10)
    corners = mesh.p.T[mesh.t.T]                                                # (E, 4, 3) in scikit-fem's order
    J = np.stack([corners[:, i] - corners[:, 0] for i in (1, 2, 3)], axis=2)    # (E, 3, 3) columns
    inv = np.linalg.inv(J)                                                      # rows: grad lambda_1..3
    glam = np.concatenate([-inv.sum(axis=1, keepdims=True), inv], axis=1)       # (E, 4, 3)
    locs = tb.doflocs[:, tb.element_dofs].transpose(1, 2, 0)                    # (10, E, 3)
    lap = np.zeros((mesh.t.shape[1], 10))
    for e in range(len(tets)):
        for j in range(10):
            if j < 4:
                lap[e, j] = 4 * glam[e, j] @ glam[e, j]
            else:
                mid = locs[j, e]
                ab = [(a, b) for a in range(4) for b in range(a + 1, 4)
                      if np.allclose(0.5 * (corners[e, a] + corners[e, b]), mid, atol=1e-14)]
                assert len(ab) == 1, (e, j)
                a, b = ab[0]
                lap[e, j] = 8 * glam[e, a] @ glam[e, b]
    phi = np.stack([tb.basis[i][0].value for i in range(10)])                   # (10, E, Q)
    dphi = np.stack([tb.basis[i][0].grad for i in range(10)])                   # (10, 3, E, Q)
    dx = tb.dx                                                                  # (E, Q)
    edofs = tb.element_dofs                                                     # (10, E)
    centroid = np.array([-0.125] * 4 + [0.25] * 6)

    @BilinearForm
    def viscous(u, v, w):
        return 2 * mu * ddot(sym_grad(u), sym_grad(v))

    @BilinearForm
    def divergence(u, q, w):
        return -q * div(u)

    @BilinearForm
    def conv_newton(u, v, w):
        return rho * dot(mul(grad(u), w.w) + mul(grad(w.w), u), v)

    @BilinearForm
    def buoy_t(T, v, w):
        return rho * beta * T * dot(g, v)

    A_v = viscous.assemble(ub)
    B = divergence.assemble(ub, pb)
    Mb = buoy_t.assemble(tb, ub)

    x_dofs = np.concatenate([ub.nodal_dofs[0], ub.edge_dofs[0]])
    y_dofs = np.concatenate([ub.nodal_dofs[1], ub.edge_dofs[1]])
    z_dofs = np.concatenate([ub.nodal_dofs[2], ub.edge_dofs[2]])
    t_dofs = np.concatenate([tb.nodal_dofs[0], tb.edge_dofs[0]])
    assert np.allclose(ub.doflocs[:, x_dofs], tb.doflocs[:, t_dofs])
    to_t = np.empty(nt, dtype=int)                                              # T dof -> P2 point index
    to_t[t_dofs] = np.arange(nt)

    def heat(u, T, jacobian):
        """The heat residual (nt,) and, with jacobian, dR/dT (nt, nt) and dR/du (nt, nu) (tau lagged)."""
        U = np.stack([u[x_dofs], u[y_dofs], u[z_dofs]], axis=1)[to_t]           # (nt, 3) by T dof
        U_e = U[edofs]                                                          # (10, E, 3)
        u_q = np.einsum("jeq,jed->deq", phi, U_e)                               # (3, E, Q)
        T_e = T[edofs]                                                          # (10, E)
        gT = np.einsum("jdeq,je->deq", dphi, T_e)                               # (3, E, Q)
        lapT = np.einsum("ej,je->e", lap, T_e)                                  # (E,)
        stream = np.einsum("deq,jdeq->jeq", u_q, dphi)                          # (10, E, Q) u . grad phi_j
        adv = rc * np.einsum("deq,deq->eq", u_q, gT)
        r_e = (np.einsum("eq,ieq,eq->ie", dx, phi, adv - q_q)
               + k * np.einsum("eq,ideq,deq->ie", dx, dphi, gT))
        if c["supg"]:
            u_c = np.einsum("j,jed->ed", centroid, U_e)
            speed = np.linalg.norm(u_c, axis=1)
            projected = np.abs(np.einsum("ed,ead->ea", u_c, glam)).sum(axis=1)
            h = np.where(projected > 0, 2 * speed / np.where(projected > 0, projected, 1.0), 0.0)
            tau = np.zeros(len(tets))
            on = (speed > 0) & (h > 0)
            pe = rc * speed[on] * h[on] / (4 * k)
            safe = np.maximum(pe, 1e-3)
            xi = np.where(pe < 1e-3, pe / 3 - pe ** 3 / 45, 1 / np.tanh(safe) - 1 / safe)
            tau[on] = h[on] / (4 * speed[on]) * xi
            strong = adv - k * lapT[:, None] - q_q                              # (E, Q)
            r_e = r_e + np.einsum("e,eq,ieq,eq->ie", tau, dx, stream, strong)
        R = np.zeros(nt)
        np.add.at(R, edofs, r_e)
        if not jacobian:
            return R
        # dR/dT
        K_e = rc * np.einsum("eq,ieq,jeq->eij", dx, phi, stream) + k * np.einsum("eq,ideq,jdeq->eij", dx, dphi, dphi)
        # dR/du: column (j, d) of the velocity P2 dof j, component d
        D_e = rc * np.einsum("eq,ieq,jeq,deq->eijd", dx, phi, phi, gT)
        if c["supg"]:
            operator = rc * stream - k * lap.T[:, :, None]                      # (10, E, Q)
            K_e = K_e + np.einsum("e,eq,ieq,jeq->eij", tau, dx, stream, operator)
            D_e = D_e + (np.einsum("e,eq,jeq,ideq,eq->eijd", tau, dx, phi, dphi, strong)
                         + np.einsum("e,eq,ieq,jeq,deq->eijd", tau * rc, dx, stream, phi, gT))
        rows = np.broadcast_to(edofs.T[:, :, None], K_e.shape)
        cols = np.broadcast_to(edofs.T[:, None, :], K_e.shape)
        KT = sp.csr_matrix((K_e.ravel(), (rows.ravel(), cols.ravel())), shape=(nt, nt))
        comp = [x_dofs, y_dofs, z_dofs]
        vel_of = np.stack([cd[to_t] for cd in comp], axis=1)                    # (nt, 3): T dof -> u dofs
        rows = np.broadcast_to(edofs.T[:, :, None, None], D_e.shape)
        cols = vel_of[edofs.T][:, None, :, :]
        cols = np.broadcast_to(cols, D_e.shape)
        DT = sp.csr_matrix((D_e.ravel(), (rows.ravel(), cols.ravel())), shape=(nt, nu))
        return R, KT, DT

    def flow(u, p, T):
        uw = ub.interpolate(u)
        pw = pb.interpolate(p)
        Tw = tb.interpolate(T)

        @LinearForm
        def r_u(v, w):
            return (2 * mu * ddot(sym_grad(w.u), sym_grad(v)) + rho * dot(mul(grad(w.u), w.u), v)
                    - w.p * div(v) + rho * beta * (w.T - t_ref) * dot(g, v) - dot(w.f, v))

        @LinearForm
        def r_p(q, w):
            return -q * div(w.u)
        return r_u.assemble(ub, u=uw, p=pw, T=Tw, f=f_q), r_p.assemble(pb, u=uw), uw

    u, p, T = np.zeros(nu), np.zeros(npr), np.zeros(nt)
    if case == "g1":
        T[fixed_t] = T_exact(*tb.doflocs[:, fixed_t])
        T[np.setdiff1d(np.arange(nt), fixed_t)] = float(np.mean(T[fixed_t]))
    else:
        T[:] = 0.5
        T[hot], T[cold] = 1.0, 0.0
    fixed = np.concatenate([wall_u, nu + pin, nu + npr + fixed_t])
    free = np.setdiff1d(np.arange(nu + npr + nt), fixed)
    norms = []
    for it in range(60):
        r1, r2, uw = flow(u, p, T)
        r3, KT, DT = heat(u, T, True)
        R = np.concatenate([r1, r2, r3])
        scale = max(float(np.max(np.abs(np.concatenate([A_v @ u, B.T @ p, rho * beta * (Mb @ (T - t_ref))])))),
                    float(np.max(np.abs(KT @ T))), 1e-300)
        norms.append(float(np.max(np.abs(R[free]))) / scale)
        if norms[-1] <= 1e-14 or (it > 3 and norms[-1] > 0.5 * norms[-2] and norms[-1] < 1e-12):
            break
        J_uu = A_v + conv_newton.assemble(ub, w=uw)
        Jm = sp.bmat([[J_uu, B.T, Mb], [B, None, None], [DT, None, KT]], format="csr")
        Jff = Jm[free][:, free].tocsc()
        lu = splu(Jff)
        dxv = lu.solve(-R[free])
        for _ in range(3):
            dxv += lu.solve(-R[free] - Jff @ dxv)
        step = np.zeros(len(R))
        step[free] = dxv
        u, p, T = u + step[:nu], p + step[nu:nu + npr], T + step[nu + npr:]
    mean = LinearForm(lambda q, w: q).assemble(pb)
    p = p - (mean @ p) / mean.sum()
    r3 = heat(u, T, False)
    pts = ub.doflocs[:, x_dofs].T
    vel = np.stack([u[x_dofs], u[y_dofs], u[z_dofs]], axis=1)
    out = {"p2_points": pts, "velocity": vel, "temperature": T[t_dofs], "p1_points": pb.doflocs.T,
           "pressure": p, "newton": norms, "tets": len(tets), "nodes": len(nodes)}
    if case != "g1":
        out["heat_rates"] = np.array([float(r3[hot].sum()), float(-r3[cold].sum())])
    return out


def canonical_json(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False, ensure_ascii=False).encode()


def values_digest(arrays):
    digest = hashlib.sha256()
    for name, array in sorted(arrays.items()):
        array = np.asarray(array)
        for part in (name, array.dtype.str, repr(array.shape)):
            digest.update(part.encode() + b"\0")
        digest.update(array.tobytes(order="C"))
    return digest.hexdigest()


def spec(name, unit, array):
    array = np.ascontiguousarray(array)
    return {"name": name, "unit": unit, "dtype": array.dtype.str, "shape": list(array.shape),
            "data": array.ravel().tolist()}


def git(*args):
    return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True).stdout.strip()


def main(out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    arrays, units, checks = {}, {}, []
    for case in CASES:
        r = solve(case)
        names = ["p2_points", "velocity", "temperature", "p1_points", "pressure"] + (
            ["heat_rates"] if "heat_rates" in r else [])
        for name in names:
            arrays[f"{case}_{name}"] = np.ascontiguousarray(r[name], dtype=float)
            units[f"{case}_{name}"] = "1"
        extra = (f"; hot and cold heat rates {r['heat_rates'][0]:.12g}, {r['heat_rates'][1]:.12g}"
                 if "heat_rates" in r else "")
        checks.append(f"{case}: {r['nodes']} nodes, {r['tets']} tetrahedra; Newton max free residual over its scale "
                      f"per step {', '.join(f'{x:.1e}' for x in r['newton'])}{extra}")
    wall = time.time() - t0
    inputs = {
        "case": "buoyant flow 3D, amendment 1 item 10: the unit cube, n = 4 cells per side of six tetrahedra (one per "
                "axis permutation), tetrahedra with four vertices on the surface split at the centroid",
        "cases": {name: {key: (list(v) if isinstance(v, tuple) else v) for key, v in c.items()}
                  for name, c in CASES.items()},
        "g1": "psi = sin^2(pi x) sin^2(pi y) sin^2(pi z)/4, u = (psi_y - psi_z, psi_z - psi_x, psi_x - psi_y), "
              "p = cos(pi x) cos(pi y) cos(pi z), T = 1 + x y + 2 (z - 1/2) + sin(2 pi x) sin(pi y) cos(2 pi z); f "
              "and Q the residuals of the exact fields, integrated by the collapsed 5 x 5 x 5 Gauss rule; T held at "
              "its nodal values on every exterior P2 dof; u = 0 on every wall",
        "g4": "Ra 1e4, Pr 0.71; T = 1 on x = 0, T = 0 on x = 1, other walls insulated; u = 0 on every wall; the start "
              "u = 0, T = 1/2 at the free dofs",
        "values": "velocity (n, 3) and temperature at p2_points, pressure (minus int p/int 1) at p1_points; "
                  "g4 heat_rates: (hot, cold) residual heat rates at x = 0 and x = 1",
    }
    vsha = values_digest(arrays)
    record = {
        "schema": "openphysics.reference-values/1",
        "case": "buoyant_flow3d_item10",
        "physics": "3D steady Boussinesq natural convection in a closed cube: a manufactured solution with oblique "
                   "gravity and the side-heated cube at Ra 1e4, Taylor-Hood flow and P2 heat",
        "comparison": "same-discretization",
        "role": "blind code-to-code reference: an independent scikit-fem assembly and full Newton solve, written from "
                "the case text and run before the product's 3D buoyant flow solver existed; the product's values are "
                "compared in the consumer",
        "references": [{
            "tool": "scikit-fem", "version": skfem.__version__, "build": f"PyPI wheel scikit-fem-{skfem.__version__}",
            "modified": {"value": False, "description": "unmodified PyPI wheel"},
            "license": "BSD-3-Clause", "source": "https://github.com/kinnala/scikit-fem",
            "install": {"kind": "pip", "command": f"python -m pip install scikit-fem=={skfem.__version__}",
                        "lock": "the repository's pinned development environment"},
            "settings": {"forms": "2 mu eps(u):eps(v) + rho (grad u u) . v - p div v + rho beta (T - T_ref) g . v - "
                                  "f . v; -q div u; rho_c u . grad T phi + k grad T . grad phi - Q phi (+ SUPG in "
                                  "g4_supg, assembled with NumPy from scikit-fem's basis values)",
                         "quadrature": "collapsed Gauss-Legendre 5 x 5 x 5 on every tetrahedron",
                         "solvers": "full Newton (tau lagged in g4_supg); SciPy splu on the free rows with three "
                                    "refinement steps; one pressure node pinned, then the pressure mean removed"},
            "discretization": {"kind": "ElementVector(ElementTetP2) and ElementTetP1 for the flow, ElementTetP2 for "
                                       "the temperature, MeshTet"},
            "arrays": ["*"], "execution": "in-process",
            "independence": {"product_loaded": False, "inputs_from_product": False,
                             "note": "mesh and corner split from the case text; own assembly and solves; no "
                                     "openphysics package imported; same author as the product solver (blind by "
                                     "order, not by person)"},
        }],
        "generator": {"path": GENERATOR,
                      "sha256": hashlib.sha256(Path(__file__).read_bytes().replace(b"\r\n", b"\n")).hexdigest(),
                      "command": f"python {GENERATOR} OUTPUT_DIRECTORY",
                      "product_commit": git("rev-parse", "HEAD"), "clean": git("status", "--porcelain") == ""},
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {"python": platform.python_version(), "numpy": np.__version__, "os": platform.system(),
                        "cpu": platform.machine(), "dtype": "float64",
                        "backend/device": f"cpu, SciPy {scipy.__version__} (SuperLU), SymPy {sympy.__version__}"},
        "cost": {"compile_s": None, "compute_s": None, "wall_time_s": round(wall, 2),
                 "peak_rss_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1),
                 "threads": None, "not_measured": ["compile time", "compute time apart from wall time", "threads"]},
        "inputs": inputs,
        "matched": ["registered geometry, materials and boundary data", "registered mesh rule and corner split",
                    "Taylor-Hood P2/P1 flow and P2 temperature", "the collapsed 5 x 5 x 5 Gauss rule for the loads",
                    "the SUPG parameter rule (g4_supg)"],
        "not_matched": ["assembly and solves are scikit-fem's, NumPy's and SciPy's"],
        "reference_self_check": checks,
        "failed_or_discarded": [],
        "not_run": ["a fluid-solid case", "macOS and Windows", "a repeated run for bitwise determinism",
                    "finer meshes"],
        "values": [spec(name, units[name], a) for name, a in sorted(arrays.items())],
        "values_sha256": vsha,
        "content_sha256": hashlib.sha256(canonical_json({"inputs": inputs, "values_sha256": vsha})).hexdigest(),
        "consumers": [CONSUMER],
        "provenance_status": "complete",
        "not_recorded": {"cost.compile_s": "no compile step; source: generator",
                         "cost.compute_s": "only the wall time was recorded; source: generator",
                         "cost.threads": "BLAS threads set to one by the environment and not logged; source: "
                                         "generator"},
        "regeneration": [],
    }
    path = out / "buoyant_flow3d.json"
    path.write_text(json.dumps(record, separators=(",", ":")) + "\n", encoding="utf-8")
    print(path.name, path.stat().st_size, "bytes")
    for line in checks:
        print(line)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else HERE)
