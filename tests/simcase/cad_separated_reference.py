# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An independent solver for the listed-split corpus's wrapped pair (LS7 to LS9): two blocks separated from each other
and both bonded to a third body that wraps them on two sides, so the pair meet it along two edges of their shared face.

    python tests/simcase/cad_separated_reference.py      # print the values the corpus stores, per mesh and order

The three bodies fill the box [0, 15] x [0, 10] x [0, 10] mm: P is x 0 to 10, y 0 to 5, z 0 to 5 mm, Q is x 0 to 10,
y 5 to 10, z 0 to 5 mm, and E is the rest (an L: x 10 to 15 under z = 5 mm and the whole slab z 5 to 10 mm). The mesh
is structured (cad_structure_reference.box, h = 5 / k mm). Separated, the nodes of the face y = 5 mm between P and Q
are doubled, Q's tetrahedra taking the copies, except on its edges x = 10 mm and z = 5 mm, where both blocks meet E:
there P and Q keep one node, E's. So they meet only through E, and the edges are lines, which carry nothing in the
limit. Bonded, no node is doubled.

Steady heat (conductivity 10 W/m/K, P's face y = 0 at 400 K, Q's face y = 10 mm at 300 K, the rest insulated), linear
statics (steel, E's top z = 10 mm held, a traction of 1 MPa pulling P's face y = 0 and Q's face y = 10 mm outward) and
natural frequencies (steel, E's top held), each at order 1 and 2 (P1 and P2 tetrahedra, exact integration on these
straight tetrahedra). It uses numpy, scipy and the shape functions of cad_structure_reference only and imports nothing
of the solvers it checks. Units are SI."""
import math
import sys
from itertools import product
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

sys.path.insert(0, str(Path(__file__).parent))
import cad_structure_reference as R

MM = 1e-3
SIZE = (15 * MM, 10 * MM, 10 * MM)
CONDUCTIVITY = 10.0
YOUNG, POISSON, DENSITY = 200e9, 0.3, 7850.0
HOT, COLD = 400.0, 300.0
PULL = 1e6
TOL = 1e-9 * MM


def mesh(k, separated=True):
    """(nodes (N, 3) m, tets (M, 4), body per tet (M,) 0 P, 1 Q, 2 E) at h = 5 / k mm."""
    nodes, tets = R.box(SIZE, (3 * k, 2 * k, 2 * k))
    c = nodes[tets].mean(axis=1)
    inside = (c[:, 0] < 10 * MM) & (c[:, 2] < 5 * MM)
    body = np.where(inside & (c[:, 1] < 5 * MM), 0, np.where(inside, 1, 2))
    if separated:
        x, y, z = nodes.T
        doubled = np.flatnonzero((np.abs(y - 5 * MM) < TOL) & (x < 10 * MM - TOL) & (z < 5 * MM - TOL))
        copy = np.full(len(nodes), -1)
        copy[doubled] = len(nodes) + np.arange(len(doubled))
        nodes = np.vstack([nodes, nodes[doubled]])
        q = tets[body == 1]
        tets = tets.copy()
        tets[body == 1] = np.where(copy[q] >= 0, copy[q], q)
    return nodes, tets, body


def _faces(tets, body, which):
    """The faces (K, 3) of the tetrahedra of ``which`` bodies, each once per tetrahedron."""
    t = tets[np.isin(body, which)]
    return np.concatenate([t[:, [0, 1, 2]], t[:, [0, 1, 3]], t[:, [0, 2, 3]], t[:, [1, 2, 3]]])


def faces_where(nodes, tets, body, which, test):
    """The faces of ``which`` bodies' tetrahedra whose three corners pass ``test(x, y, z)`` (mm), one per place."""
    f = _faces(tets, body, which)
    p = nodes[f] / MM
    ok = np.all(test(p[..., 0], p[..., 1], p[..., 2]), axis=1)
    f = f[ok]
    return f[np.unique(np.sort(f, axis=1), axis=0, return_index=True)[1]]


def _poly_mul(a, b):
    out = {}
    for (ea, ca), (eb, cb) in product(a.items(), b.items()):
        e = tuple(i + j for i, j in zip(ea, eb))
        out[e] = out.get(e, 0.0) + ca * cb
    return out


def _poly_integral(a):
    """The integral over the reference tetrahedron divided by its volume of a polynomial in barycentrics."""
    return sum(c * 6 * math.prod(math.factorial(i) for i in e) / math.factorial(sum(e) + 3) for e, c in a.items())


def _shape(order):
    def lam(i, power=1):
        return tuple(power if j == i else 0 for j in range(4))
    if order == 1:
        return [{lam(i): 1.0} for i in range(4)]
    return ([{lam(i, 2): 2.0, lam(i): -1.0} for i in range(4)]
            + [{tuple(int(m in (i, j)) for m in range(4)): 4.0} for i, j in R.P2_EDGES])


def reference_mass(order):
    """The consistent mass of the reference element per unit volume and density (n, n), exactly."""
    s = _shape(order)
    return np.array([[_poly_integral(_poly_mul(a, b)) for b in s] for a in s])


def elements(nodes, tets, order):
    """(all nodes, elements (M, n), gradients (M, Q, n, 3), weights (M, Q), volumes (M,), edge lookup)."""
    if order == 1:
        g, vol = R.p1_gradients(nodes, tets)
        return nodes, tets, g[:, None], vol[:, None], vol, None
    allnodes, elems, edges = R.quadratic(nodes, tets)
    g, vol = R.p2_gradients(allnodes, elems)
    return allnodes, elems, g, vol[:, None] * R.WEIGHTS[None], vol, edges


def _assemble(local, dofs, n):
    rows = np.repeat(dofs, dofs.shape[1], axis=1).ravel()
    cols = np.tile(dofs, (1, dofs.shape[1])).ravel()
    return sp.csr_matrix((local.ravel(), (rows, cols)), shape=(n, n))


def _face_nodes(faces, edges):
    """The nodes of faces: corners, and at order 2 their edge midpoints."""
    on = set(faces.ravel().tolist())
    if edges is not None:
        for i, j in ((0, 1), (1, 2), (0, 2)):
            on.update(edges[(min(a, b), max(a, b))] for a, b in zip(faces[:, i], faces[:, j]))
    return np.array(sorted(on))


def _face_integral(allnodes, faces, edges, values):
    """(integral of ``values`` (nodal) over the faces, their area): exact for P1 and P2 on flat triangles."""
    p = allnodes[faces]
    area = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
    if edges is None:
        per = values[faces].mean(axis=1)
    else:
        mids = np.stack([[edges[(min(a, b), max(a, b))] for a, b in zip(faces[:, i], faces[:, j])]
                         for i, j in ((0, 1), (1, 2), (0, 2))], axis=1)
        per = values[mids].mean(axis=1)
    return float((per * area).sum()), float(area.sum())


def _hot_cold(nodes, tets, body):
    hot = faces_where(nodes, tets, body, [0], lambda x, y, z: (np.abs(y) < 1e-9) & (x <= 10 + 1e-9))
    cold = faces_where(nodes, tets, body, [1], lambda x, y, z: (np.abs(y - 10) < 1e-9) & (x <= 10 + 1e-9))
    return hot, cold


def heat(k, order, separated=True):
    """{"rate_w": heat into P's held face, "mean_k": [P, Q, E] volume means, "difference_k": P's mean - Q's}."""
    nodes, tets, body = mesh(k, separated)
    hot, cold = _hot_cold(nodes, tets, body)
    allnodes, elems, g, w, vol, edges = elements(nodes, tets, order)
    local = CONDUCTIVITY * np.einsum("eq,eqia,eqja->eij", w, g, g)
    n = len(allnodes)
    kmat = _assemble(local, elems, n)
    value = np.full(n, np.nan)
    value[_face_nodes(hot, edges)] = HOT
    value[_face_nodes(cold, edges)] = COLD
    fixed = ~np.isnan(value)
    t = np.where(fixed, value, 0.0)
    t[~fixed] = spla.splu(kmat[~fixed][:, ~fixed].tocsc()).solve(-(kmat @ t)[~fixed])
    flow = kmat @ t
    into = float(flow[_face_nodes(hot, edges)].sum())
    mass = reference_mass(order)
    means = []
    for b in range(3):
        e = elems[body == b]
        integral = float((vol[body == b] * (t[e] @ mass.sum(axis=1))).sum())
        means.append(integral / float(vol[body == b].sum()))
    return {"rate_w": into, "mean_k": means, "difference_k": means[0] - means[1]}


def elastic(allnodes, elems, g, w):
    d = R.elasticity_matrix(np.full(len(elems), YOUNG), np.full(len(elems), POISSON))
    b = R.strain_operator(g)
    local = np.einsum("eq,eqji,ejk,eqkl->eil", w, b, d, b)
    dofs = (3 * elems[:, :, None] + np.arange(3)).reshape(len(elems), -1)
    return _assemble(local, dofs, 3 * len(allnodes)), local, dofs


def _held(nodes, tets, body, edges):
    top = faces_where(nodes, tets, body, [2], lambda x, y, z: np.abs(z - 10) < 1e-9)
    held = _face_nodes(top, edges)
    return (3 * held[:, None] + np.arange(3)).ravel()


def statics(k, order, separated=True):
    """{"energy_j": [P, Q, E], "opening_m": mean u_y over Q's face y = 5 mm minus over P's}."""
    nodes, tets, body = mesh(k, separated)
    hot, cold = _hot_cold(nodes, tets, body)
    allnodes, elems, g, w, _, edges = elements(nodes, tets, order)
    kmat, local, dofs = elastic(allnodes, elems, g, w)
    n = kmat.shape[0]
    f = np.zeros(n)
    for faces, pull in ((hot, -PULL), (cold, PULL)):
        # a uniform traction (0, pull, 0): P1 loads the corners A / 3, P2 the midsides A / 3 (corners none)
        p = allnodes[faces]
        area = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
        if edges is None:
            for c in range(3):
                np.add.at(f, 3 * faces[:, c] + 1, pull * area / 3)
        else:
            for i, j in ((0, 1), (1, 2), (0, 2)):
                mid = np.array([edges[(min(a, c), max(a, c))] for a, c in zip(faces[:, i], faces[:, j])])
                np.add.at(f, 3 * mid + 1, pull * area / 3)
    fixed = np.zeros(n, dtype=bool)
    fixed[_held(nodes, tets, body, edges)] = True
    u = np.zeros(n)
    u[~fixed] = spla.splu(kmat[~fixed][:, ~fixed].tocsc()).solve(f[~fixed])
    ue = u[dofs]
    per = 0.5 * np.einsum("ei,eij,ej->e", ue, local, ue)
    energy = [float(per[body == b].sum()) for b in range(3)]
    uy = u.reshape(-1, 3)[:, 1]
    at5 = (lambda x, y, z: np.abs(y - 5) < 1e-9)
    mean = [_face_integral(allnodes, faces_where(nodes, tets, body, [b], at5), edges, uy) for b in (0, 1)]
    return {"energy_j": energy, "opening_m": mean[1][0] / mean[1][1] - mean[0][0] / mean[0][1],
            "work_j": 0.5 * float(f @ u)}


def modes(k, order, separated=True, count=6):
    """The ``count`` lowest natural frequencies (Hz) with E's top held."""
    nodes, tets, body = mesh(k, separated)
    allnodes, elems, g, w, vol, edges = elements(nodes, tets, order)
    kmat, _, dofs = elastic(allnodes, elems, g, w)
    ref = reference_mass(order)
    block = np.kron(ref, np.eye(3))
    mlocal = DENSITY * vol[:, None, None] * block[None]
    mmat = _assemble(mlocal, dofs, kmat.shape[0])
    free = np.ones(kmat.shape[0], dtype=bool)
    free[_held(nodes, tets, body, edges)] = False
    kf, mf = kmat[free][:, free].tocsc(), mmat[free][:, free].tocsc()
    vals = spla.eigsh(kf, k=count, M=mf, sigma=0.0, which="LM", return_eigenvectors=False)
    return sorted(float(np.sqrt(v) / (2 * np.pi)) for v in vals)


def main():
    ks = [int(a) for a in sys.argv[1:]] or [1, 2, 4]
    for separated in (True, False):
        for order in (1, 2):
            for k in ks:
                tag = f"{'separated' if separated else 'bonded'} order {order} k {k} (h {5 / k} mm)"
                print(tag, "heat", heat(k, order, separated), flush=True)
                print(tag, "statics", statics(k, order, separated), flush=True)
                print(tag, "modes", modes(k, order, separated), flush=True)


if __name__ == "__main__":
    main()
