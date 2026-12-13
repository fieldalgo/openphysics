# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An independent linear elastic solver for the CAD stage 6b corpus (cad_structure_cases.json).

It solves static isotropic linear elasticity with a thermal strain on tetrahedra, linear (P1, the
discretization of contract version 11 section 8) or quadratic (P2, for the converged values of the bending
cases), with prescribed displacement components at nodes and uniform tractions on boundary triangles. It
uses numpy and scipy's sparse solver only and imports nothing of the solvers it checks. Units are SI.

A P1 mesh is ``nodes`` (N, 3) in metres and ``tets`` (M, 4); a P2 mesh adds the edge midpoints (see
``quadratic``). Material values are per tetrahedron. On P1 the thermal strain of a tetrahedron uses the
mean of its four nodal temperatures, as contract version 11 section 9 states."""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla


def lame(young, poisson):
    """(lambda, mu) of the isotropic material."""
    young, poisson = np.asarray(young, float), np.asarray(poisson, float)
    return young * poisson / ((1 + poisson) * (1 - 2 * poisson)), young / (2 * (1 + poisson))


def elasticity_matrix(young, poisson):
    """The 6 x 6 Voigt matrix (xx, yy, zz, yz, xz, xy with engineering shears) per tetrahedron (M, 6, 6)."""
    lam, mu = lame(young, poisson)
    lam, mu = np.atleast_1d(lam), np.atleast_1d(mu)
    d = np.zeros((len(lam), 6, 6))
    d[:, :3, :3] = lam[:, None, None]
    for i in range(3):
        d[:, i, i] += 2 * mu
        d[:, 3 + i, 3 + i] = mu
    return d


def strain_operator(grads):
    """The Voigt strain operator B (..., 6, 3 n) from shape function gradients (..., n, 3)."""
    n = grads.shape[-2]
    b = np.zeros(grads.shape[:-2] + (6, 3 * n))
    gx, gy, gz = grads[..., 0], grads[..., 1], grads[..., 2]
    b[..., 0, 0::3] = gx
    b[..., 1, 1::3] = gy
    b[..., 2, 2::3] = gz
    b[..., 3, 1::3] = gz
    b[..., 3, 2::3] = gy
    b[..., 4, 0::3] = gz
    b[..., 4, 2::3] = gx
    b[..., 5, 0::3] = gy
    b[..., 5, 1::3] = gx
    return b


def p1_gradients(nodes, tets):
    p = nodes[tets]
    d = p[:, 1:] - p[:, :1]
    inv = np.linalg.inv(d)
    g = np.empty((len(tets), 4, 3))
    g[:, 1:] = np.transpose(inv, (0, 2, 1))
    g[:, 0] = -g[:, 1:].sum(axis=1)
    return g, np.abs(np.linalg.det(d)) / 6


# Degree 2 rule on the reference tetrahedron (weights sum to 1, times the volume).
_A, _B = 0.5854101966249685, 0.1381966011250105
QUAD = np.array([[_B, _B, _B, _A], [_A, _B, _B, _B], [_B, _A, _B, _B], [_B, _B, _A, _B]])  # barycentric
WEIGHTS = np.full(4, 0.25)
P2_EDGES = [(0, 1), (1, 2), (0, 2), (0, 3), (1, 3), (2, 3)]


def p2_gradients(nodes, tets10):
    """Gradients of the ten P2 shape functions at the quadrature points (M, Q, 10, 3) and volumes (M,).
    Node order: the four vertices, then the midpoints of P2_EDGES."""
    g1, vol = p1_gradients(nodes, tets10[:, :4])
    out = np.empty((len(tets10), len(QUAD), 10, 3))
    for q, lam in enumerate(QUAD):
        for i in range(4):
            out[:, q, i] = (4 * lam[i] - 1) * g1[:, i]
        for k, (i, j) in enumerate(P2_EDGES):
            out[:, q, 4 + k] = 4 * (lam[i] * g1[:, j] + lam[j] * g1[:, i])
    return out, vol


def quadratic(nodes, tets):
    """The P2 mesh of a P1 mesh: (nodes with edge midpoints appended, tets10)."""
    edges = {}
    extra = []
    tets10 = np.empty((len(tets), 10), dtype=np.int64)
    tets10[:, :4] = tets
    for e, t in enumerate(tets):
        for k, (i, j) in enumerate(P2_EDGES):
            key = (min(t[i], t[j]), max(t[i], t[j]))
            if key not in edges:
                edges[key] = len(nodes) + len(extra)
                extra.append(0.5 * (nodes[t[i]] + nodes[t[j]]))
            tets10[e, 4 + k] = edges[key]
    return np.vstack([nodes, np.array(extra).reshape(-1, 3)]), tets10, edges


def _assemble(local, dofs, n):
    rows = np.repeat(dofs, dofs.shape[1], axis=1).ravel()
    cols = np.tile(dofs, (1, dofs.shape[1])).ravel()
    return sp.csr_matrix((local.ravel(), (rows, cols)), shape=(n, n))


def _dofs(elements):
    return (3 * elements[:, :, None] + np.arange(3)).reshape(len(elements), -1)


def solve(nodes, tets, young, poisson, supports, tractions=(), expansion=None, delta_t=None, order=1,
          face_supports=()):
    """Solve and return a dict with ``u`` (N, 3) and, per element, ``stress`` (M, 6) at the centroid (P1:
    constant), ``volume``, plus ``reaction`` (N, 3) at prescribed components (zero elsewhere).

    supports: {node: {component (0-2): value in m}}; face_supports: [(triangles (K, 3), {component: value})],
    which prescribe the components at the triangles' corners and, for order 2, their edge midpoints, the
    first entry taking a component where two meet; tractions: [(triangles (K, 3) of corner nodes,
    traction (3,) in Pa)], uniform on each triangle; expansion and delta_t: per tetrahedron alpha (1/K)
    and the temperature rise T_mean - T_ref (K) for the thermal strain (constant on each tetrahedron).
    For order 2, ``tets`` are the P1 tetrahedra and the mesh is made quadratic here."""
    m = len(tets)
    young = np.broadcast_to(np.asarray(young, float), (m,))
    poisson = np.broadcast_to(np.asarray(poisson, float), (m,))
    dmat = elasticity_matrix(young, poisson)
    eps_th = np.zeros((m, 6))
    if expansion is not None:
        eps_th[:, :3] = (np.broadcast_to(np.asarray(expansion, float), (m,))
                         * np.broadcast_to(np.asarray(delta_t, float), (m,)))[:, None]
    if order == 1:
        elems = np.asarray(tets)
        g, vol = p1_gradients(nodes, elems)
        b = strain_operator(g)[:, None]  # (M, 1, 6, 12)
        w = vol[:, None]
        allnodes, edges = nodes, None
    else:
        allnodes, elems, edges = quadratic(nodes, np.asarray(tets))
        g, vol = p2_gradients(allnodes, elems)
        b = strain_operator(g)  # (M, Q, 6, 30)
        w = vol[:, None] * WEIGHTS[None]
    n = 3 * len(allnodes)
    db = np.einsum("eij,eqjk->eqik", dmat, b)
    k_local = np.einsum("eq,eqji,eqjk->eik", w, b, db)
    dofs = _dofs(elems)
    stiff = _assemble(k_local, dofs, n)
    f = np.zeros(n)
    th_local = np.einsum("eq,eqji,ej->ei", w, b, np.einsum("eij,ej->ei", dmat, eps_th))
    np.add.at(f, dofs, th_local)
    for tris, trac in tractions:
        tris = np.asarray(tris)
        p = allnodes[tris]
        area = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
        if order == 1:
            for c in range(3):
                np.add.at(f, 3 * tris + c, np.repeat((trac[c] * area / 3)[:, None], 3, axis=1))
        else:  # the six-node triangle: a uniform traction loads only the midsides, A / 3 each
            for i, j in ((0, 1), (1, 2), (0, 2)):
                mid = np.array([edges[(min(a, c), max(a, c))] for a, c in zip(tris[:, i], tris[:, j])])
                for c in range(3):
                    np.add.at(f, 3 * mid + c, trac[c] * area / 3)
    fixed = np.zeros(n, dtype=bool)
    value = np.zeros(n)
    supports = {k: dict(v) for k, v in supports.items()}
    for tris, comps in face_supports:
        tris = np.asarray(tris)
        on = set(tris.ravel().tolist())
        if order == 2:
            for i, j in ((0, 1), (1, 2), (0, 2)):
                on.update(edges[(min(a, c), max(a, c))] for a, c in zip(tris[:, i], tris[:, j]))
        for node in on:
            for c, v in comps.items():
                supports.setdefault(int(node), {}).setdefault(c, v)
    for node, comps in supports.items():
        for c, v in comps.items():
            fixed[3 * node + c] = True
            value[3 * node + c] = v
    free = ~fixed
    u = value.copy()
    rhs = f - stiff @ value
    kff = stiff[free][:, free].tocsc()
    u[free] = spla.splu(kff).solve(rhs[free])
    reaction = np.where(fixed, stiff @ u - f, 0.0)
    ue = u[dofs]
    strain_c = np.einsum("eqik,ek->eqi", b, ue)
    stress_q = np.einsum("eij,eqj->eqi", dmat, strain_c - eps_th[:, None])
    stress = np.einsum("eq,eqi->ei", w, stress_q) / w.sum(axis=1)[:, None]
    work_stress = float(np.einsum("eq,eqi,eqi->", w, stress_q, strain_c))
    return {"u": u.reshape(-1, 3), "stress": stress, "volume": w.sum(axis=1), "reaction": reaction.reshape(-1, 3),
            "force": f.reshape(-1, 3), "stress_work": work_stress, "nodes": allnodes, "elements": elems}


def tensor(voigt):
    """(..., 3, 3) symmetric stress tensors from Voigt (..., 6) stresses (xx, yy, zz, yz, xz, xy)."""
    s = np.empty(voigt.shape[:-1] + (3, 3))
    s[..., 0, 0], s[..., 1, 1], s[..., 2, 2] = voigt[..., 0], voigt[..., 1], voigt[..., 2]
    s[..., 1, 2] = s[..., 2, 1] = voigt[..., 3]
    s[..., 0, 2] = s[..., 2, 0] = voigt[..., 4]
    s[..., 0, 1] = s[..., 1, 0] = voigt[..., 5]
    return s


def von_mises(voigt):
    sx, sy, sz, syz, sxz, sxy = np.moveaxis(voigt, -1, 0)
    return np.sqrt(0.5 * ((sx - sy) ** 2 + (sy - sz) ** 2 + (sz - sx) ** 2) + 3 * (syz ** 2 + sxz ** 2 + sxy ** 2))


def principal(voigt):
    """Principal stresses in decreasing order (..., 3)."""
    return np.linalg.eigvalsh(tensor(voigt))[..., ::-1]


def box(lengths, divisions, origin=(0.0, 0.0, 0.0)):
    """A structured tetrahedral mesh of a box: each hexahedron split into six tetrahedra around its main
    diagonal (conforming across hexahedra). Returns (nodes (N, 3), tets (M, 4))."""
    nx, ny, nz = divisions
    xs = [origin[i] + np.linspace(0, lengths[i], divisions[i] + 1) for i in range(3)]
    grid = np.stack(np.meshgrid(*xs, indexing="ij"), axis=-1).reshape(-1, 3)

    def idx(i, j, k):
        return (i * (ny + 1) + j) * (nz + 1) + k

    tets = []
    paths = [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]
    for i in range(nx):
        for j in range(ny):
            for k in range(nz):
                for path in paths:
                    corner = [0, 0, 0]
                    verts = [idx(i, j, k)]
                    for axis in path:
                        corner[axis] = 1
                        verts.append(idx(i + corner[0], j + corner[1], k + corner[2]))
                    tets.append(verts)
    tets = np.array(tets)
    p = grid[tets]
    det = np.linalg.det(p[:, 1:] - p[:, :1])
    tets[det < 0] = tets[det < 0][:, [0, 2, 1, 3]]
    return grid, tets


def boundary_triangles(tets):
    """The boundary triangles of a tetrahedral mesh (faces used by one tetrahedron)."""
    faces = np.sort(np.concatenate([tets[:, [0, 1, 2]], tets[:, [0, 1, 3]], tets[:, [0, 2, 3]], tets[:, [1, 2, 3]]]),
                    axis=1)
    uniq, count = np.unique(faces, axis=0, return_counts=True)
    return uniq[count == 1]


def faces_on(nodes, tris, axis, value, tol=1e-12):
    """The boundary triangles lying on the plane x_axis = value."""
    return tris[np.all(np.abs(nodes[tris][:, :, axis] - value) <= tol, axis=1)]


def face_mean(result, tris, order=1):
    """The area-weighted mean displacement (3,) over boundary triangles (corner nodes): on P1 the corner
    mean of each triangle; on P2 the midside mean (the six-node triangle integrates corners to zero)."""
    nodes, u = result["nodes"], result["u"]
    tris = np.asarray(tris)
    p = nodes[tris]
    area = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
    if order == 1:
        per = u[tris].mean(axis=1)
    else:
        lookup = _edge_lookup(result)
        mids = np.stack([[lookup[(min(a, c), max(a, c))] for a, c in zip(tris[:, i], tris[:, j])]
                         for i, j in ((0, 1), (1, 2), (0, 2))], axis=1)
        per = u[mids].mean(axis=1)
    return (per * area[:, None]).sum(axis=0) / area.sum()


def _edge_lookup(result):
    elems = result["elements"]
    lookup = {}
    for k, (i, j) in enumerate(P2_EDGES):
        a, c = elems[:, i], elems[:, j]
        for x, y, mid in zip(np.minimum(a, c), np.maximum(a, c), elems[:, 4 + k]):
            lookup[(int(x), int(y))] = int(mid)
    return lookup
