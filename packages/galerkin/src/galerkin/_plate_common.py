# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Shared assembly of the Reissner-Mindlin plate solvers (galerkin.mindlin_plate, galerkin.laminated_plate).

Private: P2/P1 triangle geometry, the Duran-Liberman shear reduction, bending operators, supports, the
rigid-motion check and the refined sparse solve. Moved here unchanged from galerkin.mindlin_plate so that
the laminated plate reuses them; galerkin.mindlin_plate's results are byte-identical.
"""
from __future__ import annotations

from collections.abc import Mapping

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.sparse.csgraph import connected_components

SUPPORTS = ("clamped", "simply_supported", "simply_supported_soft")
#: a vertex whose hard simply supported edges turn by more than this (rad) is a corner: beta = 0 there
CORNER = np.pi / 6

#: the largest relative residual of a probe solve with which the factors of a symmetric order are used
SOUND = 1e-6
#: the largest relative change that one more round of refinement may make to an answer from factors with pivoting
SETTLED = 1e-6

# three-point edge-midpoint rule (degree 2) and seven-point rule (degree 5), barycentric
MID_RULE = (np.array([[0.0, 0.5, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]]), np.full(3, 1.0 / 3.0))
_a1, _b1 = 0.059715871789770, 0.470142064105115
_a2, _b2 = 0.797426985353087, 0.101286507323456
SEVEN_RULE = (np.array([[1 / 3, 1 / 3, 1 / 3], [_a1, _b1, _b1], [_b1, _a1, _b1], [_b1, _b1, _a1],
                         [_a2, _b2, _b2], [_b2, _a2, _b2], [_b2, _b2, _a2]]),
              np.array([0.225, *[0.132394152788506] * 3, *[0.125939180544827] * 3]))


def element_values(mesh, value, name, check):
    if isinstance(value, Mapping):
        values = mesh.by_region({k: float(v) for k, v in value.items()})
    else:
        values = np.full(mesh.num_triangles, float(np.asarray(value, dtype=float)))
    values = np.asarray(values, dtype=float)
    if not np.all(np.isfinite(values)) or not check(values):
        raise ValueError(f"{name} out of range")
    return values


class PlateGeometry:
    """Edges, barycentric gradients and the P2 / Whitney element data of a triangle mesh."""

    def __init__(self, mesh):
        p = np.asarray(mesh.nodes, dtype=float)
        t = np.asarray(mesh.triangles, dtype=int)
        if p.ndim != 2 or p.shape[1] != 2 or t.ndim != 2 or t.shape[1] != 3 or len(t) == 0:
            raise ValueError("mesh must be a 2D triangle mesh")
        x = p[t]                                                   # (T, 3, 2)
        j, l = (1, 2, 0), (2, 0, 1)                                # local edge k joins vertex j[k] -> l[k]
        d = x[:, l] - x[:, j]                                      # (T, 3, 2) edge vectors, opposite vertex k
        area2 = d[:, 2, 0] * (-d[:, 1, 1]) - d[:, 2, 1] * (-d[:, 1, 0])   # (x1 - x0) x (x2 - x0)
        if np.any(area2 <= 0) or not np.all(np.isfinite(area2)):
            raise ValueError("mesh has degenerate triangles")
        self.area = 0.5 * area2
        # grad lambda_k = perp(edge vector opposite k) / (2 A), perp(a) = (-a_y, a_x) rotated outward
        self.grad = np.stack([-d[..., 1], d[..., 0]], axis=-1) / area2[:, None, None]
        pairs = np.sort(np.stack([t[:, j], t[:, l]], axis=-1).reshape(-1, 2), axis=1)
        self.edges, inverse = np.unique(pairs, axis=0, return_inverse=True)
        self.tri_edges = inverse.reshape(-1, 3)
        self.d = d
        self.nodes, self.tri, self.x = p, t, x
        n, e = len(p), len(self.edges)
        self.n_p2 = n + e
        self.ndof = n + 2 * self.n_p2
        p2 = np.concatenate([t, n + self.tri_edges], axis=1)      # (T, 6) P2 node ids
        self.p2 = p2
        self.dofs = np.concatenate([t, n + p2, n + self.n_p2 + p2], axis=1)   # (T, 15)

    def p2_gradients(self, lam):
        """(T, Q, 6, 2) gradients of the six P2 basis functions at barycentric points lam (Q, 3)."""
        g = self.grad
        out = np.empty((len(g), len(lam), 6, 2))
        for i in range(3):
            out[:, :, i] = (4 * lam[:, i] - 1)[None, :, None] * g[:, None, i]
        for k, (a, b) in enumerate(((1, 2), (2, 0), (0, 1))):
            out[:, :, 3 + k] = 4 * (lam[:, a][None, :, None] * g[:, None, b] + lam[:, b][None, :, None] * g[:, None, a])
        return out

    def whitney(self, lam):
        """(T, Q, 3, 2) Whitney basis N_k = lambda_j grad lambda_l - lambda_l grad lambda_j at lam."""
        g = self.grad
        out = np.empty((len(g), len(lam), 3, 2))
        for k, (a, b) in enumerate(((1, 2), (2, 0), (0, 1))):
            out[:, :, k] = lam[:, a][None, :, None] * g[:, None, b] - lam[:, b][None, :, None] * g[:, None, a]
        return out

    def p2_points(self):
        """(N + E, 2) coordinates of the P2 nodes."""
        return np.concatenate([self.nodes, 0.5 * (self.nodes[self.edges[:, 0]] + self.nodes[self.edges[:, 1]])])


def shear_operator(geo):
    """(T, 3, 15) map from the element unknowns to the edge moments m_k = int beta.tau - (w_l - w_j)."""
    b = np.zeros((len(geo.tri), 3, 15))
    for k, (j, l) in enumerate(((1, 2), (2, 0), (0, 1))):
        b[:, k, j] += 1.0
        b[:, k, l] -= 1.0
        for comp in range(2):
            off = 3 + 6 * comp
            dk = geo.d[:, k, comp] / 6.0
            b[:, k, off + j] += dk
            b[:, k, off + l] += dk
            b[:, k, off + 3 + k] += 4.0 * dk
    return b


def bending_operator(grads):
    """(T, Q, 3, 12) map from (beta_x[6], beta_y[6]) to [k_xx, k_yy, 2 k_xy]."""
    shape = grads.shape[:2]
    b = np.zeros((*shape, 3, 12))
    b[..., 0, :6] = grads[..., 0]
    b[..., 1, 6:] = grads[..., 1]
    b[..., 2, :6] = grads[..., 1]
    b[..., 2, 6:] = grads[..., 0]
    return b


def bending_matrix(nu):
    """(T, 3, 3) dimensionless bending matrix for [k_xx, k_yy, 2 k_xy] (times D)."""
    c = np.zeros((len(nu), 3, 3))
    c[:, 0, 0] = c[:, 1, 1] = 1.0
    c[:, 0, 1] = c[:, 1, 0] = nu
    c[:, 2, 2] = (1.0 - nu) / 2.0
    return c


def tag_edges(mesh, tag, what):
    if tag not in mesh.boundary_edges:
        raise ValueError(f"{what}: unknown boundary_edges tag {tag!r}")
    return np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)


def plate_constraints(mesh, geo, supports, prescribed):
    """Fixed dofs with values, and rotated (tangent-only) rotation constraints."""
    n = len(geo.nodes)
    edge_index = {(int(a), int(b)): i for i, (a, b) in enumerate(geo.edges)}

    def mid(a, b):
        key = (min(a, b), max(a, b))
        if key not in edge_index:
            raise ValueError(f"boundary edge {key} is not an edge of the mesh")
        return n + edge_index[key]

    curves = {str(k): np.asarray(c, dtype=float) for k, (c, _) in (getattr(mesh, "boundary_curves", None) or {}).items()}
    p2 = geo.p2_points()
    fixed = {}                   # dof -> value
    w_kind, b_kind = {}, {}      # vertex -> strength, p2 node -> strength (0 prescribed, 1 clamped, 2 hard, 3 soft)
    tangents = {}                # p2 node -> list of unit edge tangents of hard simply supported edges
    for tag, kind in (supports or {}).items():
        if kind not in SUPPORTS:
            raise ValueError(f"supports[{tag!r}] must be one of {SUPPORTS}")
        strength = 1 + SUPPORTS.index(kind)
        for a, b in tag_edges(mesh, tag, "supports"):
            a, b = int(a), int(b)
            m = mid(a, b)
            for v in (a, b):
                w_kind[v] = min(w_kind.get(v, 9), strength)
            if kind != "simply_supported_soft":
                tau = geo.nodes[b] - geo.nodes[a]
                tau = tau / np.hypot(*tau)
                for node in (a, b, m):
                    b_kind[node] = min(b_kind.get(node, 9), strength)
                    if kind == "simply_supported":
                        if tag in curves:
                            # the edge lies on a recorded circle: the true tangent at the node's angle
                            radial = p2[node] - curves[tag]
                            tangents.setdefault(node, []).append(np.array([-radial[1], radial[0]]) / np.hypot(*radial))
                        else:
                            tangents.setdefault(node, []).append(tau)
    values_w, values_b = {}, {}
    for tag, pair in (prescribed or {}).items():
        if not (isinstance(pair, tuple) and len(pair) == 2 and all(callable(f) for f in pair)):
            raise ValueError(f"prescribed[{tag!r}] must be (deflection callable, rotation callable)")
        e = tag_edges(mesh, tag, "prescribed")
        verts = np.unique(e)
        mids = np.array([mid(int(a), int(b)) for a, b in e], dtype=int)
        nodes = np.concatenate([verts, mids])
        pts = geo.p2_points()[nodes]
        wv = np.asarray(pair[0](geo.nodes[verts]), dtype=float).reshape(len(verts))
        bv = np.asarray(pair[1](pts), dtype=float).reshape(len(nodes), 2)
        if not (np.all(np.isfinite(wv)) and np.all(np.isfinite(bv))):
            raise ValueError(f"prescribed[{tag!r}] returned non-finite values")
        for v, val in zip(verts, wv):
            w_kind[int(v)] = 0
            values_w[int(v)] = val
        for node, val in zip(nodes, bv):
            b_kind[int(node)] = 0
            values_b[int(node)] = val
    for v, s in w_kind.items():
        fixed[v] = values_w.get(v, 0.0) if s == 0 else 0.0
    rotated = {}                 # p2 node -> unit tangent whose component of beta is held at 0
    for node, s in b_kind.items():
        bx, by = n + node, n + geo.n_p2 + node
        if s == 0:
            fixed[bx], fixed[by] = values_b[node]
        elif s == 1:
            fixed[bx] = fixed[by] = 0.0
        else:
            ts = tangents[node]
            ref = ts[0]
            aligned = [t if t @ ref >= 0 else -t for t in ts]
            corner = any(abs(np.arctan2(ref[0] * t[1] - ref[1] * t[0], ref @ t)) > CORNER for t in aligned)
            if corner:
                fixed[bx] = fixed[by] = 0.0
            else:
                tau = np.sum(aligned, axis=0)
                rotated[node] = tau / np.hypot(*tau)
    return fixed, rotated


def check_rigid(geo, fixed, rotated):
    """ValueError when the supports leave a rigid motion (w = c, or w = x with beta = e_x, ...) free."""
    n = len(geo.nodes)
    adj = sp.coo_matrix((np.ones(geo.tri.size), (np.repeat(np.arange(len(geo.tri)), 3), geo.tri.ravel())),
                        shape=(len(geo.tri), n)).tocsr()
    count, label = connected_components(adj.T @ adj, directed=False)
    p2 = geo.p2_points()
    p2_label = np.concatenate([label, label[geo.edges[:, 0]]])
    for comp in range(count):
        rows = []
        for dof, _ in fixed.items():
            if dof < n:
                if label[dof] == comp:
                    rows.append([1.0, p2[dof, 0], p2[dof, 1]])
            else:
                node = (dof - n) % geo.n_p2
                if p2_label[node] == comp:
                    rows.append([0.0, 1.0, 0.0] if dof - n < geo.n_p2 else [0.0, 0.0, 1.0])
        for node, tau in rotated.items():
            if p2_label[node] == comp:
                rows.append([0.0, tau[0], tau[1]])
        if not rows or np.linalg.matrix_rank(np.asarray(rows)) < 3:
            first = int(np.flatnonzero(label == comp)[0])
            raise ValueError(f"supports leave a rigid motion of the plate free (the part containing node {first}): "
                             "hold the deflection at three non-collinear points or clamp or simply support edges")


def pressure_load(geo, mesh, gauge_pressure):
    f = np.zeros(len(geo.nodes))
    if gauge_pressure is None:
        return f
    if callable(gauge_pressure):
        lam, wq = SEVEN_RULE
        pts = np.einsum("qa,tac->tqc", lam, geo.x).reshape(-1, 2)
        p = np.asarray(gauge_pressure(pts), dtype=float)
        if p.shape != (len(pts),) or not np.all(np.isfinite(p)):
            raise ValueError("gauge_pressure callable must return finite values of shape (Q,)")
        q = -p.reshape(len(geo.tri), len(wq))
        fe = np.einsum("q,tq,qa->ta", wq, q, lam) * geo.area[:, None]
    else:
        q = -element_values(mesh, gauge_pressure, "gauge_pressure", lambda v: True)
        fe = np.repeat((q * geo.area / 3.0)[:, None], 3, axis=1)
    np.add.at(f, geo.tri, fe)
    return f


_SPLIT = 134217729.0                                    # 2^27 + 1 (Veltkamp)


def _two_sum(a, b):
    s = a + b
    z = s - a
    return s, (a - (s - z)) + (b - z)


def _two_product(a, b):
    p = a * b
    ca, cb = _SPLIT * a, _SPLIT * b
    ah, bh = ca - (ca - a), cb - (cb - b)
    al, bl = a - ah, b - bh
    return p, ((ah * bh - p) + ah * bl + al * bh) + al * bl


def compensated_residual(matrix, x, rhs):
    """rhs - matrix @ x as if accumulated in twice the working precision (Ogita-Rump-Oishi Dot2 per row),
    in plain float64 arithmetic so that it behaves alike on every platform and BLAS kernel."""
    a = matrix.tocsr()
    lengths = np.diff(a.indptr)
    s = np.array(rhs, dtype=float, copy=True)
    c = np.zeros_like(s)
    for k in range(int(lengths.max(initial=0))):
        rows = np.flatnonzero(lengths > k)
        at = a.indptr[rows] + k
        p, ep = _two_product(-a.data[at], x[a.indices[at]])
        s[rows], es = _two_sum(s[rows], p)
        c[rows] += es + ep
    return s + c


def solve_refined(matrix, rhs):
    """The solution of a symmetric positive definite system, refined (``refine``).

    The factors are taken in a symmetric order, which fills in less than the default one, after the diagonal is scaled to
    one, so that deflections and rotations are alike at any length. When they cannot be trusted the matrix is
    factorized with pivoting (``solve_pivoted``).

    The transverse shear strain is a near-cancellation of beta and grad w for thin plates, so its
    rounding error grows like (span/thickness)^2. Refinement with a working-precision residual leaves an
    error of that size that depends on the BLAS kernel (about 1e-10 of the rotation at span/thickness
    1000); the compensated residual takes it to the error of the assembled system itself.
    """
    diagonal = matrix.diagonal()
    scale = 1.0 / np.sqrt(np.where(diagonal > 0.0, diagonal, 1.0))
    scaling = sp.diags(scale)
    scaled = (scaling @ matrix @ scaling).tocsr()
    factored = symmetric_factor(0.5 * (scaled + scaled.T), SOUND)
    del scaled
    if factored is None or factored[1]:
        return solve_pivoted(matrix, rhs, scale, len(rhs), "plate")
    lu = factored[0]
    return refine(lambda b: scale * lu.solve(scale * b), matrix, rhs)


def solve_pivoted(matrix, rhs, scale, size, what):
    """The refined solution from the factors of diag(scale) matrix diag(scale) with pivoting. Unscaled, the stiffness of a
    rotation is so much smaller than that of a displacement at small lengths that the pivots would lose it. ValueError
    when the first ``size`` unknowns, those of the ``what``, still do not settle."""
    scaling = sp.diags(scale)
    lu = spla.splu((scaling @ matrix @ scaling).tocsc())

    def solve(b):
        return scale * lu.solve(scale * b)

    x = refine(solve, matrix, rhs)
    left = solve(compensated_residual(matrix, x, rhs))                          # what one more round would change
    if not np.linalg.norm((left / scale)[:size]) <= SETTLED * np.linalg.norm((x / scale)[:size]):
        raise ValueError(f"the {what} equations are too ill-conditioned to solve in double precision: the answer changes with "
                         f"every round of refinement. The {what} is very thin for its size; use a larger thickness")
    return x


def symmetric_factor(matrix, trusted):
    """``(the LU factors of a symmetric matrix, its number of negative eigenvalues)`` in a symmetric fill-reducing order
    without pivoting, or None when the pivots cannot be trusted: when a probe solve leaves a relative residual above
    ``trusted``.

    With one order for rows and columns the pivots are those of L D L^T, so their signs count the eigenvalues'."""
    try:
        lu = spla.splu(matrix.tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options={"SymmetricMode": True})
    except RuntimeError:
        return None
    pivots = lu.U.diagonal()
    if not (np.array_equal(lu.perm_r, lu.perm_c) and np.all(np.isfinite(pivots)) and np.all(pivots)):
        return None
    probe = np.random.default_rng(1).standard_normal(len(pivots))
    if not np.linalg.norm(matrix @ lu.solve(probe) - probe) <= trusted * np.linalg.norm(probe):
        return None
    return lu, int(np.count_nonzero(pivots < 0))


def refine(solve, matrix, rhs, steps=3):
    """``solve(rhs)`` refined, where ``solve`` applies a factorization of ``matrix``.

    Up to ``steps`` rounds with the working-precision residual (stops when the residual stops falling),
    then up to ``steps`` rounds with a compensated residual, stopping when the correction stops shrinking.
    """
    x = solve(rhs)
    r = rhs - matrix @ x
    norm = np.linalg.norm(r)
    for _ in range(steps):
        x_new = x + solve(r)
        r_new = rhs - matrix @ x_new
        norm_new = np.linalg.norm(r_new)
        if not norm_new < norm:
            break
        x, r, norm = x_new, r_new, norm_new
    previous = np.inf
    for _ in range(steps):
        dx = solve(compensated_residual(matrix, x, rhs))
        size = np.linalg.norm(dx)
        if not size < previous:
            break
        x, previous = x + dx, size
        if size <= 1e-17 * np.linalg.norm(x):
            break
    return x
