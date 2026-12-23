# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Current-configuration mortar geometry of 2D segment pairs, with exact derivatives (package-private).

In 2D a mortar piece is the overlap of one straight slave segment x1 -> x2 and the projection of one straight master
segment y1 -> y2 along the slave segment normal. With xi the slave coordinate in [0, 1] (s = xi L), the master end k
projects to alpha_k = (y_k - x1) . (x2 - x1) / L^2 and the piece is [xi0, xi1] = [max(0, min alpha), min(1, max
alpha)]. On the piece the slave shape functions are phi = (1 - xi, xi) and the master ones psi = (1 - r, r) with
r = (xi - alpha_1) / (alpha_2 - alpha_1), so with I_k = int xi^k dxi over the piece

    D_jk = L int phi_j phi_k dxi,   M_jl = L int phi_j psi_l dxi,   W_j = L int phi_j dxi,
    gap_j = n . (sum_l M_jl y_l - sum_k D_jk x_k),
    s_j = sum_k D_jk dx_k - sum_l M_jl dy_l,

are polynomials and quotients of alpha_1, alpha_2, xi0, xi1 and L (n = sign (d_y, -d_x) / L, d = x2 - x1, the sign
fixed per slave edge so that n points out of the slave body). gap_j is the weighted normal gap int phi_j (y - x) . n
ds (positive open), s_j the mortar-weighted relative motion since a datum (dx = x - xbar, dy = y - ybar). Which of
0, alpha_1, alpha_2 bounds the piece below and which of 1, alpha_1, alpha_2 above is the piece's topology; on each
topology the quantities are smooth, and they are continuous across a change (the piece shrinks to zero length).

The value, gradient and Hessian over the local degrees of freedom (x1, x2, y1, y2: 8, or 4 for a rigid master) are
those of these closed-form expressions, differentiated by the product, quotient and square-root rules (the small
``Taylor2`` type below carries a value, its gradient and its Hessian through them); nothing is clipped or sampled.
"""
import numpy as np


class Taylor2:
    """Values (P,), gradients (P, n) and Hessians (P, n, n) (None at order 1) of P scalar functions of n variables,
    carried through +, -, *, / and sqrt by the product, quotient and chain rules."""

    __slots__ = ("v", "g", "h")

    def __init__(self, v, g, h):
        self.v, self.g, self.h = v, g, h

    @staticmethod
    def constant(v, like):
        v = np.broadcast_to(np.asarray(v, float), like.v.shape).copy()
        return Taylor2(v, np.zeros_like(like.g), None if like.h is None else np.zeros_like(like.h))

    def _lift(self, other):
        return other if isinstance(other, Taylor2) else Taylor2.constant(other, self)

    def __add__(self, other):
        o = self._lift(other)
        return Taylor2(self.v + o.v, self.g + o.g, None if self.h is None else self.h + o.h)

    __radd__ = __add__

    def __neg__(self):
        return Taylor2(-self.v, -self.g, None if self.h is None else -self.h)

    def __sub__(self, other):
        return self + (-self._lift(other))

    def __rsub__(self, other):
        return self._lift(other) - self

    def __mul__(self, other):
        if not isinstance(other, Taylor2):
            c = np.asarray(other, float)
            return Taylor2(self.v * c, self.g * c[..., None] if c.ndim else self.g * c,
                           None if self.h is None else (self.h * c[..., None, None] if c.ndim else self.h * c))
        h = None
        if self.h is not None:
            cross = self.g[:, :, None] * other.g[:, None, :]
            h = (self.v[:, None, None] * other.h + other.v[:, None, None] * self.h + cross
                 + np.swapaxes(cross, 1, 2))
        return Taylor2(self.v * other.v, self.v[:, None] * other.g + other.v[:, None] * self.g, h)

    __rmul__ = __mul__

    def reciprocal(self):
        v = 1.0 / self.v
        g = -self.g * (v * v)[:, None]
        h = None
        if self.h is not None:
            h = (-self.h * (v * v)[:, None, None]
                 + 2 * (v * v * v)[:, None, None] * self.g[:, :, None] * self.g[:, None, :])
        return Taylor2(v, g, h)

    def __truediv__(self, other):
        if not isinstance(other, Taylor2):
            return self * (1.0 / np.asarray(other, float))
        return self * other.reciprocal()

    def __rtruediv__(self, other):
        return self.reciprocal() * other

    def sqrt(self):
        r = np.sqrt(self.v)
        g = self.g / (2 * r)[:, None]
        h = None
        if self.h is not None:
            h = self.h / (2 * r)[:, None, None] - self.g[:, :, None] * self.g[:, None, :] / (4 * r ** 3)[:, None, None]
        return Taylor2(r, g, h)

    @staticmethod
    def where(mask, a, b):
        h = None if a.h is None else np.where(mask[:, None, None], a.h, b.h)
        return Taylor2(np.where(mask, a.v, b.v), np.where(mask[:, None], a.g, b.g), h)


def _variables(values, n, offset, order):
    """Taylor2 of the coordinates values (P, 2): variables offset, offset + 1 of n."""
    out = []
    for c in range(2):
        g = np.zeros((len(values), n))
        g[:, offset + c] = 1.0
        out.append(Taylor2(np.asarray(values[:, c], float), g, np.zeros((len(values), n, n)) if order == 2 else None))
    return out


def topology(X, Y):
    """Per pair (P,): the lower bound label (0: xi = 0, 1: alpha_1, 2: alpha_2) and upper (0: xi = 1, 1, 2) of the
    piece, and alpha (P, 2), from the values alone."""
    d = X[:, 1] - X[:, 0]
    L2 = np.einsum("pi,pi->p", d, d)
    alpha = np.einsum("pki,pi->pk", Y - X[:, None, 0], d) / L2[:, None]
    low = np.where(np.minimum(alpha[:, 0], alpha[:, 1]) > 0, np.where(alpha[:, 0] <= alpha[:, 1], 1, 2), 0)
    high = np.where(np.maximum(alpha[:, 0], alpha[:, 1]) < 1, np.where(alpha[:, 0] >= alpha[:, 1], 1, 2), 0)
    return low, high, alpha


def segment_pairs(X, Y, sign, *, rigid, order, dx=None, dy=None, datum=None):
    """Mortar quantities of P segment pairs as Taylor2 over the local DOFs (x1, x2[, y1, y2]).

    X, Y: (P, 2, 2) current slave and master segment ends; sign (P,): +1 or -1, so that n = sign (d_y, -d_x) / L
    is the slave body's outward normal; rigid: the master positions are data (4 local DOFs); order 1 or 2;
    dx, dy: (P, 2, 2) the increments x - xbar, y - ybar since the slip datum (or None: no slip); or datum = (Xbar,
    Ybar), the segment ends at the datum: the increments are then measured in the frame that turns with the slave
    segment, dx_k = (x_k - x_1) - R (xbar_k - xbar_1), dy_l = (y_l - x_1) - R (ybar_l - xbar_1), R the rotation of
    the slave segment from the datum to now (a function of x_1, x_2), so that a superposed rigid motion gives no
    slip.
    Returns dict gap (2,), W (2,), D (2, 2), M (2, 2) and, with dx, s (2, 2) [node j][component] of Taylor2, and
    the topology labels (low, high).
    """
    X, Y = np.asarray(X, float), np.asarray(Y, float)
    n = 4 if rigid else 8
    x1 = _variables(X[:, 0], n, 0, order)
    x2 = _variables(X[:, 1], n, 2, order)
    if rigid:
        proto = x1[0]
        y1 = [Taylor2.constant(Y[:, 0, c], proto) for c in range(2)]
        y2 = [Taylor2.constant(Y[:, 1, c], proto) for c in range(2)]
    else:
        y1 = _variables(Y[:, 0], n, 4, order)
        y2 = _variables(Y[:, 1], n, 6, order)
    d = [x2[c] - x1[c] for c in range(2)]
    L2 = d[0] * d[0] + d[1] * d[1]
    L = L2.sqrt()
    inv_L2 = L2.reciprocal()
    alpha = [((y[0] - x1[0]) * d[0] + (y[1] - x1[1]) * d[1]) * inv_L2 for y in (y1, y2)]
    low, high, _ = topology(X, Y)
    zero, one = Taylor2.constant(0.0, L), Taylor2.constant(1.0, L)
    xi0 = Taylor2.where(low == 0, zero, Taylor2.where(low == 1, alpha[0], alpha[1]))
    xi1 = Taylor2.where(high == 0, one, Taylor2.where(high == 1, alpha[0], alpha[1]))
    sq0, sq1 = xi0 * xi0, xi1 * xi1
    I0 = xi1 - xi0
    I1 = (sq1 - sq0) * 0.5
    I2 = (sq1 * xi1 - sq0 * xi0) * (1.0 / 3.0)
    D11 = L * (I0 - 2.0 * I1 + I2)
    D12 = L * (I1 - I2)
    D22 = L * I2
    W1 = L * (I0 - I1)
    W2 = L * I1
    inv_den = (alpha[1] - alpha[0]).reciprocal()
    M12 = L * ((I1 - I2) - alpha[0] * (I0 - I1)) * inv_den
    M22 = L * (I2 - alpha[0] * I1) * inv_den
    D = [[D11, D12], [D12, D22]]
    M = [[W1 - M12, M12], [W2 - M22, M22]]
    W = [W1, W2]
    normal = [d[1] * sign / L, d[0] * (-sign) / L]
    xs, ys = (x1, x2), (y1, y2)
    gap = []
    for j in range(2):
        rel = [M[j][0] * ys[0][c] + M[j][1] * ys[1][c] - D[j][0] * xs[0][c] - D[j][1] * xs[1][c] for c in range(2)]
        gap.append(normal[0] * rel[0] + normal[1] * rel[1])
    out = dict(gap=gap, W=W, D=D, M=M, labels=(low, high))
    if datum is not None:
        Xb, Yb = (np.asarray(v, float) for v in datum)
        db = Xb[:, 1] - Xb[:, 0]
        nb = np.linalg.norm(db, axis=1)
        inv = L.reciprocal() * (1.0 / nb)
        cos = (d[0] * db[:, 0] + d[1] * db[:, 1]) * inv
        sin = (d[1] * db[:, 0] - d[0] * db[:, 1]) * inv

        def turned(v):                                         # R v for the datum vectors v (P, 2)
            return [cos * v[:, 0] - sin * v[:, 1], sin * v[:, 0] + cos * v[:, 1]]

        ix, iy = [], []
        for k in range(2):
            r = turned(Xb[:, k] - Xb[:, 0])
            ix.append([xs[k][c] - xs[0][c] - r[c] for c in range(2)])
            r = turned(Yb[:, k] - Xb[:, 0])
            iy.append([ys[k][c] - xs[0][c] - r[c] for c in range(2)])
        out["s"] = [[D[j][0] * ix[0][c] + D[j][1] * ix[1][c] - M[j][0] * iy[0][c] - M[j][1] * iy[1][c]
                     for c in range(2)] for j in range(2)]
    elif dx is not None:
        dx, dy = np.asarray(dx, float), np.asarray(dy, float)
        # the increments carry the derivatives of x and y (xbar, ybar are data)
        ix = [[Taylor2(dx[:, k, c], xs[k][c].g, xs[k][c].h) for c in range(2)] for k in range(2)]
        iy = [[Taylor2(dy[:, k, c], ys[k][c].g, ys[k][c].h) for c in range(2)] for k in range(2)]
        out["s"] = [[D[j][0] * ix[0][c] + D[j][1] * ix[1][c] - M[j][0] * iy[0][c] - M[j][1] * iy[1][c]
                     for c in range(2)] for j in range(2)]
    return out


def candidate_pairs(xs, edges, sign, master_points, master_normals, where="", master_names=None):
    """Eligible (slave edge, master segment) pairs at the current positions.

    xs: slave body positions; edges (E, 2) slave edges; sign (E,) their normal signs; master_points (S, 2, 2) the
    current master segments; master_normals (S, 2) their outward normals, or None for a rigid master (no facing
    test). A pair is eligible when the master faces the slave (n_m . n < 0, elastic masters) and its projection
    overlaps the slave edge by a positive length. Raises ValueError when two eligible master segments overlap in
    projection on one slave edge (a folded or doubled master; the piece of one segment pair is then not the
    mortar piece); the message names the slave edge by its nodes and the two master segments by master_names
    (one text per segment; default "master segment k").
    Returns (slave edge index (P,), master segment index (P,)).
    """
    a, b = xs[edges[:, 0]], xs[edges[:, 1]]
    d = b - a
    L2 = np.einsum("ei,ei->e", d, d)
    n = sign[:, None] * np.column_stack([d[:, 1], -d[:, 0]]) / np.sqrt(L2)[:, None]
    # alpha[e, s, k] = (y_sk - a_e) . d_e / L2_e, formed as one matrix product
    proj = (master_points.reshape(-1, 2) @ d.T).reshape(len(master_points), 2, len(d))      # (S, 2, E)
    base = np.einsum("ei,ei->e", a, d)
    a0 = (proj[:, 0, :].T - base[:, None]) / L2[:, None]
    a1 = (proj[:, 1, :].T - base[:, None]) / L2[:, None]
    lo, hi = np.minimum(a0, a1), np.maximum(a0, a1)
    ok = (np.minimum(hi, 1.0) > np.maximum(lo, 0.0)) & (hi > lo)
    if master_normals is not None:
        ok &= n @ master_normals.T < 0
    e_idx, m_idx = np.nonzero(ok)
    if len(e_idx) > 1:
        # per slave edge, in the order of the lower ends: a segment overlaps an earlier one when its lower end lies
        # below the furthest upper end before it (a cumulative maximum, offset by 2 per edge to stay within it)
        lo_c, hi_c = np.clip(lo[e_idx, m_idx], 0, 1), np.clip(hi[e_idx, m_idx], 0, 1)
        order = np.lexsort((lo_c, e_idx))
        eo, lo_o, hi_o = e_idx[order], lo_c[order] + 2 * e_idx[order], hi_c[order] + 2 * e_idx[order]
        reach = np.maximum.accumulate(hi_o)
        clash = np.flatnonzero((eo[1:] == eo[:-1]) & (lo_o[1:] < reach[:-1] - 1e-12))
        if len(clash):
            k = int(clash[0]) + 1
            e = int(eo[k])
            before = np.flatnonzero(eo[:k] == e)
            first = int(m_idx[order][before[np.argmax(hi_o[before])]])
            second = int(m_idx[order][k])
            names = [f"master segment {v}" if master_names is None else master_names[v] for v in (first, second)]
            i, j = (int(v) for v in edges[e])
            raise ValueError(f"{where}{names[0]} and {names[1]} overlap in projection on the slave edge of nodes "
                             f"{i} and {j} (a folded or doubled master); the finite-strain solvers refuse it (the "
                             "large-sliding solvers pair the smaller gap instead): give a master whose projection "
                             "onto each slave edge does not fold; leave the walls of a rigid punch out of its "
                             "polyline (the slave surface wraps the punch's corners onto them)")
    return e_idx, m_idx


def nodal_tangents(xs, ring, ring_edges, edge_sign, order=1):
    """Unit nodal tangents t_j = (n_y, -n_x) of the length-weighted average normal n_j, as Taylor2 over the ring DOFs.

    ring (m, 3): node indices of the ring of each slave node (padded with -1); ring_edges (m, 2, 2): per incident
    edge the ring slots of its first and second node (-1 padding); edge_sign (m, 2): the normal sign of the edge
    (0 for padding). Sum_e L_e n_e = sum_e sign_e (d_y, -d_x) is linear in the positions. Returns (t_x, t_y) Taylor2
    over 6 variables (ring slot r, component c -> 2 r + c).
    """
    pos = xs[np.where(ring < 0, 0, ring)]                                   # (m, 3, 2)
    var = [_variables(pos[:, r], 6, 2 * r, order) for r in range(3)]
    proto = var[0][0]
    N = [Taylor2.constant(0.0, proto), Taylor2.constant(0.0, proto)]
    for k in range(ring_edges.shape[1]):
        sgn = edge_sign[:, k].astype(float)
        if not np.any(sgn):
            continue
        ia = np.where(ring_edges[:, k, 0] < 0, 0, ring_edges[:, k, 0])
        ib = np.where(ring_edges[:, k, 1] < 0, 0, ring_edges[:, k, 1])
        d = []
        for c in range(2):
            ya = Taylor2.where(ia == 0, var[0][c], Taylor2.where(ia == 1, var[1][c], var[2][c]))
            yb = Taylor2.where(ib == 0, var[0][c], Taylor2.where(ib == 1, var[1][c], var[2][c]))
            d.append(yb - ya)
        N[0] = N[0] + d[1] * sgn
        N[1] = N[1] + d[0] * (-sgn)
    inv = (N[0] * N[0] + N[1] * N[1]).sqrt().reciprocal()
    nx, ny = N[0] * inv, N[1] * inv
    return ny, -nx
