# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Current-configuration mortar geometry of 3D contact and its exact first and second derivatives.

Private support of ``galerkin.contact3d``'s large-sliding solvers. A slave face (current corners x_a) and a
master face (current corners y_b) are paired by projecting the master along the slave face normal onto the slave
plane and clipping (Sutherland-Hodgman, as ``contact3d._mortar``). The clip topology (which polygon vertices are
slave corners, projected master corners or edge intersections, in which order) is decided from the values; with
the topology fixed, every integral is a smooth function of the corner positions and is evaluated here on
``Jet`` values that carry the gradient and the Hessian with respect to the local degrees of freedom (9 slave,
then 9 master unless the master is rigid). This is the chain rule evaluated exactly (forward-mode second-order
differentiation), not a finite-difference approximation.
"""
from __future__ import annotations

import numpy as np

# three-point degree-2 rule on a triangle (barycentric points, equal weights 1/3)
_BETA = np.array([[2 / 3, 1 / 6, 1 / 6], [1 / 6, 2 / 3, 1 / 6], [1 / 6, 1 / 6, 2 / 3]])


class Jet:
    """Values with gradients and Hessians over n local DOFs: v (S), g (S + (n,)), h (S + (n, n)) or None (zero).

    ``order`` 1 carries gradients only (h is always None), order 2 also Hessians. Leading shapes broadcast as numpy
    arrays do; indexing applies to the leading axes.
    """
    __slots__ = ("v", "g", "h", "order")

    def __init__(self, v, g, h=None, order=2):
        self.v, self.g, self.h, self.order = v, g, (h if order == 2 else None), order

    @staticmethod
    def constant(v, n, order):
        v = np.asarray(v, float)
        return Jet(v, np.zeros(v.shape + (n,)), None, order)

    @staticmethod
    def variables(values, offset, n, order):
        """Identity jets of an (..., 3) array of positions, DOF offset + 3 * index + component (C order)."""
        values = np.asarray(values, float)
        lead = values.shape
        g = np.zeros(lead + (n,))
        count = int(np.prod(lead[1:]))
        flat = g.reshape(lead[0], count, n)
        flat[:, np.arange(count), offset + np.arange(count)] = 1.0
        return Jet(values, g, None, order)

    # -- structure
    def _key(self, key):
        """A key over the leading axes, with an Ellipsis expanded so it never reaches the derivative axes."""
        key = key if isinstance(key, tuple) else (key,)
        if any(k is Ellipsis for k in key):
            real = sum(1 for k in key if k is not None and k is not Ellipsis)
            i = next(i for i, k in enumerate(key) if k is Ellipsis)
            key = key[:i] + (slice(None),) * (self.v.ndim - real) + key[i + 1:]
        return key

    def __getitem__(self, key):
        key = self._key(key)
        return Jet(self.v[key], self.g[key], None if self.h is None else self.h[key], self.order)

    @property
    def shape(self):
        return self.v.shape

    def _axis(self, axis, extra=0):
        nd = self.v.ndim + extra
        return axis + nd if axis < 0 else axis

    def full(self):
        """g and h broadcast to the leading shape of v (h materialised as zeros when None and order 2)."""
        n = self.g.shape[-1]
        g = np.broadcast_to(self.g, self.v.shape + (n,))
        h = None
        if self.order == 2:
            h = np.zeros(self.v.shape + (n, n)) if self.h is None else np.broadcast_to(self.h, self.v.shape + (n, n))
        return g, h

    def expand(self, axis):
        """Insert a unit leading axis at ``axis`` (counted among the leading axes; negative from the end)."""
        a = self._axis(axis, 1)
        return Jet(np.expand_dims(self.v, a), np.expand_dims(self.g, a),
                   None if self.h is None else np.expand_dims(self.h, a), self.order)

    @staticmethod
    def stack(jets, axis):
        """Stack jets along a new leading axis (shapes broadcast to a common one first)."""
        order = jets[0].order
        shape = np.broadcast_shapes(*[j.v.shape for j in jets])
        a = axis + len(shape) + 1 if axis < 0 else axis
        vs, gs, hs = [], [], []
        any_h = order == 2 and any(j.h is not None for j in jets)
        for j in jets:
            v = np.broadcast_to(j.v, shape)
            n = j.g.shape[-1]
            vs.append(v)
            gs.append(np.broadcast_to(j.g, shape + (n,)))
            if any_h:
                hs.append(np.zeros(shape + (n, n)) if j.h is None else np.broadcast_to(j.h, shape + (n, n)))
        return Jet(np.stack(vs, axis=a), np.stack(gs, axis=a), np.stack(hs, axis=a) if any_h else None, order)

    def reshape(self, shape):
        """Reshape the leading axes."""
        g, h = self.full()
        n = self.g.shape[-1]
        return Jet(self.v.reshape(shape), g.reshape(tuple(shape) + (n,)),
                   None if self.h is None else h.reshape(tuple(shape) + (n, n)), self.order)

    @staticmethod
    def concat(jets):
        """Concatenate along the first leading axis."""
        order = jets[0].order
        parts = [j.full() for j in jets]
        any_h = order == 2 and any(j.h is not None for j in jets)
        h = None
        if any_h:
            h = np.concatenate([ph if ph is not None else np.zeros(j.v.shape + (j.g.shape[-1],) * 2)
                                for j, (_, ph) in zip(jets, parts)])
        return Jet(np.concatenate([j.v for j in jets]), np.concatenate([pg for pg, _ in parts]), h, order)

    def take(self, index):
        """Fancy-index the leading axes with a tuple of integer arrays."""
        return self[index]

    def sum(self, axis):
        a = self._axis(axis)
        g, h = self.full()
        return Jet(self.v.sum(axis=a), g.sum(axis=a), None if self.h is None else h.sum(axis=a), self.order)

    def segment_sum(self, index, count):
        """Sum over the first axis into ``count`` bins given by ``index``."""
        g, h = self.full()
        v = np.zeros((count,) + self.v.shape[1:])
        np.add.at(v, index, self.v)
        gg = np.zeros((count,) + g.shape[1:])
        np.add.at(gg, index, g)
        hh = None
        if self.h is not None:
            hh = np.zeros((count,) + h.shape[1:])
            np.add.at(hh, index, h)
        return Jet(v, gg, hh, self.order)

    # -- arithmetic
    def __add__(self, other):
        if isinstance(other, Jet):
            return Jet(self.v + other.v, self.g + other.g, _hsum(self.h, other.h), self.order)
        return Jet(self.v + np.asarray(other, float), self.g, self.h, self.order)

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.v, -self.g, None if self.h is None else -self.h, self.order)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        if isinstance(other, Jet):
            a, b = self, other
            v = a.v * b.v
            g = a.g * b.v[..., None] + b.g * a.v[..., None]
            h = None
            if self.order == 2:
                h = a.g[..., :, None] * b.g[..., None, :]
                h = h + np.swapaxes(h, -1, -2)
                if a.h is not None:
                    h = h + a.h * b.v[..., None, None]
                if b.h is not None:
                    h = h + b.h * a.v[..., None, None]
            return Jet(v, g, h, self.order)
        o = np.asarray(other, float)
        return Jet(self.v * o, self.g * o[..., None], None if self.h is None else self.h * o[..., None, None],
                   self.order)

    __rmul__ = __mul__

    def reciprocal(self):
        r = 1.0 / self.v
        g = -self.g * (r * r)[..., None]
        h = None
        if self.order == 2:
            h = 2.0 * (r ** 3)[..., None, None] * (self.g[..., :, None] * self.g[..., None, :])
            if self.h is not None:
                h = h - self.h * (r * r)[..., None, None]
        return Jet(r, g, h, self.order)

    def __truediv__(self, other):
        if isinstance(other, Jet):
            return self * other.reciprocal()
        return self * (1.0 / np.asarray(other, float))

    def __rtruediv__(self, other):
        return self.reciprocal() * other

    def sqrt(self):
        s = np.sqrt(self.v)
        g = self.g / (2.0 * s)[..., None]
        h = None
        if self.order == 2:
            h = -(self.g[..., :, None] * self.g[..., None, :]) / (4.0 * s ** 3)[..., None, None]
            if self.h is not None:
                h = h + self.h / (2.0 * s)[..., None, None]
        return Jet(s, g, h, self.order)


def _hsum(a, b):
    if a is None:
        return b
    if b is None:
        return a
    return a + b


# ----------------------------------------------------------------------------- small vector helpers on jets

def dot(a, b):
    """Dot product over the last leading axis of two jets (or a jet and an array)."""
    return (a * b).sum(axis=-1)


def cross3(a, b):
    """Cross product of jets whose last leading axis has length 3."""
    comps = []
    for i, j in ((1, 2), (2, 0), (0, 1)):
        comps.append(a[..., i] * b[..., j] - a[..., j] * b[..., i])
    return Jet.stack(comps, axis=-1)


def cross2(a, b):
    """2D cross product (scalar) of jets whose last leading axis has length 2."""
    return a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]


def norm(a):
    return dot(a, a).sqrt()


def scale_vec(a, s):
    """a (..., k) times scalar jet s (...)."""
    return a * s.expand(-1) if isinstance(s, Jet) else a * np.asarray(s)[..., None]


# ----------------------------------------------------------------------------- the clip topology (values only)

def _clip_labels(mq, tri):
    """Sutherland-Hodgman of the counterclockwise projected master triangle mq (3, 2) by the counterclockwise
    slave triangle tri (3, 2), with each output vertex labelled by its provenance.

    Labels: a (0..2) slave corner a; 3 + b master corner b (counterclockwise order); 6 + 3 e + b the intersection of
    slave edge e (corners e -> e + 1) with master edge b (corners b -> b + 1). Returns (labels, coordinates) or
    ([], None) when the overlap is empty or degenerate. Plain floats: this runs once per face pair.
    """
    poly = [(float(p[0]), float(p[1])) for p in mq]
    tri = [(float(p[0]), float(p[1])) for p in tri]
    labels = [3, 4, 5]
    carriers = [("m", 0), ("m", 1), ("m", 2)]                 # carrier line of the edge from vertex i to i + 1
    for e in range(3):
        ax, ay = tri[e]
        bx, by = tri[(e + 1) % 3]
        ex, ey = bx - ax, by - ay
        side = [ex * (py - ay) - ey * (px - ax) for px, py in poly]
        if min(side) >= 0:
            continue
        if max(side) <= 0:
            return [], None
        out, out_lab, out_car = [], [], []
        k = len(poly)
        for i in range(k):
            j = (i + 1) % k
            si, sj = side[i], side[j]
            if si >= 0:
                out.append(poly[i])
                out_lab.append(labels[i])
                out_car.append(carriers[i])
            if (si >= 0) != (sj >= 0) and si != sj:
                t = si / (si - sj)
                (pix, piy), (pjx, pjy) = poly[i], poly[j]
                out.append((pix + t * (pjx - pix), piy + t * (pjy - piy)))
                kind, idx = carriers[i]
                if kind == "m":
                    out_lab.append(6 + 3 * e + idx)
                else:                                        # two slave edge lines meet at their common corner
                    shared = {e, (e + 1) % 3} & {idx, (idx + 1) % 3}
                    out_lab.append(int(shared.pop()))
                out_car.append(("s", e) if si >= 0 else carriers[i])
        poly, labels, carriers = out, out_lab, out_car
        if len(poly) < 3:
            return [], None
    return labels, np.array(poly)


def _area2(t):
    return ((t[..., 1, 0] - t[..., 0, 0]) * (t[..., 2, 1] - t[..., 0, 1])
            - (t[..., 2, 0] - t[..., 0, 0]) * (t[..., 1, 1] - t[..., 0, 1]))


def _face_groups(cs, nf, rs, size=256):
    """Spatially compact groups of slave faces: bins of the centroids in the plane normal to the mean normal."""
    N = nf.sum(axis=0)
    N = N / np.linalg.norm(N) if np.linalg.norm(N) > 0 else np.array([0.0, 0.0, 1.0])
    a = np.eye(3)[np.argmin(np.abs(N))]
    e1 = a - (a @ N) * N
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(N, e1)
    L = 16.0 * float(np.median(rs)) + 1e-300
    key = np.floor(np.column_stack([cs @ e1, cs @ e2, cs @ N]) / L).astype(np.int64)
    order = np.lexsort(key.T[::-1])
    key = key[order]
    cuts = np.flatnonzero(np.any(np.diff(key, axis=0) != 0, axis=1)) + 1
    groups = []
    for g in np.split(order, cuts):
        groups.extend(g[i:i + size] for i in range(0, len(g), size))
    return groups


def candidate_pairs(xs, faces, ym, mfaces, chunk=32):
    """Eligible (slave face, master face) pairs in the current configuration and their clip topology.

    xs: current slave body positions; faces (F, 3); ym: current master positions; mfaces (Fm, 3). A master face is
    eligible when its normal faces the slave face normal (n_m . n_f < 0) and its projection along n_f overlaps the
    slave triangle. Returns a dict of arrays: f, m (pair face indices), perm (P, 3) the master corners in
    counterclockwise projected order, labels (list of label lists), polygons (the clipped polygons in the slave
    plane coordinates), plane (F, 3, 2) the slave triangles in those coordinates, covered (F,) clipped area per
    slave face and area (F,) slave face areas. Raises ValueError for overlapping master projections (as contact3d).
    """
    xf = xs[faces]                                            # (F, 3, 3)
    yf = ym[mfaces]
    nt = np.cross(xf[:, 1] - xf[:, 0], xf[:, 2] - xf[:, 0])
    area = 0.5 * np.linalg.norm(nt, axis=1)
    nf = nt / (2.0 * area)[:, None]
    mt = np.cross(yf[:, 1] - yf[:, 0], yf[:, 2] - yf[:, 0])
    nm = mt / np.linalg.norm(mt, axis=1)[:, None]
    cs = xf.mean(axis=1)
    cm = yf.mean(axis=1)
    rs = np.linalg.norm(xf - cs[:, None], axis=2).max(axis=1)
    rm = np.linalg.norm(yf - cm[:, None], axis=2).max(axis=1)
    e1 = (xf[:, 1] - xf[:, 0]) / np.linalg.norm(xf[:, 1] - xf[:, 0], axis=1)[:, None]
    e2 = np.cross(nf, e1)
    basis = np.stack([e1, e2], axis=2)                                       # (F, 3, 2)
    s2 = np.einsum("fad,fdk->fak", xf - xf[:, :1], basis)                    # (F, 3, 2)
    size = np.linalg.norm(s2 - s2.mean(axis=1, keepdims=True), axis=2).max(axis=1)
    pf, pm = [], []
    for group in _face_groups(cs, nf, rs):
        # necessary condition for any face f of the group (normals within theta of N, centroids within Rc of the
        # group axis, Dc of its centre c0): |(c_m - c0) x N| <= r_s + r_m + Rc + theta (|c_m - c0| + Dc)
        c0 = cs[group].mean(axis=0)
        N = nf[group].sum(axis=0)
        N /= np.linalg.norm(N)
        theta = float(np.max(np.linalg.norm(nf[group] - N, axis=1)))
        rel = cs[group] - c0
        Rc = float(np.max(np.linalg.norm(np.cross(rel, N), axis=1)))
        Dc = float(np.max(np.linalg.norm(rel, axis=1)))
        dm = cm - c0
        lateral = np.linalg.norm(np.cross(dm, N), axis=1)
        keep = lateral <= (rs[group].max() + rm + Rc + theta * (np.linalg.norm(dm, axis=1) + Dc)) * (1 + 1e-9) + 1e-300
        mk = np.flatnonzero(keep)
        if not len(mk):
            continue
        for start in range(0, len(group), chunk):
            sl = group[start:start + chunk]
            d = cm[None, mk, :] - cs[sl, None, :]              # (C, K, 3)
            axial = np.einsum("cmd,cd->cm", d, nf[sl])
            radial = np.sqrt(np.maximum(np.einsum("cmd,cmd->cm", d, d) - axial ** 2, 0.0))
            near = (radial <= (rs[sl, None] + rm[None, mk]) * (1 + 1e-9)) & (nm[mk] @ nf[sl].T < 0).T
            c_, m_ = np.nonzero(near)
            pf.append(sl[c_])
            pm.append(mk[m_])
    pf = np.concatenate(pf).astype(int) if pf else np.zeros(0, int)
    pm = np.concatenate(pm).astype(int) if pm else np.zeros(0, int)
    q = np.einsum("pad,pdk->pak", yf[pm] - xf[pf, :1], basis[pf])           # (N, 3, 2)
    lo, hi = q.min(axis=1), q.max(axis=1)
    sz = size[pf][:, None]
    ok = np.all(hi > s2[pf].min(axis=1) + 1e-12 * sz, axis=1) & np.all(lo < s2[pf].max(axis=1) - 1e-12 * sz, axis=1)
    a2 = _area2(q)
    ok &= np.abs(a2) > 1e-12 * size[pf] ** 2
    out_f, out_m, out_perm, out_lab, out_poly = [], [], [], [], []
    covered = np.zeros(len(faces))
    idx = np.flatnonzero(ok)
    perms = np.where((a2[idx] > 0)[:, None], np.array([0, 1, 2]), np.array([0, 2, 1]))
    qc = np.take_along_axis(q[idx], perms[:, :, None], axis=1)           # (n, 3, 2) counterclockwise
    st = s2[pf[idx]]
    inside = np.ones(len(idx), dtype=bool)
    for e in range(3):
        a, b = st[:, e], st[:, (e + 1) % 3]
        edge = b - a
        side = edge[:, None, 0] * (qc[:, :, 1] - a[:, None, 1]) - edge[:, None, 1] * (qc[:, :, 0] - a[:, None, 0])
        inside &= np.all(side >= 0, axis=1)
    # master triangles inside their slave triangle: the clip returns them whole (labels 3, 4, 5)
    fi = pf[idx[inside]]
    np.add.at(covered, fi, 0.5 * np.abs(a2[idx[inside]]))
    out_f.extend(int(v) for v in fi)
    out_m.extend(int(v) for v in pm[idx[inside]])
    out_perm.extend(tuple(int(c) for c in pr_) for pr_ in perms[inside])
    out_lab.extend([3, 4, 5] for _ in range(int(inside.sum())))
    out_poly.extend(list(qc[inside]))
    for k in np.flatnonzero(~inside):
        i = idx[k]
        f = int(pf[i])
        labels, poly = _clip_labels(qc[k], s2[f])
        if not labels:
            continue
        x, y = poly[:, 0], poly[:, 1]
        covered[f] += 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))
        out_f.append(f)
        out_m.append(int(pm[i]))
        out_perm.append(tuple(int(c) for c in perms[k]))
        out_lab.append(labels)
        out_poly.append(poly)
    if np.any(covered > area * (1 + 1e-9)):
        raise ValueError("master projections overlap on a slave face (their areas exceed it): a folded or "
                         "doubled master surface is not supported")
    return dict(f=np.array(out_f, dtype=int), m=np.array(out_m, dtype=int),
                perm=np.array(out_perm, dtype=int).reshape(-1, 3), labels=out_lab, covered=covered, area=area,
                polygons=out_poly, plane=s2)


# ----------------------------------------------------------------------------- the integrals on jets

def _barycentric(z, xi):
    """Barycentric coordinates (..., 3) of points xi (..., 2) in triangles z (..., 3, 2), as jets."""
    d1, d2 = z[..., 1, :] - z[..., 0, :], z[..., 2, :] - z[..., 0, :]
    det = cross2(d1, d2)
    r = xi - z[..., 0, :]
    l1 = cross2(r, d2) / det
    l2 = cross2(d1, r) / det
    return Jet.stack([1.0 - l1 - l2, l1, l2], axis=-1)


def piece_jets(X, Y, perm, labels, *, rigid, order, xbar=None, ybar=None, dx=None, dy=None):
    """Mortar integrals of P face pairs with their derivatives.

    X (P, 3, 3) slave corners, Y (P, 3, 3) master corners (current); perm (P, 3) counterclockwise master order;
    labels: per pair the clip labels of candidate_pairs. DOFs: slave corner a component c -> 3 a + c; master corner b
    component c -> 9 + 3 b + c (absent when rigid). order 0 returns plain values (jets with no DOFs).
    xbar, ybar (P, 3, 3): previous converged positions for the slip (or dx, dy: the increments x - xbar and
    y - ybar given directly); then ``s`` (P, 3, 3) is sum_k D_jk dx_k - sum_l M_jl dy_l per slave corner j.

    Returns a dict of jets: gap (P, 3) weighted gaps, D (P, 3, 3), M (P, 3, 3) in the master face's own corner
    order, W (P, 3), normal (P, 3) the slave face normal, area (P,) clipped area, and s when requested.
    """
    P = len(X)
    jo = max(order, 1)
    n = 0 if order == 0 else (9 if rigid else 18)
    if n:
        x = Jet.variables(X, 0, n, jo)
        y = Jet.constant(Y, n, jo) if rigid else Jet.variables(Y, 9, n, jo)
    else:
        x, y = Jet.constant(X, 0, 1), Jet.constant(Y, 0, 1)
    x0 = x[:, 0, :]
    d1, d2 = x[:, 1, :] - x0, x[:, 2, :] - x0
    nt = cross3(d1, d2)
    nl = norm(nt)
    nf = scale_vec(nt, nl.reciprocal())
    L = norm(d1)
    e1 = scale_vec(d1, L.reciprocal())
    e2 = cross3(nf, e1)
    zero = Jet.constant(np.zeros(P), n, jo)
    s_tri = Jet.stack([Jet.stack([zero, zero], -1), Jet.stack([L, zero], -1),
                       Jet.stack([dot(d2, e1), dot(d2, e2)], -1)], axis=1)          # (P, 3, 2)
    r = y - x0.expand(1)                                                            # (P, 3, 3)
    q = Jet.stack([dot(r, e1.expand(1)), dot(r, e2.expand(1))], axis=-1)           # (P, 3, 2)
    gb = dot(r, nf.expand(1))                                                       # (P, 3)
    rows = np.arange(P)[:, None]
    qc = q.take((rows, perm))                                                       # counterclockwise
    gc = gb.take((rows, perm))
    # the polygon vertices: slave corners (labels 0-2), master corners (3-5) and, only where a label uses one, the
    # intersection of slave edge e with master edge b (label 6 + 3 e + b)
    need = sorted({(p, lab) for p, labs in enumerate(labels) for lab in labs if lab >= 6})
    tables = [s_tri.reshape((3 * P, 2)), qc.reshape((3 * P, 2))]
    where = {}
    if need:
        ip = np.array([p for p, _ in need], dtype=int)
        il = np.array([lab - 6 for _, lab in need], dtype=int)
        e, b = il // 3, il % 3
        sa, sb = s_tri.take((ip, e)), s_tri.take((ip, (e + 1) % 3))
        mc, md = qc.take((ip, b)), qc.take((ip, (b + 1) % 3))
        den = cross2(sb - sa, md - mc)
        den = den + np.where(np.abs(den.v) > 0, 0.0, 1.0)      # never used for parallel edges
        t = cross2(mc - sa, md - mc) / den
        tables.append(sa + scale_vec(sb - sa, t))
        where = {key: 6 * P + i for i, key in enumerate(need)}
    cand = Jet.concat(tables)

    def row(p, lab):
        if lab < 3:
            return 3 * p + lab
        if lab < 6:
            return 3 * P + 3 * p + lab - 3
        return where[(p, lab)]
    # fans
    fp, f0, f1, f2 = [], [], [], []
    for p, lab in enumerate(labels):
        for i in range(1, len(lab) - 1):
            fp.append(p)
            f0.append(row(p, lab[0]))
            f1.append(row(p, lab[i]))
            f2.append(row(p, lab[i + 1]))
    fp = np.array(fp, dtype=int)
    v0 = cand.take((np.array(f0, dtype=int),))
    v1 = cand.take((np.array(f1, dtype=int),))
    v2 = cand.take((np.array(f2, dtype=int),))
    A = 0.5 * cross2(v1 - v0, v2 - v0)                                              # (F,)
    corners = Jet.stack([v0, v1, v2], axis=1)                                       # (F, 3, 2)
    xi = Jet.stack([(corners * _BETA[q_][None, :, None]).sum(axis=1) for q_ in range(3)], axis=1)  # (F, 3, 2)
    st = s_tri.take((fp,))
    mt = qc.take((fp,))
    phi = _barycentric(st.expand(1), xi)                                            # (F, 3q, 3)
    psi = _barycentric(mt.expand(1), xi)
    gap = (psi * gc.take((fp,)).expand(1)).sum(axis=2)                              # (F, 3q)
    w = A * (1.0 / 3.0)
    wq = w.expand(1)                                                                # (F, 1)
    Gf = (phi * (gap * wq).expand(2)).sum(axis=1)                                   # (F, 3)
    Wf = (phi * wq.expand(2)).sum(axis=1)
    Df = (phi.expand(3) * phi.expand(2) * wq.expand(2).expand(3)).sum(axis=1)       # (F, 3, 3)
    Mf = (phi.expand(3) * psi.expand(2) * wq.expand(2).expand(3)).sum(axis=1)       # (F, 3, 3) ccw columns
    G = Gf.segment_sum(fp, P)
    W = Wf.segment_sum(fp, P)
    D = Df.segment_sum(fp, P)
    Mc = Mf.segment_sum(fp, P)
    area = A.segment_sum(fp, P)
    inv = np.argsort(perm, axis=1)                                                  # original b -> ccw position
    M = Mc.take((rows[:, :, None], np.arange(3)[None, :, None], inv[:, None, :]))
    out = dict(gap=G, W=W, D=D, M=M, normal=nf, area=area)
    if dx is not None:
        # increments given directly (their derivatives are those of the positions)
        dxj = Jet(np.asarray(dx, float), x.g, x.h, x.order)
        dyj = Jet(np.asarray(dy, float), y.g, y.h, y.order)
    elif xbar is not None:
        dxj = x - np.asarray(xbar, float)
        dyj = y - np.asarray(ybar, float)
    if dx is not None or xbar is not None:
        out["s"] = (D.expand(3) * dxj.expand(1)).sum(axis=2) - (M.expand(3) * dyj.expand(1)).sum(axis=2)
    return out


# ----------------------------------------------------------------------------- nodal frames on jets

def rings(faces, nodes):
    """For each slave node (rows in ``nodes``) the sorted nodes of its one-ring (padded with -1) and the
    incidences (row, face, local positions of the face's corners in the row's ring)."""
    row = {int(v): r for r, v in enumerate(nodes)}
    members = [set() for _ in nodes]
    inc_rows, inc_faces = [], []
    for f, tri in enumerate(faces):
        for v in tri:
            r = row.get(int(v))
            if r is None:
                continue
            members[r].update(int(w) for w in tri)
            inc_rows.append(r)
            inc_faces.append(f)
    width = max((len(s) for s in members), default=1)
    ring = -np.ones((len(nodes), width), dtype=int)
    for r, s in enumerate(members):
        ring[r, :len(s)] = sorted(s)
    inc_rows = np.array(inc_rows, dtype=int)
    inc_faces = np.array(inc_faces, dtype=int)
    loc = np.zeros((len(inc_rows), 3), dtype=int)
    for i, (r, f) in enumerate(zip(inc_rows, inc_faces)):
        lookup = {int(v): k for k, v in enumerate(ring[r]) if v >= 0}
        loc[i] = [lookup[int(v)] for v in faces[f]]
    return ring, inc_rows, inc_faces, loc


def nodal_frames(xs, faces, ring, inc_rows, inc_faces, loc, axes, rows, *, order):
    """Nodal unit normals n_j = sum_f n~_f / |sum_f n~_f| (n~_f the face cross product, twice its area times its
    normal) over the faces of each node, and tangents t1 = P a / |P a|, t2 = n x t1 for the frozen axes (m, 3),
    as jets over the ring DOFs (ring position k, component c -> 3 k + c), for the slave rows ``rows``.

    Returns (normal (r, 3), tangents (r, 2, 3)) jets; order 0 gives plain values in jets with no DOFs.
    """
    rows = np.asarray(rows, dtype=int)
    pick = np.isin(inc_rows, rows)
    ir, fi, lc = inc_rows[pick], inc_faces[pick], loc[pick]
    where = np.full(len(ring), -1)
    where[rows] = np.arange(len(rows))
    seg = where[ir]
    X = xs[faces[fi]]                                            # (I, 3, 3)
    if order == 0:
        x = Jet.constant(X, 0, 1)
        jo = 1
    else:
        jo = order
        n = 3 * ring.shape[1]
        g = np.zeros(X.shape + (n,))
        I = np.arange(len(fi))
        for a in range(3):
            for c in range(3):
                g[I, a, c, 3 * lc[:, a] + c] = 1.0
        x = Jet(X, g, None, jo)
    nt = cross3(x[:, 1, :] - x[:, 0, :], x[:, 2, :] - x[:, 0, :])
    total = nt.segment_sum(seg, len(rows))
    nrm = scale_vec(total, norm(total).reciprocal())
    a = np.asarray(axes, float)[rows]
    pa = Jet.constant(a, nrm.g.shape[-1], jo) - scale_vec(nrm, dot(nrm, a))
    t1 = scale_vec(pa, norm(pa).reciprocal())
    t2 = cross3(nrm, t1)
    return nrm, Jet.stack([t1, t2], axis=1)
