# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Diffuse 2D view factors between straight patches, with one convex obstacle (package-private).

Every patch is one-sided: it emits and receives on the side of its normal. For a pair (i, j)
only the part of j in front of i's line and the part of i in front of j's line can exchange
radiation (two constant parameter intervals). Two patches of the same convex body never see each
other. When nothing else is in the way, the clipped sub-segments see each other completely and
Hottel's crossed-strings rule is exact:

    L_i F_ij = (|a_i' a_j'| + |b_i' b_j'| - |a_i' b_j'| - |b_i' a_j'|) / 2

(a', b' the clipped end points, oriented with the cavity on the left). When a convex obstacle
cuts into the view (only between two wall patches of a closed cavity), the exact visible
interval is integrated: at a point x of i the obstacle's two tangent rays cut a shadow
[s_A(x), s_B(x)] out of j, and the point-to-segment view factor (|sin b - sin a|)/2 (angles from
i's normal) is summed over the visible parts. Over i the integrand is analytic between
breakpoints (where an obstacle edge's line crosses i, so the tangent vertex changes, and where a
tangent from an end point of j crosses i); each piece takes a Gauss-Legendre rule.
"""
import numpy as np

__all__ = ["view_factors", "QUADRATURE_POINTS"]

QUADRATURE_POINTS = 16
_EPS = 1e-12


def _cross(a, b):
    return a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]


def _clip(a, b, origin, normal, tol):
    """Parameter interval (lo, hi) of the part of segment ab in front of the line (origin, normal)."""
    da = np.einsum("...d,...d->...", a - origin, normal)
    db = np.einsum("...d,...d->...", b - origin, normal)
    lo, hi = np.zeros_like(da), np.ones_like(da)
    with np.errstate(divide="ignore", invalid="ignore"):
        s0 = da / (da - db)                       # where the segment crosses the line
    lo = np.where((da <= tol) & (db > tol), s0, lo)
    hi = np.where((da > tol) & (db <= tol), s0, hi)
    empty = (da <= tol) & (db <= tol)
    return np.clip(lo, 0, 1), np.clip(hi, 0, 1), empty


def _tangents(x, V, centre):
    """(P,), (P,) indices of the vertices of convex polygon V on the two tangent rays from the points x."""
    to_centre = centre - x
    rel = V[None, :, :] - x[:, None, :]
    angle = np.arctan2(_cross(to_centre[:, None, :], rel), np.einsum("pd,pmd->pm", to_centre, rel))
    return np.argmin(angle, axis=1), np.argmax(angle, axis=1)


def _line_param(origin, direction, P, Q):
    """Parameter s along origin + s direction where the line through P and Q crosses it."""
    d = Q - P
    with np.errstate(divide="ignore", invalid="ignore"):
        return -_cross(d, origin - P) / _cross(d, direction)


def view_factors(a, b, normal, body, obstacle=None, points=QUADRATURE_POINTS, tol=_EPS):
    """(N, N) view factors.

    ``a``, ``b``, ``normal`` (N, 2): patches oriented with the cavity on the left and their unit
    normals into it. ``body`` (N,): the convex body a patch belongs to (-1: none, e.g. a wall).
    ``obstacle``: None, or (vertices (m, 2) CCW, body index) of the one convex obstacle that may
    shadow pairs of patches belonging to no body.
    """
    n = len(a)
    length = np.linalg.norm(b - a, axis=1)
    scale = max(float(np.max(np.ptp(np.vstack([a, b]), axis=0))), np.finfo(float).tiny)
    t = tol * scale
    I, J = np.meshgrid(np.arange(n), np.arange(n), indexing="ij")
    I, J = I.ravel(), J.ravel()
    keep = (I != J) & ~((body[I] >= 0) & (body[I] == body[J]))
    I, J = I[keep], J[keep]
    # j clipped to the front of i, i clipped to the front of j
    sj0, sj1, ej = _clip(a[J], b[J], a[I], normal[I], t)
    si0, si1, ei = _clip(a[I], b[I], a[J], normal[J], t)
    live = ~ej & ~ei & (sj1 - sj0 > tol) & (si1 - si0 > tol)
    I, J, sj0, sj1, si0, si1 = I[live], J[live], sj0[live], sj1[live], si0[live], si1[live]
    di, dj = b[I] - a[I], b[J] - a[J]
    ai, bi = a[I] + si0[:, None] * di, a[I] + si1[:, None] * di
    aj, bj = a[J] + sj0[:, None] * dj, a[J] + sj1[:, None] * dj
    F = np.zeros((n, n))
    shadowed = np.zeros(len(I), dtype=bool)
    if obstacle is not None:
        V = np.asarray(obstacle[0], dtype=float)
        shadowed = (body[I] < 0) & (body[J] < 0) & _hull_hits(ai, bi, aj, bj, V, t)
    clear = ~shadowed
    crossed = np.linalg.norm(aj[clear] - ai[clear], axis=1) + np.linalg.norm(bj[clear] - bi[clear], axis=1)
    uncrossed = np.linalg.norm(bj[clear] - ai[clear], axis=1) + np.linalg.norm(aj[clear] - bi[clear], axis=1)
    F[I[clear], J[clear]] = 0.5 * (crossed - uncrossed) / length[I[clear]]
    if shadowed.any():
        k = np.flatnonzero(shadowed)
        F[I[k], J[k]] = _integrate(a, b, normal, I[k], J[k], si0[k], si1[k], sj0[k], sj1[k], V, points, t) \
            / length[I[k]]
    F[np.abs(F) <= 4 * np.finfo(float).eps] = 0.0
    return F


def _hull_hits(ai, bi, aj, bj, V, tol):
    """Whether the convex obstacle V meets the convex hull of the two clipped segments (separating axes)."""
    quad = np.stack([ai, bi, bj, aj], axis=1)                        # (P, 4, 2)
    hits = np.ones(len(ai), dtype=bool)
    for k in range(4):
        e = quad[:, (k + 1) % 4] - quad[:, k]
        axis = np.stack([-e[:, 1], e[:, 0]], axis=1)
        q = np.einsum("pkd,pd->pk", quad, axis)
        v = np.einsum("md,pd->pm", V, axis)
        hits &= ~((v.max(axis=1) < q.min(axis=1) + tol * np.linalg.norm(axis, axis=1))
                  | (v.min(axis=1) > q.max(axis=1) - tol * np.linalg.norm(axis, axis=1)))
    edges = np.roll(V, -1, axis=0) - V
    for k in range(len(V)):
        axis = np.array([-edges[k, 1], edges[k, 0]])
        q = quad @ axis
        v = V @ axis
        hits &= ~((v.max() < q.min(axis=1) + tol * np.linalg.norm(axis))
                  | (v.min() > q.max(axis=1) - tol * np.linalg.norm(axis)))
    return hits


def _integrate(a, b, normal, I, J, si0, si1, sj0, sj1, V, points, tol, chunk=1024):
    """L_i F_ij of shadowed pairs by the visible-interval integral (see the module text)."""
    out = np.empty(len(I))
    for start in range(0, len(I), chunk):
        sl = slice(start, start + chunk)
        out[sl] = _integrate_chunk(a, b, normal, I[sl], J[sl], si0[sl], si1[sl], sj0[sl], sj1[sl], V, points, tol)
    return out


def _graded(ai, di, si0, si1, V):
    """Breakpoints graded geometrically toward the foot of every obstacle vertex close to i's line.

    Seen from x on i, the shadow of a vertex at distance h from i's line turns through nearly half a turn
    while x passes the vertex's foot: the integrand is analytic but varies on the scale h. Pieces
    [u + h 2^k, u + h 2^(k+1)] (and mirrored) keep each piece's distance to that near-singularity at least
    its own length, so the Gauss rule converges at a fixed rate however small h is."""
    dd = np.einsum("pd,pd->p", di, di)
    rel = V[None, :, :] - ai[:, None, :]
    u = np.einsum("pmd,pd->pm", rel, di) / dd[:, None]                 # foot parameter
    h = np.abs(_cross(di[:, None, :], rel)) / dd[:, None]               # distance, in parameter units
    span = (si1 - si0)[:, None]
    near = (h < 0.25 * span) & (u > si0[:, None] - span) & (u < si1[:, None] + span)
    rows, cols = np.nonzero(near)
    if not len(rows):
        return np.full((len(ai), 0), np.inf)
    levels = int(np.ceil(np.log2(np.max(span[rows, 0] / np.maximum(h[rows, cols], np.finfo(float).tiny))))) + 1
    step = h[rows, cols][:, None] * 2.0 ** np.arange(min(levels, 1100))[None, :]
    graded = np.concatenate([u[rows, cols][:, None] + step, u[rows, cols][:, None] - step,
                             u[rows, cols][:, None]], axis=1)              # (n_near, 2 levels + 1)
    count = np.bincount(rows, minlength=len(ai))
    out = np.full((len(ai), int(count.max()) * graded.shape[1]), np.inf)
    slot = np.arange(len(rows)) - np.r_[0, np.cumsum(count)[:-1]][rows]
    for k in range(graded.shape[1]):
        out[rows, slot * graded.shape[1] + k] = graded[:, k]
    return out


def _integrate_chunk(a, b, normal, I, J, si0, si1, sj0, sj1, V, points, tol):
    P = len(I)
    centre = V.mean(axis=0)
    ai, di, ni = a[I], b[I] - a[I], normal[I]
    aj, dj = a[J], b[J] - a[J]
    # breakpoints on i: lines of the obstacle's edges, tangents through j's clipped end points
    edges = np.roll(V, -1, axis=0)
    cuts = [_line_param(ai[:, None, :], di[:, None, :], V[None, :, :], edges[None, :, :])]        # (P, m)
    for s in (sj0, sj1):
        e = aj + s[:, None] * dj
        t0, t1 = _tangents(e, V, centre)
        cuts.append(_line_param(ai, di, e, V[t0])[:, None])
        cuts.append(_line_param(ai, di, e, V[t1])[:, None])
    cuts.append(_graded(ai, di, si0, si1, V))
    cuts = np.concatenate(cuts, axis=1)
    inside = np.isfinite(cuts) & (cuts > si0[:, None]) & (cuts < si1[:, None])
    cuts = np.where(inside, cuts, np.inf)
    width = max(int(inside.sum(axis=1).max()), 0)
    cuts = np.sort(cuts, axis=1)[:, :width]
    cuts = np.where(np.isfinite(cuts), cuts, si1[:, None])
    knots = np.sort(np.concatenate([si0[:, None], cuts, si1[:, None]], axis=1), axis=1)          # (P, K)
    lo, hi = knots[:, :-1], knots[:, 1:]                                                          # pieces
    xg, wg = np.polynomial.legendre.leggauss(points)
    xg, wg = (xg + 1) / 2, wg / 2
    # tangent vertices of each piece from its midpoint (fixed inside a piece)
    mid = ai[:, None, :] + ((lo + hi) / 2)[..., None] * di[:, None, :]
    tA, tB = _tangents(mid.reshape(-1, 2), V, centre)
    tA, tB = tA.reshape(lo.shape), tB.reshape(lo.shape)
    s = lo[..., None] + (hi - lo)[..., None] * xg                                                 # (P, K-1, Q)
    x = ai[:, None, None, :] + s[..., None] * di[:, None, None, :]
    vA, vB = V[tA][:, :, None, :], V[tB][:, :, None, :]
    ajx, djx = aj[:, None, None, :], dj[:, None, None, :]
    lo_j, hi_j = sj0[:, None, None] + 0 * s, sj1[:, None, None] + 0 * s
    nix = ni[:, None, None, :]
    to_centre = centre - x

    def angle(direction):
        return np.arctan2(_cross(to_centre, direction), np.einsum("...d,...d->...", to_centre, direction))
    # the direction to y(s) turns monotonically along j; the shadow is where it lies inside the wedge
    th_lo, th_hi = angle(ajx + lo_j[..., None] * djx - x), angle(ajx + hi_j[..., None] * djx - x)
    th_A, th_B = angle(vA - x), angle(vB - x)
    t_min, t_max = np.minimum(th_lo, th_hi), np.maximum(th_lo, th_hi)
    rising = th_hi >= th_lo

    def s_of(theta, v):
        crossing = _line_param(ajx, djx, x, v + 0 * x)
        below = theta <= t_min
        above = theta >= t_max
        at_low = np.where(rising, lo_j, hi_j)            # the end of j whose angle is t_min
        at_high = np.where(rising, hi_j, lo_j)
        return np.where(below, at_low, np.where(above, at_high, np.clip(crossing, lo_j, hi_j)))
    sA, sB = s_of(th_A, vA), s_of(th_B, vB)
    sh0, sh1 = np.minimum(sA, sB), np.maximum(sA, sB)

    def sine(sv):
        y = ajx + sv[..., None] * djx
        d = y - x
        with np.errstate(divide="ignore", invalid="ignore"):              # 0/0 only on empty padded pieces
            return _cross(nix, d) / np.linalg.norm(d, axis=-1)

    def part(u, v):
        u, v = np.clip(u, lo_j, hi_j), np.clip(v, lo_j, hi_j)
        return np.where(v > u, 0.5 * np.abs(sine(v) - sine(u)), 0.0)
    value = part(lo_j, np.minimum(sh0, hi_j)) + part(np.maximum(sh1, lo_j), hi_j)
    # rows with fewer cuts are padded with empty pieces at the end of i, whose points can sit on a corner
    # shared with j (adjacent wall patches): 0/0 there, with zero weight
    value = np.where((hi > lo)[..., None], value, 0.0)
    length = np.linalg.norm(di, axis=1)
    return np.einsum("pkq,q,pk->p", value, wg, hi - lo) * length
