# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Independent numerical view factors for tests/refsol/test_view_factors_2d.py (on the pytest path via tests/_support).

F12 = (1/L1) int_1 int_2 cos(theta1) cos(theta2) / (2 rho) V ds2 ds1, straight from the definition: no strings,
no closed-form inner integral. V is exact: a line of sight is open when both cosines are positive and the segment
p-q misses every obstacle disc (distance from the centre to the segment > radius).

The inner integral over the target is split at the shadow boundaries (roots in t of the cosines and of
distance(segment, disc) - radius, found on a sample grid and refined with brentq) and around the point of the
target nearest the source point (geometric splits, for a shared vertex). The outer integral is split where the
inner structure changes: roots in s of the same functions taken at the target's end points. Each subinterval uses
Gauss-Legendre of order n after the map t = u^2 (3 - 2u), which clusters nodes at both ends (square-root
behaviour at a tangency becomes smooth); outer subintervals wider than 0.25 are split evenly. The cut at the
target point nearest the source point is an exact projection (on the source's own surface the kernel has a kink
there). ``order`` n and 2n give the self-convergence check.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq


@dataclass
class Segment:
    """p0 -> p1; the emitting side is the left of the direction of travel."""
    p0: tuple
    p1: tuple

    def point(self, t):
        t = np.asarray(t, float)
        return np.stack([self.p0[0] + t * (self.p1[0] - self.p0[0]), self.p0[1] + t * (self.p1[1] - self.p0[1])], -1)

    def normal(self, t):
        dx, dy = self.p1[0] - self.p0[0], self.p1[1] - self.p0[1]
        ln = math.hypot(dx, dy)
        return np.broadcast_to(np.array([-dy / ln, dx / ln]), np.shape(t) + (2,))

    def speed(self, t):
        return np.full(np.shape(t), math.hypot(self.p1[0] - self.p0[0], self.p1[1] - self.p0[1]))

    @property
    def length(self):
        return math.hypot(self.p1[0] - self.p0[0], self.p1[1] - self.p0[1])

    def nearest(self, p):
        """the parameter of the point nearest p (exact projection)."""
        dx, dy = self.p1[0] - self.p0[0], self.p1[1] - self.p0[1]
        lam = ((p[0] - self.p0[0]) * dx + (p[1] - self.p0[1]) * dy) / (dx * dx + dy * dy)
        return min(max(float(lam), 0.0), 1.0)


@dataclass
class Arc:
    """Circle (centre, radius) from angle th0 to th1 (th0 < th1); ``inward`` True: the concave inside emits."""
    centre: tuple
    radius: float
    th0: float
    th1: float
    inward: bool

    def _th(self, t):
        return self.th0 + np.asarray(t, float) * (self.th1 - self.th0)

    def point(self, t):
        th = self._th(t)
        return np.stack([self.centre[0] + self.radius * np.cos(th), self.centre[1] + self.radius * np.sin(th)], -1)

    def normal(self, t):
        th = self._th(t)
        sgn = -1.0 if self.inward else 1.0
        return np.stack([sgn * np.cos(th), sgn * np.sin(th)], -1)

    def speed(self, t):
        return np.full(np.shape(t), self.radius * (self.th1 - self.th0))

    @property
    def length(self):
        return self.radius * (self.th1 - self.th0)

    def nearest(self, p):
        """the parameter of the point nearest p: the polar angle of p, brought into [th0, th1] (or the nearer end)."""
        th = math.atan2(p[1] - self.centre[1], p[0] - self.centre[0])
        best, best_d = 0.0, math.inf
        for k in (-2, -1, 0, 1, 2):
            t = (th + 2.0 * math.pi * k - self.th0) / (self.th1 - self.th0)
            t = min(max(t, 0.0), 1.0)
            q = self.point(np.array([t]))[0]
            d = math.hypot(q[0] - p[0], q[1] - p[1])
            if d < best_d:
                best, best_d = t, d
        return best


_RULES = {}


def _graded_nodes(a, b, order):
    if order not in _RULES:
        _RULES[order] = np.polynomial.legendre.leggauss(order)
    x, w = _RULES[order]
    u = 0.5 * (x + 1.0)
    t = a + (b - a) * u * u * (3.0 - 2.0 * u)
    jac = (b - a) * 6.0 * u * (1.0 - u) * 0.5
    return t, w * jac


def _seg_disc_gap(p, q, c, a):
    """distance from c to the segment p-q minus a (vectorized over q)."""
    d = q - p
    dd = np.einsum("...i,...i->...", d, d)
    lam = np.clip(np.einsum("...i,...i->...", np.asarray(c) - p, d) / np.where(dd > 0, dd, 1.0), 0.0, 1.0)
    foot = p + lam[..., None] * d
    return np.hypot(foot[..., 0] - c[0], foot[..., 1] - c[1]) - a


def _roots(fun, lo, hi, samples):
    """Sign changes of fun on a sample grid, refined with brentq (exact zeros between two values of opposite sign
    included; a function that is zero on the grid, such as a cosine at a shared vertex, gives none)."""
    t = np.linspace(lo, hi, samples)
    v = fun(t)
    nz = np.flatnonzero(v != 0.0)
    out = []
    for i, j in zip(nz[:-1], nz[1:]):
        if v[i] * v[j] < 0.0:
            if j > i + 1:
                out.append(t[i + 1])
            else:
                try:
                    out.append(brentq(lambda x: float(fun(np.array([x]))[0]), t[i], t[j], xtol=1e-15, rtol=1e-15))
                except ValueError:                       # a value at rounding level changed sign between calls
                    out.append(t[i] if abs(v[i]) < abs(v[j]) else t[j])
    return out


def _inner(p, n1, target, discs, order, samples=401):
    def cos1(t):
        return np.einsum("...i,i->...", target.point(t) - p, n1)

    def cos2(t):
        return np.einsum("...i,...i->...", target.normal(t), p - target.point(t))

    funs = [cos1, cos2] + [lambda t, c=c, a=a: _seg_disc_gap(p, target.point(t), c, a) for c, a in discs]
    cuts = {0.0, 1.0}
    for f in funs:
        cuts.update(r for r in _roots(f, 0.0, 1.0, samples) if 0.0 < r < 1.0)
    # the target point nearest p (refined, a cut itself: on the source's own surface the kernel has a kink there)
    # and geometric splits around it (shared vertex, near contact)
    t_star = target.nearest(p)
    d_star = float(np.hypot(*(target.point(np.array([t_star]))[0] - p)))
    on_arc = isinstance(target, Arc) and d_star <= 1e-12 * target.length
    if d_star < target.length:
        if 0.0 < t_star < 1.0:
            cuts.add(t_star)
        if d_star > 1e-12 * target.length:
            for sgn in (-1.0, 1.0):
                h = d_star / target.length
                while h < 1.0:
                    x = t_star + sgn * h
                    if 0.0 < x < 1.0:
                        cuts.add(x)
                    h *= 2.0
    cuts = sorted(cuts)
    total = 0.0
    for a, b in zip(cuts[:-1], cuts[1:]):
        if b - a < 1e-15:
            continue
        mid = np.array([0.5 * (a + b)])
        if cos1(mid)[0] <= 0.0 or cos2(mid)[0] <= 0.0:
            continue
        if any(_seg_disc_gap(p, target.point(mid), c, r)[0] <= 0.0 for c, r in discs):
            continue
        t, w = _graded_nodes(a, b, order)
        q = target.point(t)
        if on_arc:
            # p on the target circle: the chord from the angle difference (q - p as a difference of two points
            # cancels when they are close, and the cosines, of order rho, would be rounding noise)
            th_p, th_q = target._th(t_star), target._th(t)
            half = 0.5 * (th_q - th_p)
            mid_th = 0.5 * (th_q + th_p)
            d = (2.0 * target.radius * np.sin(half))[:, None] * np.stack([-np.sin(mid_th), np.cos(mid_th)], -1)
        else:
            d = q - p
        rho = np.hypot(d[:, 0], d[:, 1])
        c1 = (d @ n1) / rho
        c2 = np.einsum("ij,ij->i", target.normal(t), -d) / rho
        total += np.sum(w * c1 * c2 / (2.0 * rho) * target.speed(t))
    return total


def view_factor(source, target, discs=(), order=32, samples=401):
    """F_source->target by the double integral; ``discs`` = [((cx, cy), radius), ...] obstacles."""
    ends = [tuple(target.point(np.array([0.0]))[0]), tuple(target.point(np.array([1.0]))[0])]
    funs = []
    for qe in ends:
        qe = np.array(qe)
        funs.append(lambda s, qe=qe: np.einsum("...i,...i->...", source.normal(s), qe - source.point(s)))
        e_t = 0.0 if np.allclose(qe, ends[0]) else 1.0
        n2 = target.normal(np.array([e_t]))[0]
        funs.append(lambda s, qe=qe, n2=n2: (source.point(s) - qe) @ n2)
        for c, a in discs:
            funs.append(lambda s, qe=qe, c=c, a=a: _seg_disc_gap(source.point(s), qe, c, a))
    cuts = {0.0, 1.0}
    for f in funs:
        cuts.update(r for r in _roots(f, 0.0, 1.0, samples) if 0.0 < r < 1.0)
    # two convex circles: the source's tangent line becomes tangent to the target at the four common tangents
    if isinstance(source, Arc) and isinstance(target, Arc) and not source.inward and not target.inward:
        (x1, y1), (x2, y2) = source.centre, target.centre
        d, phi = math.hypot(x2 - x1, y2 - y1), math.atan2(y2 - y1, x2 - x1)
        for k in (source.radius - target.radius, source.radius + target.radius):
            if abs(k) < d:
                for sgn in (-1.0, 1.0):
                    ang = phi + sgn * math.acos(k / d)
                    q = (x1 + source.radius * math.cos(ang), y1 + source.radius * math.sin(ang))
                    t = source.nearest(q)
                    if 0.0 < t < 1.0:
                        cuts.add(t)
    cuts = sorted(cuts)
    # long subintervals are split evenly (at most 0.25 wide): the outer integrand is analytic there but can have
    # complex singularities near the real axis (near-tangent shadows)
    pieces = []
    for a, b in zip(cuts[:-1], cuts[1:]):
        m = max(1, math.ceil((b - a) / 0.25))
        pieces.extend((a + (b - a) * i / m, a + (b - a) * (i + 1) / m) for i in range(m))
    total = 0.0
    for a, b in pieces:
        if b - a < 1e-15:
            continue
        s, w = _graded_nodes(a, b, order)
        pts, nrm, spd = source.point(s), source.normal(s), source.speed(s)
        vals = np.array([_inner(pts[k], nrm[k], target, discs, order, samples) for k in range(len(s))])
        total += np.sum(w * vals * spd)
    return total / source.length
