# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Corotational facets for galerkin.shell_path: energy, force and stiffness at large displacement and rotation.

Internal module, consistent units. Every point has six unknowns: its displacement u and its total rotation vector psi,
R = exp(skew(psi)). A facet's frame F = [e1 e2 n] follows its three vertices: e1 along the first edge, n the normal. The
facet deforms by what is left after the motion of its frame,

    in the plane    a_j = P F^T (x_j - x_0) - X_j     at vertices and midpoints,
    rotation        t_j = log(F^T R_j F0),

and carries the energy 1/2 d.K d - d.h of galerkin.shell's linear facet in d = (a, t). So the shell's energy is a function
of its unknowns and its second derivative, ``Facets.evaluate``'s stiffness, is symmetric at every state.

A midpoint m is given by two shifts p from the middle of its chord, in the plane that turns with it:

    x_m = (x_a + x_b) / 2 + R_m [t1 t2] p,

t1 and t2 in the undeformed edge plane (``axes``). So it cannot leave its chord along its normal, at any rotation. In the
unknowns, p stands in the first two of the midpoint's three displacement places and the third is not used.

The derivatives are taken first by displacements and spins w (R <- exp(skew(w)) R) and then turned into those by psi with
w = T(psi) dpsi.
"""
from __future__ import annotations

import math

import numpy as np

#: terms of the power series in the squared angle; enough below LARGEST_ANGLE and for facets below LARGEST_LOCAL
TERMS = 18
#: largest length of a rotation vector (its map is singular at 2 pi and it stops being unique at pi)
LARGEST_ANGLE = 3.0
#: largest rotation of a point relative to its facet
LARGEST_LOCAL = 0.5

_C1 = [(-1.0) ** k / math.factorial(2 * k + 2) for k in range(TERMS)]
_C2 = [(-1.0) ** k / math.factorial(2 * k + 3) for k in range(TERMS)]
_BERNOULLI = (1 / 6, 1 / 30, 1 / 42, 1 / 30, 5 / 66, 691 / 2730, 7 / 6, 3617 / 510, 43867 / 798, 174611 / 330,
              854513 / 138, 236364091 / 2730)
_C3 = [b / math.factorial(2 * n + 2) for n, b in enumerate(_BERNOULLI)]


def skew(v):
    out = np.zeros((*v.shape, 3))
    out[..., 0, 1], out[..., 0, 2], out[..., 1, 2] = -v[..., 2], v[..., 1], -v[..., 0]
    out[..., 1, 0], out[..., 2, 0], out[..., 2, 1] = v[..., 2], -v[..., 1], v[..., 0]
    return out


def _series(coefficients, x):
    """The power series at x and twice its derivative."""
    value, slope = np.zeros_like(x), np.zeros_like(x)
    for c in reversed(coefficients):
        slope = slope * x + value
        value = value * x + c
    return value, 2.0 * slope


def _outer(a, b):
    return a[..., :, None] * b[..., None, :]


def _double_cross(v, m):
    """v x (v x m) and its derivative by v."""
    dot = (v * m).sum(-1)[..., None]
    return v * dot - m * (v * v).sum(-1)[..., None], dot[..., None] * np.eye(3) + _outer(v, m) - 2.0 * _outer(m, v)


def turning(psi):
    """exp(skew(psi)) - I, without subtracting."""
    x = (psi * psi).sum(-1)
    s = skew(psi)
    first, second = _series(_C1, x)[0], _series(_C2, x)[0]
    sine = 1.0 - x * second
    return sine[..., None, None] * s + first[..., None, None] * (s @ s)


def rotation(psi):
    """exp(skew(psi))."""
    return np.eye(3) + turning(psi)


def _unit_change(old, change):
    """The unit vector along old + change, its difference from that along old, and the length of old + change."""
    before = np.linalg.norm(old, axis=1)
    new = old + change
    after = np.linalg.norm(new, axis=1)
    if not np.all(after > 1e-3 * before):
        raise TooFar("a facet collapsed")
    longer = ((2.0 * old + change) * change).sum(axis=1) / (after + before)
    return new / after[:, None], (change - old * (longer / before)[:, None]) / after[:, None], after


def spin(psi):
    """T(psi): the spin of a change of the rotation vector."""
    x = (psi * psi).sum(-1)
    s = skew(psi)
    return np.eye(3) + _series(_C1, x)[0][..., None, None] * s + _series(_C2, x)[0][..., None, None] * (s @ s)


def _spin_transposed_slope(psi, m):
    """d(T(psi)^T m)/d psi at fixed m."""
    x = (psi * psi).sum(-1)
    (c1, d1), (c2, d2) = _series(_C1, x), _series(_C2, x)
    cross = np.cross(psi, m)
    twice, slope = _double_cross(psi, m)
    return c1[..., None, None] * skew(m) + c2[..., None, None] * slope \
        + _outer(d2[..., None] * twice - d1[..., None] * cross, psi)


def _log(change):
    """Rotation vector of the rotation I + ``change``, for angles well below pi."""
    r = change
    v = 0.5 * np.stack([r[..., 2, 1] - r[..., 1, 2], r[..., 0, 2] - r[..., 2, 0], r[..., 1, 0] - r[..., 0, 1]], axis=-1)
    sine = np.linalg.norm(v, axis=-1)
    angle = np.arctan2(sine, 1.0 + 0.5 * np.trace(r, axis1=-2, axis2=-1))
    small = sine < 1e-4
    return np.where(small, 1.0 + sine * sine / 6.0, angle / np.where(small, 1.0, sine))[..., None] * v


def _inverse_spin(theta):
    s = skew(theta)
    c3 = _series(_C3, (theta * theta).sum(-1))[0]
    return np.eye(3) - 0.5 * s + c3[..., None, None] * (s @ s)


def _inverse_spin_transposed_slope(theta, m):
    """d(T(theta)^-T m)/d theta at fixed m."""
    c3, d3 = _series(_C3, (theta * theta).sum(-1))
    twice, slope = _double_cross(theta, m)
    return -0.5 * skew(m) + c3[..., None, None] * slope + _outer(d3[..., None] * twice, theta)


class TooFar(Exception):
    """A state outside the range in which the facets are valid; its text says which limit."""


class Facets:
    """The facets of a shell: ``stiffness`` (T, 33, 33) and ``heat`` (T, 33) on the local unknowns of
    galerkin.shell._local_operator. ``axes`` (E, 3, 2): the two directions, in the undeformed plane of each edge, along which
    its midpoint may shift."""

    def __init__(self, geo, stiffness, heat, axes):
        self.geo, self.k, self.h, self.axes = geo, stiffness, heat, axes
        self.nodes, self.points = len(geo.nodes3), geo.p2_points()
        self.frame0 = np.swapaxes(geo.frame, 1, 2)                       # columns e1, e2, n
        corners = geo.nodes3[geo.tri]
        j, l = (1, 2, 0), (2, 0, 1)
        self.sides = np.concatenate([corners, 0.5 * (corners[:, j] + corners[:, l])], axis=1) - corners[:, :1]
        self.dofs = (6 * geo.p2[:, :, None] + np.arange(6)).reshape(len(geo.tri), 36)
        self.unused = 6 * (self.nodes + np.arange(len(geo.edges))) + 2
        # the vertices (local numbers) at the ends of each facet's edge
        self.ends = ((1, 2), (2, 0), (0, 1))
        self.select = np.eye(36).reshape(6, 6, 36)

    def shifts(self, y):
        """(E, 3) the midpoints' shifts R_m [t1 t2] p from the middle of their chords."""
        mid = y.reshape(-1, 6)[self.nodes:]
        return np.einsum("eij,ejk,ek->ei", rotation(mid[:, 3:]), self.axes, mid[:, :2])

    def displacement(self, y):
        """(N + E, 3) the displacement of every point."""
        u = y.reshape(-1, 6)[:, :3].copy()
        a, b = self.geo.edges.T
        u[self.nodes:] = 0.5 * (u[a] + u[b]) + self.shifts(y)
        return u

    # -- one state -----------------------------------------------------------------------------------------------
    def local(self, y):
        """Frame, positions from the first vertex, local unknowns d (T, 33), rotations (T, 6, 3) and local rotations at the state y."""
        nodal = y.reshape(-1, 6)
        u = self.displacement(y)[self.geo.p2]                             # (T, 6, 3)
        psi = nodal[self.geo.p2, 3:]
        largest = float(np.sqrt((nodal[:, 3:] ** 2).sum(axis=1).max()))
        if not largest < LARGEST_ANGLE:
            raise TooFar(f"a point turned by {largest:.3g} rad; rotations above {LARGEST_ANGLE:g} rad are not described")
        move = u - u[:, :1]
        r = self.sides + move
        a, b, da, db = self.sides[:, 1], self.sides[:, 2], move[:, 1], move[:, 2]
        e1, change1, _ = _unit_change(a, da)
        n, change3, _ = _unit_change(np.cross(a, b), np.cross(da, b) + np.cross(a, db) + np.cross(da, db))
        change2 = np.cross(change3, e1) + np.cross(self.frame0[:, :, 2], change1)
        f = np.stack([e1, np.cross(n, e1), n], axis=2)
        # strains and local rotations are far smaller than positions and frames: form them from the changes alone
        g = np.stack([change1, change2, change3], axis=2)
        plane = np.einsum("tjc,tck->tjk", self.sides, g[:, :, :2]) + np.einsum("tjc,tck->tjk", move, f[:, :, :2])
        turned = turning(psi)
        turn = np.swapaxes(g, 1, 2)[:, None] @ (np.eye(3) + turned) @ self.frame0[:, None] \
            + np.swapaxes(self.frame0, 1, 2)[:, None] @ turned @ self.frame0[:, None]
        theta = _log(turn)
        relative = float(np.sqrt((theta ** 2).sum(-1).max()))
        if not relative < LARGEST_LOCAL:
            raise TooFar(f"a point turned by {relative:.3g} rad against its facet (limit {LARGEST_LOCAL:g}): refine the mesh "
                         "there, or take smaller steps")
        d = np.zeros((len(r), 33))
        d[:, 3:9], d[:, 9:15] = -theta[..., 1], theta[..., 0]
        d[:, 15:21], d[:, 21:27], d[:, 27:33] = plane[..., 0], plane[..., 1], theta[..., 2]
        return f, r, d, psi, theta, relative

    def respond(self, d, stiffness=True):
        """The local forces at the local unknowns d and their derivative."""
        return np.einsum("tij,tj->ti", self.k, d) - self.h, self.k

    def energy(self, y):
        d = self.local(y)[2]
        return float(np.einsum("ti,ti->", d, 0.5 * np.einsum("tij,tj->ti", self.k, d) - self.h))

    def evaluate(self, y, *, stiffness=True, push=None):
        """The facets' forces (T, 36) on their unknowns at y and, with ``stiffness``, their derivatives (T, 36, 36). With
        ``push`` (T, 33) instead the forces that these local forces alone would give."""
        eye = self.select
        f, r, d, psi, theta, _ = self.local(y)
        stiffness = stiffness and push is None
        ft = np.swapaxes(f, 1, 2)
        s, k = self.respond(d, stiffness) if push is None else (push, None)
        p = np.einsum("tck,tjk->tjc", f[:, :, :2], np.stack([s[:, 15:21], s[:, 21:27]], axis=2))     # forces, global
        moment = np.stack([s[:, 9:15], -s[:, 3:9], s[:, 27:33]], axis=2)                              # on theta
        inverse = _inverse_spin(theta)
        m = np.einsum("tci,tjki,tjk->tjc", f, inverse, moment, optimize=True)                         # on spins, global
        # the frame's spin W = gamma . (displacements)
        a, b = r[:, 1], r[:, 2]
        e1, e2, n = f[:, :, 0], f[:, :, 1], f[:, :, 2]
        length = np.linalg.norm(a, axis=1)
        b1, b2 = (b * e1).sum(1), (b * e2).sum(1)
        w2 = -n / length[:, None]                                                # by a
        w1a, w1b = w2 * (b1 / b2)[:, None], n / b2[:, None]
        wa = _outer(e1, w1a) + _outer(e2, w2) + _outer(n, e2 / length[:, None])   # (T, 3, 3): spin by a
        wb = _outer(e1, w1b)
        c = -(np.cross(r, p) + m).sum(axis=1)                                     # moment left on the frame
        ga, gb = np.einsum("tij,ti->tj", wa, c), np.einsum("tij,ti->tj", wb, c)
        force = np.zeros((len(r), 6, 6))
        force[:, :, :3] = p
        force[:, 1, :3] += ga
        force[:, 2, :3] += gb
        force[:, 0, :3] -= p.sum(axis=1) + ga + gb
        force[:, :, 3:] = m
        t = spin(psi)
        full = None
        if stiffness:
            da, db = eye[1, :3] - eye[0, :3], eye[2, :3] - eye[0, :3]             # (3, 36)
            w = wa @ da + wb @ db                                                 # (T, 3, 36)
            dr = eye[:, :3] - eye[:1, :3]                                         # (6, 3, 36)
            moved = dr[None] + skew(r) @ w[:, None]                               # change of r in the turning frame
            flat = ft[:, None, :2] @ moved                                        # (T, 6, 2, 36)
            turned = inverse @ (ft[:, None] @ (eye[:, 3:][None] - w[:, None]))    # (T, 6, 3, 36)
            j = np.zeros((len(r), 33, 36))
            j[:, 3:9], j[:, 9:15] = -turned[:, :, 1], turned[:, :, 0]
            j[:, 15:21], j[:, 21:27], j[:, 27:33] = flat[:, :, 0], flat[:, :, 1], turned[:, :, 2]
            kj = k @ j
            dp = f[:, None, :, :2] @ np.stack([kj[:, 15:21], kj[:, 21:27]], axis=2) - skew(p) @ w[:, None]
            dmoment = np.stack([kj[:, 9:15], -kj[:, 3:9], kj[:, 27:33]], axis=2)
            dm = f[:, None] @ (_inverse_spin_transposed_slope(theta, moment) @ turned
                               + np.swapaxes(inverse, -1, -2) @ dmoment) - skew(m) @ w[:, None]
            dc = -(-skew(p) @ dr[None] + skew(r) @ dp + dm).sum(axis=1)
            # c in the frame's axes and the sides of the triangle in it, and how they change
            dl = ft @ (dc + skew(c) @ w)                                          # local components of c
            cl = np.einsum("tki,tk->ti", f, c)
            dlength = np.einsum("tk,kj->tj", e1, da)
            side = ft @ (db[None] + skew(b) @ w)
            db1, db2 = side[:, 0], side[:, 1]
            dn, de2 = -skew(n) @ w, -skew(e2) @ w
            u = (cl[:, 0] * b1 / b2 + cl[:, 1]) / length
            du = ((dl[:, 0] * b1[:, None] + cl[:, :1] * db1 - (cl[:, 0] * b1 / b2)[:, None] * db2) / b2[:, None]
                  + dl[:, 1] - u[:, None] * dlength) / length[:, None]
            v = cl[:, 2] / length
            dv = (dl[:, 2] - v[:, None] * dlength) / length[:, None]
            q = cl[:, 0] / b2
            dq = (dl[:, 0] - q[:, None] * db2) / b2[:, None]
            dga = -u[:, None, None] * dn - _outer(n, du) + v[:, None, None] * de2 + _outer(e2, dv)
            dgb = q[:, None, None] * dn + _outer(n, dq)
            full = np.zeros((len(r), 6, 6, 36))
            full[:, :, :3] = dp
            full[:, 1, :3] += dga
            full[:, 2, :3] += dgb
            full[:, 0, :3] -= dp.sum(axis=1) + dga + dgb
            full[:, :, 3:] = dm
        return self._reduced(y, force, full, psi, t)

    def _reduced(self, y, force, full, psi, t):
        """From the midpoints' displacements to their shifts, and from spins to rotation vectors."""
        geo, eye, count = self.geo, self.select, len(force)
        nodal = y.reshape(-1, 6)
        change = np.broadcast_to(np.eye(36), (count, 36, 36)).reshape(count, 6, 6, 36).copy()
        plane = rotation(psi[:, 3:]) @ self.axes[geo.tri_edges]                                       # (T, 3, 3, 2)
        shift = np.einsum("tkij,tkj->tki", plane, nodal[geo.p2[:, 3:], :2])
        pull = force[:, 3:, :3].copy()
        for k, (i, j) in enumerate(self.ends):
            change[:, 3 + k, :3] = 0.5 * (eye[i, :3] + eye[j, :3]) + plane[:, k] @ eye[3 + k, :2] - skew(shift[:, k]) @ eye[3 + k, 3:]
        change = change.reshape(count, 36, 36)
        back = np.swapaxes(change, 1, 2)
        force = (back @ force.reshape(count, 36, 1)).reshape(count, 6, 6)
        spins = force[:, :, 3:].copy()
        force[:, :, 3:] = np.einsum("tjki,tjk->tji", t, spins)
        force = force.reshape(count, 36)
        if full is None:
            return force, None
        full = (back @ full.reshape(count, 36, 36) @ change).reshape(count, 6, 6, 6, 6)      # rows (point, component), then columns
        for k in range(3):
            m, g = 3 + k, skew(pull[:, k])
            full[:, m, :2, m, 3:] += np.swapaxes(plane[:, k], 1, 2) @ g
            full[:, m, 3:, m, :2] -= g @ plane[:, k]
            full[:, m, 3:, m, 3:] += g @ skew(shift[:, k])
        full[:, :, :, :, 3:] = np.einsum("tpanb,tnbc->tpanc", full[:, :, :, :, 3:], t, optimize=True)
        full[:, :, 3:] = np.einsum("tpba,tpbnc->tpanc", t, full[:, :, 3:], optimize=True)
        bend = _spin_transposed_slope(psi, spins)
        for i in range(6):
            full[:, i, 3:, i, 3:] += bend[:, i]
        return force, full.reshape(count, 36, 36)
