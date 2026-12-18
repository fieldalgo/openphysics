# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases and independent references of the radiated-field validation (galerkin.radiation3d).

Used by tests/galerkin/test_radiation3d.py and test_radiation3d_mie.py. Names follow the pre-registration
(docs/packages/galerkin/radiation3d.md, Validation):

- D: a uniform 1 A filament on the z axis from z = -0.1 m to 0.1 m (0.2 wavelength);
- L: a uniform 1 A square loop of side 0.2 m in z = 0, counter-clockwise about +z;
- M: a perfectly conducting sphere of radius 1/(2 pi) m (ka = 1) in the plane wave x_hat exp(i k0 z).

Wavelength 1 m. The exact far field of a uniform segment is closed form; its power and the finite-distance
field are integrated from closed forms with Gauss-Legendre rules. The PEC Mie series is in mie_pec_series.py.
"""
from functools import lru_cache

import numpy as np

from galerkin.mesh3d import box_mesh

C0 = 299792458.0
MU0 = 1.25663706212e-6
EPS0 = 1.0 / (MU0 * C0 * C0)
ETA0 = MU0 * C0
WAVELENGTH = 1.0
FREQUENCY = C0 / WAVELENGTH
K0 = 2.0 * np.pi / WAVELENGTH
WALLS = ["x0", "x1", "y0", "y1", "z0", "z1"]
HALF_WIRE = 0.1

DIPOLE = [((0.0, 0.0, -HALF_WIRE), (0.0, 0.0, HALF_WIRE))]
LOOP = [((0.1, -0.1, 0.0), (0.1, 0.1, 0.0)), ((0.1, 0.1, 0.0), (-0.1, 0.1, 0.0)),
        ((-0.1, 0.1, 0.0), (-0.1, -0.1, 0.0)), ((-0.1, -0.1, 0.0), (0.1, -0.1, 0.0))]


def centred_box(length, n):
    """box_mesh of side ``length`` with n cells per side, translated to [-length/2, length/2]^3."""
    mesh = box_mesh(length, length, length, n, n, n)
    mesh.nodes[:] -= 0.5 * length
    return mesh


def segment_currents(mesh, space, segments, current=1.0, tol=1e-9):
    """(E,) A: the filament current of the polyline segments along mesh edges, signed low -> high node id."""
    out = np.zeros(space.num_edges)
    nodes = mesh.nodes
    key = space.edges[:, 0].astype(np.int64) * mesh.num_nodes + space.edges[:, 1]
    for a, b in segments:
        a, b = np.asarray(a, float), np.asarray(b, float)
        t = b - a
        length = np.linalg.norm(t)
        t = t / length
        rel = nodes - a
        s = rel @ t
        off = np.linalg.norm(rel - s[:, None] * t, axis=1)
        on = np.flatnonzero((off < tol) & (s > -tol) & (s < length + tol))
        on = on[np.argsort(s[on])]
        assert abs(s[on[0]]) < tol and abs(s[on[-1]] - length) < tol, "segment ends must be mesh nodes"
        for p, q in zip(on[:-1], on[1:]):
            lo, hi = min(p, q), max(p, q)
            e = np.searchsorted(key, np.int64(lo) * mesh.num_nodes + hi)
            assert space.edges[e, 0] == lo and space.edges[e, 1] == hi, "segment must run along mesh edges"
            out[e] += current if p == lo else -current
    return out


def _phi(alpha):
    small = np.abs(alpha) < 1e-8
    safe = np.where(small, 1.0, alpha)
    return np.where(small, 1.0 - 0.5j * alpha, (1.0 - np.exp(-1j * safe)) / (1j * safe))


def exact_far_field(segments, directions, current=1.0):
    """F (N, 3) V of uniform-current segments: (i omega mu0 / 4 pi) (N - (N . r) r), N = int J exp(-ik r.r')."""
    r = np.asarray(directions, float)
    n = np.zeros((len(r), 3), dtype=complex)
    for a, b in segments:
        a, b = np.asarray(a, float), np.asarray(b, float)
        d = b - a
        n += current * d[None, :] * (np.exp(-1j * K0 * (r @ a)) * _phi(K0 * (r @ d)))[:, None]
    n_perp = n - np.sum(n * r, axis=1)[:, None] * r
    return 1j * K0 * ETA0 / (4.0 * np.pi) * n_perp


def sphere_grid(polar, azimuthal):
    """Unit directions and weights of the Gauss-Legendre (cos theta) x uniform (phi) rule; weights sum to 4 pi."""
    x, w = np.polynomial.legendre.leggauss(polar)
    theta = np.repeat(np.arccos(x), azimuthal)
    phi = np.tile(np.arange(azimuthal) * 2.0 * np.pi / azimuthal, polar)
    weights = np.repeat(w, azimuthal) * 2.0 * np.pi / azimuthal
    return unit(theta, phi), weights


def unit(theta, phi):
    theta, phi = np.asarray(theta, float), np.asarray(phi, float)
    return np.stack([np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta)], axis=-1)


@lru_cache(maxsize=None)
def exact_power(name):
    """Radiated power (W) of case D or L by a 200 x 400 rule of the closed-form far field."""
    directions, weights = sphere_grid(200, 400)
    far = exact_far_field(DIPOLE if name == "D" else LOOP, directions)
    return float(np.sum(weights * np.sum(np.abs(far) ** 2, axis=1)) / (2.0 * ETA0))


def exact_field(segments, points, current=1.0, order=200):
    """E (N, 3) V/m of uniform-current segments at points, from the textbook (Jackson 9.18) field of
    electric dipoles p = i I dl / omega (exp(-i omega t)) summed with an ``order``-point Gauss-Legendre rule."""
    points = np.asarray(points, float)
    s, w = np.polynomial.legendre.leggauss(order)
    omega = K0 * C0
    out = np.zeros(points.shape, dtype=complex)
    for a, b in segments:
        a, b = np.asarray(a, float), np.asarray(b, float)
        d = b - a
        for sk, wk in zip(0.5 * (s + 1.0), 0.5 * w):
            p = 1j * current * d * wk / omega                                    # dipole moment, C m
            rvec = points - (a + sk * d)
            r = np.linalg.norm(rvec, axis=1)
            n = rvec / r[:, None]
            g = np.exp(1j * K0 * r)
            np_ = n @ p
            far = K0 * K0 * (np.cross(np.cross(n, np.broadcast_to(p, n.shape)), n)) / r[:, None]
            near = (3.0 * n * np_[:, None] - p[None, :]) * (1.0 / r ** 3 - 1j * K0 / r ** 2)[:, None]
            out += (far + near) * g[:, None] / (4.0 * np.pi * EPS0)
    return out


def relative_l2(a, b, weights):
    """(sum_w |a - b|^2 / sum_w |b|^2)^(1/2) of (N, 3) complex vectors."""
    num = np.sum(weights * np.sum(np.abs(a - b) ** 2, axis=1))
    den = np.sum(weights * np.sum(np.abs(b) ** 2, axis=1))
    return float(np.sqrt(num / den))
