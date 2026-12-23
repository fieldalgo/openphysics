# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Meshes, closed forms and errors of the exterior acoustics tests (NumPy and SciPy only, no engine code).

Unit sphere or unit cube, exp(-i omega t), k in rad/m. Series: Morse and Ingard, Theoretical Acoustics, ch. 7-8.
"""
import numpy as np
from scipy.special import eval_legendre, spherical_jn, spherical_yn

C, RHO = 343.0, 1.2                     # m/s, kg/m^3


def frequency(k):
    return k * C / (2.0 * np.pi)


def _split(corners, faces, m):
    points, triangles, start = [], [], 0
    for face in faces:
        a, b, c = corners[face]
        index = {}
        for i in range(m + 1):
            for j in range(m + 1 - i):
                index[i, j] = start + len(index)
                points.append(a + (b - a) * i / m + (c - a) * j / m)
        for i in range(m):
            for j in range(m - i):
                triangles.append((index[i, j], index[i + 1, j], index[i, j + 1]))
                if i + j < m - 1:
                    triangles.append((index[i + 1, j], index[i + 1, j + 1], index[i, j + 1]))
        start += len(index)
    points = np.array(points)
    _, first, inverse = np.unique(np.round(points * 1e9).astype(np.int64), axis=0, return_index=True,
                                  return_inverse=True)
    return points[first], inverse.ravel()[np.array(triangles)]


def sphere_mesh(m):
    """Unit sphere: every icosahedron face split into m^2 triangles, nodes projected; 10 m^2 + 2 nodes."""
    g = (1.0 + 5.0 ** 0.5) / 2.0
    corners = np.array([[-1, g, 0], [1, g, 0], [-1, -g, 0], [1, -g, 0], [0, -1, g], [0, 1, g], [0, -1, -g], [0, 1, -g],
                        [g, 0, -1], [g, 0, 1], [-g, 0, -1], [-g, 0, 1]], dtype=float)
    faces = np.array([[0, 11, 5], [0, 5, 1], [0, 1, 7], [0, 7, 10], [0, 10, 11], [1, 5, 9], [5, 11, 4], [11, 10, 2],
                      [10, 7, 6], [7, 1, 8], [3, 9, 4], [3, 4, 2], [3, 2, 6], [3, 6, 8], [3, 8, 9], [4, 9, 5],
                      [2, 4, 11], [6, 2, 10], [8, 6, 7], [9, 8, 1]])
    nodes, triangles = _split(corners, faces, m)
    return nodes / np.linalg.norm(nodes, axis=1)[:, None], triangles


def cube_mesh(m):
    """Unit cube centred at the origin, 12 m^2 triangles, 6 m^2 + 2 nodes."""
    corners = np.array([[x, y, z] for x in (0, 1) for y in (0, 1) for z in (0, 1)], dtype=float) - 0.5
    quads = [(0, 1, 3, 2), (4, 6, 7, 5), (0, 4, 5, 1), (2, 3, 7, 6), (0, 2, 6, 4), (1, 5, 7, 3)]
    return _split(corners, np.array([t for a, b, c, d in quads for t in ((a, b, c), (a, c, d))]), m)


def two_spheres_mesh(m, spacing=2.5):
    nodes, triangles = sphere_mesh(m)
    shift = np.array([spacing / 2.0, 0.0, 0.0])
    return np.concatenate([nodes - shift, nodes + shift]), np.concatenate([triangles, triangles + len(nodes)])


def normals(nodes, triangles):
    p = nodes[triangles]
    n = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
    return n / np.linalg.norm(n, axis=1)[:, None]


def hankel(n, x, derivative=False):
    return spherical_jn(n, x, derivative) + 1j * spherical_yn(n, x, derivative)


# -- unit sphere, sources per unit dp/dr: p is the pressure, q = dp/dr on the surface -------------------------------

def pulsating(k):
    """Surface pressure for dp/dr = 1 on r = 1."""
    return 1.0 / (1j * k - 1.0)


def oscillating(k, cosine):
    """Surface pressure for dp/dr = cos(theta) on r = 1 (rigid translation)."""
    return hankel(1, k) / (k * hankel(1, k, True)) * cosine


def _terms(k):
    return int(np.ceil(k)) + 25


def rigid_surface(k, cosine):
    """Total pressure on the rigid unit sphere in exp(i k z)."""
    return sum((2 * n + 1) * 1j ** n * (1j / k ** 2) / hankel(n, k, True) * eval_legendre(n, cosine)
               for n in range(_terms(k)))


def _scattering_coefficient(n, k):
    return -(2 * n + 1) * 1j ** n * spherical_jn(n, k, True) / hankel(n, k, True)


def rigid_field(k, radius, cosine):
    """Total pressure outside the rigid unit sphere, r > 1."""
    scattered = sum(_scattering_coefficient(n, k) * hankel(n, k * radius) * eval_legendre(n, cosine)
                    for n in range(_terms(k)))
    return np.exp(1j * k * radius * cosine) + scattered


def rigid_far(k, cosine):
    """F of the wave scattered by the rigid unit sphere, p -> F exp(i k r)/r."""
    return sum(_scattering_coefficient(n, k) * (-1j) ** (n + 1) / k * eval_legendre(n, cosine)
               for n in range(_terms(k)))


def oscillating_far(k, cosine):
    return -1.0 / (k ** 2 * hankel(1, k, True)) * cosine


def oscillating_power(k):
    """Radiated power, W, of the unit sphere oscillating with 1 m/s amplitude in the fluid (C, RHO)."""
    z = 1j * k * RHO * C * hankel(1, k) / (k * hankel(1, k, True))      # p/v at the pole: dp/dr = i omega rho v
    return 0.5 * z.real * 4.0 * np.pi / 3.0


def pulsating_power(k):
    """Radiated power, W, of the unit sphere pulsating with 1 m/s amplitude in the fluid (C, RHO)."""
    return 0.5 * RHO * C * 4.0 * np.pi * k ** 2 / (1.0 + k ** 2)


def translating_power_in_wave(k, speed, amplitude):
    """(power of its own sound, complex work of the wave) of the unit sphere translating with ``speed`` (complex, m/s)
    along z in the wave ``amplitude`` exp(i k z): the power given to the fluid is the first plus the second's real part.
    Only the n = 1 term of the rigid sphere's surface pressure, 3 i (i/k^2)/h_1'(k) cos(theta), works on a translation."""
    pressure = 3j * (1j / k ** 2) / hankel(1, k, True) * amplitude
    return abs(speed) ** 2 * oscillating_power(k), 0.5 * pressure * np.conj(speed) * 4.0 * np.pi / 3.0


def monopole(k, points, source):
    """(p, grad p) of exp(i k r)/(4 pi r) about ``source``."""
    d = points - source
    r = np.linalg.norm(d, axis=-1)
    p = np.exp(1j * k * r) / (4.0 * np.pi * r)
    return p, (p * (1j * k * r - 1.0) / r ** 2)[..., None] * d


def monopole_pair_power(k, distance, first, second):
    """Radiated power, W, of ``first`` and ``second`` times the monopole above, ``distance`` apart, in the fluid."""
    cross = 2.0 * (first * np.conj(second)).real * np.sinc(k * distance / np.pi)
    return (abs(first) ** 2 + abs(second) ** 2 + cross) / (8.0 * np.pi * RHO * C)


def mean_flux(k, nodes, triangles, sources, order=5):
    """Mean of dp/dn over each triangle for monopoles at ``sources`` (independent tensor Gauss rule)."""
    x, w = np.polynomial.legendre.leggauss(order)
    x, w = (x + 1) / 2, w / 2
    u, v = np.repeat(x, order), np.tile(x, order)
    weight = 2 * u * np.repeat(w, order) * np.tile(w, order)
    corner = nodes[triangles]
    points = np.einsum("qa,tai->tqi", np.stack([1 - u, u * (1 - v), u * v], axis=1), corner)
    n = normals(nodes, triangles)
    return sum(np.einsum("tqi,ti,q->t", monopole(k, points, s)[1], n, weight) for s in sources)


def l2(nodes, triangles, values):
    """Surface L2 norm of the P1 function with nodal ``values``."""
    p = nodes[triangles]
    area = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
    f = values[triangles]
    return np.sqrt(np.sum(area / 12.0 * (np.abs(f.sum(axis=1)) ** 2 + np.sum(np.abs(f) ** 2, axis=1))))


def relative_error(nodes, triangles, values, exact):
    exact = np.broadcast_to(exact, values.shape)
    return l2(nodes, triangles, values - exact) / l2(nodes, triangles, exact)
