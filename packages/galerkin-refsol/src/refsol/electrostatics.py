# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Closed-form electrostatics: 2D capacitances per metre of depth (F/m) and 3D capacitances (F).

- coaxial line between radii a < b filled with eps_r: C = 2 pi eps0 eps_r / ln(b/a)
- parallel plates with two dielectric layers in series (exact in P1, since the
  potential is linear in each layer)
- the coaxial potential and field magnitude are re-exported from ``metallic``
- 3D, in F: concentric spheres, C = 4 pi eps0 eps_r a b / (b - a); a plate of sides (lx, ly) with
  any number of dielectric layers in series, C = eps0 lx ly / sum(h_k / eps_k); and the 2 x 2
  Maxwell matrix of an inner sphere and a middle sphere against a grounded outer sphere
- 3D in open space (zero potential at infinity), in F: an inner sphere and a thick spherical shell
  around it, and two spheres outside each other (the bispherical series, checked against the
  image-charge recursion); a sphere and a coaxial disk over a grounded plane (the classical image series,
  Love's integral equation)

SI throughout, keyword-only registry names; a str for a quantity raises TypeError.
The radii are the pair ``position`` (inner, outer) and the layers give one
``thickness`` and one ``relative_permittivity`` each, as refsol's other layered
closed forms do. Each function returns a ``capacitance_per_depth`` value, the 2D
cross-section quantity galerkin's ``capacitance_matrix`` is checked against.

``relative_permittivity`` may be complex under exp(-i omega t), with
``Im(eps_r) >= 0`` for a loss (``eps' (1 + i tan d)``); the capacitance is then complex
with ``Im C >= 0``, the loss. Both closed forms are the same formula in either time
convention, so nothing is converted.
"""

from __future__ import annotations

import numpy as np
from scipy.constants import epsilon_0

from ._checks import pair, refuse_text
from .metallic import coax_field_magnitude, coax_potential

__all__ = ["coax_capacitance", "two_layer_plate_capacitance", "concentric_sphere_capacitance",
           "layered_plate_capacitance", "two_shell_capacitance_matrix", "open_shell_capacitance_matrix",
           "two_sphere_capacitance_matrix", "sphere_over_ground_plane_capacitance",
           "disk_over_ground_plane_capacitance", "coax_potential",
           "coax_field_magnitude", "epsilon_0"]


def coax_capacitance(*, position, relative_permittivity=1.0):
    """Capacitance per metre of depth (F/m) of a coaxial line.

    position: the radii (a, b) of the inner and outer conductor, 0 < a < b (m;
    only their ratio enters). C = 2 pi eps0 eps_r / ln(b/a); a complex
    ``relative_permittivity`` (exp(-i omega t)) gives a complex C.
    """
    refuse_text(position=position, relative_permittivity=relative_permittivity)
    a, b = pair(position, "position")
    if not 0.0 < a < b:
        raise ValueError("position must be the coax radii (a, b) with 0 < a < b")
    return 2.0 * np.pi * epsilon_0 * relative_permittivity / np.log(b / a)


def two_layer_plate_capacitance(*, thickness, relative_permittivity, length):
    """Capacitance per metre of depth (F/m) of a parallel-plate capacitor with two layers.

    Plates of extent ``length`` (m, along the cross-section) are separated by a
    layer of ``thickness[0]`` and ``relative_permittivity[0]`` followed by one of
    ``thickness[1]`` and ``relative_permittivity[1]``: the series combination
    C = eps0 length / (h1/eps1 + h2/eps2), without fringing (the field is
    normal to the plates and the side boundaries are insulated). The potential
    is linear in each layer, so a P1 mesh whose interface follows element
    edges reproduces this value to roundoff.
    """
    refuse_text(thickness=thickness, relative_permittivity=relative_permittivity, length=length)
    h1, h2 = pair(thickness, "thickness")
    eps1, eps2 = pair(relative_permittivity, "relative_permittivity")
    if h1 <= 0 or h2 <= 0 or length <= 0:
        raise ValueError("the layer thicknesses and the plate length must be positive")
    return epsilon_0 * length / (h1 / eps1 + h2 / eps2)


def _sphere_gap(a, b, eps):
    return 4.0 * np.pi * epsilon_0 * eps * a * b / (b - a)


def concentric_sphere_capacitance(*, position, relative_permittivity=1.0):
    """Capacitance (F) between concentric spheres of radii (a, b), 0 < a < b, in metres.

    C = 4 pi eps0 eps_r a b / (b - a), the charge Q on the inner sphere per volt when the
    field is Q / (4 pi eps0 eps_r r^2) in the gap. A complex ``relative_permittivity``
    (exp(-i omega t), Im >= 0 a loss) gives a complex C with Im C >= 0.
    """
    refuse_text(position=position, relative_permittivity=relative_permittivity)
    a, b = pair(position, "position")
    if not 0.0 < a < b:
        raise ValueError("position must be the sphere radii (a, b) with 0 < a < b")
    return _sphere_gap(a, b, relative_permittivity)


def layered_plate_capacitance(*, thickness, relative_permittivity, length):
    """Capacitance (F) of a parallel-plate capacitor with dielectric layers in series.

    ``length`` is the pair of plate sides (lx, ly) in metres. ``thickness`` (m) and
    ``relative_permittivity`` give one value per layer, any number of layers:
    C = eps0 lx ly / sum(h_k / eps_k), without fringing (the field is normal to the
    plates and the sides are insulated). The potential is linear in each layer, so a P1
    tetrahedral mesh whose layer interfaces follow element faces reproduces this value to
    roundoff. A complex permittivity (exp(-i omega t)) gives a complex C.
    """
    refuse_text(thickness=thickness, relative_permittivity=relative_permittivity, length=length)
    lx, ly = pair(length, "length")
    h = np.atleast_1d(np.asarray(thickness, dtype=float))
    eps = np.atleast_1d(np.asarray(relative_permittivity))
    if h.ndim != 1 or h.shape != eps.shape or not h.size:
        raise ValueError("thickness and relative_permittivity must give one value per layer")
    if np.any(h <= 0) or not lx > 0 or not ly > 0:
        raise ValueError("the layer thicknesses and the plate sides must be positive")
    return epsilon_0 * lx * ly / np.sum(h / eps)


def two_shell_capacitance_matrix(*, position, relative_permittivity):
    """Maxwell capacitance matrix (F, 2 x 2) of an inner sphere and a middle sphere against a grounded outer one.

    position: radii (a, b, c), 0 < a < b < c (m); relative_permittivity: (eps1, eps2) of the
    gaps a-b and b-c. With Ca = 4 pi eps0 eps1 a b / (b - a) and Cb = 4 pi eps0 eps2 b c / (c - b)
    the matrix is [[Ca, -Ca], [-Ca, Ca + Cb]] (rows and columns: inner, middle). Complex
    permittivities (exp(-i omega t)) give a complex matrix.
    """
    refuse_text(position=position, relative_permittivity=relative_permittivity)
    radii = np.asarray(position, dtype=float)
    if radii.shape != (3,) or not 0.0 < radii[0] < radii[1] < radii[2]:
        raise ValueError("position must be the radii (a, b, c) with 0 < a < b < c")
    eps1, eps2 = pair(relative_permittivity, "relative_permittivity")
    a, b, c = radii
    ca, cb = _sphere_gap(a, b, eps1), _sphere_gap(b, c, eps2)
    return np.array([[ca, -ca], [-ca, ca + cb]])


def open_shell_capacitance_matrix(*, position, relative_permittivity):
    """Maxwell matrix (F, 2 x 2) of an inner sphere and a thick conducting shell around it, in open space.

    position: radii (a, b, c), 0 < a < b < c (m): the inner sphere a, the shell between b and c.
    relative_permittivity: (eps1, eps2) of the gap a-b and of all space outside c. Infinity is the
    reference. With Ca = 4 pi eps0 eps1 a b / (b - a) the matrix is
    [[Ca, -Ca], [-Ca, Ca + 4 pi eps0 eps2 c]] (rows and columns: inner, shell).
    """
    refuse_text(position=position, relative_permittivity=relative_permittivity)
    radii = np.asarray(position, dtype=float)
    if radii.shape != (3,) or not 0.0 < radii[0] < radii[1] < radii[2]:
        raise ValueError("position must be the radii (a, b, c) with 0 < a < b < c")
    eps1, eps2 = pair(relative_permittivity, "relative_permittivity")
    a, b, c = radii
    ca = _sphere_gap(a, b, eps1)
    return np.array([[ca, -ca], [-ca, ca + 4.0 * np.pi * epsilon_0 * eps2 * c]])


def _two_sphere_images(a, b, d):
    """C / (4 pi) for spheres a at 0 and b at d by image charges (each excitation until |q| < 1e-18 q0)."""
    radii, centres = (a, b), (0.0, d)
    C = np.zeros((2, 2))
    for excited in (0, 1):
        q, z, owner = radii[excited], centres[excited], excited
        sums = [0.0, 0.0]
        sums[owner] += q
        while abs(q) >= 1e-18 * radii[excited]:
            other = 1 - owner
            r = abs(z - centres[other])
            q = -q * radii[other] / r
            z = centres[other] + np.copysign(radii[other] ** 2 / r, z - centres[other])
            owner = other
            sums[owner] += q
        C[:, excited] = sums
    return C


def _two_sphere_series(a, b, d):
    """C / (4 pi) by the bispherical series (J. Lekner, J. Electrostatics 69 (2011) 11-14)."""
    U = np.arccosh((d * d - a * a - b * b) / (2 * a * b))
    n = np.arange(0, 200000, dtype=float)
    s = np.sinh(U)
    with np.errstate(over="ignore"):
        caa = np.sum(1.0 / (a * np.sinh(n * U) + b * np.sinh((n + 1) * U)))
        cbb = np.sum(1.0 / (b * np.sinh(n * U) + a * np.sinh((n + 1) * U)))
        cab = np.sum(1.0 / np.sinh(n[1:] * U))
    return np.array([[a * b * s * caa, -(a * b / d) * s * cab], [-(a * b / d) * s * cab, a * b * s * cbb]])


def two_sphere_capacitance_matrix(*, position, length, relative_permittivity=1.0):
    """Maxwell matrix (F, 2 x 2) of two conducting spheres in open space.

    position: the radii (a, b) in metres; length: the distance between their centres, > a + b.
    relative_permittivity: of all space. Infinity is the reference. The bispherical series
    (cosh U = (d^2 - a^2 - b^2)/(2ab)): C_aa = 4 pi eps ab sinh U sum_{n>=0} 1/(a sinh nU + b sinh(n+1)U),
    C_bb the same with a and b exchanged, C_ab = -4 pi eps (ab/d) sinh U sum_{n>=1} 1/sinh nU; checked
    against the image-charge recursion to 1e-12 of C_aa (ValueError otherwise).
    """
    refuse_text(position=position, length=length, relative_permittivity=relative_permittivity)
    a, b = pair(position, "position")
    d = float(length)
    if not (a > 0 and b > 0 and d > a + b):
        raise ValueError("position must be the radii (a, b) > 0 and length the centre distance > a + b")
    series, images = _two_sphere_series(a, b, d), _two_sphere_images(a, b, d)
    if np.max(np.abs(series - images)) > 1e-12 * max(series[0, 0], series[1, 1]):
        raise ValueError("the bispherical series and the image recursion disagree; refusing the value")
    return 4.0 * np.pi * epsilon_0 * relative_permittivity * series


def sphere_over_ground_plane_capacitance(*, position, relative_permittivity=1.0):
    """Capacitance (F) of a sphere over an infinite grounded plane.

    position: (a, h), the radius and the height of the centre above the plane, 0 < a < h (m).
    C = 4 pi eps a sinh(alpha) sum_{n>=1} 1/sinh(n alpha), cosh(alpha) = h/a (the image series), checked
    against two_sphere_capacitance_matrix at distance 2h (C_aa - C_ab) to 1e-12 (ValueError otherwise).
    """
    refuse_text(position=position, relative_permittivity=relative_permittivity)
    a, h = pair(position, "position")
    if not 0.0 < a < h:
        raise ValueError("position must be (radius, centre height) with 0 < radius < height")
    alpha = np.arccosh(h / a)
    n = np.arange(1, 200000, dtype=float)
    with np.errstate(over="ignore"):
        series = a * np.sinh(alpha) * np.sum(1.0 / np.sinh(n * alpha))
    pair_matrix = _two_sphere_series(a, a, 2 * h)
    if abs(series - (pair_matrix[0, 0] - pair_matrix[0, 1])) > 1e-12 * series:
        raise ValueError("the image series and the two-sphere series disagree; refusing the value")
    return 4.0 * np.pi * epsilon_0 * relative_permittivity * series


def _love(a, h, nodes):
    k = 2.0 * h / a
    x, w = np.polynomial.legendre.leggauss(nodes)
    kernel = k / (k * k + (x[:, None] - x[None, :]) ** 2) / np.pi
    f = np.linalg.solve(np.eye(nodes) - kernel * w[None, :], np.ones(nodes))
    return a / np.pi * np.dot(w, f)


def disk_over_ground_plane_capacitance(*, position, relative_permittivity=1.0):
    """Capacitance (F) of a thin disk parallel to an infinite grounded plane, centred over it.

    position: (a, h), the disk radius and its height above the plane (m). By the image method the disk and
    its image at -V form Love's capacitor at distance d = 2h: f(x) - (1/pi) int_{-1}^{1} k f(t) /
    (k^2 + (x - t)^2) dt = 1, k = d/a, and C = Q/V = 4 eps a int f. Solved by Gauss-Legendre Nystrom,
    doubling the nodes from 400 until two successive values agree to 1e-10 (ValueError beyond 6400 nodes; a
    disk much closer to the plane than a/1000 needs more).
    """
    refuse_text(position=position, relative_permittivity=relative_permittivity)
    a, h = pair(position, "position")
    if not (a > 0 and h > 0):
        raise ValueError("position must be (radius, height) > 0")
    nodes, coarse = 400, _love(a, h, 400)
    while True:
        nodes *= 2
        fine = _love(a, h, nodes)
        if abs(coarse - fine) <= 1e-10 * fine:
            break
        if nodes >= 6400:
            raise ValueError("Love's equation did not converge at 6400 nodes; refusing the value")
        coarse = fine
    return 4.0 * np.pi * epsilon_0 * relative_permittivity * fine
