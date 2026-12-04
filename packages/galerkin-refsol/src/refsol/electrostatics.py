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
           "layered_plate_capacitance", "two_shell_capacitance_matrix", "coax_potential",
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
