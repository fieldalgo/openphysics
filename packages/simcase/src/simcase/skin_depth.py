# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-SKIN-DEPTH``: a conductor meshed too coarsely for its skin depth, judged after a 3D eddy-current solve.

On lowest-order edge elements the loss is off by about 0.05 q, q the mean of (h / delta)^2 over the conducting tetrahedra
weighted by their loss, h^2 the mean square of a tetrahedron's edges and delta = sqrt(2 / (omega mu sigma)). The factor was
between 0.045 and 0.06 on 180 random rods up to q = 3; beyond it the errors are large and of either sign. Thick elements in the
depth of a conductor, where no current flows, do not count.
"""
from __future__ import annotations

import math

import numpy as np

#: q above which the mesh is reported: chosen on 180 rods, of which 86 were off by more than 0.05
SKIN_LIMIT = 0.65


def loss_weighted_ratio(mesh, sigma, relative_permeability, angular_frequency, loss_density) -> tuple:
    """``(q, region, elements per skin depth there, their mean edge in m)``; q is 0 without a loss. The region is the one with
    the largest part of q, and its two lengths are weighted by the loss."""
    from scipy.constants import mu_0
    sigma, regions = np.asarray(sigma, dtype=float), np.asarray(mesh.regions)
    metal = np.flatnonzero(sigma > 0)
    corner = np.asarray(mesh.nodes, dtype=float)[np.asarray(mesh.tets)[metal][:, :4]]
    square = np.mean([np.sum((corner[:, i] - corner[:, j]) ** 2, axis=1) for i in range(4) for j in range(i)], axis=0)
    weight = np.asarray(loss_density, dtype=float)[metal] * np.abs(np.linalg.det(corner[:, 1:] - corner[:, :1])) / 6.0
    if not weight.sum() > 0:
        return 0.0, "", math.inf, 0.0
    delta = 2.0 / (angular_frequency * mu_0 * np.asarray(relative_permeability, dtype=float)[metal] * sigma[metal])
    part = weight / weight.sum() * square / delta
    worst = int(np.argmax(np.bincount(regions[metal], part)))
    mine = regions[metal] == worst
    length = math.sqrt(np.average(square[mine], weights=weight[mine]))
    return float(part.sum()), list(mesh.region_names)[worst], math.sqrt(np.average(delta[mine], weights=weight[mine])) / length, length


def warn_skin_depth(doc, mesh, sigma, relative_permeability, angular_frequency, loss_density) -> None:
    """Add ``W-SKIN-DEPTH`` at ``mesh.element_size`` when ``loss_weighted_ratio`` is above ``SKIN_LIMIT``."""
    from physmat.units import Diagnostic

    from .diagnostics import report_late
    q, region, count, length = loss_weighted_ratio(mesh, sigma, relative_permeability, angular_frequency, loss_density)
    if q <= SKIN_LIMIT:
        return
    size = length * math.sqrt(0.6 * SKIN_LIMIT / q)
    report_late(doc, Diagnostic("W-SKIN-DEPTH", "mesh.element_size", (
        f"the elements are too long for the skin depth: where region {region!r} carries its loss it has {count:.2g} per skin depth "
        f"({length:.3g} m elements), and the loss and the resistance may be off by about {0.05 * q:.0%} or more. Try elements of "
        f"{size:.2g} m there, by the element_size of that feature or of the mesh, and compare")))
