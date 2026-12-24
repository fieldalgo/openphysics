# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-SKIN-DEPTH``: a conductor meshed too coarsely for its skin depth, judged after a 3D eddy-current solve.

On lowest-order edge elements the loss is off by about 0.05 q, q the mean of (h / delta)^2 over the conducting tetrahedra
weighted by their loss, h^2 the mean square of a tetrahedron's edges and delta = sqrt(2 / (omega mu sigma)). The factor was
between 0.045 and 0.06 on 180 random rods up to q = 3; beyond it the errors are large and of either sign. Thick elements in the
depth of a conductor, where no current flows, do not count.

q sees elements that are long against the skin depth, not elements that are long against the body. ``loss_error`` sees those: an
estimate of the error of the loss from the jumps of the field between elements, and from the volume that the mesh of a curved body lacks.
"""
from __future__ import annotations

import math

import numpy as np

#: q above which the mesh is reported: chosen on 180 rods, of which 86 were off by more than 0.05
SKIN_LIMIT = 0.65
#: ``loss_error`` above which the mesh is reported: chosen on 168 documents of five shapes, of which 83 were off by more than 0.05
LOSS_ERROR_LIMIT = 0.05
#: the smallest part of the present size that the warning gives to try at once
LARGEST_REFINEMENT = 0.25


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


def loss_error(eddy, currents, sigma, relative_permeability, volumes) -> float:
    """An estimate of the relative error of the loss at the real port ``currents`` of a harmonic solve: the real parts of galerkin's
    ``impedance_error`` over the loss, and 5/3 of the part of each region's volume that the mesh lacks (or has too much), weighted by
    the region's loss: at low frequency the loss of a body goes as the 5/3 power of its volume. ``volumes`` holds the exact volumes
    in m^3 of the regions for which the geometry gives them."""
    from galerkin.eddy_current3d import electric_field_at_centroids, impedance_error, port_coefficients
    c = port_coefficients(eddy, currents=currents)
    sigma, regions, volume = np.asarray(sigma, dtype=float), np.asarray(eddy.mesh.regions), np.asarray(eddy.mesh.volumes())
    field = electric_field_at_centroids(eddy)[:, :, :len(c)] @ c
    loss = sigma * np.sum(np.abs(field) ** 2, axis=1) * volume
    if not loss.sum() > 0:
        return 0.0
    magnetic, electric = impedance_error(eddy, c, sigma, relative_permeability)
    missing = sum(loss[regions == i].sum() * abs(volume[regions == i].sum() / volumes[name] - 1.0)
                  for i, name in enumerate(eddy.mesh.region_names) if name in volumes)
    return float((abs(magnetic.real) + abs(electric) + 5.0 / 3.0 * missing) / loss.sum())


def exact_volumes(built) -> dict:
    """``{region: m^3}`` of a ``build_mesh3d`` result with cylinders or spheres, or empty: other meshes have the volumes of their
    document, or no exact ones to compare with."""
    model = getattr(built, "complex", None)
    return {name: model.volume_m3(name) for name in model.region_names()} if getattr(model, "curved", False) else {}


def warn_skin_depth(doc, mesh, sigma, relative_permeability, angular_frequency, loss_density, error=0.0) -> None:
    """Add ``W-SKIN-DEPTH`` at ``mesh.element_size`` when ``loss_weighted_ratio`` is above ``SKIN_LIMIT`` or ``error``, the
    ``loss_error`` of a harmonic solve, above ``LOSS_ERROR_LIMIT``."""
    from physmat.units import Diagnostic

    from .diagnostics import report_late
    q, region, count, length = loss_weighted_ratio(mesh, sigma, relative_permeability, angular_frequency, loss_density)
    if q <= SKIN_LIMIT and not error > LOSS_ERROR_LIMIT:
        return
    ratio = min(math.sqrt(0.6 * limit / value) for value, limit in ((q, SKIN_LIMIT), (error, LOSS_ERROR_LIMIT)) if value > limit)
    size = length * max(ratio, LARGEST_REFINEMENT)
    # the tetrahedra grow as the cube of the refinement of that region
    count_now = int(np.count_nonzero(np.asarray(mesh.regions) == list(mesh.region_names).index(region)))
    needed = len(mesh.tets) + count_now * ((length / size) ** 3 - 1.0)
    most = int(doc.si["mesh"].get("element_count_limit") or 600_000)
    advice = (f"Try elements of {size:.2g} m there, by the element_size of that feature or of the mesh, and compare" if needed <= most else
              f"Elements of {size:.2g} m there would make about {needed:.2g} tetrahedra, over the {most} that a mesh may have, and this "
              "kind has no second-order elements: solve a body of revolution with em.eddy_current_axisymmetric, or a part of the "
              "body cut at its planes of symmetry")
    why = "too long for the skin depth" if q > SKIN_LIMIT else "too long for the shape of the conductor and its field"
    report_late(doc, Diagnostic("W-SKIN-DEPTH", "mesh.element_size", (
        f"the elements are {why}: where region {region!r} carries its loss it has {count:.2g} per skin depth "
        f"({length:.3g} m elements), and the loss and the resistance may be off by about {max(0.05 * q, error):.0%} or more. "
        + advice)))
