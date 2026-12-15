# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Field transfer between two tetrahedral meshes of one run (cad_document_v15.md section 9), on galerkin's
``coupling.transfer3d``.

``interpolate_nodal3d`` moves a nodal field (a temperature) by P1 interpolation; ``project_density3d`` moves a
density per tetrahedron (a heat source) by a degree-2 quadrature rescaled per body so that each body's total
is kept. Both locate each target point among the source tetrahedra of its own body; a point outside them
takes the nearest point of that body's source boundary when it lies within the body's limit (section 9.4)
and refuses the transfer with ``TransferRefused`` ``reason`` ``outside`` beyond it. Two meshes that do not
hold the same bodies refuse with ``reason`` ``bodies``. Meshes are galerkin ``Mesh3D`` in metres whose
``region_names`` name the bodies; limits are in metres per body name.
"""
from dataclasses import dataclass

import numpy as np

__all__ = ["TransferRefused", "interpolate_nodal3d", "project_density3d"]


class TransferRefused(ValueError):
    """A field that cannot be moved (cad_document_v15.md section 9.4): ``reason`` ``outside`` with ``body``
    (its name), ``point_m`` (the first point beyond the limit, in point order), ``distance_m`` and
    ``limit_m``; or ``reason`` ``bodies`` with ``bodies``, the bodies in one mesh only."""

    def __init__(self, reason, message, **params):
        super().__init__(message)
        self.reason = reason
        self.params = params
        for k, v in params.items():
            setattr(self, k, v)


@dataclass(frozen=True)
class Interpolation:
    """``values`` at the target nodes; ``nodes_outside`` the target nodes that took the rule of section 9.4
    and ``max_outside_m`` their largest distance (0 when none)."""
    values: np.ndarray
    nodes_outside: int
    max_outside_m: float


@dataclass(frozen=True)
class Projection:
    """``raw`` and ``density`` (rescaled) per target tetrahedron; ``bodies`` {name: {"total_source",
    "total_raw", "total_target"}} (W for a heat source density in W/m³); the totals over all bodies and
    both relative errors against the source total; ``points_outside`` the quadrature points that took the
    rule of section 9.4 and ``max_outside_m`` their largest distance."""
    raw: np.ndarray
    density: np.ndarray
    bodies: dict
    total_source: float
    total_raw: float
    total_target: float
    relative_error_raw: float
    relative_error: float
    points_outside: int
    max_outside_m: float


def _bodies(source, target):
    names = list(source.region_names or ())
    other = list(target.region_names or ())
    if names != other:
        only = sorted(set(names) ^ set(other)) or sorted(set(names))
        raise TransferRefused("bodies", "The two meshes do not hold the same bodies.", bodies=only)
    return names


def _limits(names, limits_m):
    return {i: float(limits_m.get(n, 0.0)) for i, n in enumerate(names)}


def _refused(error, names):
    """The first refused point of galerkin's ``TransferRefused`` as this module's refusal."""
    b = int(error.bodies[0])
    return TransferRefused("outside", "A point of the target mesh lies outside the source mesh beyond the limit.",
                           body=names[b], point_m=[float(x) for x in error.points[0]],
                           distance_m=float(error.distances[0]), limit_m=float(error.limits[0]))


def interpolate_nodal3d(source, values, target, limits_m):
    """The nodal field ``values`` of ``source`` at the nodes of ``target`` (section 9.2), each node in its
    body; ``limits_m`` {body name: metres} (section 9.4; a body left out has limit 0). Returns an
    ``Interpolation``; raises ``TransferRefused``."""
    from galerkin.coupling import transfer3d as t
    names = _bodies(source, target)
    try:
        got = t.interpolate_p1(source, values, target, limit=_limits(names, limits_m))
    except t.TransferRefused as error:
        raise _refused(error, names) from None
    return Interpolation(np.asarray(got.values, dtype=float), int(got.nodes_outside), float(got.max_outside))


def project_density3d(source, density, target, limits_m):
    """The density ``density`` (one value per source tetrahedron) on the tetrahedra of ``target`` (section
    9.3): the quadrature's raw density, then each body rescaled to its source total. Returns a
    ``Projection``; raises ``TransferRefused``."""
    from galerkin.coupling import transfer3d as t
    names = _bodies(source, target)
    try:
        got = t.transfer_conservative(source, density, target, limit=_limits(names, limits_m))
    except t.TransferRefused as error:
        raise _refused(error, names) from None
    bodies = {names[b]: {k: float(v) for k, v in entry.items()} for b, entry in sorted(got.bodies.items())}
    return Projection(np.asarray(got.raw, dtype=float), np.asarray(got.density, dtype=float), bodies,
                      float(got.total_source), float(got.total_raw), float(got.total_target),
                      float(got.relative_error_raw), float(got.relative_error), int(got.points_outside),
                      float(got.max_outside))
