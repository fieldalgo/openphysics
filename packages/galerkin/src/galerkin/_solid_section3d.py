# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Directed plane sections of straight-sided tetrahedra, integrated in material coordinates."""
from fractions import Fraction
from math import fsum

import numpy as np

from ._public import refuse_text
from .core.checks import real_array


# This positive triangle rule integrates all cubics exactly. Its nodes are the
# corners, the three midpoints and the centroid. Each quadrature sample keeps
# its parent tetrahedron's ID even when it lies on an element boundary.
_CORNERS = np.eye(4)
_TRI_POINTS = np.array([[1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [.5, .5, 0.],
                        [0., .5, .5], [.5, 0., .5], [1/3, 1/3, 1/3]])
_TRI_WEIGHTS = np.array([1/20, 1/20, 1/20, 2/15, 2/15, 2/15, 9/20])


def _vector(value, name):
    refuse_text(name, value)
    vector = real_array(value, name)
    if vector.shape != (3,):
        raise ValueError(f"{name} must be a finite Cartesian vector with three components")
    return vector


def _region_ids(mesh, regions):
    if regions is None:
        return None
    try:
        wanted = (regions,) if isinstance(regions, str) else tuple(regions)
    except TypeError as exc:
        raise ValueError("regions must contain material region names") from exc
    if (not wanted or not all(isinstance(name, str) for name in wanted)
            or len(set(wanted)) != len(wanted)):
        raise ValueError("regions must contain distinct material region names and cannot be empty")
    if mesh.regions is None or mesh.region_names is None:
        raise ValueError("regions requires a mesh with named material regions")
    names = list(mesh.region_names)
    if not set(wanted).issubset(names):
        raise ValueError(f"unknown section region; available region names are {names!r}")
    return np.array([names.index(name) for name in wanted])


def _intersection(distance, low, high):
    a, b = -distance[low], distance[high]
    scale = max(a, b)
    a, b = a / scale, b / scale
    bary = np.zeros(4)
    bary[low], bary[high] = b / (a+b), a / (a+b)
    return bary


def _cut_triangles(distance):
    """Barycentric triangles for an intersected tetrahedron with a negative vertex."""
    low, high = np.flatnonzero(distance < 0.), np.flatnonzero(distance > 0.)
    if len(low) == len(high) == 2:
        # Walk the four crossing edges in cyclic order, with no angle sort.
        quad = [_intersection(distance, i, j) for i, j in
                ((low[0], high[0]), (low[1], high[0]), (low[1], high[1]), (low[0], high[1]))]
        return [(quad[0], quad[1], quad[2]), (quad[0], quad[2], quad[3])]
    polygon = list(_CORNERS[distance == 0.])
    polygon.extend(_intersection(distance, i, j) for i in low for j in high)
    return [polygon] if len(polygon) == 3 else []


def _sums(vectors):
    return np.array([_finite_sum(col) for col in vectors.reshape(-1, 3).T])


def _finite_sum(values):
    try:
        total = fsum(values)
    except (OverflowError, ValueError) as exc:
        raise ValueError("section integral exceeds floating-point range") from exc
    if not np.isfinite(total):
        raise ValueError("section integral exceeds floating-point range")
    return total


def _plane_offset(reference, point, axes):
    # The point defining the plane may be very far away along a tangent.
    # Three exact binary products once per reference avoid losing local
    # distances in the subtraction or in the projection of that offset.
    offset = sum((Fraction(float(x)) - Fraction(float(p))) * Fraction(float(a))
                 for x, p, a in zip(reference, point, axes))
    try:
        return float(offset)
    except OverflowError as exc:
        raise ValueError("section plane offset exceeds the resolvable range") from exc


def _integrate(ids, bary, points, anchor, normal, stress_at):
    # Work in each tetrahedron's own frame for area. Taking differences of
    # independently interpolated world positions can erase small cut slivers.
    # Near a corner its barycentric weight can round to one, but the
    # other three weights still resolve the sliver. Center on that corner.
    nearby = points[np.arange(len(points)), bary.sum(axis=1).argmax(axis=1)]
    local = points - nearby[:, None]
    ab = np.einsum("ti,tij->tj", bary[:, 1] - bary[:, 0], local)
    ac = np.einsum("ti,tij->tj", bary[:, 2] - bary[:, 0], local)
    area = .5 * np.abs(np.cross(ab, ac) @ normal)
    if not np.all(np.isfinite(area) & (area > 0.)):
        raise ValueError("tetrahedral section area is outside the resolvable range")
    samples = _TRI_POINTS @ bary
    parents = np.repeat(ids, len(_TRI_POINTS))
    stress = np.asarray(stress_at(parents, samples.reshape(-1, 4)))
    if (stress.shape != (len(parents), 3, 3) or stress.dtype.kind not in "iuf"
            or not np.all(np.isfinite(stress))):
        raise ValueError("section stress must be a finite Cartesian tensor at each quadrature point")
    weight = area[:, None] * _TRI_WEIGHTS
    forces = (stress @ normal).reshape(len(ids), -1, 3) * weight[:, :, None]
    offset = nearby - anchor
    arms = np.einsum("tqi,tij->tqj", samples, local) + offset[:, None]
    centroid = np.einsum("ti,tij->tj", bary.mean(axis=1), local) + offset
    return _finite_sum(area), _sums(area[:, None] * centroid), _sums(forces), _sums(np.cross(arms, forces))


def measure_section(mesh, stress_at, *, position, outward_normal, moment_origin=None, regions=None):
    """Integrate the stress traction on the boundary of the selected negative half-space."""
    point = _vector(position, "position")
    normal = _vector(outward_normal, "outward_normal")
    origin = point if moment_origin is None else _vector(moment_origin, "moment_origin")
    size = np.max(np.abs(normal))
    if size == 0.:
        raise ValueError("outward_normal must be nonzero")
    # A power-of-two scale preserves the input plane direction even for
    # cancellation between large products in the normal-plane equation.
    axes = np.ldexp(normal, -int(np.frexp(size)[1]))
    normal = axes / np.linalg.norm(axes)
    abs_axes = np.abs(axes)
    mesh = getattr(mesh, "linear_mesh", mesh)
    materials = _region_ids(mesh, regions)
    eps = np.finfo(float).eps
    anchor = None
    parts = []
    for start in range(0, len(mesh.tets), 1024):
        ids = np.arange(start, min(start + 1024, len(mesh.tets)))
        if materials is not None:
            ids = ids[np.isin(mesh.regions[ids], materials)]
        if not len(ids):
            continue
        points = mesh.nodes[mesh.tets[ids, :4]]
        # Bound projection roundoff at each vertex consistently on both sides
        # of a shared facet. Tilted, translated geometry can also carry error
        # from rounding its world-space coordinates. An axis-aligned plane
        # is a single direct coordinate difference and needs no such padding.
        if np.count_nonzero(axes) == 1:
            axis = int(np.argmax(abs_axes))
            distance = (points[:, :, axis] - point[axis]) * axes[axis]
            tolerance = 8 * eps * np.abs(distance)
        else:
            reference = points[0, 0]
            offset = _plane_offset(reference, point, axes)
            rel = points - reference
            distance = rel @ axes + offset
            tolerance = 8 * eps * (np.abs(rel) @ abs_axes + abs(offset)) + 4 * eps * (np.abs(points) @ abs_axes)
        if not np.all(np.isfinite(distance)) or not np.all(np.isfinite(tolerance)):
            raise ValueError("section plane distances exceed the resolvable coordinate range")
        on = np.abs(distance) <= tolerance
        near = on & (distance != 0.)
        span = np.ptp(distance, axis=1)
        if np.any(on.all(axis=1)) or np.any(near & (tolerance > 1e-6 * span[:, None])):
            raise ValueError("section location cannot be resolved at this coordinate scale")
        distance[on] = 0.
        # The negative-side owner contributes a coincident triangular face.
        # An isolated vertex or edge provides no section area.
        cut = (distance.min(axis=1) < 0.) & ((distance.max(axis=1) > 0.) | (on.sum(axis=1) == 3))
        triangles, parents = [], []
        for local in np.flatnonzero(cut):
            found = _cut_triangles(distance[local])
            triangles.extend(found)
            parents.extend([local] * len(found))
        if triangles:
            if anchor is None:
                anchor = points[parents[0], 0].copy()
            parts.append(_integrate(ids[parents], np.asarray(triangles), points[parents], anchor, normal, stress_at))
    if not parts:
        raise ValueError("section has no positive area on the selected negative side of the plane")
    areas, first, forces, moments = zip(*parts)
    area = _finite_sum(areas)
    centroid = anchor + _sums(np.asarray(first)) / area
    force = _sums(np.asarray(forces))
    moment = _sums(np.asarray(moments)) + np.cross(anchor - origin, force)
    normal_force, torsional_moment = float(normal @ force), float(normal @ moment)
    tangent = force - normal_force * normal
    bending = moment - torsional_moment * normal
    if not np.isfinite(area) or not np.all(np.isfinite([centroid, force, moment, tangent, bending])):
        raise ValueError("section force, moment or geometry exceeds floating-point range")
    for vector in (centroid, normal, force, tangent, moment, bending):
        vector.flags.writeable = False
    return {"area": area, "centroid": centroid, "outward_normal": normal, "force": force, "normal_force": normal_force,
                "tangential_force": tangent, "moment": moment, "bending_moment": bending, "torsional_moment": torsional_moment}
