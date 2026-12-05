# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Geometry and tributary weights of the original sides of mechanical bonds."""
from dataclasses import dataclass
from math import fsum

import numpy as np

from .core.checks import refuse_live


def _planar_normal(points, vertices, area_vectors, twice_areas):
    """A planar tag must lie on one plane, with all triangles facing the same way."""
    if not np.all(np.isfinite(twice_areas) & (twice_areas > 0)):
        return None
    largest = np.argmax(twice_areas)
    unit = area_vectors / twice_areas[:, None]
    normal = np.mean(area_vectors / twice_areas[largest], axis=0)
    magnitude = np.linalg.norm(normal)
    if not np.isfinite(magnitude) or magnitude == 0:
        return None
    normal /= magnitude
    span = np.max(np.ptp(points, axis=0))
    offset = (points - vertices[largest, 0]) @ normal
    # The error in the normal displacement of a world-space vertex can grow
    # with the coordinate origin. On a triangle it perturbs the normal angle
    # inversely with the shortest altitude. Cap both allowances at one part
    # per million so a poorly resolved or folded facet cannot pass as planar.
    rounding = (8 * np.finfo(float).eps * np.max(np.abs(points), axis=0)) @ np.abs(normal)
    longest = np.max(np.hypot.reduce(vertices - np.roll(vertices, 1, axis=1), axis=2), axis=1)
    altitude = twice_areas / longest
    plane_tolerance = 1e-10 * span + min(rounding, 1e-6 * span)
    angle_tolerance = 1e-10 + np.minimum(rounding / altitude, 1e-6)
    if (not np.isfinite(span) or not np.all(np.isfinite(offset)) or np.max(np.abs(offset)) > plane_tolerance
            or np.any(np.hypot.reduce(unit - normal, axis=1) > angle_tolerance)):
        return None
    normal.flags.writeable = False
    return normal


def selected_rows(value, count):
    refuse_live(value, "face_indices")
    if isinstance(value, (tuple, list)) and any(isinstance(i, (bool, np.bool_))
                                                 or not isinstance(i, (int, np.integer)) for i in value):
        raise ValueError("face_indices must contain integer triangle indices")
    indices = np.asarray(value)
    if indices.ndim != 1 or not indices.size or indices.dtype.kind not in "iu":
        raise ValueError("face_indices must be a nonempty one-dimensional sequence of integers")
    if np.any(indices < 0) or np.any(indices >= count):
        raise ValueError("face_indices are outside the tagged triangle array")
    rows = np.unique(indices)
    if rows.size != indices.size:
        raise ValueError("face_indices contains duplicate triangles")
    return rows


def _area_at_nodes(triangles, areas, count):
    # Linear hat functions use A/3. On a six-node triangle, subdividing at
    # the midpoints gives positive A/12 and A/4 shares to corners and edges.
    # A given mesh node has one type throughout its trace, so its constant
    # factor cancels in the selected-to-total tributary ratio.
    return np.bincount(triangles.ravel(), weights=np.repeat(areas, triangles.shape[1]), minlength=count)


def force_moment(points, forces, areas, normal, position):
    # Accumulate the couple locally before shifting it to the requested
    # point, preserving a pure couple at a distant moment reference.
    try:
        force = np.array([fsum(component) for component in forces.T])
        arms = points - points[0]
        local_moments = np.cross(arms, forces)
        moment = np.array([fsum(component) for component in local_moments.T])
        moment += np.cross(points[0] - position, force)
        area = fsum(areas)
    except (ValueError, OverflowError) as exc:
        raise ValueError("bond resultant exceeds floating-point range") from exc
    normal_force = float(force @ normal)
    tangential_force = force - normal_force * normal
    if not np.all(np.isfinite([force, tangential_force, moment])) or not np.isfinite(area):
        raise ValueError("bond resultant exceeds floating-point range")
    outward_normal = normal.copy()
    for array in (outward_normal, force, tangential_force, moment):
        array.flags.writeable = False
    return {"area": area, "outward_normal": outward_normal, "force": force,
                "normal_force": normal_force, "tangential_force": tangential_force, "moment": moment}


@dataclass(frozen=True, eq=False)
class BondSide:
    nodes: np.ndarray
    points: np.ndarray
    triangles: np.ndarray
    areas: np.ndarray
    nodal_areas: np.ndarray
    normal: np.ndarray | None
    junction: np.ndarray

    def measure(self, nodal_force, position, face_indices):
        if self.normal is None:
            raise ValueError("bond_resultant requires a planar bond tag with a consistent outward normal")
        if face_indices is None:
            active = np.ones(len(self.nodes), dtype=bool)
            areas = self.areas
            forces = nodal_force[self.nodes]
        else:
            rows = selected_rows(face_indices, len(self.triangles))
            areas = self.areas[rows]
            selected = _area_at_nodes(self.triangles[rows], areas, len(self.nodes))
            active = selected > 0
            fraction = selected[active] / self.nodal_areas[active]
            forces = nodal_force[self.nodes[active]] * fraction[:, None]
        if np.any(self.junction[active]):
            raise ValueError("selected triangles touch a bond junction with ambiguous interface forces")
        return force_moment(self.points[active], forces, areas, self.normal, position)


def bond_sides(mesh, interfaces, groups):
    """Snapshot only the bond surfaces, shared by every result from one solve."""
    tags = [tag for pair in interfaces for tag in pair]
    tags_per_node = np.zeros(mesh.num_nodes, dtype=int)
    for tag in tags:
        tags_per_node[np.unique(mesh.tagged_faces[tag])] += 1
    junction = (np.bincount(groups)[groups] > 2) | (tags_per_node > 1)
    sides = {}
    for tag in tags:
        faces = mesh.tagged_faces[tag]
        nodes, inverse = np.unique(faces, return_inverse=True)
        points = mesh.nodes[nodes]
        triangles = inverse.reshape(faces.shape)
        vertices = points[triangles[:, :3]]
        vectors = np.cross(vertices[:, 1] - vertices[:, 0], vertices[:, 2] - vertices[:, 0])
        twice_areas = np.hypot.reduce(vectors, axis=1)
        normal = _planar_normal(points, vertices, vectors, twice_areas)
        areas = twice_areas / 2
        sides[tag] = BondSide(nodes, points, triangles, areas, _area_at_nodes(triangles, areas, len(nodes)),
                               normal, junction[nodes])
    return sides
