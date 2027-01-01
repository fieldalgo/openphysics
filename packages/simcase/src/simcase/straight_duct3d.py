# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""One straight round or rectangular duct in a 3D fluid mesh, and the Reynolds number of the flow in it.

The laminar 3D kinds (``flow.stokes3d``, ``flow.navier_stokes3d``, ``flow.transient_navier_stokes3d``,
``thermal.conjugate3d``) have no turbulence model, as the 2D ones. ``find`` reads the duct from the mesh and the prescribed
velocities, so every drawing of the same duct is found, and ``flow2d.flag_laminar_limit`` says ``W-LAMINAR-LIMIT`` above
``flow2d.LAMINAR_LIMIT``. Any other shape gives None: no Reynolds number is made up for it.

``find`` returns a duct only when all of this holds:

- the outer faces that are no walls at rest lie in exactly two parallel planes, the ends; nothing holds a velocity on a
  face inside the fluid, and no part of an end is held at zero normal velocity;
- every other outer face is a wall at rest, none of them in the plane of an end, and the walls are either *rectangular*
  (each face perpendicular to one of two perpendicular directions across the axis, and on the outermost plane there) or
  *round* (all wall points at one distance from one axis, at ``POSITIONS`` or more positions around it, no two neighbours
  more than ``LARGEST_GAP`` apart).

The boundary of the fluid then is that of the whole prism or cylinder: nothing is left out of it or put into it.
"""

from __future__ import annotations

from dataclasses import dataclass
from types import SimpleNamespace

import numpy as np

#: a length counts as equal within this share of the width of the duct (a mesh file may hold 5 or 6 digits)
TOLERANCE = 1e-4
#: two directions count as parallel when 1 - |cos| is below this
PARALLEL = 1e-6
#: a round wall has points at so many positions around its axis, and no larger gap (radians) between two of them: a
#: hexagon, or a half round whose flat side has no point of its own, is not round
POSITIONS, LARGEST_GAP = 12, np.pi / 4


@dataclass(frozen=True)
class Duct:
    shape: str
    #: m: the diameter of the circle through the wall points, or 2 a b / (a + b)
    hydraulic_diameter: float
    #: unit vector along the duct
    direction: np.ndarray
    #: the faces of the two ends (F, 3), wound outward, and their area vectors (F, 3) in m^2
    ends: tuple
    areas: tuple

    def mean_speed(self, count, edges, velocity):
        """The mean speed through an end, the smaller of the two, in m/s: the flow rate over the area of the end in the mesh. The
        two differ only by what leaks through the flat faces of a round wall beside an inlet written before it.
        ``velocity`` is ``(..., N + E, 3)`` at the N = ``count`` vertices and the midpoints of ``edges`` (E, 2); exact for P2."""
        edges = np.sort(np.asarray(edges, dtype=np.int64), axis=1)
        keys = edges[:, 0] * count + edges[:, 1]
        order = np.argsort(keys)
        speeds = []
        for faces, area in zip(self.ends, self.areas):
            pairs = np.sort(faces[:, [[0, 1], [1, 2], [2, 0]]], axis=2)
            middle = count + order[np.searchsorted(keys[order], pairs[:, :, 0] * count + pairs[:, :, 1])]
            at = np.take(velocity, middle, axis=-2).mean(axis=-2)
            speeds.append(np.abs(np.einsum("fc,...fc->...", area, at)) / np.linalg.norm(area.sum(axis=0)))
        return np.minimum(*speeds)


def _rows(faces, count):
    f = np.sort(np.asarray(faces, dtype=np.int64).reshape(-1, 3), axis=1)
    return (f[:, 0] * count + f[:, 1]) * count + f[:, 2]


def _round(points, across):
    """The diameter of the circle on which all ``points`` lie, seen along the axis, or None."""
    p = points @ across.T
    low, high = p.min(axis=0), p.max(axis=0)
    middle, size = (low + high) / 2, float(np.max(high - low))
    q = (p - middle) / size
    solved, *_ = np.linalg.lstsq(np.column_stack([q, np.ones(len(q))]), (q ** 2).sum(axis=1), rcond=None)
    centre = solved[:2] / 2
    radius = np.hypot(*(q - centre).T)
    if np.ptp(radius) > TOLERANCE * radius.mean():
        return None
    angle = np.sort(np.arctan2(*(q - centre).T[::-1]))
    gaps = np.diff(np.append(angle, angle[0] + 2 * np.pi))
    if int((gaps > TOLERANCE).sum()) < POSITIONS or gaps.max() > LARGEST_GAP * (1 + TOLERANCE):
        return None
    return 2.0 * float(radius.mean()) * size


def _rectangular(nodes, walls, unit, along):
    """``(a, b)``, the sides of the rectangle whose four sides the wall faces are, or None."""
    first = unit[0] - (unit[0] @ along) * along
    if np.linalg.norm(first) < 0.5:
        return None
    first /= np.linalg.norm(first)
    sides, covered = [], np.zeros(len(walls), dtype=bool)
    for direction in (first, np.cross(along, first)):
        at = nodes[walls] @ direction
        low, high = float(at.min()), float(at.max())
        facing = np.abs(unit @ direction) > 1 - PARALLEL
        lies = [facing & np.all(np.abs(at - end) <= TOLERANCE * (high - low), axis=1) for end in (low, high)]
        if not lies[0].any() or not lies[1].any():
            return None
        covered |= lies[0] | lies[1]
        sides.append(high - low)
    return tuple(sides) if covered.all() else None


def find(mesh, velocities):
    """The ``Duct`` of a fluid mesh (``nodes``, ``tagged_faces``, ``outward_boundary_faces()``), or None.

    ``velocities`` is ``{tag: (3,) or (K, 3) m/s}``, each prescribed velocity at one or more times; a wall at rest is zero at
    all of them. An outer face under no tag there is open."""
    nodes = np.asarray(mesh.nodes, dtype=float)
    faces = np.asarray(mesh.outward_boundary_faces(), dtype=np.int64)
    count = len(nodes)
    keys = _rows(faces, count)
    order = np.argsort(keys)
    rest, given = np.zeros(len(faces), dtype=bool), {}
    for tag, value in velocities.items():
        rows = _rows(mesh.tagged_faces[tag], count)
        place = order[np.minimum(np.searchsorted(keys[order], rows), len(keys) - 1)]
        if np.any(keys[place] != rows):
            return None                                                      # a velocity held inside the fluid
        given[tag] = place
        rest[place] = not np.any(np.asarray(value, dtype=float))
    corners = nodes[faces]
    area = 0.5 * np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
    unit = area / np.linalg.norm(area, axis=1)[:, None]
    ends, walls = np.flatnonzero(~rest), np.flatnonzero(rest)
    if not len(ends) or not len(walls):
        return None
    along = unit[ends[0]]
    facing = unit[ends] @ along
    if np.any(np.abs(facing) < 1 - PARALLEL) or np.all(facing > 0):
        return None
    for tag, place in given.items():
        value = np.asarray(velocities[tag], dtype=float)
        if not rest[place].all() and not np.any(np.abs(value @ along) > 1e-9 * np.abs(value).max()):
            return None                                                      # a lid, or a closed part of an end
    across = np.linalg.svd(along[None])[2][1:]
    width = float(np.max(np.ptp(nodes[np.unique(faces[walls])] @ across.T, axis=0)))
    height = corners @ along
    planes = []
    for side in (facing > 0, facing < 0):
        at = height[ends[side]]
        if np.ptp(at) > TOLERANCE * width:
            return None
        planes.append(float(at.mean()))
    if any(np.any(np.all(np.abs(height[walls] - at) <= TOLERANCE * width, axis=1)) for at in planes):
        return None                                                          # a wall in the plane of an end
    sides = _rectangular(nodes, faces[walls], unit[walls], along)
    if sides is not None:
        shape, diameter = "rectangular duct", 2.0 * sides[0] * sides[1] / (sides[0] + sides[1])
    else:
        shape, diameter = "pipe", _round(nodes[np.unique(faces[walls])], across)
    if diameter is None:
        return None
    parts = [ends[facing > 0], ends[facing < 0]]
    return Duct(shape, float(diameter), along, tuple(faces[k] for k in parts), tuple(area[k] for k in parts))


def prescribed_speed(mesh, duct, velocities):
    """The mean speed (m/s) through an end all of whose faces hold a prescribed velocity, the larger of the two, at each of the
    times of ``velocities`` (``find``); None where no end does (a stress drives the flow)."""
    count = len(mesh.nodes)
    found = []
    for faces, area in zip(duct.ends, duct.areas):
        keys, flow, held = _rows(faces, count), 0.0, np.zeros(len(faces), dtype=bool)
        for tag, value in velocities.items():
            mine = np.isin(keys, _rows(mesh.tagged_faces[tag], count))
            held |= mine
            flow = flow + np.asarray(value, dtype=float) @ area[mine].sum(axis=0)
        if held.all():
            found.append(np.abs(flow) / np.linalg.norm(area.sum(axis=0)))
    return np.maximum(found[0], found[-1]) if found else None


def flow_values(duct, speed, density, viscosity) -> dict:
    """The ``duct_flow`` of ``flow2d``: shape, hydraulic diameter, mean speed and Reynolds number in SI."""
    return {"shape": duct.shape, "hydraulic_diameter": duct.hydraulic_diameter, "mean_speed": float(speed),
            "reynolds_number": float(density) * float(speed) * duct.hydraulic_diameter / float(viscosity)}


def one_fluid(names, density, viscosity):
    """``(density, viscosity)`` in SI of the regions ``names``, or None when they differ or a density is not given."""
    values = {(density.get(r), viscosity[r]) for r in names}
    return next(iter(values)) if len(values) == 1 and None not in next(iter(values)) else None


def slab(doc):
    """``find``'s view of the body of a document whose component is a lone ``layers`` feature, before any mesh: a box with the
    six sides of the extrude route; None for another geometry."""
    from .geometry_document import clipped_layers
    from .thermal3d import is_extrude_route
    comp = doc.component
    if not is_extrude_route(comp) or any("domain" in lay or "footprint" in lay for lay in comp.features[0].data["layers"]):
        return None
    kept, below, above = clipped_layers(comp)
    bottom = below[0] if below else kept[0][0]
    top = above[1] if above else kept[-1][1]
    x0, x1, y0, y1 = (comp.domain[k] for k in ("xmin", "xmax", "ymin", "ymax"))
    nodes = 1e-12 * np.array([[x, y, z] for z in (bottom, top) for y in (y0, y1) for x in (x0, x1)], dtype=float)
    sides = {"left": (0, 4, 6, 2), "right": (1, 3, 7, 5), "bottom": (0, 1, 5, 4), "top": (2, 6, 7, 3), "z0": (0, 2, 3, 1), "z1": (4, 5, 7, 6)}
    tagged = {name: np.array([[a, b, c], [a, c, d]]) for name, (a, b, c, d) in sides.items()}
    return SimpleNamespace(nodes=nodes, tagged_faces=tagged, outward_boundary_faces=lambda: np.concatenate(list(tagged.values())))


def expected(doc, velocities):
    """``flow_values`` of a document before its mesh, one per time of ``velocities`` (``{name: (K, 3)}``), or None: a lone slab of
    one fluid between whole sides, with a prescribed velocity over an end."""
    body = slab(doc)
    if body is None or not set(velocities) <= set(body.tagged_faces):
        return None
    from .thermal3d import _plan
    materials = doc.si.get("materials") or {}
    used = set(_plan(doc, "a 3D flow").regions.values())
    if not used <= set(materials):
        return None
    fluid = one_fluid(used, {m: materials[m].get("mass_density") for m in used}, {m: materials[m].get("dynamic_viscosity") for m in used})
    duct = None if fluid is None else find(body, velocities)
    speed = None if duct is None else prescribed_speed(body, duct, velocities)
    return None if speed is None else [flow_values(duct, v, *fluid) for v in np.atleast_1d(speed)]
