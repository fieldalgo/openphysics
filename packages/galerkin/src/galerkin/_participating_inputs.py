# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Directions and input checks of radiation in participating media, planar 2D (package-private).

The medium does not vary along z, but its directions are three-dimensional, so a direction
(sx, sy, sz) and its mirror image (sx, sy, -sz) carry the same intensity: ``AngularQuadrature``
keeps sz > 0 and doubles the weight. No equation is solved here.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from functools import cached_property

import numpy as np

from ._public import refuse_text
from .core.checks import finite_scalar, refuse_live
from .core.triangles import edge_table
from .materials import is_per_region, region_property

__all__ = ["METHODS", "AngularQuadrature", "MediumBoundary", "check_method", "medium_boundary",
           "medium_coefficients", "refuse_on_symmetry"]

METHODS = ("p1", "discrete-ordinates")
#: an edge this straight, relative to its length, lies along a coordinate axis
ALIGNED = 1e-9


def _count(value, name, minimum, multiple=1):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)):
        raise ValueError(f"{name} must be an integer")
    if value < minimum or value % multiple:
        rule = f"a multiple of {multiple}" if multiple > 1 else f">= {minimum}"
        raise ValueError(f"{name} must be {rule}, got {int(value)}")
    return int(value)


@dataclass(frozen=True, kw_only=True)
class AngularQuadrature:
    """Product directions: a Gauss-Legendre rule in sz times ``azimuthal`` equal angles.

    The rule has 2 ``polar`` points over sz in (-1, 1), folded onto sz > 0.

    The angles start half a step from the x axis and ``azimuthal`` is a multiple of 4, so no
    direction lies along a horizontal or vertical edge and the set is its own mirror image in both
    axes. The weights sum to 4 pi and their second moment is (4 pi/3) times the identity.
    """

    polar: int
    azimuthal: int

    def __post_init__(self):
        object.__setattr__(self, "polar", _count(self.polar, "polar", 1))
        object.__setattr__(self, "azimuthal", _count(self.azimuthal, "azimuthal", 4, 4))

    @cached_property
    def _nodes(self):
        z, wz = np.polynomial.legendre.leggauss(2*self.polar)
        z, wz = z[self.polar:], wz[self.polar:]
        quarter = self.azimuthal//4
        angle = (np.arange(quarter)+0.5)*(2*np.pi/self.azimuthal)
        c, s = np.cos(angle), np.sin(angle)
        # the other quadrants are signed copies: the mirror symmetry is exact, not to rounding
        x = np.concatenate([c, -c[::-1], -c, c[::-1]])
        y = np.concatenate([s, s[::-1], -s, -s[::-1]])
        radius = np.sqrt((1-z)*(1+z))
        directions = np.column_stack([np.outer(radius, x).ravel(), np.outer(radius, y).ravel(),
                                      np.repeat(z, self.azimuthal)])
        weights = np.repeat(2*wz*(2*np.pi/self.azimuthal), self.azimuthal)
        for array in (directions, weights):
            array.setflags(write=False)
        return directions, weights

    @property
    def directions(self):
        """(D, 3) unit vectors with sz > 0, D = polar*azimuthal; azimuth varies fastest."""
        return self._nodes[0]

    @property
    def weights(self):
        """(D,) solid angles in sr of each direction and its image in the plane."""
        return self._nodes[1]

    def mirrored(self, axis):
        """(D,) index of each direction's image with the sign of component ``axis`` (0 or 1) reversed."""
        if axis not in (0, 1):
            raise ValueError("axis must be 0 or 1")
        n = self.azimuthal
        j = np.arange(n)
        image = (n//2-1-j) % n if axis == 0 else n-1-j
        return (np.arange(self.polar)[:, None]*n+image).ravel()

    def half_range(self, normals):
        """(E,) sum of w s.n over s.n > 0 for (E, 2) unit normals: pi in the limit of many directions."""
        cosine = np.asarray(normals, dtype=float)@self.directions[:, :2].T
        return np.maximum(cosine, 0.0)@self.weights


def check_method(method, quadrature):
    """The method's name and its quadrature (None for "p1"); the choice has no default."""
    if not isinstance(method, str) or method not in METHODS:
        raise ValueError(f"method must be one of {', '.join(map(repr, METHODS))}, got {method!r}")
    if method == "p1":
        if quadrature is not None:
            raise ValueError("quadrature is for method='discrete-ordinates' only")
        return method, None
    if not isinstance(quadrature, AngularQuadrature):
        raise ValueError("method='discrete-ordinates' needs quadrature=AngularQuadrature(polar=, azimuthal=)")
    return method, quadrature


def medium_coefficients(mesh, absorption, scattering, method):
    """(absorption, scattering) in 1/m per triangle, each (M,) floats >= 0, from scalars or region tables."""
    values = []
    for name, value in (("absorption_coefficient", absorption), ("scattering_coefficient",
                                                                        0.0 if scattering is None else scattering)):
        refuse_text(name, value)
        for item in value.values() if isinstance(value, Mapping) else (value,):
            refuse_live(item, name)
        if is_per_region(value):
            out = np.array(region_property(mesh, value, name, positive=False), dtype=float)
        else:
            out = np.full(len(mesh.triangles), finite_scalar(value, name))
        if np.any(out < 0):
            raise ValueError(f"{name} must be >= 0")
        values.append(out)
    if method == "p1" and np.any(values[0]+values[1] == 0):
        raise ValueError("method='p1' needs absorption_coefficient + scattering_coefficient > 0 everywhere: "
                         "its diffusion coefficient is 1/(3 (absorption + scattering)); use "
                         "method='discrete-ordinates' for a transparent region")
    return tuple(values)


@dataclass(frozen=True)
class MediumBoundary:
    """The exterior edges of the medium, walls first then symmetry lines.

    ``edges`` (E, 2) nodes, ``triangle`` (E,) owner, ``normal`` (E, 2) unit vectors out of the medium,
    ``length`` (E,) m, ``tag`` (E,) index into ``tags``; the first ``walls`` rows are walls with
    ``emissivity`` (walls,) and ``temperature`` (walls,) K, None when the solve owns it.
    ``mirror_axis`` holds, for the symmetry rows, the reversed component (0 or 1).
    """

    tags: tuple
    edges: np.ndarray
    triangle: np.ndarray
    normal: np.ndarray
    length: np.ndarray
    tag: np.ndarray
    walls: int
    emissivity: np.ndarray
    temperature: np.ndarray | None
    mirror_axis: np.ndarray


def _wall(tag, condition, with_temperature):
    if with_temperature:
        if not isinstance(condition, (tuple, list)) or len(condition) != 2:
            raise ValueError(f"wall_radiation[{tag!r}] must be a pair (emissivity, temperature)")
        emissivity, temperature = condition
        temperature = finite_scalar(temperature, f"wall_radiation[{tag!r}] temperature")
        if temperature <= 0:
            raise ValueError(f"wall_radiation[{tag!r}] temperature must be an absolute temperature > 0 K")
    else:
        emissivity, temperature = condition, None
    emissivity = finite_scalar(emissivity, f"wall_radiation[{tag!r}] emissivity")
    if not 0 <= emissivity <= 1:
        raise ValueError(f"wall_radiation[{tag!r}] emissivity must lie in [0, 1]")
    return emissivity, temperature


def medium_boundary(mesh, p, t, walls, symmetry, *, with_temperature, directions=True):
    """The checked ``MediumBoundary``: every exterior edge is in exactly one wall or symmetry tag.

    With ``directions``, which a symmetry line maps to each other, the lines must be horizontal or vertical.
    """
    if not isinstance(walls, Mapping):
        raise ValueError("wall_radiation must map boundary edge tags to conditions")
    refuse_text("wall_radiation", walls)
    if isinstance(symmetry, str) or not isinstance(symmetry, (tuple, list)):
        raise ValueError("symmetry must be a tuple or list of boundary edge tags")
    conditions = [_wall(tag, condition, with_temperature) for tag, condition in walls.items()]
    table, counts, slots = edge_table(np.asarray(t), len(p))
    first = slots[np.concatenate(([0], np.cumsum(counts)[:-1]))]
    exterior = {(int(a), int(b)): int(slot)//3
                for (a, b), count, slot in zip(table, counts, first) if count == 1}
    tags = (*walls, *symmetry)
    seen, edges, owner, tag_index = {}, [], [], []
    for index, tag in enumerate(tags):
        if tag not in mesh.boundary_edges:
            raise ValueError(f"unknown boundary edge tag {tag!r}")
        pairs = np.asarray(mesh.boundary_edges[tag])
        if pairs.ndim != 2 or pairs.shape[1] != 2 or not len(pairs) or pairs.dtype.kind not in "iu":
            raise ValueError(f"boundary_edges[{tag!r}] must be nonempty integer (E, 2)")
        for a, b in pairs:
            key = (min(int(a), int(b)), max(int(a), int(b)))
            if key not in exterior:
                raise ValueError(f"edge {list(key)} of tag {tag!r} is not an exterior edge of the medium")
            if key in seen:
                raise ValueError(f"edge {list(key)} is in both tag {seen[key]!r} and tag {tag!r}")
            seen[key] = tag
            edges.append(key)
            owner.append(exterior[key])
            tag_index.append(index)
    missing = [key for key in exterior if key not in seen]
    if missing:
        lost = set(missing)
        holders = [tag for tag, pairs in mesh.boundary_edges.items() if tag not in tags and any(
            (min(int(a), int(b)), max(int(a), int(b))) in lost for a, b in np.asarray(pairs).reshape(-1, 2))]
        named = f"; they carry the tags {', '.join(map(repr, holders))}" if holders else ""
        raise ValueError(f"every exterior edge must be in wall_radiation or symmetry; {len(missing)} are in neither, "
                         f"the first is {list(missing[0])}{named}")
    edges, owner, tag_index = (np.array(v, dtype=int) for v in (edges, owner, tag_index))
    tangent = p[edges[:, 1]]-p[edges[:, 0]]
    length = np.hypot(tangent[:, 0], tangent[:, 1])
    normal = np.column_stack([tangent[:, 1], -tangent[:, 0]])/length[:, None]
    inward = np.einsum("ed,ed->e", normal, p[np.asarray(t)[owner]].mean(axis=1)-p[edges[:, 0]]) > 0
    normal[inward] *= -1
    is_wall = tag_index < len(walls)
    count = int(np.count_nonzero(is_wall))
    lines = tangent[count:]
    across = np.argmin(abs(lines), axis=1) if len(lines) else np.zeros(0, dtype=int)
    aligned = np.min(abs(lines), axis=1, initial=np.inf) <= ALIGNED*length[count:]
    if directions and not np.all(aligned):
        bad = tags[tag_index[count+int(np.flatnonzero(~aligned)[0])]]
        raise ValueError(f"symmetry tag {bad!r} has an edge that is neither horizontal nor vertical; the "
                         "directions are mirror images of each other in the coordinate axes only")
    emissivity = np.array([conditions[i][0] for i in tag_index[:count]], dtype=float)
    temperature = np.array([conditions[i][1] for i in tag_index[:count]], dtype=float) if with_temperature else None
    return MediumBoundary(tags, edges, owner, normal, length, tag_index, count, emissivity, temperature,
                          across)


def refuse_on_symmetry(mesh, symmetry, **conditions):
    """Refuse a thermal condition whose edge tag shares an edge with a symmetry line: no heat crosses the line.

    ``conditions`` are argument name=mapping of edge tags; other keys (nodes) and other values are left to the solver.
    """
    def edges(tag):
        pairs = np.sort(np.asarray(mesh.boundary_edges[tag]).reshape(-1, 2), axis=1)
        return set(map(tuple, pairs.tolist()))

    lines = [(tag, edges(tag)) for tag in symmetry]
    for name, condition in conditions.items():
        for tag in condition if isinstance(condition, Mapping) else ():
            if not isinstance(tag, str) or tag not in mesh.boundary_edges:
                continue
            held = edges(tag)
            for line, own in lines:
                if held & own:
                    where = "is a symmetry line" if tag == line else f"shares an edge with the symmetry line {line!r}"
                    raise ValueError(f"{name}: {tag!r} {where}, which no heat crosses")
