# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Time-harmonic sound radiation and scattering in unbounded space from a closed surface mesh alone, SI units.

A positive ``outward_normal_velocity`` leaves the fluid, so a body that expands into the fluid has a negative one: the
sign of the registry and of galerkin.acoustics3d.

The scalar Helmholtz equation outside one or more closed bodies, with the radiation condition at infinity, for the
complex pressure amplitude p (Pa) of exp(-i omega t). Every triangle carries a normal velocity v_n (rigid: zero), with
dp/dn = i omega rho v_n, n the outward normal of the fluid, that is, into the body. An incident plane wave may be
added. The unknowns are the surface pressures at the mesh's nodes: P1 Galerkin boundary elements of the Burton-Miller
equation (galerkin._boundary_elements3d), which has one solution at every frequency, the interior resonances of the
body included. The matrix is dense, so memory grows with the square of the node count: ``memory_limit`` refuses a
problem before anything large is allocated.
"""
from collections.abc import Mapping
from dataclasses import dataclass, field
from types import MappingProxyType
import warnings

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from . import _boundary_elements3d as elements
from ._acoustics3d_common import complex_value as _complex_value
from ._public import ResultSurface, refuse_text
from .core.checks import positive_real, readonly_copy, refuse_live
from ._wording import told_apart

__all__ = ["ClosedSurface3D", "PlaneWave", "AcousticExterior3DResult", "solve_acoustic_exterior_3d"]

#: a triangle whose doubled area is below this fraction of its longest edge squared is degenerate
_DEGENERATE = 1e-10
#: fewest longest edges per wavelength before the solver warns
ELEMENTS_PER_WAVELENGTH = 6.0
#: facing surfaces of one body closer than this fraction of the longest edge there make the solver warn
THIN_RATIO = 0.5
#: ... and closer than this one where they are 30 to 40 degrees from parallel, as the sides of a bar with five are: there
#: only the integration fails
THIN_ODD_RATIO = 0.2
#: sides with one element across, from sharp edge to sharp edge, that make more than this part of a body's surface make the
#: solver warn
ACROSS = 0.6
#: a body whose flat faces leave out, or add, more than this part of the volume of the round one they draw makes the solver warn: where
#: the body moves, which puts the radiated power off by about twice as much, and where it only scatters a wave
LACKING, LACKING_SCATTERING = 0.025, 0.035
#: two bodies closer than this fraction of the longest edge there touch
_TOUCHING = 1e-12


class ClosedSurface3D:
    """The closed surface of one or more separate bodies: nodes (N, 3) m, triangles (T, 3) node ids, wound so that
    their normals point out of the bodies, into the fluid.

    ``face_tags`` maps names to triangle ids. The constructor refuses an open surface, an edge shared by more than two
    triangles, a vertex where two sheets touch, mixed or inward winding, a degenerate triangle, an unused node, a
    body inside another and two bodies that touch. It does not detect bodies or faces that cut through each other. ``triangle_body`` (T,) numbers
    each triangle's body and ``body_volume`` holds the volumes, m^3; ``geometry`` and ``near_triangles`` are the solver's
    own precomputed records.
    """

    def __init__(self, nodes, triangles, *, face_tags=None):
        refuse_text("nodes", nodes)
        refuse_live(nodes, "nodes")
        nodes = np.array(nodes, dtype=float)
        triangles = np.array(triangles)
        if nodes.ndim != 2 or nodes.shape[1] != 3 or not np.all(np.isfinite(nodes)):
            raise ValueError("nodes must be a finite (N, 3) array")
        if triangles.ndim != 2 or triangles.shape[1] != 3 or len(triangles) == 0 or triangles.dtype.kind not in "iu":
            raise ValueError("triangles must be a nonempty (T, 3) integer array")
        triangles = triangles.astype(np.int64)
        if triangles.min() < 0 or triangles.max() >= len(nodes):
            raise ValueError("triangles must index the nodes")
        if len(np.unique(triangles)) != len(nodes):
            raise ValueError("every node must belong to a triangle; drop the unused nodes")
        self.nodes, self.triangles = readonly_copy(nodes), readonly_copy(triangles)
        self.face_tags = MappingProxyType(self._tags(face_tags))
        self._check()

    def _tags(self, face_tags):
        if face_tags is None:
            return {}
        if not isinstance(face_tags, Mapping):
            raise ValueError("face_tags must map names to triangle ids")
        out = {}
        for name, ids in face_tags.items():
            ids = np.asarray(ids)
            if ids.ndim != 1 or len(ids) == 0 or ids.dtype.kind not in "iu" or ids.min() < 0 \
                    or ids.max() >= len(self.triangles) or len(np.unique(ids)) != len(ids):
                raise ValueError(f"face_tags[{name!r}] must be distinct triangle ids")
            out[str(name)] = readonly_copy(ids.astype(np.int64))
        return out

    def _check(self):
        t, count = self.triangles, len(self.triangles)
        geometry = elements.SurfaceGeometry(self.nodes, t)
        if np.any(2.0 * geometry.area <= _DEGENERATE * geometry.longest ** 2):
            bad = int(np.argmin(geometry.area / np.maximum(geometry.longest, 1e-300) ** 2))
            raise ValueError(f"degenerate triangle {bad}: its corners lie on a line")
        start, end = t.ravel(), np.roll(t, -1, axis=1).ravel()
        low, high = np.minimum(start, end), np.maximum(start, end)
        order = np.lexsort((high, low))
        low, high = low[order], high[order]
        new = np.r_[True, (low[1:] != low[:-1]) | (high[1:] != high[:-1])]
        uses = np.diff(np.r_[np.flatnonzero(new), len(low)])
        if np.any(uses == 1):
            raise ValueError(f"the surface is open: {int(np.sum(uses == 1))} edges belong to one triangle only")
        if np.any(uses > 2):
            raise ValueError(f"non-manifold surface: {int(np.sum(uses > 2))} edges belong to more than two triangles")
        first, second = order[0::2], order[1::2]
        if np.any(start[first] == start[second]):
            raise ValueError("inconsistent winding: neighbouring triangles have opposite normals")
        # corners of one node must be linked through edges at that node, or two sheets touch in a point
        corner = np.arange(3 * count).reshape(count, 3)
        following = np.roll(corner, -1, axis=1).ravel()
        rows, cols = np.r_[first, following[first]], np.r_[following[second], second]
        links = coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(3 * count, 3 * count))
        if connected_components(links, directed=False)[0] != len(self.nodes):
            raise ValueError("non-manifold surface: two sheets touch in a single node")
        pairs = coo_matrix((np.ones(len(first)), (first // 3, second // 3)), shape=(count, count))
        bodies, body = connected_components(pairs, directed=False)
        corners = geometry.corners
        volume = np.einsum("ti,ti->t", corners[:, 0], np.cross(corners[:, 1], corners[:, 2])) / 6.0
        self.body_volume = readonly_copy(np.bincount(body, volume, minlength=bodies))
        if np.any(self.body_volume <= 0.0):
            raise ValueError("inward winding: the triangles' normals must point out of the body, into the fluid")
        near = elements.near_pairs(geometry, elements.DEFAULT.near, elements.touching_pairs(t, len(self.nodes)))
        self.near_triangles = tuple(readonly_copy(v) for v in near)
        i, j = (v[body[near[0]] != body[near[1]]] for v in near)
        if len(i):
            gap, edge = elements.pair_gaps(geometry, i, j)
            if np.any(gap <= _TOUCHING * edge):
                raise ValueError("two bodies touch; join them into one closed surface or leave a gap")
        for inner in range(bodies):
            point = geometry.nodes[t[np.argmax(body == inner), 0]]
            for outer in range(bodies):
                if outer != inner and elements.winding_number(point, corners[body == outer]) > 0.5:
                    raise ValueError("a body lies inside another; the fluid must be the unbounded outside")
        self.geometry, self.triangle_body = geometry, readonly_copy(body)

    @property
    def num_nodes(self):
        return len(self.nodes)

    @property
    def num_triangles(self):
        return len(self.triangles)

    @property
    def num_bodies(self):
        return len(self.body_volume)


@dataclass(frozen=True, kw_only=True)
class PlaneWave:
    """An incident plane wave p = acoustic_pressure exp(i k d . x), its phase zero at the coordinate origin.

    direction: (3,), the direction d of travel (normalized here); acoustic_pressure: complex amplitude, Pa.
    """
    direction: tuple
    acoustic_pressure: complex

    def __post_init__(self):
        refuse_text("direction", self.direction)
        d = np.asarray(self.direction, dtype=float)
        length = np.linalg.norm(d) if d.shape == (3,) else 0.0
        if d.shape != (3,) or not np.isfinite(length) or length == 0.0:
            raise ValueError("direction must be three finite numbers, not all zero")
        refuse_text("acoustic_pressure", self.acoustic_pressure)
        object.__setattr__(self, "direction", tuple(float(v) for v in d / length))
        object.__setattr__(self, "acoustic_pressure", _complex_value(self.acoustic_pressure, "acoustic_pressure"))


def _positions(value, name):
    refuse_text(name, value)
    refuse_live(value, name)
    array = np.asarray(value, dtype=float)
    if array.ndim != 2 or array.shape[1] != 3 or not np.all(np.isfinite(array)):
        raise ValueError(f"{name} must be a finite (N, 3) array")
    return array


@dataclass(frozen=True, eq=False)
class AcousticExterior3DResult(ResultSurface):
    """The pressure of an exterior problem.

    acoustic_pressure: (N,) complex total surface pressure at the nodes, Pa, the incident wave included;
    outward_normal_velocity: (T,) complex, m/s, as solved, positive out of the fluid; radiated_power: W, the mean
    power the moving surface gives to the fluid. The part of the surface's own sound is the integral of its far field,
    because at low frequency the resistive part of the surface pressure is far below the discretization error; the
    part of the incident wave, if any, is integrated on the surface.
    """
    surface: ClosedSurface3D
    frequency: float
    mass_density: float
    speed_of_sound: float
    incident: PlaneWave
    acoustic_pressure: np.ndarray
    outward_normal_velocity: np.ndarray
    radiated_power: float
    _derivative: np.ndarray = field(repr=False)

    BASIS = "3d"
    UNITS = MappingProxyType({"frequency": "Hz", "mass_density": "kg/m^3", "speed_of_sound": "m/s",
                              "acoustic_pressure": "Pa", "outward_normal_velocity": "m/s", "radiated_power": "W"})

    @property
    def _wavenumber(self):
        return 2.0 * np.pi * self.frequency / self.speed_of_sound

    def acoustic_pressure_at(self, points):
        """(P,) complex total pressure, Pa, at ``points`` (P, 3) m in the fluid.

        A point inside a body or on the surface is refused. A point closer to the surface than the longest edge of
        its nearest triangle is computed with a warning: its error is that of the surface pressure around it.
        """
        points = _positions(points, "points")
        geometry, k = self.surface.geometry, self._wavenumber
        out = np.empty(len(points), dtype=complex)
        close = 0
        for n, point in enumerate(points - geometry.origin):
            distance = elements.closest_distance(point, geometry.corners)
            nearest = int(np.argmin(distance))
            if distance[nearest] <= 1e-9 * geometry.longest[nearest]:
                raise ValueError(f"point {n} lies on the surface; read acoustic_pressure at the nodes there")
            if elements.winding_number(point, geometry.corners) > 0.5:
                raise ValueError(f"point {n} lies inside a body, where there is no fluid")
            close += distance[nearest] < geometry.longest[nearest]
            out[n] = elements.layer_potential(geometry, k, self.acoustic_pressure, self._derivative, point)
        if close:
            warnings.warn(f"{close} of {len(points)} points are closer to the surface than its local longest edge; "
                          "the error there is that of the surface pressure, which refining the surface reduces", stacklevel=2)
        if self.incident is not None:
            out += self.incident.acoustic_pressure * np.exp(1j * k * (points @ np.array(self.incident.direction)))
        return out

    def far_field_amplitude(self, directions):
        """(D,) complex F, Pa m, of the radiated or scattered wave in ``directions`` (D, 3), normalized here:
        p -> F exp(i k r)/r far away, r the distance from the coordinate origin. The incident wave is not in it."""
        directions = _positions(directions, "directions")
        length = np.sqrt(np.sum(directions ** 2, axis=1))
        if np.any(length == 0.0):
            raise ValueError("directions must not be zero")
        unit = directions / length[:, None]
        geometry, k = self.surface.geometry, self._wavenumber
        amplitude = elements.far_amplitude(geometry, k, self.acoustic_pressure, self._derivative, unit)
        return amplitude * np.exp(-1j * k * (unit @ geometry.origin))


def _velocity(surface, value):
    count = surface.num_triangles
    out = np.zeros(count, dtype=complex)
    if value is None:
        return out
    name = "outward_normal_velocity"
    refuse_text(name, value)
    refuse_live(value, name)
    if isinstance(value, Mapping):
        taken = np.zeros(count, dtype=bool)
        for tag, number in value.items():
            if tag not in surface.face_tags:
                raise ValueError(f"unknown face tag {tag!r} in {name}")
            ids = surface.face_tags[tag]
            if np.any(taken[ids]):
                raise ValueError(f"{name}: face tag {tag!r} shares triangles with another given tag")
            taken[ids] = True
            out[ids] = _complex_value(number, f"{name}[{tag!r}]")
        return out
    array = np.asarray(value)
    if array.shape != (count,) or array.dtype.kind not in "iufc" or not np.all(np.isfinite(array)):
        raise ValueError(f"{name} must map face tags to numbers or hold one finite number per triangle, ({count},)")
    return array.astype(complex)


def warn_resolution(surface, k, moving=True, stacklevel=3):
    geometry = surface.geometry
    longest = float(geometry.longest.max())
    if longest * ELEMENTS_PER_WAVELENGTH > 2.0 * np.pi / k:
        warnings.warn(f"the longest edge, {longest:.3g} m, is over 1/{ELEMENTS_PER_WAVELENGTH:g} of the wavelength, "
                      f"{2.0 * np.pi / k:.3g} m; refine the surface or lower the frequency", stacklevel=stacklevel)
    i, j = surface.near_triangles
    other = surface.triangle_body[i] != surface.triangle_body[j]
    if np.any(other):
        gap, edge = elements.pair_gaps(geometry, i[other], j[other])
        if np.any(gap < edge):
            narrow = np.flatnonzero(gap < edge)
            n = narrow[np.argmin(gap[narrow])]
            told = told_apart(gap[n], edge[n], spec=".3g")
            warnings.warn(f"two bodies are {told[0]} m apart, closer than the longest edge there, {told[1]} m; "
                          "refine the facing surfaces", stacklevel=stacklevel)
    i, j = i[~other], j[~other]
    gap = elements.facing_distance(geometry, i, j)
    edge = np.maximum(geometry.longest[i], geometry.longest[j])
    odd = elements.facing_distance(geometry, i, j, 40.0)
    narrow = np.flatnonzero((gap < THIN_RATIO * edge) | (odd < THIN_ODD_RATIO * edge))
    if len(narrow):
        n = narrow[np.argmin(odd[narrow])]
        ratio = THIN_RATIO if gap[n] < np.inf else THIN_ODD_RATIO
        warnings.warn(f"facing surfaces of one body are {odd[n]:.3g} m apart, under {ratio:g} of the longest edge "
                      f"there, {edge[n]:.3g} m; refine them", stacklevel=stacklevel)
    across = elements.one_across(geometry, surface.triangle_body)
    if across > ACROSS:
        warnings.warn(f"{across:.0%} of a body's surface is sides with one element across, from sharp edge to sharp edge: the pressure "
                      "has no node inside them, and the sound can be off by a third or more; split them", stacklevel=stacklevel)
    lacking = elements.lacking_volume(geometry, surface.triangle_body, surface.body_volume)
    worst = lacking[np.argmax(np.abs(lacking))]
    if abs(worst) > (LACKING if moving else LACKING_SCATTERING):
        effect = "the radiated power at low frequencies by about twice as much" if moving else "the scattered sound at low frequencies by about as much"
        warnings.warn(f"if a body here is round, its flat faces change its volume by about {-worst:+.1%}, and {effect}. Draw the round shape with "
                      "more sides: splitting these triangles where they lie does not change the shape. Nothing is wrong if the body itself has "
                      "these flat faces", stacklevel=stacklevel)


def incident_load(geometry, k, alpha, wave):
    direction = np.array(wave.direction)
    amplitude = wave.acoustic_pressure * np.exp(1j * k * (direction @ geometry.origin))
    return elements.surface_load(geometry, lambda x, n: amplitude * np.exp(1j * k * (x @ direction))
                                 * (1.0 + 1j * k * alpha * (n @ direction)))


def _solve_loads(surface, k, derivatives, waves, quadrature=elements.DEFAULT):
    """(N, L) surface pressures for the columns of ``derivatives`` (T, L), dp/dn from the body into the fluid, each
    with its incident wave (or None) of ``waves``; one matrix and one factorization."""
    geometry = surface.geometry
    alpha = elements.coupling(k, geometry.equivalent_radius)
    moving = np.any(derivatives != 0.0)
    matrix, loads = elements.assemble(geometry, k, alpha, derivatives if moving else None, quadrature)
    if loads is None:
        loads = np.zeros((surface.num_nodes, derivatives.shape[1]), dtype=complex)
    for column, wave in enumerate(waves):
        if wave is not None:
            loads[:, column] += incident_load(geometry, k, alpha, wave)
    return elements.solve(matrix, loads)


def surface_power(surface, pressure, velocity):
    """The mean power, W, that a surface moving with ``velocity`` gives to a fluid at ``pressure``."""
    mean = pressure[surface.triangles].mean(axis=1)
    return -0.5 * float(np.sum(surface.geometry.area * (mean.real * velocity.real + mean.imag * velocity.imag)))


def solve_acoustic_exterior_3d(surface, *, frequency, mass_density, speed_of_sound, outward_normal_velocity=None,
                               incident=None, memory_limit=4 * 2 ** 30):
    """A body that expands into the fluid has a NEGATIVE ``outward_normal_velocity``: positive leaves the fluid.

    Radiation and scattering by the closed ``surface`` (ClosedSurface3D) in an unbounded fluid at one frequency;
    returns AcousticExterior3DResult.

    frequency: Hz; mass_density: kg/m^3 and speed_of_sound: m/s of the fluid, positive.
    outward_normal_velocity: {face tag: complex m/s} or (T,) complex, constant per triangle, zero (rigid) where not
    given. For a rigid motion U of the body, give -(normals @ U), the normals pointing into the fluid. At low
    frequency check the net flow, the sum of velocity times area over each body: a mode that should displace no volume
    but leaves a remainder when sampled per triangle radiates mostly that remainder.
    incident: a PlaneWave, or None.
    memory_limit: bytes. The estimated peak, the dense matrix (16 bytes per node pair, factored in place) with the
    integration's temporary arrays, is compared with it before the matrix is allocated; a larger problem raises
    MemoryError. The default is 4 GiB, about 16,000 nodes.

    Warns when the longest edge is over 1/6 of the wavelength, two bodies are closer than an edge there, facing
    surfaces of one body are closer than half an edge there, most of a body's surface is sides with one element across, or
    the flat faces of a body, if it is round, change its volume by more than 2.5 % (3.5 % where it only scatters a wave).
    """
    if not isinstance(surface, ClosedSurface3D):
        raise TypeError("surface must be a ClosedSurface3D")
    frequency = _real(frequency, "frequency")
    rho = _real(mass_density, "mass_density")
    c = _real(speed_of_sound, "speed_of_sound")
    if incident is not None and not isinstance(incident, PlaneWave):
        raise TypeError("incident must be a PlaneWave or None")
    velocity = _velocity(surface, outward_normal_velocity)
    if incident is None and not np.any(velocity):
        raise ValueError("nothing to solve: give a nonzero outward_normal_velocity or an incident wave")
    limit = _real(memory_limit, "memory_limit")
    needed = elements.workspace_bytes(surface.num_triangles, surface.num_nodes)
    if needed > limit:
        told = told_apart(needed / 2 ** 30, limit / 2 ** 30, spec=".2f")
        raise MemoryError(f"{surface.num_nodes} nodes need about {told[0]} GiB, over memory_limit = "
                          f"{told[1]} GiB; coarsen the surface or raise memory_limit")
    omega = 2.0 * np.pi * frequency
    k = omega / c
    warn_resolution(surface, k, moving=bool(np.any(velocity)), stacklevel=3)
    derivative = -1j * omega * rho * velocity                         # along the normal into the fluid
    moving = bool(np.any(velocity))
    # the velocity's and the wave's pressures apart: one matrix, one load each
    columns = ([(derivative, None)] if moving else []) + ([(0.0 * derivative, incident)] if incident is not None else [])
    parts = _solve_loads(surface, k, np.stack([c[0] for c in columns], axis=1), [c[1] for c in columns])
    pressure = parts.sum(axis=1)
    power = 0.0
    if moving:
        intensity = elements.far_intensity(surface.geometry, k, parts[:, 0], derivative, surface.triangle_body)
        if intensity is None:
            warnings.warn("the far-field integral of radiated_power would take too many directions for this frequency, "
                          "size and number of bodies; radiated_power is integrated on the surface instead, which is "
                          "unreliable where the bodies are small against the wavelength", stacklevel=2)
            power = surface_power(surface, parts[:, 0], velocity)
        else:
            power = intensity / (2.0 * rho * c)
        if incident is not None:
            power += surface_power(surface, parts[:, 1], velocity)
    return AcousticExterior3DResult(surface, frequency, rho, c, incident, readonly_copy(pressure),
                                    readonly_copy(velocity), power, readonly_copy(derivative))


def _real(value, name):
    refuse_text(name, value)
    refuse_live(value, name)
    return positive_real(value, name)
