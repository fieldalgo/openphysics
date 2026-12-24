# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Rays of geometrical optics through a 3D tetrahedral mesh (SI).

``trace_rays_3d`` carries rays through regions of given refractive index: straight where it is constant, curved
where it varies, refracted or totally reflected where it jumps. The result holds paths, directions and optical
path lengths, not intensities: no Fresnel coefficients, polarization, absorption or ray splitting. Diffraction is
left out, so every structure must be much larger than the wavelength. Contract and validation:
docs/packages/galerkin/ray_tracing.md.

Equations
---------
The ray momentum ``p = n dr/ds`` has length n. With ``d sigma = ds/n`` a ray in a graded region obeys
``dr/d sigma = p``, ``dp/d sigma = grad(n^2)/2``, taken by steps of half a drift, an update of p at the middle and
half a drift (second order; ``|p|^2 - n^2`` does not drift). A step that meets a surface ends there, with p brought
to that point in the same way, and a new step starts behind it. In a region of constant index a ray goes straight
to the next surface. The optical path is the integral of ``n ds = |p|^2 d sigma``.

Surfaces
--------
Faces between tetrahedra of different regions refract, by the index of either side at the point met, and reflect
totally above the critical angle. Which side a ray is on is always decided by the flat face. The normal used in
Snell's law can be the face's ("facet"), one interpolated between vertex normals ("smooth") or the caller's exact
one. When such a normal would send a ray back through the face it met, that one interaction uses the face's
normal instead; ``facet_normal_count`` counts them and a warning gives their number.

Vertex normals weigh each face at a vertex by ``sin(a)/(l1 l2)``, a its angle there between edges of lengths l1 and
l2 (N. Max, J. Graphics Tools 4(2), 1999; exact when the vertices lie on a sphere); faces more than 40 degrees
apart are not averaged, so edges stay sharp.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from types import MappingProxyType
import warnings

import numpy as np

from ._mesh_walk import BARRIER, LOST, WALL, WALLS, MeshWalk, dot, wall_table
from ._public import ResultSurface, refuse_text
from ._step_check import again, report
from .core.checks import finite_scalar, positive_real, readonly_copy, real_array, refuse_live
from .mesh3d import OUTWARD_FACES, Mesh3D

__all__ = ["RayPaths3DResult", "trace_rays_3d"]

NORMALS = ("facet", "smooth")
#: surfaces one ray may meet
INTERACTION_LIMIT = 1000
#: faces at a vertex are averaged into a smooth normal when their normals are within this angle
CREASE = np.cos(np.radians(40.0))
#: a caller's normal must lie within this angle of the face's
NORMAL_ANGLE = 30.0
#: default maximum_path_length, in diagonals of the mesh's bounding box
DEFAULT_PATH = 100.0
#: the plane normal of a face counts as that of a curved surface when the averaged normals at its corners lean from it by more (rad)
CURVED = 1e-3
#: how much the gradient of an index given at the vertices varies within a tetrahedron, as a fraction of it, before it is reported
ROUGH_GRADIENT = 0.08

_ACTIVE = "active"


@dataclass(frozen=True, eq=False)
class RayPaths3DResult(ResultSurface):
    """Ray paths: position (P, 3) m and ray_direction (P, 3), a unit vector, at the end of each ray.

    status (P,): "escaped" or "stopped" (at the exterior face tag wall_tag), "path_limit" (followed over
    maximum_path_length), or, with a warning, "interaction_limit" (met 1000 surfaces, as a ray trapped by total
    reflection does) or "lost" (the mesh walk failed). path_length and optical_path_length (P,) are in m.
    refraction_count and reflection_count (P,) count the surfaces met, reflections being total or at mirrors;
    facet_normal_count (P,) those where a smooth or given normal had to be replaced by the face's.
    path(k) returns the corners (K, 3) of ray k from path_points and path_offsets.
    half_step_change (P,) m is how far the end of a ray moves when step_length is halved (``check_steps``; 0 where no
    ray crosses a graded region); None when that was not asked for. Arrays are read-only.
    """

    mesh: Mesh3D
    position: np.ndarray
    ray_direction: np.ndarray
    status: np.ndarray
    wall_tag: np.ndarray
    path_length: np.ndarray
    optical_path_length: np.ndarray
    refraction_count: np.ndarray
    reflection_count: np.ndarray
    facet_normal_count: np.ndarray
    final_tetrahedron: np.ndarray
    path_points: np.ndarray
    path_offsets: np.ndarray
    half_step_change: np.ndarray | None = None

    coordinate_system = "cartesian"
    BASIS = "3d"
    UNITS = MappingProxyType({"position": "m", "ray_direction": "1", "path_length": "m", "optical_path_length": "m", "half_step_change": "m"})

    def path(self, ray):
        """The points (K, 3) of ray number ``ray`` in order, its start and end included."""
        return self.path_points[self.path_offsets[ray]:self.path_offsets[ray + 1]]


# ---- the refractive index ----------------------------------------------------------------------------------------

class _Index:
    """The index of one region: a constant, vertex values or a callable."""

    def __init__(self, value, name, mesh, tets):
        refuse_text("refractive_index", value)
        refuse_live(value, "refractive_index")
        self.name, self.constant, self.nodal, self.function = name, None, None, None
        if callable(value):
            self.function = value
        elif np.ndim(value) == 0:
            self.constant = finite_scalar(value, f"refractive_index of {name}")
            self._check(np.array([self.constant]))
        else:
            values = np.asarray(value)                              # may hold NaN at vertices that are not read
            values = np.array(values, dtype=float) if values.dtype.kind in "iuf" else real_array(value, name)
            if values.shape != (mesh.num_nodes,):
                raise ValueError(f"refractive_index of {name} must be a number, a callable or one value per vertex, "
                                 f"shape ({mesh.num_nodes},), got {values.shape}")
            self._check(values[np.unique(mesh.tets[tets])])        # values at other regions' vertices are not used
            self.nodal = values

    def _check(self, n):
        if not np.all(np.isfinite(n)) or n.min() < 1.0:
            raise ValueError(f"refractive_index of {self.name} must be finite and at least 1, got "
                             f"{n[~(n >= 1.0)][0] if np.any(~(n >= 1.0)) else np.inf}")

    def at(self, walk, tet, points):
        """The index (Q,) and its gradient (Q, 3), or None where it is constant."""
        if self.constant is not None:
            return np.full(len(points), self.constant), None
        if self.function is not None:
            out = self.function(points.copy())
            if not isinstance(out, tuple) or len(out) != 2:
                raise ValueError(f"refractive_index of {self.name}(points) must return the pair (index, gradient)")
            n, slope = (real_array(a, f"refractive_index of {self.name}") for a in out)
            if n.shape != (len(points),) or slope.shape != points.shape:
                raise ValueError(f"refractive_index of {self.name}(points) must return shapes ({len(points)},) and "
                                 f"{points.shape}, got {n.shape} and {slope.shape}")
            self._check(n)
            return n, slope
        corner = self.nodal[walk.mesh.tets[tet]]
        lam = walk.barycentric(tet, points)
        n, slope = corner[:, 0], np.zeros_like(points)
        for i in range(1, 4):                                       # differences keep a uniform index exact
            step = corner[:, i] - corner[:, 0]
            n = n + lam[:, i] * step
            slope = slope + step[:, None] * walk.gradient[tet, i]
        return n, slope


def _gradient_variation(walk, tets, nodal):
    """How much the gradient of a vertex field varies within a tetrahedron, as a fraction of it (both root mean squares over the
    volume of ``tets``): the element's gradient against the average of those around each of its corners."""
    cells = walk.mesh.tets[tets]
    x, n = walk.mesh.nodes[cells], nodal[cells]
    slope = np.einsum("ti,tid->td", n[:, 1:] - n[:, :1], walk.gradient[tets][:, 1:])
    volume = np.abs(np.einsum("ti,ti->t", np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]), x[:, 3] - x[:, 0]))
    total, weight = np.zeros((walk.mesh.num_nodes, 3)), np.zeros(walk.mesh.num_nodes)
    for i in range(4):
        np.add.at(total, cells[:, i], volume[:, None]*slope)
        np.add.at(weight, cells[:, i], volume)
    around = total[cells]/weight[cells][..., None]
    square = float(volume @ dot(slope, slope))
    return float(np.sqrt((volume @ np.sum((around - slope[:, None])**2, axis=2).mean(axis=1))/square)) if square > 0 else 0.0


class _Medium:
    """The indices of all regions."""

    def __init__(self, refractive_index, mesh):
        count = 1 if mesh.regions is None else int(mesh.regions.max()) + 1
        self.region = np.zeros(len(mesh.tets), dtype=np.int64) if mesh.regions is None else mesh.regions
        self.names = [str(k) for k in range(count)] if mesh.region_names is None else list(mesh.region_names)
        present = np.unique(self.region)
        if isinstance(refractive_index, dict):
            unknown = [k for k in refractive_index if k not in self.names]
            missing = [self.names[k] for k in present if self.names[k] not in refractive_index]
            if unknown or missing:
                raise ValueError(f"refractive_index must name this mesh's regions {self.names}; unknown {unknown}, "
                                 f"missing {missing}")
            values = {k: refractive_index[self.names[k]] for k in present}
        else:
            values = {k: refractive_index for k in present}
        self.index = {int(k): _Index(v, self.names[k], mesh, np.flatnonzero(self.region == k))
                      for k, v in values.items()}
        self.graded = np.zeros(len(self.names), dtype=bool)
        for k, index in self.index.items():
            self.graded[k] = index.constant is None

    def at(self, walk, tet, points):
        n, slope = np.empty(len(points)), np.zeros((len(points), 3))
        region = self.region[tet]
        for k in np.unique(region):
            here = np.flatnonzero(region == k)
            n[here], grad = self.index[int(k)].at(walk, tet[here], points[here])
            if grad is not None:
                slope[here] = grad
        return n, slope


# ---- surface normals ----------------------------------------------------------------------------------------------

class _Surfaces:
    """The faces where rays turn, by slot ``4 t + i``, and the normals the caller chose for them."""

    def __init__(self, walk, medium, face_tag, surface_normals):
        mesh, region = walk.mesh, medium.region
        refuse = f"surface_normals must be 'facet', 'smooth' or a dict of them or callables, got {surface_normals!r}"
        if isinstance(surface_normals, str):
            if surface_normals not in NORMALS:
                raise ValueError(refuse)
            chosen, default = {}, surface_normals
        elif isinstance(surface_normals, dict):
            chosen, default = surface_normals, "facet"
        else:
            raise ValueError(refuse)
        t, i = np.nonzero(walk.barriers)
        inner = 4 * t + i
        exterior = np.zeros(4 * len(mesh.tets), dtype=bool)
        exterior[np.flatnonzero(walk.neighbour.ravel() < 0)] = True
        outer = np.flatnonzero(exterior)
        self.slots = np.concatenate([inner, outer])
        self.place = np.full(4 * len(mesh.tets), -1, dtype=np.int64)
        self.place[self.slots] = np.arange(len(self.slots))
        near, far = region[t], region[walk.neighbour[t, i]]
        low, high = np.minimum(near, far), np.maximum(near, far)
        kind = [("faces", int(a), int(b)) for a, b in zip(low, high)] + [("wall", tag, None) for tag in face_tag]
        pairs = sorted(set(kind), key=str)
        code = {k: j for j, k in enumerate(pairs)}
        self.group = np.array([code[k] for k in kind], dtype=np.int64)
        known = {}
        for j, (what, a, b) in enumerate(pairs):
            if what == "wall":
                known[a] = j
            else:
                known[(medium.names[a], medium.names[b])] = known[(medium.names[b], medium.names[a])] = j
        rule = [default] * len(pairs)
        for key, value in chosen.items():
            if key not in known or key == "":
                raise ValueError(f"surface_normals names {key!r}; this mesh has the surfaces "
                                 f"{[k for k in known if k != '']}")
            if not callable(value) and value not in NORMALS:
                raise ValueError(f"surface_normals[{key!r}] must be 'facet', 'smooth' or a callable")
            rule[known[key]] = value
        self.rule = rule
        self.names = {j: k for k, j in known.items()}
        self.smooth = np.array([r == "smooth" for r in rule], dtype=bool)
        self.given = [j for j, r in enumerate(rule) if callable(r)]
        self.normal = walk.face_normal(self.slots)
        self.inner, self.plain = len(inner), []                     # plain: the faces met whose own normal was asked for
        self.corner = self._vertex_normals(walk, len(inner)) if self.smooth.any() else None

    def _vertex_normals(self, walk, inner):
        """(S, 3, 3): the smooth normal of every face at each of its corners, on the face's own side."""
        faces = walk.mesh.tets[(self.slots // 4)[:, None], OUTWARD_FACES[self.slots % 4]]
        x = walk.mesh.nodes[faces]
        weighted = np.empty_like(x)
        for c in range(3):
            e1, e2 = x[:, (c + 1) % 3] - x[:, c], x[:, (c + 2) % 3] - x[:, c]
            weighted[:, c] = np.cross(e1, e2) / (dot(e1, e1) * dot(e2, e2))[:, None]
        # each inner face is listed twice, once per side: the near region keeps the two sums apart
        region = np.zeros(len(self.slots), dtype=np.int64)
        if inner:
            region[:inner] = walk.mesh.regions[self.slots[:inner] // 4]
        out = np.empty_like(x)
        key = np.stack([np.repeat(self.group, 3), np.repeat(region, 3), faces.ravel()], axis=1)
        order = np.lexsort(key.T[::-1])
        ranked = key[order]
        start = np.flatnonzero(np.r_[True, np.any(ranked[1:] != ranked[:-1], axis=1)])
        size = np.diff(np.r_[start, len(order)])
        # every ordered pair of corners that share a vertex on one surface
        n = np.repeat(size, size)
        first = np.repeat(np.arange(len(order)), n)
        offset = np.arange(len(first)) - np.repeat(np.cumsum(n) - n, n)
        second = np.repeat(np.repeat(start, size), n) + offset
        a, b = order[first], order[second]
        near = dot(self.normal[a // 3], self.normal[b // 3]) >= CREASE
        total = np.zeros((len(order), 3))
        np.add.at(total, a[near], weighted.reshape(-1, 3)[b[near]])
        out = total / np.sqrt(dot(total, total))[:, None]
        return out.reshape(-1, 3, 3)

    def optical(self, walk, slot, points):
        """The normals (Q, 3) for Snell's law at points on faces ``slot``, on the side the faces point to, and the
        faces' own."""
        at = self.place[slot]
        face = self.normal[at]
        out = face.copy()
        group = self.group[at]
        self.plain.append(at[~self.smooth[group] & ~np.isin(group, self.given)])
        if self.corner is not None:
            here = np.flatnonzero(self.smooth[group])
            lam = np.take_along_axis(walk.barycentric(slot[here] // 4, points[here]), OUTWARD_FACES[slot[here] % 4], 1)
            c = self.corner[at[here]]
            mixed = lam[:, 0, None] * c[:, 0] + lam[:, 1, None] * c[:, 1] + lam[:, 2, None] * c[:, 2]
            out[here] = mixed / np.sqrt(dot(mixed, mixed))[:, None]
        for j in self.given:
            here = np.flatnonzero(group == j)
            if len(here):
                out[here] = self._given(j, points[here], face[here])
        return out, face

    def curved(self, walk):
        """``(count, largest lean in rad)`` of the meetings that used the plane normal of a face of a curved surface."""
        met = np.concatenate(self.plain) if self.plain else np.zeros(0, dtype=np.int64)
        if not len(met):
            return 0, 0.0
        corner = self.corner if self.corner is not None else self._vertex_normals(walk, self.inner)
        faces, count = np.unique(met, return_counts=True)
        lean = np.arccos(np.clip(np.einsum("sci,si->sc", corner[faces], self.normal[faces]), -1.0, 1.0)).max(axis=1)
        return int(count[lean > CURVED].sum()), float(lean.max())

    def _given(self, j, points, face):
        name = f"surface_normals[{self.names[j]!r}]"
        n = np.asarray(self.rule[j](points.copy()), dtype=float)
        if n.shape != points.shape:
            raise ValueError(f"{name}(points) must return shape {points.shape}, got {n.shape}")
        size = np.sqrt(dot(n, n))
        bad = ~np.isfinite(size) | (size == 0)
        if bad.any():
            raise ValueError(f"{name} is zero or not finite at {points[bad][0].tolist()}")
        n = n / size[:, None]
        along = dot(n, face)
        off = np.degrees(np.arccos(np.clip(np.abs(along), 0.0, 1.0)))
        if off.max() > NORMAL_ANGLE:
            k = int(np.argmax(off))
            raise ValueError(f"{name} is {off[k]:.3g} degrees from the face's normal at {points[k].tolist()}, more than "
                             f"{NORMAL_ANGLE:g}: refine the mesh or correct the normal")
        return np.where(along[:, None] < 0, -n, n)


def _snell(direction, normal, first, second):
    """Directions after a surface with ``direction . normal > 0``: refracted from index first to second, or totally
    reflected. Returns (direction, reflected)."""
    along = dot(direction, normal)[:, None]
    ratio = (first / second)[:, None]
    tangent = ratio * (direction - along * normal)
    sine2 = dot(tangent, tangent)
    reflected = sine2 > 1.0
    onward = tangent + np.sqrt(np.maximum(1.0 - sine2, 0.0))[:, None] * normal
    out = np.where(reflected[:, None], direction - 2.0 * along * normal, onward)
    return out / np.sqrt(dot(out, out))[:, None], reflected


# ---- the rays -------------------------------------------------------------------------------------------------------

class _Rays:
    def __init__(self, walk, medium, surfaces, face_tag, face_action, x, direction, tet):
        count = len(x)
        self.walk, self.medium, self.surfaces = walk, medium, surfaces
        self.face_tag, self.face_action = face_tag, face_action
        self.x, self.tet = x, tet
        self.n, _ = medium.at(walk, tet, x)
        self.p = self.n[:, None] * direction
        self.status = np.full(count, _ACTIVE, dtype=object)
        self.wall_tag = np.full(count, "", dtype=object)
        self.length, self.optical = np.zeros(count), np.zeros(count)
        self.refractions, self.reflections, self.replaced = (np.zeros(count, dtype=np.int64) for _ in range(3))
        self.trail = [(np.arange(count), x.copy())]

    def move(self, ids, sigma):
        """Drift by ``sigma`` (Q,); returns the walk's state, the sigma covered and the face met."""
        shift = self.p[ids] * sigma[:, None]
        state, tet, fraction, wall = self.walk.advance(self.tet[ids], self.x[ids], shift)
        self.x[ids] += fraction[:, None] * shift
        self.tet[ids] = tet
        done = fraction * sigma
        square = dot(self.p[ids], self.p[ids])
        self.length[ids] += np.sqrt(square) * done
        self.optical[ids] += square * done
        self.status[ids[state == LOST]] = "lost"
        return state, done, wall

    def bend(self, ids, sigma):
        """Update the momentum over ``sigma`` (Q,) with the gradient where the rays are."""
        n, slope = self.medium.at(self.walk, self.tet[ids], self.x[ids])
        self.p[ids] += (sigma * n)[:, None] * slope

    def meet(self, ids, state, face):
        """Refract, reflect or end rays at the faces they met, their momentum being that at the face."""
        if not len(ids):
            return
        inner = state == BARRIER
        slot = face.copy()
        outer = np.flatnonzero(~inner)
        slot[outer] = self.outer_slot[face[outer]]
        action = np.full(len(ids), WALLS.index("reflect"))
        action[outer] = self.face_action[face[outer]]
        for name, status in (("escape", "escaped"), ("stop", "stopped")):
            chosen = ~inner & (action == WALLS.index(name))
            self.status[ids[chosen]] = status
            self.wall_tag[ids[chosen]] = self.face_tag[face[chosen]]
        turned = inner | (action == WALLS.index("reflect"))
        ids, slot, inner = ids[turned], slot[turned], inner[turned]
        if not len(ids):
            return
        x, near = self.x[ids], self.tet[ids]
        far = np.where(inner, self.walk.neighbour[slot // 4, slot % 4], near)
        first, _ = self.medium.at(self.walk, near, x)
        second, _ = self.medium.at(self.walk, far, x)
        size = np.sqrt(dot(self.p[ids], self.p[ids]))
        direction = self.p[ids] / size[:, None]
        normal, flat = self.surfaces.optical(self.walk, slot, x)

        def turn(normal):
            out, reflected = _snell(direction, normal, first, second)
            mirror = direction - 2.0 * dot(direction, normal)[:, None] * normal
            return np.where(inner[:, None], out, mirror), reflected | ~inner
        out, reflected = turn(normal)
        side = dot(out, flat)
        wrong = (dot(direction, normal) <= 0) | np.where(reflected, side >= 0, side <= 0)
        if wrong.any():
            plain, again = turn(flat)
            out, reflected = np.where(wrong[:, None], plain, out), np.where(wrong, again, reflected)
            self.replaced[ids[wrong & np.any(normal != flat, axis=1)]] += 1
        self.tet[ids] = np.where(reflected, near, far)
        self.p[ids] = np.where(reflected, first, second)[:, None] * out
        self.reflections[ids[reflected]] += 1
        self.refractions[ids[~reflected]] += 1
        many = self.refractions[ids] + self.reflections[ids] >= INTERACTION_LIMIT
        self.status[ids[many]] = "interaction_limit"


def _trace(rays, step_length, limit):
    walk, medium = rays.walk, rays.medium
    rays.outer_slot = np.flatnonzero(walk.neighbour.ravel() < 0)
    reach = 1.01 * float(np.linalg.norm(np.ptp(walk.mesh.nodes, axis=0)))
    sigma = np.zeros(len(rays.x))                                   # the step of a graded region, fixed at entry
    entered = np.full(len(rays.x), True)
    while True:
        ids = np.flatnonzero(rays.status == _ACTIVE)
        if not len(ids):
            return
        left = limit - rays.length[ids]
        over = left <= 1e-13 * limit
        rays.status[ids[over]] = "path_limit"
        ids, left = ids[~over], left[~over]
        size = np.sqrt(dot(rays.p[ids], rays.p[ids]))
        graded = medium.graded[medium.region[rays.tet[ids]]]
        # straight to the next surface
        go = ids[~graded]
        if len(go):
            state, _, face = rays.move(go, np.minimum(reach, left[~graded]) / size[~graded])
            met = (state == WALL) | (state == BARRIER)
            rays.meet(go[met], state[met], face[met])
            entered[go[met]] = True
        # one step in a graded region
        go, left, size = ids[graded], left[graded], size[graded]
        if len(go):
            new = entered[go]
            sigma[go[new]] = step_length / size[new]
            entered[go] = False
            h = np.minimum(sigma[go], left / size)
            for part in (0, 1):
                state, done, face = rays.move(go, 0.5 * h)
                met = (state == WALL) | (state == BARRIER)
                hit = go[met]
                if len(hit):
                    rays.bend(hit, done[met] if part == 0 else done[met] - 0.5 * h[met])
                    rays.meet(hit, state[met], face[met])
                    entered[hit] = True
                on = state == 0
                go, h = go[on], h[on]
                if part == 0 and len(go):
                    rays.bend(go, h)
        rays.trail.append((ids, rays.x[ids]))


def trace_rays_3d(mesh, *, position, ray_direction, refractive_index, step_length=None, maximum_path_length=None,
                  surface_normals="facet", wall_actions=None, default_wall_action="escape",
                  check_steps=False) -> RayPaths3DResult:
    """Follow rays through a mesh of given refractive index (real, at least 1).

    position: (P, 3) starting points in m, inside the mesh. ray_direction: (3,) or (P, 3), of any length.
    refractive_index: one value for the whole mesh or {region name: value}; a value is a number, an array (N,) at
    the vertices (linear in each tetrahedron; only the region's own vertices are read, so an index that jumps
    between two graded regions takes an array for each) or a callable f(points) -> (index (P,), gradient (P, 3) in
    1/m). step_length: the step in m where the index is not a number, required there. maximum_path_length: where to
    end a ray, in m; None is 100 diagonals of the mesh.
    surface_normals: "facet", "smooth" or {surface: "facet", "smooth" or a callable}, a surface being a pair of
    region names or an exterior face tag; f(points) -> (P, 3) gives the exact normal, of any length and either
    sign, within 30 degrees of the face's. wall_actions: {face tag: "escape", "stop" or "reflect"}; other exterior
    faces follow default_wall_action. check_steps: trace once more with half the step_length, at three times the cost, give the
    change as half_step_change and warn when an end moves by more than 2 % of the most that the ray leaves a straight line, or its
    direction by more than 0.02 rad.
    """
    given = dict(locals())
    if not isinstance(mesh, Mesh3D):
        raise TypeError("mesh must be a galerkin Mesh3D")
    refuse_text("position", position)
    refuse_text("ray_direction", ray_direction)
    x = real_array(position, "position")
    if x.ndim != 2 or x.shape[1] != 3 or not len(x):
        raise ValueError(f"position must have shape (P, 3) with P >= 1, got {x.shape}")
    d = real_array(ray_direction, "ray_direction")
    if d.shape not in ((3,), x.shape):
        raise ValueError(f"ray_direction must have shape (3,) or {x.shape}, got {d.shape}")
    d = np.broadcast_to(d, x.shape)
    with np.errstate(over="ignore"):
        size = np.sqrt(dot(d, d))
    if not np.all(np.isfinite(size)):
        raise ValueError(f"ray_direction of ray {int(np.flatnonzero(~np.isfinite(size))[0])} is too long: its length "
                         "overflows")
    if np.any(size == 0):
        raise ValueError(f"ray_direction of ray {int(np.flatnonzero(size == 0)[0])} is zero")
    medium = _Medium(refractive_index, mesh)
    for name, value in (("step_length", step_length), ("maximum_path_length", maximum_path_length)):
        refuse_text(name, value)
        if value is not None:
            positive_real(value, name)
    if step_length is None and medium.graded.any():
        raise ValueError("step_length is required where refractive_index is an array or a callable")
    walk = MeshWalk(mesh)
    behind = walk.neighbour
    walk.barriers = (behind >= 0) & (medium.region[np.maximum(behind, 0)] != medium.region[:, None])
    tags, actions = wall_table(walk, wall_actions, default_wall_action)
    surfaces = _Surfaces(walk, medium, tags, surface_normals)
    tet = walk.locate(x)
    if np.any(tet < 0):
        bad = np.flatnonzero(tet < 0)
        raise ValueError(f"{len(bad)} ray(s) start outside the mesh; the first is {bad[0]} at {x[bad[0]].tolist()}")
    rays = _Rays(walk, medium, surfaces, tags, actions, x, d / size[:, None], tet)
    limit = DEFAULT_PATH * float(np.linalg.norm(np.ptp(mesh.nodes, axis=0))) if maximum_path_length is None \
        else float(maximum_path_length)
    _trace(rays, step_length, limit)
    for status, why in (("interaction_limit", f"met {INTERACTION_LIMIT} surfaces"),
                        ("lost", "could not be followed through the mesh")):
        bad = np.flatnonzero(rays.status == status)
        if len(bad):
            warnings.warn(f"{len(bad)} ray(s) {why} and were ended there (status {status!r}); the first is {bad[0]}",
                          RuntimeWarning, stacklevel=2)
    if rays.replaced.any():
        warnings.warn(f"{int(rays.replaced.sum())} interaction(s) of {int((rays.replaced > 0).sum())} ray(s) used the "
                      "face's normal, because the smooth or given one sent the ray back through the face "
                      "(facet_normal_count)", RuntimeWarning, stacklevel=2)
    count, lean = surfaces.curved(walk)
    if count:
        warnings.warn(f"{count} meeting(s) with a surface that looks curved (its faces turn by small angles) used the plane normal of a "
                      f"face ('facet'), up to {np.degrees(lean):.2g} degrees from the curve's. On a curved surface the directions "
                      "scatter by about as much from face to face, and refining helps slowly: give surface_normals='smooth' there. "
                      "Where the shape itself is made of planes that meet at such angles, 'facet' is right and 'smooth' is wrong",
                      RuntimeWarning, stacklevel=2)
    for k, index in medium.index.items():
        if index.nodal is not None:
            rough = _gradient_variation(walk, np.flatnonzero(medium.region == k), index.nodal)
            if rough > ROUGH_GRADIENT:
                warnings.warn(f"the gradient of the refractive_index of {medium.names[k]!r}, given at the vertices, varies by about "
                              f"{100*rough:.2g} % within a tetrahedron (limit {100*ROUGH_GRADIENT:g} %): the rays bend as wrongly. "
                              "Refine the mesh, or give the index as a callable", RuntimeWarning, stacklevel=2)
    owner = np.concatenate([ids for ids, _ in rays.trail])
    points = np.concatenate([p for _, p in rays.trail])
    order = np.argsort(owner, kind="stable")
    offsets = np.concatenate([[0], np.cumsum(np.bincount(owner, minlength=len(x)))])
    direction = rays.p / np.sqrt(dot(rays.p, rays.p))[:, None]
    result = RayPaths3DResult(mesh, *(readonly_copy(a) for a in (
        rays.x, direction, rays.status.astype(str), rays.wall_tag.astype(str), rays.length, rays.optical,
        rays.refractions, rays.reflections, rays.replaced, rays.tet, points[order], offsets)))
    if not check_steps:
        return result
    change = np.zeros(len(x))
    if medium.graded.any():
        finer = again(trace_rays_3d, given, step_length=0.5*step_length)
        change = np.linalg.norm(finer.position - result.position, axis=1)
        bent = np.zeros(len(change))                                # the most that a path leaves its first straight line
        for r in (result, finer):
            ray = np.repeat(np.arange(len(change)), np.diff(r.path_offsets))
            away = r.path_points - r.path_points[r.path_offsets[:-1]][ray]
            along = (d / size[:, None])[ray]
            np.maximum.at(bent, ray, np.linalg.norm(away - dot(away, along)[:, None]*along, axis=1))
        covered = np.maximum(*(np.linalg.norm(r.position - r.path_points[r.path_offsets[:-1]], axis=1) for r in (result, finer)))
        report(change, covered, bent, np.linalg.norm(finer.ray_direction - result.ray_direction, axis=1), "ray",
               "of the most that it leaves a straight line", "direction", "halve step_length and compare again")
    return replace(result, half_step_change=readonly_copy(change))
