# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Particles carried by given fields through a 3D tetrahedral mesh (one-way, SI).

``trace_charged_particles_3d`` follows charges in an electric and a magnetic field,
``trace_drag_particles_3d`` small spheres in a flow with drag, gravity, buoyancy and an optional electric
force. The fields are given: the particles do not change them, and do not meet each other. Contract and
validation: docs/packages/galerkin/particle_tracing.md.

Fields
------
Three constants; a callable ``f(points, time) -> (P, 3)``; an array on the mesh, told apart by its length
((T, 3) per tetrahedron, (N, 3) at the vertices, (N + E, 3) at the P2 nodes of ``QuadraticMesh3D``); or a
``ParticleField``, which names the location and may hold samples in time. A field is evaluated exactly as its
element defines it. Samples in time are joined linearly and never extrapolated.

Charged particles
-----------------
``m dv/dt = q (E + v x B)``, not relativistic. A step is half a drift, the Boris velocity update with the
fields at the middle, and half a drift: second order, and without E the speed is kept to rounding for any B.
The velocity a particle has when a wall ends it is brought to the time it arrived in the same way.

Particles with drag
-------------------
``dv/dt = k (u - v) + (1 - rho_f/rho_p) g + q E/m`` with ``k = 18 mu f / (rho_p d^2)``, f = 1 (Stokes) or
``1 + 0.15 Re^0.687`` (Schiller-Naumann, ``Re = rho_f |u - v| d / mu``). A step holds k and lets the flow and
the force vary linearly between its two ends (an exponential two-stage method), so the step need not resolve
the relaxation time 1/k. Added mass, history, lift, the force of the fluid's acceleration and Brownian motion
are left out.

Walls
-----
The exterior faces. Each tag lets particles escape, stops them or reflects them like a mirror; a face
between regions is crossed freely.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from types import MappingProxyType
import warnings

import numpy as np
from scipy.constants import speed_of_light

from ._mesh_walk import LOST, WALL, WALLS, MeshWalk, dot, wall_table
from ._public import ResultSurface, refuse_text
from ._step_check import again, report
from .core.checks import finite_scalar, one_of, positive_integer, positive_real, readonly_copy, real_array
from .mesh3d import Mesh3D
from .quadratic_mesh3d import TET10_EDGES, QuadraticMesh3D
from ._wording import told_apart

__all__ = ["ParticleField", "ParticleTrajectories3DResult", "trace_charged_particles_3d",
           "trace_drag_particles_3d"]

LOCATIONS = ("element", "vertex", "p2_node")
DRAG_LAWS = ("stokes", "schiller_naumann")
#: reflections of one particle within one step before it is given up
REFLECTION_LIMIT = 100
#: the charged solve is not relativistic: gamma - 1 is 0.5 % here
SPEED_LIMIT = 0.1 * speed_of_light
#: largest particle Reynolds number of each drag law (Stokes: the law is then 3 % low)
REYNOLDS_LIMIT = {"stokes": 0.1, "schiller_naumann": 1000.0}
#: below this density ratio the missing added mass exceeds 5 % of the particle's
DENSITY_RATIO_WARNING = 10.0

_ACTIVE = "active"


@dataclass(frozen=True, eq=False)
class ParticleField:
    """A vector field on the mesh, for the field arguments of the particle solvers.

    values: (M, 3) in the SI unit of the argument it is given for, or (S, M, 3) with ``time``. location:
    "element" (one per tetrahedron), "vertex" (P1) or "p2_node" (vertices, then edge midpoints in the order
    of ``QuadraticMesh3D``). time: (S,) increasing sample times in s; the field is linear between them.
    """

    values: np.ndarray
    location: str
    time: np.ndarray | None = None

    def __init__(self, values, location, *, time=None):
        refuse_text("values", values)
        values = real_array(values, "values")
        one_of(location, LOCATIONS, "location")
        if time is None:
            if values.ndim != 2 or values.shape[1] != 3:
                raise ValueError(f"values must have shape (M, 3) without time, got {values.shape}")
        else:
            refuse_text("time", time)
            time = real_array(time, "time")
            if time.ndim != 1 or len(time) < 2 or np.any(np.diff(time) <= 0):
                raise ValueError("time must hold at least two increasing sample times")
            if values.ndim != 3 or values.shape[2] != 3 or len(values) != len(time):
                raise ValueError(f"values must have shape ({len(time)}, M, 3) with this time, got {values.shape}")
            time = readonly_copy(time)
        object.__setattr__(self, "values", readonly_copy(values))
        object.__setattr__(self, "location", location)
        object.__setattr__(self, "time", time)


@dataclass(frozen=True, eq=False)
class ParticleTrajectories3DResult(ResultSurface):
    """Particle paths: time (S,) s, position (S, P, 3) m and velocity (S, P, 3) m/s at those times.

    status (P,): "completed" (followed to the last time), "stopped" or "escaped" (at a wall), or, with a
    warning, "reflection_limit" (more than 100 reflections in one step), "speed_limit" (a charge about to pass a
    tenth of the speed of light; it keeps the state before that step) or "lost" (the mesh walk failed).
    end_time (P,) s is when the particle ended; later rows repeat its last position and the velocity it had
    there. wall_tag (P,) names the wall that ended it ("" for none or an untagged face) and reflection_count
    (P,) counts its reflections. final_tetrahedron (P,) holds the last position. step_resolution (P,) tells
    how fine the steps were: for charges the largest rotation angle |q| B dt / m of a step, for drag the
    smallest number 1/(k dt) of steps per relaxation time. maximum_reynolds_number (P,) is that of the slip
    (0 for charges). step_velocity_change (P,) m/s is the largest change of a charge's velocity by the electric
    field in one step, |q| E dt/m (0 for drag). half_step_change (P,) m is how far a path moves, at any output time, when
    every step is halved (``check_steps``); None when that was not asked for. Arrays are read-only.
    """

    mesh: Mesh3D | QuadraticMesh3D
    time: np.ndarray
    position: np.ndarray
    velocity: np.ndarray
    status: np.ndarray
    end_time: np.ndarray
    wall_tag: np.ndarray
    reflection_count: np.ndarray
    final_tetrahedron: np.ndarray
    step_resolution: np.ndarray
    maximum_reynolds_number: np.ndarray
    step_velocity_change: np.ndarray
    half_step_change: np.ndarray | None = None

    coordinate_system = "cartesian"
    BASIS = "3d"
    UNITS = MappingProxyType({"time": "s", "position": "m", "velocity": "m/s", "half_step_change": "m"})


# ---- fields --------------------------------------------------------------------------------------------

class _Field:
    """One field argument, evaluated at points whose tetrahedron and barycentric coordinates are known."""

    def __init__(self, value, name, walk, quadratic, span):
        self.name, self.function, self.time = name, None, None
        refuse_text(name, value)
        if callable(value):
            self.function = value
            return
        mesh = walk.mesh
        sizes = {"element": len(mesh.tets), "vertex": mesh.num_nodes}
        if isinstance(value, ParticleField):
            values, location, self.time = value.values, value.location, value.time
        else:
            values = real_array(value, name)
            if values.shape == (3,):
                self.values, self.location = values, None
                return
            if values.ndim != 2 or values.shape[1] != 3:
                raise ValueError(f"{name} must be three constants, a callable, a ParticleField or an (M, 3) array "
                                 f"on the mesh, got shape {values.shape}")
            if quadratic is None and len(values) not in sizes.values():
                quadratic = QuadraticMesh3D(mesh)
            if quadratic is not None:
                sizes["p2_node"] = quadratic.num_nodes
            matches = [key for key, size in sizes.items() if size == len(values)]
            if not matches:
                raise ValueError(f"{name} has {len(values)} rows; this mesh has " + ", ".join(
                    f"{size} ({key})" for key, size in sizes.items()))
            if len(matches) > 1:
                raise ValueError(f"{name} has {len(values)} rows, which fits {' and '.join(matches)} on this mesh; "
                                 "name the location with ParticleField")
            location = matches[0]
        if location == "p2_node":
            quadratic = quadratic or QuadraticMesh3D(mesh)
            sizes["p2_node"] = quadratic.num_nodes
        if values.shape[-2] != sizes[location]:
            raise ValueError(f"{name} has {values.shape[-2]} rows; this mesh has {sizes[location]} ({location})")
        if self.time is not None and (self.time[0] > span[0] or self.time[-1] < span[1]):
            told = told_apart(self.time[0], self.time[-1], span[0], span[1])
            raise ValueError(f"{name} is sampled over [{told[0]}, {told[1]}] s, which does not cover "
                             f"the traced interval [{told[2]}, {told[3]}] s; fields are not extrapolated")
        self.values, self.location = values, location
        self.cells = {"element": None, "vertex": mesh.tets,
                      "p2_node": None if quadratic is None else quadratic.tets}[location]

    def at(self, walk, tet, points, time):
        """(P, 3) at the points, each in its tetrahedron and at its own time (P,)."""
        if self.function is not None:
            out = real_array(self.function(points.copy(), time.copy()), self.name)
            if out.shape != points.shape:
                raise ValueError(f"{self.name}(points, time) must return shape {points.shape}, got {out.shape}")
            return out
        if self.location is None:
            return np.broadcast_to(self.values, points.shape)
        lam = None if self.location == "element" else walk.barycentric(tet, points)
        if self.time is None:
            return self._space(self.values, None, tet, lam)
        k = np.clip(np.searchsorted(self.time, time, side="right") - 1, 0, len(self.time) - 2)
        w = np.clip((time - self.time[k]) / (self.time[k + 1] - self.time[k]), 0.0, 1.0)[:, None]
        return (1.0 - w) * self._space(self.values, k, tet, lam) + w * self._space(self.values, k + 1, tet, lam)

    def _space(self, values, sample, tet, lam):
        def pick(rows):
            return values[rows] if sample is None else values[sample, rows]
        if self.location == "element":
            return pick(tet)
        cell = self.cells[tet]
        first = pick(cell[:, 0])                                    # differences keep a uniform field exact
        if self.location == "vertex":
            out = first
            for i in range(1, 4):
                out = out + lam[:, i, None] * (pick(cell[:, i]) - first)
            return out
        out = first
        for i in range(1, 4):
            out = out + (lam[:, i] * (2.0 * lam[:, i] - 1.0))[:, None] * (pick(cell[:, i]) - first)
        for j, (a, b) in enumerate(TET10_EDGES):
            out = out + (4.0 * lam[:, a] * lam[:, b])[:, None] * (pick(cell[:, 4 + j]) - first)
        return out


# ---- the particles in the mesh ---------------------------------------------------------------------------

class _Cloud:
    """The state of every particle, and what the walls do to it."""

    def __init__(self, mesh, position, initial_velocity, time, wall_actions, default_wall_action):
        if not isinstance(mesh, (Mesh3D, QuadraticMesh3D)):
            raise TypeError("mesh must be a galerkin Mesh3D or QuadraticMesh3D")
        self.quadratic = mesh if isinstance(mesh, QuadraticMesh3D) else None
        linear = mesh.linear_mesh if self.quadratic is not None else mesh
        for name, value in (("position", position), ("initial_velocity", initial_velocity), ("time", time)):
            refuse_text(name, value)
        x = real_array(position, "position")
        if x.ndim != 2 or x.shape[1] != 3 or not len(x):
            raise ValueError(f"position must have shape (P, 3) with P >= 1, got {x.shape}")
        v = real_array(initial_velocity, "initial_velocity")
        if v.shape not in ((3,), x.shape):
            raise ValueError(f"initial_velocity must have shape (3,) or {x.shape}, got {v.shape}")
        self.time = real_array(time, "time")
        if self.time.ndim != 1 or len(self.time) < 2 or np.any(np.diff(self.time) <= 0):
            raise ValueError("time must hold at least two increasing times")
        self.walk = MeshWalk(linear)
        self.x, self.v = x, np.broadcast_to(v, x.shape).copy()
        self.tet = self.walk.locate(x)
        if np.any(self.tet < 0):
            bad = np.flatnonzero(self.tet < 0)
            raise ValueError(f"{len(bad)} particle(s) start outside the mesh; the first is {bad[0]} at "
                             f"{x[bad[0]].tolist()}")
        count = len(x)
        self.status = np.full(count, _ACTIVE, dtype=object)
        self.end_time = np.full(count, self.time[-1])
        self.wall_tag = np.full(count, "", dtype=object)
        self.reflections = np.zeros(count, dtype=np.int64)
        self.face_tag, self.face_action = wall_table(self.walk, wall_actions, default_wall_action)

    def active(self):
        return np.flatnonzero(self.status == _ACTIVE)

    def end(self, ids, status, time):
        self.status[ids] = status
        self.end_time[ids] = time

    def meet(self, ids, wall, time):
        """Apply the walls to particles that met them (their velocity is that at the wall). Returns the mask of
        those reflected, whose velocity then points inward."""
        action = self.face_action[wall]
        for name, status in (("escape", "escaped"), ("stop", "stopped")):
            chosen = action == WALLS.index(name)
            self.end(ids[chosen], status, time[chosen])
            self.wall_tag[ids[chosen]] = self.face_tag[wall[chosen]]
        mirror = action == WALLS.index("reflect")
        who, normal = ids[mirror], self.walk.wall_normal[wall[mirror]]
        outward = np.maximum(dot(self.v[who], normal), 0.0)
        self.v[who] -= 2.0 * outward[:, None] * normal
        self.reflections[who] += 1
        return mirror

    def result(self, mesh, position, velocity, resolution, reynolds, change):
        left = self.active()
        self.status[left] = "completed"
        for status, why in (("reflection_limit", f"met walls more than {REFLECTION_LIMIT} times in one step"),
                            ("speed_limit", "passed a tenth of the speed of light, where the solve does not hold,"),
                            ("lost", "could not be followed through the mesh")):
            bad = np.flatnonzero(self.status == status)
            if len(bad):
                warnings.warn(f"{len(bad)} particle(s) {why} and were ended there (status {status!r}); the first is "
                              f"{bad[0]}", RuntimeWarning, stacklevel=4)
        return ParticleTrajectories3DResult(
            mesh, *(readonly_copy(a) for a in (
                self.time, position, velocity, self.status.astype(str), self.end_time, self.wall_tag.astype(str),
                self.reflections, self.tet, resolution, reynolds, change)))


def _per_particle(value, name, count, *, positive):
    refuse_text(name, value)
    out = real_array(value, name)
    if out.shape not in ((), (count,)):
        raise ValueError(f"{name} must be a number or one per particle, shape ({count},), got {out.shape}")
    if positive and np.any(out <= 0):
        raise ValueError(f"{name} must be greater than 0")
    return np.broadcast_to(out, (count,)).copy()


def _half_steps(result, function, given):
    """``result`` with how far its paths move when every step is halved."""
    finer = again(function, given, steps_per_interval=2 * given["steps_per_interval"])
    change = np.linalg.norm(finer.position - result.position, axis=2).max(axis=0)
    first, speed = result.position[0], result.velocity[0]

    def away(run, along):
        """The largest distance from the start, or with ``along`` from the straight flight at the first velocity."""
        flown = np.minimum(run.time[:, None], run.end_time)[..., None] - run.time[0]
        return np.linalg.norm(run.position - first - (flown * speed if along else 0.0), axis=2).max(axis=0)
    covered, bent = (np.maximum(away(result, along), away(finer, along)) for along in (False, True))
    lasted = np.maximum(finer.end_time, result.end_time) - result.time[0]
    later = np.divide(np.abs(finer.end_time - result.end_time), lasted, out=np.zeros(len(change)), where=lasted > 0)
    # a beam flies far and is bent a little; a charge that turns many times leaves its first direction far behind
    report(change, covered, np.minimum(covered, bent), later, "particle", "of the size of its path", "end time",
           "raise steps_per_interval and compare again")
    return replace(result, half_step_change=readonly_copy(change))


def _run(cloud, steps_per_interval, step):
    """Take ``step(ids, start, dt)`` over every interval; the stored positions and velocities."""
    steps = positive_integer(steps_per_interval, "steps_per_interval")
    position = np.empty((len(cloud.time),) + cloud.x.shape)
    velocity = np.empty_like(position)
    position[0], velocity[0] = cloud.x, cloud.v
    for row, (start, stop) in enumerate(zip(cloud.time[:-1], cloud.time[1:]), start=1):
        dt = (stop - start) / steps
        for k in range(steps):
            ids = cloud.active()
            if not len(ids):
                break
            step(ids, start + k * dt, dt)
        position[row], velocity[row] = cloud.x, cloud.v
    return position, velocity


# ---- charged particles -----------------------------------------------------------------------------------

def _drift(cloud, ids, start, length):
    """Move along the velocity for ``length`` seconds from ``start``, meeting walls on the way."""
    left = np.full(len(ids), length)
    clock = np.full(len(ids), float(start))
    for _ in range(REFLECTION_LIMIT + 1):
        move = cloud.v[ids] * left[:, None]
        state, tet, fraction, wall = cloud.walk.advance(cloud.tet[ids], cloud.x[ids], move)
        cloud.x[ids] += fraction[:, None] * move
        cloud.tet[ids] = tet
        clock = clock + fraction * left
        left = (1.0 - fraction) * left
        cloud.end(ids[state == LOST], "lost", clock[state == LOST])
        hit = np.flatnonzero(state == WALL)
        if not len(hit):
            return
        again = hit[cloud.meet(ids[hit], wall[hit], clock[hit])]
        ids, left, clock = ids[again], left[again], clock[again]
        if not len(ids):
            return
    cloud.end(ids, "reflection_limit", clock)


def _cross(a, b):
    return np.stack([a[:, 1] * b[:, 2] - a[:, 2] * b[:, 1], a[:, 2] * b[:, 0] - a[:, 0] * b[:, 2],
                     a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]], axis=1)


def trace_charged_particles_3d(mesh, *, position, initial_velocity, particle_charge, particle_mass, time,
                               electric_field=None, magnetic_flux_density=None, steps_per_interval=1,
                               wall_actions=None, default_wall_action="escape",
                               check_steps=False) -> ParticleTrajectories3DResult:
    """Follow charged particles in given electric and magnetic fields.

    position: (P, 3) starting points in m, inside the mesh. initial_velocity: (3,) or (P, 3) m/s.
    particle_charge (C, signed) and particle_mass (kg): a number or one per particle. time: the output times
    in s, the first being the start; every interval takes steps_per_interval equal steps. electric_field (V/m)
    and magnetic_flux_density (T): see the module; None is zero. wall_actions: {face tag: "escape", "stop" or
    "reflect"}; other exterior faces follow default_wall_action. A starting speed above a tenth of that of
    light raises ValueError; a particle that would pass it on the way is ended there ("speed_limit").
    check_steps: trace once more with every step halved, at three times the cost, give the change as
    half_step_change and warn when it is more than 2 % of the size of the path, or when a particle ends
    earlier or later by more than 2 % of its time: both may end at one place of a wall.
    """
    given = dict(locals())
    cloud = _Cloud(mesh, position, initial_velocity, time, wall_actions, default_wall_action)
    count, walk = len(cloud.x), cloud.walk
    ratio = (_per_particle(particle_charge, "particle_charge", count, positive=False)
             / _per_particle(particle_mass, "particle_mass", count, positive=True))
    span = (cloud.time[0], cloud.time[-1])
    electric, magnetic = (None if value is None else _Field(value, name, walk, cloud.quadratic, span)
                          for name, value in (("electric_field", electric_field),
                                              ("magnetic_flux_density", magnetic_flux_density)))
    fastest = float(np.sqrt(dot(cloud.v, cloud.v).max()))
    if fastest > SPEED_LIMIT:
        told = told_apart(fastest, SPEED_LIMIT)
        raise ValueError(f"a particle starts at {told[0]} m/s, above a tenth of the speed of light "
                         f"({told[1]} m/s): the solve is not relativistic")
    rotation, change = np.zeros(count), np.zeros(count)

    def turn(ids, clock, length):
        """The Boris update of the velocities over ``length`` (P,) s, with the fields where the particles are;
        returns the rotation angles and the velocity changes by the electric field."""
        x, tet, v = cloud.x[ids], cloud.tet[ids], cloud.v[ids]
        half = (0.5 * length * ratio[ids])[:, None]
        kick = 0.0 if electric is None else half * electric.at(walk, tet, x, clock)
        v = v + kick
        angle = np.zeros(len(ids))
        if magnetic is not None:
            t = half * magnetic.at(walk, tet, x, clock)
            size = dot(t, t)
            angle = 2.0 * np.sqrt(size)
            v = v + _cross(v + _cross(v, t), 2.0 * t / (1.0 + size)[:, None])
        cloud.v[ids] = v + kick
        return angle, 0.0 if electric is None else 2.0 * np.sqrt(dot(kick, kick))

    def drift(ids, start, length, reference):
        """Half a drift; a particle that ends at a wall gets its velocity, known at ``reference``, brought to
        the time it arrived. Returns the particles still moving."""
        _drift(cloud, ids, start, length)
        done = ids[np.isin(cloud.status[ids], ("stopped", "escaped"))]
        if len(done):
            turn(done, cloud.end_time[done], cloud.end_time[done] - reference)
        return ids[cloud.status[ids] == _ACTIVE]

    def step(ids, start, dt):
        kept = (cloud.x, cloud.v, cloud.tet, cloud.reflections, cloud.wall_tag)
        before = [array[ids] for array in kept]
        moving = drift(ids, start, 0.5 * dt, start)
        if len(moving):
            middle, count = start + 0.5 * dt, len(moving)
            angle, kicked = turn(moving, np.full(count, middle), np.full(count, dt))
            rotation[moving] = np.maximum(rotation[moving], angle)
            change[moving] = np.maximum(change[moving], kicked)
            drift(moving, middle, 0.5 * dt, start + dt)
        fast = np.sqrt(dot(cloud.v[ids], cloud.v[ids])) > SPEED_LIMIT
        for array, values in zip(kept, before):                    # such a particle keeps its last valid state
            array[ids[fast]] = values[fast]
        cloud.end(ids[fast], "speed_limit", start)

    rows = _run(cloud, steps_per_interval, step)
    result = cloud.result(mesh, *rows, rotation, np.zeros(count), change)
    return _half_steps(result, trace_charged_particles_3d, given) if check_steps else result


# ---- particles with drag -----------------------------------------------------------------------------------

def _phi(h):
    """(1 - e^-h)/h, (1 - the first)/h and (1/2 - the second)/h, the last two by series below h = 1, where the
    differences cancel."""
    with np.errstate(divide="ignore", invalid="ignore"):
        one = np.where(h > 0, -np.expm1(-h) / h, 1.0)
        two = (1.0 - one) / h
        three = (0.5 - two) / h
    series = np.zeros_like(h)
    small = np.minimum(h, 1.0)
    for k in range(22, 2, -1):                                      # sum over j >= 0 of (-h)^j / (j + 3)!
        series = 1.0 - small / (k + 1) * series
    series = series / 6.0
    return one, np.where(h < 1.0, 0.5 - small * series, two), np.where(h < 1.0, series, three)


def _relax(v, first, last, rate, dt):
    """The displacement and final velocity of ``dv/dt = -rate v + b`` over dt, b linear from first to last."""
    h = rate * dt
    one, two, three = (p[:, None] for p in _phi(h))
    s = dt[:, None]
    change = last - first
    return (s * one * v + s * s * (two * first + three * change),
            np.exp(-h)[:, None] * v + s * (one * first + two * change))


def trace_drag_particles_3d(mesh, *, position, initial_velocity, particle_diameter, particle_density,
                            advection_velocity,
                            dynamic_viscosity, mass_density, time, gravitational_acceleration=None,
                            particle_charge=None, electric_field=None, magnetic_flux_density=None,
                            drag_law="schiller_naumann", steps_per_interval=1, wall_actions=None,
                            default_wall_action="escape", check_steps=False) -> ParticleTrajectories3DResult:
    """Follow small spheres in a given flow.

    position, initial_velocity, time, steps_per_interval, wall_actions, default_wall_action and check_steps: as in
    trace_charged_particles_3d. particle_diameter (m) and particle_density (kg/m^3): a number or one per
    particle. advection_velocity (m/s, the fluid's; see the module for its forms), dynamic_viscosity (Pa s) and
    mass_density (kg/m^3) describe the fluid. gravitational_acceleration: (3,) m/s^2, with buoyancy; None is
    zero. particle_charge (C) with electric_field (V/m) adds the electric force. drag_law:
    "schiller_naumann" (for Re <= 1000) or "stokes". A particle lighter than the fluid raises ValueError (its
    added mass is not modelled), and so does a magnetic field.
    """
    given = dict(locals())
    refuse_text("magnetic_flux_density", magnetic_flux_density)
    if magnetic_flux_density is not None:
        raise ValueError("magnetic_flux_density with drag is not supported; use trace_charged_particles_3d "
                         "for charges in vacuum")
    if (particle_charge is None) != (electric_field is None):
        raise ValueError("particle_charge and electric_field go together")
    one_of(drag_law, DRAG_LAWS, "drag_law")
    cloud = _Cloud(mesh, position, initial_velocity, time, wall_actions, default_wall_action)
    count, walk = len(cloud.x), cloud.walk
    diameter = _per_particle(particle_diameter, "particle_diameter", count, positive=True)
    density = _per_particle(particle_density, "particle_density", count, positive=True)
    for name, value in (("dynamic_viscosity", dynamic_viscosity), ("mass_density", mass_density),
                        ("gravitational_acceleration", gravitational_acceleration)):
        refuse_text(name, value)
    viscosity = positive_real(finite_scalar(dynamic_viscosity, "dynamic_viscosity"), "dynamic_viscosity")
    fluid = positive_real(finite_scalar(mass_density, "mass_density"), "mass_density")
    lightest = float(density.min() / fluid)
    if lightest < 1.0:
        raise ValueError(f"particle_density is {lightest:.6g} times mass_density: a particle lighter than the fluid "
                         "needs the added mass, which is not modelled")
    if lightest < DENSITY_RATIO_WARNING:
        warnings.warn(f"particle_density is only {lightest:.3g} times mass_density: the added mass, "
                      f"{50.0 / lightest:.3g} % of the particle's, is not modelled, so accelerations are too large "
                      "(a steady settling speed is not affected)", RuntimeWarning, stacklevel=2)
    force = np.zeros((count, 3))
    if gravitational_acceleration is not None:
        gravity = real_array(gravitational_acceleration, "gravitational_acceleration")
        if gravity.shape != (3,):
            raise ValueError(f"gravitational_acceleration must have shape (3,), got {gravity.shape}")
        force += (1.0 - fluid / density)[:, None] * gravity
    span = (cloud.time[0], cloud.time[-1])
    flow = _Field(advection_velocity, "advection_velocity", walk, cloud.quadratic, span)
    electric = None
    if electric_field is not None:
        electric = _Field(electric_field, "electric_field", walk, cloud.quadratic, span)
        ratio = (_per_particle(particle_charge, "particle_charge", count, positive=False)
                 / (density * np.pi * diameter ** 3 / 6.0))
    base = 18.0 * viscosity / (density * diameter ** 2)
    slip_scale = fluid * diameter / viscosity
    reynolds = np.zeros(count)
    fastest = np.zeros(count)

    def state(ids, tet, x, v, clock):
        """The drag rate, the fluid velocity and the acceleration without drag."""
        u = flow.at(walk, tet, x, clock)
        slip = u - v
        re = slip_scale[ids] * np.sqrt(dot(slip, slip))
        reynolds[ids] = np.maximum(reynolds[ids], re)
        rate = base[ids]
        if drag_law == "schiller_naumann":
            rate = rate * (1.0 + 0.15 * re ** 0.687)
        a = force[ids]
        if electric is not None:
            a = a + ratio[ids, None] * electric.at(walk, tet, x, clock)
        return rate, u, a

    def step(ids, start, dt):
        left = np.full(len(ids), dt)
        clock = np.full(len(ids), float(start))
        for _ in range(REFLECTION_LIMIT + 1):
            x, v, tet = cloud.x[ids], cloud.v[ids], cloud.tet[ids]
            rate0, u0, a0 = state(ids, tet, x, v, clock)
            source = rate0[:, None] * u0 + a0
            move, guess = _relax(v, source, source, rate0, left)
            _, tet1, fraction, _ = walk.advance(tet, x, move)      # stays at the wall when it meets one
            rate1, u1, a1 = state(ids, tet1, x + fraction[:, None] * move, guess, clock + left)
            rate = 0.5 * (rate0 + rate1)
            fastest[ids] = np.maximum(fastest[ids], rate * dt)
            move, last = _relax(v, rate[:, None] * u0 + a0, rate[:, None] * u1 + a1, rate, left)
            met, tet1, fraction, wall = walk.advance(tet, x, move)
            part = fraction[:, None]
            cloud.x[ids] = x + part * move
            cloud.v[ids] = np.where(part < 1.0, v + part * (last - v), last)
            cloud.tet[ids] = tet1
            clock = clock + fraction * left
            left = (1.0 - fraction) * left
            cloud.end(ids[met == LOST], "lost", clock[met == LOST])
            hit = np.flatnonzero(met == WALL)
            if not len(hit):
                return
            again = hit[cloud.meet(ids[hit], wall[hit], clock[hit])]
            ids, left, clock = ids[again], left[again], clock[again]
            if not len(ids):
                return
        cloud.end(ids, "reflection_limit", clock)

    rows = _run(cloud, steps_per_interval, step)
    limit = REYNOLDS_LIMIT[drag_law]
    if reynolds.max() > limit:
        told = told_apart(reynolds.max(), limit, spec=(".4g", ".6g"))
        warnings.warn(f"the particle Reynolds number reached {told[0]}, above {told[1]}, where the "
                      f"{drag_law!r} drag law holds", RuntimeWarning, stacklevel=2)
    result = cloud.result(mesh, *rows, 1.0 / fastest, reynolds, np.zeros(count))
    return _half_steps(result, trace_drag_particles_3d, given) if check_steps else result
