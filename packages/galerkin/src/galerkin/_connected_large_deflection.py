# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Package-private: ``large_deflection``'s estimate for ``structural_connections3d`` results on linear tetrahedra.

The expansion is that of ``estimate_large_deflection`` with what connections add. The faces of a rigid link turn as a rigid
body: at a rotation t about its point an offset r moves by t x r and, to second order, by t x (t x r)/2. Left out, the turn
would count as a stretching of the faces. The same term moves a spring's position and the point of a distributing link.
Springs stay linear and keep their directions, as in the linear solve. Bolts are locked while the loads act, and the stress
they were tightened to stiffens or softens the body.
"""
import copy

import numpy as np

from . import structural_connections3d
from ._connections3d import Point
from .large_deflection import (LEAST_DEFLECTION, NEGLIGIBLE, UNKNOWNS, LargeDeflection, amplitude, cell_gradients, cell_moduli,
                               mean_thickness)

#: an energy below this part of that of a strain of largest displacement over size is rounding
ROUNDING = 1e-16
#: the change by the bolts' stress is solved to this part of itself, in at most so many rounds
ROUND_ENOUGH, MOST_ROUNDS = 1e-3, 40


def _second(turn, offset):
    """The second-order displacement at ``offset`` of a rotation ``turn`` (rad)."""
    return np.cross(turn, np.cross(turn, offset))/2


class _State:
    """A solution, or the difference of two: nodal displacement, strain and the motions of the links' points and springs."""

    def __init__(self, solved, before=None):
        self.u = np.asarray(solved.displacement, dtype=float)
        self.applied = np.asarray(solved.applied_force, dtype=float)
        self.points = {name: (np.asarray(p.displacement), np.asarray(p.rotation), np.asarray(p.applied_force))
                       for name, p in solved.points.items()}
        self.moments = {name: np.asarray(p.applied_moment) for name, p in solved.points.items()}
        if before is not None:
            self.u = self.u - before.u
            self.applied = self.applied - before.applied
            self.points = {name: tuple(a - b for a, b in zip(p, before.points[name])) for name, p in self.points.items()}
            self.moments = {name: m - before.moments[name] for name, m in self.moments.items()}

    def loads(self):
        """(displacement, rotation, force, moment) of every point."""
        return [(u, t, f, self.moments[name]) for name, (u, t, f) in self.points.items()]

    def plus(self, change, system, points):
        """The state with the ``change`` (a vector of the ``system``) added to its motion, under the same loads."""
        out = copy.copy(self)
        out.u = self.u + change[:system.nodal].reshape(-1, 3)
        out.points = {}
        for name, (u, turn, force) in self.points.items():
            point = system.points[system.index[name]]
            motion = point.to_internal() @ (system.motion(point) @ change)
            out.points[name] = (u + motion[:3], turn + motion[3:]/point.size, force)
        return out


def _stiffened(system, points, state, internal, tension, slope, stiffness, before, springs, arm, spring_position):
    """The change of the motion ``state`` by the stress of the tightened body, ``tension`` (T, 3, 3): of (K + K_s) (u + d) = K u the d, by
    conjugate gradients with the factors of K, a vector of the ``system``. None when K + K_s is not positive."""
    ties = internal(tension)                                       # what the tightened body pulls its nodes with
    turning = []                                                   # (point, arms, forces): the work force . t x (t x arm)/2 of each link
    for point in points.values():
        arms, forces = [], []
        if not point.distributing:
            arms.append(system.mesh.nodes[point.nodes] - point.position)
            forces.append(ties[point.nodes])
        for name, spring in springs.items():
            for end, sign in ((spring.first, 1.0), (spring.second, -1.0)):
                if end == point.name:
                    arms.append(arm(end, spring_position(spring))[None])
                    forces.append(sign*(spring.axes.T @ (stiffness[name]*before[name])[:3])[None])
        if arms:
            r, f = np.concatenate(arms), np.concatenate(forces)
            mixed = r.T @ f
            turning.append((system.motion(system.points[system.index[point.name]]), (mixed + mixed.T)/2 - np.trace(mixed)*np.eye(3), point.size))

    def geometric(e):
        out = np.zeros(system.size)
        out[:system.nodal] = internal(np.einsum("tik,tij->tkj", slope(e[:system.nodal].reshape(-1, 3)), tension)).ravel()
        for motion, matrix, size in turning:
            out += motion.T @ np.concatenate((np.zeros(3), matrix @ (motion @ e)[3:]/size**2))
        return out
    transform = system.transform
    scale = np.ldexp(1.0, -np.frexp(np.sqrt((transform.T @ system.operator @ transform).diagonal()))[1])
    solve = lambda r: scale*system.solver.solve(scale*r)           # noqa: E731
    start = np.zeros(system.size)
    start[:system.nodal] = state.u.ravel()
    for point in system.rigid:
        u, turn, _ = state.points[point.name]
        start[point.start:point.start + 6] = np.linalg.solve(point.to_internal(), np.concatenate((u, turn*point.size)))
    rest = -(transform.T @ geometric(start))
    y, z = np.zeros(transform.shape[1]), solve(rest)
    way, product = z, rest @ z
    first = product
    for _ in range(MOST_ROUNDS):
        if not product > ROUND_ENOUGH**2*first:
            break
        full = transform @ way
        applied = transform.T @ (system.operator @ full + geometric(full))
        curve = way @ applied
        if not curve > 0:
            return None
        y = y + product/curve*way
        rest = rest - product/curve*applied
        z = solve(rest)
        way, product = z + (rest @ z)/product*way, rest @ z
    return transform @ y


def connected_large_deflection(mesh, solved, *, tightened=None, loads=None, tightening=False, youngs_modulus, poisson_ratio, prescribed_displacement=None,
                               links=None, prescribed_points=None, springs=None, bolt_faces=None):
    """The ``LargeDeflection`` of a ``solve_connected_elasticity_3d`` result on a ``Mesh3D``, from one more linear solve.

    A model with bolts has two parts: ``tightened``, the result without its loads, or ``loads``, the result of its loads on
    bolts locked at zero, tells them apart. What the loads add to the tightened body is judged, with the bolts locked, or with
    ``tightening`` the tightening, by bolts that keep their force. The other arguments are the solver's, all held values at
    zero; ``bolt_faces`` names the two face tags of each pretension section. Isotropic materials."""
    x, cells = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.tets, dtype=np.int64)
    if cells.shape[1] != 4:
        raise ValueError("the estimate takes linear tetrahedra")
    if loads is not None:
        state = _State(loads)
        base = _State(solved, state)
    else:
        base = None if tightened is None else _State(tightened)
        state = _State(solved, None if tightening else base)
    if tightening:
        state, base = state if base is None else base, None
    links, springs = dict(links or {}), dict(springs or {})
    points = {name: Point(mesh, name, link, isinstance(link, structural_connections3d.DistributingLink))
              for name, link in links.items()}
    gradients, volume = cell_gradients(x, cells)
    volume = volume/6
    shear, lame = cell_moduli(mesh, youngs_modulus, poisson_ratio, None, len(cells))

    def slope(u):
        return np.einsum("tai,taj->tij", gradients[:, 1:], u[cells[:, 1:]] - u[cells[:, :1]])

    def strain(u):
        g = slope(u)
        return (g + g.swapaxes(1, 2))/2

    def stress(e):
        out = 2*shear[:, None, None]*e
        out[:, range(3), range(3)] += (lame*np.trace(e, axis1=1, axis2=2))[:, None]
        return out

    def spring_position(spring):
        if spring.position is not None:
            return spring.position
        first = points[spring.first].position
        return first if spring.second is None else (first + points[spring.second].position)/2

    def arm(name, position):
        """From where a link's faces turn about, to ``position``."""
        point = points[name]
        return position - (point.centroid if point.distributing else point.position)

    def stretch(spring, of):
        """The six relative motions of a spring's ends in its axes. ``of(name, position)``: displacement and rotation there."""
        position = spring_position(spring)
        motion = np.concatenate(of(spring.first, position))
        if spring.second is not None:
            motion = motion - np.concatenate(of(spring.second, position))
        return np.concatenate((spring.axes @ motion[:3], spring.axes @ motion[3:]))

    def stretches(kept):
        def of(name, position):
            u, turn, _ = kept.points[name]
            return u + np.cross(turn, position - points[name].position), turn
        return {name: stretch(s, of) for name, s in springs.items()}
    stiffness = {name: np.concatenate((s.translational_spring_stiffness, s.rotational_spring_stiffness)) for name, s in springs.items()}

    def second_order(kept):
        """What the motion ``kept`` gives to second order: the strain, the springs' motions, and the work of its loads."""
        # the second-order motion that the links force on their faces, and that of the points that follow theirs
        forced, work = np.zeros_like(x), 0.0
        for name, point in points.items():
            if point.distributing:
                work += float(kept.points[name][2] @ _second(kept.points[name][1], arm(name, point.position)))
            else:
                forced[point.nodes] = _second(kept.points[name][1], x[point.nodes] - point.position)
        own = slope(kept.u)
        extra = {name: stretch(s, lambda end, position: (_second(kept.points[end][1], arm(end, position)), np.zeros(3)))
                 for name, s in springs.items()}
        return np.einsum("tik,tjk->tij", own, own)/2 + strain(forced), extra, work + float(np.sum(kept.applied*forced))

    def energy(a, b, c, d):
        """Twice the energy of the strains ``a`` and ``b`` and the spring motions ``c`` and ``d`` together."""
        return float(np.sum(volume*np.einsum("tij,tij->t", stress(a), b))) + sum(
            float(np.sum(stiffness[k]*c[k]*d[k])) for k in springs)

    one, first = strain(state.u), stretches(state)
    two, extra, work = second_order(state)
    whole = energy(one, one, first, first)
    # a body that only moves has the rounding of its displacement for strain
    moving = np.sum(volume*(lame + 2*shear))*(np.linalg.norm(state.u, axis=1).max()/np.ptp(x, axis=0).max())**2
    if not whole > ROUNDING*moving:
        return LargeDeflection(1.0, False)
    cubic = (energy(one, two, first, extra) - work)/whole
    held = 0.0
    if base is not None:                       # a bolt pulls and its neighbours are pushed: the parts are added without their signs
        before = stretches(base)
        held = (float(np.sum(volume*np.abs(np.einsum("tij,tij->t", stress(strain(base.u)), two))))
                + sum(float(np.sum(np.abs(stiffness[k]*before[k]*extra[k]))) for k in springs))/whole
    linear = 3*abs(cubic) + 2*held
    if linear < NEGLIGIBLE and (linear + 2*(energy(two, two, extra, extra)/whole + cubic**2) < NEGLIGIBLE
                                or np.linalg.norm(state.u, axis=1).max() < LEAST_DEFLECTION*mean_thickness(x, cells)):
        return LargeDeflection(1.0, False)
    if x.size > UNKNOWNS:
        return LargeDeflection(None, False)
    cut = structural_connections3d.PretensionSection
    sections = {name: cut(tags, axial_force=0.0) if tightening else cut(tags, adjustment=0.0) for name, tags in (bolt_faces or {}).items()}
    try:
        system, _ = structural_connections3d.connected_system(
            mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, prescribed_displacement=prescribed_displacement,
            links=links or None, prescribed_points=prescribed_points, springs=springs or None,
            pretension_sections=sections or None, bonded_interfaces=None)

        def internal(tensor):
            nodal = np.zeros_like(x)
            np.add.at(nodal, cells, np.einsum("tij,taj,t->tai", tensor, gradients, volume))
            return nodal

        def relaxed(two, extra):
            """What is left of a second-order strain when the body gives way to it."""
            load = np.zeros(system.size)
            load[:system.nodal] = -internal(stress(two)).ravel()
            for (name, _), (motion, k, _) in zip(system.spring_records, system.springs):
                load -= motion.T @ (k*extra[name])
            moved = system.tie @ system.solve(load)
            return two + strain(moved[:system.nodal].reshape(-1, 3)), {
                name: extra[name] + motion @ moved for (name, _), (motion, _, _) in zip(system.spring_records, system.springs)}
        left, rest = relaxed(two, extra)
        if 2*held < NEGLIGIBLE:
            return LargeDeflection(amplitude(cubic, energy(left, left, rest, rest)/whole + cubic**2), True)
        change = _stiffened(system, points, state, internal, stress(strain(base.u)), slope, stiffness, before, springs, arm, spring_position)
        if change is None:                                       # the tightened body buckles under the loads, or nearly
            return LargeDeflection(np.inf, True)
        stiff = state.plus(change, system, points)
        one, first = strain(stiff.u), stretches(stiff)
        two, extra, work = second_order(stiff)
        whole = float(np.sum(stiff.applied*stiff.u)) + sum(float(f @ u + m @ t) for u, t, f, m in stiff.loads())
        cubic = (energy(one, two, first, extra) - work)/whole
        left, rest = relaxed(two, extra)
        share = amplitude(cubic, energy(left, left, rest, rest)/whole + cubic**2)
    except ValueError:                                           # the refinement of an ill-conditioned model did not settle
        return LargeDeflection(None, True)
    if not np.isfinite(share):
        return LargeDeflection(np.inf, True)
    # the parts change by different shares, one held straight and its neighbour bent: the largest change counts
    away = share*stiff.u - state.u
    at = int(np.argmax(np.linalg.norm(away, axis=1)))
    size = float(np.linalg.norm(away[at])/np.linalg.norm(state.u, axis=1).max())
    return LargeDeflection(max(1 + (size if away[at] @ state.u[at] >= 0 else -size), 0.0), True)
