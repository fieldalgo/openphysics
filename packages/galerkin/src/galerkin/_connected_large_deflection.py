# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Package-private: ``large_deflection``'s estimate for ``structural_connections3d`` results on linear tetrahedra.

The expansion is that of ``estimate_large_deflection`` with what connections add. The faces of a rigid link turn as a rigid
body: at a rotation t about its point an offset r moves by t x r and, to second order, by t x (t x r)/2. Left out, the turn
would count as a stretching of the faces. The same term moves a spring's position and the point of a distributing link.
Springs stay linear and keep their directions, as in the linear solve. Bolts are locked while the loads act, and the stress
they were tightened to stiffens or softens the body.
"""
import numpy as np

from . import structural_connections3d
from ._connections3d import Point
from .large_deflection import (LEAST_DEFLECTION, NEGLIGIBLE, UNKNOWNS, LargeDeflection, amplitude, cell_gradients, cell_moduli,
                               mean_thickness)

#: an energy below this part of that of a strain of largest displacement over size is rounding
ROUNDING = 1e-16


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
        if before is not None:
            self.u = self.u - before.u
            self.applied = self.applied - before.applied
            self.points = {name: tuple(a - b for a, b in zip(p, before.points[name])) for name, p in self.points.items()}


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

    def turned(name, position):
        """What the second-order motion of a point adds at ``position``."""
        point = points[name]
        return _second(state.points[name][1], position - (point.centroid if point.distributing else point.position))

    # the second-order motion that the links force on their faces, and that of the points that follow theirs
    forced = np.zeros_like(x)
    work = 0.0
    for name, point in points.items():
        if point.distributing:
            work += float(state.points[name][2] @ turned(name, point.position))
        else:
            forced[point.nodes] = _second(state.points[name][1], x[point.nodes] - point.position)
    work += float(np.sum(state.applied*forced))

    def spring_position(spring):
        if spring.position is not None:
            return spring.position
        first = points[spring.first].position
        return first if spring.second is None else (first + points[spring.second].position)/2

    def stretch(spring, of):
        """The six relative motions of a spring's ends in its axes. ``of(name, position)``: displacement and rotation there."""
        position = spring_position(spring)
        motion = np.concatenate(of(spring.first, position))
        if spring.second is not None:
            motion = motion - np.concatenate(of(spring.second, position))
        return np.concatenate((spring.axes @ motion[:3], spring.axes @ motion[3:]))

    def carried(kept):
        def of(name, position):
            u, turn, _ = kept.points[name]
            return u + np.cross(turn, position - points[name].position), turn
        return of
    stiffness = {name: np.concatenate((s.translational_spring_stiffness, s.rotational_spring_stiffness)) for name, s in springs.items()}
    first = {name: stretch(s, carried(state)) for name, s in springs.items()}
    extra = {name: stretch(s, lambda end, position: (turned(end, position), np.zeros(3))) for name, s in springs.items()}

    def energy(a, b, c=None, d=None):
        """Twice the energy of the strains ``a`` and ``b`` and the spring motions ``c`` and ``d`` together."""
        body = float(np.sum(volume*np.einsum("tij,tij->t", stress(a), b)))
        return body + (0.0 if c is None else sum(float(np.sum(stiffness[k]*c[k]*d[k])) for k in springs))

    one, own = strain(state.u), slope(state.u)
    two = np.einsum("tik,tjk->tij", own, own)/2 + strain(forced)
    whole = energy(one, one, first, first)
    # a body that only moves has the rounding of its displacement for strain
    moving = np.sum(volume*(lame + 2*shear))*(np.linalg.norm(state.u, axis=1).max()/np.ptp(x, axis=0).max())**2
    if not whole > ROUNDING*moving:
        return LargeDeflection(1.0, False)
    cubic = (energy(one, two, first, extra) - work)/whole
    held = 0.0
    if base is not None:
        held = energy(strain(base.u), two, {name: stretch(s, carried(base)) for name, s in springs.items()}, extra)/whole
    linear = 3*abs(cubic) + 2*abs(held)
    if linear < NEGLIGIBLE and (linear + 2*(energy(two, two, extra, extra)/whole + cubic**2) < NEGLIGIBLE
                                or np.linalg.norm(state.u, axis=1).max() < LEAST_DEFLECTION*mean_thickness(x, cells)):
        return LargeDeflection(1.0, False)
    if x.size > UNKNOWNS:
        return LargeDeflection(None, False)
    cut = structural_connections3d.PretensionSection
    sections = {name: cut(tags, axial_force=0.0) if base is None else cut(tags, adjustment=0.0) for name, tags in (bolt_faces or {}).items()}
    try:
        system, _ = structural_connections3d.connected_system(
            mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, prescribed_displacement=prescribed_displacement,
            links=links or None, prescribed_points=prescribed_points, springs=springs or None,
            pretension_sections=sections or None, bonded_interfaces=None)
        load = np.zeros(system.size)
        nodal = np.zeros_like(x)
        np.add.at(nodal, cells, -np.einsum("tij,taj,t->tai", stress(two), gradients, volume))
        load[:system.nodal] = nodal.ravel()
        for (name, _), (motion, k, _) in zip(system.spring_records, system.springs):
            load -= motion.T @ (k*extra[name])
        moved = system.tie @ system.solve(load)
        left = two + strain(moved[:system.nodal].reshape(-1, 3))
        rest = {name: extra[name] + motion @ moved for (name, _), (motion, _, _) in zip(system.spring_records, system.springs)}
    except ValueError:                                           # the refinement of an ill-conditioned model did not settle
        return LargeDeflection(None, True)
    return LargeDeflection(amplitude(cubic, energy(left, left, rest, rest)/whole + cubic**2, 1 + 2*held), True)
