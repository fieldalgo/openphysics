# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Rigid motions of a conducting fluid that neither a held velocity nor an induced current resists (package-private).

A rigid motion w has no viscous stress. In a magnetic field it is resisted only by the current that it drives, whose power
is the least int |J|^2/sigma over all potentials, the walls' power included. It is zero where a potential that the
electrodes and walls allow balances w x B everywhere: motion along a uniform field, or across one between insulating
walls. Short-circuited electrodes hold the second. The solver's own matrices give the power for the few motions that the
velocity conditions leave, so a flow without such a motion costs nothing here.
"""
import numpy as np
from scipy.sparse.linalg import splu

#: power of the current over that of the part of w x B that is not linear in the elements, below which the mesh made it
UNRESOLVED = 1e-3
#: power of the current over the size of the viscous and Lorentz terms of w, below which the solve loses it in their rounding
LOST = 1e-13


def _left(points, axes, d):
    """(motions, k) an orthonormal basis of the rigid motions, d translations then the rotations, that vanish in the
    components ``axes`` (K,) at ``points`` (K, d)."""
    rows = _components(points)[np.arange(len(points)), axes]
    if not len(rows):
        return np.eye(d*(d+1)//2)
    _, values, right = np.linalg.svd(rows, full_matrices=True)
    return right[int(np.sum(values > 1e-9*max(values[0], np.finfo(float).tiny))):].T


def _components(x):
    """(N, d, motions) the velocity of each rigid motion at ``x`` (N, d)."""
    n, d = x.shape
    out = np.zeros((n, d, d*(d+1)//2))
    out[:, range(d), range(d)] = 1.0
    for k, (a, b) in enumerate(((0, 1), (1, 2), (2, 0))[:1 if d == 2 else 3]):                 # turns a to b
        out[:, a, d+k], out[:, b, d+k] = -x[:, b], x[:, a]
    return out


def _currents(electric, motions):
    """(rows, k) the currents that ``motions`` (unknowns, k) drive with every electrode at 0 V and no other source, each row
    scaled so that the sum of its squares is a power, and the (k, k) power of the part of w x B that is not linear in the
    elements. Forming the power's own matrix first would leave rounding of its largest entry on the smallest motion."""
    k, local = motions.shape[1], motions[electric.dofs]
    if electric.trace_size == 1:                                                    # a current out of the plane
        emf, e = np.einsum("tqi,tik->tqk", electric.emf, local), np.zeros(k)
        if electric.index[0] >= 0:
            e = -np.einsum("tq,tqk->k", electric.weights, emf)/electric.tt.toarray()[0, 0]
        rows = np.sqrt(electric.weights)[..., None]*(emf+e)
        return np.concatenate([rows.reshape(-1, k), np.sqrt(electric.wall)*e[None]]), np.zeros((k, k))
    reduce = electric.reduction()
    solve = splu((reduce.T@electric.tt@reduce).tocsc()).solve
    right = -(reduce.T@(electric.tu@motions))
    found = solve(right)
    for _ in range(2):
        found += solve(right-reduce.T@(electric.tt@(reduce@found)))
    traces = reduce@found
    trace = np.column_stack([electric.physical(traces[:, i]) for i in range(k)])[electric.trace_dofs]
    current = np.einsum("tij,tjk->tik", electric.response,
                        np.einsum("tij,tjk->tik", electric.emf, local)-np.einsum("tij,tjk->tik", electric.jump, trace))
    rows = [np.einsum("tji,tjk->tik", np.linalg.cholesky(electric.mass), current).reshape(-1, k)]
    if electric.surface is not None:
        rows.append(np.column_stack([electric.wall_drops(traces[:, i]) for i in range(k)]))
    return np.concatenate(rows), electric.unbalanced(local)


def _unopposed(currents, unbalanced, size):
    """(m, k) the motions that nothing resists: each is judged by itself, in directions whose currents do not mix."""
    _, values, directions = np.linalg.svd(currents, full_matrices=False)
    return directions[[p*p <= max(UNRESOLVED*float(v@unbalanced@v), LOST*float(abs(v)@size@abs(v)))
                       for p, v in zip(values, directions)]]


def _direction(vector, names):
    vector = vector/vector[np.argmax(abs(vector))]
    if np.sum(abs(vector) > 1e-6) == 1:
        return names[int(np.argmax(abs(vector)))]
    return f"({', '.join(f'{round(float(v), 3)+0.0:g}' for v in vector)})"


def _words(motion, d):
    """What the motion is, for a message."""
    names, along, turn = "xyz"[:d], motion[:d], motion[d:]
    if np.linalg.norm(turn) > 1e-6*np.linalg.norm(motion):
        axis = np.roll(turn, -1) if d == 3 else np.array([0.0, 0.0, 1.0])                         # they turn about z, x, y
        return "a rotation about "+_direction(axis, "xyz")
    return "a uniform velocity along "+_direction(along, names)


def refuse_unopposed_motion(flow, electric, coordinates, dofs):
    """ValueError when a rigid motion that the held velocities leave drives no current either: a steady flow is then not
    unique. ``coordinates`` (N, d) are the places of the velocity nodes, ``dofs`` (N, d) their unknowns in ``flow``. Returns whether
    a rigid motion is left that a current alone resists."""
    held = np.ones(len(flow.values), dtype=bool)
    held[flow.free] = False
    d = coordinates.shape[1]
    x = coordinates-coordinates.mean(axis=0)
    x = x/np.max(np.abs(x))
    node, axis = np.nonzero(held[dofs])
    left = _left(x[node], axis, d)
    if not left.shape[1]:
        return False
    motions = np.zeros((len(flow.values), left.shape[1]))
    motions[dofs.ravel()] = (_components(x)@left).reshape(-1, left.shape[1])
    motions[held] = 0.0                                                                          # exactly
    size = abs(motions).T@(abs(flow.viscous)@abs(motions)+abs(electric.uu)@abs(motions))
    free = _unopposed(*_currents(electric, motions), size)
    if not len(free):
        return True
    free = free@left.T
    # axes read better than any other basis of the same motions
    basis, words = free, []
    for motion in np.eye(basis.shape[1]):
        if np.linalg.norm(motion-basis.T@(basis@motion)) < 1e-6:
            words.append(_words(motion, d))
    if len(words) < len(basis):
        words = [_words(motion, d) for motion in basis]
    raise ValueError(
        f"nothing holds {' or '.join(words)} of the fluid: the velocity conditions leave it free, it has no viscous stress, "
        "and the current that it drives in the magnetic field is zero or too small to hold it, so the steady flow is not "
        "unique. Hold it somewhere with prescribed_velocity (a wall, an inflow or a symmetry plane); a traction does not "
        "hold a velocity, and between insulating walls a magnetic field does not either")
