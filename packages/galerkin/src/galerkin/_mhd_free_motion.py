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

#: power of the current over that of w x B without any potential, below which it is rounding (both are squares)
ROUNDING = 1e-20
#: power of the current over that of the part of w x B that is not linear in the elements, below which the mesh made it
UNRESOLVED = 1e-3
#: power of the current over the size of the viscous terms of w, below which these lose it in their rounding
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


def _spanwise(electric, motions):
    """As ``_powers``, for a current out of the plane."""
    emf = np.einsum("tqi,tik->tqk", electric.emf, motions[electric.dofs])
    e = np.zeros(motions.shape[1])
    if electric.index[0] >= 0:
        e = -np.einsum("tq,tqk->k", electric.weights, emf)/electric.tt.toarray()[0, 0]
    drive = emf+e
    power = np.einsum("tq,tqi,tqj->ij", electric.weights, drive, drive)+electric.wall*np.outer(e, e)
    return power, np.zeros_like(power), np.einsum("tq,tqi,tqj->ij", electric.weights, emf, emf)


def _powers(electric, motions):
    """(k, k) powers for ``motions`` (unknowns, k) with every electrode at 0 V and no other source: of the current they
    drive, of the part of w x B that is not linear in the elements, and of w x B itself."""
    if electric.trace_size == 1:
        return _spanwise(electric, motions)
    reduce, k = electric.reduction(), motions.shape[1]
    solve = splu((reduce.T@electric.tt@reduce).tocsc()).solve
    right = -(reduce.T@(electric.tu@motions))
    found = solve(right)
    for _ in range(2):
        found += solve(right-reduce.T@(electric.tt@(reduce@found)))
    traces = reduce@found
    local = motions[electric.dofs]
    trace = np.column_stack([electric.physical(traces[:, i]) for i in range(k)])[electric.trace_dofs]
    current = np.einsum("tij,tjk->tik", electric.response,
                        np.einsum("tij,tjk->tik", electric.emf, local)-np.einsum("tij,tjk->tik", electric.jump, trace))
    power = np.einsum("tia,tij,tjb->ab", current, electric.mass, current, optimize=True)
    for a in range(k):
        for b in range(k):
            power[a, b] += (electric.wall_joule(traces[:, a]+traces[:, b])
                            - electric.wall_joule(traces[:, a]-traces[:, b]))/4
    return (power, *electric.unbalanced(local))


def _unopposed(power, unbalanced, whole, viscous):
    """(m, k) the motions that nothing resists, from the least resisted on: each is judged by itself."""
    _, order = np.linalg.eigh((power+power.T)/2)
    limit = max(float(np.trace(whole)), np.finfo(float).tiny)
    least = [max(ROUNDING*limit, UNRESOLVED*float(v@unbalanced@v), LOST*float(v@viscous@v)) for v in order.T]
    return np.array([v for v, bound in zip(order.T, least) if float(v@power@v) <= bound]).reshape(-1, len(power))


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
    unique. ``coordinates`` (N, d) are the places of the velocity nodes, ``dofs`` (N, d) their unknowns in ``flow``."""
    held = np.ones(len(flow.values), dtype=bool)
    held[flow.free] = False
    d = coordinates.shape[1]
    x = coordinates-coordinates.mean(axis=0)
    x = x/np.max(np.abs(x))
    node, axis = np.nonzero(held[dofs])
    left = _left(x[node], axis, d)
    if not left.shape[1]:
        return
    motions = np.zeros((len(flow.values), left.shape[1]))
    motions[dofs.ravel()] = (_components(x)@left).reshape(-1, left.shape[1])
    motions[held] = 0.0                                                                          # exactly
    power, unbalanced, whole = _powers(electric, motions)
    viscous = abs(motions).T@(abs(flow.viscous)@abs(motions))
    free = _unopposed(power, unbalanced, whole, viscous)
    if not len(free):
        return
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
