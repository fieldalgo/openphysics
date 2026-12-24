# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""How far the linear frame solve is from equilibrium on the deformed frame (package-private).

``linear_is_enough(result)`` is a cheap test on a finished ``galerkin.frame3d`` static solve: small rotations, little
work of the axial forces on the rotations, no member near buckling, or else a change of at most a per cent when the
axial forces' stiffness is added once. ``second_order(result)`` solves
the frame again with equilibrium on the deformed members (a co-rotational element: the member's linear stiffness in
a frame that follows its chord, large rotations, small strains; dead loads) and compares the two. It is an estimate
of the error of the linear answer, not a nonlinear solver: the material stays linear, torsional buckling (the axial
force's moment on the twist) and warping are left out, and it follows one load step path without continuation.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp

#: the axial unknowns of a member's twelve
AXIAL = np.array([0, 6])

#: rad: below it the change of geometry of a member that is free to shorten changes its deflection by about 1 % or less
ROTATION = 0.12
#: work of the axial forces on the rotations, as a fraction of twice the bending, shear and torsion energy
AXIAL_WORK = 0.01
#: the frame is tested for stability under this many times its axial forces and its bending and twisting moments
LOAD_MARGIN, MOMENT_MARGIN = 20.0, 2.0
#: |N| L²/(E I) and M L/sqrt(E I G J) of one element above which its own buckling is not left to that test
MEMBER_FORCE, MEMBER_MOMENT = 2.0, 1.5
#: |N| L²/(E I) of a member below which its axial force changes its own deflection by about 2 % or less
MEMBER_TENSION = 0.2
#: change of the largest displacement by the axial forces, solved for once with their stiffness, that is let pass
AXIAL_CHANGE = 0.01
#: what a member's largest moment lacks below which its stress is not worked out
MOMENT_CHANGE = 0.01
#: a deflection of the frame or of a member below this fraction of the largest displacement is not judged; the bow of a
#: member between its ends, which its other displacements may hide, below the second
ACROSS, BOW = 1e-3, 1e-2
#: nor one that stays, on the deformed frame too, below this fraction of the member's own length, unless it is the
#: frame's largest: far below what a building is allowed, so that being off changes no decision (a value chosen after
#: ordinary buildings were seen to warn at a fifth of it)
SMALL = 1e-3
#: a member pushed by more than this share of its own buckling load, pi² E I/L², is judged however small its deflection
#: (chosen after a review)
PUSHED = 0.3
#: the loads are near the buckling load from this share of it
NEAR = 0.9
STATIONS = 5
#: the residual, relative to the matrix and the solution, that a solve without pivoting may leave
RESIDUAL = 1e-12
STEPS = (1, 5, 25)
ITERATIONS = 40
LARGE = 10_000                                   # unknowns
TOLERANCE = 1e-7


# ---------------------------------------------------------------------------------------------- the cheap test

def linear_is_enough(result, groups=None):
    """False when a linear static result says that second-order effects on the displacements may reach a few per cent, in
    the frame or in one of its members; else "all" when that holds for the members' moments too, and "displacements" when
    ``moments`` has to look at them. ``groups``: the member that each element is a part of (by default each its own)."""
    state = result.solve_state
    model, free = state.model, state.free
    length = np.array(model.lengths)
    props = model.props
    rotation, position = result.station_rotation, result.position
    if position.shape[1] < STATIONS:             # too few to integrate along a member
        return False
    beam = np.array([p.beam for p in props])
    frames = np.array(model.frames)
    local = np.einsum("mij,msj->msi", frames, rotation)
    start, end = np.array([m.start for m in model.members]), np.array([m.end for m in model.members])
    chord = np.einsum("mij,mj->mi", frames, result.displacement[end] - result.displacement[start]) / length[:, None]
    square = np.where(beam[:, None], local[:, :, 1] ** 2 + local[:, :, 2] ** 2,
                      (chord[:, 1] ** 2 + chord[:, 2] ** 2)[:, None])
    largest = max(float(np.sqrt(square.max())), float(np.linalg.norm(rotation, axis=2).max()))
    if largest == 0.0 and not np.any(result.normal_force < 0):
        return "all"
    if largest > ROTATION:
        return False
    width = np.diff(position, axis=1)

    def along(values):
        return ((values[:, 1:] + values[:, :-1]) / 2.0 * width).sum(1)

    ea = np.array([p.ea for p in props])
    square = along(square)
    # the members are longer by half the square of the slope; what the supports do not let them pull in is a tension
    f, tension = np.zeros(model.size), ea * square / (2.0 * length)
    if model.private:
        for i in np.flatnonzero(square > 0):
            fl = np.zeros(12)
            fl[AXIAL] = tension[i] * np.array([1.0, -1.0])
            model.add_global(f, i, fl)
    else:
        np.add.at(f, model.dof[start, :3], tension[:, None] * frames[:, 0])
        np.add.at(f, model.dof[end, :3], -tension[:, None] * frames[:, 0])
    pull = np.zeros(model.size)
    if state.solve is not None:
        pull[free] = state.solve(f[free])
    stretch = _ends(model, pull)[:, AXIAL] @ (-1.0, 1.0)
    second = ea * (stretch + square / 2.0) / length
    energy = max(2.0 * float(result.strain_energy) - float((along(result.normal_force ** 2) / ea)[beam].sum()), 0.0)
    if float(np.abs(second) @ square) > AXIAL_WORK * energy:
        return False
    groups = _groups(groups, len(props))
    axial, most = result.normal_force.mean(1), np.abs(result.normal_force).max(1)
    ei = np.array([min(p.ei) if p.beam else np.inf for p in props])
    if np.any(-result.normal_force.min(1) * length ** 2 > MEMBER_FORCE * ei):
        return False
    # bending about the stronger axis, which can tip a member over sideways
    strong = np.array([-1 if not p.beam or abs(p.ei[0] - p.ei[1]) < 0.05 * max(p.ei) else int(p.ei[1] > p.ei[0])
                       for p in props])
    tipping = np.where(strong < 0, 0.0, np.abs(result.bending_moment).max(1)[np.arange(len(props)), strong])
    resisted = np.array([np.sqrt(min(p.ei) * p.gj) if p.beam else np.inf for p in props])
    if np.any(tipping * length > MEMBER_MOMENT * resisted):
        return False
    forces = _end_forces(state)
    stiffness = state.stiffness[free][:, free]

    def pushed(force, moment):
        return stiffness + _geometric(model, force * axial, moment * forces)[free][:, free]

    reach = np.bincount(groups, length)[groups]
    if float(most @ square) <= AXIAL_WORK * energy and np.all(most * reach ** 2 <= MEMBER_TENSION * ei) \
            and (not np.any(result.normal_force < 0) and not np.any(tipping)
                 or _positive_definite(pushed(LOAD_MARGIN, MOMENT_MARGIN))):
        return "all"
    # otherwise the forces of this answer, taken as they are, decide: one solve with their stiffness
    if model.private or np.any(state.value):     # released ends and moved supports are left to the full solve
        return False
    if not _positive_definite(pushed(2.0, MOMENT_MARGIN)):
        return False
    push = pushed(1.0, 1.0) - stiffness
    change = np.zeros(model.size)
    change[free] = _solve(stiffness + push, -(push @ state.unknowns[free]))
    # the displacements along the members: what the ends' changes give, and what an axial force adds to the bow of a member
    # held at its ends, about N L²/(4 π² E I) of it
    part = position / length[:, None]
    moved, bow = _between(model, change, part), result.station_displacement - _between(model, state.unknowns, part)
    moved += bow * (most * length ** 2 / (4.0 * np.pi ** 2 * ei))[:, None, None]
    points = model.x[start][:, None] + part[:, :, None] * (model.x[end] - model.x[start])[:, None]
    whole, members = _changes(groups, frames[:, 0], points, result.station_displacement, moved, _pushed(result, groups))[:2]
    return "displacements" if max(abs(whole), float(np.abs(members).max())) <= AXIAL_CHANGE else False


def moments(result, groups=None, stable=False):
    """How much the axial forces add to the largest bending moment of each member of a linear static result, taken once
    from the forces of that answer: (members,) what the linear moment lacks, as a fraction of the larger one, and (members,)
    the bending stress it lacks, as a fraction of the member's largest normal stress (1 without section points; 0 where the
    moment lacks less than ``MOMENT_CHANGE``).

    The nodes move by one solve with the axial forces' stiffness. Between the ends of an element the moment grows by the
    axial force times the distance from the line between them. Zeros when the frame is stable under ``LOAD_MARGIN`` times
    its axial forces, which then add about 5 % at most; None when an element is long for this (|N| L² > ``MEMBER_FORCE``
    E I: split the members), has fewer than ``STATIONS`` stations, or the frame is not stable. ``stable``: the caller knows that it is, and that
    it may not be under the margin."""
    state = result.solve_state
    model, free = state.model, state.free
    groups, length = _groups(groups, len(model.props)), np.array(model.lengths)
    beam, count = np.array([p.beam for p in model.props]), int(groups.max()) + 1
    ei = np.array([p.ei if p.beam else (np.inf, np.inf) for p in model.props])
    axial = np.where(beam, result.normal_force.mean(1), 0.0)
    none = np.zeros(count), np.zeros(count)
    if not np.any(result.normal_force < 0) or not np.any(result.bending_moment):
        return none
    if result.position.shape[1] < STATIONS or np.any(np.abs(axial) * length ** 2 > MEMBER_FORCE * ei.min(1)):
        return None
    stiffness, normal = state.stiffness[free][:, free], result.normal_force.mean(1)
    push = _geometric(model, normal)[free][:, free]
    if not stable and _positive_definite(stiffness + LOAD_MARGIN * push):
        return none
    if not stable and not _positive_definite(stiffness + push):
        return None
    planes = next(e[2] for e in model.elements if e[2])
    part = result.position / length[:, None]
    bow = np.einsum("mij,msj->msi", np.array(model.frames),
                    result.station_displacement - _between(model, state.unknowns, part))
    # what the bow between the ends, which their displacements do not have, does to the ends: -N ∫ bow φ'' dx
    along, width = np.zeros((len(length), 12)), np.diff(result.position, axis=1)
    one, slope = np.ones_like(part), length[:, None]
    curve = np.stack([(12 * part - 6 * one) / slope ** 2, (6 * part - 4 * one) / slope, (6 * one - 12 * part) / slope ** 2,
                      (6 * part - 2 * one) / slope], -1)
    for axis, (idx, sign, *_) in zip((1, 2), planes):
        value = bow[:, :, axis, None] * curve * sign
        along[:, idx] += -axial[:, None] * ((value[:, 1:] + value[:, :-1]) / 2.0 * width[:, :, None]).sum(1)
    load = np.zeros(model.size)
    if model.private:
        for i in np.flatnonzero(axial):
            model.add_global(load, i, along[i])
    else:
        dof = np.concatenate([model.dof[[m.start for m in model.members]], model.dof[[m.end for m in model.members]]], axis=1)
        spread = np.einsum("mji,mj->mi", _blocks(np.array(model.frames)), along)
        np.add.at(load, dof[dof >= 0], spread[dof >= 0])
    change = np.zeros(model.size)
    change[free] = _solve(
        stiffness + push, -(_geometric(model, normal) @ state.unknowns + load)[free])
    ends, first = _ends(model, change), _ends(model, state.unknowns) + _ends(model, change)
    added = np.einsum("mij,mj->mi", np.array([e[0] for e in model.elements]), ends) + along
    small = np.array([[36.0, 3.0, -36.0, 3.0], [3.0, 4.0, -3.0, -1.0], [-36.0, -3.0, 36.0, -3.0], [3.0, -1.0, -3.0, 4.0]])
    scale = np.stack([np.ones_like(length), length, np.ones_like(length), length], -1)
    moved = _between(model, state.unknowns + change, part)
    chord = moved[:, :1] * (1.0 - part)[..., None] + moved[:, -1:] * part[..., None]
    off = np.einsum("mij,msj->msi", np.array(model.frames), moved - chord)
    # the bow itself grows, by the element's own axial force between ends that do not turn
    stiff = np.stack([ei[:, 1], ei[:, 1], ei[:, 0]], -1)                   # p.ei is about (y, z)
    grown = bow / (1.0 + (axial * length ** 2 / (4.0 * np.pi ** 2))[:, None] / stiff)[:, None]
    moment = result.bending_moment.astype(float).copy()
    for axis, (idx, sign, *_) in zip((1, 2), planes):
        k = small * scale[:, :, None] * scale[:, None, :] * (axial / (30.0 * length))[:, None, None]
        added[:, idx] += sign * np.einsum("mij,mj->mi", k, sign * first[:, idx])
        distance = off[:, :, axis] + grown[:, :, axis]
        about = 2 - axis                          # bending in the x-y plane is about z, in the x-z plane about y
        turn, way = (5, 1.0) if axis == 1 else (4, -1.0)
        moment[:, :, about] += -added[:, turn, None] * (1.0 - part) + added[:, turn + 6, None] * part \
            + way * axial[:, None] * distance
    before, after = np.zeros(count), np.zeros(count)
    np.maximum.at(before, groups[beam], np.linalg.norm(result.bending_moment, axis=2).max(1)[beam])
    np.maximum.at(after, groups[beam], np.linalg.norm(moment, axis=2).max(1)[beam])
    lacks = np.where(after > before, 1.0 - before / np.where(after > 0.0, after, 1.0), 0.0)
    was, now, whole = np.zeros(count), np.zeros(count), np.zeros(count)
    bare = np.zeros(count, dtype=bool)
    for i in np.flatnonzero(beam & (lacks[groups] > MOMENT_CHANGE)):
        section = result.sections[i]
        y, z = section.section_points.T if len(section.section_points) else (np.zeros(0), np.zeros(0))
        if not len(y):
            bare[groups[i]] = True
            continue
        iy, iz = section.second_moment_of_area
        direct = result.normal_force[i][:, None] / section.cross_section_area
        for total, values in ((was, result.bending_moment[i]), (now, moment[i])):
            bending = values[:, :1] * z / iy - values[:, 1:] * y / iz
            total[groups[i]] = max(total[groups[i]], np.abs(bending).max())
        whole[groups[i]] = max(whole[groups[i]], np.abs(bending + direct).max())
    share = np.where(bare, 1.0, np.maximum(now - was, 0.0) / np.where(whole > 0.0, whole, 1.0))
    return lacks, share


def _groups(groups, count):
    return np.unique(np.arange(count) if groups is None else np.asarray(groups), return_inverse=True)[1]


def _pushed(result, groups):
    """For each member, whether its axial force is more than ``PUSHED`` of its own buckling load."""
    model = result.solve_state.model
    reach = np.bincount(groups, np.array(model.lengths))
    share = np.zeros(len(reach))
    force = np.maximum(-result.normal_force.min(1), 0.0)
    np.maximum.at(share, groups, force / np.array([min(p.ei) if p.beam else np.inf for p in model.props]))
    return share * reach ** 2 > PUSHED * np.pi ** 2


def _end_forces(state):
    """(M, 12) k u of each element, in its frame."""
    return np.einsum("mij,mj->mi", np.array([e[0] for e in state.model.elements]), _ends(state.model, state.unknowns))


def _ends(model, u):
    """(M, 12) each element's end values, in its frame."""
    if model.private:
        return np.array([model.to_local(i, u) for i in range(len(model.members))])
    dof = np.concatenate([model.dof[[m.start for m in model.members]], model.dof[[m.end for m in model.members]]], axis=1)
    return np.einsum("mij,mj->mi", _blocks(np.array(model.frames)), np.where(dof >= 0, u[dof], 0.0))


def _between(model, u, part):
    """(M, S, 3) the displacements at the fractions ``part`` (M, S) of the elements that their ends' (12,) give."""
    local = _ends(model, u)
    length, t = np.array(model.lengths)[:, None], part
    one, two = t * (1.0 - t) ** 2 * length, -t * t * (1.0 - t) * length
    bend = t * t * (3.0 - 2.0 * t)
    beam = np.array([p.beam for p in model.props])[:, None]
    bend = np.where(beam, bend, t)
    out = np.empty((*t.shape, 3))
    out[..., 0] = local[:, :1] * (1.0 - t) + local[:, 6:7] * t
    out[..., 1] = local[:, 1:2] * (1.0 - bend) + local[:, 7:8] * bend + beam * (local[:, 5:6] * one + local[:, 11:12] * two)
    out[..., 2] = local[:, 2:3] * (1.0 - bend) + local[:, 8:9] * bend - beam * (local[:, 4:5] * one + local[:, 10:11] * two)
    return np.einsum("msi,mij->msj", out, np.array(model.frames))


def _changes(groups, axis, points, linear, moved, pushed):
    """How much ``moved`` changes the displacement ``linear`` (both (M, S, 3)), as a fraction of its largest size: over the
    frame; and for each member, the larger of that of the part across it and of its bow from the line between its ends.
    Each is the larger of the change along the displacement's own direction and of that of the largest size. A member of
    ``pushed`` is judged below ``SMALL`` too. The third value: for each member, whether it is the bow."""
    size = (linear ** 2).sum(-1)
    top = float(size.max())
    members = np.zeros(int(groups.max()) + 1)
    bowed = np.zeros(len(members), dtype=bool)
    if top == 0.0:
        return 0.0, members, bowed
    whole = _larger(np.append((moved * linear).sum(-1).ravel() / top,
                              np.sqrt(((linear + moved) ** 2).sum(-1).max() / top) - 1.0))
    across, other = (v - (v * axis[:, None]).sum(-1)[..., None] * axis[:, None] for v in (linear, moved))
    along = (points * axis[:, None]).sum(-1)
    first, last = np.full(len(members), np.inf), np.full(len(members), -np.inf)
    np.minimum.at(first, groups, along.min(1))
    np.maximum.at(last, groups, along.max(1))
    part = ((along - first[groups][:, None]) / (last - first)[groups][:, None])[..., None]

    def bow(v):
        ends = np.zeros((2, len(members), 3))
        for k, at in enumerate((part[..., 0] < 1e-9, part[..., 0] > 1.0 - 1e-9)):
            ends[k][np.broadcast_to(groups[:, None], at.shape)[at]] = v[at]
        return v - (ends[0][groups][:, None] * (1.0 - part) + ends[1][groups][:, None] * part)

    for a, b, floor, is_bow in ((across, other, ACROSS, False), (bow(across), bow(other), BOW, True)):
        before = members
        own = np.zeros(len(members))
        now = np.zeros(len(members))
        np.maximum.at(own, groups, (a ** 2).sum(-1).max(1))
        np.maximum.at(now, groups, ((a + b) ** 2).sum(-1).max(1))
        judged = (own > floor ** 2 * top) & (
            (np.maximum(own, now) > (SMALL * (last - first)) ** 2) | pushed
            | (not is_bow and own >= own.max() * (1.0 - 1e-9)))
        size = np.where(judged, np.sqrt(now / np.where(judged, own, 1.0)) - 1.0, 0.0)
        members = np.where(np.abs(size) > np.abs(members), size, members)
        found = (a * b).sum(-1) / np.where(judged, own, np.inf)[groups][:, None]
        for pick in (np.fmax, np.fmin):
            extreme = np.zeros(len(members))
            pick.at(extreme, groups, pick.reduce(found, axis=1))
            members = np.where(np.abs(extreme) > np.abs(members), extreme, members)
        bowed = np.where(members != before, is_bow, bowed)
    return whole, members, bowed


def _larger(values):
    return float(values[np.argmax(np.abs(values))])


def _geometric(model, axial, forces=None):
    """The stiffness of constant axial forces on the members' deflections (cubic ones) and, with the elements' end
    forces (M, 12), of their shear forces and moments, which turn with the line between the ends."""
    count, length, n = len(model.members), np.array(model.lengths), np.asarray(axial)
    beam = np.array([p.beam for p in model.props])
    local = np.zeros((count, 12, 12))
    a, b, one = 3.0 * length, length * length, np.full(count, 36.0)
    small = np.array([[one, a, -one, a], [a, 4.0 * b, -a, -b], [-one, -a, one, -a], [a, -b, -a, 4.0 * b]])
    small = np.where(beam, n / (30.0 * length), 0.0)[:, None, None] * small.transpose(2, 0, 1)
    planes = next((e[2] for e in model.elements if e[2]), ())                  # the same unknowns for every beam
    for idx, sign, _, _ in planes:
        local[:, idx[:, None], idx] += sign[:, None] * small * sign[None, :]
    if forces is not None:
        turn = np.zeros((count, 3, 12))           # the turning of the line between the ends, and the mean twist
        turn[:, 0, [3, 9]] = 0.5
        turn[:, 1, 2] = turn[:, 2, 7] = 1.0 / length
        turn[:, 1, 8] = turn[:, 2, 1] = -1.0 / length
        f = np.where(beam[:, None], forces, 0.0)
        f[:, AXIAL] = 0.0
        part = np.concatenate([-_skew(f[:, k:k + 3]) @ turn for k in (0, 3, 6, 9)], axis=1)
        local += (part + part.transpose(0, 2, 1)) / 2.0
    for c in (1, 2):
        for i, j, sign in ((c, c, 1.0), (c, c + 6, -1.0), (c + 6, c, -1.0), (c + 6, c + 6, 1.0)):
            local[~beam, i, j] += sign * n[~beam] / length[~beam]
    if model.private:
        return model.assemble_local(list(local))
    t = _blocks(np.array(model.frames))
    dof = np.concatenate([model.dof[[m.start for m in model.members]], model.dof[[m.end for m in model.members]]], axis=1)
    return _assembled(model.size, dof, t.transpose(0, 2, 1) @ local @ t)


def _blocks(frame):
    t = np.zeros((len(frame), 12, 12))
    for b in range(4):
        t[:, 3 * b:3 * b + 3, 3 * b:3 * b + 3] = frame
    return t


def _assembled(size, dof, matrices):
    rows, cols = np.repeat(dof[:, :, None], 12, 2), np.repeat(dof[:, None, :], 12, 1)
    both = (rows >= 0) & (cols >= 0)
    return sp.coo_matrix((matrices[both], (rows[both], cols[both])), shape=(size, size)).tocsr()


def _solve(matrix, rhs):
    """x of ``matrix`` x = ``rhs``: a symmetric elimination, whose factors stay sparse on a large frame, and one with
    pivoting where that leaves a residual (near buckling, or a tangent far from symmetric)."""
    matrix = matrix.tocsc()
    size = np.abs(matrix.diagonal())
    if np.all(size > 0.0):
        scale = sp.diags(1.0 / np.sqrt(size))
        scaled, right = (scale @ matrix @ scale).tocsc(), scale @ rhs
        try:
            lu = sp.linalg.splu(scaled, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options={"SymmetricMode": True})
            x = lu.solve(right)
            x += lu.solve(right - scaled @ x)
        except RuntimeError:                      # a zero pivot
            x = np.full(len(rhs), np.nan)
        left = np.abs(right - scaled @ x).max()
        if left <= RESIDUAL * (np.abs(scaled).sum(axis=1).max() * np.abs(x).max() + np.abs(right).max()):
            return scale @ x
    return sp.linalg.splu(matrix, permc_spec="MMD_AT_PLUS_A").solve(rhs)


def _positive_definite(matrix):
    n = matrix.shape[0]
    if n == 0:
        return True
    if np.any(matrix.diagonal() <= 0):
        return False
    scale = sp.diags(1.0 / np.sqrt(matrix.diagonal()))
    scaled = (scale @ matrix @ scale).tocsr()
    if n <= 400:
        try:
            np.linalg.cholesky(scaled.toarray())
        except np.linalg.LinAlgError:
            return False
        return True
    try:                       # the pivots of a symmetric elimination have the signs of the eigenvalues
        lu = sp.linalg.splu(scaled.tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0,
                            options={"SymmetricMode": True})
    except RuntimeError:       # a zero pivot
        return False
    return bool(np.all(lu.U.diagonal() > 0))


# ---------------------------------------------------------------------------------------------- the deformed frame

def _skew(v):
    out = np.zeros(v.shape[:-1] + (3, 3))
    out[..., 0, 1], out[..., 0, 2], out[..., 1, 2] = -v[..., 2], v[..., 1], -v[..., 0]
    out[..., 1, 0], out[..., 2, 0], out[..., 2, 1] = v[..., 2], -v[..., 1], v[..., 0]
    return out


def _exp(v):
    """Rotation matrices of rotation vectors (..., 3)."""
    angle = np.linalg.norm(v, axis=-1)[..., None, None]
    w = _skew(v)
    return np.eye(3) + np.sinc(angle / np.pi) * w + 0.5 * np.sinc(angle / (2.0 * np.pi)) ** 2 * (w @ w)


def _log(r):
    """Rotation vectors of rotation matrices (..., 3, 3), for angles below π."""
    v = 0.5 * np.stack([r[..., 2, 1] - r[..., 1, 2], r[..., 0, 2] - r[..., 2, 0], r[..., 1, 0] - r[..., 0, 1]], -1)
    s = np.linalg.norm(v, axis=-1)
    c = (np.trace(r, axis1=-2, axis2=-1) - 1.0) / 2.0
    angle = np.arctan2(s, c)
    return v * np.where(s > 1e-9, angle / np.where(s > 1e-9, s, 1.0), 1.0)[..., None]


class _Deformed:
    """The members of a frame as co-rotational elements, with their loads at full value."""

    def __init__(self, state):
        loads = state.loads
        model, fixed, value, spring = state.model, state.fixed, state.value, state.spring
        self.model = model
        m = len(model.members)
        self.start = np.array([x.start for x in model.members])
        self.end = np.array([x.end for x in model.members])
        self.frame = np.array(model.frames)
        self.length = length = np.array(model.lengths)
        self.k = np.array([e[0] for e in model.elements])
        self.turning = np.zeros((m, 12, 9))       # loads that turn with the frame's basis: f = turning · Q
        self.steady = np.zeros((m, 12))           # thermal loads, fixed in the member
        force = np.zeros(model.size)
        for a in range(model.n):
            force[model.dof[a, :3]] += loads.force[a]
            if model.dof[a, 3] >= 0:
                force[model.dof[a, 3:]] += loads.moment[a]
        self.weight = np.full((m, 2), 0.5)
        self.bend = np.zeros((m, 12, 12))         # per unit of axial force: its work on the bending between the ends
        for i, p in enumerate(model.props):
            if loads.has_extra[i] or loads.d_t[i] or np.any(loads.q_local[i]) or np.any(loads.grad[i]):
                self.turning[i], self.steady[i] = loads.turning(model, i)
            if not p.beam:                        # a bar carries its axial loads to its ends, where they are dead
                fl = self.turning[i] @ np.eye(3).ravel()
                self.turning[i] = 0.0
                for block, node in ((0, self.start[i]), (6, self.end[i])):
                    force[model.dof[node, :3]] += self.frame[i].T @ fl[block:block + 3]
                continue
            released = model.rel[i]
            if released:
                self._condense(i, released)
                continue
            for idx, sign, _, _ in model.elements[i][2]:
                a = np.array([[3.0, 3.0], [4.0 * length[i], -length[i]], [-3.0, -3.0], [-length[i], 4.0 * length[i]]])
                turn = np.array([[1.0, length[i], -1.0, 0.0], [1.0, 0.0, -1.0, length[i]]]) / length[i]
                self.bend[i][np.ix_(idx, idx)] += sign[:, None] * (a @ turn / 30.0) * sign[None, :]
        self.force = force
        self.dof = np.concatenate([model.dof[self.start], model.dof[self.end]], axis=1)       # (m, 12), -1 without
        public = model.size - len(model.private)
        idle = np.ones(model.size, bool)
        idle[self.dof[self.dof >= 0]] = False
        stiff = np.zeros(model.size)
        diagonal = np.abs(np.einsum("mij->mij", self._spread(self.k)))[:, np.arange(12), np.arange(12)]
        np.add.at(stiff, self.dof[self.dof >= 0], diagonal[self.dof >= 0])
        self.free = ~fixed & ~idle & (stiff + spring > 0)
        self.free[public:] = False
        self.fixed, self.value, self.spring = fixed, value, spring

    def _condense(self, i, released):
        gone = np.array([("ux", "uy", "uz", "rx", "ry", "rz").index(c) + (0 if end == "start" else 6)
                         for c, end in sorted(released)])
        k = self.k[i]
        to = np.eye(12)
        to[:, gone] = -np.linalg.lstsq(k[np.ix_(gone, gone)], k[gone], rcond=None)[0].T
        to[gone, gone] = 0.0
        to[np.ix_(gone, gone)] = 0.0
        self.k[i] = k + to[:, gone] @ k[gone]
        self.turning[i] = to @ self.turning[i]
        self.steady[i] = to @ self.steady[i]
        self.k[i][gone] = 0.0
        self.k[i][:, gone] = 0.0
        ends = {end for _, end in released}
        if len(ends) == 1:                        # the frame's roll follows the end that is joined
            self.weight[i] = (0.0, 1.0) if ends == {"start"} else (1.0, 0.0)

    def _spread(self, k):
        """Tᵀ k T with the members' first frames."""
        t = _blocks(self.frame)
        return t.transpose(0, 2, 1) @ k @ t

    def state(self, x, turn, factor):
        """``(residual, tangent)`` at node positions x and rotations turn, under ``factor`` times the loads."""
        model = self.model
        d = x[self.end] - x[self.start]
        length = np.linalg.norm(d, axis=1)
        e1 = d / length[:, None]
        w = self.weight
        r1, r2 = turn[self.start], turn[self.end]
        up = np.einsum("mij,mj->mi", w[:, 0, None, None] * r1 + w[:, 1, None, None] * r2, self.frame[:, 1])
        e2 = up - np.einsum("mi,mi->m", up, e1)[:, None] * e1
        e2 /= np.linalg.norm(e2, axis=1)[:, None]
        now = np.stack([e1, e2, np.cross(e1, e2)], 1)
        back = self.frame.transpose(0, 2, 1)
        local = np.zeros((len(d), 12))
        local[:, 3:6] = _log(now @ r1 @ back)
        local[:, 6] = length - self.length
        local[:, 9:12] = _log(now @ r2 @ back)
        force = np.einsum("mj,mj->m", self.k[:, 6], local)
        k = self.k + force[:, None, None] * self.bend
        inner = np.einsum("mij,mj->mi", k, local)
        spin = (now @ back).reshape(-1, 9)
        outer = factor * (np.einsum("mij,mj->mi", self.turning, spin) + self.steady)
        t = _blocks(now)
        f_in = np.einsum("mji,mj->mi", t, inner - factor * self.steady)
        f_out = np.einsum("mji,mj->mi", t, outer - factor * self.steady)
        have = self.dof >= 0
        residual = factor * self.force
        np.add.at(residual, self.dof[have], (f_out - f_in)[have])
        # the tangent: the member's stiffness in its present frame, and its end forces turning with the frame
        rate = np.zeros((len(d), 3, 12))
        cross = _skew(e1) / length[:, None, None]
        rate[:, :, 0:3], rate[:, :, 6:9] = -cross, cross
        axis = np.einsum("mi,mj->mij", e1, e1)
        rate[:, :, 3:6], rate[:, :, 9:12] = w[:, 0, None, None] * axis, w[:, 1, None, None] * axis
        tangent = t.transpose(0, 2, 1) @ k @ t
        for b in range(4):
            tangent[:, 3 * b:3 * b + 3] -= _skew(f_in[:, 3 * b:3 * b + 3]) @ rate
        return residual, _assembled(model.size, self.dof, tangent) + sp.diags(self.spring)

    def solve(self, steps):
        """Node displacements (N, 3), whether the state is stable and the forces of the supports on the unknowns, or None
        when Newton's method fails."""
        model, free = self.model, self.free
        x, turn = model.x.copy(), np.tile(np.eye(3), (model.n, 1, 1))
        total = np.zeros(model.size)
        has = model.dof[:, 3] >= 0
        size = float(max(self.length.max(), np.ptp(model.x, axis=0).max()))
        for step in range(1, steps + 1):
            factor = step / steps
            jump = np.where(self.fixed, self.value / steps, 0.0)
            for count in range(ITERATIONS):
                residual, tangent = self.state(x, turn, factor)
                residual = residual - self.spring * total
                change = jump.copy()
                if free.any():
                    kff = tangent[free][:, free].tocsc()
                    rhs = residual[free] - (tangent[free] @ jump if count == 0 else 0.0)
                    try:
                        change[free] = _solve(kff, rhs)
                    except RuntimeError:
                        return None
                jump = np.zeros(model.size)
                if not np.all(np.isfinite(change)):
                    return None
                moved = change[model.dof[:, :3]]
                turned = np.where(has[:, None], change[model.dof[:, 3:]], 0.0)
                largest = max(float(np.abs(turned).max()), float(np.abs(moved).max()) / size)
                if count and largest > 0.5:       # a first guess far from the answer: shorten the step
                    moved, turned, change = (v * (0.5 / largest) for v in (moved, turned, change))
                x = x + moved
                turn = _exp(turned) @ turn
                total = total + change
                reach = max(float(np.abs(x - model.x).max()) / size, float(np.abs(total).max()) / size, 1e-300)
                if largest <= TOLERANCE * max(reach, 1e-300) or largest < 1e-14:
                    break
            else:
                return None
        residual, tangent = self.state(x, turn, 1.0)
        kff = tangent[free][:, free]
        return x - model.x, _positive_definite((kff + kff.T) / 2.0), self.spring * total - residual


def second_order(result, groups=None):
    """How far a linear static result (``solve_frame_3d``) is from equilibrium on the deformed frame. A member counts as
    one element: give a result whose members are split, and in ``groups`` the member each element is a part of.

    ``below``: whether the loads are below the linear buckling load, ``near``: or above ``NEAR`` of it; ``stable``: whether the state found is stable.
    ``change``: how much the displacement changes, as a fraction of the linear answer's largest; ``members``: the same for each member by its own deflection,
    ``bows``: whether that is its bow from the line between its ends. ``reaction``: the largest change of a force or moment that moves a support
    (``prescribed``), as a fraction of the largest such force or moment. ``vector``: the length of the largest change of a
    displacement, whatever its direction, as a fraction of the largest linear one: what bends draws its ends in, which the
    linear answer does not have. None when the solve did not converge."""
    state = result.solve_state
    model, free = state.model, state.free
    groups = _groups(groups, len(model.members))
    out = {"below": False, "stable": False, "converged": False, "change": None, "vector": None, "members": None, "bows": None,
           "near": True, "reaction": None, "displacement": None}
    push = _geometric(model, result.normal_force.mean(1), _end_forces(state))[free][:, free]
    stiffness = state.stiffness[free][:, free]
    out["below"] = _positive_definite(stiffness + push)
    out["near"] = not (out["below"] and _positive_definite(stiffness + push / NEAR))
    deformed = _Deformed(state)
    found = None
    # above the buckling load a large frame, whose steps are dear, is not followed further: it is warned about anyway
    for steps in STEPS if out["below"] or model.size <= LARGE else STEPS[:1]:
        found = deformed.solve(steps)
        if found is not None and found[1]:
            break
    if found is None:
        return out
    moved, stable, support = found
    ends = [deformed.start, deformed.end]
    linear = result.displacement
    change, members, bows = _changes(groups, deformed.frame[:, 0], model.x[ends].transpose(1, 0, 2),
                                     linear[ends].transpose(1, 0, 2), (moved - linear)[ends].transpose(1, 0, 2),
                                     _pushed(result, groups))
    top = float(np.linalg.norm(linear, axis=1).max())
    vector = float(np.linalg.norm(moved - linear, axis=1).max()) / top if top > 0.0 else 0.0
    out.update(stable=stable, converged=True, change=change, members=members, bows=bows, vector=vector, displacement=moved,
               reaction=_reaction(result, support))
    return out


def _reaction(result, support):
    state, worst = result.solve_state, 0.0
    for c, linear in ((0, result.reaction_force), (3, result.reaction_moment)):
        dof = state.model.dof[:, c:c + 3]
        given = (dof >= 0) & (state.value[dof] != 0.0)
        if np.any(given):
            before, after = np.asarray(linear)[given], support[dof[given]]
            size = np.abs(before).max()
            if size > 0.0:
                worst = _larger(np.append((after - before) * np.sign(before) / size, worst))
    return worst
