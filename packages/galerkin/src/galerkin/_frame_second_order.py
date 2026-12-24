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
#: the frame is tested for stability under this many times its axial forces
LOAD_MARGIN = 20.0
#: |N| L²/(E I) of a single member above which its own buckling is not left to that test
MEMBER_FORCE = 2.0
#: change of the largest displacement by the axial forces, solved for once with their stiffness, that is let pass
AXIAL_CHANGE = 0.01
#: a displacement across the members below this fraction of the largest displacement is not judged
ACROSS = 1e-3
STATIONS = 5
STEPS = (1, 5, 25)
ITERATIONS = 40
TOLERANCE = 1e-7


# ---------------------------------------------------------------------------------------------- the cheap test

def linear_is_enough(result):
    """True when nothing in a linear static result says that second-order effects may reach a per cent."""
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
        return True
    if largest > ROTATION:
        return False
    width = np.diff(position, axis=1)

    def along(values):
        return ((values[:, 1:] + values[:, :-1]) / 2.0 * width).sum(1)

    ea = np.array([p.ea for p in props])
    square = along(square)
    # the members are longer by half the square of the slope; what the supports do not let them pull in is a tension
    f = np.zeros(model.size)
    for i in np.flatnonzero(square > 0):
        fl = np.zeros(12)
        fl[AXIAL] = ea[i] * square[i] / (2.0 * length[i]) * np.array([1.0, -1.0])
        model.add_global(f, i, fl)
    pull = np.zeros(model.size)
    if state.solve is not None:
        pull[free] = state.solve(f[free])
    stretch = np.array([model.to_local(i, pull)[AXIAL] @ (-1.0, 1.0) for i in range(len(props))])
    second = ea * (stretch + square / 2.0) / length
    energy = max(2.0 * float(result.strain_energy) - float((along(result.normal_force ** 2) / ea)[beam].sum()), 0.0)
    if float(np.abs(second) @ square) > AXIAL_WORK * energy:
        return False
    axial, most = result.normal_force.mean(1), np.abs(result.normal_force).max(1)
    ei = np.array([min(p.ei) if p.beam else np.inf for p in props])
    if np.any(-result.normal_force.min(1) * length ** 2 > MEMBER_FORCE * ei):
        return False
    push = _geometric(model, axial)[free][:, free]
    stiffness = state.stiffness[free][:, free]
    if float(most @ square) <= AXIAL_WORK * energy and (not np.any(result.normal_force < 0)
                                                        or _positive_definite(stiffness + LOAD_MARGIN * push)):
        return True
    # otherwise the axial forces of this answer, taken as they are, decide: one solve with their stiffness
    if state.fixed.any() and np.any(state.value) or not _positive_definite(stiffness + 2.0 * push):
        return False
    whole = np.zeros(model.size)
    for c, values in ((0, result.displacement), (3, result.rotation)):
        have = model.dof[:, c] >= 0
        whole[model.dof[have, c:c + 3]] = values[have]
    if model.private:                            # released ends have unknowns of their own
        return False
    change = np.zeros(model.size)
    change[free] = sp.linalg.splu((stiffness + push).tocsc()).solve(-(push @ whole[free]))
    moved = result.displacement + change[model.dof[:, :3]]
    if abs(_change(start, end, frames[:, 0], result.displacement, moved)) > AXIAL_CHANGE:
        return False
    # between its ends a member bends away from its chord, and its axial force raises that by about N L²/(π² E I)
    along_chord = position[:, :, None] / length[:, None, None]
    bow = result.station_displacement - (result.displacement[start][:, None] * (1.0 - along_chord)
                                         + result.displacement[end][:, None] * along_chord)
    bow = np.linalg.norm(bow, axis=2).max(1) * most * length ** 2 / (np.pi ** 2 * ei)
    return float(bow.max()) <= AXIAL_CHANGE * float(np.linalg.norm(result.station_displacement, axis=2).max())


def _geometric(model, axial):
    """The stiffness of constant axial forces on the members' deflections (cubic ones)."""
    local = []
    for i, p in enumerate(model.props):
        length, n = model.lengths[i], axial[i]
        if n == 0.0:
            local.append(None)
            continue
        kg = np.zeros((12, 12))
        if p.beam:
            a, b = 3.0 * length, length * length
            small = n / (30.0 * length) * np.array([[36.0, a, -36.0, a], [a, 4 * b, -a, -b], [-36.0, -a, 36.0, -a],
                                                    [a, -b, -a, 4 * b]])
            for idx, sign, _, _ in model.elements[i][2]:
                kg[np.ix_(idx, idx)] += sign[:, None] * small * sign[None, :]
        else:
            for c in (1, 2):
                kg[np.ix_([c, c + 6], [c, c + 6])] += n / length * np.array([[1.0, -1.0], [-1.0, 1.0]])
        local.append(kg)
    return model.assemble_local(local)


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
        t = self._blocks(self.frame)
        return t.transpose(0, 2, 1) @ k @ t

    @staticmethod
    def _blocks(frame):
        t = np.zeros((len(frame), 12, 12))
        for b in range(4):
            t[:, 3 * b:3 * b + 3, 3 * b:3 * b + 3] = frame
        return t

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
        t = self._blocks(now)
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
        rows = np.repeat(self.dof[:, :, None], 12, 2)
        cols = np.repeat(self.dof[:, None, :], 12, 1)
        both = (rows >= 0) & (cols >= 0)
        matrix = sp.coo_matrix((tangent[both], (rows[both], cols[both])), shape=(model.size,) * 2).tocsr()
        return residual, matrix + sp.diags(self.spring)

    def solve(self, steps):
        """Node displacements (N, 3) and whether the state is stable, or None when Newton's method fails."""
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
                        change[free] = sp.linalg.splu(kff).solve(rhs)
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
        _, tangent = self.state(x, turn, 1.0)
        kff = tangent[free][:, free]
        return x - model.x, _positive_definite((kff + kff.T) / 2.0)


def second_order(result):
    """``{"change", "stable", "converged", "displacement"}`` of a linear static result (``solve_frame_3d``).

    ``change``: how much the displacement along the linear answer's own direction changes, as a fraction of the
    linear answer's largest value; the larger (in size) of the change of the whole displacement and of the part
    across the members, None when the solve did not converge. A member counts as one element: give a result whose
    members are split."""
    deformed = _Deformed(result.solve_state)
    found = None
    for steps in STEPS:
        found = deformed.solve(steps)
        if found is not None and found[1]:
            break
    if found is None:
        return {"change": None, "stable": False, "converged": False, "displacement": None}
    moved, stable = found
    return {"change": _change(deformed.start, deformed.end, deformed.frame[:, 0], result.displacement, moved), "stable": stable, "converged": True,
            "displacement": moved}


def _change(start, end, axis, linear, moved):
    whole = float((linear ** 2).sum(1).max())
    if whole == 0.0:
        return 0.0
    found = [((moved - linear) * linear).sum(1) / whole]
    across, other = [], []
    for node in (start, end):
        a, b = linear[node], (moved - linear)[node]
        across.append(a - (a * axis).sum(1)[:, None] * axis)
        other.append(b - (b * axis).sum(1)[:, None] * axis)
    across, other = np.concatenate(across), np.concatenate(other)
    largest = float((across ** 2).sum(1).max())
    if largest > ACROSS ** 2 * whole:
        found.append((across * other).sum(1) / largest)
    found = np.concatenate(found)
    return float(found[np.argmax(np.abs(found))])
