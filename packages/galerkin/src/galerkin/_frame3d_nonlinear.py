# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Geometrically nonlinear 3D frames: the corotational beam and bar (the Newton and arc-length path following that
use them come next).

Package-private and not yet used by a public function. NumPy only.

**Beam.** Each beam carries a corotational (CR) frame Rr = [r1 r2 r3]: r1 along the current chord, r3 = r1 × q/|r1 × q|
with q the mean of the two nodal ŷ axes (Battini and Pacoste 2002), r2 = r3 × r1. Relative to it the deformational
quantities are the elongation l − L0 and the local end rotations θ̄_a = log(Rrᵀ R_a R0) (a = i, j), R_a the total
nodal rotation and R0 the member's reference axes. The local element is the linear Timoshenko element of
``galerkin.frame3d`` on its reference length L0 (its bending and torsion stiffness K_b on the six local rotations),
with the axial strain

    ε = (l − L0)/L0 + (1/(2 L0)) θᵀ H θ,   H = ∫ (v'ᵀv' + w'ᵀw') dx + (Ip/A) ∫ θx'ᵀθx' dx,

the rows v', w', θx' those of the same element (H is the element's geometric stiffness for N = 1). The local energy
is Φ = EA L0 ε²/2 + θᵀ K_b θ/2, so N = EA ε, the local end moments are m̄ = K_b θ + N H θ, and the local tangent is
the Hessian of Φ: it is K_b + EA L0 g gᵀ + N H with g = ∂ε/∂(l, θ). The global force and the consistent tangent
follow from the variation of the CR projector; the tangent is the derivative along spins (rotation increments in
global axes applied on the left), so it is not symmetric away from equilibrium.

**Bar.** N = EA (l − L0)/L0; tangent (EA/L0) e eᵀ + (N/l)(I − e eᵀ).
"""
from __future__ import annotations

import math

import numpy as np

from . import _rotations as rot

EPS = np.finfo(float).eps
#: local rotations of a beam above this angle (rad) are refused: the corotational frame no longer follows the member
LOCAL_ROTATION_LIMIT = 0.5 * math.pi
#: a Newton correction whose spin at any node reaches this angle (rad) is refused (the exponential map wraps at π)
SPIN_LIMIT = math.pi
#: free unknowns up to which the tangent is factored densely (LU, LDLᵀ); above it sparse LU and shift-invert eigsh
DENSE_LIMIT = 3000
#: the rounding floor of the force and increment tests is this many units of rounding (amendment 2)
FLOOR_UNITS = 64.0
#: the increment test: the scaled Newton correction must fall below this times L_c (plus its floor)
INCREMENT_TOLERANCE = 1e-12
#: |ψᵀq| > LIMIT_PROJECTION ‖ψ‖ ‖q‖ makes a critical point a limit point, otherwise a bifurcation
LIMIT_PROJECTION = 1e-3
#: a critical point is placed when its bracket is at most this times L_c in scaled displacement
PLACEMENT = 1e-6
#: a load-controlled step warns when its displacement increment per unit load exceeds this times the previous one's
JUMP_RATIO = 5.0
#: the out-of-plane rotation (rad) a moment-loaded node of a planar model may reach at a converged state
OUT_OF_PLANE = 1e-8
#: at most this many halvings of the arc length per step
MAX_CUTS = 10

class PathError(Exception):
    """Internal: a step that could not be completed, with the reason (the public layer adds the path)."""


class StateError(PathError):
    """Internal: a converged state outside the registered limits (always fatal)."""


# ------------------------------------------------------------------------------------------- small helpers

def _cross(a, b):
    return np.stack([a[..., 1] * b[..., 2] - a[..., 2] * b[..., 1], a[..., 2] * b[..., 0] - a[..., 0] * b[..., 2],
                     a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]], -1)


def _skew(v):
    o = np.zeros(v.shape[:-1])
    x, y, z = v[..., 0], v[..., 1], v[..., 2]
    return np.stack([np.stack([o, -z, y], -1), np.stack([z, o, -x], -1), np.stack([-y, x, o], -1)], -2)


def _mv(a, b):
    """Batched matrix times vector: (E, m, n) @ (E, n) -> (E, m)."""
    return (a @ b[..., None])[..., 0]


def _blocks_left(rr, x):
    """Apply Rr to every 3-row block of x (E, 12, k) or (E, 12)."""
    e = x.shape[0]
    if x.ndim == 2:
        return (rr[:, None] @ x.reshape(e, 4, 3, 1)).reshape(x.shape)
    return (rr[:, None] @ x.reshape(e, 4, 3, x.shape[-1])).reshape(x.shape)


def _blocks_right(x, rr):
    """Multiply every 3-column block of x (E, m, 12) by Rrᵀ on the right (local columns to global columns)."""
    e, m = x.shape[0], x.shape[1]
    return (x.reshape(e, 4 * m, 3) @ np.transpose(rr, (0, 2, 1))).reshape(x.shape)


# c3(a) = (1 - (a/2) cot(a/2))/a² = Σ_{n>=0} |B_2n+2| a^(2n)/(2n+2)! (Bernoulli numbers B_2 ... B_24), the
# coefficient of S² in T(θ)⁻¹; dc3/da / a = Σ 2n C3[n] a^(2n-2)
_BERNOULLI = (1 / 6, 1 / 30, 1 / 42, 1 / 30, 5 / 66, 691 / 2730, 7 / 6, 3617 / 510, 43867 / 798, 174611 / 330,
              854513 / 138, 236364091 / 2730)
_C3 = tuple(b / math.factorial(2 * n + 2) for n, b in enumerate(_BERNOULLI))
_DC3 = tuple(2 * (n + 1) * c for n, c in enumerate(_C3[1:]))


def _horner(coefficients, x):
    out = np.full_like(x, coefficients[-1])
    for c in coefficients[-2::-1]:
        out = out * x + c
    return out


def _c3(a):
    """(c3, c3'/a) of the inverse tangent operator for angles a >= 0."""
    small = a < 1.0
    safe = np.where(small, 1.0, a)
    h = 0.5 * safe
    cot = np.cos(h) / np.sin(h)
    f = 1.0 - h * cot
    c3 = np.where(small, _horner(_C3, a * a), f / safe ** 2)
    df = 0.5 * (-cot + h / np.sin(h) ** 2)
    dc3 = np.where(small, _horner(_DC3, a * a), (df / safe ** 2 - 2.0 * f / safe ** 3) / safe)
    return c3, dc3


def _inverse_tangent_transposed(theta):
    """T(θ)⁻ᵀ = I + S/2 + c3 S², S = skew(θ)."""
    a = np.linalg.norm(theta, axis=-1)
    c3, _ = _c3(a)
    s = _skew(theta)
    return np.eye(3) + 0.5 * s + c3[..., None, None] * (s @ s)


def _moment_derivative(theta, m):
    """L = ∂(T(θ)⁻ᵀ m)/∂θ at fixed m: −S(m)/2 + c3 ((θ·m) I + θ mᵀ − 2 m θᵀ) + (c3'/a) (θ × (θ × m)) θᵀ."""
    a = np.linalg.norm(theta, axis=-1)
    c3, dc3 = _c3(a)
    tm = np.sum(theta * m, -1)
    ttm = _cross(theta, _cross(theta, m))
    out = -0.5 * _skew(m)
    out = out + c3[:, None, None] * (tm[:, None, None] * np.eye(3) + theta[:, :, None] * m[:, None, :]
                                     - 2.0 * m[:, :, None] * theta[:, None, :])
    return out + dc3[:, None, None] * ttm[:, :, None] * theta[:, None, :]


def _log_matrix(r):
    return rot.rotation_vector_from_quaternion(rot.quaternion_from_matrix(r))


# ------------------------------------------------------------------------------------------- elements

class Beams:
    """The beams of a frame, as stacked arrays: node indices, reference axes R0 (columns), L0, EA, K_b and H.

    ``local_matrices(model, i)`` returns member i's (K_b, H) (6, 6) on its local rotations (rx, ry, rz at the start,
    then at the end): the bending and torsion stiffness of the linear element and its geometric stiffness for N = 1
    (``galerkin.frame3d`` builds them from its element)."""

    def __init__(self, model, index, local_matrices):
        self.index = np.asarray(index, int)
        m = len(self.index)
        self.start = np.array([model.members[i].start for i in self.index], int)
        self.end = np.array([model.members[i].end for i in self.index], int)
        self.r0 = np.array([model.frames[i].T for i in self.index]).reshape(m, 3, 3)
        self.l0 = np.array([model.lengths[i] for i in self.index], float)
        self.ea = np.array([model.props[i].ea for i in self.index], float)
        self.kb = np.zeros((m, 6, 6))
        self.h = np.zeros((m, 6, 6))
        for k, i in enumerate(self.index):
            kb, hh = local_matrices(model, i)
            self.kb[k], self.h[k] = kb, hh

    def __len__(self):
        return len(self.index)


class Bars:
    def __init__(self, model, index):
        self.index = np.asarray(index, int)
        self.start = np.array([model.members[i].start for i in self.index], int)
        self.end = np.array([model.members[i].end for i in self.index], int)
        self.l0 = np.array([model.lengths[i] for i in self.index], float)
        self.ea = np.array([model.props[i].ea for i in self.index], float)

    def __len__(self):
        return len(self.index)


#: switches of the tangent's parts (all on in the product; a check may turn one off to see a gate catch it)
TERMS = {"local_geometric_force": True, "projector_variation": True}


def beam_kinematics(beams, x, rmat):
    """The CR frame and the local quantities of every beam at positions x (N, 3) and nodal rotations rmat (N, 3, 3)."""
    xi, xj = x[beams.start], x[beams.end]
    d = xj - xi
    length = np.linalg.norm(d, axis=1)
    r1 = d / length[:, None]
    rgi = rmat[beams.start] @ beams.r0
    rgj = rmat[beams.end] @ beams.r0
    qi, qj = rgi[:, :, 1], rgj[:, :, 1]
    q = 0.5 * (qi + qj)
    r3 = _cross(r1, q)
    r3 /= np.linalg.norm(r3, axis=1)[:, None]
    r2 = _cross(r3, r1)
    rr = np.stack([r1, r2, r3], axis=-1)
    rrt = np.transpose(rr, (0, 2, 1))
    thi = _log_matrix(rrt @ rgi)
    thj = _log_matrix(rrt @ rgj)
    return dict(length=length, r1=r1, rr=rr, q=q, qi=qi, qj=qj, thi=thi, thj=thj)


def beam_forces(beams, x, rmat, tangent=True):
    """Global end forces (E, 12) (forces and moments the nodes apply to each beam, in global axes, ordered
    u_i, w_i, u_j, w_j), the tangent (E, 12, 12) along translations and spins, and the local results."""
    kin = beam_kinematics(beams, x, rmat)
    length, r1, rr = kin["length"], kin["r1"], kin["rr"]
    thi, thj = kin["thi"], kin["thj"]
    e = len(beams)
    th = np.concatenate([thi, thj], axis=1)
    hth = _mv(beams.h, th)
    l0, ea = beams.l0, beams.ea
    eps = (length - l0) / l0 + 0.5 * np.sum(th * hth, axis=1) / l0
    n = ea * eps
    mbar = _mv(beams.kb, th)
    if TERMS["local_geometric_force"]:
        mbar = mbar + n[:, None] * hth
    tinv_t_i = _inverse_tangent_transposed(thi)
    tinv_t_j = _inverse_tangent_transposed(thj)
    mi = _mv(tinv_t_i, mbar[:, :3])
    mj = _mv(tinv_t_j, mbar[:, 3:])
    # q in the CR axes: q̄ = (q̄1, q̄2, 0); the nodal ŷ axes q̄_i, q̄_j
    rrt = np.transpose(rr, (0, 2, 1))
    qb = _mv(rrt, kin["q"])
    qbi = _mv(rrt, kin["qi"])
    qbj = _mv(rrt, kin["qj"])
    q2 = qb[:, 1]
    eta = qb[:, 0] / q2
    e11, e12 = qbi[:, 0] / q2, qbi[:, 1] / q2
    e21, e22 = qbj[:, 0] / q2, qbj[:, 1] / q2
    inv_l = 1.0 / length
    # Gᵀ (E, 3, 12): the spin of Rr in its own axes, δw̄_r = Gᵀ δd̄ (δd̄ the end values in CR axes)
    gt = np.zeros((e, 3, 12))
    gt[:, 0, 2], gt[:, 0, 8] = eta * inv_l, -eta * inv_l
    gt[:, 0, 3], gt[:, 0, 4] = 0.5 * e12, -0.5 * e11
    gt[:, 0, 9], gt[:, 0, 10] = 0.5 * e22, -0.5 * e21
    gt[:, 1, 2], gt[:, 1, 8] = inv_l, -inv_l
    gt[:, 2, 1], gt[:, 2, 7] = -inv_l, inv_l
    p = np.zeros((e, 6, 12))
    p[:, 0:3, 3:6] = np.eye(3)
    p[:, 3:6, 9:12] = np.eye(3)
    p[:, 0:3] -= gt
    p[:, 3:6] -= gt
    m = np.concatenate([mi, mj], axis=1)
    v = _mv(np.transpose(p, (0, 2, 1)), m)                 # Pᵀ m in CR axes
    rvec = np.concatenate([-r1, np.zeros((e, 3)), r1, np.zeros((e, 3))], axis=1)
    f = n[:, None] * rvec + _blocks_left(rr, v)
    local = dict(normal_force=n, strain=eps, moments=mbar, frame=rr, rotations=th, length=length)
    if not tangent:
        return f, None, local
    # local Hessian (7, 7) on (l, θ)
    kl = np.zeros((e, 7, 7))
    kl[:, 0, 0] = ea / l0
    kl[:, 0, 1:] = (ea / l0)[:, None] * hth
    kl[:, 1:, 0] = kl[:, 0, 1:]
    kl[:, 1:, 1:] = beams.kb + n[:, None, None] * beams.h + (ea / l0)[:, None, None] * hth[:, :, None] * hth[:, None, :]
    tinv_i = np.transpose(tinv_t_i, (0, 2, 1))
    tinv_j = np.transpose(tinv_t_j, (0, 2, 1))
    pe = _blocks_right(p, rr)                             # P Eᵀ (E, 6, 12), global columns
    b = np.zeros((e, 7, 12))
    b[:, 0] = rvec
    b[:, 1:4] = tinv_i @ pe[:, 0:3]
    b[:, 4:7] = tinv_j @ pe[:, 3:6]
    k = np.transpose(b, (0, 2, 1)) @ (kl @ b)
    # δ(T⁻ᵀ) m̄: E Pᵀ diag(L_i T_i⁻¹, L_j T_j⁻¹) P Eᵀ
    lam = np.zeros((e, 6, 6))
    lam[:, 0:3, 0:3] = _moment_derivative(thi, mbar[:, :3]) @ tinv_i
    lam[:, 3:6, 3:6] = _moment_derivative(thj, mbar[:, 3:]) @ tinv_j
    k += np.transpose(pe, (0, 2, 1)) @ (lam @ pe)
    if TERMS["projector_variation"]:
        k += _projector_variation(e, n, r1, rr, length, rvec, gt, p, m, v, qb, qbi, qbj, eta, e11, e12, e21, e22)
    return f, k, local


def _projector_variation(e, n, r1, rr, length, rvec, gt, p, m, v, qb, qbi, qbj, eta, e11, e12, e21, e22):
    """The variation of the CR transformation at fixed N and m: δr N, δE Pᵀ m and E δPᵀ m."""
    k = np.zeros((e, 12, 12))
    inv_l = 1.0 / length
    d3 = (np.eye(3) - r1[:, :, None] * r1[:, None, :]) * inv_l[:, None, None]
    nd = n[:, None, None] * d3
    k[:, 0:3, 0:3] += nd
    k[:, 0:3, 6:9] -= nd
    k[:, 6:9, 0:3] -= nd
    k[:, 6:9, 6:9] += nd
    # δE Pᵀ m = −E Q Gᵀ Eᵀ δd, Q the stacked skew(v_b)
    q = _skew(v.reshape(e, 4, 3)).reshape(e, 12, 3)
    ge = _blocks_right(gt, rr)                            # Gᵀ Eᵀ, global columns
    k -= _blocks_left(rr, q) @ ge
    # E δPᵀ m = −E δG M, M = m_i + m_j: the 1/l rows of G, then the η row
    big_m = m[:, 0:3] + m[:, 3:6]
    g12 = gt[:, 1] * big_m[:, 1, None] + gt[:, 2] * big_m[:, 2, None]
    k += _blocks_left(rr, g12)[:, :, None] * rvec[:, None, :] * inv_l[:, None, None]
    rbar = np.zeros((e, 12))
    rbar[:, 0], rbar[:, 6] = -1.0, 1.0
    dqi = -(_skew(qbi) @ p[:, 0:3])
    dqj = -(_skew(qbj) @ p[:, 3:6])
    dq = 0.5 * (dqi + dqj)
    q2 = qb[:, 1, None]
    deta = (dq[:, 0] - eta[:, None] * dq[:, 1]) / q2
    de11 = (dqi[:, 0] - e11[:, None] * dq[:, 1]) / q2
    de12 = (dqi[:, 1] - e12[:, None] * dq[:, 1]) / q2
    de21 = (dqj[:, 0] - e21[:, None] * dq[:, 1]) / q2
    de22 = (dqj[:, 1] - e22[:, None] * dq[:, 1]) / q2
    a0 = np.zeros((e, 12, 12))
    d_eta_l = deta * inv_l[:, None] - (eta * inv_l ** 2)[:, None] * rbar
    a0[:, 2], a0[:, 8] = d_eta_l, -d_eta_l
    a0[:, 3], a0[:, 4] = 0.5 * de12, -0.5 * de11
    a0[:, 9], a0[:, 10] = 0.5 * de22, -0.5 * de21
    a0g = _blocks_right(_blocks_left(rr, a0), rr)
    k -= big_m[:, 0, None, None] * a0g
    return k


def bar_forces(bars, x, tangent=True):
    d = x[bars.end] - x[bars.start]
    length = np.linalg.norm(d, axis=1)
    e = d / length[:, None]
    n = bars.ea * (length - bars.l0) / bars.l0
    f = np.concatenate([-n[:, None] * e, n[:, None] * e], axis=1)
    if not tangent:
        return f, None, dict(normal_force=n, length=length, axis=e)
    kt = (bars.ea / bars.l0)[:, None, None] * e[:, :, None] * e[:, None, :] \
        + (n / length)[:, None, None] * (np.eye(3) - e[:, :, None] * e[:, None, :])
    k = np.zeros((len(bars), 6, 6))
    k[:, 0:3, 0:3], k[:, 0:3, 3:6], k[:, 3:6, 0:3], k[:, 3:6, 3:6] = kt, -kt, -kt, kt
    return f, k, dict(normal_force=n, length=length, axis=e)


# ------------------------------------------------------------------------------------------- the system

class System:
    """The frame's unknowns, its elements and their assembly at a state (positions, rotation matrices)."""

    def __init__(self, model, held_mask, local_matrices):
        self.model = model
        self.n = model.n
        self.x0 = model.x.copy()
        self.dof = model.dof[:, :6]                       # (N, 6), -1 for a missing rotation (truss-only node)
        self.size = int(np.max(self.dof)) + 1
        self.rotational = np.zeros(self.size, bool)
        self.rotational[self.dof[:, 3:][self.dof[:, 3:] >= 0]] = True
        fixed = np.zeros(self.size, bool)
        for a in range(self.n):
            for c in range(6):
                if held_mask[a, c] and self.dof[a, c] >= 0:
                    fixed[self.dof[a, c]] = True
        self.fixed = fixed
        self.free = np.flatnonzero(~fixed)
        self.q = np.zeros(self.size)                      # the reference load, set by load_vector
        beams = [i for i, p in enumerate(model.props) if p.beam]
        bars = [i for i, p in enumerate(model.props) if not p.beam]
        self.beams = Beams(model, beams, local_matrices)
        self.bars = Bars(model, bars)
        self.lc = float(np.mean(model.lengths))
        # global unknowns of each element's end values
        if len(self.beams):
            self.beam_dofs = np.concatenate([self.dof[self.beams.start], self.dof[self.beams.end]], axis=1)
        if len(self.bars):
            self.bar_dofs = np.concatenate([self.dof[self.bars.start, :3], self.dof[self.bars.end, :3]], axis=1)
        # force scaling: moments / L_c; displacement scaling: rotations * L_c
        self.force_scale = np.where(self.rotational, 1.0 / self.lc, 1.0)
        self.disp_scale = np.where(self.rotational, self.lc, 1.0)
        self.ea_l0 = np.concatenate([self.beams.ea / self.beams.l0 if len(self.beams) else np.zeros(0),
                                     self.bars.ea / self.bars.l0 if len(self.bars) else np.zeros(0)])

    def evaluate(self, state, tangent=True):
        """(f_int (size,), K (size, size) dense or None, local results per element kind)."""
        x, rmat = state.x, state.rmat
        f = np.zeros(self.size)
        k = np.zeros((self.size, self.size)) if tangent else None
        local = {}
        if len(self.beams):
            fb, kb, local["beam"] = beam_forces(self.beams, x, rmat, tangent)
            np.add.at(f, self.beam_dofs, fb)
            if tangent:
                idx = self.beam_dofs
                np.add.at(k, (idx[:, :, None], idx[:, None, :]), kb)
        if len(self.bars):
            fr, kr, local["bar"] = bar_forces(self.bars, x, tangent)
            np.add.at(f, self.bar_dofs, fr)
            if tangent:
                idx = self.bar_dofs
                np.add.at(k, (idx[:, :, None], idx[:, None, :]), kr)
        return f, k, local

    def floors(self, state):
        """(F, increment floor): the rounding floors of the force and increment tests (amendment 2)."""
        x = state.x
        parts = []
        if len(self.beams):
            parts.append(np.maximum(np.abs(x[self.beams.start]).max(1), np.abs(x[self.beams.end]).max(1)))
        if len(self.bars):
            parts.append(np.maximum(np.abs(x[self.bars.start]).max(1), np.abs(x[self.bars.end]).max(1)))
        xe = np.concatenate(parts)
        return FLOOR_UNITS * EPS * float(self.ea_l0 @ xe), FLOOR_UNITS * EPS * float(np.abs(x).max())

    def scaled_force_norm(self, v):
        """‖v‖ of a full force vector (size,) with moments divided by L_c."""
        return float(np.linalg.norm(v * self.force_scale))

    def free_force_norm(self, r_free):
        return float(np.linalg.norm(r_free * self.force_scale[self.free]))

    def free_disp(self, d_free):
        """Scaled copy of a free-unknown displacement vector (rotations times L_c)."""
        return d_free * self.disp_scale[self.free]


class State:
    """Positions x (N, 3), unit quaternions (N, 4) and their rotation matrices."""

    def __init__(self, x, quat):
        self.x = x
        self.quat = quat
        self.rmat = rot.matrix_from_quaternion(quat)

    def copy(self):
        return State(self.x.copy(), self.quat.copy())


def update(system, state, delta_full):
    """The state after the correction delta_full (size,): translations added, rotations updated multiplicatively."""
    dof = system.dof
    x = state.x + delta_full[dof[:, :3]]
    spin = np.zeros((system.n, 3))
    has = dof[:, 3] >= 0
    spin[has] = delta_full[dof[has, 3:]]
    quat = rot.update_quaternion(state.quat, spin)
    return State(x, quat)


def max_spin(system, delta_full):
    dof = system.dof
    has = dof[:, 3] >= 0
    if not np.any(has):
        return 0.0
    return float(np.max(np.linalg.norm(delta_full[dof[has, 3:]], axis=1)))


def increment(system, state, start):
    """The scaled increment (free unknowns) from state ``start`` to ``state``: translations, and L_c times the
    rotation vector of each node's relative rotation (global axes)."""
    full = np.zeros(system.size)
    dof = system.dof
    full[dof[:, :3]] = state.x - start.x
    has = dof[:, 3] >= 0
    if np.any(has):
        rel = rot.quaternion_multiply(state.quat[has], rot.quaternion_inverse(start.quat[has]))
        full[dof[has, 3:]] = rot.rotation_vector_from_quaternion(rel)
    return (full * system.disp_scale)[system.free]
