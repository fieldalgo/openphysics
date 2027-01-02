# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Geometrically nonlinear 3D frames: the corotational beam and bar, and the Newton and arc-length path following.

Package-private; ``galerkin.frame3d.solve_frame_3d_nonlinear`` is the public entry and
docs/packages/galerkin/frame3d.md the contract. NumPy and SciPy only.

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

import logging
import math
import time

import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from . import _rotations as rot
from .core.eigen import arpack_rng, arpack_search
from .core.solve import diagonal_pivot_factor
from .core.solve import arpack_inverse, splu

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
#: a load-controlled step stands out when its secant displacement per unit load factor exceeds this times the larger
#: tangent rate ‖K⁻¹q‖ at its two ends (``secant_check``; chosen after measuring: at most 1.03 on smooth paths)
SECANT_RATIO = 1.5
#: a load-controlled step stands out when the state at its middle load is more than this fraction of the chord off
#: the chord's middle (``secant_check``; chosen after measuring: at most 0.23 on smooth paths, 0.36 to 0.5 across
#: the jumps measured)
MIDPOINT = 0.3
#: halvings of a step that stands out before it is reported as a jump
SECANT_DEPTH = 12
#: the out-of-plane rotation (rad) a moment-loaded node of a planar model may reach at a converged state
OUT_OF_PLANE = 1e-8
#: at most this many halvings of the arc length per step
MAX_CUTS = 10
#: an arc-length step whose chord makes more than this angle (rad) with the path's tangent at either end, in the
#: plane of (u, λ ‖K₀⁻¹q‖), or whose load factor moved against both tangents, is repeated at half the arc length
#: (``path_turn``; chosen after measuring at most 0.21 on the registered gates' paths)
MAX_TURN = 0.25
#: the default first arc length moves the largest scaled unknown of the first predictor by this fraction of the
#: frame's size (the diagonal of the box around its nodes); maximum ten times, minimum a thousandth of it
INITIAL_FRACTION = 0.01
#: the branch-continuity test of an arc-length step (``_continuous``) is made when the step's increment turns by more
#: than this angle (rad) from the previous step's ...
BRANCH_ANGLE = math.radians(30.0)
#: ... or when the corrector moved the predictor by more than this times the arc length
BRANCH_CORRECTOR = 0.5
#: the step passes when the state halfway along its chord lies within this fraction of the chord of the chord's
#: middle (the scaled arc-length norm, λ included)
BRANCH_MIDPOINT = 0.25
#: R4, the doubling-back test of an arc-length path (``_came_back``): a converged state i that lies within
#: DOUBLE_BACK_RADIUS ds_i of an earlier state j (ds_i the arc length of the step that reached i, the distance in the
#: scaled norm of (u, λ ‖K₀⁻¹q‖), ``path_turn``'s plane) ...
DOUBLE_BACK_RADIUS = 0.25
#: ... after the path went at least DOUBLE_BACK_LEAVE ds_i away from j in between ...
DOUBLE_BACK_LEAVE = 5.0
#: ... and at least this many states after j came back to it
DOUBLE_BACK_GAP = 3
#: (c): when R4 fires at state i, the path is run again from the start with half the step, up to RETURN_RERUN_STEPS i
#: states, to tell a closed loop from a path that doubled back: ``initial``, ``minimum`` and ``maximum`` are this times
#: the first run's first accepted arc length, its minimum and its largest accepted arc length (halving the options as
#: given can leave the path unchanged: a first step the path cut anyway, a maximum it never reached)
RETURN_RERUN_SCALE = 0.5
RETURN_RERUN_STEPS = 2

#: the engine's log (the rerun of (c) is logged here, at INFO)
LOG = logging.getLogger("galerkin.frame3d")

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
        # the mechanism test of galerkin.frame3d (set by it): on the undeformed tangent, the message or None; on a
        # Jacobi-scaled symmetric tangent, the message; and its pivot threshold
        self.mechanism_initial = None
        self.mechanism_message = None
        self.singular_pivot = 0.0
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
        self._assembly_pattern()

    def _assembly_pattern(self):
        """Where each entry of the element tangents goes in the free tangent K_ff: dense (nf, nf) up to DENSE_LIMIT
        free unknowns, else CSC with the pattern fixed here (duplicates summed, in element order either way)."""
        nf = len(self.free)
        pos = np.full(self.size, -1)
        pos[self.free] = np.arange(nf)
        rows, cols = [], []
        for idx in ([self.beam_dofs] if len(self.beams) else []) + ([self.bar_dofs] if len(self.bars) else []):
            m = idx.shape[1]
            rows.append(np.broadcast_to(idx[:, :, None], (len(idx), m, m)).ravel())
            cols.append(np.broadcast_to(idx[:, None, :], (len(idx), m, m)).ravel())
        rows = pos[np.concatenate(rows)] if rows else np.zeros(0, int)
        cols = pos[np.concatenate(cols)] if cols else np.zeros(0, int)
        keep = (rows >= 0) & (cols >= 0)
        self.dense = nf <= DENSE_LIMIT
        if self.dense:
            self._bins = nf * nf
            self._map = np.where(keep, rows * nf + cols, self._bins)
            return
        key = cols[keep].astype(np.int64) * nf + rows[keep]          # column-major: CSC order
        unique, inverse = np.unique(key, return_inverse=True)
        self._bins = len(unique)
        self._map = np.full(len(rows), self._bins)
        self._map[keep] = inverse
        self._indices = (unique % nf).astype(np.int32)
        self._indptr = np.zeros(nf + 1, np.int32)
        np.cumsum(np.bincount(unique // nf, minlength=nf), out=self._indptr[1:])

    def _assemble(self, values):
        data = np.bincount(self._map, weights=values, minlength=self._bins + 1)[:self._bins]
        nf = len(self.free)
        if self.dense:
            return data.reshape(nf, nf)
        return sp.csc_matrix((data, self._indices, self._indptr), shape=(nf, nf))

    def free_tangent(self, state):
        """(f_int (size,), K_ff the tangent on the free unknowns, local results): K_ff dense up to DENSE_LIMIT free
        unknowns, else sparse (CSC); no dense matrix of the free unknowns is made above the limit."""
        x, rmat = state.x, state.rmat
        f = np.zeros(self.size)
        local, parts = {}, []
        if len(self.beams):
            fb, kb, local["beam"] = beam_forces(self.beams, x, rmat, True)
            np.add.at(f, self.beam_dofs, fb)
            parts.append(kb.ravel())
        if len(self.bars):
            fr, kr, local["bar"] = bar_forces(self.bars, x, True)
            np.add.at(f, self.bar_dofs, fr)
            parts.append(kr.ravel())
        return f, self._assemble(np.concatenate(parts)), local

    def evaluate(self, state, tangent=True):
        """(f_int (size,), K (size, size) or None, local results per element kind): K dense when the free tangent is
        (``free_tangent``), else sparse (CSC). The path uses ``free_tangent``."""
        x, rmat = state.x, state.rmat
        f = np.zeros(self.size)
        if tangent and not self.dense:
            f, _, local = self.evaluate(state, tangent=False)
            parts, rows, cols = [], [], []
            if len(self.beams):
                parts.append(beam_forces(self.beams, x, rmat, True)[1].ravel())
                rows.append(np.repeat(self.beam_dofs, 12, axis=1).ravel())
                cols.append(np.tile(self.beam_dofs, (1, 12)).ravel())
            if len(self.bars):
                parts.append(bar_forces(self.bars, x, True)[1].ravel())
                rows.append(np.repeat(self.bar_dofs, 6, axis=1).ravel())
                cols.append(np.tile(self.bar_dofs, (1, 6)).ravel())
            k = sp.csc_matrix((np.concatenate(parts), (np.concatenate(rows), np.concatenate(cols))),
                              shape=(self.size, self.size))
            return f, k, local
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


# ------------------------------------------------------------------------------------------- factorization

#: factorizations of the tangent made so far in this process: the LU of K (``Factor``, also of the Jacobi-scaled
#: tangent of the mechanism test) and the LDLᵀ of its symmetric part (``inertia``). A cost measure, deterministic for
#: a given path; read it with ``factorization_count``.
_FACTORIZATIONS = [0]


def factorization_count():
    """The number of factorizations of a tangent made so far in this process (``_FACTORIZATIONS``)."""
    return _FACTORIZATIONS[0]


class Factor:
    """LU of the free tangent K_ff (dense when K_ff is a dense array, to DENSE_LIMIT unknowns; SuperLU when it is
    sparse) and its determinant's sign."""

    def __init__(self, kff):
        _FACTORIZATIONS[0] += 1
        self.n = kff.shape[0]
        self.dense = not sp.issparse(kff)
        if self.dense:
            self.lu = la.lu_factor(kff, check_finite=False)
            diag = np.diag(self.lu[0])
            swaps = int(np.sum(self.lu[1] != np.arange(self.n)))
            self.singular = not np.all(np.isfinite(diag)) or np.any(diag == 0)
            self.smallest_pivot = float(np.min(np.abs(diag))) if self.n else math.inf
            self.sign = int(np.prod(np.sign(diag)) * (-1) ** swaps) if not self.singular else 0
        else:
            self.lu = splu(kff.tocsc())
            diag = self.lu.U.diagonal()
            self.singular = np.any(diag == 0) or not np.all(np.isfinite(diag))
            self.smallest_pivot = float(np.min(np.abs(diag))) if self.n else math.inf
            parity = _parity(self.lu.perm_r) * _parity(self.lu.perm_c)
            self.sign = int(np.prod(np.sign(diag)) * parity) if not self.singular else 0

    def solve(self, b, transposed=False):
        if self.dense:
            return la.lu_solve(self.lu, b, trans=1 if transposed else 0, check_finite=False)
        return self.lu.solve(b, trans="T" if transposed else "N")


def _parity(perm):
    perm = np.asarray(perm).copy()
    seen = np.zeros(len(perm), bool)
    parity = 1
    for i in range(len(perm)):
        if seen[i]:
            continue
        j, length = i, 0
        while not seen[j]:
            seen[j] = True
            j = perm[j]
            length += 1
        if length % 2 == 0:
            parity = -parity
    return parity


def _dense(k):
    """A dense copy of a sparse matrix (callers use it only below their dense limits); a dense array as it is."""
    return k.toarray() if sp.issparse(k) else k


def _congruence(k, s):
    """S K S with S = diag(s), dense or sparse (CSC) as K."""
    if sp.issparse(k):
        d = sp.diags(s)
        return (d @ k @ d).tocsc()
    return k * s[:, None] * s[None, :]


def scaled_symmetric(system, kff):
    """K_s = S (K + Kᵀ)/2 S with S = 1 on translations and 1/L_c on rotations (a congruence: same inertia)."""
    s = system.force_scale[system.free]
    return _congruence(0.5 * (kff + kff.T), s)


def asymmetry(system, kff):
    s = system.force_scale[system.free]
    ks = _congruence(kff, s)
    if sp.issparse(ks):
        norm = float(spla.norm(ks))
        return float(spla.norm(ks - ks.T)) / norm if norm > 0 else 0.0
    norm = float(np.linalg.norm(ks))
    return float(np.linalg.norm(ks - ks.T)) / norm if norm > 0 else 0.0


def jacobi_scaled(kff):
    """J = S K S with S = |diag K|^(-1/2) (zero where the diagonal is zero): the Jacobi scaling of
    ``galerkin.frame3d``'s mechanism test, with a unit diagonal. Returns (J, s)."""
    d = np.abs(kff.diagonal())
    s = np.zeros_like(d)
    s[d > 0] = 1.0 / np.sqrt(d[d > 0])
    return _congruence(kff, s), s


#: a symmetric tangent with an eigenvalue |μ| ≤ CRITICAL ‖K_s‖∞, by a verified bound, is critical: the sign of that
#: eigenvalue is rounding, so above DENSE_LIMIT no count is given for it (amendment 1 of the sparse count)
CRITICAL = 1e-10
#: method B takes the eigenvalues nearest 0 in sets of this many, doubled until its stopping test holds
LANCZOS_FIRST = 12
#: method B's stopping test: the most negative eigenvalue found must reach λ_min (1 − LANCZOS_REACH)
LANCZOS_REACH = 1e-8
#: up to this many unknowns, method B takes all eigenvalues at once when the sets reach n − 2 (ARPACK takes at most
#: n − 2); above it, a count whose stopping test does not hold by then is an error
LANCZOS_ALL = 200
#: method B's direct question (``_missed``) is asked at most this many times; a count is given only when one of them
#: finds no further negative eigenvalue, else it is a CountError
DEFLATION_ROUNDS = 8
#: the Lanczos vectors of the direct question (ARPACK's ncv; its default, 20, did not converge on a few equal-block
#: development matrices whose smallest eigenvalues are close)
QUESTION_VECTORS = 40
#: K is symmetric to the engine's test when its relative asymmetry (``asymmetry``) is at most this (dead loads): then
#: the sign of det K from its LU is the sign of det K_s, and method B's count is checked against it
SYMMETRIC = 1e-8


class Count(int):
    """A negative-eigenvalue count (-1 when none is given) with the method that gave it ("dense", "ldl-diag",
    "lanczos") and ``critical`` True when the tangent is singular to rounding (no count given). Method B also
    records its smallest eigenvalue (``smallest``, NaN where it has none) and the questions of its completion that
    it asked (``questions``)."""

    def __new__(cls, value, method, critical=False):
        out = super().__new__(cls, value)
        out.method, out.critical = method, critical
        out.smallest, out.questions = math.nan, 0
        return out


class CountError(PathError):
    """Internal: method B could not verify a count (``indicators`` stops the path with the state named)."""


def _infinity_norm(k):
    return float(abs(k).sum(axis=1).max()) if k.shape[0] else 0.0


def _bound(ksym, vector):
    """‖K_s v‖ for a unit v: an upper bound on the smallest |eigenvalue| of K_s (verified, whatever v is)."""
    v = vector / np.linalg.norm(vector)
    return float(np.linalg.norm(ksym @ v))


def lanczos_count(ksym, sign=None):
    """Method B: the Lanczos count of a sparse symmetric matrix, as a Count, or CountError.

    λ_min by ``eigsh(which="SA", k=1)``; when λ_min ≥ 0 the first count is 0. Otherwise the k eigenvalues nearest 0
    (shift and invert at 0, one sparse LU), k = 12, 24, 48, … up to n − 2, until the most negative one found is at
    most λ_min (1 − 1e-8) and a positive one is found; their negative ones are the first count. Up to LANCZOS_ALL
    unknowns all eigenvalues are taken when k reaches n − 2 (a dense count, final). The state is critical (no count)
    when an eigenvector found gives ‖K_s v‖ ≤ CRITICAL ‖K_s‖∞.

    ARPACK can miss a copy of a repeated eigenvalue, and that stopping test still holds; a symmetric frame has
    repeated eigenvalues. Two checks complete the first count:

    a. The direct question (``_missed``): the smallest eigenvalue μ of K + τ V Vᵀ, V the orthonormalised
       eigenvectors of the negative eigenvalues found and τ = 2 |λ_min|. μ ≥ 0: no negative eigenvalue lies outside
       V's span, and the count stands. μ < 0: its eigenvector joins V, the count rises by one, τ is taken again from
       the smaller of λ_min and μ, and the question is asked again, at most DEFLATION_ROUNDS times (then a
       CountError). |μ| ≤ CRITICAL ‖K_s‖∞ is critical. The same question finds a λ_min that ARPACK settled above
       the smallest eigenvalue.
    b. The determinant's sign: when ``sign`` (±1, the sign of det K from the LU of the path, given only when K is
       symmetric to the engine's test, ``SYMMETRIC``) is given, (−1)^count must equal it, else CountError. That
       catches every odd number of missed eigenvalues. Without ``sign`` (a call of ``inertia`` or of this function
       with none, or a K that is not symmetric) the check is skipped.

    The count is still not a proof: an even number of missed eigenvalues that the question does not find within
    ARPACK's tolerance stays possible."""
    n = ksym.shape[0]
    norm = _infinity_norm(ksym)
    floor = CRITICAL * norm
    if n <= 2 or (n - 2 < LANCZOS_FIRST and n <= LANCZOS_ALL):
        return _signed(_all_count(ksym, floor), sign)
    ksym = sp.csc_matrix(ksym)
    v0 = np.random.default_rng(0).standard_normal(n)
    try:
        lam, vec = spla.eigsh(ksym, k=1, which="SA", v0=v0, **arpack_rng("eigsh"))
    except (spla.ArpackError, RuntimeError, ValueError) as exc:
        raise CountError(f"the smallest eigenvalue did not converge ({exc})") from None
    lam_min = float(lam[0])
    if not math.isfinite(lam_min):
        raise CountError("the smallest eigenvalue is not finite")
    if lam_min >= 0:
        if _bound(ksym, vec[:, 0]) <= floor:
            return Count(-1, "lanczos", True)
        return _complete(ksym, np.zeros((n, 0)), lam_min, floor, sign)
    _FACTORIZATIONS[0] += 1
    try:
        lu = splu(ksym)
    except RuntimeError as exc:
        if "singular" in str(exc):                     # exactly singular: critical
            return Count(-1, "lanczos", True)
        raise CountError(f"the factorization at 0 failed ({exc})") from None
    op = spla.LinearOperator((n, n), matvec=lu.solve, dtype=float)
    k = LANCZOS_FIRST
    while True:
        k = min(k, n - 2)
        try:
            vals, vecs = spla.eigsh(ksym, k=k, sigma=0.0, which="LM", OPinv=op, v0=v0, **arpack_rng("eigsh"))
        except (spla.ArpackError, RuntimeError, ValueError) as exc:
            raise CountError(f"the {k} eigenvalues nearest 0 did not converge ({exc})") from None
        if not np.all(np.isfinite(vals)):
            raise CountError(f"the {k} eigenvalues nearest 0 are not all finite")
        nearest = int(np.argmin(np.abs(vals)))
        if _bound(ksym, vecs[:, nearest]) <= floor:
            return Count(-1, "lanczos", True)
        negative = vals[vals < 0]
        if negative.size and negative.min() <= lam_min * (1.0 - LANCZOS_REACH) and np.any(vals > 0):
            return _complete(ksym, vecs[:, vals < 0], min(lam_min, float(negative.min())), floor, sign)
        if k == n - 2:
            if n <= LANCZOS_ALL:
                return _signed(_all_count(ksym, floor), sign)
            raise CountError(f"the {k} eigenvalues nearest 0 (n − 2) do not reach the smallest one, {lam_min:.6g}")
        k *= 2


def _complete(ksym, vectors, lam_min, floor, sign):
    """Method B's first count (the columns of ``vectors``, its negative eigenvectors) completed by the direct
    question (``_missed``, at most DEFLATION_ROUNDS times) and checked by the determinant's sign (``_signed``)."""
    v = np.linalg.qr(vectors)[0] if vectors.shape[1] else vectors
    count = v.shape[1]
    for question in range(DEFLATION_ROUNDS):
        mu, y = _missed(ksym, v, lam_min, question)
        if abs(mu) <= floor:
            out = Count(-1, "lanczos", True)
            out.questions = question + 1
            return out
        if mu >= 0:
            out = Count(count, "lanczos")
            out.smallest, out.questions = lam_min, question + 1
            return _signed(out, sign)
        y = y - v @ (v.T @ y)
        y_norm = float(np.linalg.norm(y))
        if not y_norm > 0:
            raise CountError(f"the direct question found a negative eigenvalue, {mu:.6g}, inside the span of those "
                             "already counted")
        v = np.column_stack([v, y / y_norm])
        count += 1
        lam_min = min(lam_min, mu)
    raise CountError(f"the direct question still found a negative eigenvalue after {DEFLATION_ROUNDS} rounds "
                     f"({count - DEFLATION_ROUNDS} found first, {DEFLATION_ROUNDS} more since)")


def _missed(ksym, v, lam_min, question):
    """(μ, unit eigenvector): the smallest eigenvalue of K + τ V Vᵀ, τ = 2 |λ_min| (V orthonormal, the negative
    eigenvectors counted so far), by ``eigsh(which="SA", k=1)`` from a start seeded by ``question``, ARPACK's default
    tolerance, QUESTION_VECTORS Lanczos vectors. Their negative eigenvalues move to λ + τ ≥ |λ_min| > 0, so a μ < 0
    belongs to an eigenvector they do not span."""
    n = ksym.shape[0]
    tau = 2.0 * abs(lam_min)
    if v.shape[1]:
        op = spla.LinearOperator((n, n), matvec=lambda x: ksym @ x + tau * (v @ (v.T @ x)), dtype=float)
    else:
        op = ksym
    v0 = np.random.default_rng((1, question)).standard_normal(n)
    try:
        mu, y = spla.eigsh(op, k=1, which="SA", v0=v0, ncv=min(n - 1, QUESTION_VECTORS), **arpack_rng("eigsh"))
    except (spla.ArpackError, RuntimeError, ValueError) as exc:
        raise CountError(f"the direct question did not converge ({exc})") from None
    mu = float(mu[0])
    if not math.isfinite(mu):
        raise CountError("the direct question's eigenvalue is not finite")
    return mu, np.ravel(y)


def _signed(count, sign):
    """The determinant's check of a count: CountError when ``sign`` (±1) is given and (−1)^count is not it."""
    if sign in (-1, 1) and count >= 0 and not count.critical and (-1) ** int(count) != sign:
        raise CountError(f"the count, {int(count)}, disagrees with the sign of det K, {sign:+d}, from its LU (an odd "
                         "number of negative eigenvalues would be missing)")
    return count


def _all_count(ksym, floor):
    """Every eigenvalue of a small matrix (method B's end, up to LANCZOS_ALL unknowns)."""
    w, v = la.eigh(_dense(ksym), check_finite=False)
    if w.size and _bound(ksym, v[:, int(np.argmin(np.abs(w)))]) <= floor:
        return Count(-1, "lanczos", True)
    return Count(int(np.sum(w < 0)), "lanczos")


def inertia(ksym, dense_limit=None, sign=None):
    """The number of negative eigenvalues of a symmetric matrix, as a Count. Up to DENSE_LIMIT unknowns
    (``dense_limit``, for tests) the negative pivots of the dense LDLᵀ (Sylvester's law; method "dense"). Above, the
    LDLᵀ with diagonal pivots when its checks accept it (``ldl_diagonal_count``, method "ldl-diag"), else the
    Lanczos count (``lanczos_count``, method "lanczos", completed by its direct question and, when ``sign`` is given,
    checked by the sign of det K): -1 with ``critical`` when the matrix is singular to rounding, CountError when
    the count cannot be verified. ``sign`` is used by method B only; without it B's determinant check is skipped."""
    n = ksym.shape[0]
    if n == 0:
        return Count(0, "dense")
    if n <= (DENSE_LIMIT if dense_limit is None else dense_limit):
        _FACTORIZATIONS[0] += 1
        _, d, _ = la.ldl(_dense(ksym), lower=True, check_finite=False)
        sub = np.diag(d, -1)
        count, i = 0, 0
        while i < n:
            if i + 1 < n and sub[i] != 0.0:
                count += int(np.sum(np.linalg.eigvalsh(d[i:i + 2, i:i + 2]) < 0))
                i += 2
            else:
                count += int(d[i, i] < 0)
                i += 1
        return Count(count, "dense")
    return ldl_diagonal_count(ksym, sign)


def ldl_diagonal_count(ksym, sign=None):
    """Method A, then B: the negative pivots of an LDLᵀ with diagonal pivots (``core.solve.diagonal_pivot_factor``,
    method "ldl-diag") when its acceptance checks pass, else the Lanczos count (``lanczos_count``, given ``sign``). An
    accepted factor's state is critical (no count) when four steps of inverse iteration with it give a unit v with
    ‖K_s v‖ ≤ CRITICAL ‖K_s‖∞."""
    ksym = sp.csc_matrix(ksym)
    _FACTORIZATIONS[0] += 1
    fac = diagonal_pivot_factor(ksym)
    if not fac.accepted:
        return lanczos_count(ksym, sign)
    v = np.random.default_rng(1).standard_normal(ksym.shape[0])
    for _ in range(4):
        v = fac.lu.solve(v)
        v /= np.linalg.norm(v)
    if _bound(ksym, v) <= CRITICAL * _infinity_norm(ksym):
        return Count(-1, "ldl-diag", True)
    return Count(int(np.sum(fac.pivots < 0)), "ldl-diag")


def smallest_eigenvalue(ksym):
    """The eigenvalue of smallest magnitude of a symmetric matrix (signed)."""
    n = ksym.shape[0]
    if n <= 400:
        w = la.eigvalsh(_dense(ksym), check_finite=False)
    else:
        matrix = sp.csc_matrix(ksym)
        w = arpack_search(spla.eigsh, matrix, k=min(4, n - 2), sigma=0.0, which="LM",
                          OPinv=arpack_inverse(matrix, sigma=0.0, hermitian=True),
                          v0=np.random.default_rng(0).standard_normal(n), return_eigenvectors=False,
                          **arpack_rng("eigsh"))
    return float(w[np.argmin(np.abs(w))])


def null_vectors(factor, size, iterations=4):
    """Right and left near-null vectors of a nearly singular K by inverse iteration with its LU (unit norm)."""
    rng = np.random.default_rng(1)
    right = rng.standard_normal(size)
    left = rng.standard_normal(size)
    for _ in range(iterations):
        right = factor.solve(right)
        right /= np.linalg.norm(right)
        left = factor.solve(left, transposed=True)
        left /= np.linalg.norm(left)
    return right, left


# ------------------------------------------------------------------------------------------- loads

#: the sign the nodal moments enter the load vector with (+1; a check may flip it to see a gate catch it)
MOMENT_SIGN = 1.0


def load_vector(system, force, moment):
    """The reference load q (size,): dead forces on the translations and fixed-axis moments on the spins."""
    q = np.zeros(system.size)
    dof = system.dof
    q[dof[:, :3]] += force
    has = dof[:, 3] >= 0
    q[dof[has, 3:]] += MOMENT_SIGN * moment[has]
    return q


# ------------------------------------------------------------------------------------------- Newton

class Converged:
    """A converged state with its tangent: what the path records and the next step starts from."""

    def __init__(self, state, load_factor, f, k, local, iterations, history, floors):
        self.state = state
        self.load_factor = float(load_factor)
        self.f = f
        self.k = k
        self.local = local
        self.iterations = iterations
        self.history = np.asarray(history, float)
        self.floors = floors
        self.factor = None
        self.rate = None
        self.tangent = None
        self.count = -1
        self.count_determined = False
        self.inertia_method = ""
        self.near_singular = False
        self.sign = 0
        self.asymmetry = math.nan

    def free_factor(self, system):
        if self.factor is None:
            self.factor = Factor(self.k)
        return self.factor


def check_local(system, local):
    if "beam" in local:
        th = local["beam"]["rotations"]
        big = float(np.max(np.linalg.norm(th.reshape(-1, 2, 3), axis=2))) if th.size else 0.0
        if big > LOCAL_ROTATION_LIMIT:
            raise PathError(f"a beam's local end rotation reached {big:.3g} rad, above the registered limit pi/2: "
                            "refine the mesh")


def _converged(system, state, f, r_free, delta_free, tol):
    res = system.free_force_norm(r_free)
    scale = system.scaled_force_norm(system.q) + system.scaled_force_norm(f)
    force_floor, inc_floor = system.floors(state)
    inc = float(np.linalg.norm(system.free_disp(delta_free)))
    ok = res <= tol * scale + force_floor and inc <= INCREMENT_TOLERANCE * system.lc + inc_floor
    return ok, res, (force_floor, inc_floor)


def newton_load(system, start, load_factor, tol, limit):
    """Newton at a fixed load factor from a converged state; PathError if it does not converge."""
    state = start.state
    f, k = start.f, start.k
    r = f - load_factor * system.q
    history = [system.free_force_norm(r[system.free])]
    for it in range(1, limit + 1):
        fac = start.free_factor(system) if it == 1 else Factor(k)
        if fac.singular:
            raise PathError("the tangent is singular")
        delta = np.zeros(system.size)
        delta[system.free] = -fac.solve(r[system.free])
        if not np.all(np.isfinite(delta)):
            raise PathError("the Newton correction is not finite")
        if max_spin(system, delta) >= SPIN_LIMIT:
            raise PathError("a Newton correction rotates a node by pi or more")
        state = update(system, state, delta)
        f, k, local = system.free_tangent(state)
        check_local(system, local)
        r = f - load_factor * system.q
        ok, res, floors = _converged(system, state, f, r[system.free], delta[system.free], tol)
        history.append(res)
        if ok:
            return Converged(state, load_factor, f, k, local, it, history, floors)
    raise PathError(f"Newton did not converge in {limit} iterations (scaled residual {history[-1]:.3e})")


def choose_root(roots, base, duq, reference):
    """The root whose increment base + δλ duq makes the smallest angle with the reference increment."""
    return max(roots, key=lambda r: float((base + r * duq) @ reference))


def arc_step(system, start, ds, previous, tol, limit):
    """One step of Crisfield's cylindrical arc length (‖Δu‖ = ds on the scaled increment, no load term) from a
    converged state; ``previous`` is the previous converged scaled increment (None on the first step)."""
    free = system.free
    qf = system.q[free]
    fac = start.free_factor(system)
    if fac.singular:
        raise PathError("the tangent is singular at the start of the step")
    duq = fac.solve(qf)
    duq_s = system.free_disp(duq)
    norm = float(np.linalg.norm(duq_s))
    if not (norm > 0 and math.isfinite(norm)):
        raise PathError("the tangent displacement under the reference load is zero or not finite")
    sign = 1.0
    if previous is not None:
        sign = 1.0 if float(duq_s @ previous) >= 0 else -1.0
    dlam = sign * ds / norm
    delta = np.zeros(system.size)
    delta[free] = dlam * duq
    if max_spin(system, delta) >= SPIN_LIMIT:
        raise PathError("the predictor rotates a node by pi or more")
    reference = previous if previous is not None else system.free_disp(delta[free])
    predictor = system.free_disp(delta[free])
    state = update(system, start.state, delta)
    lam = start.load_factor + dlam
    history = []
    for it in range(0, limit + 1):
        f, k, local = system.free_tangent(state)
        check_local(system, local)
        r = f - lam * system.q
        if it > 0:
            ok, res, floors = _converged(system, state, f, r[free], delta[free], tol)
            history.append(res)
            if ok:
                conv = Converged(state, lam, f, k, local, it, history, floors)
                conv.predictor = predictor
                return conv
        else:
            history.append(system.free_force_norm(r[free]))
        if it == limit:
            break
        fac = Factor(k)
        if fac.singular:
            raise PathError("the tangent is singular")
        dur = -fac.solve(r[free])
        duq = fac.solve(qf)
        du = increment(system, state, start.state)
        dur_s, duq_s = system.free_disp(dur), system.free_disp(duq)
        base = du + dur_s
        a = float(duq_s @ duq_s)
        b = 2.0 * float(duq_s @ base)
        c = float(base @ base) - ds * ds
        disc = b * b - 4.0 * a * c
        if not (a > 0 and disc >= 0 and math.isfinite(disc)):
            raise PathError("the arc-length equation has no real root")
        sq = math.sqrt(disc)
        roots = ((-b + sq) / (2.0 * a), (-b - sq) / (2.0 * a))
        root = choose_root(roots, base, duq_s, reference)
        delta = np.zeros(system.size)
        delta[free] = dur + root * duq
        if not np.all(np.isfinite(delta)):
            raise PathError("the Newton correction is not finite")
        if max_spin(system, delta) >= SPIN_LIMIT:
            raise PathError("a Newton correction rotates a node by pi or more")
        state = update(system, state, delta)
        lam += root
    raise PathError(f"the arc-length step did not converge in {limit} iterations")


# ------------------------------------------------------------------------------------------- indicators

def indicators(system, conv, enabled):
    """Fill the converged state's negative-eigenvalue count of K_s, the sign of det K and the asymmetry. When K is
    symmetric to ``SYMMETRIC`` the sign is passed to the count, and method B's count must agree with it."""
    kff = conv.k
    conv.asymmetry = asymmetry(system, kff)
    if not enabled:
        return
    conv.sign = conv.free_factor(system).sign
    try:
        count = inertia(scaled_symmetric(system, kff), sign=conv.sign if conv.asymmetry <= SYMMETRIC else None)
    except CountError as exc:
        raise StateError(f"the negative-eigenvalue count of the symmetric tangent at the converged state at load "
                         f"factor {conv.load_factor:.9g} could not be verified: {exc}; no count is guessed (the "
                         "states before it are in the error's path)") from None
    conv.count = int(count)
    conv.count_determined = conv.count >= 0
    conv.inertia_method = getattr(count, "method", "")
    conv.near_singular = bool(getattr(count, "critical", False))


def check_singular(system, conv):
    """StateError when a recorded converged state's tangent is singular by ``galerkin.frame3d``'s mechanism test:
    a pivot of the Jacobi-scaled tangent (unit diagonal) at or below its threshold. The tangent K itself is tested,
    by its LU (with fixed-axis moments K is not symmetric, and its symmetric part may be singular where K is not).
    The motions are named from the Jacobi-scaled symmetric part when K is symmetric to 1e-8 (dead loads), else
    from JᵀJ, whose null vectors are K's right null vectors."""
    if system.singular_pivot <= 0.0:
        return
    kff = conv.k
    jac, s = jacobi_scaled(kff)
    pivot = 0.0 if np.any(s == 0) else Factor(jac).smallest_pivot
    if pivot <= system.singular_pivot:
        if system.mechanism_message is None:
            why = "singular"
        elif conv.asymmetry <= SYMMETRIC:
            why = system.mechanism_message(0.5 * (jac + jac.T))
        else:
            jtj = jac.T @ jac
            why = system.mechanism_message(jtj / max(float(abs(jtj).sum(axis=1).max()), 1e-300))
        raise StateError(f"the tangent stiffness at the converged state at load factor {conv.load_factor:.9g} is "
                         f"singular by the linear solver's mechanism test ({why}); the path cannot be continued "
                         "from it (the state is in the error's path)")


def changed(a, b):
    """The critical-point indicators differ between two states: the count of K_s (when both are determined) or the
    sign of det K."""
    if a.count < 0 or b.count < 0:
        return a.sign != b.sign
    return a.count != b.count or a.sign != b.sign


def disagree(a, b):
    """The two indicators disagree: the count changed by an odd number while det kept its sign, or the reverse."""
    if a.count < 0 or b.count < 0:
        return False
    return ((b.count - a.count) % 2 == 1) != (a.sign != b.sign)


def classify(system, conv):
    """(kind, |ψᵀq|/(‖ψ‖‖q‖), right null vector, left null vector) at a near-singular converged state; ψ the left
    null vector of K (scaled unknowns: rotations times L_c, moments over L_c)."""
    fac = conv.free_factor(system)
    right, left = null_vectors(fac, len(system.free))
    s = system.force_scale[system.free]
    q_s = system.q[system.free] * s
    psi = left / s
    phi = right / s
    projection = abs(float(psi @ q_s)) / (np.linalg.norm(psi) * np.linalg.norm(q_s))
    kind = "limit" if projection > LIMIT_PROJECTION else "bifurcation"
    return kind, projection, phi / np.linalg.norm(phi), psi / np.linalg.norm(psi)


def smallest_at(system, conv):
    return smallest_eigenvalue(scaled_symmetric(system, conv.k))


#: free unknowns up to which a critical point's crossing eigenpair is taken from a dense eigendecomposition
CROSSING_LIMIT = 1000


def crossing_eigenpair(system, conv, index):
    """The eigenvalue and unit eigenvector number ``index`` (ascending) of K_s at a converged state."""
    w, v = la.eigh(_dense(scaled_symmetric(system, conv.k)), check_finite=False)
    return float(w[index]), v[:, index]


def classify_crossing(system, vector):
    """(kind, projection, φ, ψ) from the eigenvector of K_s that crossed zero, for a symmetric K (then it is the
    left and the right near-null vector): robust when the bracket is wide and another eigenvalue is smaller."""
    s = system.force_scale[system.free]
    q_s = system.q[system.free] * s
    projection = abs(float(vector @ q_s)) / (np.linalg.norm(vector) * np.linalg.norm(q_s))
    kind = "limit" if projection > LIMIT_PROJECTION else "bifurcation"
    unit = vector / np.linalg.norm(vector)
    return kind, projection, unit, unit


def place(system, a, b, tol, limit):
    """Bisection on the arc length between the converged states a and b whose indicators differ, until the bracket
    is at most PLACEMENT L_c in scaled displacement. Returns (lower state, upper state, bracket width, solves, None),
    or, when a bisection step fails, the bracket reached so far with the reason in place of None. (Near a
    bifurcation of a symmetric model the tangent is nearly singular along the buckling mode, so the rounding of
    the internal force, amplified by it, keeps the Newton correction above the increment test.)"""
    direction = increment(system, b.state, a.state)
    s_lo, s_hi = 0.0, float(np.linalg.norm(direction))
    lo, hi = a, b
    solves = 0
    while s_hi - s_lo > PLACEMENT * system.lc:
        s = 0.5 * (s_lo + s_hi)
        try:
            c = arc_step(system, a, s, direction, tol, limit)
        except StateError:
            raise
        except PathError as exc:
            return lo, hi, s_hi - s_lo, solves, str(exc)
        solves += 1
        indicators(system, c, True)
        if not changed(a, c):
            lo, s_lo = c, s
        else:
            hi, s_hi = c, s
    return lo, hi, s_hi - s_lo, solves, None


# ------------------------------------------------------------------------------------------- the path

def unwrap(previous, quat):
    """Rotation vectors (N, 3) of ``quat`` continued from ``previous``: of the vectors (a + 2πm) n that give the
    rotation, the one nearest the previous state's."""
    theta = rot.rotation_vector_from_quaternion(quat)
    a = np.linalg.norm(theta, axis=1)
    pa = np.linalg.norm(previous, axis=1)
    tiny = a < 1e-12
    axis = np.where(tiny[:, None], previous / np.where(pa > 0, pa, 1.0)[:, None], theta / np.where(tiny, 1.0, a)[:, None])
    along = np.sum(previous * axis, axis=1)
    m = np.round((along - a) / (2.0 * math.pi))
    return (a + 2.0 * math.pi * m)[:, None] * axis


class Run:
    """The converged path, the critical points and the warnings of one solve."""

    def __init__(self):
        self.records = []
        self.points = []
        self.warnings = []
        self.disagreement = []
        self.error = None
        self.stop_reason = "load_factors"
        self.returned = None              # R4's (i, j, d, far, ds), when an arc-length state came back
        self.scale = None                 # ‖K₀⁻¹q‖ (scaled), R4's load-factor scale
        self.arc_lengths = []             # the arc length of each accepted arc-length step
        self.minimum = None               # the minimum arc length of the path
        self.return_warning = None        # the index of its warning in ``warnings``

    def append(self, system, conv):
        if self.records:
            conv.rotvec = unwrap(self.records[-1].rotvec, conv.state.quat)
            self.disagreement.append(disagree(self.records[-1], conv))
        else:
            conv.rotvec = np.zeros((system.n, 3))
            self.disagreement.append(False)
        self.records.append(conv)
        if len(self.records) > 1:
            # the path goes on from the last state only: the tangent and the factorization of the one before are
            # released (they are not part of the result)
            self.records[-2].k = self.records[-2].factor = None


def run(system, *, control, load_factors, arc, tol, limit, critical, check_state, on_state=None):
    """Follow the path; returns a Run (its ``error`` set to the PathError that stopped it, if any)."""
    out = Run()
    x0 = system.x0.copy()
    quat0 = np.tile([1.0, 0.0, 0.0, 0.0], (system.n, 1))
    s0 = State(x0, quat0)
    f, k, local = system.free_tangent(s0)
    c0 = Converged(s0, 0.0, f, k, local, 0, [system.free_force_norm(f[system.free])], system.floors(s0))
    out.append(system, c0)
    system.start = c0
    try:
        if system.mechanism_initial is not None:
            why = system.mechanism_initial(c0.k)
            if why is not None:
                raise PathError(why)
        indicators(system, c0, critical)
        fac = c0.free_factor(system)
        if fac.singular:
            raise PathError("the frame is a mechanism or not supported enough (the undeformed tangent is singular)")
        linear = float(np.linalg.norm(system.free_disp(fac.solve(system.q[system.free]))))
        out.scale = linear
        if control == "load":
            _load_path(system, out, load_factors, linear, tol, limit, critical, check_state, on_state)
        else:
            _arc_path(system, out, arc, linear, tol, limit, critical, check_state, on_state)
    except PathError as exc:
        out.error = exc
        out.stop_reason = "error"
    return out


def tangent_vector(system, conv):
    """du/dλ = K⁻¹q (scaled, free unknowns) at a converged state (None when K is singular)."""
    if conv.rate is None:
        fac = conv.free_factor(system)
        if fac.singular:
            conv.tangent, conv.rate = None, math.inf
        else:
            conv.tangent = system.free_disp(fac.solve(system.q[system.free]))
            conv.rate = float(np.linalg.norm(conv.tangent))
    return conv.tangent


def tangent_rate(system, conv):
    """‖du/dλ‖ = ‖K⁻¹q‖ (scaled) at a converged state: the tangent's displacement per unit load factor."""
    tangent_vector(system, conv)
    return conv.rate


def path_turn(system, a, c, sign, scale):
    """The turn of an arc-length step from a to c in the plane of (u, μ), μ = λ ‖K₀⁻¹q‖ (a length, so the measure
    does not depend on the size of q): (the angle between the chord and the path's tangent at a, the same at c,
    True when λ moved against the sense of both tangents). The tangent is ±(K⁻¹q, ‖K₀⁻¹q‖), at a with the
    predictor's sign, at c with the sign that keeps its u part along the chord."""
    va, vc = tangent_vector(system, a), tangent_vector(system, c)
    du = increment(system, c.state, a.state)
    if va is None or vc is None:
        return math.pi, math.pi, False
    chord = np.append(du, (c.load_factor - a.load_factor) * scale)
    sign_c = 1.0 if float(vc @ du) >= 0 else -1.0
    ta = sign * np.append(va, scale)
    tc = sign_c * np.append(vc, scale)

    def angle(x, y):
        return math.acos(min(1.0, max(-1.0, float(x @ y) / (np.linalg.norm(x) * np.linalg.norm(y)))))

    against = sign == sign_c and (c.load_factor - a.load_factor) * sign < 0
    return angle(chord, ta), angle(chord, tc), against


def secant_check(system, a, c, tol, limit, depth=0):
    """None when the load-controlled step from a to c is a continuous piece of one branch, else why it is not.

    The step is solved again to its middle load from a (state m). It is accepted as continuous when (i) m lies near
    the middle of the chord, ‖Δu_m − Δu_c/2‖ ≤ MIDPOINT ‖Δu_c‖, and (ii) the secant rate ‖Δu_c‖/|Δλ| is at most
    SECANT_RATIO times the larger tangent rate ‖K⁻¹q‖ at a and c. On a branch u(λ), (i) tends to 0 as the step
    shrinks, and stays at most 0.21 on the approach to a limit point (u ∝ √(λ* − λ)); (ii) holds with ratio 1
    whenever ‖du/dλ‖ is monotone in the step (the chord is at most the integral of ‖du/dλ‖). A jump keeps m on
    one side of it, (i) ≈ 0.5, and the secant rate of the piece that holds it doubles with every halving. A step
    that fails either test is repeated in two halves (a to m, and m on to c's load, which must end at c), each
    tested the same way, to SECANT_DEPTH halvings; a piece that still fails then, a half step that does not
    converge, or halves that end elsewhere than c, report the jump."""
    dlam = abs(c.load_factor - a.load_factor)
    duc = increment(system, c.state, a.state)
    chord = float(np.linalg.norm(duc))
    span = f"between load factors {a.load_factor:.9g} and {c.load_factor:.9g}"
    mid = 0.5 * (a.load_factor + c.load_factor)
    try:
        m = newton_load(system, a, mid, tol, limit)
    except PathError as exc:
        return f"{span} the step converged, but its first half did not ({exc})"
    off = float(np.linalg.norm(increment(system, m.state, a.state) - 0.5 * duc)) / max(chord, 1e-300)
    ratio = chord / dlam / max(tangent_rate(system, a), tangent_rate(system, c))
    if off <= MIDPOINT and ratio <= SECANT_RATIO:
        return None
    if depth == SECANT_DEPTH:
        return (f"{span}, after {SECANT_DEPTH} halvings of the step, the state at the middle load is "
                f"{off:.2f} of the chord off its middle and the displacement per unit load factor is {ratio:.3g} "
                "times the tangent's at the ends")
    try:
        c2 = newton_load(system, m, c.load_factor, tol, limit)
    except PathError as exc:
        return f"{span} the step converged, but its second half did not ({exc})"
    if float(np.linalg.norm(increment(system, c2.state, c.state))) > 1e-6 * chord + 1e-9 * system.lc:
        return f"{span} the step in two halves ends in another state than the step itself"
    return (secant_check(system, a, m, tol, limit, depth + 1)
            or secant_check(system, m, c2, tol, limit, depth + 1))


def _caller_stop(out, on_state):
    """True when ``on_state`` (given) asks to end the path after the state just kept: stop_reason "caller"."""
    if on_state is None:
        return False
    words = on_state(len(out.records) - 1, float(out.records[-1].load_factor))
    if words is None:
        return False
    if not isinstance(words, str) or not words:
        raise TypeError(f"on_state must return None or a non-empty str (got {words!r})")
    out.stop_reason = "caller"
    return True


def _load_path(system, out, load_factors, linear, tol, limit, critical, check_state, on_state=None):
    rate_prev = linear                                    # the first linear increment per unit load factor
    for i, lam in enumerate(load_factors):
        a = out.records[-1]
        try:
            c = newton_load(system, a, lam, tol, limit)
        except PathError as exc:
            raise PathError(f"load factor {lam:.9g}: {exc}") from None
        check_state(c)
        indicators(system, c, critical)
        dlam = abs(lam - a.load_factor)
        rate = float(np.linalg.norm(increment(system, c.state, a.state))) / dlam
        if rate > JUMP_RATIO * rate_prev:
            out.warnings.append(f"load factor {lam:.9g}: the displacement increment per unit load factor is "
                                f"{rate / rate_prev:.3g} times the previous one; the step may have jumped to another "
                                "branch of the path (use control='arc_length')")
        if critical and changed(a, c):
            out.warnings.append(f"load factor {lam:.9g}: the critical-point indicators changed since load factor "
                                f"{a.load_factor:.9g} (negative eigenvalues of the symmetric tangent {a.count} -> "
                                f"{c.count}, sign of det K {a.sign} -> {c.sign}): a critical point was passed under "
                                "load control (use control='arc_length')")
        jump = secant_check(system, a, c, tol, limit)
        if jump is not None:
            out.warnings.append(f"load factor {lam:.9g}: the path jumped: {jump}; the step left the branch it "
                                "started on (snap-through or another branch; use control='arc_length')")
        rate_prev = rate
        out.append(system, c)
        check_singular(system, c)
        if i + 1 == len(load_factors):
            if on_state is not None:
                on_state(len(out.records) - 1, float(c.load_factor))     # progress only: the path is complete
            return
        if _caller_stop(out, on_state):
            return


def default_arc_length(system):
    """Δs₀ = INITIAL_FRACTION D ‖v₀‖/‖v₀‖_∞, v₀ = K₀⁻¹q scaled, D the diagonal of the box around the nodes: the first
    predictor moves the largest scaled unknown by INITIAL_FRACTION D. It depends on the direction of q only, not on
    its size, and not on how finely the members are divided (the ratio of the norms takes the number of unknowns
    out)."""
    v0 = tangent_vector(system, system.start)
    size = float(np.linalg.norm(np.ptp(system.x0, axis=0)))
    return INITIAL_FRACTION * size * float(np.linalg.norm(v0)) / float(np.max(np.abs(v0)))


def _halfway(system, a, c, tol, limit):
    """True when an arc-length step from a, half the chord to c long along the chord, converges: the first state the
    placement of a critical point between a and c bisects to (``place``)."""
    direction = increment(system, c.state, a.state)
    try:
        arc_step(system, a, 0.5 * float(np.linalg.norm(direction)), direction, tol, limit)
    except StateError:
        raise
    except PathError:
        return False
    return True


#: branch-continuity tests made so far in this process (``_continuous``), for measurements
_BRANCH_TESTS = [0]


def branch_test_count():
    """The number of branch-continuity tests made so far in this process."""
    return _BRANCH_TESTS[0]


def _branch_test_due(system, c, ds, previous):
    """True when the arc-length step to c turned by more than BRANCH_ANGLE from the previous step's increment, or
    its corrector moved the predictor by more than BRANCH_CORRECTOR ds (scaled displacement)."""
    du = increment(system, c.state, c.start_state)
    if np.linalg.norm(du - c.predictor) > BRANCH_CORRECTOR * ds:
        return True
    if previous is None:
        return False
    cos = float(du @ previous) / max(float(np.linalg.norm(du) * np.linalg.norm(previous)), 1e-300)
    return math.acos(min(1.0, max(-1.0, cos))) > BRANCH_ANGLE


def _continuous(system, a, c, scale, tol, limit):
    """The branch-continuity test of the arc-length step a -> c: an arc-length step from a, half the chord long along
    the chord, must converge to a state h with ‖h − (a + c)/2‖ ≤ BRANCH_MIDPOINT ‖c − a‖, in the plane of
    (u, λ ‖K₀⁻¹q‖) (``path_turn``'s scaled norm). A sign, not a proof: a step that passes can still have changed
    branch."""
    _BRANCH_TESTS[0] += 1
    chord_u = increment(system, c.state, a.state)
    try:
        h = arc_step(system, a, 0.5 * float(np.linalg.norm(chord_u)), chord_u, tol, limit)
    except StateError:
        raise
    except PathError:
        return False
    chord = np.append(chord_u, (c.load_factor - a.load_factor) * scale)
    off = np.append(increment(system, h.state, a.state) - 0.5 * chord_u,
                    (h.load_factor - a.load_factor - 0.5 * (c.load_factor - a.load_factor)) * scale)
    return float(np.linalg.norm(off)) <= BRANCH_MIDPOINT * float(np.linalg.norm(chord))


def _state_distance(system, a, b, scale):
    """The distance of the converged states a and b in the scaled norm of (u, λ ‖K₀⁻¹q‖), ``path_turn``'s plane."""
    du = increment(system, a.state, b.state)
    return math.hypot(float(np.linalg.norm(du)), (a.load_factor - b.load_factor) * scale)


class _Returns:
    """R4 of an arc-length path: the first converged state i that has an earlier state j with d(i, j) ≤
    DOUBLE_BACK_RADIUS ds_i, i − j ≥ DOUBLE_BACK_GAP and some state k between them with d(k, j) ≥ DOUBLE_BACK_LEAVE
    ds_i (ds_i = ‖u_i − u_{i−1}‖, the arc length of the step that reached i); of those j the nearest to i is named
    (the earliest on a tie). Candidates are first those with |λ_i − λ_j| ‖K₀⁻¹q‖ ≤ DOUBLE_BACK_RADIUS ds_i. Found at
    most once per path; it uses no factorization."""

    def __init__(self, scale):
        self.scale = scale
        self.lam = np.zeros(64)
        self.found = None

    def check(self, system, records):
        i = len(records) - 1
        if i >= self.lam.size:
            self.lam = np.concatenate([self.lam, np.zeros(self.lam.size)])
        self.lam[i] = records[i].load_factor
        if self.found is not None or i < DOUBLE_BACK_GAP:
            return None
        c = records[i]
        ds = float(np.linalg.norm(increment(system, c.state, records[i - 1].state)))
        radius = DOUBLE_BACK_RADIUS * ds
        if not radius > 0:
            return None
        early = self.lam[:i - DOUBLE_BACK_GAP + 1]
        best = None
        for j in np.flatnonzero(np.abs(early - c.load_factor) * self.scale <= radius):
            j = int(j)
            b = records[j]
            close = _state_distance(system, c, b, self.scale)
            if close > radius or (best is not None and close >= best[2]):
                continue
            far = 0.0
            for k in range(j + 1, i):
                far = max(far, _state_distance(system, records[k], b, self.scale))
                if far >= DOUBLE_BACK_LEAVE * ds:
                    best = (i, j, close, far, ds)
                    break
        if best is not None:
            self.found = best
        return best


def _arc_path(system, out, arc, linear, tol, limit, critical, check_state, on_state=None):
    ds = arc["initial"] if arc["initial"] is not None else default_arc_length(system)
    ds_min = arc["minimum"] if arc["minimum"] is not None else 1e-3 * ds
    ds_max = arc["maximum"] if arc["maximum"] is not None else 10.0 * ds
    ds = min(max(ds, ds_min), ds_max)
    out.minimum = ds_min
    desired = arc["desired_iterations"]
    previous = None
    returns = _Returns(linear)
    stops = []
    if arc["stop_load_factor"] is not None:
        stops.append(("stop_load_factor", lambda conv: conv.load_factor, arc["stop_load_factor"]))
    if arc["stop_displacement"] is not None:
        node, comp, value = arc["stop_displacement"]
        stops.append(("stop_displacement", lambda conv: float(conv.state.x[node, comp] - system.x0[node, comp]),
                      value))
    for _ in range(arc["max_steps"]):
        a = out.records[-1]
        sign = 1.0
        if previous is not None:
            sign = 1.0 if float(tangent_vector(system, a) @ previous) >= 0 else -1.0
        cuts = 0
        while True:
            try:
                c = arc_step(system, a, ds, previous, tol, limit)
            except StateError:
                raise
            except PathError as exc:
                cuts += 1
                if cuts > MAX_CUTS:
                    raise PathError(f"arc-length step {len(out.records)}: {exc} (after {MAX_CUTS} halvings of the "
                                    f"arc length, down to {ds:.3e})") from None
                ds *= 0.5
                continue
            turn_a, turn_c, against = path_turn(system, a, c, sign, linear)
            if (max(turn_a, turn_c) > MAX_TURN or against) and ds > ds_min:
                ds = max(0.5 * ds, ds_min)              # the step turned too far: repeat it shorter
                continue
            if critical and ds > ds_min:
                indicators(system, c, critical)
                if min(a.count, c.count) >= 0 and abs(c.count - a.count) >= 2:
                    ds = max(0.5 * ds, ds_min)          # two or more crossings: repeat it shorter to separate them
                    continue
                if changed(a, c) and not _halfway(system, a, c, tol, limit):
                    ds = max(0.5 * ds, ds_min)          # no state halfway along the chord: repeat it shorter
                    continue
            c.start_state = a.state
            if _branch_test_due(system, c, ds, previous) and not _continuous(system, a, c, linear, tol, limit):
                if ds > ds_min:
                    ds = max(0.5 * ds, ds_min)          # no state near the chord's middle: repeat it shorter
                    continue
                out.warnings.append(f"arc-length step {len(out.records)} between load factors {a.load_factor:.9g} "
                                    f"and {c.load_factor:.9g}: at the minimum arc length {ds:.3e} no state lies "
                                    "near the middle of its chord (the branch-continuity test failed); the step "
                                    "may have changed branch")
            break
        out.arc_lengths.append(ds)
        reached = None
        for name, measure, target in stops:
            if _past(measure(c), target):
                reached = name
                c = _land(system, a, c, ds, previous, measure, target, name == "stop_load_factor", tol, limit)
                break
        check_state(c)
        indicators(system, c, critical)
        if critical and changed(a, c):
            _critical_point(system, out, a, c, tol, limit)
        previous = increment(system, c.state, a.state)
        out.append(system, c)
        back = returns.check(system, out.records)
        if back is not None:
            i, j, close, far, step = back
            out.returned = back
            out.return_warning = len(out.warnings)
            out.warnings.append(f"arc-length state {i} came back within {close:.3e} of state {j} (load factor "
                                f"{out.records[j].load_factor:.9g}) after leaving it by {far:.3e}, in the scaled norm "
                                f"of (u, λ ‖K₀⁻¹q‖), against the arc length {step:.3e} of its step (the path came "
                                "back to an earlier state): the path may have doubled back onto a branch it already "
                                "followed, or the equilibrium path may be a closed loop")
        check_singular(system, c)
        if reached is not None:
            if on_state is not None:
                on_state(len(out.records) - 1, float(c.load_factor))     # progress only: the path is complete
            out.stop_reason = reached
            return
        if _caller_stop(out, on_state):
            return
        ds = min(max(ds * math.sqrt(desired / max(c.iterations, 1)), ds_min), ds_max)
    out.stop_reason = "max_steps"
    if stops:
        last = out.records[-1]
        out.warnings.append(f"the path ended after max_steps = {arc['max_steps']} arc-length steps at load factor "
                            f"{last.load_factor:.9g}, before reaching "
                            + " or ".join(f"{name} = {_target_text(name, target)}" for name, _, target in stops)
                            + " (give a larger max_steps or maximum)")



def _determined(conv):
    return conv.count >= 0 and conv.count_determined


def _count_text(conv):
    return str(conv.count) if _determined(conv) else "not determined"


def confirm_return(system, out, arc, tol, limit, critical, check_state, enabled=True):
    """(c), as amended: after R4 fired on ``out`` (state i back at state j), rerun the path with half the step to see
    whether it comes back there too. It never takes R4's warning away: its outcome is added to the warning's text.

    When the negative-eigenvalue count at i is not the count at j, or either is not determined, no rerun is made
    (it could not show a closed loop) and the warning says so; nor after a path that ``on_state`` ended (a caller out of
    time cannot wait for another path). Otherwise the path is run again from the start with
    ``initial``, ``minimum`` and ``maximum`` RETURN_RERUN_SCALE times the first run's first accepted arc length, its
    minimum and the largest of its accepted arc lengths up to state i (``arc_lengths[:i]``, the steps into states 1
    … i: nothing after the return), up to RETURN_RERUN_STEPS i states (its other options as given). The rerun came
    back (``rerun_came_back``) when R4 fires on it at a state i′ whose nearest qualifying j′ lies within
    DOUBLE_BACK_RADIUS ds_i of state j of the first run (ds_i the arc length of the first run's step to i; the scaled
    norm of R4) with equal and determined counts at i′ and j′. That is consistent with a closed loop of the
    equilibrium path; it does not prove one. The rerun is logged (``LOG``, INFO) and changes nothing of ``out``'s
    states. Returns the record (``FrameNonlinearResult.path_return``)."""
    i, j, close, far, ds = out.returned
    rec = {"state": i, "earlier": j, "distance": close, "step": ds, "rerun_came_back": False, "rerun": False,
           "rerun_state": None, "rerun_earlier": None, "rerun_states": 0, "seconds": 0.0, "factorizations": 0,
           "log": None, "reason": None}
    a, b = out.records[i], out.records[j]
    if not enabled:
        rec["reason"] = "no rerun with half the step was made (confirm_returns=False)"
    elif out.stop_reason == "caller":
        rec["reason"] = "no rerun with half the step was made: the caller ended the path"
    elif not (_determined(a) and _determined(b) and a.count == b.count):
        rec["reason"] = (f"no rerun with half the step was made: the negative-eigenvalue count at state {i} "
                         f"({_count_text(a)}) is not the count at state {j} ({_count_text(b)})")
    else:
        line = (f"arc-length state {i} came back to state {j}; rerunning with half the step to see whether it comes "
                "back there too")
        LOG.info(line)
        half = dict(arc, initial=RETURN_RERUN_SCALE * out.arc_lengths[0], minimum=RETURN_RERUN_SCALE * out.minimum,
                    maximum=RETURN_RERUN_SCALE * max(out.arc_lengths[:i]), max_steps=RETURN_RERUN_STEPS * i)
        f0, t0 = factorization_count(), time.perf_counter()
        again = run(system, control="arc_length", load_factors=None, arc=half, tol=tol, limit=limit,
                    critical=critical, check_state=check_state)
        rec.update(rerun=True, log=line, seconds=time.perf_counter() - t0,
                   factorizations=factorization_count() - f0, rerun_states=len(again.records))
        if again.returned is not None:
            rec["rerun_state"], rec["rerun_earlier"] = int(again.returned[0]), int(again.returned[1])
        if again.returned is None:
            last = len(again.records) - 1
            why = (f"stopped at its state {last} ({again.error})" if again.error is not None
                   else f"reached its stop condition at its state {last}" if again.stop_reason != "max_steps"
                   else f"reached {half['max_steps']} states")
            rec["reason"] = f"a rerun with half the step {why} without coming back"
        else:
            i2, j2 = rec["rerun_state"], rec["rerun_earlier"]
            a2, b2 = again.records[i2], again.records[j2]
            off = _state_distance(system, b2, b, out.scale)
            if not (_determined(a2) and _determined(b2) and a2.count == b2.count):
                rec["reason"] = (f"a rerun with half the step came back at its state {i2} to its state {j2}, but "
                                 "their negative-eigenvalue counts differ or are not determined")
            elif off > DOUBLE_BACK_RADIUS * ds:
                rec["reason"] = (f"a rerun with half the step came back at its state {i2} to its state {j2}, "
                                 f"{off:.3e} from state {j} (more than {DOUBLE_BACK_RADIUS:g} of the step {ds:.3e})")
            else:
                rec["rerun_came_back"] = True
                rec["reason"] = (f"a rerun with half the step came back at its state {i2} to its state {j2}, "
                                 f"{off:.3e} from state {j}, with the same negative-eigenvalue count: the path may "
                                 "be a closed loop of the equilibrium path; this does not prove it")
    k = out.return_warning
    out.warnings[k] = out.warnings[k] + f"; {rec['reason']}"
    out.return_warning = None
    return rec


#: a stop condition is landed on when |value − target| is at most this times |target|
LANDING = 1e-12


def _past(value, target):
    return (value - target) * math.copysign(1.0, target) >= 0


def _target_text(name, target):
    return f"{target:.9g}"


def _land(system, a, c, ds, previous, measure, target, exact_load, tol, limit):
    """The state on the arc-length path between a and c (c past the stop condition, a not) where the stopping
    measure equals its target: regula falsi (Illinois) on the arc length from a, along the step's direction, until a
    state past the target by at most LANDING relative, then, for a load factor, Newton at exactly the target from
    that state. The state kept is always past the target (the stop condition holds); if a trial fails, the closest
    such state found so far (c at worst) is kept."""
    sense = math.copysign(1.0, target)
    lo, hi = 0.0, ds
    h_lo, h_hi = (measure(a) - target) * sense, (measure(c) - target) * sense
    best, h_best = c, h_hi
    side = 0
    for _ in range(60):
        if h_best <= LANDING * abs(target):
            break
        s_new = hi - h_hi * (hi - lo) / (h_hi - h_lo)
        if not lo < s_new < hi:
            s_new = 0.5 * (lo + hi)
        try:
            trial = arc_step(system, a, s_new, previous, tol, limit)
        except PathError:
            break
        h = (measure(trial) - target) * sense
        if h >= 0:
            hi, h_hi = s_new, h
            if side == 1:
                h_lo *= 0.5
            side = 1
        else:
            lo, h_lo = s_new, h
            if side == -1:
                h_hi *= 0.5
            side = -1
        if 0 <= h < h_best:
            best, h_best = trial, h
    if exact_load and best.load_factor != target:
        try:
            exact = newton_load(system, best, target, tol, limit)
        except PathError:
            return best
        if float(np.linalg.norm(increment(system, exact.state, best.state))) <= 1e-6 * ds:
            best = exact                                  # the same state, at the target exactly
    return best


#: at most this many critical points are placed between two consecutive converged states
MAX_POINTS_PER_STEP = 8


def _critical_point(system, out, a, b, tol, limit):
    """Place every critical point between the converged states a and b: the first by bisection from a, then the
    next from the upper end of that bracket, while its indicators still differ from b's."""
    start = a
    for _ in range(MAX_POINTS_PER_STEP):
        hi = _place_one(system, out, a, start, b, tol, limit)
        if hi is b or not changed(hi, b):
            return
        start = hi


def _place_one(system, out, a, start, b, tol, limit):
    after = len(out.records) - 1
    lo, hi, width, solves, failure = place(system, start, b, tol, limit)
    refined = failure is None
    if not refined:
        out.warnings.append(f"after step {after}: a critical point between load factors {start.load_factor:.9g} and "
                            f"{b.load_factor:.9g} could not be placed to {PLACEMENT:g} L_c by bisection ({failure}); "
                            f"the bracket reached, {width / system.lc:.3g} L_c in scaled displacement (load factors "
                            f"{lo.load_factor:.9g} to {hi.load_factor:.9g}), is reported")
    n = len(system.free)
    index = min(lo.count, hi.count)
    symmetric = max(lo.asymmetry, hi.asymmetry) <= 1e-8
    if n <= CROSSING_LIMIT and min(lo.count, hi.count) >= 0 and lo.count != hi.count:
        mu_lo, v_lo = crossing_eigenpair(system, lo, index)
        mu_hi, v_hi = crossing_eigenpair(system, hi, index)
    else:
        mu_lo, mu_hi = smallest_at(system, lo), smallest_at(system, hi)
        v_lo = v_hi = None
    t = mu_lo / (mu_lo - mu_hi) if mu_lo * mu_hi < 0 else 0.5
    side = lo if abs(mu_lo) <= abs(mu_hi) else hi
    if v_lo is not None and symmetric:
        kind, projection, phi, psi = classify_crossing(system, v_lo if side is lo else v_hi)
    else:
        kind, projection, phi, psi = classify(system, side)
    rot_lo = unwrap(a.rotvec, lo.state.quat)
    rot_hi = unwrap(a.rotvec, hi.state.quat)
    out.points.append(dict(
        kind=kind, load_factor=lo.load_factor + t * (hi.load_factor - lo.load_factor),
        bracket_load_factor=np.array([lo.load_factor, hi.load_factor]), after_step=after,
        displacement=(lo.state.x + t * (hi.state.x - lo.state.x)) - system.x0,
        rotation=rot_lo + t * (rot_hi - rot_lo), null_vector=phi, left_null_vector=psi,
        smallest_eigenvalue=np.array([mu_lo, mu_hi]), negative_eigenvalue_count=np.array([lo.count, hi.count]),
        determinant_sign=np.array([lo.sign, hi.sign]), load_projection=projection, bracket_width=width,
        refined=refined, solves=solves))
    return hi
