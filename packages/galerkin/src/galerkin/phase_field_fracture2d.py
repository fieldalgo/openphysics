# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Quasi-static brittle fracture of planar P1 bodies by the phase-field (variational) regularisation.

The crack path is not given in advance: a damage field d (P1, 0 intact, 1 broken) and the displacement u (P1)
are a stationary point (reached by alternate minimisation; not necessarily a minimum) of the regularised
Griffith energy per metre of depth (Bourdin, Francfort and Marigo,
J. Mech. Phys. Solids 48 (2000) 797):

    E(u, d) = int [ g(d) psi+(eps) + psi-(eps) ] dA + Gc / c_w int [ w(d) / l + l |grad d|^2 ] dA - W(u),
    g(d) = (1 - d)^2 + k.

AT2: w(d) = d^2, c_w = 2 (damage from the first load). AT1: w(d) = d, c_w = 8/3 (an elastic stage).
Splits of the strain energy (only psi+ is degraded): "none" (psi+ = psi), "volumetric-deviatoric" (Amor,
Marigo and Maurini, J. Mech. Phys. Solids 57 (2009) 1209: psi+ = K <tr eps>+^2 / 2 + mu |dev eps|^2, with
the 3D deviator of the plane-strain state) and "spectral" (Miehe, Welschinger and Hofacker, Int. J. Numer.
Meth. Eng. 83 (2010) 1273: psi+ = lam <tr eps>+^2 / 2 + mu sum <eps_i>+^2 over the principal strains).
The splits are offered in plane strain only; plane stress takes "none".

Irreversibility: the bound d_n >= d_(n-1) at every node (and d <= 1). Each damage subproblem at fixed u is
then a bound-constrained convex quadratic program, solved exactly by a primal-dual active set method
(Hintermueller, Ito and Kunisch, SIAM J. Optim. 13 (2002) 865) and checked by its KKT residual. The
alternate minimisation therefore decreases E at every half-step; the history-field variant is not offered.

Per load factor: alternate minimisation (u at fixed d by Newton's method on the convex, piecewise quadratic
energy; d at fixed u by the QP) until the largest damage change is at most damage_tolerance and the
energy decrease of the iteration is at most energy_tolerance of the energy scale.
See docs/packages/galerkin/phase_field_fracture2d.md.
"""
from __future__ import annotations

import re
import warnings
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.sparse import csgraph

from ._mechanics_kernels import PLANES, constitutive as _constitutive, lame as _lame
from ._public import ResultSurface, refuse_tagged_text, refuse_text
from .core.checks import contains_live, one_of
from .core.triangles import vector_strain
from .mesh import Mesh

__all__ = ["MODELS", "SPLITS", "RESOLUTION_LIMIT", "KKT_TOLERANCE", "PhaseFieldFracture2DResult",
           "PhaseFieldConvergenceError", "PhaseFieldLengthScaleWarning", "PhaseFieldResolutionWarning",
           "PhaseFieldLoadStepWarning", "PhaseFieldCrackClosureWarning", "PhaseFieldBandLockingWarning",
           "solve_phase_field_fracture_2d"]

MODELS = ("AT1", "AT2")
SPLITS = ("none", "volumetric-deviatoric", "spectral")
#: the staggered schemes: the over-relaxed damage update (the default), or plain alternate minimisation
SCHEMES = ("over-relaxed", "alternate")
#: over-relaxation factor: start, largest, growth after an accepted step (a rejected step halves omega - 1)
OVER_RELAXATION = (1.5, 1.9, 0.1)
#: the energy comparison of an over-relaxed step allows this many machine epsilons of the energy terms
ENERGY_ROUNDING = 64
#: counts of the last solve's over-relaxed moves (accepted, rejected, accepted only within the rounding margin) and
#: displacement solves, for the study script; not part of the result
_SCHEME_STATS = {}
#: exploratory, for the study script only: "change" (the stopping rule) or "estimate", which tests the change
#: times q / (1 - q), q the ratio of the last two changes (the remaining error of a linearly converging sequence)
_STOP_RULE = "change"
#: largest longest-edge / length-scale ratio that resolves the damage band
RESOLUTION_LIMIT = 0.5
#: KKT residual (in units of damage) the damage subproblem must reach
KKT_TOLERANCE = 1e-10
#: the active-set test changes a node's state (on a bound or free) only when its unconstrained update moves past
#: this band (hysteresis): when psi+ returns to an earlier maximum (a held, reloaded or reversed load) d sits on its
#: lower bound with a gradient at rounding level, and an exact comparison, or a one-sided band, flips nodes from
#: sweep to sweep (a bound node with a multiplier smaller than the band). Far below KKT_TOLERANCE, which still checks
ACTIVE_SET_BAND = 1e-12
#: under a traction, a converged step has separated when more than this share of its strain energy is carried by
#: the residual stiffness, k sum(area psi+) / sum(area (g psi+ + psi-)): 1 in every separated case measured (k 1e-6
#: and 1e-3), at most 0.05 in valid ones (a closed crack in compression, a crack mouth on the loaded side)
SEPARATION_SHARE = 0.5
#: a length scale above this fraction of the body's smaller extent warns: the damage band no longer fits across a
#: crack, whose surface energy falls to about tanh(H / (2 l)) of Gc for AT2 (H the extent across the crack; 0.965 to
#: 0.124 Gc at l/H = 0.25 to 4); a uniform state that does not localise is not affected
LENGTH_SCALE_WARNING = 0.25
#: a step that grows the crack by more than JUMP_LENGTH * l (the growth of the area with d >= 0.5 over the band's
#: width there, 2 l ln 2 for AT2 and 4 l (1 - 1/sqrt 2) for AT1) while raising the load factor by more than JUMP_LOAD
#: of its size warns: the crack path and length then depend on the load step. Diffuse damage below 0.5 (AT2 damages
#: from zero load) does not count
JUMP_LENGTH, JUMP_LOAD = 2.0, 0.1
#: the elements whose damage driving force (1 - d) psi+ is at least this fraction of the largest are the ones a
#: crack starts from; any of them longer than RESOLUTION_LIMIT * l warns after a step (a coarse crack tip carries
#: a larger load, up to 34 % at 2 l, before any damage reaches 0.5)
DRIVING_SHARE = 0.5
#: split "none" or "volumetric-deviatoric": a step warns when, in a connected piece of broken triangles (mean
#: d >= 0.9), the contact energy the split drops where the band is closed (the undamaged normal stress across it,
#: s = n.C eps.n, negative), sum area * max(s^2 / 2M - psi-_split, 0), is at least this fraction of the strain energy
#: within CLOSURE_REACH * l of the piece: a closing crack whose contact the split loses
CLOSURE_LOSS = 0.01
#: every split: a step warns when the stress the split keeps undegraded in a piece of broken triangles puts a
#: traction on the band that a frictionless crack cannot carry (shear, tension, or any traction across an open band),
#: sum area * (t_t^2 / 2 mu + t_n^2 / 2M), at least this fraction of the strain energy within CLOSURE_REACH * l
LOCKING_SHARE = 0.01
#: the band normal of a broken triangle: the principal direction of the damage-gradient structure tensor over the
#: triangles within this many l
NORMAL_REACH = 2.0
#: the strain energy a piece is measured against: the triangles within this many l of it
CLOSURE_REACH = 3.0
#: a step whose strain energy is below this fraction of the run's largest is not judged (a body unloaded); the
#: open-crack comparison below is also silent when max(E_s, E_n) is at most this fraction of the largest E_n of the
#: path so far
CLOSURE_FLOOR = 1e-8
#: split "volumetric-deviatoric" or "spectral" with no crack closed (every piece's contact share below
#: CLOSURE_LOSS): one more displacement solve with the same damage and split "none" is the reference for an open
#: crack, and a step warns when D = (Pi_s - Pi_n) / max(E_s, E_n) exceeds this fraction, Pi the strain energy (with
#: plasticity the condensed elastic and plastic energy) less the work of the given loads (prescribed displacements
#: are held and do no work), E the strain (elastic) energy, s the run's split and n the "none" solve (amendment
#: 4b; by force, spectral is 5 to 27 % too stiff on open oblique or sheared cracks, with a locking share below 1 %)
SPLIT_STIFFNESS = 0.05
#: the open-crack comparisons of the last solve, for tests and studies (not part of the API): one dict per judged
#: step, with step, load_factor, contact (the largest contact share), strain_energy (E_s), reference_energy (E_n),
#: potential (Pi_s), reference_potential (Pi_n), floored (max(E_s, E_n) at or below CLOSURE_FLOOR of the largest
#: E_n so far) and energy_difference (D, None when floored)
_OPEN_CRACK_CHECKS = []
#: a node at or above this damage cuts the body into pieces for the separation check of each piece
PIECE_DAMAGE = 0.99
#: active-set sweeps of one damage subproblem
ACTIVE_SET_SWEEPS = 100
#: sweeps from the previous damage before the interior-point start
QUICK_SWEEPS = 8
#: Newton iterations of one displacement subproblem
NEWTON_LIMIT = 50
#: relative energy increase between staggered half-steps that is an internal error
ENERGY_INCREASE = 1e-12
#: the energy-rise checks also allow this many machine epsilons of the absolute energy terms: the gradient term
#: l d.K.d of a nearly uniform damage is a sum of large cancelling products (rounding of about 1e-11 J/m at l = 1 m
#: on a 4 mm body, against 1e-12 of the energy)
ENERGY_CHECK_ROUNDING = 16
_C_W = {"AT1": 8.0 / 3.0, "AT2": 2.0}
_EPS = np.finfo(float).eps


class PhaseFieldLoadStepWarning(UserWarning):
    """A load step in which the crack grew by more than JUMP_LENGTH * l while the load factor rose by more than
    JUMP_LOAD of its size: the crack path and length depend on the step."""


class PhaseFieldCrackClosureWarning(UserWarning):
    """A crack pressed shut (or sheared: a band that slides can also trip it) with split "none" or
    "volumetric-deviatoric": in a piece of the broken band, the contact
    energy those splits drop (the undamaged normal compression across the band) is at least CLOSURE_LOSS of the strain
    energy near the piece."""


class PhaseFieldBandLockingWarning(UserWarning):
    """The broken band carries a traction a frictionless crack cannot: the stress a split keeps undegraded (split
    "spectral" under sliding, "volumetric-deviatoric" across an open band) shears the band or acts across an open
    one, with energy at least LOCKING_SHARE of the strain energy near the piece; the reaction there is too large."""


class PhaseFieldConvergenceError(RuntimeError):
    """A load step did not converge: staggered iteration limit, an active-set cycle or a KKT residual.

    load_factor, displacement (N, 2) and damage (N,) are those of the last converged step (the unloaded state
    if none); step_index is the failing step; iterate_damage (N,) is the damage of the last iterate.
    """

    def __init__(self, message, *, step_index, load_factor, displacement, damage, iterate_damage):
        super().__init__(message)
        self.step_index = step_index
        self.load_factor = load_factor
        self.displacement = displacement
        self.damage = damage
        self.iterate_damage = iterate_damage


class PhaseFieldLengthScaleWarning(UserWarning):
    """The length scale is large against the body, as when it is given in another unit."""


class PhaseFieldResolutionWarning(UserWarning):
    """A damaged element (d >= 0.5 at a node) is longer than RESOLUTION_LIMIT times the length scale."""


@dataclass(frozen=True)
class PhaseFieldFracture2DResult(ResultSurface):
    """Load steps of ``solve_phase_field_fracture_2d`` (K steps, N nodes, T triangles; per metre of depth).

    displacement (N, 2) and damage (N,): the last step; stress (T, 2, 2): its degraded in-plane stress
    g(d) sigma+ + sigma- (g from the element's mean of (1 - d)^2). load_factor (K,); displacement_history
    (K, N, 2); damage_history (K, N); reaction_force_per_depth_history (K, N, 2), zero off the prescribed
    components. strain_energy_per_depth, fracture_energy_per_depth and external_work_per_depth (K,) in J/m
    (the work by the trapezoidal rule along the path from the unloaded state). staggered_iterations (K,) and
    staggered_damage_change (K,): the iterations of each step and the largest nodal damage change of its last one.
    staggered_scheme: the scheme used; staggered_rejected_moves (K,): the over-relaxed moves of each step that
    were rejected and returned to the alternate-minimisation update (zero under "alternate").
    resolution (K,): the largest longest-edge / length_scale among triangles with d >= 0.5 at a node (0 if
    none).
    """
    UNITS = MappingProxyType({
        "displacement": "m", "damage": "1", "stress": "Pa", "load_factor": "1", "displacement_history": "m",
        "damage_history": "1", "reaction_force_per_depth_history": "N/m", "strain_energy_per_depth": "J/m",
        "fracture_energy_per_depth": "J/m", "external_work_per_depth": "J/m", "staggered_iterations": "1",
        "staggered_damage_change": "1", "staggered_rejected_moves": "1",
        "resolution": "1"})
    BASIS = "planar"
    PER_DEPTH_KIND = "forces and energies"

    displacement: np.ndarray
    damage: np.ndarray
    stress: np.ndarray
    load_factor: np.ndarray
    displacement_history: np.ndarray
    damage_history: np.ndarray
    reaction_force_per_depth_history: np.ndarray
    strain_energy_per_depth: np.ndarray
    fracture_energy_per_depth: np.ndarray
    external_work_per_depth: np.ndarray
    staggered_iterations: np.ndarray
    staggered_damage_change: np.ndarray
    staggered_rejected_moves: np.ndarray
    resolution: np.ndarray
    plane: str
    model: str
    split: str
    staggered_scheme: str


# ----------------------------------------------------------------------------- energy densities

_VOL = np.array([[1.0, 1.0, 0.0], [1.0, 1.0, 0.0], [0.0, 0.0, 0.0]])
_UNIT_TENSORS = np.array([[[1.0, 0.0], [0.0, 0.0]], [[0.0, 0.0], [0.0, 1.0]], [[0.0, 0.5], [0.5, 0.0]]])


def _voigt_stress(tensor):
    return np.stack([tensor[..., 0, 0], tensor[..., 1, 1], tensor[..., 0, 1]], axis=-1)


def _tensor(strain):
    t = np.empty(strain.shape[:-1] + (2, 2))
    t[..., 0, 0], t[..., 1, 1] = strain[..., 0], strain[..., 1]
    t[..., 0, 1] = t[..., 1, 0] = strain[..., 2] / 2
    return t


def _sandwich(a, j, b):
    """(xx, yy, xy) entries of A E_j B for symmetric 2x2 A = (a00, a01, a11), B likewise, E_j the unit strain
    tensors of _UNIT_TENSORS (j = 0: xx, 1: yy, 2: engineering xy)."""
    a00, a01, a11 = a
    b00, b01, b11 = b
    if j == 0:
        return a00 * b00, a01 * b01, a00 * b01
    if j == 1:
        return a01 * b01, a11 * b11, a01 * b11
    return (0.5 * (a00 * b01 + a01 * b00), 0.5 * (a01 * b11 + a11 * b01), 0.5 * (a00 * b11 + a01 * b01))


def _positive_part(strain):
    """Positive part eps+ (T, 2, 2) of the in-plane strain and its derivative (T, 3, 3) in Voigt form
    (rows xx, yy, xy of d eps+, columns d exx, d eyy, d gamma_xy).

    Both eigenvalues >= 0: eps+ = eps. Mixed signs (e1 > 0 > e2): eps+ = e1 P1 with the projection
    P1 = (eps - e2 I) / (2 r), r = (e1 - e2) / 2, and d eps+ = P1 E P1 + e1 / (2 r) (P1 E P2 + P2 E P1), P2 = I - P1,
    written out in the entries of the symmetric 2x2 matrices. Both <= 0: eps+ = 0."""
    eps = _tensor(strain)
    m = (strain[:, 0] + strain[:, 1]) / 2
    r = np.hypot((strain[:, 0] - strain[:, 1]) / 2, strain[:, 2] / 2)
    e1, e2 = m + r, m - r
    plus = np.zeros_like(eps)
    deriv = np.zeros((len(strain), 3, 3))
    both_pos = e2 >= 0
    plus[both_pos] = eps[both_pos]
    deriv[both_pos] = np.diag([1.0, 1.0, 0.5])
    mixed = (e1 > 0) & (e2 < 0)
    if np.any(mixed):
        sm, e1m, e2m, rm = strain[mixed], e1[mixed], e2[mixed], r[mixed]
        two_r = 2 * rm
        p1 = ((sm[:, 0] - e2m) / two_r, sm[:, 2] / 2 / two_r, (sm[:, 1] - e2m) / two_r)
        p2 = (1.0 - p1[0], -p1[1], 1.0 - p1[2])
        block = np.empty((len(sm), 2, 2))
        block[:, 0, 0], block[:, 1, 1] = e1m * p1[0], e1m * p1[2]
        block[:, 0, 1] = block[:, 1, 0] = e1m * p1[1]
        plus[mixed] = block
        ratio = e1m / two_r
        out = np.empty((len(sm), 3, 3))
        for j in range(3):
            q = _sandwich(p1, j, p1)
            s12, s21 = _sandwich(p1, j, p2), _sandwich(p2, j, p1)
            for i in range(3):
                out[:, i, j] = q[i] + ratio * (s12[i] + s21[i])
        deriv[mixed] = out
    return plus, deriv


def energy_density(strain, *, youngs_modulus, poisson_ratio, plane, split, tangent=True):
    """psi+ (T,), psi- (T,), sigma+ and sigma- (T, 3) [xx, yy, xy] and, with tangent, C+ and C- (T, 3, 3) of
    engineering strains (T, 3) [exx, eyy, gamma_xy]; plane-strain splits use the 3D energy of the state."""
    strain = np.asarray(strain, dtype=float)
    n = len(strain)
    lam, mu = _lame(youngs_modulus, poisson_ratio, plane)
    if split == "none":
        d = _constitutive(np, np.float64(youngs_modulus), np.float64(poisson_ratio), plane)
        sig = strain @ d.T
        psi = 0.5 * np.einsum("ti,ti->t", sig, strain)
        out = [psi, np.zeros(n), sig, np.zeros_like(sig)]
        if tangent:
            out += [np.broadcast_to(d, (n, 3, 3)).copy(), np.zeros((n, 3, 3))]
        return tuple(out)
    tr = strain[:, 0] + strain[:, 1]
    tp, tm = np.maximum(tr, 0.0), np.minimum(tr, 0.0)
    hp = (tr > 0).astype(float)
    if split == "volumetric-deviatoric":
        k = lam + 2 * mu / 3
        dxx, dyy, dzz, exy = strain[:, 0] - tr / 3, strain[:, 1] - tr / 3, -tr / 3, strain[:, 2] / 2
        dev2 = dxx ** 2 + dyy ** 2 + dzz ** 2 + 2 * exy ** 2
        psi_p = k / 2 * tp ** 2 + mu * dev2
        psi_m = k / 2 * tm ** 2
        sig_p = k * tp[:, None] * np.array([1.0, 1.0, 0.0]) + 2 * mu * np.column_stack([dxx, dyy, exy])
        sig_m = k * tm[:, None] * np.array([1.0, 1.0, 0.0])
        out = [psi_p, psi_m, sig_p, sig_m]
        if tangent:
            cdev = 2 * mu * np.array([[2 / 3, -1 / 3, 0.0], [-1 / 3, 2 / 3, 0.0], [0.0, 0.0, 0.5]])
            out += [k * hp[:, None, None] * _VOL + cdev, k * (1 - hp)[:, None, None] * _VOL]
        return tuple(out)
    # spectral
    plus, deriv = _positive_part(strain)
    eps = _tensor(strain)
    minus = eps - plus
    psi_p = lam / 2 * tp ** 2 + mu * np.einsum("tij,tij->t", plus, plus)
    psi_m = lam / 2 * tm ** 2 + mu * np.einsum("tij,tij->t", minus, minus)
    sig_p = lam * tp[:, None] * np.array([1.0, 1.0, 0.0]) + 2 * mu * _voigt_stress(plus)
    sig_m = lam * tm[:, None] * np.array([1.0, 1.0, 0.0]) + 2 * mu * _voigt_stress(minus)
    out = [psi_p, psi_m, sig_p, sig_m]
    if tangent:
        full = 2 * mu * np.diag([1.0, 1.0, 0.5])
        out += [lam * hp[:, None, None] * _VOL + 2 * mu * deriv,
                lam * (1 - hp)[:, None, None] * _VOL + full - 2 * mu * deriv]
    return tuple(out)


# ----------------------------------------------------------------------------- inputs

def _positive_scalar(name, value, *, upper=None, allow_zero=False):
    refuse_text(name, value)
    if contains_live(value):
        raise TypeError(f"{name}: phase_field_fracture2d takes NumPy numbers only (JAX/PyTorch values are not supported)")
    if isinstance(value, bool) or not isinstance(value, (int, float, np.integer, np.floating)):
        raise ValueError(f"{name}: a real scalar")
    v = float(value)
    if not np.isfinite(v) or v < 0 or (v == 0 and not allow_zero) or (upper is not None and v > upper):
        bound = f" and at most {upper:g}" if upper is not None else ""
        raise ValueError(f"{name}: a finite number {'>= 0' if allow_zero else '> 0'}{bound}, got {v!r}")
    return v


def _nodes_of(target, mesh, name):
    if isinstance(target, str):
        if target not in mesh.boundary_edges:
            raise ValueError(f"{name}: unknown boundary edge tag {target!r}")
        return np.unique(np.asarray(mesh.boundary_edges[target], dtype=int))
    if isinstance(target, (int, np.integer)) and not isinstance(target, bool) and 0 <= target < len(mesh.nodes):
        return np.array([int(target)])
    raise ValueError(f"{name}: node index out of range or not an integer: {target!r}")


def _dirichlet(prescribed_displacement, mesh):
    refuse_tagged_text("prescribed_displacement", prescribed_displacement)
    if not isinstance(prescribed_displacement, Mapping) or not prescribed_displacement:
        raise ValueError("prescribed_displacement: a nonempty mapping of (node or boundary_edges tag, component) to m")
    values = {}
    for key, value in prescribed_displacement.items():
        if not (isinstance(key, tuple) and len(key) == 2) or isinstance(key[1], bool) or key[1] not in (0, 1):
            raise ValueError("prescribed_displacement: keys are (node or boundary_edges tag, component 0 or 1)")
        if contains_live(value):
            raise TypeError("prescribed_displacement: NumPy numbers only (JAX/PyTorch values are not supported)")
        if isinstance(value, bool) or not isinstance(value, (int, float, np.integer, np.floating)) \
                or not np.isfinite(value):
            raise ValueError(f"prescribed_displacement[{key!r}]: a finite number in m")
        for node in _nodes_of(key[0], mesh, "prescribed_displacement"):
            dof = 2 * int(node) + key[1]
            if dof in values and values[dof] != float(value):
                raise ValueError(f"prescribed_displacement: node {node} component {key[1]} is given two values")
            values[dof] = float(value)
    dofs = np.array(sorted(values), dtype=int)
    return dofs, np.array([values[d] for d in dofs])


def _traction_load(traction, mesh):
    load = np.zeros(2 * len(mesh.nodes))
    if traction is None:
        return load
    refuse_tagged_text("traction", traction)
    if not isinstance(traction, Mapping):
        raise ValueError("traction: a mapping of boundary_edges tags to (2,) vectors in Pa")
    for tag, vector in traction.items():
        if contains_live(vector):
            raise TypeError("traction: NumPy numbers only (JAX/PyTorch values are not supported)")
        if not isinstance(tag, str) or tag not in mesh.boundary_edges:
            raise ValueError(f"traction: unknown boundary edge tag {tag!r}")
        v = np.asarray(vector, dtype=float)
        if v.shape != (2,) or not np.all(np.isfinite(v)):
            raise ValueError(f"traction[{tag!r}]: a finite (2,) vector in Pa")
        edges = np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
        length = np.linalg.norm(mesh.nodes[edges[:, 1]] - mesh.nodes[edges[:, 0]], axis=1)
        for c in (0, 1):
            np.add.at(load, 2 * edges[:, 0] + c, v[c] * length / 2)
            np.add.at(load, 2 * edges[:, 1] + c, v[c] * length / 2)
    return load


def _damage_field(name, value, mesh, *, per_node):
    if value is None:
        return None
    refuse_tagged_text(name, value) if not per_node else refuse_text(name, value)
    if contains_live(value):
        raise TypeError(f"{name}: NumPy numbers only (JAX/PyTorch values are not supported)")
    if per_node:
        d = np.asarray(value, dtype=float)
        if d.shape != (len(mesh.nodes),) or not np.all(np.isfinite(d)) or np.any(d < 0) or np.any(d > 1):
            raise ValueError(f"{name}: (N,) finite values in [0, 1]")
        return d
    if not isinstance(value, Mapping):
        raise ValueError(f"{name}: a mapping of nodes or boundary_edges tags to damage values in [0, 1]")
    fixed = {}
    for key, v in value.items():
        if isinstance(v, bool) or not isinstance(v, (int, float, np.integer, np.floating)) or not np.isfinite(v) \
                or not 0 <= v <= 1:
            raise ValueError(f"{name}[{key!r}]: a damage value in [0, 1]")
        for node in _nodes_of(key, mesh, name):
            if int(node) in fixed and fixed[int(node)] != float(v):
                raise ValueError(f"{name}: node {node} is given two damage values")
            fixed[int(node)] = float(v)
    return fixed


def _holds_rigid_motions(p, members, fixed):
    """Whether the prescribed displacement dofs `fixed` (node * 2 + component) on the nodes `members` hold the three
    planar rigid motions of those nodes (the rank test of galerkin's elasticity)."""
    fixed = np.asarray(fixed, dtype=int)
    node, comp = fixed // 2, fixed % 2
    mine = np.isin(node, members)
    n, k = node[mine], comp[mine]
    if len(n) < 3:
        return False
    centre, scale = p[members].mean(axis=0), max(float(np.ptp(p[members], axis=0).max()), 1e-300)
    xy = (p[n] - centre) / scale
    rigid = np.column_stack([k == 0, k == 1, np.where(k == 0, -xy[:, 1], xy[:, 0])]).astype(float)
    return bool(np.linalg.matrix_rank(rigid, tol=1e-10) == 3)


def _drives_free_motion(p, members, fixed, load):
    """Whether the nodal load on the nodes `members` does work on a rigid motion that their prescribed components
    (`fixed`, node * 2 + component) leave free: the planar rigid motions projected on the null space of the held
    components, against the load (relative 1e-9 of its size)."""
    members = np.asarray(members, dtype=int)
    f = load.reshape(-1, 2)[members]
    size = float(np.abs(f).sum())
    if size == 0:
        return False
    centre, scale = p[members].mean(axis=0), max(float(np.ptp(p[members], axis=0).max()), 1e-300)
    xy = (p[members] - centre) / scale
    modes = np.stack([np.column_stack([np.ones(len(members)), np.zeros(len(members))]),
                      np.column_stack([np.zeros(len(members)), np.ones(len(members))]),
                      np.column_stack([-xy[:, 1], xy[:, 0]])])                       # (3, n, 2)
    fixed = np.asarray(fixed, dtype=int)
    node, comp = fixed // 2, fixed % 2
    where = {int(m): i for i, m in enumerate(members)}
    rows = [modes[:, where[int(n)], int(c)] for n, c in zip(node, comp) if int(n) in where]
    if rows:
        _u, sv, vt = np.linalg.svd(np.array(rows), full_matrices=True)
        rank = int(np.count_nonzero(sv > 1e-10 * max(sv.max(), 1e-300)))
        free = vt[rank:]
    else:
        free = np.eye(3)
    work = [abs(float(np.einsum("k,knc,nc->", c, modes, f))) for c in free]
    return bool(work) and max(work) > 1e-9 * size


def _check_supports(mesh, fixed):
    """Every node in a triangle, and every connected part of the mesh held against its three planar rigid motions
    by the prescribed displacements (the rank test of galerkin's elasticity)."""
    from scipy.sparse.csgraph import connected_components
    t, p = np.asarray(mesh.triangles), np.asarray(mesh.nodes, dtype=float)
    used = np.zeros(len(p), dtype=bool)
    used[t.ravel()] = True
    if not used.all():
        lonely = np.flatnonzero(~used)
        raise ValueError(f"mesh: {len(lonely)} node(s) belong to no triangle (first {int(lonely[0])}); remove them")
    rows, cols = t.ravel(), np.roll(t, -1, axis=1).ravel()
    graph = sp.coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(p), len(p)))
    count, labels = connected_components(graph, directed=False)
    for c in range(count):
        members = np.flatnonzero(labels == c)
        if not _holds_rigid_motions(p, members, fixed):
            raise ValueError(f"prescribed_displacement: the part of the body with node {int(members[0])} is free to "
                             "move rigidly (a translation or the rotation is not held); prescribe displacements "
                             "that hold x, y and the rotation of every part")


#: the damage of a fully broken node for the displacement-failure hint
BROKEN_DAMAGE = 1.0 - 1e-6


def _broken_band_hint(exc, d, split):
    """The reason a displacement solve may fail across a fully broken band, appended to its message."""
    broken = int(np.count_nonzero(d >= BROKEN_DAMAGE))
    if "displacement subproblem" not in str(exc) or broken == 0:
        return ""
    kept = {"none": "no stiffness beyond the residual stiffness",
            "volumetric-deviatoric": "only volumetric compression, so a body with free sides cannot pass a "
                                     "uniaxial load across it",
            "spectral": "only compression along the principal directions"}[split]
    return (f"; {broken} node(s) are fully broken (d = 1), and a fully broken band with split {split!r} keeps "
            f"{kept}: confine the body, choose another split, or prescribe a displacement")


def _load_factors(value):
    refuse_text("load_factors", value)
    if contains_live(value):
        raise TypeError("load_factors: NumPy numbers only (JAX/PyTorch values are not supported)")
    s = np.asarray(value, dtype=float)
    if s.ndim != 1 or not len(s) or not np.all(np.isfinite(s)):
        raise ValueError("load_factors: a nonempty sequence of finite load factors")
    return s


# ----------------------------------------------------------------------------- the solver

class _Body:
    def __init__(self, mesh, e, nu, plane, split, gc, ell, model, k):
        self.p, self.t = mesh.nodes, mesh.triangles
        q = self.p[self.t]
        self.area = 0.5 * ((q[:, 1, 0] - q[:, 0, 0]) * (q[:, 2, 1] - q[:, 0, 1])
                           - (q[:, 2, 0] - q[:, 0, 0]) * (q[:, 1, 1] - q[:, 0, 1]))
        if np.any(~np.isfinite(self.area)) or np.any(self.area <= 0):
            raise ValueError("mesh: every triangle must have a positive area")
        self.b, self.dofs = vector_strain(self.p, self.t)
        self.bt = np.ascontiguousarray(np.swapaxes(self.b, 1, 2))
        self._k0 = None
        self.size = 2 * len(self.p)
        self.material = dict(youngs_modulus=e, poisson_ratio=nu, plane=plane, split=split)
        lam, mu = _lame(e, nu, plane)
        self.modulus_bound = abs(lam) + 2 * mu
        self.gc, self.ell, self.model, self.k = gc, ell, model, k
        self.cw = _C_W[model]
        edges = np.stack([q[:, 1] - q[:, 0], q[:, 2] - q[:, 1], q[:, 0] - q[:, 2]], axis=1)
        self.h = np.linalg.norm(edges, axis=2).max(axis=1)
        # scalar P1 matrices
        inv = np.linalg.inv(q[:, 1:] - q[:, :1])
        grad = np.stack([-inv.sum(axis=2), inv[:, :, 0], inv[:, :, 1]], axis=1)       # (T, 3, 2)
        rows = np.repeat(self.t, 3, axis=1).ravel()
        cols = np.tile(self.t, (1, 3)).ravel()
        self.rows, self.cols = rows, cols
        lap = np.einsum("t,tid,tjd->tij", self.area, grad, grad)
        self.laplacian = sp.csr_matrix((lap.ravel(), (rows, cols)), shape=(len(self.p),) * 2)
        self.grad = grad
        self.laplacian_abs = abs(self.laplacian)
        self.mass_hat = (np.ones((3, 3)) + np.eye(3)) / 12.0                           # M_e / area
        mass = self.area[:, None, None] * self.mass_hat
        self.mass = sp.csr_matrix((mass.ravel(), (rows, cols)), shape=(len(self.p),) * 2)
        self.lumped = np.asarray(self.mass.sum(axis=1)).ravel()
        n = len(self.t)
        self.urows = np.repeat(self.dofs, 6, axis=1).ravel()
        self.ucols = np.tile(self.dofs, (1, 6)).ravel()
        self._n = n

    def strain(self, u):
        return np.einsum("tij,tj->ti", self.b, u[self.dofs])

    def degradation(self, d):
        a = 1.0 - d[self.t]
        return (np.sum(a * a, axis=1) + a.sum(axis=1) ** 2) / 12.0 + self.k

    def fracture_energy(self, d):
        grad_term = self.ell * float(d @ (self.laplacian @ d))
        if self.model == "AT2":
            local = float(d @ (self.mass @ d)) / self.ell
        else:
            local = float(self.lumped @ d) / self.ell
        return self.gc / self.cw * (local + grad_term)

    def rounding(self, state, d, work_term):
        """The rounding scale of E at (u, d): ENERGY_CHECK_ROUNDING machine epsilons of its absolute terms."""
        a = np.abs(d)
        local = float(a @ (self.mass @ a)) if self.model == "AT2" else float(self.lumped @ a)
        terms = (float(self.area @ (self.degradation(d) * np.abs(state["psi_p"]) + np.abs(state["psi_m"])))
                 + self.gc / self.cw * (local / self.ell + self.ell * float(a @ (self.laplacian_abs @ a)))
                 + abs(work_term))
        return ENERGY_CHECK_ROUNDING * _EPS * terms

    def elastic(self, u, d, *, tangent):
        out = energy_density(self.strain(u), **self.material, tangent=tangent)
        psi_p, psi_m, sig_p, sig_m = out[:4]
        g = self.degradation(d)
        energy = float(self.area @ (g * psi_p + psi_m))
        sig = g[:, None] * sig_p + sig_m
        force = np.zeros(self.size)
        np.add.at(force, self.dofs, self.area[:, None] * np.matmul(sig[:, None, :], self.b)[:, 0, :])
        result = dict(energy=energy, force=force, psi_p=psi_p, psi_m=psi_m, stress=sig, scale=np.zeros(self.size))
        # the rounding scale of the force: the stresses, and the stress that the rounding of the strain B u alone
        # can make (|B| |u| times the stiffest modulus): a large rigid motion has rounding-level stresses only
        strain_bound = np.einsum("tij,tj->ti", np.abs(self.b), np.abs(u[self.dofs]))
        bounds = (np.abs(sig_p) + np.abs(sig_m) + self.modulus_bound * strain_bound.sum(axis=1)[:, None])[:, None, :]
        np.add.at(result["scale"], self.dofs, self.area[:, None] * np.abs(np.matmul(bounds, self.b)[:, 0, :]))
        if tangent:
            if self.material["split"] == "none":
                if self._k0 is None:
                    self._k0 = (self.area[:, None, None] * np.matmul(self.bt, np.matmul(out[4], self.b))).reshape(len(g), -1)
                data = g[:, None] * self._k0
            else:
                c = g[:, None, None] * out[4] + out[5]
                data = (self.area[:, None, None] * np.matmul(self.bt, np.matmul(c, self.b))).reshape(len(g), -1)
            result["matrix"] = sp.csr_matrix((data.ravel(), (self.urows, self.ucols)), shape=(self.size,) * 2)
        return result

    def total(self, u, d, s, load):
        return self.elastic(u, d, tangent=False)["energy"] + self.fracture_energy(d) - s * float(load @ u)

    # the hooks of staggered_solve (a body with more state, such as plastic strains, overrides them)
    def driving(self, state):
        """The per-triangle density that (1 - d)^2 multiplies in E: the damage driving of the QP."""
        return state["psi_p"]

    def energy_at(self, state, d):
        """The d-dependent bulk energy of the state's strains at the damage d (J/m)."""
        return float(self.area @ (self.degradation(d) * state["psi_p"] + state["psi_m"]))

    def strain_energy(self, state):
        """The strain energy of a state (J/m)."""
        return state["energy"]

    def solve_displacement(self, u, d, s, load, fixed, values, rtol):
        """Minimise E over u at fixed d (the displacement half-step of staggered_solve)."""
        return _solve_u(self, u, d, s, load, fixed, values, rtol)

    def commit(self, state):
        """A converged load step's state is accepted (no state beyond u and d here)."""

    def elastic_strain(self, u, state):
        """The engineering strains (T, 3) whose energy the state holds (the total strain here)."""
        return self.strain(u)

    def adopt(self, other):
        """Take the accepted state of another body of the same mesh (the band-locking reference); none here."""

    def pressed_piece(self, d, u, state, triangles, contact):
        """A second reading of whether a piece of broken triangles is pressed shut, for a band whose elastic strain
        no longer holds its contact (the ductile engine, where the band flows plastically): None (the piece is
        judged by its contact share alone; always, here) or (pressure share, pressed)."""
        return None


def _spd_solve(matrix, rhs):
    """Solve a sparse symmetric positive-definite system by LU with a symmetric fill-reducing ordering."""
    return spla.splu(sp.csc_matrix(matrix), permc_spec="MMD_AT_PLUS_A").solve(rhs)


def _solve_u(body, u, d, s, load, fixed, values, rtol, limit=None):
    """Minimise E over u at fixed d (Newton with energy backtracking, at most `limit` iterations, NEWTON_LIMIT if
    None); u holds the prescribed values."""
    _SCHEME_STATS["displacement_solves"] = _SCHEME_STATS.get("displacement_solves", 0) + 1
    free = np.setdiff1d(np.arange(body.size), fixed)
    u = u.copy()
    u[fixed] = s * values
    state = body.elastic(u, d, tangent=False)
    limit = NEWTON_LIMIT if limit is None else limit
    for _ in range(limit):
        residual = state["force"] - s * load
        norm = np.linalg.norm(residual[free])
        scale = max(np.linalg.norm(state["force"]), np.linalg.norm(s * load))
        floor = 16 * _EPS * max(np.linalg.norm(state["scale"]), scale)
        if norm <= rtol * scale or norm <= floor:
            return u, state
        k = body.elastic(u, d, tangent=True)["matrix"][free][:, free]
        try:
            step = _spd_solve(k, -residual[free])
        except RuntimeError as exc:      # SuperLU: an exactly singular factor
            raise _Failure(f"the displacement matrix is singular ({exc}): with residual_stiffness "
                           f"{body.k:g} a fully broken band carries no stiffness; use a residual_stiffness above "
                           "0") from None
        energy = state["energy"] - s * float(load @ u)
        alpha = 1.0
        while True:
            trial = u.copy()
            trial[free] += alpha * step
            trial_state = body.elastic(trial, d, tangent=False)
            trial_energy = trial_state["energy"] - s * float(load @ trial)
            if trial_energy <= energy + 1e-14 * max(abs(energy), 1e-300) or alpha < 2 ** -30:
                break
            alpha /= 2
        u, state = trial, trial_state
    hint = ""
    if body.material["split"] == "spectral" and body.k < 1e-4:
        # the spectral energy of a broken band is only piecewise smooth; a stiffer residual smooths the switch
        hint = (f"; with split 'spectral' and residual_stiffness {body.k:g} the broken band can stall Newton's "
                "method: residual_stiffness 1e-4 converges on the shipped example")
    raise _Failure(f"the displacement subproblem did not converge in {limit} Newton iterations{hint}")


class _Failure(Exception):
    pass


def _active_set(a, b, diag, d, lower, upper, pinned, budget):
    """Primal-dual active-set sweeps; (settled, d, sweeps used). A repeated active set is a cycle (_Failure)."""
    seen, previous = set(), None
    # hysteresis: a node on a bound leaves it only when its update moves past the band into the interior, and a
    # free node joins a bound only when its update moves past the band outside; nodes inside the band keep their
    # state, so neither a gradient at rounding level nor a multiplier smaller than the band flips the set
    on_lower = ~pinned & (d <= lower)
    on_upper = ~pinned & ~on_lower & (d >= upper)
    for sweep in range(1, budget + 1):
        g = a @ d - b
        trial = d - g / diag
        at_lower = ~pinned & np.where(on_lower, trial <= lower + ACTIVE_SET_BAND, trial < lower - ACTIVE_SET_BAND)
        at_upper = ~pinned & ~at_lower & np.where(on_upper, trial >= upper - ACTIVE_SET_BAND,
                                                  trial > upper + ACTIVE_SET_BAND)
        on_lower, on_upper = at_lower, at_upper
        key = (at_lower.tobytes(), at_upper.tobytes())
        if key == previous:
            return True, d, sweep
        if key in seen:
            raise _Failure("the damage active set cycles")
        seen.add(key)
        previous = key
        d = d.copy()
        d[at_lower] = lower[at_lower]
        d[at_upper] = upper[at_upper]
        inactive = ~(pinned | at_lower | at_upper)
        if np.any(inactive):
            idx = np.flatnonzero(inactive)
            rhs = b[idx] - a[idx] @ np.where(inactive, 0.0, d)
            d[idx] = _spd_solve(a[idx][:, idx], rhs)
    return False, d, budget


def _interior_point(a, b, d, pinned, loose, lo, up, iterations=60):
    """Approximate minimiser on the loose nodes of 1/2 x^T A x - c^T x, lo <= x <= up (primal-dual path
    following); only its active set is used, so it stops at a duality measure of 1e-8 of the diagonal."""
    a_ll = a[loose][:, loose].tocsr()
    c = b[loose] - a[loose] @ np.where(pinned, d, 0.0)
    width = up - lo
    x = lo + 0.5 * width
    scale = float(np.mean(a_ll.diagonal()))
    z1 = np.full(len(x), scale)
    z2 = np.full(len(x), scale)
    for _ in range(iterations):
        s1, s2 = x - lo, up - x
        mu = float((s1 @ z1 + s2 @ z2) / (2 * len(x)))
        r = a_ll @ x - c - z1 + z2
        if mu <= 1e-8 * scale and np.abs(r).max() <= 1e-8 * scale:
            break
        target = 0.1 * mu
        matrix = a_ll + sp.diags(z1 / s1 + z2 / s2)
        dx = _spd_solve(matrix, -r + (target / s1 - z1) - (target / s2 - z2))
        dz1 = (target - s1 * z1 - z1 * dx) / s1
        dz2 = (target - s2 * z2 + z2 * dx) / s2
        step = 1.0
        for v, dv in ((s1, dx), (s2, -dx), (z1, dz1), (z2, dz2)):
            neg = dv < 0
            if np.any(neg):
                step = min(step, 0.99 * float(np.min(-v[neg] / dv[neg])))
        x, z1, z2 = x + step * dx, z1 + step * dz1, z2 + step * dz2
    return x


def _damage_system(body, psi_p):
    """(A, b) of the damage part of E at fixed u: 1/2 d A d - b d + const, so dE/dd = A d - b."""
    weights = body.area[:, None, None] * body.mass_hat * psi_p[:, None, None]
    m_psi = sp.csr_matrix((weights.ravel(), (body.rows, body.cols)), shape=body.mass.shape)
    a = 2 * m_psi + (2 * body.gc * body.ell / body.cw) * body.laplacian
    b = 2 * (m_psi @ np.ones(len(body.p)))
    if body.model == "AT2":
        a = a + (2 * body.gc / (body.cw * body.ell)) * body.mass
    else:
        b = b - body.gc / (body.cw * body.ell) * body.lumped
    return a.tocsr(), b


def _solve_d(body, psi_p, d_start, lower, fixed_nodes, fixed_values):
    """Minimise E over d at fixed u subject to lower <= d <= 1 and the prescribed damages (exact QP)."""
    a, b = _damage_system(body, psi_p)
    diag = a.diagonal()
    n = len(body.p)
    upper = np.ones(n)
    held = np.zeros(n, dtype=bool)
    held[fixed_nodes] = True
    lower = lower.copy()
    lower[fixed_nodes] = fixed_values
    upper[fixed_nodes] = fixed_values
    pinned = held | (lower >= upper)
    d = np.clip(d_start, lower, upper)
    d[pinned] = upper[pinned]
    # The active-set test frees a node at a bound only when its neighbours pull it, so from a poor start the
    # free set grows by one node layer per sweep. When a few sweeps from the previous damage do not settle,
    # interior-point iterations find the active set of the whole field and the sweeps restart from there.
    loose = np.flatnonzero(~pinned)
    d0 = d.copy()
    sweeps = 0
    for restart in (False, True):
        if restart:
            d = d0.copy()
            d[loose] = _interior_point(a, b, d0, pinned, loose, lower[loose], upper[loose])
        budget = QUICK_SWEEPS if not restart else ACTIVE_SET_SWEEPS - sweeps
        settled, d, used = _active_set(a, b, diag, d, lower, upper, pinned, budget)
        sweeps += used
        if settled:
            break
    else:
        raise _Failure(f"the damage active set did not settle in {ACTIVE_SET_SWEEPS} sweeps")
    # a free node left within the band below its lower bound (or above 1) is put on the bound: irreversibility holds
    d = np.clip(d, lower, upper)
    g = a @ d - b
    free = ~pinned
    kkt = np.abs(np.minimum(d - lower, np.maximum(d - upper, g / diag)))[free]
    residual = float(kkt.max()) if kkt.size else 0.0
    if residual > KKT_TOLERANCE:
        raise _Failure(f"the damage subproblem's KKT residual {residual:.3g} exceeds {KKT_TOLERANCE:g}")
    return d


def _components(n, cells, keep):
    """Connected components of the nodes joined by the cells in `keep` (a bool per cell): (count, label (n,))."""
    sel = cells[keep]
    k = cells.shape[1]
    rows = np.repeat(sel, k, axis=1).ravel()
    cols = np.tile(sel, (1, k)).ravel()
    graph = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n))
    return csgraph.connected_components(graph, directed=False)


def pieces_held_by_broken_nodes(cells, damage, supported, holds=None):
    """Pieces of a body cut by its broken nodes (damage >= PIECE_DAMAGE): (cells (E, k) node indices, damage (N,),
    supported (N,) bool, the nodes with a prescribed displacement) -> list of (piece_nodes, piece_cells, band_cells),
    one per connected set of unbroken nodes (joined by cells with no broken node) that holds no supported node, or,
    with `holds` (piece_nodes -> bool), that `holds` does not call held: a piece on a symmetry plane, held in one
    component only, can still move rigidly along it.
    band_cells are the cells with a broken node that touch the piece and the cells of broken nodes only that are
    joined to them through broken nodes (the band that holds the piece)."""
    n = len(damage)
    broken = damage >= PIECE_DAMAGE
    if not broken.any():
        return []
    has_broken = broken[cells].any(axis=1)
    all_broken = broken[cells].all(axis=1)
    _, label = _components(n, cells, ~has_broken)
    label = np.where(broken, -1, label)
    _, band_label = _components(n, cells, has_broken)       # broken nodes joined through cells that hold one
    out = []
    for c in np.unique(label[label >= 0]):
        members = label == c
        if (holds(np.flatnonzero(members)) if holds is not None else supported[members].any()):
            continue
        touching = members[cells].any(axis=1)
        edge = touching & has_broken
        groups = np.unique(band_label[cells[edge]][broken[cells[edge]]])
        inner = all_broken & np.isin(band_label[cells[:, 0]], groups)
        out.append((np.flatnonzero(members), np.flatnonzero(touching & ~has_broken), np.flatnonzero(edge | inner)))
    return out


def _separated_piece(body, d, state, fixed, load):
    """(nodes, share) of a piece under a traction held only through broken nodes whose residual stiffness carries more
    than SEPARATION_SHARE of the energy of the piece and its band (k psi+ of the band over that energy; with k = 0 the
    share of k = 1e-6, and any such piece when its displacement solve failed, state None), else None. A piece counts as held when its prescribed components
    hold all its rigid motions or the traction does no work on those they leave free."""
    supported = np.zeros(len(body.p), dtype=bool)
    supported[np.asarray(fixed, dtype=int) // 2] = True
    loaded = np.abs(load.reshape(-1, 2)).sum(axis=1) > 0
    density = None
    def held(members):
        # held when its prescribed components hold every rigid motion, or the traction drives none of those they
        # leave free (a piece on rollers loaded across them is in equilibrium through the rollers)
        return (_holds_rigid_motions(body.p, members, fixed)
                or not _drives_free_motion(body.p, members, fixed, load))
    for nodes, cells, band in pieces_held_by_broken_nodes(body.t, d, supported, held):
        if not loaded[nodes].any():
            continue
        if body.k == 0 and state is None:    # the displacement solve failed: nothing holds the piece
            return len(nodes), 1.0
        if density is None:
            density = body.degradation(d) * state["psi_p"] + state["psi_m"]
        energy = float(body.area[cells] @ density[cells] + body.area[band] @ density[band])
        # with k = 0 the share the default residual stiffness would carry: a crack pressed shut (no psi+ in the
        # band) holds the piece, one pulled open has no equilibrium
        k = body.k if body.k > 0 else 1e-6
        share = k * float(body.area[band] @ state["psi_p"][band]) / energy if energy > 0 else 0.0
        if share > SEPARATION_SHARE:
            return len(nodes), share
    return None


def _raise_cut_off(body, d_k, fixed, load, step, s, s_done, u, d, state=None):
    """Raise PhaseFieldConvergenceError for a piece cut off under a traction (see _separated_piece); without a state
    (a failed displacement solve) only with residual_stiffness 0, where such a piece has no equilibrium."""
    if not load.any() or (state is None and body.k > 0):
        return
    piece = _separated_piece(body, d_k, state, fixed, load)
    if piece is None:
        return
    nodes, share = piece
    raise PhaseFieldConvergenceError(
        f"load step {step} (factor {s:g}): a piece of {nodes} node(s) separated under the traction: it is held only "
        f"through broken nodes (d >= {PIECE_DAMAGE:g}), "
        + (f"whose residual stiffness carries {share:.3g} of the energy of the piece and its band" if body.k > 0
           else "and residual_stiffness 0 leaves nothing to hold it")
        + "; a traction cannot follow a crack through the body (prescribe a displacement instead)", step_index=step,
        load_factor=s_done, displacement=u.reshape(-1, 2).copy(), damage=d.copy(), iterate_damage=d_k.copy())


def _band_shares(body, d, u, state, split):
    """Per connected piece of broken triangles: (closure loss share, locking share of this split, contact share, the
    body's second reading body.pressed_piece: None or (pressure share, pressed)), the shares each over the strain
    energy within CLOSURE_REACH * l; the contact share is the normal compression s^2 / 2M of the closed triangles.
    Locking is judged on the split's own strains only: the band of another split
    slides differently (volumetric-deviatoric shears it freely)."""
    from scipy.spatial import cKDTree
    broken = np.flatnonzero(d[body.t].mean(axis=1) >= 0.9)
    if not len(broken):
        return []
    ell = body.ell
    centre = body.p[body.t].mean(axis=1)
    tree = cKDTree(centre)
    grad = np.einsum("tid,ti->td", body.grad, d[body.t])
    w = body.area[:, None] * np.stack([grad[:, 0] ** 2, grad[:, 0] * grad[:, 1], grad[:, 1] ** 2], axis=1)

    def near(points, reach):
        lists = tree.query_ball_point(points, reach)
        rows = np.repeat(np.arange(len(lists)), [len(x) for x in lists])
        cols = np.concatenate([np.asarray(x, dtype=int) for x in lists])
        return sp.csr_matrix((np.ones(len(cols)), (rows, cols)), shape=(len(points), len(centre)))

    frame = near(centre[broken], NORMAL_REACH * ell)
    sxx, sxy, syy = (frame @ w).T
    angle = 0.5 * np.arctan2(2 * sxy, sxx - syy)                   # principal direction of [[sxx, sxy], [sxy, syy]]
    nx, ny = np.cos(angle), np.sin(angle)
    framed = (sxx + syy) > 0                                        # a broken triangle with no gradient near it: no frame
    material = dict(youngs_modulus=body.material["youngs_modulus"], poisson_ratio=body.material["poisson_ratio"],
                    plane=body.material["plane"])
    lam, mu = _lame(material["youngs_modulus"], material["poisson_ratio"], material["plane"])
    m = lam + 2 * mu
    e = body.elastic_strain(u, state)[broken]

    def normal(sig):
        tx, ty = sig[:, 0] * nx + sig[:, 2] * ny, sig[:, 2] * nx + sig[:, 1] * ny
        return tx * nx + ty * ny, -tx * ny + ty * nx

    s0, _t0 = normal(energy_density(e, split="none", tangent=False, **material)[2])
    # closed per triangle: read over the band (a mean over 2 l) the compressive and tensile triangles of a sliding
    # band cancel, and an oblique crack pressed to 4 % of its reaction went silent
    closed = (s0 < 0) & framed

    def spurious(kept_stress):
        tn, tt = normal(kept_stress)
        tn = np.where(closed, np.maximum(tn, 0.0), tn)
        return np.where(framed, tt ** 2 / (2 * mu) + tn ** 2 / (2 * m), 0.0)

    if split == "none":
        kept, lock = np.zeros(len(e)), np.zeros(len(e))
    else:
        out = energy_density(e, split=split, tangent=False, **material)
        kept, lock = out[1], spurious(out[3])
    lost = np.where(closed, np.maximum(s0 ** 2 / (2 * m) - kept, 0.0), 0.0)
    # pieces: broken triangles sharing a node
    n_nodes = len(body.p)
    incidence = sp.csr_matrix((np.ones(3 * len(broken)), (np.repeat(np.arange(len(broken)), 3),
                                                          body.t[broken].ravel())), shape=(len(broken), n_nodes))
    count, label = csgraph.connected_components(incidence @ incidence.T, directed=False)
    energy = body.area * (body.degradation(d) * state["psi_p"] + state["psi_m"])
    reach = near(centre[broken], CLOSURE_REACH * ell)
    piece = sp.csr_matrix((np.ones(len(broken)), (label, np.arange(len(broken)))), shape=(count, len(broken)))
    around = ((piece @ reach) > 0).astype(float) @ energy
    area = body.area[broken]
    out = []
    for c in range(count):
        if around[c] <= 0:
            continue
        mine = label == c
        shut = mine & closed
        contact = float(area[shut] @ (s0[shut] ** 2 / (2 * m))) / around[c]
        out.append((float(area[mine] @ lost[mine]) / around[c], float(area[mine] @ lock[mine]) / around[c], contact,
                    body.pressed_piece(d, u, state, broken[mine], contact)))
    return out


def open_crack_difference(record, step, s, contact, e_s, e_n, pi_s, pi_n, largest_reference):
    """D = (Pi_s - Pi_n) / max(E_s, E_n) of the open-crack comparison (amendment 4b): Pi the energy of the
    displacement solve (the strain energy; with plasticity the condensed elastic and plastic energy, both from the
    same accepted plastic state) less the work of the given loads, E the strain (elastic) energy alone. None when
    max(E_s, E_n) is at most CLOSURE_FLOOR of the largest E_n of the path, this step's included. The comparison is
    appended to `record`."""
    top = max(e_s, e_n)
    floored = top <= CLOSURE_FLOOR * max(largest_reference, e_n)
    gap = None if floored else (pi_s - pi_n) / top
    record.append(dict(step=int(step), load_factor=float(s), contact=float(contact), strain_energy=float(e_s),
                       reference_energy=float(e_n), potential=float(pi_s), reference_potential=float(pi_n),
                       floored=bool(floored), energy_difference=None if gap is None else float(gap)))
    return gap


def open_crack_text(s, split, gap):
    """The note of an open crack whose split is stiffer than split "none" by D = gap."""
    return (f"load factor {s:g}: the crack is open, and the energy at the given loads with split {split!r} differs by "
            f"{100 * gap:.3g} % from split 'none' with the same damage, whose broken band carries nothing: the "
            "energy at the given loads is too large (a sharp crack is softer still)")


def _flush_step_warnings(notes, stacklevel=3):
    """One warning per kind for the steps collected in `notes` ({warning class: [(step, factor, text)]}): the first
    step's text, the others counted; ``warning.step_indices`` and ``warning.load_factors`` list them all."""
    for category, found in notes.items():
        if not found:
            continue
        steps, factors = [f[0] for f in found], [f[1] for f in found]
        texts, kinds = [], set()
        for _step, _factor, text in found:        # each different message once (its numbers aside)
            for part in text.split(": ", 1)[-1].split("; "):
                kind = re.sub(r"[-+.0-9e]+", "#", part)
                if kind not in kinds:
                    kinds.add(kind)
                    texts.append((_factor, part))
        body = "; ".join(f"{part} (first at load factor {factor:g})" for factor, part in texts)
        warning = category(f"load factors {factors}: {body}")
        warning.step_indices, warning.load_factors = steps, factors
        warnings.warn(warning, stacklevel=stacklevel)
        found.clear()


def staggered_solve(mesh, *, make_body, caller, stacklevel, youngs_modulus, poisson_ratio, plane,
                    critical_energy_release_rate, length_scale, prescribed_displacement, load_factors, model, split,
                    traction, prescribed_damage, initial_damage, residual_stiffness, damage_tolerance,
                    energy_tolerance, staggered_iteration_limit, relative_tolerance, staggered_scheme,
                    initial_displacement=None):
    """The checks and the staggered loop of solve_phase_field_fracture_2d for a body made by
    make_body(mesh, E, nu, plane, split, Gc, l, model, k) (``PhaseFieldBody`` or a subclass that overrides its
    hooks); returns (body, u (2N,), d (N,), the last state, the history lists). caller names the public function in
    the messages; stacklevel is that of the step warnings (the caller of the public function). initial_displacement
    (N, 2), checked by the caller, is the first iterate of the displacement solves (zero if None); the work still
    counts from zero."""
    if not isinstance(mesh, Mesh):
        raise TypeError(f"{caller} takes a 2D galerkin.mesh.Mesh")
    e = _positive_scalar("youngs_modulus", youngs_modulus)
    refuse_text("poisson_ratio", poisson_ratio)
    if contains_live(poisson_ratio):
        raise TypeError("poisson_ratio: NumPy numbers only (JAX/PyTorch values are not supported)")
    if isinstance(poisson_ratio, bool) or not isinstance(poisson_ratio, (int, float, np.integer, np.floating)) \
            or not -1 < float(poisson_ratio) < 0.5:
        raise ValueError("poisson_ratio: a real scalar with -1 < nu < 0.5")
    nu = float(poisson_ratio)
    one_of(plane, PLANES, "plane")
    one_of(model, MODELS, "model")
    one_of(split, SPLITS, "split")
    one_of(staggered_scheme, SCHEMES, "staggered_scheme")
    if plane == "stress" and split != "none":
        raise ValueError("split: plane stress takes split='none' only (the out-of-plane strain of a split "
                         "plane-stress state is an unknown of the split itself)")
    gc = _positive_scalar("critical_energy_release_rate", critical_energy_release_rate)
    ell = _positive_scalar("length_scale", length_scale)
    k = _positive_scalar("residual_stiffness", residual_stiffness, upper=1e-2, allow_zero=True)
    dtol = _positive_scalar("damage_tolerance", damage_tolerance, upper=1.0)
    etol = _positive_scalar("energy_tolerance", energy_tolerance)
    rtol = _positive_scalar("relative_tolerance", relative_tolerance)
    refuse_text("staggered_iteration_limit", staggered_iteration_limit)
    if isinstance(staggered_iteration_limit, bool) or not isinstance(staggered_iteration_limit, (int, np.integer)) \
            or staggered_iteration_limit < 1:
        raise ValueError("staggered_iteration_limit: a positive integer")
    factors = _load_factors(load_factors)
    fixed, values = _dirichlet(prescribed_displacement, mesh)
    load = _traction_load(traction, mesh)
    held = _damage_field("prescribed_damage", prescribed_damage, mesh, per_node=False) or {}
    start = _damage_field("initial_damage", initial_damage, mesh, per_node=True)
    _check_supports(mesh, fixed)
    body = make_body(mesh, e, nu, plane, split, gc, ell, model, k)
    reference_body = (lambda: make_body(mesh, e, nu, plane, "none", gc, ell, model, k)) if split != "none" else None
    reference = None
    size = float(np.ptp(mesh.nodes, axis=0).min())
    if ell > LENGTH_SCALE_WARNING * size:
        warnings.warn(f"length_scale {ell:g} m is {ell / size:.3g} times the body's smaller extent ({size:g} m): "
                      "the damage band (about 2 to 4 l wide) does not fit across it, and a crack across that extent "
                      f"keeps about tanh(H / (2 l)) of Gc (AT2; {np.tanh(size / (2 * ell)):.3g} here); check the unit "
                      "(lengths are in m); a uniform state that does not localise is not affected", PhaseFieldLengthScaleWarning,
                      stacklevel=stacklevel - 1)
    if start is not None:
        for node, value in held.items():
            if start[node] > value:
                raise ValueError(f"prescribed_damage: node {node} is held at {value:g}, below its initial_damage "
                                 f"{float(start[node]):g}; the damage cannot decrease")
    if body.h.min() > RESOLUTION_LIMIT * ell:
        raise ValueError(f"mesh: too coarse for length_scale {ell:g} m: the shortest longest-edge is "
                         f"{body.h.min() / ell:.3g} l, and the damage band needs triangles of at most "
                         f"{RESOLUTION_LIMIT:g} l")
    nodes = len(mesh.nodes)
    held_nodes = np.array(sorted(held), dtype=int)
    held_values = np.array([held[i] for i in held_nodes])
    d = np.zeros(nodes) if start is None else start.copy()
    d[held_nodes] = held_values
    u = np.zeros(body.size) if initial_displacement is None else np.asarray(initial_displacement, float).ravel().copy()
    work, prev_ext = 0.0, np.zeros(body.size)
    fixed_mask = np.zeros(body.size, dtype=bool)
    fixed_mask[fixed] = True
    history = {name: [] for name in ("s", "u", "d", "r", "el", "fr", "w", "it", "dd", "rej", "res")}
    s_done = 0.0
    # the crack-growth baseline of the first step: the held and initial damage relaxed at zero load (a held line
    # alone has the gradient energy of a step in d, several times that of its band)
    try:
        relaxed = _solve_d(body, np.zeros(len(body.t)), d, d, held_nodes, held_values)
    except _Failure:
        relaxed = d
    band_width = ell * (2 * np.log(2.0) if model == "AT2" else 4 * (1 - 1 / np.sqrt(2.0)))

    def cracked_area(damage):
        return float(body.area[damage[body.t].mean(axis=1) >= 0.5].sum())
    fracture_before, s_before = cracked_area(relaxed), 0.0
    stats = _SCHEME_STATS
    stats.update(accepted=0, rejected=0, within_margin=0, displacement_solves=0)
    notes = {PhaseFieldResolutionWarning: [], PhaseFieldLoadStepWarning: [], PhaseFieldCrackClosureWarning: [],
             PhaseFieldBandLockingWarning: []}
    largest_energy = 0.0
    largest_reference = 0.0          # the largest E_n of the open-crack comparisons so far
    _OPEN_CRACK_CHECKS.clear()
    try:
        for step, s in enumerate(factors):
            lower = d.copy()
            lower[held_nodes] = held_values
            u_k, d_k = u, d
            e_prev = None            # the energy the next displacement half-step must not rise above
            e_last = None            # the energy of the last alternate-minimisation update, for the stopping rule
            converged = False
            omega = OVER_RELAXATION[0]
            rejected_before = stats["rejected"]
            last_change = None
            pending = None           # (d_hat, its energy, its margin) while d_k is an over-relaxed move
            try:
                for it in range(1, int(staggered_iteration_limit) + 1):
                    u_k, state = body.solve_displacement(u_k, d_k, s, load, fixed, values, rtol)
                    work_term = s * float(load @ u_k)
                    e_u = state["energy"] + body.fracture_energy(d_k) - work_term
                    scale = max(abs(e_u), 1e-300)
                    if pending is not None:
                        d_hat, e_hat, margin = pending
                        pending = None
                        if e_u <= e_hat + margin:
                            omega = min(OVER_RELAXATION[1], omega + OVER_RELAXATION[2])
                            stats["accepted"] += 1
                            stats["within_margin"] += int(e_u > e_hat)
                        else:
                            omega = 1 + (omega - 1) / 2
                            stats["rejected"] += 1
                            d_k = d_hat
                            u_k, state = body.solve_displacement(u_k, d_k, s, load, fixed, values, rtol)
                            work_term = s * float(load @ u_k)
                            e_u = state["energy"] + body.fracture_energy(d_k) - work_term
                            scale = max(abs(e_u), 1e-300)
                    allowed = max(ENERGY_INCREASE * scale, body.rounding(state, d_k, work_term))
                    if e_prev is not None and e_u > e_prev + allowed:
                        raise _Failure(f"the energy rose in the displacement half-step ({float(e_prev)!r} to "
                                       f"{float(e_u)!r})")
                    d_new = _solve_d(body, body.driving(state), d_k, lower, held_nodes, held_values)
                    e_el = body.energy_at(state, d_new)
                    e_fr = body.fracture_energy(d_new)
                    e_d = e_el + e_fr - work_term
                    if e_d > e_u + max(allowed, body.rounding(state, d_new, work_term)):
                        raise _Failure(f"the energy rose in the damage half-step ({float(e_u)!r} to {float(e_d)!r})")
                    change = float(np.abs(d_new - d_k).max()) if nodes else 0.0
                    decrease = (e_last if e_last is not None else e_u) - e_d
                    e_last = e_d
                    measure = change
                    if _STOP_RULE == "estimate":
                        q = change / last_change if last_change else np.inf
                        measure = change * q / (1 - q) if q < 1 else np.inf
                    last_change = change
                    if measure <= dtol and decrease <= etol * max(abs(e_d), 1e-300):
                        d_k = d_new
                        converged = True
                        break
                    if staggered_scheme == "over-relaxed" and omega > 1:
                        margin = ENERGY_ROUNDING * _EPS * (abs(e_el) + abs(e_fr) + abs(work_term))
                        pending = (d_new, e_d, margin)
                        d_k = np.clip(d_k + omega * (d_new - d_k), lower, 1.0)
                        # the energy test of the next half-step compares with d_hat's energy
                        e_prev = e_d + margin
                    else:
                        d_k = d_new
                        e_prev = e_d
            except _Failure as exc:
                _raise_cut_off(body, d_k, fixed, load, step, s, s_done, u, d)
                raise PhaseFieldConvergenceError(
                    f"load step {step} (factor {s:g}): {exc}{_broken_band_hint(exc, d_k, split)}", step_index=step,
                    load_factor=s_done, displacement=u.reshape(-1, 2).copy(), damage=d.copy(),
                    iterate_damage=d_k.copy()) from None
            if not converged:
                raise PhaseFieldConvergenceError(
                    f"load step {step} (factor {s:g}): no convergence in {staggered_iteration_limit} staggered "
                    f"iterations (last damage change {change:.3g})", step_index=step, load_factor=s_done,
                    displacement=u.reshape(-1, 2).copy(), damage=d.copy(), iterate_damage=d_k.copy())
            # the converged displacement for the final damage
            try:
                u_k, state = body.solve_displacement(u_k, d_k, s, load, fixed, values, rtol)
            except _Failure as exc:
                _raise_cut_off(body, d_k, fixed, load, step, s, s_done, u, d)
                raise PhaseFieldConvergenceError(
                    f"load step {step} (factor {s:g}): {exc}{_broken_band_hint(exc, d_k, split)}", step_index=step,
                    load_factor=s_done, displacement=u.reshape(-1, 2).copy(), damage=d.copy(),
                    iterate_damage=d_k.copy()) from None
            strain_energy = body.strain_energy(state)
            share = (k * float(body.area @ state["psi_p"]) / strain_energy
                     if s != 0 and load.any() and strain_energy > 0 else 0.0)
            if share > SEPARATION_SHARE:
                raise PhaseFieldConvergenceError(
                    f"load step {step} (factor {s:g}): the body separated under the traction: the residual stiffness "
                    f"carries {share:.3g} of the strain energy, so it alone carries the load; a traction cannot follow a "
                    "crack through the body (prescribe a displacement instead)", step_index=step,
                    load_factor=s_done, displacement=u.reshape(-1, 2).copy(), damage=d.copy(),
                    iterate_damage=d_k.copy())
            if s != 0 and load.any():
                _raise_cut_off(body, d_k, fixed, load, step, s, s_done, u, d, state)
            u, d, s_done = u_k, d_k, float(s)
            body.commit(state)
            driving = (1.0 - d[body.t].mean(axis=1)) * body.driving(state)
            top = float(driving.max()) if driving.size else 0.0
            tip_parts = []
            if top > 0:
                tip = driving >= DRIVING_SHARE * top
                coarse = int(np.count_nonzero(tip & (body.h > RESOLUTION_LIMIT * ell)))
                if coarse:
                    tip_parts.append(f"{coarse} of the {int(tip.sum())} triangle(s) with the largest damage driving "
                                     f"force (1 - d) psi+ are longer than {RESOLUTION_LIMIT:g} length_scale (largest "
                                     f"{float(body.h[tip].max() / ell):.3g} l): a crack starting there carries a larger "
                                     "load than on a fine mesh")
            reaction = np.where(fixed_mask, state["force"] - s * load, 0.0)
            external = np.where(fixed_mask, state["force"], s * load)
            work += 0.5 * float((external + prev_ext) @ (u - (history["u"][-1].ravel() if history["u"] else 0.0)))
            prev_ext = external
            damaged = (d[body.t] >= 0.5).any(axis=1)
            resolution = float((body.h[damaged] / ell).max()) if damaged.any() else 0.0
            coarse_parts = list(tip_parts)
            if resolution > RESOLUTION_LIMIT:
                coarse = int(np.count_nonzero(damaged & (body.h > RESOLUTION_LIMIT * ell)))
                coarse_parts.insert(0, f"{coarse} damaged triangle(s) longer than {RESOLUTION_LIMIT:g} length_scale "
                                       f"(largest {resolution:.3g} l)")
            if coarse_parts:
                notes[PhaseFieldResolutionWarning].append(
                    (step, float(s), f"load factor {s:g}: " + "; ".join(coarse_parts) + "; refine the mesh where the "
                                     "crack starts and runs"))
            fracture = cracked_area(d)
            grown = (fracture - fracture_before) / band_width
            raised = abs(float(s) - s_before) > JUMP_LOAD * max(abs(float(s)), abs(s_before))
            if grown > JUMP_LENGTH * ell and raised:
                notes[PhaseFieldLoadStepWarning].append(
                    (step, float(s), f"load factor {s:g}: the crack grew by about {grown / ell:.3g} l (damaged area "
                                     f"over the band width) in one step from load factor {s_before:g}: the crack path and length then "
                                     "depend on the load step; load in smaller steps where the crack grows"))
            fracture_before, s_before = fracture, float(s)
            largest_energy = max(largest_energy, strain_energy)
            if strain_energy > CLOSURE_FLOOR * largest_energy:
                shares = _band_shares(body, d, u, state, split)
                loss = max((c[0] for c in shares), default=0.0)
                lock = max((c[1] for c in shares), default=0.0)
                if split != "spectral" and loss >= CLOSURE_LOSS:
                    advice = ("use split='spectral' (with residual_stiffness 1e-4 if its displacement solve does not "
                              "converge); spectral is itself 5 to 27 % too stiff where a crack is open and oblique or "
                              "sheared, and that run warns then, as it does when the band locks (the faces slide): no "
                              "split of this engine models the contact there, and the reaction is only a bound")
                    notes[PhaseFieldCrackClosureWarning].append(
                        (step, float(s), f"load factor {s:g}: the broken band is pressed shut or sheared, and split "
                                         f"{split!r} drops contact energy {loss:.3g} of the strain energy near the "
                                         "crack ("
                                         + ("none of the contact is kept" if split == "none" else
                                            "only its volumetric part is kept")
                                         + "): where it is pressed shut the reaction is too low; a band that slides "
                                         "can also trip this check, and the reaction may then be right; "
                                         f"{advice}"))
                pressed = [c[3][0] for c in shares if c[3] is not None and c[3][1]]
                if split != "spectral" and pressed and loss < CLOSURE_LOSS:
                    # a band that has flowed plastically: its elastic strain keeps little of the contact, the
                    # strain trace (which does not flow) says it is pressed shut (the ductile engine's pressed_piece)
                    notes[PhaseFieldCrackClosureWarning].append(
                        (step, float(s), f"load factor {s:g}: the broken band has yielded and is pressed shut (the "
                                         f"strain trace is negative over {max(pressed):.3g} of its fully broken area); "
                                         f"split {split!r} "
                                         + ("keeps none of the contact" if split == "none" else
                                            "keeps only the volumetric part of the contact")
                                         + " and the plastic flow takes the rest: the reaction is too low; no split "
                                         "of this engine keeps the contact of a yielded band"))
                contact = max((c[2] for c in shares), default=0.0)
                if reference_body is not None and shares and contact < CLOSURE_LOSS and not pressed:
                    # no crack closed: an open crack's faces carry nothing, so split "none" with the same damage is the
                    # reference; one more displacement solve, from the converged displacement
                    if reference is None:
                        reference = reference_body()
                    reference.adopt(body)
                    try:
                        u_none, state_none = reference.solve_displacement(u, d, s, load, fixed, values, rtol)
                    except _Failure:
                        u_none = None
                    if u_none is not None:
                        e_none = reference.strain_energy(state_none)
                        gap = open_crack_difference(_OPEN_CRACK_CHECKS, step, s, contact, strain_energy, e_none,
                                                    state["energy"] - s * float(load @ u),
                                                    state_none["energy"] - s * float(load @ u_none),
                                                    largest_reference)
                        largest_reference = max(largest_reference, e_none)
                        if gap is not None and gap > SPLIT_STIFFNESS:
                            notes[PhaseFieldBandLockingWarning].append((step, float(s), open_crack_text(s, split, gap)))
                if lock >= LOCKING_SHARE:
                    notes[PhaseFieldBandLockingWarning].append(
                        (step, float(s), f"load factor {s:g}: the broken band carries a traction a frictionless crack "
                                         f"cannot (shear, or across an open band), energy {lock:.3g} of the strain "
                                         f"energy near the crack, kept undegraded by split {split!r}: the reaction "
                                         "there is too large; no split of this engine releases a sliding crack"))
            history["s"].append(float(s))
            history["u"].append(u.reshape(-1, 2).copy())
            history["d"].append(d.copy())
            history["r"].append(reaction.reshape(-1, 2))
            history["el"].append(strain_energy)
            history["fr"].append(body.fracture_energy(d))
            history["w"].append(work)
            history["it"].append(it)
            history["dd"].append(change)
            history["rej"].append(stats["rejected"] - rejected_before)
            history["res"].append(resolution)
    finally:
        _flush_step_warnings(notes, stacklevel)
    return body, u, d, state, history


def solve_phase_field_fracture_2d(mesh, *, youngs_modulus, poisson_ratio, plane, critical_energy_release_rate,
                                  length_scale, prescribed_displacement, load_factors, model="AT2", split="none",
                                  traction=None, prescribed_damage=None, initial_damage=None,
                                  residual_stiffness=1e-6, damage_tolerance=1e-5, energy_tolerance=1e-8,
                                  staggered_iteration_limit=2000, relative_tolerance=1e-10,
                                  staggered_scheme="over-relaxed"):
    """Quasi-static phase-field brittle fracture along load factors; returns ``PhaseFieldFracture2DResult``.

    mesh: a ``galerkin.mesh.Mesh`` (P1). youngs_modulus (Pa, > 0), poisson_ratio (-1 < nu < 0.5) and
    plane ("strain" or "stress") give the elasticity. critical_energy_release_rate Gc (N/m, > 0),
    length_scale l (m, > 0), model "AT1" or "AT2", split "none", "volumetric-deviatoric" or "spectral" (the
    last two in plane strain only). residual_stiffness k in [0, 1e-2]. prescribed_displacement
    {(node or boundary_edges tag, component): m} and traction {tag: (2,) Pa} are multiplied by each load
    factor (any finite sequence: loading, unloading). prescribed_damage {node or tag: value in [0, 1]} is held
    from the start (e.g. an initial crack); initial_damage (N,) values in [0, 1] start the damage, which then
    only grows (d_n >= d_(n-1), d <= 1). The mesh is refused when no triangle has a longest edge of at most
    RESOLUTION_LIMIT * l; a step that leaves a damaged triangle (d >= 0.5 at a node) longer than that warns
    (PhaseFieldResolutionWarning). The staggered loop of a step stops when the largest damage change is at
    most damage_tolerance and the energy decrease of the iteration is at most energy_tolerance times the
    energy scale; staggered_iteration_limit iterations, an active-set cycle or a KKT residual above
    KKT_TOLERANCE raise PhaseFieldConvergenceError. relative_tolerance is the displacement Newton test.
    staggered_scheme "over-relaxed" (the default) moves the damage past each alternate-minimisation update,
    d <- clip(d_k + omega (d_hat - d_k)) within the bounds (omega from OVER_RELAXATION), and keeps the move only
    when the energy after the next displacement solve is not above that of d_hat (within ENERGY_ROUNDING machine
    epsilons of the energy terms); otherwise it returns to d_hat and halves omega - 1. "alternate" is plain
    alternate minimisation. The stopping rule is the same for both, on the alternate-minimisation update. Where a
    step is unstable (the crack runs and the energy drops at once), the two schemes may reach different branches.
    """
    _body, u, d, state, history = staggered_solve(
        mesh, make_body=_Body, caller="solve_phase_field_fracture_2d", stacklevel=4, youngs_modulus=youngs_modulus,
        poisson_ratio=poisson_ratio, plane=plane, critical_energy_release_rate=critical_energy_release_rate,
        length_scale=length_scale, prescribed_displacement=prescribed_displacement, load_factors=load_factors,
        model=model, split=split, traction=traction, prescribed_damage=prescribed_damage,
        initial_damage=initial_damage, residual_stiffness=residual_stiffness, damage_tolerance=damage_tolerance,
        energy_tolerance=energy_tolerance, staggered_iteration_limit=staggered_iteration_limit,
        relative_tolerance=relative_tolerance, staggered_scheme=staggered_scheme)
    stress = np.zeros((len(mesh.triangles), 2, 2))
    stress[:, 0, 0], stress[:, 1, 1] = state["stress"][:, 0], state["stress"][:, 1]
    stress[:, 0, 1] = stress[:, 1, 0] = state["stress"][:, 2]
    return PhaseFieldFracture2DResult(
        displacement=u.reshape(-1, 2), damage=d, stress=stress, load_factor=np.array(history["s"]),
        displacement_history=np.array(history["u"]), damage_history=np.array(history["d"]),
        reaction_force_per_depth_history=np.array(history["r"]),
        strain_energy_per_depth=np.array(history["el"]), fracture_energy_per_depth=np.array(history["fr"]),
        external_work_per_depth=np.array(history["w"]), staggered_iterations=np.array(history["it"]),
        staggered_damage_change=np.array(history["dd"]),
        staggered_rejected_moves=np.array(history["rej"], dtype=int),
        resolution=np.array(history["res"]), plane=plane, model=model, split=split,
        staggered_scheme=staggered_scheme)


# -- shared with galerkin.phase_field_fracture3d; not part of this module's API (not in __all__) -----------------
C_W = _C_W
SubproblemFailure = _Failure
check_positive_scalar = _positive_scalar
check_load_factors = _load_factors
solve_damage_subproblem = _solve_d

# shared with galerkin.phase_field_ductile2d (public names outside __all__)
PhaseFieldBody = _Body
PhaseFieldFailure = _Failure
solve_displacement = _solve_u
spd_solve = _spd_solve
positive_scalar = _positive_scalar

# shared with both
flush_step_warnings = _flush_step_warnings
open_crack_checks = _OPEN_CRACK_CHECKS
