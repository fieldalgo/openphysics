# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Quasi-static brittle fracture of 3D P1 tetrahedral bodies by the phase-field (variational) regularisation.

The 3D counterpart of ``galerkin.phase_field_fracture2d``: a damage field d (P1, 0 intact, 1 broken) and the
displacement u (P1, three components) are a stationary point (reached by alternate minimisation; not
necessarily a minimum) of the regularised Griffith energy (Bourdin, Francfort and Marigo, J. Mech. Phys. Solids
48 (2000) 797):

    E(u, d) = int [ g(d) psi+(eps) + psi-(eps) ] dV + Gc / c_w int [ w(d) / l + l |grad d|^2 ] dV - W(u),
    g(d) = (1 - d)^2 + k.

AT2: w = d^2, c_w = 2; AT1: w = d, c_w = 8/3. Splits: "none", "volumetric-deviatoric" (psi+ = K <tr eps>+^2 / 2 +
mu |dev eps|^2) and "spectral" (psi+ = lam <tr eps>+^2 / 2 + mu sum <eps_i>+^2 over the three principal strains,
its tangent by the divided differences of the eigenvalues). Irreversibility d_n >= d_(n-1) and d <= 1: the damage
subproblem at fixed u is the bound-constrained convex QP of the planar engine, solved by the same active-set
method with the same band, interior-point start and KKT check.

Per load factor, alternate minimisation (u at fixed d by Newton's method; d at fixed u by the QP) until the
largest damage change is at most damage_tolerance and the energy decrease of the iteration is at most
energy_tolerance of the energy scale. The displacement systems are factorised by SuperLU up to DIRECT_LIMIT free
displacement unknowns and solved above it by conjugate gradients with galerkin's smoothed-aggregation AMG for
elasticity (PyAMG), each solve accepted only at a backward error of ACCEPT_TOLERANCE; an unaccepted solve raises
PhaseFieldConvergenceError (there is no fallback to the direct solver). See
docs/packages/galerkin/phase_field_fracture3d.md.
"""
from __future__ import annotations

import warnings
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.sparse import csgraph

from ._public import ResultSurface, refuse_tagged_text, refuse_text
from .core.checks import contains_live, one_of
from .core.tets import tet_gradients as _tet_gradients
from .mesh3d import Mesh3D
from .phase_field_fracture2d import (ACTIVE_SET_BAND, ENERGY_CHECK_ROUNDING, ENERGY_INCREASE, KKT_TOLERANCE,
                                     LENGTH_SCALE_WARNING, MODELS, NEWTON_LIMIT, RESOLUTION_LIMIT, SEPARATION_SHARE,
                                     SPLITS, PhaseFieldConvergenceError, PhaseFieldResolutionWarning)
from .phase_field_fracture2d import DRIVING_SHARE, PIECE_DAMAGE, pieces_held_by_broken_nodes
from .phase_field_fracture2d import JUMP_LENGTH, JUMP_LOAD, PhaseFieldLoadStepWarning
from .phase_field_fracture2d import (CLOSURE_FLOOR, CLOSURE_LOSS, CLOSURE_REACH, LOCKING_SHARE, NORMAL_REACH,
                                     SPLIT_STIFFNESS, PhaseFieldBandLockingWarning, PhaseFieldCrackClosureWarning)
from .phase_field_fracture2d import C_W as _C_W
from .phase_field_fracture2d import SubproblemFailure as _Failure
from .phase_field_fracture2d import check_load_factors as _load_factors
from .phase_field_fracture2d import check_positive_scalar as _positive_scalar
from .phase_field_fracture2d import flush_step_warnings as _flush_step_warnings
from .phase_field_fracture2d import open_crack_difference as _open_crack_difference
from .phase_field_fracture2d import open_crack_text as _open_crack_text
from .phase_field_fracture2d import solve_damage_subproblem as _solve_d

_EPS = np.finfo(float).eps
#: the length-scale warning (LENGTH_SCALE_WARNING of the planar module, 0.25) compares l with the middle of the
#: body's three extents: a crack's surface energy falls to about tanh(H / (2 l)) of Gc (AT2) when the extent H
#: across the crack is small, and a crack spans the two others. The smallest extent is often the thickness along a
#: crack front (the thin prism of T1, which no crack crosses), where the band fits; the middle one warns for a strip
#: as narrow as about 4 l across its crack. A thin plate split in its own plane (the extent across the crack the
#: smallest) is not warned.
#: a load step warns (PhaseFieldLoadStepWarning) when the crack area it grows exceeds JUMP_LENGTH l x min(JUMP_LENGTH
#: l, the body's smallest extent) (the planar JUMP_LENGTH = 2: a front of 2 l advancing 2 l, or a front as short as a
#: thin body's thickness advancing 2 l; the area is used, not the advance along the front, whose length the engine
#: does not measure) while the load factor rises by more than JUMP_LOAD of its size. The area is the volume of
#: the tetrahedra with mean d >= 0.5 over the band's width there (2 l ln 2 for AT2, 4 l (1 - 1/sqrt 2) for AT1, as
#: planar): diffuse damage below 0.5 (AT2 damages from zero load) does not count
#: the closing and locking rules of the planar engine on the tetrahedra, with its constants (set on planar cases,
#: post hoc for 3D). In a connected piece of broken tetrahedra (mean d >= 0.9, sharing a node), n is the principal
#: direction of the damage-gradient structure tensor sum vol grad d grad d^T over the tetrahedra within NORMAL_REACH
#: l, and a tetrahedron is closed where s = n.(C eps).n < 0 (C undamaged; per tetrahedron, not a band mean). Split
#: "none" or "volumetric-deviatoric" warns (PhaseFieldCrackClosureWarning) when the contact it drops,
#: sum vol max(s^2 / 2M - psi-_split, 0) where closed (M = lam + 2 mu, psi-_split = 0 for "none"), is at least
#: CLOSURE_LOSS of the strain energy within CLOSURE_REACH l of the piece; every split warns
#: (PhaseFieldBandLockingWarning) when the undegraded kept stress sigma- puts on the band a traction a frictionless
#: crack cannot carry, sum vol (t_t^2 / 2 mu + t_n^2 / 2M) (t = sigma- n; t_n only its tension where closed), at least
#: LOCKING_SHARE of that energy. Where no crack is closed (every piece's contact share s^2 / 2M below CLOSURE_LOSS),
#: split "volumetric-deviatoric" or "spectral" also warns PhaseFieldBandLockingWarning when, against one more
#: displacement solve with the step's damage and split "none", D = (Pi_s - Pi_n) / max(E_s, E_n) exceeds
#: SPLIT_STIFFNESS (Pi the strain energy less the work of the traction; prescribed displacements do no work; the planar
#: rule of amendment 4b). A step whose strain energy is at most CLOSURE_FLOOR of the run's largest is not judged, and
#: the comparison is silent when max(E_s, E_n) is at most CLOSURE_FLOOR of the largest E_n of the path so far
#: a private hook for long study runs, not part of the API (None in normal use): an object whose start(step) returns
#: None or (iteration, displacement (N, 3), damage (N,)) to resume that step's staggered loop from a saved iterate,
#: and whose iteration(step, iteration, displacement, damage) is called after every staggered iteration
_staggered_hook = None
#: the open-crack comparisons of the last solve, for tests and studies (not part of the API): the planar
#: _OPEN_CRACK_CHECKS entries (step, load_factor, contact, strain_energy, reference_energy, potential,
#: reference_potential, floored, energy_difference)
_OPEN_CRACK_CHECKS = []

__all__ = ["MODELS", "SPLITS", "LINEAR_SOLVERS", "RESOLUTION_LIMIT", "KKT_TOLERANCE", "ACTIVE_SET_BAND",
           "DIRECT_LIMIT", "DIRECT_FORCED_LIMIT", "MAX_TETS", "MAX_FREE_DOFS", "HISTORY_LIMIT_BYTES",
           "ACCEPT_TOLERANCE", "STRENGTH_WARNING", "STRENGTH_DAMAGE", "POISSON_LOCKING_WARNING",
           "PhaseFieldFracture3DResult", "PhaseFieldConvergenceError",
           "PhaseFieldResolutionWarning", "PhaseFieldStrengthWarning", "PhaseFieldLoadStepWarning",
           "PhaseFieldCrackClosureWarning", "PhaseFieldBandLockingWarning", "solve_phase_field_fracture_3d"]

LINEAR_SOLVERS = ("auto", "direct", "amg-cg")
#: free displacement unknowns up to which "auto" factorises by SuperLU (about 2.5 GB of fill)
DIRECT_LIMIT = 60_000
#: free displacement unknowns above which a forced "direct" solve is refused (6.0 GB measured at 105k)
DIRECT_FORCED_LIMIT = 120_000
#: tetrahedra above which a mesh is refused before the solve (time, not memory)
MAX_TETS = 600_000
#: free displacement unknowns above which a mesh is refused before the solve
MAX_FREE_DOFS = 300_000
#: the saved histories (load factors x nodes x (3 + 1 + 3) x 8 bytes) above which a path is refused before the solve
HISTORY_LIMIT_BYTES = 2 * 1024 ** 3
#: an iterative displacement solve is accepted when ||K x - b|| <= ACCEPT_TOLERANCE (||K|| ||x|| + ||b||), ||K|| the
#: largest absolute row sum of the free block
ACCEPT_TOLERANCE = 1e-12
#: conjugate-gradient iterations of one solve and corrections of an unaccepted one
CG_LIMIT, CG_CORRECTIONS = 5000, 3
#: the mean largest principal stress of the tetrahedra before their peak above this fraction of uniform_strength
#: warns
STRENGTH_WARNING = 0.8
#: a tetrahedron is before its peak while every node's damage is below the damage of a homogeneous bar at its peak
#: stress: 0 for AT1 (an elastic stage; 0.01 allows rounding), 1/4 for AT2, which damages from zero load (at 0.8 of
#: the strength d is about 0.09, while an AT2 element below d = 0.01 carries at most 0.30 of it)
STRENGTH_DAMAGE = {"AT1": 0.01, "AT2": 0.25}
#: a Poisson ratio above this warns: P1 tetrahedra lock as nu approaches 1/2
POISSON_LOCKING_WARNING = 0.49

_VOL = np.zeros((6, 6))
_VOL[:3, :3] = 1.0
_FULL = np.diag([1.0, 1.0, 1.0, 0.5, 0.5, 0.5])
_DEV = np.zeros((6, 6))
_DEV[:3, :3] = np.eye(3) - 1.0 / 3.0
_DEV[3:, 3:] = 0.5 * np.eye(3)
#: Voigt order of strains and stresses: xx, yy, zz, yz, xz, xy (engineering shear strains)
_PAIRS = ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))


class PhaseFieldStrengthWarning(UserWarning):
    """The mean largest principal stress of the tetrahedra before their peak (every node's damage below
    STRENGTH_DAMAGE of the model) exceeds STRENGTH_WARNING of the uniform strength of the given length scale: the
    load may be governed by strength, not by a crack's toughness."""


@dataclass(frozen=True)
class PhaseFieldFracture3DResult(ResultSurface):
    """Load path of a 3D phase-field fracture solve (SI units); K load factors, N nodes, T tetrahedra.

    displacement (N, 3) and damage (N,) and stress (T, 3, 3) at the last factor; load_factor (K,);
    displacement_history (K, N, 3) and damage_history (K, N); reaction_force_history (K, N, 3), the force the
    prescribed displacements exert (zero at free components); strain_energy, fracture_energy and external_work
    (K,) in J (the work by the trapezoidal rule along the path from the unloaded state); staggered_iterations
    and staggered_damage_change (K,); resolution (K,), the largest longest-edge / length_scale among
    tetrahedra with d >= 0.5 at a node (0 if none); linear_solver ("direct" or "amg-cg") and linear_iterations
    (K,), the conjugate-gradient iterations of each step (0 for the direct solver); uniform_strength (Pa), the
    peak stress of a homogeneous uniaxial bar of the model at this length scale.
    """
    UNITS = MappingProxyType({
        "displacement": "m", "damage": "1", "stress": "Pa", "load_factor": "1", "displacement_history": "m",
        "damage_history": "1", "reaction_force_history": "N", "strain_energy": "J", "fracture_energy": "J",
        "external_work": "J", "staggered_iterations": "1", "staggered_damage_change": "1", "resolution": "1",
        "linear_iterations": "1", "uniform_strength": "Pa"})
    BASIS = "3d"
    PER_DEPTH_KIND = "forces and energies"

    displacement: np.ndarray
    damage: np.ndarray
    stress: np.ndarray
    load_factor: np.ndarray
    displacement_history: np.ndarray
    damage_history: np.ndarray
    reaction_force_history: np.ndarray
    strain_energy: np.ndarray
    fracture_energy: np.ndarray
    external_work: np.ndarray
    staggered_iterations: np.ndarray
    staggered_damage_change: np.ndarray
    resolution: np.ndarray
    linear_iterations: np.ndarray
    model: str
    split: str
    linear_solver: str
    uniform_strength: float


# ----------------------------------------------------------------------------- energy densities

def _lame(e, nu):
    return e * nu / ((1 + nu) * (1 - 2 * nu)), e / (2 * (1 + nu))


def _tensor(strain):
    t = np.empty(strain.shape[:-1] + (3, 3))
    t[..., 0, 0], t[..., 1, 1], t[..., 2, 2] = strain[..., 0], strain[..., 1], strain[..., 2]
    t[..., 1, 2] = t[..., 2, 1] = strain[..., 3] / 2
    t[..., 0, 2] = t[..., 2, 0] = strain[..., 4] / 2
    t[..., 0, 1] = t[..., 1, 0] = strain[..., 5] / 2
    return t


def _stress_tensor(stress):
    """(T, 3, 3) from Voigt stresses [xx, yy, zz, yz, xz, xy] (tensor components; no halving)."""
    t = np.empty(stress.shape[:-1] + (3, 3))
    for c, (i, j) in enumerate(_PAIRS):
        t[..., i, j] = t[..., j, i] = stress[..., c]
    return t


def _voigt(tensor):
    return np.stack([tensor[..., i, j] for i, j in _PAIRS], axis=-1)


_UNIT = _tensor(np.eye(6))         # (6, 3, 3): the strain tensor of each unit engineering strain


def _positive_part(strain):
    """Positive part eps+ (T, 3, 3) of the strain and its derivative (T, 6, 6) in Voigt form (rows: tensor
    components xx, yy, zz, yz, xz, xy of d eps+; columns: d of the engineering strains).

    eps+ = Q diag(<lam>+) Q^T. Its derivative in the eigenbasis is the Hadamard product with the divided
    differences F_ij = (<lam_i>+ - <lam_j>+) / (lam_i - lam_j), and F_ij = H(lam) at the mean of two
    eigenvalues within 1e-8 of the largest |lam| of the element, H = 1 for lam > 0, 0 for lam < 0 and 1/2 at an
    eigenvalue exactly on its kink (lam = 0): there eps+ has no derivative, and 1/2 keeps the tangent between
    the two one-sided derivatives in every direction (at zero strain d eps+ = I / 2)."""
    n = len(strain)
    eps = _tensor(strain)
    plus = np.zeros_like(eps)
    deriv = np.zeros((n, 6, 6))
    if n == 0:
        return plus, deriv
    lam, q = np.linalg.eigh(eps)
    pos_all = lam[:, 0] > 0
    plus[pos_all] = eps[pos_all]
    deriv[pos_all] = _FULL
    mixed = ~pos_all & (lam[:, 2] >= 0)
    if np.any(mixed):
        lm, qm = lam[mixed], q[mixed]
        f = np.maximum(lm, 0.0)
        plus[mixed] = np.matmul(qm * f[:, None, :], np.swapaxes(qm, 1, 2))
        li, lj = lm[:, :, None], lm[:, None, :]
        gap = li - lj
        close = np.abs(gap) <= 1e-8 * np.abs(lm).max(axis=1)[:, None, None]
        mean = 0.5 * (li + lj)
        with np.errstate(divide="ignore", invalid="ignore"):
            divided = (f[:, :, None] - f[:, None, :]) / gap
        fd = np.where(close, np.where(mean > 0, 1.0, np.where(mean < 0, 0.0, 0.5)), divided)
        qt = np.swapaxes(qm, 1, 2)
        for j in range(6):
            p = np.matmul(qt, np.matmul(_UNIT[j], qm))
            dplus = np.matmul(qm, np.matmul(fd * p, qt))
            deriv[mixed, :, j] = _voigt(dplus)
    return plus, deriv


def energy_density(strain, *, youngs_modulus, poisson_ratio, split, tangent=True):
    """psi+ (T,), psi- (T,), sigma+ and sigma- (T, 6) [xx, yy, zz, yz, xz, xy] and, with tangent, C+ and C-
    (T, 6, 6) of the engineering strains (T, 6) [exx, eyy, ezz, gyz, gxz, gxy]."""
    strain = np.asarray(strain, dtype=float)
    n = len(strain)
    lam, mu = _lame(float(youngs_modulus), float(poisson_ratio))
    tr = strain[:, 0] + strain[:, 1] + strain[:, 2]
    vol = np.array([1.0, 1.0, 1.0, 0.0, 0.0, 0.0])
    if split == "none":
        d = lam * _VOL + mu * np.diag([2.0, 2.0, 2.0, 1.0, 1.0, 1.0])
        sig = strain @ d.T
        psi = 0.5 * np.einsum("ti,ti->t", sig, strain)
        out = [psi, np.zeros(n), sig, np.zeros_like(sig)]
        if tangent:
            out += [np.broadcast_to(d, (n, 6, 6)).copy(), np.zeros((n, 6, 6))]
        return tuple(out)
    tp, tm = np.maximum(tr, 0.0), np.minimum(tr, 0.0)
    hp = (tr > 0).astype(float)
    if split == "volumetric-deviatoric":
        k = lam + 2 * mu / 3
        eps = _tensor(strain)
        dev = eps - (tr / 3)[:, None, None] * np.eye(3)
        dev2 = np.einsum("tij,tij->t", dev, dev)
        psi_p = k / 2 * tp ** 2 + mu * dev2
        psi_m = k / 2 * tm ** 2
        sig_p = k * tp[:, None] * vol + 2 * mu * _voigt(dev)
        sig_m = k * tm[:, None] * vol
        out = [psi_p, psi_m, sig_p, sig_m]
        if tangent:
            out += [k * hp[:, None, None] * _VOL + 2 * mu * _DEV, k * (1 - hp)[:, None, None] * _VOL]
        return tuple(out)
    plus, deriv = _positive_part(strain)
    eps = _tensor(strain)
    minus = eps - plus
    psi_p = lam / 2 * tp ** 2 + mu * np.einsum("tij,tij->t", plus, plus)
    psi_m = lam / 2 * tm ** 2 + mu * np.einsum("tij,tij->t", minus, minus)
    sig_p = lam * tp[:, None] * vol + 2 * mu * _voigt(plus)
    sig_m = lam * tm[:, None] * vol + 2 * mu * _voigt(minus)
    out = [psi_p, psi_m, sig_p, sig_m]
    if tangent:
        out += [lam * hp[:, None, None] * _VOL + 2 * mu * deriv,
                lam * (1 - hp)[:, None, None] * _VOL + 2 * mu * (_FULL - deriv)]
    return tuple(out)


def uniform_strength(youngs_modulus, critical_energy_release_rate, length_scale, model):
    """Peak stress (Pa) of a homogeneous uniaxial bar (uniaxial stress, modulus E): AT1 sqrt(3 E Gc / (8 l)),
    AT2 (9 / 16) sqrt(E Gc / (3 l)) (the maximum of (1 - d)^2 E e along the homogeneous branch)."""
    e, gc, ell = float(youngs_modulus), float(critical_energy_release_rate), float(length_scale)
    if model == "AT1":
        return float(np.sqrt(3 * e * gc / (8 * ell)))
    return float(9.0 / 16.0 * np.sqrt(e * gc / (3 * ell)))


# ----------------------------------------------------------------------------- inputs

def _nodes_of(target, mesh, name):
    if isinstance(target, str):
        if target not in mesh.boundary:
            raise ValueError(f"{name}: unknown boundary tag {target!r}")
        return np.unique(np.asarray(mesh.boundary[target], dtype=int))
    if isinstance(target, (int, np.integer)) and not isinstance(target, bool) and 0 <= target < len(mesh.nodes):
        return np.array([int(target)])
    raise ValueError(f"{name}: node index out of range or not an integer: {target!r}")


def _dirichlet(prescribed_displacement, mesh):
    refuse_tagged_text("prescribed_displacement", prescribed_displacement)
    if not isinstance(prescribed_displacement, Mapping) or not prescribed_displacement:
        raise ValueError("prescribed_displacement: a nonempty mapping of (node or boundary tag, component) to m")
    values = {}
    for key, value in prescribed_displacement.items():
        if not (isinstance(key, tuple) and len(key) == 2) or isinstance(key[1], bool) or key[1] not in (0, 1, 2):
            raise ValueError("prescribed_displacement: keys are (node or boundary tag, component 0, 1 or 2)")
        if contains_live(value):
            raise TypeError("prescribed_displacement: NumPy numbers only (JAX/PyTorch values are not supported)")
        if isinstance(value, bool) or not isinstance(value, (int, float, np.integer, np.floating)) \
                or not np.isfinite(value):
            raise ValueError(f"prescribed_displacement[{key!r}]: a finite number in m")
        for node in _nodes_of(key[0], mesh, "prescribed_displacement"):
            dof = 3 * int(node) + key[1]
            if dof in values and values[dof] != float(value):
                raise ValueError(f"prescribed_displacement: node {node} component {key[1]} is given two values")
            values[dof] = float(value)
    dofs = np.array(sorted(values), dtype=int)
    return dofs, np.array([values[d] for d in dofs])


def _traction_load(traction, mesh):
    load = np.zeros(3 * len(mesh.nodes))
    if traction is None:
        return load
    refuse_tagged_text("traction", traction)
    if not isinstance(traction, Mapping):
        raise ValueError("traction: a mapping of tagged face names to (3,) Pa")
    for tag, vector in traction.items():
        if tag not in mesh.tagged_faces:
            raise ValueError(f"traction: unknown tagged face name {tag!r}")
        if contains_live(vector):
            raise TypeError("traction: NumPy numbers only (JAX/PyTorch values are not supported)")
        t = np.asarray(vector, dtype=float)
        if t.shape != (3,) or not np.all(np.isfinite(t)):
            raise ValueError(f"traction[{tag!r}]: a finite (3,) vector in Pa")
        faces = np.asarray(mesh.tagged_faces[tag], dtype=int).reshape(-1, 3)
        p = mesh.nodes[faces]
        area = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
        for c in range(3):
            np.add.at(load, 3 * faces.ravel() + c, np.repeat(area / 3, 3) * t[c])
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
        raise ValueError(f"{name}: a mapping of nodes or boundary tags to damage values in [0, 1]")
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


def _check_supports(mesh, fixed):
    """Every node in a tetrahedron, and every connected part of the mesh held against its six rigid motions by
    the prescribed displacements (the rank test of the near-null space of elasticity)."""
    from scipy.sparse.csgraph import connected_components
    t, p = np.asarray(mesh.tets), np.asarray(mesh.nodes, dtype=float)
    used = np.zeros(len(p), dtype=bool)
    used[t.ravel()] = True
    if not used.all():
        lonely = np.flatnonzero(~used)
        raise ValueError(f"mesh: {len(lonely)} node(s) belong to no tetrahedron (first {int(lonely[0])}); "
                         "remove them")
    rows = np.repeat(t, 4, axis=1).ravel()
    cols = np.tile(t, (1, 4)).ravel()
    graph = sp.coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(p), len(p)))
    count, labels = connected_components(graph, directed=False)
    node, comp = fixed // 3, fixed % 3
    for c in range(count):
        members = np.flatnonzero(labels == c)
        mine = labels[node] == c
        if not _holds_rigid_motions(p[members], p[node[mine]], comp[mine]):
            raise ValueError(f"prescribed_displacement: the part of the body with node {int(members[0])} is free to "
                             "move rigidly (a translation or a rotation is not held); prescribe displacements "
                             "that hold the three translations and three rotations of every part")


def _holds_rigid_motions(points, held_points, components):
    """Whether (point, component) pairs hold the six rigid motions of a part with the given points."""
    if len(components) < 6:
        return False
    centre = points.mean(axis=0)
    scale = max(float(np.ptp(points, axis=0).max()), 1e-300)
    x, y, z = ((held_points - centre) / scale).T
    k = components
    rigid = np.zeros((len(k), 6))
    rigid[np.arange(len(k)), k] = 1.0
    rigid[:, 3] = np.where(k == 1, -z, np.where(k == 2, y, 0.0))
    rigid[:, 4] = np.where(k == 0, z, np.where(k == 2, -x, 0.0))
    rigid[:, 5] = np.where(k == 0, -y, np.where(k == 1, x, 0.0))
    return np.linalg.matrix_rank(rigid, tol=1e-10) == 6


# ----------------------------------------------------------------------------- the solver

class _Body:
    def __init__(self, mesh, e, nu, split, gc, ell, model, k):
        self.p, self.t = mesh.nodes, mesh.tets
        grads, vol = _tet_gradients(mesh)
        if np.any(~np.isfinite(vol)) or np.any(vol <= 0):
            raise ValueError("mesh: every tetrahedron must have a positive volume")
        self.grad = grads
        n_t = len(self.t)
        # the volume, named as in the planar body so the shared damage QP applies
        self.area = vol
        b = np.zeros((n_t, 6, 12))
        for a in range(4):
            gx, gy, gz = grads[:, a, 0], grads[:, a, 1], grads[:, a, 2]
            c = 3 * a
            b[:, 0, c], b[:, 1, c + 1], b[:, 2, c + 2] = gx, gy, gz
            b[:, 3, c + 1], b[:, 3, c + 2] = gz, gy
            b[:, 4, c], b[:, 4, c + 2] = gz, gx
            b[:, 5, c], b[:, 5, c + 1] = gy, gx
        self.b = b
        self.bt = np.ascontiguousarray(np.swapaxes(b, 1, 2))
        self.dofs = (3 * self.t[:, :, None] + np.arange(3)).reshape(n_t, 12)
        self._k0 = None
        self.size = 3 * len(self.p)
        self.material = dict(youngs_modulus=e, poisson_ratio=nu, split=split)
        lam, mu = _lame(e, nu)
        self.modulus_bound = abs(lam) + 2 * mu
        self.gc, self.ell, self.model, self.k = gc, ell, model, k
        self.cw = _C_W[model]
        q = self.p[self.t]
        pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
        self.h = np.max(np.stack([np.linalg.norm(q[:, i] - q[:, j], axis=1) for i, j in pairs], axis=1), axis=1)
        rows = np.repeat(self.t, 4, axis=1).ravel()
        cols = np.tile(self.t, (1, 4)).ravel()
        self.rows, self.cols = rows, cols
        lap = np.einsum("t,tid,tjd->tij", vol, grads, grads)
        n = len(self.p)
        self.laplacian = sp.csr_matrix((lap.ravel(), (rows, cols)), shape=(n, n))
        self.laplacian_abs = abs(self.laplacian)
        self.mass_hat = (np.ones((4, 4)) + np.eye(4)) / 20.0                         # M_e / volume
        mass = vol[:, None, None] * self.mass_hat
        self.mass = sp.csr_matrix((mass.ravel(), (rows, cols)), shape=(n, n))
        self.lumped = np.asarray(self.mass.sum(axis=1)).ravel()
        self.urows = np.repeat(self.dofs, 12, axis=1).ravel()
        self.ucols = np.tile(self.dofs, (1, 12)).ravel()

    def relative(self, u):
        """The element displacements (T, 12) less their element mean: B maps a translation to zero, and without
        it the strain of a large rigid shift, or of a thin element, is the rounding of the cancelling terms."""
        ue = u[self.dofs].reshape(-1, 4, 3)
        return (ue - ue.mean(axis=1, keepdims=True)).reshape(-1, 12)

    def strain(self, u):
        return np.einsum("tij,tj->ti", self.b, self.relative(u))

    def degradation(self, d):
        a = 1.0 - d[self.t]
        return (np.sum(a * a, axis=1) + a.sum(axis=1) ** 2) / 20.0 + self.k

    def fracture_energy(self, d):
        grad_term = self.ell * float(d @ (self.laplacian @ d))
        if self.model == "AT2":
            local = float(d @ (self.mass @ d)) / self.ell
        else:
            local = float(self.lumped @ d) / self.ell
        return self.gc / self.cw * (local + grad_term)

    def rounding(self, state, d, work_term):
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
        # can make (|B| |u| times the stiffest modulus, u relative to the element mean as the strain is computed):
        # a large rigid motion has rounding-level stresses only
        strain_bound = np.einsum("tij,tj->ti", np.abs(self.b), np.abs(self.relative(u)))
        bounds = (np.abs(sig_p) + np.abs(sig_m) + self.modulus_bound * strain_bound.sum(axis=1)[:, None])[:, None, :]
        np.add.at(result["scale"], self.dofs, self.area[:, None] * np.abs(np.matmul(bounds, self.b)[:, 0, :]))
        if tangent:
            if self.material["split"] == "none":
                if self._k0 is None:
                    self._k0 = (self.area[:, None, None]
                                * np.matmul(self.bt, np.matmul(out[4], self.b))).reshape(len(g), -1)
                data = g[:, None] * self._k0
            else:
                c = g[:, None, None] * out[4] + out[5]
                data = (self.area[:, None, None] * np.matmul(self.bt, np.matmul(c, self.b))).reshape(len(g), -1)
            result["matrix"] = sp.csr_matrix((data.ravel(), (self.urows, self.ucols)), shape=(self.size,) * 2)
        return result

    def total(self, u, d, s, load):
        return self.elastic(u, d, tangent=False)["energy"] + self.fracture_energy(d) - s * float(load @ u)


class _Linear:
    """The displacement solves: SuperLU, or AMG-preconditioned CG accepted at a backward error."""

    def __init__(self, mode, free, held, coordinates, k=0.0):
        self.mode, self.free, self.held, self.coordinates, self.k = mode, free, held, coordinates, k
        self.iterations = 0
        self.residual = 0.0

    def solve(self, full, rhs, target):
        """K_free x = rhs; the iterative solve runs to a residual of ``target`` (the Newton test of the caller)
        and is accepted only at the backward error ACCEPT_TOLERANCE."""
        k = full[self.free][:, self.free].tocsc()
        if self.mode == "direct":
            try:
                return spla.splu(k, permc_spec="MMD_AT_PLUS_A").solve(rhs)
            except RuntimeError as exc:      # SuperLU: an exactly singular factor
                raise _Failure(f"the displacement matrix is singular ({exc}): with residual_stiffness "
                               f"{self.k:g} a fully broken band carries no stiffness; use a residual_stiffness "
                               "above 0") from None
        from ._amg import elastic_preconditioner
        apply, _ = elastic_preconditioner(full, self.held, self.coordinates)
        k = k.tocsr()
        norm_k = float(abs(k).sum(axis=1).max())
        norm_b = float(np.linalg.norm(rhs))
        x = np.zeros_like(rhs)
        r = rhs.copy()
        for _ in range(CG_CORRECTIONS + 1):
            dx, used = _pcg(k, r, apply, lambda x_: min(target, 0.25 * ACCEPT_TOLERANCE
                                                        * (norm_k * np.linalg.norm(x + x_) + norm_b)))
            self.iterations += used
            x = x + dx
            r = rhs - k @ x
            bound = ACCEPT_TOLERANCE * (norm_k * np.linalg.norm(x) + norm_b)
            if np.linalg.norm(r) <= bound:
                self.residual = max(self.residual, float(np.linalg.norm(r)))
                return x
        raise _Failure(f"the AMG-CG displacement solve was not accepted: residual {np.linalg.norm(r):.3g} above "
                       f"the backward-error bound {bound:.3g} after {CG_CORRECTIONS} corrections")


def _pcg(a, b, apply, target):
    """Preconditioned conjugate gradients from zero; stops when the recursive residual is below target(x)."""
    x = np.zeros_like(b)
    r = b.copy()
    z = apply(r)
    p = z.copy()
    rz = float(r @ z)
    for it in range(1, CG_LIMIT + 1):
        ap = a @ p
        pap = float(p @ ap)
        if pap <= 0:
            return x, it
        alpha = rz / pap
        x = x + alpha * p
        r = r - alpha * ap
        if np.linalg.norm(r) <= target(x):
            return x, it
        z = apply(r)
        rz_new = float(r @ z)
        p = z + (rz_new / rz) * p
        rz = rz_new
    return x, CG_LIMIT


def _drives_free_motion(p, members, fixed, load):
    """Whether the nodal load on the nodes `members` does work on a rigid motion that their prescribed components
    (`fixed`, node * 3 + component) leave free: the six rigid motions projected on the null space of the held
    components, against the load (relative 1e-9 of its size); the planar test in 3D."""
    members = np.asarray(members, dtype=int)
    f = load.reshape(-1, 3)[members]
    size = float(np.abs(f).sum())
    if size == 0:
        return False
    centre, scale = p[members].mean(axis=0), max(float(np.ptp(p[members], axis=0).max()), 1e-300)
    x, y, z = ((p[members] - centre) / scale).T
    one, zero = np.ones(len(members)), np.zeros(len(members))
    modes = np.stack([np.column_stack([one, zero, zero]), np.column_stack([zero, one, zero]),
                      np.column_stack([zero, zero, one]), np.column_stack([zero, -z, y]),
                      np.column_stack([z, zero, -x]), np.column_stack([-y, x, zero])])          # (6, n, 3)
    fixed = np.asarray(fixed, dtype=int)
    node, comp = fixed // 3, fixed % 3
    where = {int(m): i for i, m in enumerate(members)}
    rows = [modes[:, where[int(n)], int(c)] for n, c in zip(node, comp) if int(n) in where]
    if rows:
        _u, sv, vt = np.linalg.svd(np.array(rows), full_matrices=True)
        rank = int(np.count_nonzero(sv > 1e-10 * max(sv.max(), 1e-300)))
        free = vt[rank:]
    else:
        free = np.eye(6)
    work = [abs(float(np.einsum("k,knc,nc->", c, modes, f))) for c in free]
    return bool(work) and max(work) > 1e-9 * size


def _separated_piece(body, d, state, fixed, load):
    """(nodes, share) of a piece under a traction held only through broken nodes whose residual stiffness carries more
    than SEPARATION_SHARE of the energy of the piece and its band (k psi+ of the band over that energy; with k = 0 the
    share of k = 1e-6, and any such piece when its displacement solve failed, state None), else None: the planar rule
    on the tetrahedra. A piece counts as held when its prescribed components hold all six of its rigid motions, or
    when the traction does no work on those they leave free (a piece on rollers loaded across them)."""
    fixed = np.asarray(fixed, dtype=int)
    supported = np.zeros(len(body.p), dtype=bool)
    supported[fixed // 3] = True
    node, comp = fixed // 3, fixed % 3
    loaded = np.abs(load.reshape(-1, 3)).sum(axis=1) > 0

    def held(members):
        mine = np.isin(node, members)
        return (_holds_rigid_motions(body.p[members], body.p[node[mine]], comp[mine])
                or not _drives_free_motion(body.p, members, fixed, load))

    density = None
    for nodes, cells, band in pieces_held_by_broken_nodes(body.t, d, supported, held):
        if not loaded[nodes].any():
            continue
        if body.k == 0 and state is None:    # the displacement solve failed: nothing holds the piece
            return len(nodes), 1.0
        if density is None:
            density = body.degradation(d) * state["psi_p"] + state["psi_m"]
        energy = float(body.area[cells] @ density[cells] + body.area[band] @ density[band])
        # with k = 0 the share the default residual stiffness would carry: a crack pressed shut (no psi+ in the band)
        # holds the piece, one pulled open has no equilibrium
        k = body.k if body.k > 0 else 1e-6
        share = k * float(body.area[band] @ state["psi_p"][band]) / energy if energy > 0 else 0.0
        if share > SEPARATION_SHARE:
            return len(nodes), share
    return None


def _raise_cut_off(body, d_k, fixed, load, step, s, s_done, u, d, state=None):
    """Raise PhaseFieldConvergenceError for a piece cut off under a traction (see _separated_piece); without a state
    (a failed displacement solve) only with residual_stiffness 0, where such a piece has no equilibrium (planar)."""
    if s == 0 or not load.any() or (state is None and body.k > 0):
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
        load_factor=s_done, displacement=u.reshape(-1, 3).copy(), damage=d.copy(), iterate_damage=d_k.copy())


def _solve_u(body, linear, u, d, s, load, fixed, values, rtol):
    """E over u at fixed d to a stationary point (Newton with energy backtracking); u holds the prescribed values."""
    free = linear.free
    u = u.copy()
    u[fixed] = s * values
    state = body.elastic(u, d, tangent=False)
    for _ in range(NEWTON_LIMIT):
        residual = state["force"] - s * load
        norm = np.linalg.norm(residual[free])
        scale = max(np.linalg.norm(state["force"]), np.linalg.norm(s * load))
        floor = 16 * _EPS * max(np.linalg.norm(state["scale"]), scale)
        if norm <= rtol * scale or norm <= floor:
            return u, state
        full = body.elastic(u, d, tangent=True)["matrix"]
        step = linear.solve(full, -residual[free], 0.1 * max(rtol * scale, floor))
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
    raise _Failure(f"the displacement subproblem did not converge in {NEWTON_LIMIT} Newton iterations")


def _band_shares(body, d, u, state, split):
    """Per connected piece of broken tetrahedra: (closure loss share, locking share of this split, contact share),
    each over the strain energy within CLOSURE_REACH * l of the piece; the contact share is the normal compression
    s^2 / 2M of the closed tetrahedra. The planar rule on the tetrahedra."""
    from scipy.spatial import cKDTree
    broken = np.flatnonzero(d[body.t].mean(axis=1) >= 0.9)
    if not len(broken):
        return []
    ell = body.ell
    centre = body.p[body.t].mean(axis=1)
    tree = cKDTree(centre)
    grad = np.einsum("tid,ti->td", body.grad, d[body.t])
    w = (body.area[:, None, None] * grad[:, :, None] * grad[:, None, :]).reshape(-1, 9)

    def near(points, reach):
        lists = tree.query_ball_point(points, reach)
        rows = np.repeat(np.arange(len(lists)), [len(x) for x in lists])
        cols = np.concatenate([np.asarray(x, dtype=int) for x in lists])
        return sp.csr_matrix((np.ones(len(cols)), (rows, cols)), shape=(len(points), len(centre)))

    tensor = (near(centre[broken], NORMAL_REACH * ell) @ w).reshape(-1, 3, 3)
    tensor = 0.5 * (tensor + np.swapaxes(tensor, 1, 2))
    n = np.linalg.eigh(tensor)[1][:, :, 2]                          # the principal direction (largest eigenvalue)
    framed = np.trace(tensor, axis1=1, axis2=2) > 0                 # a broken tetrahedron with no gradient near it
    material = dict(youngs_modulus=body.material["youngs_modulus"], poisson_ratio=body.material["poisson_ratio"])
    lam, mu = _lame(material["youngs_modulus"], material["poisson_ratio"])
    m = lam + 2 * mu
    e = body.strain(u)[broken]

    def normal(sig):
        t = np.einsum("tij,tj->ti", _stress_tensor(sig), n)
        tn = np.einsum("ti,ti->t", t, n)
        return tn, np.linalg.norm(t - tn[:, None] * n, axis=1)

    s0, _t0 = normal(energy_density(e, split="none", tangent=False, **material)[2])
    # closed per tetrahedron: read over the band (a mean over 2 l) the compressive and tensile elements of a sliding
    # band cancel, and a planar oblique crack pressed to 4 % of its reaction went silent
    closed = (s0 < 0) & framed
    if split == "none":
        kept, lock = np.zeros(len(e)), np.zeros(len(e))
    else:
        out = energy_density(e, split=split, tangent=False, **material)
        tn, tt = normal(out[3])
        tn = np.where(closed, np.maximum(tn, 0.0), tn)
        kept, lock = out[1], np.where(framed, tt ** 2 / (2 * mu) + tn ** 2 / (2 * m), 0.0)
    lost = np.where(closed, np.maximum(s0 ** 2 / (2 * m) - kept, 0.0), 0.0)
    # pieces: broken tetrahedra sharing a node
    incidence = sp.csr_matrix((np.ones(4 * len(broken)), (np.repeat(np.arange(len(broken)), 4),
                                                          body.t[broken].ravel())), shape=(len(broken), len(body.p)))
    count, label = csgraph.connected_components(incidence @ incidence.T, directed=False)
    energy = body.area * (body.degradation(d) * state["psi_p"] + state["psi_m"])
    reach = near(centre[broken], CLOSURE_REACH * ell)
    piece = sp.csr_matrix((np.ones(len(broken)), (label, np.arange(len(broken)))), shape=(count, len(broken)))
    around = ((piece @ reach) > 0).astype(float) @ energy
    vol = body.area[broken]
    found = []
    for c in range(count):
        if around[c] <= 0:
            continue
        mine = label == c
        shut = mine & closed
        found.append((float(vol[mine] @ lost[mine]) / around[c], float(vol[mine] @ lock[mine]) / around[c],
                      float(vol[shut] @ (s0[shut] ** 2 / (2 * m))) / around[c]))
    return found


def solve_phase_field_fracture_3d(mesh, *, youngs_modulus, poisson_ratio, critical_energy_release_rate,
                                  length_scale, prescribed_displacement, load_factors, model="AT2", split="none",
                                  traction=None, prescribed_damage=None, initial_damage=None,
                                  residual_stiffness=1e-6, damage_tolerance=1e-4, energy_tolerance=1e-8,
                                  staggered_iteration_limit=2000, relative_tolerance=1e-10, linear_solver="auto"):
    """Quasi-static phase-field brittle fracture of a 3D body along load factors; returns
    ``PhaseFieldFracture3DResult``.

    mesh: a ``galerkin.mesh3d.Mesh3D`` (P1 tetrahedra). youngs_modulus (Pa, > 0), poisson_ratio
    (-1 < nu < 0.5), critical_energy_release_rate Gc (N/m, > 0), length_scale l (m, > 0), model "AT1" or
    "AT2", split "none", "volumetric-deviatoric" or "spectral", residual_stiffness k in [0, 1e-2].
    prescribed_displacement {(node or boundary tag, component 0/1/2): m} and traction {tagged face name: (3,) Pa}
    are multiplied by each load factor. prescribed_damage {node or boundary tag: value in [0, 1]} is held from
    the start; initial_damage (N,) values in [0, 1] start the damage, which then only grows. linear_solver
    "auto" factorises up to DIRECT_LIMIT free displacement unknowns and uses AMG-CG above it; "direct" is
    refused above DIRECT_FORCED_LIMIT; "amg-cg" needs PyAMG (galerkin[amg]). Refused before the solve: more than
    MAX_TETS tetrahedra or MAX_FREE_DOFS free unknowns, histories above HISTORY_LIMIT_BYTES, a mesh with no
    tetrahedron of longest edge at most RESOLUTION_LIMIT * l, a part of the body free to move rigidly, a node in
    no tetrahedron. Warned: a damaged or crack-driving tetrahedron longer than RESOLUTION_LIMIT * l
    (PhaseFieldResolutionWarning), l above LENGTH_SCALE_WARNING (0.25) of the body's middle extent
    (UserWarning), a mean largest principal stress of the tetrahedra before their peak above STRENGTH_WARNING of
    uniform_strength (PhaseFieldStrengthWarning), a step that grows the crack by more than (2 l)^2 while raising
    the load factor by more than 10 % (PhaseFieldLoadStepWarning), a crack compressed shut with split "none" or
    "volumetric-deviatoric" (PhaseFieldCrackClosureWarning), a broken band that carries a traction a
    frictionless crack cannot, with any split, or, where no crack is closed, an energy at the given loads of split
    "volumetric-deviatoric" or "spectral" more than SPLIT_STIFFNESS above one more displacement solve with the
    same damage and split "none" (PhaseFieldBandLockingWarning); these are emitted once per run, also when it
    stops, with step_indices and load_factors. The staggered loop and its
    stopping rule, the damage QP and the errors are those of solve_phase_field_fracture_2d; an iterative solve
    that is not accepted and a step that separated under a traction raise PhaseFieldConvergenceError.
    """
    if not isinstance(mesh, Mesh3D):
        raise TypeError("solve_phase_field_fracture_3d takes a galerkin.mesh3d.Mesh3D")
    e = _positive_scalar("youngs_modulus", youngs_modulus)
    refuse_text("poisson_ratio", poisson_ratio)
    if contains_live(poisson_ratio):
        raise TypeError("poisson_ratio: NumPy numbers only (JAX/PyTorch values are not supported)")
    if isinstance(poisson_ratio, bool) or not isinstance(poisson_ratio, (int, float, np.integer, np.floating)) \
            or not -1 < float(poisson_ratio) < 0.5:
        raise ValueError("poisson_ratio: a real scalar with -1 < nu < 0.5")
    nu = float(poisson_ratio)
    if nu > POISSON_LOCKING_WARNING:
        warnings.warn(f"poisson_ratio {nu:g} is above {POISSON_LOCKING_WARNING:g}: P1 tetrahedra lock as nu "
                      "approaches 1/2, so the displacements and the energy release rate come out too small; refine "
                      "the mesh and compare, or use a smaller nu", UserWarning, stacklevel=2)
    one_of(model, MODELS, "model")
    one_of(split, SPLITS, "split")
    one_of(linear_solver, LINEAR_SOLVERS, "linear_solver")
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
    if mesh.num_tets > MAX_TETS:
        raise ValueError(f"mesh: {mesh.num_tets} tetrahedra, above MAX_TETS = {MAX_TETS}")
    fixed, values = _dirichlet(prescribed_displacement, mesh)
    n_free = 3 * len(mesh.nodes) - len(fixed)
    if n_free > MAX_FREE_DOFS:
        raise ValueError(f"mesh: {n_free} free displacement unknowns, above MAX_FREE_DOFS = {MAX_FREE_DOFS}")
    history = len(factors) * len(mesh.nodes) * 7 * 8
    if history > HISTORY_LIMIT_BYTES:
        raise ValueError(f"load_factors: the saved histories need {history / 1024 ** 3:.3g} GiB, above "
                         f"HISTORY_LIMIT_BYTES ({HISTORY_LIMIT_BYTES / 1024 ** 3:g} GiB); use fewer load factors")
    if linear_solver == "direct" and n_free > DIRECT_FORCED_LIMIT:
        raise ValueError(f"linear_solver: 'direct' is refused above {DIRECT_FORCED_LIMIT} free displacement "
                         f"unknowns ({n_free}: its factor would not fit in memory); use 'auto' or 'amg-cg'")
    mode = linear_solver if linear_solver != "auto" else ("direct" if n_free <= DIRECT_LIMIT else "amg-cg")
    if mode == "amg-cg":
        from ._amg import require
        require('linear_solver="amg-cg"')
    load = _traction_load(traction, mesh)
    held = _damage_field("prescribed_damage", prescribed_damage, mesh, per_node=False) or {}
    start = _damage_field("initial_damage", initial_damage, mesh, per_node=True)
    _check_supports(mesh, fixed)
    body = _Body(mesh, e, nu, split, gc, ell, model, k)
    # the reference of an open crack (B4 of the planar engine): split "none" with the same damage, built when needed
    reference_body = (lambda: _Body(mesh, e, nu, "none", gc, ell, model, k)) if split != "none" else None
    reference = None
    size = float(np.sort(np.ptp(mesh.nodes, axis=0))[1])
    if ell > LENGTH_SCALE_WARNING * size:
        warnings.warn(f"length_scale {ell:g} m is {ell / size:.3g} times the body's middle extent ({size:g} m): the "
                      "damage band (about 2 to 4 l wide) does not fit across it, and a crack across that extent "
                      f"keeps about tanh(H / (2 l)) of Gc (AT2; {np.tanh(size / (2 * ell)):.3g} here); check the unit "
                      "(lengths are in m); a uniform state that does not localise is not affected", UserWarning,
                      stacklevel=2)
    if start is not None:
        for node, value in held.items():
            if start[node] > value:
                raise ValueError(f"prescribed_damage: node {node} is held at {value:g}, below its initial_damage "
                                 f"{float(start[node]):g}; the damage cannot decrease")
    if body.h.min() > RESOLUTION_LIMIT * ell:
        raise ValueError(f"mesh: too coarse for length_scale {ell:g} m: the shortest longest-edge is "
                         f"{body.h.min() / ell:.3g} l, and the damage band needs tetrahedra of at most "
                         f"{RESOLUTION_LIMIT:g} l")
    strength = uniform_strength(e, gc, ell, model)
    nodes = len(mesh.nodes)
    held_nodes = np.array(sorted(held), dtype=int)
    held_values = np.array([held[i] for i in held_nodes])
    d = np.zeros(nodes) if start is None else start.copy()
    d[held_nodes] = held_values
    u = np.zeros(body.size)
    fixed_mask = np.zeros(body.size, dtype=bool)
    fixed_mask[fixed] = True
    linear = _Linear(mode, np.flatnonzero(~fixed_mask), fixed_mask, mesh.nodes, k)
    work, prev_ext = 0.0, np.zeros(body.size)
    hist = {name: [] for name in ("s", "u", "d", "r", "el", "fr", "w", "it", "dd", "res", "lin")}
    s_done = 0.0
    strength_warned = False
    # the crack-growth baseline of the first step: the held and initial damage relaxed at zero load (as planar)
    try:
        relaxed = _solve_d(body, np.zeros(len(body.t)), d, d, held_nodes, held_values)
    except _Failure:
        relaxed = d
    band_width = ell * (2 * np.log(2.0) if model == "AT2" else 4 * (1 - 1 / np.sqrt(2.0)))
    jump_area = JUMP_LENGTH * ell * min(JUMP_LENGTH * ell, float(np.ptp(mesh.nodes, axis=0).min()))

    def cracked_area(damage):
        return float(body.area[damage[body.t].mean(axis=1) >= 0.5].sum()) / band_width
    cracked_before, s_before = cracked_area(relaxed), 0.0
    # the resolution and load-step notes of every step, one warning of each kind per run, also when it stops
    notes = {PhaseFieldResolutionWarning: [], PhaseFieldLoadStepWarning: [], PhaseFieldCrackClosureWarning: [],
             PhaseFieldBandLockingWarning: []}
    largest_energy = 0.0
    largest_reference = 0.0          # the largest E_n of the open-crack comparisons so far
    _OPEN_CRACK_CHECKS.clear()
    try:
        for step, s in enumerate(factors):
            lower = d.copy()
            u_k, d_k = u, d
            e_prev = None
            converged = False
            linear.iterations = 0
            first, hook = 1, _staggered_hook
            if hook is not None:
                resumed = hook.start(step)
                if resumed is not None:
                    first = int(resumed[0]) + 1
                    u_k = np.asarray(resumed[1], dtype=float).ravel().copy()
                    d_k = np.maximum(np.asarray(resumed[2], dtype=float), lower)
            change = np.inf
            try:
                for it in range(first, int(staggered_iteration_limit) + 1):
                    u_k, state = _solve_u(body, linear, u_k, d_k, s, load, fixed, values, rtol)
                    work_term = s * float(load @ u_k)
                    e_u = state["energy"] + body.fracture_energy(d_k) - work_term
                    scale = max(abs(e_u), 1e-300)
                    allowed = max(ENERGY_INCREASE * scale, body.rounding(state, d_k, work_term))
                    if e_prev is not None and e_u > e_prev + allowed:
                        raise _Failure(f"the energy rose in the displacement half-step ({float(e_prev)!r} to "
                                       f"{float(e_u)!r})")
                    d_new = _solve_d(body, state["psi_p"], d_k, lower, held_nodes, held_values)
                    e_d = (float(body.area @ (body.degradation(d_new) * state["psi_p"] + state["psi_m"]))
                           + body.fracture_energy(d_new) - work_term)
                    if e_d > e_u + max(allowed, body.rounding(state, d_new, work_term)):
                        raise _Failure(f"the energy rose in the damage half-step ({float(e_u)!r} to {float(e_d)!r})")
                    change = float(np.abs(d_new - d_k).max()) if nodes else 0.0
                    decrease = (e_prev if e_prev is not None else e_u) - e_d
                    d_k = d_new
                    e_prev = e_d
                    if hook is not None:
                        hook.iteration(step, it, u_k.reshape(-1, 3), d_k)
                    if change <= dtol and decrease <= etol * max(abs(e_d), 1e-300):
                        converged = True
                        break
            except _Failure as exc:
                _raise_cut_off(body, d_k, fixed, load, step, s, s_done, u, d)
                raise PhaseFieldConvergenceError(
                    f"load step {step} (factor {s:g}): {exc}", step_index=step, load_factor=s_done,
                    displacement=u.reshape(-1, 3).copy(), damage=d.copy(), iterate_damage=d_k.copy()) from None
            if not converged:
                raise PhaseFieldConvergenceError(
                    f"load step {step} (factor {s:g}): no convergence in {staggered_iteration_limit} staggered "
                    f"iterations (last damage change {change:.3g})", step_index=step, load_factor=s_done,
                    displacement=u.reshape(-1, 3).copy(), damage=d.copy(), iterate_damage=d_k.copy())
            try:
                u_k, state = _solve_u(body, linear, u_k, d_k, s, load, fixed, values, rtol)
            except _Failure as exc:
                _raise_cut_off(body, d_k, fixed, load, step, s, s_done, u, d)
                raise PhaseFieldConvergenceError(
                    f"load step {step} (factor {s:g}): {exc}", step_index=step, load_factor=s_done,
                    displacement=u.reshape(-1, 3).copy(), damage=d.copy(), iterate_damage=d_k.copy()) from None
            share = (k * float(body.area @ state["psi_p"]) / state["energy"]
                     if s != 0 and load.any() and state["energy"] > 0 else 0.0)
            if share > SEPARATION_SHARE:
                raise PhaseFieldConvergenceError(
                    f"load step {step} (factor {s:g}): the body separated under the traction: the residual stiffness "
                    f"carries {share:.3g} of the strain energy, so it alone carries the load; a traction cannot follow a "
                    "crack through the body (prescribe a displacement instead)", step_index=step,
                    load_factor=s_done, displacement=u.reshape(-1, 3).copy(), damage=d.copy(),
                    iterate_damage=d_k.copy())
            _raise_cut_off(body, d_k, fixed, load, step, s, s_done, u, d, state)
            u, d, s_done = u_k, d_k, float(s)
            coarse_parts = []
            damaged = (d[body.t] >= 0.5).any(axis=1)
            resolution = float((body.h[damaged] / ell).max()) if damaged.any() else 0.0
            if resolution > RESOLUTION_LIMIT:
                coarse = int(np.count_nonzero(damaged & (body.h > RESOLUTION_LIMIT * ell)))
                coarse_parts.append(f"{coarse} damaged tetrahedra longer than {RESOLUTION_LIMIT:g} length_scale "
                                    f"(largest {resolution:.3g} l)")
            driving = (1.0 - d[body.t].mean(axis=1)) * state["psi_p"]
            top = float(driving.max()) if driving.size else 0.0
            if top > 0:
                tip = driving >= DRIVING_SHARE * top
                coarse = int(np.count_nonzero(tip & (body.h > RESOLUTION_LIMIT * ell)))
                if coarse:
                    coarse_parts.append(f"{coarse} of the {int(tip.sum())} tetrahedra with the largest damage driving "
                                        f"force (1 - d) psi+ are longer than {RESOLUTION_LIMIT:g} length_scale (largest "
                                        f"{float(body.h[tip].max() / ell):.3g} l): a crack starting there carries a "
                                        "larger load than on a fine mesh")
            if coarse_parts:
                notes[PhaseFieldResolutionWarning].append(
                    (step, float(s), f"load factor {s:g}: " + "; ".join(coarse_parts)
                     + "; refine the mesh where the crack starts and runs"))
            fracture = body.fracture_energy(d)
            cracked = cracked_area(d)
            grown = cracked - cracked_before
            raised = abs(float(s) - s_before) > JUMP_LOAD * max(abs(float(s)), abs(s_before))
            if grown > jump_area and raised:
                notes[PhaseFieldLoadStepWarning].append(
                    (step, float(s), f"load factor {s:g}: the crack grew by about {grown / ell ** 2:.3g} l^2 (damaged "
                     f"volume over the band width) in one step from load factor {s_before:g}, more than "
                     f"{jump_area / ell ** 2:.3g} l^2: the "
                     "crack path and area then depend on the load step, so load in smaller steps where the crack grows"))
            cracked_before, s_before = cracked, float(s)
            largest_energy = max(largest_energy, state["energy"])
            if state["energy"] > CLOSURE_FLOOR * largest_energy:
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
                contact = max((c[2] for c in shares), default=0.0)
                if reference_body is not None and shares and contact < CLOSURE_LOSS:
                    # no crack closed: an open crack's faces carry nothing, so split "none" with the same damage is the
                    # reference; one more displacement solve, from the converged displacement (its linear iterations
                    # are not counted in the step's)
                    if reference is None:
                        reference = reference_body()
                    counted = linear.iterations, linear.residual
                    try:
                        u_none, state_none = _solve_u(reference, linear, u, d, s, load, fixed, values, rtol)
                    except _Failure:
                        u_none = None
                    linear.iterations, linear.residual = counted
                    if u_none is not None:
                        gap = _open_crack_difference(_OPEN_CRACK_CHECKS, step, s, contact, state["energy"],
                                                     state_none["energy"], state["energy"] - s * float(load @ u),
                                                     state_none["energy"] - s * float(load @ u_none),
                                                     largest_reference)
                        largest_reference = max(largest_reference, state_none["energy"])
                        if gap is not None and gap > SPLIT_STIFFNESS:
                            notes[PhaseFieldBandLockingWarning].append(
                                (step, float(s), _open_crack_text(s, split, gap)))
                if lock >= LOCKING_SHARE:
                    notes[PhaseFieldBandLockingWarning].append(
                        (step, float(s), f"load factor {s:g}: the broken band carries a traction a frictionless crack "
                                         f"cannot (shear, or across an open band), energy {lock:.3g} of the strain "
                                         f"energy near the crack, kept undegraded by split {split!r}: the reaction "
                                         "there is too large; no split of this engine releases a sliding crack"))
            reaction = np.where(fixed_mask, state["force"] - s * load, 0.0)
            external = np.where(fixed_mask, state["force"], s * load)
            work += 0.5 * float((external + prev_ext) @ (u - (hist["u"][-1].ravel() if hist["u"] else 0.0)))
            prev_ext = external
            intact = (d[body.t] < STRENGTH_DAMAGE[model]).all(axis=1)
            if not strength_warned and intact.any():
                principal = np.linalg.eigvalsh(_stress_tensor(state["stress"][intact]))[:, 2]
                mean = float(body.area[intact] @ principal / body.area[intact].sum())
                if mean > STRENGTH_WARNING * strength:
                    strength_warned = True
                    warnings.warn(f"load factor {s:g}: the mean largest principal stress of the tetrahedra before their "
                                  f"peak ({mean:.4g} Pa) is {mean / strength:.3g} of the uniform strength {strength:.4g} Pa "
                                  f"of {model} at l = {ell:g} m: strength may govern, not the crack's toughness",
                                  PhaseFieldStrengthWarning, stacklevel=2)
            hist["s"].append(float(s))
            hist["u"].append(u.reshape(-1, 3).copy())
            hist["d"].append(d.copy())
            hist["r"].append(reaction.reshape(-1, 3))
            hist["el"].append(state["energy"])
            hist["fr"].append(fracture)
            hist["w"].append(work)
            hist["it"].append(it)
            hist["dd"].append(change)
            hist["res"].append(resolution)
            hist["lin"].append(linear.iterations)
    finally:
        _flush_step_warnings(notes)
    stress = _stress_tensor(state["stress"])
    return PhaseFieldFracture3DResult(
        displacement=u.reshape(-1, 3), damage=d, stress=stress, load_factor=np.array(hist["s"]),
        displacement_history=np.array(hist["u"]), damage_history=np.array(hist["d"]),
        reaction_force_history=np.array(hist["r"]), strain_energy=np.array(hist["el"]),
        fracture_energy=np.array(hist["fr"]), external_work=np.array(hist["w"]),
        staggered_iterations=np.array(hist["it"]), staggered_damage_change=np.array(hist["dd"]),
        resolution=np.array(hist["res"]), linear_iterations=np.array(hist["lin"]), model=model, split=split,
        linear_solver=mode, uniform_strength=strength)
