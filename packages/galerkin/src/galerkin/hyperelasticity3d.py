# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Large-deformation static equilibrium of a compressible hyperelastic solid on tetrahedra in SI units.

Total Lagrangian: every quantity is measured on the reference (undeformed) mesh. The strain energy
per unit reference volume is

    W(F) = mu/2 (tr(F^T F) - 3) - mu ln J + lambda/2 (ln J)^2,    J = det F,

with mu and lambda the Lame constants of the given Young's modulus and Poisson ratio, so a small
deformation is the material of ``solve_elasticity_3d``. ``solve_hyperelastic_3d`` also takes a
compressible Mooney-Rivlin (``MooneyRivlin``), Ogden (``Ogden``) or St. Venant-Kirchhoff (``StVenantKirchhoff``)
model with the same small-strain limit; its default is this Neo-Hookean law, run by the same code as
``solve_neo_hookean_3d``.
Linear tetrahedra (``Mesh3D``) take one point per element; straight-sided ten-node tetrahedra
(``QuadraticMesh3D``) take the positive four-point degree-two rule. Loads are dead: they keep their reference direction and size, and
they all grow with one load factor from 0 to 1. Each load step is solved by Newton's method with
the exact tangent, a backtracking line search and step halving. The equilibrium at the end is checked for
stability: one that the body would leave is returned with an ``UnstableEquilibriumWarning``. See
docs/packages/galerkin/hyperelasticity3d.md.
"""
import warnings
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from types import MappingProxyType

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

from . import _elasticity3d, _newton_stop
from ._elimination import of_components
from ._inertia import negative_eigenvalues
from ._public import ResultSurface, refuse_text
from ._quadratic_bulk3d import tet10_basis
from .buckling3d import RULE14
from .core.checks import refuse_live
from .mesh3d import Mesh3D
from .quadratic_mesh3d import QuadraticMesh3D

__all__ = ["HyperelasticConvergenceError", "MooneyRivlin", "NeoHookean", "NeoHookean3DResult", "Ogden",
           "StVenantKirchhoff", "UnstableEquilibriumWarning", "solve_hyperelastic_3d", "solve_neo_hookean_3d"]

# The positive four-point degree-two rule of the quadratic elastic solver: barycentric points, equal weights.
_GAUSS2 = (1 - 1 / np.sqrt(5)) / 4 + np.eye(4) / np.sqrt(5)
_N2, _D2 = tet10_basis(_GAUSS2)
_N14, _D14 = tet10_basis(RULE14[0])
# Shape-function integrals of a constant over a ten-node tetrahedron, per unit volume.
_BODY_WEIGHTS = np.repeat([-1 / 20, 1 / 5], [4, 6])
_CHUNK = 512
_ARMIJO = 1e-4
_SMALLEST_STEP = 2.0 ** -8
#: consecutive halvings of a load step before HyperelasticConvergenceError
STEP_CUT_LIMIT = 8
_ROUNDING = 16 * np.finfo(float).eps
_EYE = np.eye(3)


class HyperelasticConvergenceError(RuntimeError):
    """A load step that no Newton iteration, line search or step halving could converge.

    load_factor is the last converged load factor (0 before the first step), displacement the
    (N, 3) displacement there in m, and residual_history the free-residual norms in N of the
    attempts of the failed step.
    """

    def __init__(self, message, *, load_factor, displacement, residual_history):
        super().__init__(message)
        self.load_factor = load_factor
        self.displacement = displacement
        self.residual_history = residual_history


class UnstableEquilibriumWarning(RuntimeWarning):
    """The returned state is an equilibrium that the body would leave: it buckles, folds or snaps to another shape."""


@dataclass(frozen=True, eq=False)
class NeoHookean3DResult(ResultSurface):
    """Converged state at load factor 1 and the converged history of the load steps.

    Per-element fields are (T, ...) arrays: constant on linear tetrahedra, reference-volume means
    of the four integration points on ten-node tetrahedra (also for the Cauchy stress, which is
    averaged over the reference element). Force arrays are (N, 3) in N: applied_force is the full
    dead load, residual_force is internal minus applied force, and reaction_force is the support
    force on the prescribed components (zero elsewhere). History arrays have one entry per
    converged load factor; residual_history and line_search_history hold one tuple per step: the
    free-residual norms (N) from the start of the step and the accepted line-search fractions.

    stopping_correction_history has one entry per converged load factor: () for a step that met the residual
    tolerance; for one whose residual stalled at rounding, the Newton correction left, a pair relative to the largest
    displacement and, for its strain, to the largest strain among similar elements. The first estimates the error of
    the displacement.

    unstable_modes is the number of independent small motions of the free nodes, with the supports and prescribed
    displacements held, that lower the potential energy at load factor 1: the negative eigenvalues of the tangent
    stiffness. 0 is a stable equilibrium of this mesh. None says that the stability is not known, and stability_unknown
    says why: check_stability was False, the memory did not suffice, the factor was not accurate enough, or the state is
    within rounding of a critical load.
    """

    displacement: np.ndarray
    deformation_gradient: np.ndarray
    jacobian: np.ndarray
    first_piola_kirchhoff_stress: np.ndarray
    second_piola_kirchhoff_stress: np.ndarray
    cauchy_stress: np.ndarray
    strain_energy_density: np.ndarray
    strain_energy: float
    applied_force: np.ndarray
    reaction_force: np.ndarray
    residual_force: np.ndarray
    load_factor: np.ndarray
    displacement_history: np.ndarray
    strain_energy_history: np.ndarray
    residual_history: tuple
    line_search_history: tuple
    stopping_correction_history: tuple = ()
    unstable_modes: int | None = None
    stability_unknown: str = ""

    BASIS = "3d"
    UNITS = MappingProxyType({
        "displacement": "m", "deformation_gradient": "1", "jacobian": "1",
        "first_piola_kirchhoff_stress": "Pa", "second_piola_kirchhoff_stress": "Pa", "cauchy_stress": "Pa",
        "strain_energy_density": "J/m^3", "strain_energy": "J", "applied_force": "N", "reaction_force": "N",
        "residual_force": "N", "load_factor": "1", "displacement_history": "m", "strain_energy_history": "J",
        "residual_history": "N", "line_search_history": "1", "stopping_correction_history": "1",
        "unstable_modes": "1"})


# The laws are evaluated from the displacement gradient H = F - I. Written with F, as mu (F - F^-T) and ln det F, they
# subtract numbers of order one: strains lose what lies below 1e-16, and the forces of a small load vanish in it.


def _difference_from_identity(deformation_gradient):
    """H = F - I, exact wherever F is within a factor of two of I."""
    return np.asarray(deformation_gradient, dtype=float) - _EYE


def _volume(h):
    """(J - 1, J - 1 - tr H) for F = I + H; ValueError unless J > 0."""
    minors = (h[..., 0, 0] * h[..., 1, 1] - h[..., 0, 1] * h[..., 1, 0]
              + h[..., 1, 1] * h[..., 2, 2] - h[..., 1, 2] * h[..., 2, 1]
              + h[..., 2, 2] * h[..., 0, 0] - h[..., 2, 0] * h[..., 0, 2])
    higher = minors + np.linalg.det(h)
    change = np.trace(h, axis1=-2, axis2=-1) + higher
    if not np.all(np.linalg.det(_EYE + h) > 0) or not np.all(change > -1):
        raise ValueError("the deformation gradient must have a positive determinant")
    return change, higher


def _minus_log1p(x):
    """x - ln(1 + x) without the cancellation at small x."""
    small = np.abs(x) < 0.1
    y = np.where(small, x, 0.0)
    total = np.zeros_like(y)
    for n in range(17, 1, -1):
        total = total * y + (1.0 if n % 2 == 0 else -1.0) / n
    return np.where(small, y * y * total, x - np.log1p(x))


def _expm1_minus(x):
    """exp(x) - 1 - x without the cancellation at small x."""
    small = np.abs(x) < 0.5
    y = np.where(small, x, 0.0)
    total = np.ones_like(y)
    for n in range(17, 2, -1):
        total = 1.0 + total * y / n
    with np.errstate(over="ignore", invalid="ignore"):
        return np.where(small, y * y / 2 * total, np.expm1(x) - x)


def _neo_hookean(h, mu, lam, *, tangent=False):
    change, higher = _volume(h)
    finv = np.linalg.inv(_EYE + h)
    finv_t = np.swapaxes(finv, -1, -2)
    log_j = np.log1p(change)
    # (tr C - 3) / 2 - ln J = H:H / 2 - (minors + det H) + (J - 1 - ln J)
    energy = (mu * (np.einsum("...ij,...ij->...", h, h) / 2 - higher + _minus_log1p(change)) + lam / 2 * log_j ** 2)
    # F - F^-T = H + H^T F^-T
    piola = (mu[..., None, None] * (h + np.swapaxes(h, -1, -2) @ finv_t) + (lam * log_j)[..., None, None] * finv_t)
    if not tangent:
        return energy, piola
    a = (mu[..., None, None, None, None] * np.einsum("ik,JL->iJkL", _EYE, _EYE)
         + (mu - lam * log_j)[..., None, None, None, None] * np.einsum("...Li,...Jk->...iJkL", finv, finv)
         + lam[..., None, None, None, None] * np.einsum("...Ji,...Lk->...iJkL", finv, finv))
    return energy, piola, a


def neo_hookean_stress(deformation_gradient, shear_modulus, lame_parameter, *, tangent=False):
    """Energy density W (Pa), first Piola-Kirchhoff stress P (Pa) and optionally dP/dF (Pa).

    deformation_gradient is (..., 3, 3) with det F > 0; the moduli broadcast against its leading
    shape. The tangent A[..., i, J, k, L] = dP_iJ / dF_kL has the major symmetry A_iJkL = A_kLiJ.
    """
    return _evaluate(_neo_hookean, deformation_gradient, shear_modulus, lame_parameter, tangent)


def _evaluate(law, deformation_gradient, shear_modulus, lame_parameter, tangent):
    """A law of H for a given F and moduli that broadcast against its leading shape."""
    h = _difference_from_identity(deformation_gradient)
    mu, lam = (np.broadcast_to(np.asarray(m, dtype=float), h.shape[:-2]) for m in (shear_modulus, lame_parameter))
    return law(h, mu, lam, tangent=tangent)


def _real(value, name):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float, np.integer, np.floating)) \
            or not np.isfinite(value):
        raise ValueError(f"{name} must be a finite real number")
    return float(value)


@dataclass(frozen=True)
class NeoHookean:
    """W = mu/2 (tr C - 3) - mu ln J + lambda/2 (ln J)^2: the default model (``neo_hookean_stress``)."""


@dataclass(frozen=True, kw_only=True)
class MooneyRivlin:
    """Compressible Mooney-Rivlin law with the small-strain limit of the linear material (mu, lambda).

    With r = c01_fraction in [0, 1], C10 = (1 - r) mu/2, C01 = r mu/2 and lambda' = lambda - 4 C01,

        W = C10 (I1 - 3) + C01 (I2 - 3) - 2 (C10 + 2 C01) ln J + lambda'/2 (ln J)^2,

    I1 = tr C, I2 = (I1^2 - tr C^2)/2. It is stress free at F = I and linearises to mu = 2 (C10 + C01)
    and lambda. r = 0 is the Neo-Hookean law, evaluated by the same operations. With C01 > 0,
    lambda' must not be negative, i.e. nu >= r / (1 + 2 r) (ValueError otherwise). The material
    function is ``mooney_rivlin_stress``; c01_fraction is keyword-only.
    """

    c01_fraction: float

    def __post_init__(self):
        refuse_text("c01_fraction", self.c01_fraction)
        refuse_live(self.c01_fraction, "c01_fraction")
        r = _real(self.c01_fraction, "c01_fraction")
        if not 0 <= r <= 1:
            raise ValueError("c01_fraction must lie in [0, 1]")
        object.__setattr__(self, "c01_fraction", r)


@dataclass(frozen=True)
class Ogden:
    """Compressible Ogden law with the small-strain limit of the linear material (mu, lambda).

    terms is a sequence of 1 to 6 pairs (m_p, a_p) with a_p != 0 and m_p a_p > 0. The m_p are relative
    weights: mu_p = s m_p mu with s = 2 / sum(m_p a_p), so sum(mu_p a_p)/2 = mu. With M = sum(mu_p) and
    lambda_i the principal stretches,

        W = sum_p mu_p/a_p (lambda_1^a_p + lambda_2^a_p + lambda_3^a_p - 3) - M ln J + lambda/2 (ln J)^2,

    stress free at F = I and linearising to mu and lambda. One term (1, 2) is the Neo-Hookean law
    (to rounding: it is evaluated through the eigendecomposition of C). The material function is
    ``ogden_stress``.
    """

    terms: tuple
    weights: tuple = field(init=False, repr=False)

    def __post_init__(self):
        if isinstance(self.terms, (str, bytes)) or not isinstance(self.terms, (Sequence, np.ndarray)):
            raise ValueError("terms must be a sequence of (weight, exponent) pairs")
        pairs = []
        for term in self.terms:
            if isinstance(term, (str, bytes)) or not isinstance(term, (Sequence, np.ndarray)) or len(term) != 2:
                raise ValueError("each Ogden term must be a (weight, exponent) pair")
            pairs.append((_real(term[0], "an Ogden weight"), _real(term[1], "an Ogden exponent")))
        if not 1 <= len(pairs) <= 6:
            raise ValueError("an Ogden model takes 1 to 6 terms")
        for m, a in pairs:
            if a == 0 or not m * a > 0:
                raise ValueError("each Ogden term needs a nonzero exponent a_p and m_p a_p > 0")
        scale = 2 / sum(m * a for m, a in pairs)
        object.__setattr__(self, "terms", tuple(pairs))
        object.__setattr__(self, "weights", tuple(scale * m for m, _ in pairs))


def _mooney_rivlin_moduli(shear_modulus, lame_parameter, c01_fraction):
    """2 C10, C01 and lambda' (Pa) for mu and lambda; refuses a negative lambda' when C01 > 0."""
    mu = np.asarray(shear_modulus, dtype=float)
    lam = np.asarray(lame_parameter, dtype=float)
    r = c01_fraction
    volumetric = lam - 2 * r * mu
    if r > 0 and np.any(volumetric < 0):
        raise ValueError(f"MooneyRivlin(c01_fraction={r:g}) needs lambda - 4 C01 >= 0, i.e. a Poisson ratio of at "
                         f"least {r / (1 + 2 * r):.6g}")
    return (1 - r) * mu, r * mu / 2, volumetric


def _mooney_rivlin(h, mu, lam, c01_fraction, *, tangent=False):
    two_c10, c01, volumetric = _mooney_rivlin_moduli(mu, lam, c01_fraction)
    out = _neo_hookean(h, two_c10, volumetric, tangent=tangent)
    # the I2 part C01 (I2 - 3 - 4 ln J), with D = C - I; with C01 = 0 it adds exact zeros
    f = _EYE + h
    change, higher = _volume(h)
    finv_t = np.swapaxes(np.linalg.inv(f), -1, -2)
    ht = np.swapaxes(h, -1, -2)
    d = h + ht + ht @ h
    t = np.trace(d, axis1=-2, axis2=-1)
    first = np.einsum("...ij,...ij->...", h, h) / 2 - higher + _minus_log1p(change)     # (I1 - 3) / 2 - ln J
    energy = out[0] + c01 * (4 * first + (t ** 2 - np.einsum("...ij,...ij->...", d, d)) / 2)
    k = c01[..., None, None]
    # 2 (I1 F - F C) - 4 F^-T = 4 (F - F^-T) + 2 (tr D F - F D)
    piola = out[1] + k * (4 * (h + ht @ finv_t) + 2 * (t[..., None, None] * f - f @ d))
    if not tangent:
        return energy, piola
    finv = np.swapaxes(finv_t, -1, -2)
    c, i1 = _EYE + d, 3 + t
    b = f @ np.swapaxes(f, -1, -2)
    part = (4 * np.einsum("...iJ,...kL->...iJkL", f, f)
            + 2 * i1[..., None, None, None, None] * np.einsum("ik,JL->iJkL", _EYE, _EYE)
            - 2 * np.einsum("ik,...JL->...iJkL", _EYE, c)
            - 2 * np.einsum("...iL,...kJ->...iJkL", f, f)
            - 2 * np.einsum("...ik,JL->...iJkL", b, _EYE)
            + 4 * np.einsum("...Li,...Jk->...iJkL", finv, finv))
    return energy, piola, out[2] + k[..., None, None] * part


def mooney_rivlin_stress(deformation_gradient, shear_modulus, lame_parameter, c01_fraction, *, tangent=False):
    """Energy density W (Pa), first Piola-Kirchhoff stress P (Pa) and optionally dP/dF (Pa) of ``MooneyRivlin``.

    As ``neo_hookean_stress``; c01_fraction is r of ``MooneyRivlin(r)`` (not checked here beyond lambda' >= 0).
    """
    r = float(c01_fraction)
    return _evaluate(lambda h, mu, lam, *, tangent: _mooney_rivlin(h, mu, lam, r, tangent=tangent),
                     deformation_gradient, shear_modulus, lame_parameter, tangent)


def _ogden(h, mu, lam, model, *, tangent=False):
    change, _ = _volume(h)
    f = _EYE + h
    finv = np.linalg.inv(f)
    finv_t = np.swapaxes(finv, -1, -2)
    log_j = np.log1p(change)
    ht = np.swapaxes(h, -1, -2)
    values, q = np.linalg.eigh(h + ht + ht @ h)                            # C - I: (..., 3), (..., 3, 3)
    log_c = np.log1p(values)
    exponents = np.array([a for _, a in model.terms])
    moduli = mu[..., None] * np.array(model.weights)                       # mu_p, (..., n)
    total = moduli.sum(axis=-1)                                            # M
    half = exponents / 2 * log_c[..., None]                                # ln c_a^(a_p/2), (..., 3, n)
    # sum mu_p/a_p (c^(a_p/2) - 1) - M ln J, with ln J = sum ln c_a / 2
    energy = np.sum(moduli / exponents * _expm1_minus(half).sum(axis=-2), axis=-1) + lam / 2 * log_j ** 2
    # 2 g'(c_a) - M / c_a
    s_iso = np.einsum("...Ia,...a,...Ja->...IJ", q,
                      np.sum(moduli[..., None, :] * np.expm1(half), axis=-1) * np.exp(-log_c), q)
    piola = f @ s_iso + (lam * log_j)[..., None, None] * finv_t
    if not tangent:
        return energy, piola
    s_full = np.einsum("...Ia,...a,...Ja->...IJ", q,
                       np.sum(moduli[..., None, :] * np.exp(half), axis=-1) * np.exp(-log_c), q)
    k = exponents / 2 - 1                                                  # (n,)
    diff = log_c[..., :, None] - log_c[..., None, :]                       # (..., 3, 3)
    lk = diff[..., None] * k
    same = diff[..., None] == 0
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where(same, k, np.expm1(lk) / np.where(same, 1.0, np.expm1(diff[..., None])))
    base = np.exp((k - 1) * log_c[..., None, :, None])                     # c_b^(k-1), (..., 1, 3, n)
    gamma = np.sum(moduli[..., None, None, :] / 2 * base * ratio, axis=-1)
    gamma = (gamma + np.swapaxes(gamma, -1, -2)) / 2
    fq = f @ q
    a = (np.einsum("ik,...JL->...iJkL", _EYE, s_full)
         + 2 * np.einsum("...ab,...ia,...Jb,...ka,...Lb->...iJkL", gamma, fq, q, fq, q, optimize=True)
         + 2 * np.einsum("...ab,...ia,...Jb,...La,...kb->...iJkL", gamma, fq, q, q, fq, optimize=True)
         + lam[..., None, None, None, None] * np.einsum("...Ji,...Lk->...iJkL", finv, finv)
         + (total - lam * log_j)[..., None, None, None, None] * np.einsum("...Li,...Jk->...iJkL", finv, finv))
    return energy, piola, a


def ogden_stress(deformation_gradient, shear_modulus, lame_parameter, model, *, tangent=False):
    """Energy density W (Pa), first Piola-Kirchhoff stress P (Pa) and optionally dP/dF (Pa) of an ``Ogden`` model.

    As ``neo_hookean_stress``. The isochoric-free part is tr g(C), g(c) = sum mu_p/a_p (c^(a_p/2) - 1), so
    S = 2 g'(C) by the eigendecomposition of C - I; the tangent takes the divided differences of g' between
    eigenvalues as c_b^(k-1) expm1(k L) / expm1(L), L = ln c_a - ln c_b, k = a_p/2 - 1 (k c_b^(k-1) at L = 0),
    so equal and nearly equal stretches need no perturbation.
    """
    if not isinstance(model, Ogden):
        raise TypeError("model must be an Ogden instance")
    return _evaluate(lambda h, mu, lam, *, tangent: _ogden(h, mu, lam, model, tangent=tangent),
                     deformation_gradient, shear_modulus, lame_parameter, tangent)


@dataclass(frozen=True)
class StVenantKirchhoff:
    """St. Venant-Kirchhoff: W = lambda/2 (tr E)^2 + mu E:E with the Green-Lagrange strain E, S = lambda tr(E) I +
    2 mu E and P = F S (``st_venant_kirchhoff_stress``).

    E is formed from the displacement gradient H = F - I as (H + H^T + H^T H)/2, never as (F^T F - I)/2, so a strain
    far below the rounding of F (1e-11 under a stiff solid, say) keeps its digits. The law is the linear material
    at every strain in terms of S and E; it loses stability in strong compression (the stress of a uniaxial
    compression has a maximum near a stretch of 1/sqrt(3) and then falls back to zero at a stretch of zero), so it
    is meant for large rotations with moderate strains.
    """


def _green_lagrange(h):
    """E = (H + H^T + H^T H)/2 from the displacement gradient H (..., 3, 3)."""
    ht = np.swapaxes(h, -1, -2)
    return (h + ht + ht @ h) / 2


def st_venant_kirchhoff_stress(displacement_gradient, shear_modulus, lame_parameter, *, tangent=False):
    """Energy density W (Pa), first Piola-Kirchhoff stress P (Pa) and optionally dP/dF (Pa) of St. Venant-Kirchhoff.

    displacement_gradient is H = F - I, (..., 3, 3) (not F: the strain is formed from H, see ``StVenantKirchhoff``);
    the moduli broadcast against its leading shape. The tangent A[..., i, J, k, L] = dP_iJ / dF_kL =
    delta_ik S_JL + lambda F_iJ F_kL + mu (F_iL F_kJ + (F F^T)_ik delta_JL) has the major symmetry.
    """
    h = np.asarray(displacement_gradient, dtype=float)
    mu = np.asarray(shear_modulus, dtype=float)
    lam = np.asarray(lame_parameter, dtype=float)
    e = _green_lagrange(h)
    trace = np.trace(e, axis1=-2, axis2=-1)
    energy = lam / 2 * trace ** 2 + mu * np.einsum("...ij,...ij->...", e, e)
    s = (lam * trace)[..., None, None] * _EYE + 2 * mu[..., None, None] * e
    f = _EYE + h
    piola = s + h @ s                                   # F S, without rounding S against the identity
    if not tangent:
        return energy, piola
    a = (np.einsum("ik,...JL->...iJkL", _EYE, s)
         + lam[..., None, None, None, None] * np.einsum("...iJ,...kL->...iJkL", f, f)
         + mu[..., None, None, None, None] * (np.einsum("...iL,...kJ->...iJkL", f, f)
                                               + np.einsum("...ik,JL->...iJkL", f @ np.swapaxes(f, -1, -2), _EYE)))
    return energy, piola, a


def _stress_function(model):
    """The law of a model as a function of H = F - I; None is the Neo-Hookean one (the default path)."""
    if model is None or type(model) is NeoHookean:
        return _neo_hookean
    if isinstance(model, MooneyRivlin):
        r = model.c01_fraction
        return lambda h, mu, lam, *, tangent=False: _mooney_rivlin(h, mu, lam, r, tangent=tangent)
    if isinstance(model, Ogden):
        return lambda h, mu, lam, *, tangent=False: _ogden(h, mu, lam, model, tangent=tangent)
    if isinstance(model, StVenantKirchhoff):
        return st_venant_kirchhoff_stress
    raise TypeError("model must be None, NeoHookean(), MooneyRivlin(...), Ogden(...) or StVenantKirchhoff()")


class _Solid:
    """Reference geometry, integration points, material and dead loads of one mesh."""

    def __init__(self, mesh, youngs_modulus, poisson_ratio, body_force_density, traction, model=None):
        if isinstance(mesh, QuadraticMesh3D):
            linear, self.order = mesh.linear_mesh, 2
        elif isinstance(mesh, Mesh3D):
            linear, self.order = mesh, 1
        else:
            raise TypeError("hyperelasticity takes a galerkin.Mesh3D or a straight-sided QuadraticMesh3D")
        self.mesh = mesh
        gradients, self.volumes = _elasticity3d.element_geometry(linear)
        _, _, shear, lame = _elasticity3d.elastic_moduli(linear, youngs_modulus, poisson_ratio)
        self.shear = np.broadcast_to(np.asarray(shear, dtype=float), (linear.num_tets,))
        self.lame = np.broadcast_to(np.asarray(lame, dtype=float), (linear.num_tets,))
        self.stress = _stress_function(model)
        if isinstance(model, MooneyRivlin):
            _mooney_rivlin_moduli(self.shear, self.lame, model.c01_fraction)   # refuses lambda' < 0 before the solve
        self.tets = mesh.tets
        self.corners = linear.tets
        self.nodes = mesh.nodes
        if self.order == 1:
            self.grad = gradients[:, None]                                  # (T, 1, 4, 3)
            self.weights = np.ones(1)
        else:
            self.grad = np.einsum("qak,tkj->tqaj", _D2, gradients)          # (T, 4, 10, 3)
            self.weights = np.full(4, 0.25)
        self.local = self.tets.shape[1]
        dofs = (3 * self.tets[:, :, None] + np.arange(3)).reshape(len(self.tets), -1)
        self.dofs = dofs
        self.rows = np.repeat(dofs, dofs.shape[1], axis=1)
        self.cols = np.tile(dofs, (1, dofs.shape[1]))
        self.size = 3 * len(self.nodes)
        self.applied = self._load(linear, body_force_density, traction)

    def _load(self, linear, body_force_density, traction):
        load = np.zeros((len(self.nodes), 3))
        if body_force_density is not None:
            if callable(body_force_density):
                load += self._callable_body(body_force_density)
            else:
                body = _elasticity3d.load_vector(body_force_density, "body_force_density")
                weights = (np.full(4, 1 / 4) if self.order == 1 else _BODY_WEIGHTS)
                np.add.at(load, self.tets, (self.volumes[:, None] * weights)[:, :, None] * body)
        if traction is not None:
            if not isinstance(traction, Mapping):
                raise ValueError("traction must map exterior face tags to Cartesian vectors")
            for tag, value in traction.items():
                faces, area = _elasticity3d.traction_geometry(linear, tag)
                lifted = faces if self.order == 1 else self.mesh.tagged_faces[tag]
                if callable(value):
                    load += _elasticity3d.callable_traction_load(self.nodes, self.corners, lifted, value,
                                                                 quadratic=self.order == 2)
                    continue
                vector = _elasticity3d.load_vector(value, "traction")
                if self.order == 1:
                    np.add.at(load, faces, area[:, None, None] * vector / 3)
                else:
                    # corner shape functions integrate to zero on a triangle, edge ones to area/3
                    np.add.at(load, lifted[:, 3:], area[:, None, None] * vector / 3)
        if not np.isfinite(load).all():
            raise ValueError("the mechanical load exceeds floating-point range")
        return load.ravel()

    def _callable_body(self, field):
        bary, weights = RULE14
        shape = bary if self.order == 1 else _N14                            # (Q, local)
        points = np.einsum("qk,tkd->tqd", bary, self.nodes[self.corners])
        count = points.shape[0] * points.shape[1]
        values = np.asarray(field(points.reshape(-1, 3).copy()))
        if values.dtype.kind not in "iuf" or values.shape != (count, 3) or not np.all(np.isfinite(values)):
            raise ValueError(f"a body force callback must return finite real values of shape ({count}, 3) in N/m^3")
        values = values.astype(float).reshape(points.shape)
        local = np.einsum("t,q,qa,tqd->tad", self.volumes, weights, shape, values)
        load = np.zeros((len(self.nodes), 3))
        np.add.at(load, self.tets, local)
        return load

    def gradient(self, u, part):
        """(t, Q, 3, 3) displacement gradients F - I of elements ``part``; relative displacements first."""
        local = u.reshape(-1, 3)[self.tets[part]]
        return np.einsum("tai,tqaj->tqij", local - local[:, :1], self.grad[part])

    def jacobians_positive(self, u):
        for part in self._parts():
            if not np.all(np.linalg.det(_EYE + self.gradient(u, part)) > 0):
                return False
        return True

    def _parts(self):
        for first in range(0, len(self.tets), _CHUNK):
            yield slice(first, first + _CHUNK)

    def _weight(self, part):
        return self.volumes[part, None] * self.weights                     # (t, Q)

    def internal(self, u, *, tangent=False):
        """Internal force (3N,), strain energy (J) and, with tangent=True, the sparse tangent."""
        force = np.zeros(self.size)
        energy = 0.0
        data = [] if tangent else None
        for part in self._parts():
            h = self.gradient(u, part)
            mu = np.broadcast_to(self.shear[part, None], h.shape[:2])
            lam = np.broadcast_to(self.lame[part, None], h.shape[:2])
            out = self.stress(h, mu, lam, tangent=tangent)
            w = self._weight(part)
            energy += float(np.sum(w * out[0]))
            local = np.einsum("tq,tqiJ,tqaJ->tai", w, out[1], self.grad[part])
            np.add.at(force, self.dofs[part], local.reshape(len(local), -1))
            if tangent:
                grad = self.grad[part]
                weighted = grad * w[:, :, None, None]                                       # (t, Q, a, J)
                # (t, Q, a, i, k, L) = sum_J w N_a,J A_iJkL, then contract L with N_b,L
                left = np.einsum("tqaJ,tqiJkL->tqaikL", weighted, out[2], optimize=True)
                k = np.einsum("tqaikL,tqbL->taibk", left, grad, optimize=True)
                data.append(k.reshape(len(k), -1))
        if not tangent:
            return force, energy
        values = np.concatenate(data).ravel()
        matrix = sparse.coo_matrix((values, (self.rows.ravel(), self.cols.ravel())),
                                   shape=(self.size, self.size)).tocsr()
        return force, energy, matrix

    def fields(self, u):
        """Reference-volume means per element of F, J, P, S, sigma and W."""
        out = {name: [] for name in ("f", "j", "p", "s", "sigma", "w")}
        for part in self._parts():
            h = self.gradient(u, part)
            f = _EYE + h
            mu = np.broadcast_to(self.shear[part, None], f.shape[:2])
            lam = np.broadcast_to(self.lame[part, None], f.shape[:2])
            w_density, p = self.stress(h, mu, lam)
            j = np.linalg.det(f)
            finv = np.linalg.inv(f)
            s = finv @ p
            sigma = p @ np.swapaxes(f, -1, -2) / j[..., None, None]
            q = self.weights
            for name, value in (("f", f), ("p", p), ("s", s), ("sigma", sigma)):
                out[name].append(np.einsum("q,tqij->tij", q, value))
            out["j"].append(j @ q)
            out["w"].append(w_density @ q)
        return {name: np.concatenate(value) for name, value in out.items()}


def _load_factors(load_steps):
    if isinstance(load_steps, (bool, np.bool_)):
        raise ValueError("load_steps must be a positive integer or an increasing sequence ending at 1")
    if isinstance(load_steps, (int, np.integer)):
        if load_steps < 1:
            raise ValueError("load_steps must be a positive integer or an increasing sequence ending at 1")
        return np.arange(1, int(load_steps) + 1) / int(load_steps)
    if not isinstance(load_steps, (Sequence, np.ndarray)) or isinstance(load_steps, str):
        raise ValueError("load_steps must be a positive integer or an increasing sequence ending at 1")
    factors = np.asarray(load_steps)
    if (factors.ndim != 1 or not len(factors) or factors.dtype.kind not in "iuf"
            or not np.all(np.isfinite(factors))):
        raise ValueError("load_steps must be a positive integer or an increasing sequence ending at 1")
    factors = factors.astype(float)
    if factors[0] <= 0 or np.any(np.diff(factors) <= 0) or factors[-1] != 1.0:
        raise ValueError("load_steps must be a positive integer or an increasing sequence ending at 1")
    return factors


def _positive_integer(value, name, *, minimum):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)) or value < minimum:
        raise ValueError(f"{name} must be an integer of at least {minimum}")
    return int(value)


#: The tangents are factored by nested dissection (``_elimination``) from this many couplings in a section on.
DISSECTION_COUPLINGS = 10000


class _Newton:
    """Newton iterations of one load step on the free components."""

    def __init__(self, solid, fixed, values, rtol, max_iterations):
        self.solid, self.fixed, self.values = solid, fixed, values
        mask = np.ones(solid.size, dtype=bool)
        mask[fixed] = False
        self.free = np.flatnonzero(mask)
        self.rtol, self.max_iterations = rtol, max_iterations
        self.dissected = of_components(solid.mesh.nodes, self.free, DISSECTION_COUPLINGS)
        self.stalled = _newton_stop.StalledResidual(getattr(solid.mesh, "linear_mesh", solid.mesh), self.free)
        self.corrections = []                                              # one entry per accepted step

    def _factor(self, k):
        """The factor of the free block of the tangent ``k``; RuntimeError when it is exactly singular."""
        block = k[self.free][:, self.free].tocsc()
        lu = self.dissected(splu, block)
        return splu(block) if lu is None else lu

    def unstable_modes(self, u):
        """(the negative eigenvalues of the free block of the tangent at ``u``, ""), or (None, why) (``_inertia``)."""
        block = self.solid.internal(u, tangent=True)[2][self.free][:, self.free].tocsc()
        return negative_eigenvalues(block, self.dissected.order)

    def _residual(self, u, s):
        force, _ = self.solid.internal(u)
        return force - s * self.solid.applied, force

    def _converged(self, norm, internal, s, history):
        scale = max(float(np.linalg.norm(internal)), float(np.linalg.norm(s * self.solid.applied)))
        if norm <= self.rtol * scale or norm <= _ROUNDING * max(history[0], scale):
            return True
        # a rounding plateau: far below the start of the step and no longer halving
        return len(history) > 2 and norm <= 1e-9 * history[0] and norm >= 0.5 * history[-2]

    def _settled(self, u, residual):
        """Whether a stalled residual is rounding and the correction left is small (``_newton_stop``)."""
        sizes = self.stalled.accepted(self.solid.internal(u, tangent=True)[2], residual, u)
        if sizes is not None:
            self.corrections.append(sizes)
        return sizes is not None

    def step(self, u_start, s_start, s):
        """Converged displacement at load factor s from the converged state at s_start, or None."""
        solid, free, fixed = self.solid, self.free, self.fixed
        force, _, k = solid.internal(u_start, tangent=True)
        residual = force - s * solid.applied
        history = [float(np.linalg.norm(residual[free]))]
        fractions = []
        increment = np.zeros(solid.size)
        increment[fixed] = (s - s_start) * self.values
        try:
            lu = self._factor(k)
            increment[free] = lu.solve(-(residual[free] + k[free][:, fixed] @ increment[fixed]))
        except RuntimeError:
            return None, history, fractions
        del lu, k                     # one factorization in memory at a time
        u = u_start + increment
        if not np.all(np.isfinite(u)) or not solid.jacobians_positive(u):
            return None, history, fractions
        fractions.append(1.0)
        residual, internal = self._residual(u, s)
        history.append(float(np.linalg.norm(residual[free])))
        for _ in range(self.max_iterations):
            if self._converged(history[-1], internal, s, history):
                self.corrections.append(())
                return u, history, fractions
            if _newton_stop.slow_steps(history) >= _newton_stop.SLOW_STEPS and self._settled(u, residual):
                return u, history, fractions
            _, _, k = solid.internal(u, tangent=True)
            try:
                direction = self._factor(k).solve(-residual[free])
            except RuntimeError:
                return None, history, fractions
            if not np.all(np.isfinite(direction)):
                return None, history, fractions
            alpha, accepted = 1.0, False
            while alpha >= _SMALLEST_STEP:
                trial = u.copy()
                trial[free] += alpha * direction
                if solid.jacobians_positive(trial):
                    trial_residual, trial_internal = self._residual(trial, s)
                    norm = float(np.linalg.norm(trial_residual[free]))
                    if norm <= (1 - _ARMIJO * alpha) * history[-1]:
                        accepted = True
                        break
                alpha /= 2
            if not accepted:
                return (u if self._settled(u, residual) else None), history, fractions
            u, residual, internal = trial, trial_residual, trial_internal
            fractions.append(alpha)
            history.append(norm)
        if self._converged(history[-1], internal, s, history):
            self.corrections.append(())
            return u, history, fractions
        return None, history, fractions


def solve_neo_hookean_3d(mesh, *, youngs_modulus, poisson_ratio, prescribed_displacement, body_force_density=None,
                         traction=None, load_steps=10, relative_tolerance=1e-10, iteration_limit=25,
                         check_stability=True):
    """Static large deformation of a compressible Neo-Hookean solid, in metres and SI units.

    ``solve_hyperelastic_3d`` with its default model; see that function for every argument.
    """
    return _solve(mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
                  prescribed_displacement=prescribed_displacement,
                  body_force_density=body_force_density, traction=traction, load_steps=load_steps,
                  relative_tolerance=relative_tolerance, iteration_limit=iteration_limit,
                  check_stability=check_stability)


def _nodal_load(mesh, force):
    """The (N, 3) dead load of ``force`` {node: (f_x, f_y, f_z)} in N, at nodes of the mesh (vertices, and edge
    midpoints of a QuadraticMesh3D): consistent nodal forces."""
    refuse_text("force", force)
    if not isinstance(force, Mapping):
        raise ValueError("force must map node IDs to Cartesian force vectors in N")
    load = np.zeros((mesh.num_nodes, 3))
    for key, value in force.items():
        if isinstance(key, (bool, np.bool_)) or not isinstance(key, (int, np.integer)):
            raise ValueError("force keys must be integer node IDs")
        if not 0 <= int(key) < mesh.num_nodes:
            raise ValueError(f"force node {int(key)} is not a node of the mesh (0 to {mesh.num_nodes - 1})")
        refuse_text("force", value)
        refuse_live(value, "force")
        if isinstance(value, (str, bytes)) or np.ndim(value) != 1 or len(value) != 3:
            raise ValueError(f"force on node {int(key)} must be three components in N")
        vector = np.asarray(value)
        if vector.dtype.kind not in "iuf" or not np.all(np.isfinite(vector)):
            raise ValueError(f"force on node {int(key)} must be finite real numbers in N")
        load[int(key)] += vector.astype(float)
    return load.ravel()


def _unstable_text(count):
    motions = "1 independent small motion lowers" if count == 1 else f"{count} independent small motions lower"
    return ("the computed shape is in equilibrium but not stable: with the supports and prescribed displacements held, "
            f"{motions} its energy. A real body would leave this shape and buckle, fold or snap to another one, whose "
            "displacements, stresses and reactions can be very different. To follow it there, add a small load to the side it "
            "would bend to, a hundredth of the others to begin with and more if the shape stays the same; or solve a smaller "
            "load at which this warning does not appear")


def solve_hyperelastic_3d(mesh, *, youngs_modulus, poisson_ratio, prescribed_displacement, model=None,
                          body_force_density=None, traction=None, load_steps=10, relative_tolerance=1e-10,
                          iteration_limit=25, force=None, check_stability=True):
    """Static large deformation of a compressible hyperelastic solid, in metres and SI units.

    model is None or NeoHookean() (the default compressible Neo-Hookean law), MooneyRivlin(r),
    Ogden(terms) or StVenantKirchhoff(); every model linearises at F = I to the linear material of E and nu, and one model
    applies to the whole mesh. The result is a NeoHookean3DResult whatever the model.

    mesh is a Mesh3D (linear tetrahedra) or a straight-sided QuadraticMesh3D. Give E in Pa and the
    Poisson ratio in (-1, 0.5), as scalars or mappings from region names; mu and lambda follow as in
    linear elasticity. prescribed_displacement maps (node, component) to the displacement in m at
    load factor 1; each disconnected component must have its six rigid modes held. Loads are dead
    loads on the reference configuration: body_force_density (N/m^3 of reference volume) is a
    Cartesian vector or a callable field(points (Q, 3)) -> (Q, 3) integrated with a 14-point
    degree-5 rule; traction maps exterior face tags to a nominal traction (Pa of reference area),
    a vector or a callable field(points, outward_normals) as in solve_elasticity_3d; force maps
    node IDs (vertices, and the edge midpoints of a QuadraticMesh3D) to nodal forces
    (f_x, f_y, f_z) in N, for example the consistent nodal loads of another discretization. Every load and prescribed displacement is multiplied by the load
    factor.

    load_steps is a number of equal steps or an increasing sequence of load factors ending at 1.
    A step starts from the previous converged state with the prescribed increment spread through
    the tangent, then iterates Newton's method. An iterate is converged when the norm of the free
    residual is at most relative_tolerance times the larger of the norms of the internal and the
    applied force, at most 16 eps times the larger of that scale and the first residual of the
    step, or once it is 1e-9 below the first residual of the step and no longer halves (rounding);
    a residual that stalls at the rounding of the displacements is accepted by the Newton correction left
    (stopping_correction_history).
    Each update tries the fractions 1, 1/2, ... 1/256 and takes the first with J > 0 at every
    integration point and a free residual norm reduced by at least 1e-4 times the fraction. A
    step that fails, or does not converge in iteration_limit updates, is halved, at most
    8 times in a row (STEP_CUT_LIMIT); then HyperelasticConvergenceError is raised.

    Newton's method finds equilibria whether a body would stay in them or not. After the last step the tangent is
    factored once more to count the motions that lower the potential energy (unstable_modes of the result); with any,
    UnstableEquilibriumWarning is given and the result is the same. Only the state at load factor 1 is checked, on this
    mesh: a coarse mesh is too stiff and can hold a shape that the body would leave. check_stability=False leaves the
    check out.

    Volumetric locking: linear tetrahedra become too stiff as the Poisson ratio approaches 0.5;
    prefer the ten-node mesh there. Follower (pressure) loads, contact, a mixed nearly
    incompressible formulation and path following through limit points are outside this solver.
    JAX and PyTorch values are refused (TypeError).
    """
    return _solve(mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
                  prescribed_displacement=prescribed_displacement, model=model, body_force_density=body_force_density,
                  traction=traction, load_steps=load_steps, relative_tolerance=relative_tolerance,
                  iteration_limit=iteration_limit, force=force, check_stability=check_stability)


def _solve(mesh, *, youngs_modulus, poisson_ratio, prescribed_displacement, body_force_density, traction, load_steps,
           relative_tolerance, iteration_limit, check_stability, model=None, force=None):
    """The body of the two public functions, one call below them: its warning names the line that called them."""
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("prescribed_displacement", prescribed_displacement),
                        ("body_force_density", body_force_density), ("traction", traction),
                        ("relative_tolerance", relative_tolerance), ("iteration_limit", iteration_limit)):
        refuse_text(name, value)
        if not callable(value):
            refuse_live(value, name)
    if not isinstance(check_stability, (bool, np.bool_)):
        raise ValueError("check_stability must be True or False")
    solid = _Solid(mesh, youngs_modulus, poisson_ratio, body_force_density, traction, model)
    if force is not None:
        solid.applied = solid.applied + _nodal_load(mesh, force)
        if not np.isfinite(solid.applied).all():
            raise ValueError("the mechanical load exceeds floating-point range")
    fixed_map = _elasticity3d.held_dofs(mesh, prescribed_displacement)
    fixed = np.array(sorted(fixed_map), dtype=int)
    values = np.array([fixed_map[d] for d in fixed], dtype=float)
    targets = _load_factors(load_steps)
    rtol = relative_tolerance
    if isinstance(rtol, (bool, np.bool_)) or not isinstance(rtol, (int, float, np.integer, np.floating)) \
            or not np.isfinite(rtol) or rtol <= 0:
        raise ValueError("relative_tolerance must be a positive finite number")
    newton = _Newton(solid, fixed, values, float(rtol),
                     _positive_integer(iteration_limit, "iteration_limit", minimum=1))
    u = np.zeros(solid.size)
    s_done = 0.0
    factors, displacements, energies, residuals, fractions = [], [], [], [], []
    for target in targets:
        cuts = 0
        while s_done < target:
            s = target if cuts == 0 else s_done + (target - s_done) / 2 ** cuts
            new, history, accepted = newton.step(u, s_done, s)
            if new is None:
                cuts += 1
                if cuts > STEP_CUT_LIMIT:
                    raise HyperelasticConvergenceError(
                        f"no convergence from load factor {s_done:.6g} towards {target:.6g}",
                        load_factor=s_done, displacement=u.reshape(-1, 3).copy(), residual_history=tuple(history))
                continue
            u, s_done, cuts = new, s, 0
            force, energy = solid.internal(u)
            factors.append(s)
            displacements.append(u.reshape(-1, 3).copy())
            energies.append(energy)
            residuals.append(tuple(history))
            fractions.append(tuple(accepted))
    force, energy = solid.internal(u)
    residual = force - solid.applied
    reaction = np.zeros(solid.size)
    reaction[fixed] = residual[fixed]
    fields = solid.fields(u)
    unstable, unknown = newton.unstable_modes(u) if check_stability else (None, "check_stability is False")
    if unstable:
        warnings.warn(_unstable_text(unstable), UnstableEquilibriumWarning, stacklevel=3)
    return NeoHookean3DResult(
        displacement=u.reshape(-1, 3), deformation_gradient=fields["f"], jacobian=fields["j"],
        first_piola_kirchhoff_stress=fields["p"], second_piola_kirchhoff_stress=fields["s"],
        cauchy_stress=fields["sigma"], strain_energy_density=fields["w"], strain_energy=energy,
        applied_force=solid.applied.reshape(-1, 3), reaction_force=reaction.reshape(-1, 3),
        residual_force=residual.reshape(-1, 3), load_factor=np.array(factors),
        displacement_history=np.array(displacements), strain_energy_history=np.array(energies),
        residual_history=tuple(residuals), line_search_history=tuple(fractions),
        stopping_correction_history=tuple(newton.corrections), unstable_modes=unstable, stability_unknown=unknown)
