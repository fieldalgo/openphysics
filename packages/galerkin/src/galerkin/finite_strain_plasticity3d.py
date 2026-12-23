# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Finite-strain J2 (von Mises) elastoplasticity of 3D solids on tetrahedra in SI units.

The deformation gradient splits multiplicatively, F = Fe Fp, with zero plastic spin. The elastic
energy is logarithmic (Hencky) in the elastic left stretch, the Kirchhoff stress is

    tau = lambda tr(eps_e) I + 2 mu eps_e,    eps_e = 1/2 ln(be),    be = Fe Fe^T,

and the von Mises surface f = |dev tau| - sqrt(2/3)(sigma_y + H ep) hardens linearly and
isotropically, with associative flow -1/2 L_v be = dgamma n be, n = dev tau / |dev tau|.

Each integration point is updated by the backward exponential map (Weber and Anand 1990,
Eterovic and Bathe 1990, Simo 1992): the trial state be_tr = F Cp^-1 F^T is returned in its
principal logarithmic strains by the closed-form radial return of ``galerkin.plasticity3d``
without back stress, which keeps det Cp^-1 = 1 because the flow is deviatoric. Nothing rescales
the determinant. The state per point is Cp^-1 and ep. The solve is total Lagrangian with the exact
consistent tangent; equal or nearly equal eigenvalues take the limit of the logarithm's divided
differences. Linear tetrahedra (``Mesh3D``) take one point; straight or curved ten-node
tetrahedra (``QuadraticMesh3D``) take the positive four-point rule and, by default, the mean
dilatation: every point uses F_bar = (J_bar/J)^(1/3) F with J_bar the element's ratio of current to
reference volume. The internal force is the gradient of the incremental potential, so the
tangent is symmetric. See docs/packages/galerkin/finite_strain_plasticity3d.md.
"""
from dataclasses import dataclass
from types import MappingProxyType
import warnings

import numpy as np

from . import _elasticity3d
from ._public import ResultSurface, refuse_text
from .core.checks import refuse_live
from ._plasticity3d_common import Body, Newton, State, positive_integer, return_map
from ._plasticity3d_common import load_factors as factor_path
from .slender_solid3d import tetrahedra_across

__all__ = ["FiniteStrainJ2Plasticity3DResult", "FiniteStrainPlasticityConvergenceError", "SoftBendingWarning",
           "solve_finite_strain_j2_plasticity_3d"]

#: consecutive halvings of a load increment before FiniteStrainPlasticityConvergenceError
STEP_CUT_LIMIT = 8
_EYE = np.eye(3)
# below this relative eigenvalue gap the logarithm's divided difference uses its series
_SERIES_GAP = 1e-4
#: SoftBendingWarning: fewer elements than this across a slender solid, and at least this variation of the strain in them
SOFT_ACROSS = 3
SOFT_BENDING = 0.33
_CHUNK = 512


class SoftBendingWarning(UserWarning):
    """Too few ten-node tetrahedra with the mean dilatation across a solid that bends: the result is too soft."""


class FiniteStrainPlasticityConvergenceError(RuntimeError):
    """A load increment that Newton's method, the line search and halving could not converge.

    load_factor is the last converged load factor (0 before the first), displacement its (N, 3)
    displacement in m, and residual_history the free-residual norms (N) of the failed attempt.
    result is the FiniteStrainJ2Plasticity3DResult of the converged path up to load_factor (every
    converged factor, its histories and the state there), None before the first.
    """

    def __init__(self, message, *, load_factor, displacement, residual_history, result=None):
        super().__init__(message)
        self.load_factor = load_factor
        self.displacement = displacement
        self.residual_history = residual_history
        self.result = result


@dataclass(frozen=True, eq=False)
class FiniteStrainJ2Plasticity3DResult(ResultSurface):
    """State at the last load factor and the converged history of every load factor.

    Per-element fields are (T, ...) arrays: constant on linear tetrahedra, the means of the four
    integration points on ten-node tetrahedra (|det J|-weighted on curved elements). With the mean
    dilatation (ten-node tetrahedra, mean_dilatation=True) each point's update uses
    F_bar = (J_bar/J)^(1/3) F, and the fields are:

    - deformation_gradient: F, the gradient of the displacement (not F_bar); jacobian: det F;
    - kirchhoff_stress: tau(F_bar); cauchy_stress and von_mises_stress: tau(F_bar)/J_bar
      (det F_bar = J_bar; von Mises of the mean Cauchy stress); first_piola_kirchhoff_stress:
      tau(F_bar) F_bar^-T;
    - elastic_left_cauchy_green be, equivalent_plastic_strain ep and
      inverse_plastic_right_cauchy_green Cp^-1: the state of the update with F_bar.

    Without it F_bar = F. point_inverse_plastic_right_cauchy_green (T, Q, 3, 3) and
    point_equivalent_plastic_strain (T, Q) are the state at every integration point. The internal
    force is the gradient of the incremental potential: with the mean dilatation it is the integral
    of P(F_bar) : dF_bar/du, not of P(F_bar) : dF/du. geometry_nodes (N, 3) are the node coordinates
    used. Force arrays are (N, 3) in N: applied_force is the given load at load factor 1 (in the
    reference configuration), residual_force is internal minus applied force at the last factor,
    reaction_force the support force on the prescribed components. History arrays have one entry per
    converged load factor, halved increments included; residual_history holds one tuple of
    free-residual norms (N) per factor; jacobian_history (K, T) is det F as jacobian, at every factor
    (its last row is jacobian); stopping_correction_history is that of J2Plasticity3DResult.
    """

    displacement: np.ndarray
    deformation_gradient: np.ndarray
    jacobian: np.ndarray
    first_piola_kirchhoff_stress: np.ndarray
    kirchhoff_stress: np.ndarray
    cauchy_stress: np.ndarray
    von_mises_stress: np.ndarray
    equivalent_plastic_strain: np.ndarray
    elastic_left_cauchy_green: np.ndarray
    inverse_plastic_right_cauchy_green: np.ndarray
    point_inverse_plastic_right_cauchy_green: np.ndarray
    point_equivalent_plastic_strain: np.ndarray
    applied_force: np.ndarray
    reaction_force: np.ndarray
    residual_force: np.ndarray
    load_factor: np.ndarray
    displacement_history: np.ndarray
    equivalent_plastic_strain_history: np.ndarray
    reaction_force_history: np.ndarray
    residual_history: tuple
    geometry_nodes: np.ndarray
    jacobian_history: np.ndarray
    stopping_correction_history: tuple = ()

    BASIS = "3d"
    UNITS = MappingProxyType({
        "displacement": "m", "deformation_gradient": "1", "jacobian": "1", "first_piola_kirchhoff_stress": "Pa",
        "kirchhoff_stress": "Pa", "cauchy_stress": "Pa", "von_mises_stress": "Pa", "equivalent_plastic_strain": "1",
        "elastic_left_cauchy_green": "1", "inverse_plastic_right_cauchy_green": "1",
        "point_inverse_plastic_right_cauchy_green": "1", "point_equivalent_plastic_strain": "1",
        "applied_force": "N", "reaction_force": "N", "residual_force": "N", "load_factor": "1",
        "displacement_history": "m", "equivalent_plastic_strain_history": "1", "reaction_force_history": "N",
        "residual_history": "N", "geometry_nodes": "m", "jacobian_history": "1",
        "stopping_correction_history": "1"})


@dataclass(frozen=True)
class _FiniteState:
    plastic_deviation: np.ndarray   # (T, Q, 3, 3) Cp^-1 - I, kept apart from I so small strains keep their digits
    equivalent: np.ndarray          # (T, Q)


def _log_divided_difference(mu_a, mu_b):
    """(ln(1 + mu_a) - ln(1 + mu_b)) / (2 (mu_a - mu_b)), with the limit 1/(2 (1 + mu)) at mu_a = mu_b."""
    base = 1 + mu_b
    gap = (mu_a - mu_b) / base
    small = np.abs(gap) < _SERIES_GAP
    safe = np.where(small, 1.0, gap)
    exact = np.log1p(safe) / (2 * base * safe)
    series = (1 - gap / 2 + gap ** 2 / 3 - gap ** 3 / 4) / (2 * base)
    return np.where(small, series, exact)


def _t(a):
    return np.swapaxes(a, -1, -2)


def _point_update(h, deviation, equivalent, lame, shear, yield_stress, h_iso, *, tangent):
    """Backward exponential map at points (..., 3, 3): P, tau, be, new Cp^-1 - I, new ep, active and dP/dF.

    h = F - I and deviation = Cp^-1 - I (..., 3, 3), so that the logarithms of nearly unit stretches keep
    their relative accuracy; equivalent (...); material arrays broadcast against (...). The tangent is
    (dP/dF, dtau/dF), each (..., 3, 3, 3, 3) indexed [i, J, m, N] = d()_iJ / dF_mN; None without tangent.
    """
    lead = equivalent.shape
    hd = h @ deviation
    # be_tr - I = (I + h)(I + d)(I + h)^T - I
    excess = h + _t(h) + deviation + hd + _t(hd) + h @ _t(h) + hd @ _t(h)
    excess = (excess + _t(excess)) / 2
    mu_b, vec = np.linalg.eigh(excess)
    if not np.all(mu_b > -1):
        raise ValueError("a trial elastic stretch is not positive definite")
    lam = 1 + mu_b
    e_trial = 0.5 * np.log1p(mu_b)                                        # principal trial log strains
    flat = int(np.prod(lead)) if lead else 1
    shear_b = np.broadcast_to(shear, lead).reshape(flat)
    bulk_b = np.broadcast_to(lame + 2 / 3 * shear, lead).reshape(flat)
    zero = np.zeros(flat)
    strain = np.zeros((flat, 1, 3, 3))
    strain[:, 0, [0, 1, 2], [0, 1, 2]] = e_trial.reshape(flat, 3)
    state = State(np.zeros((flat, 1, 3, 3)), np.zeros((flat, 1, 3, 3)), equivalent.reshape(flat, 1))
    stress, new, c, active = return_map(strain, state, bulk_b, shear_b,
                                         np.broadcast_to(yield_stress, lead).reshape(flat),
                                         np.broadcast_to(h_iso, lead).reshape(flat), zero, tangent=tangent)
    tau_p = np.diagonal(stress[:, 0], axis1=-2, axis2=-1).reshape(lead + (3,))
    plastic_p = np.diagonal(new.plastic_strain[:, 0], axis1=-2, axis2=-1).reshape(lead + (3,))
    e_elastic = e_trial - plastic_p
    outer = np.einsum("...ia,...ja->...aij", vec, vec)                   # m_a = v_a v_a^T
    tau = np.einsum("...a,...aij->...ij", tau_p, outer)
    b_excess = np.einsum("...a,...aij->...ij", np.expm1(2 * e_elastic), outer)
    f = _EYE + h
    f_inv = np.linalg.inv(f)
    c_inv = f_inv @ _t(f_inv)
    # Cp^-1 - I = F^-1 (be - I) F^-T + (C^-1 - I), with C^-1 - I = -C^-1 (C - I)
    deviation_new = f_inv @ b_excess @ _t(f_inv) - c_inv @ (h + _t(h) + _t(h) @ h)
    deviation_new = (deviation_new + _t(deviation_new)) / 2
    ep_new = new.equivalent.reshape(lead)
    piola = tau @ _t(f_inv)
    active = active.reshape(lead)
    if not tangent:
        return piola, tau, _EYE + b_excess, deviation_new, ep_new, active, None
    c = c[:, 0].reshape(lead + (3, 3, 3, 3))
    modulus = np.einsum("...aabb->...ab", c)                              # d tau_a / d e_b
    two_mu_theta = 2 * c[..., 0, 1, 0, 1]                                 # tau_a - tau_b = 2 mu theta (e_a - e_b)
    # d tau / d be_tr (symmetric in its last pair): T_ijkl
    diag = modulus / (2 * lam[..., None, :])                              # d tau_a / d lambda_b
    t = np.einsum("...ab,...aij,...bkl->...ijkl", diag, outer, outer)
    off = two_mu_theta[..., None, None] * _log_divided_difference(mu_b[..., :, None], mu_b[..., None, :])
    off = off * (1 - _EYE)
    pair = np.einsum("...ia,...jb->...abij", vec, vec)                    # v_a v_b^T
    pair_sym = (pair + np.swapaxes(pair, -3, -4)) / 2
    t = t + np.einsum("...ab,...abij,...abkl->...ijkl", off, pair, pair_sym)
    fa = f @ (_EYE + deviation)
    dtau = 2 * np.einsum("...ijml,...lN->...ijmN", t, fa)
    tangent_p = (np.einsum("...ikmN,...Jk->...iJmN", dtau, f_inv)
                 - np.einsum("...iN,...Jm->...iJmN", piola, f_inv))
    return piola, tau, _EYE + b_excess, deviation_new, ep_new, active, (tangent_p, dtau)


def _jacobian_excess(h):
    """det(I + h) - 1 without cancellation."""
    trace = np.trace(h, axis1=-2, axis2=-1)
    second = (trace ** 2 - np.einsum("...ij,...ji->...", h, h)) / 2
    return trace + second + np.linalg.det(h)


class _FiniteBody(Body):
    """plasticity3d's geometry, materials and loads with the finite-strain update at every point."""

    def __init__(self, mesh, youngs_modulus, poisson_ratio, yield_stress, h_iso, body_force_density, traction,
                 curved_faces, mean_dilatation):
        super().__init__(mesh, youngs_modulus, poisson_ratio, yield_stress, h_iso, 0.0, body_force_density,
                         traction, curved_faces)
        self.lame = self.bulk - 2 / 3 * self.shear
        self.mean_dilatation = bool(mean_dilatation) and self.order == 2

    def initial_state(self):
        shape = (len(self.tets), self.points)
        return _FiniteState(np.zeros(shape + (3, 3)), np.zeros(shape))

    def displacement_gradient(self, u, part=slice(None)):
        """Displacement gradients F - I (t, Q, 3, 3) of displacement u (3N,)."""
        local = u.reshape(-1, 3)[self.tets[part]]
        return np.einsum("tai,tqaj->tqij", local - local[:, :1], self.grad[part])

    def gradient(self, u, part=slice(None)):
        """Deformation gradients (t, Q, 3, 3) of displacement u (3N,)."""
        return _EYE + self.displacement_gradient(u, part)

    def _point_weights(self, part):
        return self._weight(part) * np.ones((1, self.points))

    def _update(self, u, state, part, *, tangent):
        """Point update of a chunk: effective first Piola-Kirchhoff stress, the update and point Hessians."""
        h = self.displacement_gradient(u, part)
        f = _EYE + h
        jac_excess = _jacobian_excess(h)
        jac = 1 + jac_excess
        if not np.all(jac > 0):
            raise ValueError("an element is inverted (det F <= 0)")
        mat = (self.lame[part, None], self.shear[part, None], self.yield_stress[part, None], self.h_iso[part, None])
        dev_p, ep = state.plastic_deviation[part], state.equivalent[part]
        if not self.mean_dilatation:
            piola, tau, b_new, cp_new, ep_new, active, tang = _point_update(h, dev_p, ep, *mat, tangent=tangent)
            return dict(f=f, jac=jac, jbar=jac, fbar=f, piola_bar=piola, tau=tau, b=b_new, cp=cp_new, ep=ep_new,
                        active=active, effective=piola, hessian=None if tang is None else tang[0], block=False)
        w = self._point_weights(part)
        wn = w / w.sum(axis=1, keepdims=True)
        jbar_excess = np.einsum("tq,tq->t", wn, jac_excess)
        jbar = 1 + jbar_excess
        # alpha - 1 = (J_bar / J)^(1/3) - 1 from the excesses, so that a nearly isochoric state keeps its digits
        alpha_excess = np.expm1((np.log1p(jbar_excess)[:, None] - np.log1p(jac_excess)) / 3)
        alpha = 1 + alpha_excess
        hbar = alpha_excess[..., None, None] * _EYE + alpha[..., None, None] * h
        fbar = _EYE + hbar
        piola_bar, tau, b_new, cp_new, ep_new, active, tang = _point_update(hbar, dev_p, ep, *mat, tangent=tangent)
        f_inv_t = np.swapaxes(np.linalg.inv(f), -1, -2)
        trace = np.trace(tau, axis1=-2, axis2=-1)
        dev = tau - trace[..., None, None] / 3 * _EYE
        p_mean = np.einsum("tq,tq->t", wn, trace / 3)
        ratio = jac / jbar[:, None]
        effective = dev @ f_inv_t + (p_mean[:, None] * ratio)[..., None, None] * f_inv_t
        out = dict(f=f, jac=jac, jbar=np.broadcast_to(jbar[:, None], jac.shape), fbar=fbar, piola_bar=piola_bar,
                   tau=tau, b=b_new, cp=cp_new, ep=ep_new, active=active, effective=effective, hessian=None,
                   block=True)
        if tangent:
            out["hessian"] = self._mean_dilatation_hessian(f, f_inv_t, alpha, ratio, wn, tau, dev, p_mean,
                                                           tang[1], jac, jbar)
        return out

    @staticmethod
    def _mean_dilatation_hessian(f, f_inv_t, alpha, ratio, wn, tau, dev, p_mean, dtau, jac, jbar):
        """d(effective P at r) / d(F at s): (t, Q, Q, 3, 3, 3, 3) indexed [r, s, i, J, m, N]."""
        q = f.shape[1]
        f_inv = np.swapaxes(f_inv_t, -1, -2)
        delta = np.eye(q)
        ident = np.einsum("im,JN->iJmN", _EYE, _EYE)
        # dF_bar_r / dF_s: alpha_r [delta_rs I + (1/3) F_r (wn_s J_s/J_bar Finv_s^T - delta_rs Finv_r^T)]
        g = (wn * jac / jbar[:, None])[..., None, None] * f_inv_t        # (t, Q, 3, 3): dJ_bar/J_bar per dF_s
        lmap = (alpha[:, :, None, None, None, None, None] *
                (delta[None, :, :, None, None, None, None] * ident
                 + np.einsum("triJ,tsmN->trsiJmN", f / 3, g)
                 - delta[None, :, :, None, None, None, None] * np.einsum("triJ,trmN->triJmN", f / 3, f_inv_t)
                 [:, :, None]))
        # d tau_r / dF_s through F_bar_r
        dtau_s = np.einsum("trikaB,trsaBmN->trsikmN", dtau, lmap)
        trace_s = np.einsum("trsiimN->trsmN", dtau_s)
        ddev = dtau_s - trace_s[..., None, None, :, :] / 3 * _EYE[None, None, None, :, :, None, None]
        dp_mean = np.einsum("tr,trsmN->tsmN", wn, trace_s / 3)
        # d Finv_r^T / dF_r: -Finv_r[J, m] Finv_r[N, i] as [i, J, m, N]
        dfit = -np.einsum("tJm,tNi->tiJmN", f_inv.reshape(-1, 3, 3), f_inv.reshape(-1, 3, 3)).reshape(
            f.shape[:2] + (3, 3, 3, 3))
        hess = np.einsum("trsikmN,trkJ->trsiJmN", ddev, f_inv_t)
        local = np.einsum("trik,trkJmN->triJmN", dev, dfit) + (p_mean[:, None] * ratio)[..., None, None, None, None] \
            * dfit
        hess = hess + delta[None, :, :, None, None, None, None] * local[:, :, None]
        hess = hess + np.einsum("tsmN,triJ->trsiJmN", dp_mean, ratio[..., None, None] * f_inv_t)
        # d(J_r / J_bar): ratio_r (delta_rs Finv_r^T - g_s)
        dratio = ratio[:, :, None, None, None] * (delta[None, :, :, None, None] * f_inv_t[:, :, None]
                                                  - g[:, None])
        hess = hess + p_mean[:, None, None, None, None, None, None] * np.einsum("trsmN,triJ->trsiJmN", dratio,
                                                                               f_inv_t)
        return hess

    def internal(self, u, state, *, tangent=False):
        """Internal force (3N,), updated state, active point count and, with tangent=True, the sparse tangent."""
        from scipy import sparse
        force = np.zeros(self.size)
        scale = np.zeros(self.size)
        data = [] if tangent else None
        cps, eps, active_count = [], [], 0
        for part in self._parts():
            out = self._update(u, state, part, tangent=tangent)
            active_count += int(out["active"].sum())
            cps.append(out["cp"])
            eps.append(out["ep"])
            w = self._point_weights(part)
            local = np.einsum("tq,tqij,tqaj->tai", w, out["effective"], self.grad[part])
            np.add.at(force, self.dofs[part], local.reshape(len(local), -1))
            # rounding of the stress: 2G times the size of the logarithms that are subtracted in eps_e
            h = out["f"] - _EYE
            size = (np.abs(np.log1p(np.linalg.eigvalsh(h + _t(h) + _t(h) @ h))).sum(-1) / 2
                    + np.abs(np.log1p(np.linalg.eigvalsh(state.plastic_deviation[part]))).sum(-1) / 2)
            mag = 2 * self.shear[part, None] * size
            rough = np.abs(np.einsum("tq,tq,tqaj->taj", w, mag, np.abs(self.grad[part])))
            np.add.at(scale, self.dofs[part], np.repeat(rough.sum(-1), 3, axis=1))
            if tangent:
                weighted = self.grad[part] * w[:, :, None, None]
                if out["block"]:
                    k = np.einsum("traJ,trsiJmN,tsbN->taibm", weighted, out["hessian"], self.grad[part],
                                  optimize=True)
                else:
                    left = np.einsum("tqaj,tqijmN->tqaimN", weighted, out["hessian"], optimize=True)
                    k = np.einsum("tqaimN,tqbN->taibm", left, self.grad[part], optimize=True)
                data.append(k.reshape(len(k), -1))
        new_state = _FiniteState(np.concatenate(cps), np.concatenate(eps))
        self.rounding_scale = float(np.linalg.norm(scale))
        if not tangent:
            return force, new_state, active_count
        matrix = sparse.coo_matrix((np.concatenate(data).ravel(), (self.rows.ravel(), self.cols.ravel())),
                                   shape=(self.size, self.size)).tocsr()
        return force, new_state, active_count, matrix

    def plastic_rounding_scale(self, state):
        """Norm of the absolutely assembled force of 2G |1/2 ln Cp^-1|, the rounding at a stress-free plastic state."""
        force = np.zeros(self.size)
        for part in self._parts():
            size = np.abs(np.log1p(np.linalg.eigvalsh(state.plastic_deviation[part]))).sum(-1) / 2
            mag = 2 * self.shear[part, None] * size
            rough = np.einsum("tq,tq,tqaj->ta", self._point_weights(part), mag, np.abs(self.grad[part]))
            np.add.at(force, self.dofs[part], np.repeat(rough, 3, axis=1))
        return float(np.linalg.norm(force))

    def mean(self, values, part=slice(None)):
        """Element means (t, ...) of point values (t, Q, ...): equal weights, or |det J| on curved elements."""
        w = self._point_weights(part) if self.curved else np.broadcast_to(self.weights, values.shape[:2])
        return np.einsum("tq,tq...->t...", w / w.sum(axis=1, keepdims=True), values)

    def jacobians(self, u):
        """Element means (T,) of det F at a displacement (the ``jacobian`` of a result at its state)."""
        return np.concatenate([self.mean(1 + _jacobian_excess(self.displacement_gradient(u, part)), part)
                               for part in self._parts()])

    def strain_variation(self, u, elements):
        """How much of the Green strain of ``elements`` varies inside them: sqrt(sum w |E - mean E|^2 / sum w |E|^2). About
        0.9, 0.4 and 0.27 for bending with one, two and three elements across the thickness; below 0.1 in tension."""
        varying = total = 0.0
        for start in range(0, len(elements), _CHUNK):
            part = elements[start:start + _CHUNK]
            h = self.displacement_gradient(u, part)
            strain = (h + np.swapaxes(h, -1, -2) + np.swapaxes(h, -1, -2) @ h) / 2
            weight = self._point_weights(part)
            mean = np.einsum("tq,tqij->tij", weight, strain) / weight.sum(axis=1)[:, None, None]
            varying += np.einsum("tq,tqij->", weight, (strain - mean[:, None]) ** 2)
            total += np.einsum("tq,tqij->", weight, strain ** 2)
        return np.sqrt(varying / total) if total > 0 else 0.0

    def fields(self, u, state):
        """Per-element means of the fields of the result (at the converged state, a fixed point of the update)."""
        names = ("f", "jac", "piola", "tau", "cauchy", "b", "cp", "ep")
        out = {name: [] for name in names}
        for part in self._parts():
            r = self._update(u, state, part, tangent=False)
            values = dict(f=r["f"], jac=r["jac"], piola=r["piola_bar"], tau=r["tau"],
                          cauchy=r["tau"] / r["jbar"][..., None, None], b=r["b"], cp=_EYE + r["cp"], ep=r["ep"])
            for name in names:
                out[name].append(self.mean(values[name], part))
        return {name: np.concatenate(value) for name, value in out.items()}


def solve_finite_strain_j2_plasticity_3d(mesh, *, youngs_modulus, poisson_ratio, yield_stress,
                                         isotropic_hardening_modulus=None, prescribed_displacement, load_factors,
                                         body_force_density=None, traction=None, curved_faces=None,
                                         mean_dilatation=True, relative_tolerance=1e-10, iteration_limit=25):
    """Quasistatic finite-strain J2 plasticity along a load-factor path, in metres and SI units.

    mesh is a Mesh3D (linear tetrahedra) or a QuadraticMesh3D. E (Pa) and the Poisson ratio give
    the Hencky elasticity; yield_stress (Pa, > 0) and isotropic_hardening_modulus (Pa, >= 0; None is
    0, perfect plasticity) give the von Mises surface sigma_y + H ep; each is a scalar or a mapping
    from region names. The loads are dead, given in the reference configuration: the prescribed
    displacement {(node, component): m}, body_force_density (N/m^3 per reference volume, a vector or
    a callable field(points (Q, 3)) -> (Q, 3)) and traction (exterior face tag to a vector or a
    callable field(points, outward_normals) in Pa per reference area), each multiplied by the load
    factor.

    load_factors is the path after the stress-free state at factor 0, in order; it may rise, fall
    and change sign. At each factor the points are updated by the backward exponential map from the
    previous converged factor and the free displacements by Newton's method with the consistent
    tangent, the line search, halving (at most 8 in a row, STEP_CUT_LIMIT) and the acceptance rules
    of ``solve_j2_plasticity_3d`` (relative_tolerance on the free residual, iteration_limit updates).
    mean_dilatation (ten-node tetrahedra only; no effect on linear ones) uses
    F_bar = (J_bar/J)^(1/3) F at every point, J_bar the element's ratio of current to reference
    volume, which removes the volumetric locking of isochoric plastic flow; False uses F. Linear
    tetrahedra lock in that flow. curved_faces maps exterior face tags of a QuadraticMesh3D to
    spheres as in ``solve_j2_plasticity_3d``. An element that inverts (det F <= 0) is refused
    (ValueError) and its increment halved. Each disconnected part must have its six rigid modes held.
    JAX and PyTorch values are refused (TypeError).
    """
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("yield_stress", yield_stress), ("isotropic_hardening_modulus", isotropic_hardening_modulus),
                        ("prescribed_displacement", prescribed_displacement), ("load_factors", load_factors),
                        ("body_force_density", body_force_density), ("traction", traction),
                        ("curved_faces", curved_faces), ("mean_dilatation", mean_dilatation),
                        ("relative_tolerance", relative_tolerance), ("iteration_limit", iteration_limit)):
        refuse_text(name, value)
        if not callable(value):
            refuse_live(value, name)
    if not isinstance(mean_dilatation, (bool, np.bool_)):
        raise ValueError("mean_dilatation must be True or False")
    body = _FiniteBody(mesh, youngs_modulus, poisson_ratio, yield_stress,
                       0.0 if isotropic_hardening_modulus is None else isotropic_hardening_modulus,
                       body_force_density, traction, curved_faces, mean_dilatation)
    fixed_map = _elasticity3d.constrained_dofs(mesh, prescribed_displacement)
    fixed = np.array(sorted(fixed_map), dtype=int)
    values = np.array([fixed_map[d] for d in fixed], dtype=float)
    targets = factor_path(load_factors)
    rtol = relative_tolerance
    if isinstance(rtol, (bool, np.bool_)) or not isinstance(rtol, (int, float, np.integer, np.floating)) \
            or not np.isfinite(rtol) or rtol <= 0:
        raise ValueError("relative_tolerance must be a positive finite number")
    newton = Newton(body, fixed, values, float(rtol), positive_integer(iteration_limit, "iteration_limit", minimum=1))
    u = np.zeros(body.size)
    state = body.initial_state()
    s_done = 0.0
    factors, displacements, plastic, reactions, residuals, jacobians = [], [], [], [], [], []
    for target in targets:
        cuts = 0
        while s_done != target:
            s = target if cuts == 0 else s_done + (target - s_done) / 2 ** cuts
            try:
                new, history = newton.step(u, state, s_done, s)
            except ValueError as error:
                if "inverted" not in str(error) and "positive definite" not in str(error):
                    raise
                new, history = None, []
            if new is None:
                cuts += 1
                if cuts > STEP_CUT_LIMIT:
                    path = None if not factors else _result(body, fixed, u, state, s_done, factors, displacements,
                                                            plastic, reactions, residuals, jacobians)
                    raise FiniteStrainPlasticityConvergenceError(
                        f"no convergence from load factor {s_done:.6g} towards {target:.6g}",
                        load_factor=s_done, displacement=u.reshape(-1, 3).copy(), residual_history=tuple(history),
                        result=path)
                continue
            (u, state), s_done, cuts = new, s, 0
            force, _, _ = body.internal(u, state)
            reaction = np.zeros(body.size)
            reaction[fixed] = (force - s * body.applied)[fixed]
            factors.append(s)
            displacements.append(u.reshape(-1, 3).copy())
            plastic.append(body.mean(state.equivalent))
            reactions.append(reaction.reshape(-1, 3))
            residuals.append(tuple(history))
            jacobians.append(body.jacobians(u))
    _warn_soft_bending(body, mesh, u, prescribed_displacement)
    return _result(body, fixed, u, state, s_done, factors, displacements, plastic, reactions, residuals, jacobians)


def _warn_soft_bending(body, mesh, u, prescribed_displacement):
    """``SoftBendingWarning``, once a solve: mean dilatation, too few elements across a solid, and bending."""
    if not body.mean_dilatation:
        return
    worst = None
    for mine, across, axis, thickness, _ in tetrahedra_across(mesh, prescribed_displacement=prescribed_displacement):
        if across < SOFT_ACROSS * (1 - 1e-9) and (worst is None or across < worst[0]) \
                and body.strain_variation(u, mine) >= SOFT_BENDING:
            worst = across, axis, thickness
    if worst is None:
        return
    across, axis, thickness = worst
    warnings.warn(
        f"the solid bends with {across:.2g} elements across its thickness of {thickness:.3g} m along {'xyz'[axis]}, and the "
        "mean dilatation is too soft there: an elastic cantilever deflected up to 72 % too much with one element across, "
        f"8 % with two and 4 % with three. Use at least {SOFT_ACROSS} across the thickness, or mean_dilatation=False where "
        "little of the solid yields", SoftBendingWarning, stacklevel=3)


def _result(body, fixed, u, state, s_done, factors, displacements, plastic, reactions, residuals, jacobians):
    """The result of the converged path: the state at s_done and the histories of every converged factor."""
    force, _, _ = body.internal(u, state)
    residual = force - s_done * body.applied
    reaction = np.zeros(body.size)
    reaction[fixed] = residual[fixed]
    fields = body.fields(u, state)
    cauchy = fields["cauchy"]
    deviator = cauchy - np.trace(cauchy, axis1=1, axis2=2)[:, None, None] / 3 * _EYE
    return FiniteStrainJ2Plasticity3DResult(
        displacement=u.reshape(-1, 3), deformation_gradient=fields["f"], jacobian=fields["jac"],
        first_piola_kirchhoff_stress=fields["piola"], kirchhoff_stress=fields["tau"], cauchy_stress=cauchy,
        von_mises_stress=np.sqrt(1.5 * np.einsum("tij,tij->t", deviator, deviator)),
        equivalent_plastic_strain=fields["ep"], elastic_left_cauchy_green=fields["b"],
        inverse_plastic_right_cauchy_green=fields["cp"],
        point_inverse_plastic_right_cauchy_green=_EYE + state.plastic_deviation,
        point_equivalent_plastic_strain=np.array(state.equivalent),
        applied_force=body.applied.reshape(-1, 3), reaction_force=reaction.reshape(-1, 3),
        residual_force=residual.reshape(-1, 3), load_factor=np.array(factors),
        displacement_history=np.array(displacements), equivalent_plastic_strain_history=np.array(plastic),
        reaction_force_history=np.array(reactions), residual_history=tuple(residuals),
        geometry_nodes=np.array(body.geometry, dtype=float), jacobian_history=np.array(jacobians),
        stopping_correction_history=tuple(body.stopping_corrections[:len(factors)]))
