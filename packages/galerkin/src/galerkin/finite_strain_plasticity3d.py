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
from dataclasses import dataclass, replace
from types import MappingProxyType
import warnings

import numpy as np

from . import _elasticity3d
from ._public import ResultSurface, refuse_text
from .core.checks import refuse_live
from ._finite_strain_j2 import jacobian_excess, point_update, transposed
from ._inertia import negative_eigenvalues
from ._plasticity3d_common import Body, Newton, four_point_geometry, positive_integer
from ._plasticity3d_common import load_factors as factor_path

__all__ = ["FiniteStrainJ2Plasticity3DResult", "FiniteStrainPlasticityConvergenceError", "LoadStepWarning",
           "PlasticBifurcationWarning", "SoftMeanDilatationWarning", "discarded_volume_change",
           "solve_finite_strain_j2_plasticity_3d"]

#: consecutive halvings of a load increment before FiniteStrainPlasticityConvergenceError
STEP_CUT_LIMIT = 8
#: discarded_volume_change above which the mean dilatation makes a result too soft (measured on cantilevers: 5 % and more)
SOFT_VOLUME_CHANGE = 0.06
#: rotation (rad) of a yielding point within one load step above which the step may be too large (chosen on 237 random paths; see the page)
STEP_ROTATION = float(np.radians(5))
#: the same on a path whose load increments the solver halved, where rounding decides the steps
HALVED_STEP_ROTATION = float(np.radians(2))
_GROWN = 1e-9   # growth of the equivalent plastic strain in a step below which a point does not count as yielding
#: part of the last load increment by which the path goes on for the tangent of the bifurcation check. The tangent of the last step itself is
#: too soft when the step is large: a bar with two steps showed a bifurcation that eight and 32 steps did not
FURTHER = 1e-5
_PART = 4096   # tetrahedra at a time in discarded_volume_change
_EYE = np.eye(3)


class SoftMeanDilatationWarning(UserWarning):
    """The mean dilatation makes the ten-node tetrahedra too soft on this mesh, mostly in bending (``discarded_volume_change``)."""


class LoadStepWarning(UserWarning):
    """Points that yield rotate so much within one load step that the path may have too few load factors (``STEP_ROTATION``)."""


class PlasticBifurcationWarning(RuntimeWarning):
    """The path has passed a load at which the body can take another shape, such as the tangent-modulus load of a column."""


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
    step_rotation_history (rad) is the largest rotation within the step to each factor of the points whose plastic
    strain grows in it: |skew(dF F^-1)|/sqrt(2), dF the change of F over the step and F its start.

    bifurcation_modes is the number of independent small motions of the free nodes along which the rates of force and
    displacement are opposed at the last load factor, when every point that yields goes on yielding: the negative
    eigenvalues of the tangent stiffness for a further step the same way. With 0 the path has no other shape to go to there. With
    more it has passed a load at which an imperfect body turns aside, although the computed one stays in equilibrium.
    None says that this is not known, and bifurcation_unknown says why.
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
    step_rotation_history: tuple = ()
    bifurcation_modes: int | None = None
    bifurcation_unknown: str = ""

    BASIS = "3d"
    UNITS = MappingProxyType({
        "displacement": "m", "deformation_gradient": "1", "jacobian": "1", "first_piola_kirchhoff_stress": "Pa",
        "kirchhoff_stress": "Pa", "cauchy_stress": "Pa", "von_mises_stress": "Pa", "equivalent_plastic_strain": "1",
        "elastic_left_cauchy_green": "1", "inverse_plastic_right_cauchy_green": "1",
        "point_inverse_plastic_right_cauchy_green": "1", "point_equivalent_plastic_strain": "1",
        "applied_force": "N", "reaction_force": "N", "residual_force": "N", "load_factor": "1",
        "displacement_history": "m", "equivalent_plastic_strain_history": "1", "reaction_force_history": "N",
        "residual_history": "N", "geometry_nodes": "m", "jacobian_history": "1",
        "stopping_correction_history": "1", "step_rotation_history": "rad", "bifurcation_modes": "1"})


@dataclass(frozen=True)
class _FiniteState:
    plastic_deviation: np.ndarray   # (T, Q, 3, 3) Cp^-1 - I, kept apart from I so small strains keep their digits
    equivalent: np.ndarray          # (T, Q)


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
        jac_excess = jacobian_excess(h)
        jac = 1 + jac_excess
        if not np.all(jac > 0):
            raise ValueError("an element is inverted (det F <= 0)")
        mat = (self.lame[part, None], self.shear[part, None], self.yield_stress[part, None], self.h_iso[part, None])
        dev_p, ep = state.plastic_deviation[part], state.equivalent[part]
        if not self.mean_dilatation:
            piola, tau, b_new, cp_new, ep_new, active, tang = point_update(h, dev_p, ep, *mat, tangent=tangent)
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
        piola_bar, tau, b_new, cp_new, ep_new, active, tang = point_update(hbar, dev_p, ep, *mat, tangent=tangent)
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
            size = (np.abs(np.log1p(np.linalg.eigvalsh(h + transposed(h) + transposed(h) @ h))).sum(-1) / 2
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
        return np.concatenate([self.mean(1 + jacobian_excess(self.displacement_gradient(u, part)), part)
                               for part in self._parts()])

    def step_rotation(self, u, state, new_u, new_state):
        """The largest rotation (rad) of a point whose plastic strain grows in the step from (u, state) to (new_u, new_state)."""
        largest = 0.0
        for part in self._parts():
            grown = new_state.equivalent[part] - state.equivalent[part] > _GROWN
            if grown.any():
                start = self.displacement_gradient(u, part)[grown]
                step = (self.displacement_gradient(new_u, part)[grown] - start) @ np.linalg.inv(_EYE + start)
                largest = max(largest, float(np.sum((step - transposed(step))**2, axis=(-2, -1)).max()))
        return float(np.sqrt(largest/8))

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
                                         mean_dilatation=True, relative_tolerance=1e-10, iteration_limit=25,
                                         check_bifurcation=True):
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
    A SoftMeanDilatationWarning tells that mean_dilatation is too soft on the mesh (``discarded_volume_change``), a
    LoadStepWarning that points which yield rotate by more than ``STEP_ROTATION`` within one step, or by more than
    ``HALVED_STEP_ROTATION`` where increments were halved.
    After the last converged load factor the tangent for a further step the same way is factored once, to tell whether the path has passed a
    load at which the body can take another shape (bifurcation_modes of the result, PlasticBifurcationWarning); the
    result is the same. Earlier load factors are not checked. check_bifurcation=False leaves the check out.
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
    if not isinstance(check_bifurcation, (bool, np.bool_)):
        raise ValueError("check_bifurcation must be True or False")
    body = _FiniteBody(mesh, youngs_modulus, poisson_ratio, yield_stress,
                       0.0 if isotropic_hardening_modulus is None else isotropic_hardening_modulus,
                       body_force_density, traction, curved_faces, mean_dilatation)
    fixed_map = _elasticity3d.held_dofs(mesh, prescribed_displacement)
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
    factors, displacements, plastic, reactions, residuals, jacobians, rotations = [], [], [], [], [], [], []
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
                    path = None if not factors else _judged(
                        _result(body, fixed, u, state, s_done, factors, displacements, plastic, reactions, residuals,
                                jacobians, rotations), body, newton.free, u, state, displacements, check_bifurcation)
                    stopped = FiniteStrainPlasticityConvergenceError(
                        f"no convergence from load factor {s_done:.6g} towards {target:.6g}",
                        load_factor=s_done, displacement=u.reshape(-1, 3).copy(), residual_history=tuple(history),
                        result=path)
                    try:
                        _warn_steps(rotations, factors, targets)
                        _warn_soft(body, mesh, displacements, factors)
                        if path is not None:
                            _warn_bifurcation(path)
                    except (LoadStepWarning, SoftMeanDilatationWarning, PlasticBifurcationWarning) as told:   # warnings made errors must not hide the result
                        raise stopped from told
                    raise stopped
                continue
            rotations.append(body.step_rotation(u, state, *new))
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
    _warn_steps(rotations, factors, targets)
    _warn_soft(body, mesh, displacements, factors)
    result = _judged(_result(body, fixed, u, state, s_done, factors, displacements, plastic, reactions, residuals, jacobians, rotations),
                     body, newton.free, u, state, displacements, check_bifurcation)
    _warn_bifurcation(result)
    return result


def _judged(result, body, free, u, state, displacements, check):
    modes, unknown = (_bifurcation_modes(body, free, u, state, displacements) if check else
                      (None, "check_bifurcation is False"))
    return replace(result, bifurcation_modes=modes, bifurcation_unknown=unknown)


def _warn_bifurcation(result):
    if result.bifurcation_modes:
        warnings.warn(bifurcation_text(result.bifurcation_modes), PlasticBifurcationWarning, stacklevel=3)


def _bifurcation_modes(body, free, u, state, displacements):
    """(negative eigenvalues of the free tangent for a small further step the same way, ""), or (None, why). The tangent of a step
    from ``state`` that goes nowhere would be the elastic one, which sees no plastic bifurcation."""
    before = displacements[-2].ravel() if len(displacements) > 1 else np.zeros(body.size)
    try:
        tangent = body.internal(u + FURTHER * (u - before), state, tangent=True)[3]
    except ValueError:
        return None, "the step after the last load factor inverts an element"
    return negative_eigenvalues(tangent[free][:, free].tocsc())


def bifurcation_text(count):
    motions = "1 independent small motion is" if count == 1 else f"{count} independent small motions are"
    return (f"the path has passed a load at which the body can take another shape: {motions} no longer resisted while the material goes "
            "on yielding. The computed shape is in equilibrium, but a real body, which is never perfect, can turn aside near this load: "
            "a column buckles, a sheet wrinkles, a bar necks. Displacements and reactions can then be very different. First solve with twice as many load factors: if the answer "
            "changes, the steps are too large, and this may go away with smaller ones. If it stays, give the body a "
            "small imperfection, such as a load to the side it would bend to, a hundredth of the others, and solve the path again")


def rotation_limit(factors, given):
    """The rotation above which a path that converged at ``factors`` is told, ``given`` the load factors asked for."""
    return STEP_ROTATION if set(map(float, factors)) <= set(map(float, given)) else HALVED_STEP_ROTATION


def _warn_steps(rotations, factors, targets):
    """``LoadStepWarning``, once a solve, for the converged load factor with the largest rotation."""
    k, limit = int(np.argmax(rotations)) if rotations else 0, rotation_limit(factors, targets)
    if rotations and rotations[k] > limit:
        warnings.warn(
            f"the path may have too few load factors: in the step to load factor {factors[k]:.6g} points that yield turn by "
            f"{np.degrees(rotations[k]):.2g} degrees, and above {np.degrees(limit):.0f} {'on a path with halved increments ' if limit < STEP_ROTATION else ''}displacements and forces are often several "
            "per cent off, at times far more. Solve again with twice as many load factors and compare", LoadStepWarning, stacklevel=3)


def _warn_soft(body, mesh, displacements, factors):
    """``SoftMeanDilatationWarning``, once a solve, for the worst converged load factor."""
    if not body.mean_dilatation or not displacements:
        return
    part = discarded_volume_change(mesh, displacement=np.array(displacements), nodes=body.geometry)
    k = int(np.argmax(part))
    if part[k] > SOFT_VOLUME_CHANGE:
        warnings.warn(
            f"the mean-dilatation element is too soft on this mesh: {100*part[k]:.0f} % of the strain (its square, at load factor {factors[k]:.6g}) is a "
            "volume change within elements, which it does not resist. With one element through a bending thickness deflections come out 1.2 to 2.7 "
            "times too large. Use at least 3 elements through the thickness, or mean_dilatation=False where little of the solid yields",
            SoftMeanDilatationWarning, stacklevel=3)


def _result(body, fixed, u, state, s_done, factors, displacements, plastic, reactions, residuals, jacobians, rotations):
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
        stopping_correction_history=tuple(body.stopping_corrections[:len(factors)]), step_rotation_history=tuple(rotations))


def discarded_volume_change(mesh, *, displacement, nodes=None):
    """The part (K,) of the strain that the mean dilatation leaves without stiffness, at every step of a path.

    mesh is a ``QuadraticMesh3D``, displacement (K, N, 3) m a displacement_history and nodes (N, 3) m, for curved faces, the
    geometry_nodes of the result. With e = 1/2 ln(F^T F) at the four points of an element, the part is the integral of
    (tr e - its element mean)^2 / 3 over that of e : e. It is 0 where the volume change is even within every element and about 0.2 to
    0.8 in bending with one element through the thickness. Above ``SOFT_VOLUME_CHANGE`` a result of
    ``solve_finite_strain_j2_plasticity_3d`` with mean_dilatation is too soft.
    """
    refuse_text("displacement", displacement)
    refuse_text("nodes", nodes)
    tets = np.asarray(mesh.tets, dtype=np.int64)
    place = np.asarray(mesh.nodes if nodes is None else nodes, dtype=float)
    history = np.asarray(displacement, dtype=float)
    if tets.shape[1] != 10:
        raise ValueError("mesh must be of ten-node tetrahedra: linear ones have an even volume change")
    if history.ndim != 3 or history.shape[1:] != place.shape or place.shape != np.shape(mesh.nodes):
        raise ValueError("displacement must be (K, N, 3) and nodes (N, 3), N the mesh's nodes")
    left, whole = np.zeros((2, len(history)))
    for start in range(0, len(tets), _PART):
        part = tets[start:start + _PART]
        gradient, weight = four_point_geometry(place[part])
        share = weight/weight.sum(axis=1, keepdims=True)
        for k, moved in enumerate(history):
            local = moved[part]
            h = np.einsum("tai,tqaj->tqij", local - local[:, :1], gradient)
            strain = np.log1p(np.linalg.eigvalsh(h + transposed(h) + transposed(h) @ h))/2
            volume = strain.sum(axis=-1)
            uneven = volume - np.sum(share*volume, axis=1, keepdims=True)
            left[k] += np.sum(weight*uneven**2)/3
            whole[k] += np.sum(weight*np.sum(strain**2, axis=-1))
    return np.divide(left, whole, out=np.zeros_like(left), where=whole > 0)
