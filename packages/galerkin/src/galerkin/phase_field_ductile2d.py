# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Quasi-static brittle-ductile fracture of planar P1 bodies in plane strain: J2 plasticity with linear isotropic
hardening coupled variationally to the gradient damage of galerkin.phase_field_fracture2d.

The unknowns are the displacement u (P1), the damage d (P1) and, per triangle, the plastic strain eps_p (a
deviatoric 3D tensor; plane strain keeps its out-of-plane component and the out-of-plane stress) with its
accumulated plastic strain p. The energy per metre of depth (after Alessi, Marigo and Vidoli, Arch. Ration. Mech.
Anal. 214 (2014) 575) is

    E = int [ a(d) psi+(eps - eps_p) + psi-(eps - eps_p) + b(d) (sigma_y p + H p^2 / 2) ] dA
        + Gc / c_w int [ w(d) / l + l |grad d|^2 ] dA - W,
    a(d) = (1 - d)^2 + k,  b(d) = (1 - d)^2,

with the AT1 / AT2 densities and the "none" or "volumetric-deviatoric" split of the brittle engine (both degrade
the whole deviatoric energy). sigma_y p is the plastic dissipation, degraded with the damage: the coupling of the
model. Irreversibility: d_n >= d_(n-1) and p_n >= p_(n-1).

Per load factor: alternate minimisation, as the brittle engine (its staggered loop, schemes, stopping rule, energy
checks and warnings, shared through staggered_solve): (u, eps_p, p) at fixed d by Newton's method on the condensed
incremental energy, each triangle updated by the backward Euler radial return from the last converged step (the
degraded deviatoric stress a(d) 2 mu (dev eps - eps_p) against the degraded yield radius b(d) (sigma_y + H p), with
the consistent tangent); d at fixed (u, eps_p, p) by the brittle engine's bound-constrained QP with the driving
psi+ + sigma_y p + H p^2 / 2 in place of psi+. See docs/packages/galerkin/phase_field_ductile2d.md.
"""
from __future__ import annotations

import warnings
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp

from ._mechanics_kernels import lame as _lame
from .phase_field_fracture2d import (ENERGY_CHECK_ROUNDING, PhaseFieldBody, PhaseFieldConvergenceError,
                                     PhaseFieldFracture2DResult, energy_density, positive_scalar, solve_displacement,
                                     spd_solve, staggered_solve)
from ._public import refuse_text
from .core.checks import contains_live, one_of

__all__ = ["MODELS", "SPLITS", "LARGE_PLASTIC_STRAIN", "PhaseFieldDuctile2DResult",
           "PhaseFieldLargePlasticStrainWarning", "PhaseFieldConvergenceError", "solve_phase_field_ductile_2d"]

MODELS = ("AT1", "AT2")
#: the splits offered here; "spectral" is not: its positive part does not separate from a deviatoric eps_p
SPLITS = ("none", "volumetric-deviatoric")
#: an accumulated plastic strain above this, in a triangle outside the crack band (damage below 0.5 at its nodes),
#: warns once per run: small strain no longer holds there
LARGE_PLASTIC_STRAIN = 0.1
#: Newton iterations of one displacement half-step: a plastic step of a few yield displacements took 55 on the D5
#: plate (the brittle engine's 50 is for its piecewise quadratic energy)
NEWTON_LIMIT = 200
#: a triangle yields when its trial function is positive beyond this many machine epsilons of its size
#: (the convention of galerkin.plasticity3d)
YIELD_ROUNDING = 64
#: the band checks where the broken band has flowed (p > 0 over more than FLOWED_SHARE of the area of a piece's
#: broken triangles, mean d >= 0.9): b(d) = 0 there, so the whole deviator flows and the elastic strain the contact
#: check reads keeps little of the contact (contact share 0.006 to 0.019 on cracks pressed shut, against the limit
#: 0.01). Such a piece is judged instead by its net opening from the total strain, which plastic flow does not
#: enter, S = sum A (n.eps.n) / sum A |n.eps.n| over its broken triangles with a band normal n: pressed shut when
#: S < 0, open when S >= 0. Measured on 32 to 64 cell plates (docs/packages/galerkin/phase_field_ductile2d.md):
#: -0.50 to -1.00 on every crack pressed while loaded, +0.55 to +1.00 on every crack opened or unloaded from opening
FLOWED_SHARE = 0.5
#: a piece is read by its net opening only when its damage varies across it: |grad d| l reaches this somewhere
#: (0.9 to 1.7 on the held bands measured; a uniform damage field, as in a homogeneous bar, has no band and no normal)
BAND_GRADIENT = 0.1
_EPS = np.finfo(float).eps
_ROOT_2_3 = np.sqrt(2.0 / 3.0)
_VOL = np.array([[1.0, 1.0, 0.0], [1.0, 1.0, 0.0], [0.0, 0.0, 0.0]])
_DEV = np.array([[2 / 3, -1 / 3, 0.0], [-1 / 3, 2 / 3, 0.0], [0.0, 0.0, 0.5]])


class PhaseFieldLargePlasticStrainWarning(UserWarning):
    """The accumulated plastic strain passed LARGE_PLASTIC_STRAIN outside the crack band: small strain no longer
    holds there."""


@dataclass(frozen=True)
class PhaseFieldDuctile2DResult(PhaseFieldFracture2DResult):
    """The fields of ``PhaseFieldFracture2DResult`` (stress: the in-plane degraded stress of the elastic strain) and
    the plastic state (K steps, T triangles; per metre of depth).

    plastic_strain (T, 3, 3): the last step's plastic strain (deviatoric; its zz entry is the out-of-plane plastic
    strain; xz = yz = 0). out_of_plane_stress (T,) and out_of_plane_stress_history (K, T): sigma_zz (plane strain). accumulated_plastic_strain
    (T,) and accumulated_plastic_strain_history (K, T): p. plastic_energy_per_depth (K,): int b(d) (sigma_y p +
    H p^2 / 2) dA, the plastic term of E (J/m). plastic_dissipation_per_depth (K,): each step's int b(d) sigma_y
    (p_n - p_(n-1)) dA at the step's damage (J/m). strain_energy_per_depth is the elastic energy alone.
    """
    UNITS = MappingProxyType({
        **PhaseFieldFracture2DResult.UNITS, "plastic_strain": "1", "out_of_plane_stress": "Pa",
        "out_of_plane_stress_history": "Pa",
        "accumulated_plastic_strain": "1", "accumulated_plastic_strain_history": "1",
        "plastic_energy_per_depth": "J/m", "plastic_dissipation_per_depth": "J/m"})

    plastic_strain: np.ndarray = None
    out_of_plane_stress: np.ndarray = None
    out_of_plane_stress_history: np.ndarray = None
    accumulated_plastic_strain: np.ndarray = None
    accumulated_plastic_strain_history: np.ndarray = None
    plastic_energy_per_depth: np.ndarray = None
    plastic_dissipation_per_depth: np.ndarray = None


# ----------------------------------------------------------------------------- the law (small, for the tests)

def _plastic_degradation(d_nodes):
    """b(d) per triangle: the element mean of (1 - d)^2 (exact for P1 d), the degradation without k."""
    a = 1.0 - d_nodes
    return (np.sum(a * a, axis=1) + a.sum(axis=1) ** 2) / 12.0


def _trial_deviator(strain):
    """The 3D deviator (T, 4) [xx, yy, zz, xy] (tensor shear) of the plane-strain total strain [exx, eyy, gamma]."""
    tr = strain[:, 0] + strain[:, 1]
    return np.column_stack([strain[:, 0] - tr / 3, strain[:, 1] - tr / 3, -tr / 3, strain[:, 2] / 2])


def _yield_radius(g, b, yield_stress, hardening, p):
    """The radius of the degraded yield surface in |s| (the deviatoric stress norm): sqrt(2/3) b (sigma_y + H p)."""
    return _ROOT_2_3 * b * (yield_stress + hardening * p)


def _flow_increment(f, denominator, active):
    """The plastic multiplier: f / denominator where the triangle yields, else 0 (so p never decreases)."""
    return np.where(active, f / np.where(active, denominator, 1.0), 0.0)


def _out_of_plane_strain(eps_p):
    """The out-of-plane elastic strain of plane strain (eps_zz = 0): -eps_p_zz."""
    return -eps_p[:, 2]


def _plastic_density(yield_stress, hardening, p):
    """sigma_y p + H p^2 / 2 per triangle: what b(d) multiplies in E."""
    return yield_stress * p + 0.5 * hardening * p * p


def _damage_plastic_density(yield_stress, hardening, p):
    """The plastic part of the damage driving (b'(d) times it in dE/dd)."""
    return yield_stress * p + 0.5 * hardening * p * p


def _norm(t):
    """|t| of (T, 4) [xx, yy, zz, xy] symmetric tensors (xz = yz = 0)."""
    return np.sqrt(t[:, 0] ** 2 + t[:, 1] ** 2 + t[:, 2] ** 2 + 2 * t[:, 3] ** 2)


def return_map(strain, eps_p, p, g, b, *, shear, yield_stress, hardening):
    """Backward Euler radial return of every triangle from its converged state (eps_p (T, 4), p (T,)) at the total
    strain (T, 3) and the degradations g = a(d), b = b(d): (eps_p, p, active, dgamma, n (T, 4), trial norm)."""
    xi = _trial_deviator(strain) - eps_p
    s_trial = (2 * shear * g)[:, None] * xi
    norm = _norm(s_trial)
    if yield_stress is None:
        active = np.zeros(len(p), dtype=bool)
        return eps_p, p, active, np.zeros(len(p)), np.zeros_like(xi), norm
    f = norm - _yield_radius(g, b, yield_stress, hardening, p)
    active = f > YIELD_ROUNDING * _EPS * np.maximum(norm, _ROOT_2_3 * b * yield_stress)
    dgamma = _flow_increment(f, 2 * shear * g + 2.0 / 3.0 * b * hardening, active)
    safe = np.where(norm > 0, norm, 1.0)
    n = s_trial / safe[:, None]
    moved = dgamma != 0
    new_eps = np.where(moved[:, None], eps_p + dgamma[:, None] * n, eps_p)
    new_p = np.where(moved, p + _ROOT_2_3 * dgamma, p)
    return new_eps, new_p, active, dgamma, n, norm


# ----------------------------------------------------------------------------- the body

class _DuctileBody(PhaseFieldBody):
    """The brittle body with a plastic state per triangle; overrides the hooks of staggered_solve."""

    def __init__(self, mesh, e, nu, plane, split, gc, ell, model, k, *, yield_stress, hardening):
        super().__init__(mesh, e, nu, plane, split, gc, ell, model, k)
        self.lam, self.mu = _lame(e, nu, "strain")
        self.bulk = self.lam + 2 * self.mu / 3
        self.yield_stress, self.hardening = yield_stress, hardening
        count = len(self.t)
        self.eps_p = np.zeros((count, 4))
        self.p_acc = np.zeros(count)
        self.p_history, self.szz_history, self.plastic_energy, self.dissipation = [], [], [], []
        self.large = []          # (step, largest p outside the crack band, triangles above the limit)

    def plastic_terms(self, p):
        if self.yield_stress is None:
            return np.zeros_like(p), np.zeros_like(p)
        return (_plastic_density(self.yield_stress, self.hardening, p),
                _damage_plastic_density(self.yield_stress, self.hardening, p))

    def elastic(self, u, d, *, tangent):
        strain = self.strain(u)
        g = self.degradation(d)
        b = _plastic_degradation(d[self.t])
        eps_p, p, active, dgamma, n, norm = return_map(strain, self.eps_p, self.p_acc, g, b, shear=self.mu,
                                                       yield_stress=self.yield_stress, hardening=self.hardening)
        elastic_in_plane = strain - np.column_stack([eps_p[:, 0], eps_p[:, 1], 2 * eps_p[:, 3]])
        ezz = _out_of_plane_strain(eps_p)
        lam, mu = self.lam, self.mu
        if self.material["split"] == "none":
            psi_p, psi_m, sig_p, sig_m = energy_density(elastic_in_plane, **self.material, tangent=False)
            tr = elastic_in_plane[:, 0] + elastic_in_plane[:, 1]
            psi_p = psi_p + (lam * tr * ezz + 0.5 * (lam + 2 * mu) * ezz * ezz)
            sig_p = sig_p + (lam * ezz)[:, None] * np.array([1.0, 1.0, 0.0])
            szz_p, szz_m = lam * tr + (lam + 2 * mu) * ezz, np.zeros(len(g))
        else:   # volumetric-deviatoric: the trace of the elastic strain is that of the total strain (eps_p deviatoric)
            kb = self.bulk
            tr = strain[:, 0] + strain[:, 1]
            tp, tm = np.maximum(tr, 0.0), np.minimum(tr, 0.0)
            dxx, dyy = (strain[:, 0] - tr / 3) - eps_p[:, 0], (strain[:, 1] - tr / 3) - eps_p[:, 1]
            dzz, exy = -tr / 3 + ezz, strain[:, 2] / 2 - eps_p[:, 3]
            dev2 = dxx ** 2 + dyy ** 2 + dzz ** 2 + 2 * exy ** 2
            psi_p = kb / 2 * tp ** 2 + mu * dev2
            psi_m = kb / 2 * tm ** 2
            sig_p = kb * tp[:, None] * np.array([1.0, 1.0, 0.0]) + 2 * mu * np.column_stack([dxx, dyy, exy])
            sig_m = kb * tm[:, None] * np.array([1.0, 1.0, 0.0])
            szz_p, szz_m = kb * tp + 2 * mu * dzz, kb * tm
        plastic, driving = self.plastic_terms(p)
        strain_energy = float(self.area @ (g * psi_p + psi_m))
        plastic_energy = float(self.area @ (b * plastic))
        sig = g[:, None] * sig_p + sig_m
        force = np.zeros(self.size)
        np.add.at(force, self.dofs, self.area[:, None] * np.matmul(sig[:, None, :], self.b)[:, 0, :])
        result = dict(energy=strain_energy + plastic_energy, strain_energy=strain_energy,
                      plastic_energy=plastic_energy, force=force, psi_p=psi_p, psi_m=psi_m, stress=sig,
                      szz=g * szz_p + szz_m, eps_p=eps_p, p=p, plastic=plastic, plastic_driving=driving, b=b,
                      damage=d, scale=np.zeros(self.size))
        strain_bound = np.einsum("tij,tj->ti", np.abs(self.b), np.abs(u[self.dofs]))
        plastic_bound = 2 * mu * np.abs(eps_p).sum(axis=1)
        bounds = (np.abs(sig_p) + np.abs(sig_m) + self.modulus_bound * strain_bound.sum(axis=1)[:, None]
                  + plastic_bound[:, None])[:, None, :]
        np.add.at(result["scale"], self.dofs, self.area[:, None] * np.abs(np.matmul(bounds, self.b)[:, 0, :]))
        if tangent:
            if self.material["split"] == "none":
                if self._k0 is None:
                    c0 = energy_density(np.zeros((1, 3)), **self.material)[4]
                    self._k0 = (self.area[:, None, None] * np.matmul(self.bt, np.matmul(c0, self.b))).reshape(len(g), -1)
                data = g[:, None] * self._k0
            else:
                hp = (tr > 0).astype(float)
                cdev = 2 * mu * _DEV
                c = g[:, None, None] * (kb * hp[:, None, None] * _VOL + cdev) + kb * (1 - hp)[:, None, None] * _VOL
                data = (self.area[:, None, None] * np.matmul(self.bt, np.matmul(c, self.b))).reshape(len(g), -1)
            if np.any(active):
                data = data.copy()
                ga, ba = g[active], b[active]
                shear = mu * ga
                theta = 1 - 2 * shear * dgamma[active] / norm[active]
                thetabar = 1 / (1 + ba * self.hardening / (3 * shear)) - (1 - theta)
                v = n[active][:, [0, 1, 3]]
                delta = (-(2 * shear * (1 - theta))[:, None, None] * _DEV
                         - (2 * shear * thetabar)[:, None, None] * np.einsum("ti,tj->tij", v, v))
                ba_, bta = self.b[active], self.bt[active]
                data[active] += (self.area[active, None, None] * np.matmul(bta, np.matmul(delta, ba_))).reshape(
                    int(active.sum()), -1)
            result["matrix"] = sp.csr_matrix((data.ravel(), (self.urows, self.ucols)), shape=(self.size,) * 2)
        return result

    # hooks of staggered_solve
    def solve_displacement(self, u, d, s, load, fixed, values, rtol):
        """The brittle engine's Newton solve, from a predictor when the prescribed values changed and moving them
        alone would yield a triangle: the free displacements follow the boundary increment through the tangent at
        the start (as galerkin.plasticity3d), so the first iterate does not put the increment into one row of
        triangles (whose return map would then flow far from the solution)."""
        target = s * values
        if self.yield_stress is not None and np.any(u[fixed] != target):
            trial = u.copy()
            trial[fixed] = target
            jumped = return_map(self.strain(trial), self.eps_p, self.p_acc, self.degradation(d),
                                _plastic_degradation(d[self.t]), shear=self.mu, yield_stress=self.yield_stress,
                                hardening=self.hardening)[2]
            if jumped.any():
                start = self.elastic(u, d, tangent=True)
                free = np.setdiff1d(np.arange(self.size), fixed)
                delta = target - u[fixed]
                matrix = start["matrix"]
                rhs = -((start["force"] - s * load)[free] + matrix[free][:, fixed] @ delta)
                try:
                    step = spd_solve(matrix[free][:, free], rhs)
                except RuntimeError:
                    step = None
                if step is not None and np.all(np.isfinite(step)):
                    u = trial
                    u[free] += step
        return solve_displacement(self, u, d, s, load, fixed, values, rtol, limit=NEWTON_LIMIT)

    def driving(self, state):
        return state["psi_p"] + state["plastic_driving"]

    def energy_at(self, state, d):
        return (float(self.area @ (self.degradation(d) * state["psi_p"] + state["psi_m"]))
                + float(self.area @ (_plastic_degradation(d[self.t]) * state["plastic"])))

    def strain_energy(self, state):
        return state["strain_energy"]

    def rounding(self, state, d, work_term):
        plastic = float(self.area @ (_plastic_degradation(np.abs(d)[self.t]) * np.abs(state["plastic"])))
        return super().rounding(state, d, work_term) + ENERGY_CHECK_ROUNDING * _EPS * plastic

    def elastic_strain(self, u, state):
        """For the band checks of the brittle engine, which read a plane-strain strain: the in-plane elastic strain
        (total minus plastic) shifted by a (1, 1, 0) with 2 (lam + mu) a = lam eps_zz^e, so that the plane-strain law
        gives the in-plane stresses of the 3D elastic state (eps_zz^e = -eps_p_zz)."""
        eps_p = state["eps_p"]
        shift = self.lam * _out_of_plane_strain(eps_p) / (2 * (self.lam + self.mu))
        return (self.strain(u) - np.column_stack([eps_p[:, 0], eps_p[:, 1], 2 * eps_p[:, 3]])
                + shift[:, None] * np.array([1.0, 1.0, 0.0]))

    def adopt(self, other):
        """The band-locking reference starts from the accepted plastic state of the body it is compared with."""
        self.eps_p, self.p_acc = other.eps_p, other.p_acc

    offers_spectral = False

    def pressed_piece(self, d, u, state, triangles, normal, framed):
        """A piece whose broken triangles have flowed (p > 0 over more than FLOWED_SHARE of their area): (S, S < 0),
        S the net opening sum A (n.eps.n) / sum A |n.eps.n| of the total strain over those with a band normal (the
        total strain is kinematic: the plastic flow that empties the elastic strain does not enter it). None
        otherwise (no plasticity, not flowed, no band: no normal or |grad d| l below BAND_GRADIENT everywhere, or no
        strain): the contact share decides."""
        if self.yield_stress is None:
            return None
        area = self.area[triangles]
        if float(area @ (state["p"][triangles] > 0)) <= FLOWED_SHARE * float(area.sum()):
            return None
        grad = np.einsum("tid,ti->td", self.grad[triangles], d[self.t[triangles]])
        if not framed.any() or float(np.hypot(grad[:, 0], grad[:, 1]).max()) * self.ell < BAND_GRADIENT:
            return None
        t = triangles[framed]
        n = normal[framed]
        e = np.einsum("tij,tj->ti", self.b[t], u[self.dofs[t]])
        opening = e[:, 0] * n[:, 0] ** 2 + e[:, 1] * n[:, 1] ** 2 + e[:, 2] * n[:, 0] * n[:, 1]
        size = float(self.area[t] @ np.abs(opening))
        if size <= 0:
            return None
        net = float(self.area[t] @ opening) / size
        return net, net < 0

    def commit(self, state):
        grown = state["p"] - self.p_acc
        self.dissipation.append(float(self.area @ (state["b"] * (0.0 if self.yield_stress is None
                                                                   else self.yield_stress) * grown)))
        self.eps_p, self.p_acc = state["eps_p"], state["p"]
        self.p_history.append(self.p_acc.copy())
        self.szz_history.append(state["szz"].copy())
        self.plastic_energy.append(state["plastic_energy"])
        outside = (state["damage"][self.t] < 0.5).all(axis=1)
        largest = float(self.p_acc[outside].max()) if outside.any() else 0.0
        if largest > LARGE_PLASTIC_STRAIN:
            self.large.append((len(self.p_history) - 1, largest, int(np.count_nonzero(self.p_acc[outside]
                                                                                     > LARGE_PLASTIC_STRAIN))))


def solve_phase_field_ductile_2d(mesh, *, youngs_modulus, poisson_ratio, critical_energy_release_rate, length_scale,
                                 yield_stress, prescribed_displacement, load_factors, isotropic_hardening_modulus=None,
                                 plane="strain", model="AT2", split="none", traction=None, prescribed_damage=None,
                                 initial_damage=None, residual_stiffness=1e-6, damage_tolerance=1e-5,
                                 energy_tolerance=1e-8, staggered_iteration_limit=2000, relative_tolerance=1e-10,
                                 staggered_scheme="over-relaxed", initial_plastic_strain=None,
                                 initial_equivalent_plastic_strain=None, initial_displacement=None):
    """Quasi-static brittle-ductile phase-field fracture in plane strain; returns ``PhaseFieldDuctile2DResult``.

    The inputs of ``solve_phase_field_fracture_2d`` (the same meaning, checks, defaults, refusals and warnings) and
    yield_stress sigma_y (Pa, > 0; None: no plastic flow, the brittle engine) and isotropic_hardening_modulus H (Pa,
    >= 0). plane must be "strain": plane stress is refused (it is not in this engine). split "none" or
    "volumetric-deviatoric"; "spectral" is refused. Every triangle carries eps_p and p, updated by the radial return
    from the last converged step at every displacement solve of the staggered loop and accepted with the step. An
    accumulated plastic strain above LARGE_PLASTIC_STRAIN in a triangle with damage below 0.5 at its nodes warns
    once per run (PhaseFieldLargePlasticStrainWarning). initial_plastic_strain (T, 3, 3) and
    initial_equivalent_plastic_strain (T,), given together, start the plastic state (a run continued from an earlier
    result's plastic_strain and accumulated_plastic_strain, with initial_damage its damage); eps_p must be
    deviatoric with xz = yz = 0 and p >= 0. initial_displacement (N, 2) in m is the first iterate of the
    displacement solves (an earlier result's displacement when the run is continued); the external work still counts
    from the start of this call, from zero.
    """
    one_of(plane, ("strain", "stress"), "plane")
    if plane == "stress":
        raise ValueError("plane: plane stress is not in this engine (solve_phase_field_ductile_2d is plane strain "
                         "only: the out-of-plane strain of a plastic plane-stress state needs its own iteration); "
                         "use plane='strain'")
    one_of(model, MODELS, "model")
    if split == "spectral":
        raise ValueError("split: 'spectral' is not offered with plasticity (its positive part does not separate "
                         "from a deviatoric plastic strain in closed form); use 'none' or 'volumetric-deviatoric'")
    one_of(split, SPLITS, "split")
    if yield_stress is None:
        sy = None
    else:
        sy = positive_scalar("yield_stress", yield_stress)
    refuse_text("isotropic_hardening_modulus", isotropic_hardening_modulus)
    if contains_live(isotropic_hardening_modulus):
        raise TypeError("isotropic_hardening_modulus: NumPy numbers only (JAX/PyTorch values are not supported)")
    hardening = (0.0 if isotropic_hardening_modulus is None
                 else positive_scalar("isotropic_hardening_modulus", isotropic_hardening_modulus, allow_zero=True))
    start = _plastic_start(initial_plastic_strain, initial_equivalent_plastic_strain, mesh)
    guess = None
    if initial_displacement is not None:
        refuse_text("initial_displacement", initial_displacement)
        if contains_live(initial_displacement):
            raise TypeError("initial_displacement: NumPy numbers only (JAX/PyTorch values are not supported)")
        guess = np.asarray(initial_displacement, dtype=float)
        if guess.shape != (len(mesh.nodes), 2) or not np.all(np.isfinite(guess)):
            raise ValueError("initial_displacement: a finite (N, 2) array in m")
    made = []

    def make_body(*args):
        body = _DuctileBody(*args, yield_stress=sy, hardening=hardening)
        if start is not None:
            body.eps_p, body.p_acc = start
        made.append(body)
        return body

    try:
        body, u, d, state, history = staggered_solve(
            mesh, make_body=make_body, caller="solve_phase_field_ductile_2d", stacklevel=4,
            youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, plane=plane,
            critical_energy_release_rate=critical_energy_release_rate, length_scale=length_scale,
            prescribed_displacement=prescribed_displacement, load_factors=load_factors, model=model, split=split,
            traction=traction, prescribed_damage=prescribed_damage, initial_damage=initial_damage,
            residual_stiffness=residual_stiffness, damage_tolerance=damage_tolerance,
            energy_tolerance=energy_tolerance, staggered_iteration_limit=staggered_iteration_limit,
            relative_tolerance=relative_tolerance, staggered_scheme=staggered_scheme, initial_displacement=guess)
    finally:
        if made:
            _warn_large_plastic_strain(made[0])
    stress = np.zeros((len(mesh.triangles), 2, 2))
    stress[:, 0, 0], stress[:, 1, 1] = state["stress"][:, 0], state["stress"][:, 1]
    stress[:, 0, 1] = stress[:, 1, 0] = state["stress"][:, 2]
    eps_p = np.zeros((len(mesh.triangles), 3, 3))
    eps_p[:, 0, 0], eps_p[:, 1, 1], eps_p[:, 2, 2] = body.eps_p[:, 0], body.eps_p[:, 1], body.eps_p[:, 2]
    eps_p[:, 0, 1] = eps_p[:, 1, 0] = body.eps_p[:, 3]
    return PhaseFieldDuctile2DResult(
        displacement=u.reshape(-1, 2), damage=d, stress=stress, load_factor=np.array(history["s"]),
        displacement_history=np.array(history["u"]), damage_history=np.array(history["d"]),
        reaction_force_per_depth_history=np.array(history["r"]),
        strain_energy_per_depth=np.array(history["el"]), fracture_energy_per_depth=np.array(history["fr"]),
        external_work_per_depth=np.array(history["w"]), staggered_iterations=np.array(history["it"]),
        staggered_damage_change=np.array(history["dd"]),
        staggered_rejected_moves=np.array(history["rej"], dtype=int),
        resolution=np.array(history["res"]), plane=plane, model=model, split=split,
        staggered_scheme=staggered_scheme, plastic_strain=eps_p, out_of_plane_stress=state["szz"].copy(),
        out_of_plane_stress_history=np.array(body.szz_history),
        accumulated_plastic_strain=body.p_acc.copy(), accumulated_plastic_strain_history=np.array(body.p_history),
        plastic_energy_per_depth=np.array(body.plastic_energy),
        plastic_dissipation_per_depth=np.array(body.dissipation))


def _plastic_start(eps_p, p, mesh):
    """The checked plastic start: None, or (eps_p (T, 4) [xx, yy, zz, xy], p (T,))."""
    if eps_p is None and p is None:
        return None
    if eps_p is None or p is None:
        raise ValueError("initial_plastic_strain and initial_equivalent_plastic_strain are given together")
    for name, value in (("initial_plastic_strain", eps_p), ("initial_equivalent_plastic_strain", p)):
        refuse_text(name, value)
        if contains_live(value):
            raise TypeError(f"{name}: NumPy numbers only (JAX/PyTorch values are not supported)")
    count = len(np.asarray(mesh.triangles))
    e = np.asarray(eps_p, dtype=float)
    q = np.asarray(p, dtype=float)
    if e.shape != (count, 3, 3) or not np.all(np.isfinite(e)):
        raise ValueError(f"initial_plastic_strain: a finite (T, 3, 3) array, T = {count} triangles")
    scale = max(float(np.abs(e).max()), 1e-300)
    if (np.abs(e - np.swapaxes(e, 1, 2)).max() > 1e-12 * scale or np.abs(e[:, :2, 2]).max() > 1e-12 * scale
            or np.abs(np.trace(e, axis1=1, axis2=2)).max() > 1e-12 * scale):
        raise ValueError("initial_plastic_strain: symmetric, deviatoric (trace 0) and with xz = yz = 0 (plane strain)")
    if q.shape != (count,) or not np.all(np.isfinite(q)) or np.any(q < 0):
        raise ValueError(f"initial_equivalent_plastic_strain: (T,) finite values >= 0, T = {count} triangles")
    return np.column_stack([e[:, 0, 0], e[:, 1, 1], e[:, 2, 2], e[:, 0, 1]]), q.copy()


def _warn_large_plastic_strain(body):
    """One warning per run when a committed step left p above LARGE_PLASTIC_STRAIN outside the crack band."""
    if not body.large:
        return
    steps = [step for step, _, _ in body.large]
    step, largest, count = max(body.large, key=lambda item: item[1])
    warning = PhaseFieldLargePlasticStrainWarning(
        f"load steps {steps}: the accumulated plastic strain reached {largest:.3g} (step {step}, {count} triangle(s) "
        f"above {LARGE_PLASTIC_STRAIN:g}) outside the crack band (damage below 0.5): small strain no longer holds "
        "there; the results past that step are outside the model")
    warning.step_indices = steps
    warnings.warn(warning, stacklevel=3)
