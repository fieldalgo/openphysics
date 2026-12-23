# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Small-strain Chaboche cyclic plasticity of 3D solids on tetrahedra in SI units.

Isotropic linear elasticity, von Mises yielding around the sum of Armstrong-Frederick back stresses
and saturating isotropic hardening, with J the von Mises norm and p the accumulated plastic strain:

    J(s - X) = sigma_y + Q (1 - exp(-b p)),    d eps_p = 3/2 dp (s - X) / J,
    X = sum X_k,    d X_k = 2/3 C_k d eps_p - gamma_k X_k dp.

Every point is updated by backward Euler, one scalar equation in the increment of p, and the global
system by Newton's method with the consistent tangent (Chaboche, International Journal of Plasticity 5,
247-302, 1989). See docs/packages/galerkin/chaboche_plasticity3d.md.
"""
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np

from ._plasticity3d_common import EYE
from ._plasticity_models3d import (DEVIATORIC, VOLUMETRIC, YIELD_ROUNDING, ModelBody, deviator, refuse_inputs,
                                   solve_path, von_mises)
from ._public import ResultSurface
from ._tetra_materials import region_property

__all__ = ["ChabochePlasticity3DResult", "solve_chaboche_plasticity_3d"]


@dataclass(frozen=True, eq=False)
class ChabochePlasticity3DResult(ResultSurface):
    """State at the last load factor and the converged history of every load factor.

    The fields are those of ``J2Plasticity3DResult``, except back_stress (T, M, 3, 3), which holds the
    M back stresses separately; their sum over axis 1 is the centre of the yield surface.
    stopping_correction_history is that of J2Plasticity3DResult.
    """

    displacement: np.ndarray
    strain: np.ndarray
    stress: np.ndarray
    plastic_strain: np.ndarray
    back_stress: np.ndarray
    equivalent_plastic_strain: np.ndarray
    von_mises_stress: np.ndarray
    applied_force: np.ndarray
    reaction_force: np.ndarray
    residual_force: np.ndarray
    load_factor: np.ndarray
    displacement_history: np.ndarray
    equivalent_plastic_strain_history: np.ndarray
    reaction_force_history: np.ndarray
    residual_history: tuple
    geometry_nodes: np.ndarray
    load_case_names: tuple = ()
    stopping_correction_history: tuple = ()

    BASIS = "3d"
    UNITS = MappingProxyType({
        "displacement": "m", "strain": "1", "stress": "Pa", "plastic_strain": "1", "back_stress": "Pa",
        "equivalent_plastic_strain": "1", "von_mises_stress": "Pa", "applied_force": "N", "reaction_force": "N",
        "residual_force": "N", "load_factor": "1", "displacement_history": "m",
        "equivalent_plastic_strain_history": "1", "reaction_force_history": "N", "residual_history": "N",
        "geometry_nodes": "m",
        "stopping_correction_history": "1"})


def _plastic_increment(trial, back, p, shear, yield_stress, modulus, recovery, saturation, rate, active):
    """Root dp of J(trial - sum theta X) - sigma_y - R(p + dp) - (3G + sum theta C) dp, theta = 1/(1 + gamma dp).

    With every J(X_k) <= C_k / gamma_k, which the update preserves from X_k = 0, the function falls at a
    rate of at least 3G - max(-Q, 0) b, so the root is the only one in [0, value(0) / that rate];
    Newton's iteration is kept inside the shrinking bracket.
    """
    def value(dp):
        theta = 1 / (1 + recovery * dp[..., None])
        xi = trial - np.einsum("...k,...kij->...ij", theta, back)
        size = von_mises(xi)
        flow = np.exp(-rate * (p + dp))
        f = size - yield_stress - saturation * -np.expm1(-rate * (p + dp)) - (3 * shear + (theta * modulus).sum(-1)) * dp
        moved = np.einsum("...k,...kij->...ij", recovery * theta ** 2, back)
        slope = (1.5 * np.einsum("...ij,...ij->...", xi, moved) / np.where(size > 0, size, 1.0)
                 - saturation * rate * flow - 3 * shear - (modulus * theta ** 2).sum(-1))
        return f, slope, size, xi, theta, moved

    dp = np.zeros_like(p)
    f, slope, size, *_ = value(dp)
    low, high = np.zeros_like(p), np.where(active, f / (3 * shear + np.minimum(saturation, 0.0) * rate), 0.0)
    rounding = 4 * np.finfo(float).eps * (size + yield_stress)
    for _ in range(100):
        low, high = np.where(f > 0, dp, low), np.where(f > 0, high, dp)
        step = np.where(active & (np.abs(f) > rounding), dp - f / slope, dp)
        step = np.where((step >= low) & (step <= np.maximum(high, low)) | ~active, step, (low + high) / 2)
        if np.all(np.abs(step - dp) <= 2 * np.finfo(float).eps * np.abs(step)):
            break
        dp = step
        f, slope, *_ = value(dp)
    return dp, *value(dp)[1:]


class _ChabocheBody(ModelBody):
    def __init__(self, mesh, youngs_modulus, poisson_ratio, yield_stress, modulus, recovery, saturation, rate,
                 body_force_density, traction, curved_faces):
        super().__init__(mesh, youngs_modulus, poisson_ratio, yield_stress, 0.0, 0.0, body_force_density, traction,
                         curved_faces)
        linear = mesh.linear_mesh if self.order == 2 else mesh
        count = len(self.tets)

        def values(value, name, *, nonnegative=True):
            found = np.asarray(region_property(linear, value, name, positive=False), dtype=float)
            if nonnegative and np.any(found < 0):
                raise ValueError(f"{name} must be >= 0")
            return np.broadcast_to(found, (count,))

        def columns(items, name):
            if isinstance(items, (Mapping, str)) or not isinstance(items, (Sequence, np.ndarray)):
                raise ValueError(f"{name} must be a sequence with one value per back stress")
            return np.array([values(item, name) for item in items], dtype=float).reshape(len(items), count).T

        self.modulus = columns(modulus, "back_stress_modulus")
        self.recovery = columns(recovery, "back_stress_recovery")
        if self.modulus.shape != self.recovery.shape:
            raise ValueError("back_stress_modulus and back_stress_recovery need the same number of values")
        self.saturation = values(saturation, "isotropic_saturation_stress", nonnegative=False)
        self.rate = values(rate, "isotropic_saturation_rate")
        if np.any(self.yield_stress + self.saturation <= 0):
            raise ValueError("yield_stress + isotropic_saturation_stress must stay positive")
        if np.any(3 * self.shear + np.minimum(self.saturation, 0.0) * self.rate <= 0):
            raise ValueError("softening is too fast: |isotropic_saturation_stress| isotropic_saturation_rate must "
                             "stay below three times the shear modulus")

    def initial_state(self):
        shape = (len(self.tets), self.points)
        return np.zeros(shape + (3, 3)), np.zeros(shape + (self.modulus.shape[1], 3, 3)), np.zeros(shape)

    def update(self, strain, state, part, *, tangent):
        plastic, back, p = state
        g, k = self.shear[part, None], self.bulk[part, None]
        sy, q, b = self.yield_stress[part, None], self.saturation[part, None], self.rate[part, None]
        modulus, recovery = self.modulus[part, None], self.recovery[part, None]
        trace = np.trace(strain, axis1=-2, axis2=-1)
        trial = 2 * g[..., None, None] * (deviator(strain) - plastic)
        size = von_mises(trial - back.sum(axis=-3))
        radius = sy + q * -np.expm1(-b * p)
        active = size - radius > YIELD_ROUNDING * np.maximum(size, sy)
        dp, slope, size, xi, theta, moved = _plastic_increment(trial, back, p, g, sy, modulus, recovery, q, b, active)
        n = xi / np.where(size > 0, size, 1.0)[..., None, None]
        s = trial - (3 * g * dp)[..., None, None] * n
        stress = s + (k * trace)[..., None, None] * EYE
        grown = back + (modulus * dp[..., None])[..., None, None] * n[..., None, :, :]
        new = (plastic + 1.5 * dp[..., None, None] * n, theta[..., None, None] * grown, p + dp)
        if not tangent:
            return stress, new, None
        # d dp = (3G/h) n : d eps with h = -slope; n turns with d(trial) and with the recovered back stress.
        ratio = 3 * g * dp / np.where(size > 0, size, 1.0)
        across = moved - 1.5 * np.einsum("...ij,...ij->...", n, moved)[..., None, None] * n
        gain = np.where(active, 3 * g / -slope, 0.0)
        left = ((3 * ratio * g - 3 * g * gain)[..., None, None] * n - (ratio * gain)[..., None, None] * across)
        c = (k[..., None, None, None, None] * VOLUMETRIC
             + (2 * g * (1 - ratio))[..., None, None, None, None] * DEVIATORIC
             + np.einsum("...ij,...kl->...ijkl", left, n))
        return stress, new, c


def solve_chaboche_plasticity_3d(mesh, *, youngs_modulus, poisson_ratio, yield_stress, back_stress_modulus,
                                 back_stress_recovery, isotropic_saturation_stress=None, isotropic_saturation_rate=None,
                                 prescribed_displacement, load_factors, load_cases=None, body_force_density=None,
                                 traction=None, curved_faces=None, relative_tolerance=1e-10, iteration_limit=25):
    """Quasistatic small-strain Chaboche plasticity along a load-factor path, in metres and SI units.

    back_stress_modulus (C_k, Pa) and back_stress_recovery (gamma_k, dimensionless) are sequences with one
    entry per back stress, each a scalar or a mapping from region names, all >= 0. A recovery of 0 gives
    linear (Prager) hardening; empty sequences give none. isotropic_saturation_stress (Q, Pa) may be
    negative (cyclic softening) as long as yield_stress + Q > 0 and |Q| b < 3G; isotropic_saturation_rate
    is b. None is 0 for either.

    mesh, elasticity, loads, load_factors, load_cases, curved_faces, the Newton iteration and its tolerances are
    those of ``solve_j2_plasticity_3d``, which also defines PlasticityConvergenceError. The backward
    Euler update has a first-order error in the plastic strain increment: refine the load factors,
    above all for ratcheting.
    """
    refuse_inputs(youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, yield_stress=yield_stress,
                  back_stress_modulus=back_stress_modulus, back_stress_recovery=back_stress_recovery,
                  isotropic_saturation_stress=isotropic_saturation_stress,
                  isotropic_saturation_rate=isotropic_saturation_rate,
                  prescribed_displacement=prescribed_displacement, load_factors=load_factors,
                  load_cases=load_cases, body_force_density=body_force_density, traction=traction,
                  curved_faces=curved_faces, relative_tolerance=relative_tolerance, iteration_limit=iteration_limit)
    body = _ChabocheBody(mesh, youngs_modulus, poisson_ratio, yield_stress, back_stress_modulus,
                         back_stress_recovery, 0.0 if isotropic_saturation_stress is None else isotropic_saturation_stress,
                         0.0 if isotropic_saturation_rate is None else isotropic_saturation_rate,
                         body_force_density, traction, curved_faces)
    common, _, means = solve_path(body, mesh, prescribed_displacement, load_factors, load_cases,
                                  body_force_density, traction, relative_tolerance, iteration_limit)
    return ChabochePlasticity3DResult(back_stress=means[1], **common)
