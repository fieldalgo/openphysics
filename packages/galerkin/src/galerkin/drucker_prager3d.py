# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Small-strain Drucker-Prager plasticity of soils, rock and concrete on tetrahedra in SI units.

Isotropic linear elasticity, a cone in the mean stress p (tension positive), a flow potential with its own
dilation angle and linear hardening of the cohesion:

    sqrt(J2) + eta p = xi (c + H kappa),    d eps_p = d lambda (s / (2 sqrt(J2)) + etabar/3 I),
    d kappa = xi d lambda.

eta, xi and etabar match the Mohr-Coulomb surface of the friction and dilation angles. The backward Euler
return goes to the cone or, past its tip, to the apex, both in closed form (de Souza Neto, Peric and Owen,
Computational Methods for Plasticity, 2008, chapter 8). See docs/packages/galerkin/drucker_prager3d.md.
"""
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np

from ._plasticity3d_common import EYE
from ._plasticity_models3d import (DEVIATORIC, VOLUMETRIC, YIELD_ROUNDING, ModelBody, deviator, refuse_inputs,
                                   solve_path)
from ._public import ResultSurface
from ._tetra_materials import region_property

__all__ = ["DruckerPrager3DResult", "solve_drucker_prager_3d"]

_CONES = ("compression", "tension", "plane_strain")


@dataclass(frozen=True, eq=False)
class DruckerPrager3DResult(ResultSurface):
    """State at the last load factor and the converged history of every load factor.

    The fields are those of ``J2Plasticity3DResult`` without the back stress. plastic_strain includes
    the plastic volume strain, equivalent_plastic_strain accumulates sqrt(2/3 d eps_p : d eps_p),
    cohesion is the current c + H kappa and apex_points (T,) counts the integration points of each
    element whose last return went to the apex.
    stopping_correction_history is that of J2Plasticity3DResult.
    """

    displacement: np.ndarray
    strain: np.ndarray
    stress: np.ndarray
    plastic_strain: np.ndarray
    cohesion: np.ndarray
    apex_points: np.ndarray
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
        "displacement": "m", "strain": "1", "stress": "Pa", "plastic_strain": "1", "cohesion": "Pa",
        "equivalent_plastic_strain": "1", "von_mises_stress": "Pa", "applied_force": "N", "reaction_force": "N",
        "residual_force": "N", "load_factor": "1", "displacement_history": "m",
        "equivalent_plastic_strain_history": "1", "reaction_force_history": "N", "residual_history": "N",
        "geometry_nodes": "m",
        "stopping_correction_history": "1"})


def _cone_constants(friction, dilation, cone):
    """(eta, xi, etabar) of the Mohr-Coulomb match."""
    if cone == "plane_strain":
        root = np.sqrt(9 + 12 * np.tan(friction) ** 2)
        return (3 * np.tan(friction) / root, 3 / root,
                3 * np.tan(dilation) / np.sqrt(9 + 12 * np.tan(dilation) ** 2))
    sign = -1 if cone == "compression" else 1

    def scale(angle):
        return 6 / (np.sqrt(3) * (3 + sign * np.sin(angle)))
    return (scale(friction) * np.sin(friction), scale(friction) * np.cos(friction),
            scale(dilation) * np.sin(dilation))


class _DruckerPragerBody(ModelBody):
    def __init__(self, mesh, youngs_modulus, poisson_ratio, friction_angle, dilation_angle, cohesion, hardening,
                 cone, body_force_density, traction, curved_faces):
        # The shared body asks for a von Mises yield stress; this model never reads it.
        super().__init__(mesh, youngs_modulus, poisson_ratio, 1.0, 0.0, 0.0, body_force_density, traction,
                         curved_faces)
        linear = mesh.linear_mesh if self.order == 2 else mesh

        def values(value, name, *, positive):
            found = np.asarray(region_property(linear, value, name, positive=positive), dtype=float)
            if np.any(found < 0):
                raise ValueError(f"{name} must be >= 0")
            return np.broadcast_to(found, (len(self.tets),))
        friction = values(friction_angle, "friction_angle", positive=True)
        dilation = values(dilation_angle, "dilation_angle", positive=False)
        self.cohesion = values(cohesion, "cohesion", positive=True)
        self.hardening = values(hardening, "cohesion_hardening_modulus", positive=False)
        if np.any(friction >= np.pi / 2):
            raise ValueError("friction_angle must lie between 0 and pi/2 (radians)")
        if np.any(dilation > friction):
            raise ValueError("dilation_angle must not exceed friction_angle")
        if np.any((dilation == 0) & (self.hardening > 0)):
            raise ValueError("cohesion hardening needs a dilation_angle > 0: the apex return is undefined without it")
        if not isinstance(cone, str) or cone not in _CONES:
            raise ValueError(f"cone must be one of {', '.join(map(repr, _CONES))}")
        self.eta, self.xi, self.etabar = _cone_constants(friction, dilation, cone)

    def initial_state(self):
        shape = (len(self.tets), self.points)
        # plastic strain, kappa, last return at the apex, equivalent plastic strain
        return np.zeros(shape + (3, 3)), np.zeros(shape), np.zeros(shape), np.zeros(shape)

    def update(self, strain, state, part, *, tangent):
        plastic, kappa, at_apex, equivalent = state
        g, k = self.shear[part, None], self.bulk[part, None]
        eta, xi, etabar = self.eta[part, None], self.xi[part, None], self.etabar[part, None]
        c0, hardening = self.cohesion[part, None], self.hardening[part, None]
        elastic = strain - plastic
        p = k * np.trace(elastic, axis1=-2, axis2=-1)
        s = 2 * g[..., None, None] * deviator(elastic)
        size = np.sqrt(0.5 * np.einsum("...ij,...ij->...", s, s))
        strength = xi * (c0 + hardening * kappa)
        f = size + eta * p - strength
        active = f > YIELD_ROUNDING * np.maximum(np.maximum(size, eta * np.abs(p)), xi * c0)
        stiffness = g + k * eta * etabar + xi ** 2 * hardening
        dlambda = np.where(active, f / stiffness, 0.0)
        apex = active & (size - g * dlambda < 0)
        cone = active & ~apex
        dlambda = np.where(cone, dlambda, 0.0)
        safe = np.where(size > 0, size, 1.0)
        n = s / (2 * safe)[..., None, None]
        # Apex: the deviator vanishes and the plastic volume strain dv closes p = xi/eta (c + H kappa).
        growth = np.where(etabar > 0, xi / np.where(etabar > 0, etabar, 1.0), 0.0)      # d kappa / d eps_p,v
        slope = k + hardening * growth * xi / eta
        dv = np.where(apex, (p - strength / eta) / slope, 0.0)
        ratio = g * dlambda / safe
        s_new = np.where(apex, 0.0, 1 - ratio)[..., None, None] * s
        stress = s_new + (p - k * etabar * dlambda - k * dv)[..., None, None] * EYE
        flow = (np.where(apex, size / g, dlambda)[..., None, None] * n
                + ((etabar * dlambda + dv) / 3)[..., None, None] * EYE)
        new = (plastic + flow, kappa + xi * dlambda + growth * dv, np.where(active, apex, at_apex).astype(float),
               equivalent + np.sqrt(2 / 3 * np.einsum("...ij,...ij->...", flow, flow)))
        if not tangent:
            return stress, new, None

        def wide(a):
            return a[..., None, None, None, None]
        left = (2 * g)[..., None, None] * n + (k * etabar)[..., None, None] * EYE
        right = (2 * g)[..., None, None] * n + (k * eta)[..., None, None] * EYE
        c = (wide(np.where(apex, k - k * k / slope, k)) * VOLUMETRIC
             + wide(np.where(apex, 0.0, 2 * g * (1 - ratio))) * DEVIATORIC
             + wide(4 * g * ratio) * np.einsum("...ij,...kl->...ijkl", n, n)
             - wide(np.where(cone, 1 / stiffness, 0.0)) * np.einsum("...ij,...kl->...ijkl", left, right))
        return stress, new, c


def solve_drucker_prager_3d(mesh, *, youngs_modulus, poisson_ratio, friction_angle, dilation_angle, cohesion,
                            cohesion_hardening_modulus=None, cone="compression", prescribed_displacement,
                            load_factors, load_cases=None, body_force_density=None, traction=None,
                            curved_faces=None, relative_tolerance=1e-10, iteration_limit=25):
    """Quasistatic small-strain Drucker-Prager plasticity along a load-factor path, in metres and SI units.

    friction_angle and dilation_angle are in radians, 0 < friction_angle < pi/2 and
    0 <= dilation_angle <= friction_angle; cohesion (Pa) is positive and cohesion_hardening_modulus (Pa) is
    >= 0 (None is 0). Each is a scalar or a mapping from region names. cone names the Mohr-Coulomb states the cone
    matches: "compression" (triaxial compression, the outer cone), "tension" (triaxial extension) or
    "plane_strain" (exact at collapse when both angles are equal). Stress is positive in tension.

    With dilation_angle 0 the flow has no volume change and cannot reach the apex. A point past it is
    then cut to the apex stress, a tension cut-off; hardening is refused in that case.

    mesh, elasticity, loads, load_factors, load_cases, curved_faces, the Newton iteration and its tolerances are
    those of ``solve_j2_plasticity_3d``, which also defines PlasticityConvergenceError. The
    initial state is free of stress.
    """
    refuse_inputs(youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, friction_angle=friction_angle,
                  dilation_angle=dilation_angle, cohesion=cohesion,
                  cohesion_hardening_modulus=cohesion_hardening_modulus,
                  prescribed_displacement=prescribed_displacement, load_factors=load_factors,
                  load_cases=load_cases, body_force_density=body_force_density, traction=traction,
                  curved_faces=curved_faces, relative_tolerance=relative_tolerance, iteration_limit=iteration_limit)
    body = _DruckerPragerBody(mesh, youngs_modulus, poisson_ratio, friction_angle, dilation_angle, cohesion,
                              0.0 if cohesion_hardening_modulus is None else cohesion_hardening_modulus, cone,
                              body_force_density, traction, curved_faces)
    common, state, means = solve_path(body, mesh, prescribed_displacement, load_factors, load_cases,
                                      body_force_density, traction, relative_tolerance, iteration_limit)
    points = np.rint(state[2].sum(axis=1)).astype(int)
    return DruckerPrager3DResult(cohesion=body.cohesion + body.hardening * means[1], apex_points=points, **common)
