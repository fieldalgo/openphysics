# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Small-strain J2 (von Mises) elastoplasticity of 3D solids on tetrahedra in SI units.

Isotropic linear elasticity, the von Mises yield function with linear isotropic and linear
(Prager) kinematic hardening and associative flow:

    f = |dev(sigma) - alpha| - sqrt(2/3) (sigma_y + H_iso ep),
    d eps_p = dgamma n,  d alpha = (2/3) H_kin dgamma n,  d ep = sqrt(2/3) dgamma.

Each integration point is updated by the backward Euler radial return, closed form for linear
hardening, and the global system is solved at every load factor by Newton's method with the
consistent (algorithmic) tangent. Linear tetrahedra (``Mesh3D``) take one point; straight-sided
ten-node tetrahedra (``QuadraticMesh3D``) take the positive four-point degree-two rule with a
state per point. With curved_faces, the edge midpoints of tagged faces move onto spheres and those
elements use the isoparametric (curved) map, a three-dimensional counterpart of the curved-edge
triangles of galerkin's two-dimensional P2 solvers. See docs/packages/galerkin/plasticity3d.md.
"""
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np

from ._plasticity3d_common import CURVE_TOLERANCE  # noqa: F401  (public, documented here)
from ._plasticity3d_common import EYE as _EYE
from ._plasticity3d_common import ROUNDING as _ROUNDING  # noqa: F401  (read by the tests)
from ._plasticity3d_common import Body as _Body
from ._plasticity3d_common import LoadPath as _LoadPath
from ._plasticity3d_common import Newton as _Newton
from ._plasticity3d_common import State as _State  # noqa: F401  (read by the tests)
from ._plasticity3d_common import curved_nodes as _curved_nodes  # noqa: F401  (read by the tests)
from ._plasticity3d_common import describe_increment as _describe_increment
from ._plasticity3d_common import part_way as _part_way
from ._plasticity3d_common import positive_integer as _positive_integer
from ._plasticity3d_common import recorded_factors as _recorded_factors
from ._plasticity3d_common import return_map as _return_map  # noqa: F401  (read by the tests)
from ._public import ResultSurface, refuse_text
from .core.checks import refuse_live

__all__ = ["J2Plasticity3DResult", "PlasticityConvergenceError", "solve_j2_plasticity_3d"]

#: consecutive halvings of a load increment before PlasticityConvergenceError
STEP_CUT_LIMIT = 8


class PlasticityConvergenceError(RuntimeError):
    """A load increment that Newton's method, the line search and halving could not converge.

    load_factor is the last converged load factor (0 before the first), displacement its (N, 3)
    displacement in m, and residual_history the free-residual norms (N) of the failed attempt.
    """

    def __init__(self, message, *, load_factor, displacement, residual_history):
        super().__init__(message)
        self.load_factor = load_factor
        self.displacement = displacement
        self.residual_history = residual_history


@dataclass(frozen=True, eq=False)
class J2Plasticity3DResult(ResultSurface):
    """State at the last load factor and the converged history of every load factor.

    Per-element fields are (T, ...) arrays: constant on linear tetrahedra, the means of the four
    integration points on ten-node tetrahedra. strain is the total small strain, plastic_strain
    and back_stress the plastic state, equivalent_plastic_strain the accumulated
    sqrt(2/3) |d eps_p|, von_mises_stress sqrt(3/2) |dev(sigma)| (of the mean stress); on curved
    elements the means are |det J|-weighted. geometry_nodes (N, 3) are the node coordinates used. Force
    arrays are (N, 3) in N: applied_force is the given load at load factor 1, residual_force is
    internal minus applied force at the last factor, reaction_force the support force on the
    prescribed components. History arrays have one entry per converged load factor, halved
    increments included; residual_history holds one tuple of free-residual norms (N) per factor.

    With load_cases, load_case_names lists the C cases, load_factor is (K, C) and applied_force
    (C, N, 3), each case at factor 1.

    stopping_correction_history has one entry per converged load factor: () for a step that met the residual
    tolerance; for one whose residual stalled at rounding, the Newton correction left, a pair relative to the largest
    displacement and, for its strain, to the largest strain among similar elements. The first estimates the error of
    the displacement.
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
        "geometry_nodes": "m", "stopping_correction_history": "1"})


def solve_j2_plasticity_3d(mesh, *, youngs_modulus, poisson_ratio, yield_stress, isotropic_hardening_modulus=None,
                           kinematic_hardening_modulus=None, prescribed_displacement, load_factors, load_cases=None,
                           body_force_density=None, traction=None, curved_faces=None, relative_tolerance=1e-10,
                           iteration_limit=25):
    """Quasistatic small-strain J2 plasticity along a load-factor path, in metres and SI units.

    mesh is a Mesh3D (linear tetrahedra) or a straight-sided QuadraticMesh3D. E (Pa) and the
    Poisson ratio give the elasticity; yield_stress (Pa, > 0) and the isotropic and kinematic
    hardening moduli (Pa, >= 0; None is 0, and both 0 is perfect plasticity) give the von Mises surface and its
    linear hardening; each is a scalar or a mapping from region names. The loads are the
    prescribed displacement {(node, component): m}, body_force_density (N/m^3, a vector or a
    callable field(points (Q, 3)) -> (Q, 3)) and traction (exterior face tag to a vector or a
    callable field(points, outward_normals) in Pa), each multiplied by the load factor.

    load_factors is the path after the stress-free state at factor 0, in order; it may rise,
    fall and change sign (loading, unloading, reversed loading). At each factor the integration
    points are updated by the radial return from the previous converged factor and the free
    displacements by Newton's method with the consistent tangent: an iterate is converged when
    its free-residual norm is at most relative_tolerance times the larger of the norms of the
    internal and the applied force, at most 16 eps times the largest of that scale, the first
    residual and the norm of the elastic force of the total strain (the rounding of a stress-free
    plastic state; at most the larger of that norm and the norm of the elastic force 2G |eps_p| of
    the plastic strain at the converged start of the increment, so that a diverging iterate does not
    raise its own floor), or once 1e-9 below the first residual and no longer halving. A residual that
    stalls at the rounding of the displacements is accepted by the Newton correction left
    (stopping_correction_history). An update takes the
    first fraction 1, 1/2, ..., 1/256 that lowers the free-residual norm by 1e-4 times the
    fraction. An increment that fails, or does not converge in iteration_limit updates, is
    halved, at most 8 times in a row (STEP_CUT_LIMIT); then PlasticityConvergenceError is raised.

    load_cases gives every load its own path: a mapping from case names to mappings with any of
    traction, body_force_density and prescribed_displacement. load_factors is then a mapping with
    the same names to sequences of one length, and step k applies the sum over the cases of factor k
    times load. The first step goes on a straight line from 0 for every case.
    prescribed_displacement then holds the supports (zeros); a component that any case prescribes is
    held in every step, at the sum of its cases. traction and body_force_density outside the cases
    are refused. An increment that fails is halved for all cases together. The result has load_factor
    (K, C), applied_force (C, N, 3) and load_case_names; PlasticityConvergenceError.load_factor has
    one entry per case.

    curved_faces maps exterior face tags of a QuadraticMesh3D to spheres (center (3,), radius) in
    metres; the vertices of those faces must lie on their sphere (to 1e-8 of the radius), and the
    midpoints of their edges move onto it. Elements touching them use the isoparametric map: per
    integration point Jacobians in the volume, the six-node surface map for tractions, and
    |det J|-weighted element means. A map that folds an element is refused (ValueError). The
    result's geometry_nodes are the node coordinates used (mesh.nodes when nothing is curved).
    Each disconnected part must have its six rigid modes held. JAX and PyTorch values are
    refused (TypeError).
    """
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("yield_stress", yield_stress), ("isotropic_hardening_modulus", isotropic_hardening_modulus),
                        ("kinematic_hardening_modulus", kinematic_hardening_modulus),
                        ("prescribed_displacement", prescribed_displacement), ("load_factors", load_factors),
                        ("load_cases", load_cases), ("body_force_density", body_force_density), ("traction", traction),
                        ("curved_faces", curved_faces),
                        ("relative_tolerance", relative_tolerance), ("iteration_limit", iteration_limit)):
        refuse_text(name, value)
        if not callable(value):
            refuse_live(value, name)
    body = _Body(mesh, youngs_modulus, poisson_ratio, yield_stress,
                 0.0 if isotropic_hardening_modulus is None else isotropic_hardening_modulus,
                 0.0 if kinematic_hardening_modulus is None else kinematic_hardening_modulus,
                 body_force_density, traction, curved_faces)
    path = _LoadPath(body, mesh, prescribed_displacement, load_factors, load_cases, body_force_density, traction)
    fixed = path.fixed
    rtol = relative_tolerance
    if isinstance(rtol, (bool, np.bool_)) or not isinstance(rtol, (int, float, np.integer, np.floating)) \
            or not np.isfinite(rtol) or rtol <= 0:
        raise ValueError("relative_tolerance must be a positive finite number")
    newton = _Newton(body, fixed, path.values, float(rtol),
                     _positive_integer(iteration_limit, "iteration_limit", minimum=1))
    u = np.zeros(body.size)
    state = body.initial_state()
    s_done = path.start
    factors, displacements, plastic, reactions, residuals = [], [], [], [], []
    for target in path.targets:
        cuts = 0
        while not np.array_equal(s_done, target):
            s = _part_way(s_done, target, cuts)
            new, history = newton.step(u, state, s_done, s)
            if new is None:
                cuts += 1
                if cuts > STEP_CUT_LIMIT:
                    raise PlasticityConvergenceError(
                        f"no convergence from {_describe_increment(s_done, target, path.names)}",
                        load_factor=s_done, displacement=u.reshape(-1, 3).copy(), residual_history=tuple(history))
                continue
            (u, state), s_done, cuts = new, s, 0
            force, _, _ = body.internal(u, state)
            reaction = np.zeros(body.size)
            reaction[fixed] = (force - newton.load(s))[fixed]
            factors.append(s)
            displacements.append(u.reshape(-1, 3).copy())
            plastic.append(body.mean(state.equivalent))
            reactions.append(reaction.reshape(-1, 3))
            residuals.append(tuple(history))
    force, _, _ = body.internal(u, state)
    residual = force - newton.load(s_done)
    reaction = np.zeros(body.size)
    reaction[fixed] = residual[fixed]
    fields = body.fields(u, state)
    stress = fields["stress"]
    deviator = stress - np.trace(stress, axis1=1, axis2=2)[:, None, None] / 3 * _EYE
    return J2Plasticity3DResult(
        displacement=u.reshape(-1, 3), strain=fields["strain"], stress=stress, plastic_strain=fields["plastic"],
        back_stress=fields["back"], equivalent_plastic_strain=fields["ep"],
        von_mises_stress=np.sqrt(1.5 * np.einsum("tij,tij->t", deviator, deviator)),
        applied_force=body.applied.reshape(body.applied.shape[:-1] + (-1, 3)), reaction_force=reaction.reshape(-1, 3),
        residual_force=residual.reshape(-1, 3), load_factor=_recorded_factors(factors, path.names),
        displacement_history=np.array(displacements), equivalent_plastic_strain_history=np.array(plastic),
        reaction_force_history=np.array(reactions), residual_history=tuple(residuals),
        geometry_nodes=np.array(body.geometry, dtype=float), load_case_names=path.names,
        stopping_correction_history=tuple(newton.corrections))
