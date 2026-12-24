# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Density-based topology optimization on P1 tetrahedra: minimum compliance, in SI units.

The 3D counterpart of ``galerkin.topology_optimization``. One design variable x_e in [0, 1] per
tetrahedron. The physical density is the density-filtered design
rho_i = sum_j w_ij V_j x_j / sum_j w_ij V_j with cone weights w_ij = max(0, r - |c_i - c_j|) (c the
centroids, V the volumes, r = ``filter_radius`` in metres). Young's modulus follows the modified SIMP
law E(rho) = E_min + rho^p (E_0 - E_min), E_min = ``minimum_stiffness_ratio`` * E_0. The state is
galerkin's P1-tetrahedron small-strain elasticity (the element stiffness, body and traction loads of
``galerkin.elasticity3d.solve_elasticity_3d``) with zero prescribed displacements, and the objective is
the compliance C = F . u in J. dC/drho_e = -E'(rho_e) u_e^T k_e u_e with k_e the unit-modulus element
matrix, chained through the filter.

``optimize_compliance_3d`` minimises C with the volume-weighted mean of rho equal to ``volume_fraction``
by the optimality-criteria update of the 2D function; ``evaluate_compliance_3d`` gives C and dC/dx for
one design. NumPy values only. See docs/packages/galerkin/topology_optimization3d.md.
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np

from . import _elasticity3d
from .core.checks import finite_scalar, real_array, refuse_live
from .mesh3d import Mesh3D
from ._public import ResultSurface, refuse_tagged_text, refuse_text
from ._topology import Problem, check_step, fraction as _fraction, iterate_methods

__all__ = ["STOP_REASONS", "METHODS", "ComplianceEvaluation3D", "TopologyOptimization3DResult", "evaluate_compliance_3d",
           "optimize_compliance_3d"]


#: why ``optimize_compliance_3d`` stopped: the design change, the optimality residual or the update count
STOP_REASONS = ("converged", "optimal", "iteration_limit")
#: the design updates of ``optimize_compliance_3d``: optimality criteria, moving asymptotes
METHODS = ("oc", "mma")

@dataclass(frozen=True)
class ComplianceEvaluation3D(ResultSurface):
    """Compliance of one design and its derivative (``evaluate_compliance_3d``).

    compliance: C = F . u in J. compliance_sensitivity (T,): dC/dx_e with respect to each tetrahedron's
    design variable, through the filter, in J. filtered_density (T,): the physical density rho.
    volume_fraction: the volume-weighted mean of rho. displacement (N, 3) in m.
    """
    UNITS = MappingProxyType({"compliance": "J", "compliance_sensitivity": "J", "filtered_density": "1",
                              "volume_fraction": "1", "displacement": "m"})
    BASIS = "3d"

    compliance: float
    compliance_sensitivity: np.ndarray
    filtered_density: np.ndarray
    volume_fraction: float
    displacement: np.ndarray


@dataclass(frozen=True)
class TopologyOptimization3DResult(ResultSurface):
    """The optimized design of ``optimize_compliance_3d`` and its history.

    design_density (T,): the final design variables x. filtered_density (T,): the final physical density
    rho. displacement (N, 3) in m for the final design. compliance (n+1,) in J and volume_fraction (n+1,):
    the start (uniform design) and every update. relative_update (n,): the largest design change of each
    update. optimality_residual (n+1,): the relative first-order (KKT) residual of the start and every update,
    the largest violation of the optimality conditions of minimum compliance under the volume equality and
    0 <= x <= 1 (least-squares volume multiplier) over max |dC/dx|. iteration_count: n. reason: one of
    STOP_REASONS.
    """
    UNITS = MappingProxyType({"design_density": "1", "filtered_density": "1", "displacement": "m",
                              "compliance": "J", "volume_fraction": "1", "relative_update": "1",
                              "optimality_residual": "1", "iteration_count": "1"})
    BASIS = "3d"

    design_density: np.ndarray
    filtered_density: np.ndarray
    displacement: np.ndarray
    compliance: np.ndarray
    volume_fraction: np.ndarray
    relative_update: np.ndarray
    optimality_residual: np.ndarray
    iteration_count: int
    reason: str


def _unit_element_matrices(gradients, volumes, poisson_ratio):
    """(T, 12, 12) element stiffness at unit Young's modulus, node-major DOFs (3 node + component)."""
    shear = 1.0/(2.0*(1.0 + poisson_ratio))
    lame = poisson_ratio/((1.0 + poisson_ratio)*(1.0 - 2.0*poisson_ratio))
    direct = np.einsum("tai,tbj->taibj", gradients, gradients)
    swapped = direct.transpose(0, 1, 4, 3, 2)
    dot = np.einsum("tai,tbi->tab", gradients, gradients)
    blocks = (lame*volumes[:, None, None, None, None]*direct
              + shear*volumes[:, None, None, None, None]*(swapped + dot[:, :, None, :, None]*np.eye(3)[None, :, None, :]))
    return blocks.reshape(-1, 12, 12)


def _traction(traction):
    if traction is None:
        return None
    if not isinstance(traction, Mapping):
        raise ValueError("traction must map exterior face tags to constant Cartesian vectors in Pa")
    for tag, value in traction.items():
        if callable(value):
            raise ValueError(f"traction[{tag!r}] must be a constant Cartesian vector; callables are not taken here")
    return traction


def _elastic_problem_3d(mesh, youngs_modulus, poisson_ratio, prescribed_displacement, body_force_density,
                        traction, filter_radius, penalization_exponent, minimum_stiffness_ratio):
    if not isinstance(mesh, Mesh3D):
        raise TypeError(f"the 3D topology optimization takes a galerkin.Mesh3D, got {type(mesh).__name__}; "
                        "use galerkin.topology_optimization for a plane mesh")
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("prescribed_displacement", prescribed_displacement),
                        ("body_force_density", body_force_density), ("filter_radius", filter_radius), ("penalization_exponent", penalization_exponent),
                        ("minimum_stiffness_ratio", minimum_stiffness_ratio)):
        refuse_text(name, value)
        refuse_live(value, name)
    refuse_tagged_text("traction", traction)
    refuse_live(traction, "traction")
    if isinstance(youngs_modulus, Mapping) or isinstance(poisson_ratio, Mapping):
        raise ValueError("youngs_modulus and poisson_ratio are the one solid material: scalars, not region tables")
    e0 = finite_scalar(youngs_modulus, "youngs_modulus")
    nu = finite_scalar(poisson_ratio, "poisson_ratio")
    if e0 <= 0 or not -1 < nu < 0.5:
        raise ValueError("require youngs_modulus > 0 and -1 < poisson_ratio < 0.5")
    radius = _fraction(filter_radius, "filter_radius", low=0.0, high=np.inf, low_open=True, high_open=True)
    exponent = _fraction(penalization_exponent, "penalization_exponent", low=1.0, high=np.inf, low_open=False,
                         high_open=True)
    ratio = _fraction(minimum_stiffness_ratio, "minimum_stiffness_ratio", low=0.0, high=1.0, low_open=True,
                      high_open=True)
    gradients, volumes = _elasticity3d.element_geometry(mesh)
    fixed = _elasticity3d.held_dofs(mesh, prescribed_displacement)
    if any(value != 0 for value in fixed.values()):
        raise ValueError("minimum compliance takes zero prescribed displacements (supports), not imposed motion")
    load = _elasticity3d.applied_load(mesh, volumes, body_force_density, _traction(traction)).ravel()
    fixed = np.fromiter(sorted(fixed), dtype=int)
    if not np.all(np.isfinite(load)) or not np.any(load[np.setdiff1d(np.arange(len(load)), fixed)]):
        raise ValueError("the load must be finite and act on at least one free displacement")
    element = _unit_element_matrices(gradients, volumes, nu)
    dofs = (3*mesh.tets[:, :, None] + np.arange(3)).reshape(-1, 12)
    return Problem(element, dofs, load, fixed, mesh.nodes[mesh.tets].mean(axis=1), volumes, radius, e0, ratio,
                    exponent, "3D elasticity", nodes=mesh.nodes)


def _design(value, count):
    refuse_text("design_density", value)
    x = real_array(value, "design_density")
    if x.shape != (count,) or np.any(x < 0) or np.any(x > 1):
        raise ValueError(f"design_density must hold one value in [0, 1] per tetrahedron ({count},)")
    return x


def evaluate_compliance_3d(mesh, *, youngs_modulus, poisson_ratio, prescribed_displacement, design_density,
                           filter_radius, body_force_density=None, traction=None, penalization_exponent=3.0,
                           minimum_stiffness_ratio=1e-9):
    """Compliance and its design derivative for one design on P1 tetrahedra (no optimization).

    mesh: galerkin.Mesh3D. youngs_modulus (Pa) and poisson_ratio: the solid material, scalars.
    prescribed_displacement: supports {(node, component): 0.0} with components 0, 1, 2, holding every rigid
    mode as solve_elasticity_3d requires; every value must be zero. body_force_density (N/m^3): a constant
    Cartesian vector. traction: {exterior face tag: constant Cartesian vector in Pa}. design_density (T,): one
    design variable in [0, 1] per tetrahedron. filter_radius (m) > 0: the cone filter radius; a radius below
    the smallest centroid distance leaves the design unfiltered. penalization_exponent p >= 1 and
    minimum_stiffness_ratio in (0, 1): E(rho) = E_min + rho^p (E_0 - E_min), E_min = ratio * E_0.
    Returns ComplianceEvaluation3D. NumPy values only.
    """
    problem = _elastic_problem_3d(mesh, youngs_modulus, poisson_ratio, prescribed_displacement, body_force_density,
                                  traction, filter_radius, penalization_exponent, minimum_stiffness_ratio)
    x = _design(design_density, len(problem.areas))
    compliance, gradient, rho, u = problem.evaluate(x)
    return ComplianceEvaluation3D(compliance, gradient, rho, problem.volume(rho), u.reshape(-1, 3))


def optimize_compliance_3d(mesh, *, youngs_modulus, poisson_ratio, prescribed_displacement, volume_fraction,
                           filter_radius, body_force_density=None, traction=None, penalization_exponent=3.0,
                           minimum_stiffness_ratio=1e-9, move_limit=0.2, relative_tolerance=1e-2,
                           iteration_limit=200, method="oc", optimality_tolerance=None):
    """Minimum-compliance topology optimization of a solid on P1 tetrahedra (SIMP, density filter).

    The arguments shared with ``evaluate_compliance_3d`` mean the same. volume_fraction in (0, 1): the
    volume-weighted mean of the filtered density every design keeps. move_limit in (0, 1], above
    relative_tolerance: the largest change of a design variable per update. The run starts from x = volume_fraction everywhere and stops when the
    largest design change of an update is at most relative_tolerance (> 0) or after iteration_limit (>= 0)
    updates. method: "oc" (the default, optimality criteria) or "mma" (Svanberg's method of moving
    asymptotes, with move_limit as its move bound and the volume held exactly). optimality_tolerance (> 0 or
    None): also stop, with reason "optimal", when the optimality residual of an update is at most it. Each
    update is one sparse direct solve. Returns TopologyOptimization3DResult. NumPy values only.
    """
    for name, value in (("volume_fraction", volume_fraction), ("move_limit", move_limit),
                        ("relative_tolerance", relative_tolerance), ("iteration_limit", iteration_limit),
                        ("optimality_tolerance", optimality_tolerance)):
        refuse_text(name, value)
    if not isinstance(method, str) or method not in METHODS:
        raise ValueError(f"method must be one of {METHODS}, got {method!r}")
    if optimality_tolerance is not None:
        optimality_tolerance = _fraction(optimality_tolerance, "optimality_tolerance", low=0.0, high=np.inf,
                                         low_open=True, high_open=True)
    fraction = _fraction(volume_fraction, "volume_fraction", low=0.0, high=1.0, low_open=True, high_open=True)
    move = _fraction(move_limit, "move_limit", low=0.0, high=1.0, low_open=True, high_open=False)
    tolerance = _fraction(relative_tolerance, "relative_tolerance", low=0.0, high=np.inf, low_open=True,
                          high_open=True)
    check_step(move, tolerance)
    if (isinstance(iteration_limit, (bool, np.bool_)) or not isinstance(iteration_limit, (int, np.integer))
            or iteration_limit < 0):
        raise ValueError("iteration_limit must be a nonnegative integer")
    problem = _elastic_problem_3d(mesh, youngs_modulus, poisson_ratio, prescribed_displacement, body_force_density,
                                  traction, filter_radius, penalization_exponent, minimum_stiffness_ratio)
    x, rho, u, history, volumes, updates, residuals, reason = iterate_methods(
        problem, fraction, move, tolerance, int(iteration_limit), method=method,
        optimality_tolerance=optimality_tolerance)
    return TopologyOptimization3DResult(x, rho, u.reshape(-1, 3), history, volumes, updates, residuals,
                                        len(updates), reason)
