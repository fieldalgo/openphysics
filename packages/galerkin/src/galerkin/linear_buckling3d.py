# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Linear (eigenvalue) buckling of a supported 3D solid under its static loads.

The prebuckling state is the static solution of solve_elasticity_3d for the given loads,
supports and prescribed displacements; its stress sigma0 gives the geometric stiffness

    K_sigma[3a + i, 3b + j] = delta_ij int grad N_a . sigma0 grad N_b dV,

integrated exactly (a degree-three rule; sigma0 is constant per P1 tetrahedron and linear per
straight P2 tetrahedron). The load factors are the smallest positive lambda of
K phi = lambda (-K_sigma) phi on the components that are not prescribed: the loads (and any
prescribed displacements) multiplied by lambda buckle the solid. With displacement control
the load factor refers to the prebuckling reactions. Modes are scaled to max |u| = 1.

Out of scope: nonlinear and post-buckling response, contact, follower loads, thermal prestress,
large deformation, nonlinear materials. See docs/packages/galerkin/linear_buckling3d.md.
"""
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
from scipy import linalg, sparse
from scipy.sparse.linalg import eigsh, splu

from . import _buckling_adapter3d as adapter
from ._public import ResultSurface, refuse_text
from .core.checks import positive_integer
from .core.eigen import arpack_rng
from .elasticity3d import Elasticity3DResult, solve_elasticity_3d

__all__ = ["LinearBuckling3DResult", "solve_linear_buckling_3d"]


@dataclass(frozen=True, eq=False)
class LinearBuckling3DResult(ResultSurface):
    """Ascending positive load factors, their modes (mode, node, xyz; max |u| = 1), residuals
    and the prebuckling static solution."""

    buckling_load_factor: np.ndarray
    buckling_mode: np.ndarray
    relative_residual: np.ndarray
    prebuckling: Elasticity3DResult

    BASIS = "3d"
    UNITS = MappingProxyType({"buckling_load_factor": "1", "buckling_mode": "1", "relative_residual": "1"})


def _geometric_stiffness(parts, displacement):
    """K_sigma of the prebuckling displacement, node-major Cartesian ordering like the stiffness."""
    grad, weights = parts.shape_gradients()                                    # (T, Q, A, 3)
    u = displacement[parts.tets]                                               # (T, A, 3)
    gradient = np.einsum("taj,tqai->tqji", u, grad)                            # du_j/dx_i at each point
    strain = (gradient + gradient.swapaxes(-1, -2))/2
    trace = np.trace(strain, axis1=-2, axis2=-1)
    stress = 2*parts.shear[:, None, None, None]*strain + (parts.lame[:, None]*trace)[:, :, None, None]*np.eye(3)
    scalar = np.einsum("q,t,tqai,tqij,tqbj->tab", weights, parts.volumes, grad, stress, grad)   # (T, A, A)
    count = parts.tets.shape[1]
    rows = np.repeat(parts.tets, count, axis=1).ravel()
    cols = np.tile(parts.tets, (1, count)).ravel()
    nodal = sparse.coo_matrix((scalar.ravel(), (rows, cols)), shape=(parts.num_nodes,)*2).tocsr()
    return sparse.kron(nodal, sparse.eye(3), format="csr"), stress


def _eigenpairs(stiffness, geometric, count):
    size = stiffness.shape[0]
    if size <= 96:
        values, vectors = linalg.eig(stiffness.toarray(), -geometric.toarray())
        finite = np.isfinite(values) & (np.abs(values.imag) <= 1e-9*np.abs(values.real) + 1e-300)
        values, vectors = values.real[finite], vectors[:, finite].real
    else:
        # -K_sigma x = mu K x with K positive definite (supports remove the rigid motions): the
        # largest mu = 1/lambda are the smallest positive load factors; shift-invert about 0
        # would need K_sigma regular, so this uses the regular generalized mode with K's factor.
        k = min(size - 2, count + 4)
        mu, vectors = eigsh(-geometric, k=k, M=stiffness, which="LA", tol=0.0,
                            v0=np.random.default_rng(0).standard_normal(size), **arpack_rng("eigsh"))
        with np.errstate(divide="ignore"):
            values = np.where(mu > 0, 1/mu, -np.inf)
    positive = values > 0
    values, vectors = values[positive], vectors[:, positive]
    order = np.argsort(values)
    return values[order], vectors[:, order]


def _refine(stiffness, geometric, values, vectors):
    """One block step of shifted inverse iteration and a Rayleigh-Ritz projection.

    z_j = (K + lambda_j K_sigma)^-1 K_sigma x_j sharpens each vector (Rayleigh-quotient iteration);
    the projection on span{z_j} keeps near-equal load factors from collapsing onto one mode.
    """
    if stiffness.shape[0] <= 96:
        return values, vectors
    block = np.empty_like(vectors)
    for j, lam in enumerate(values):
        lu = splu((stiffness + lam*geometric).tocsc())
        block[:, j] = lu.solve(geometric @ vectors[:, j])
    block, _ = np.linalg.qr(block)
    small_k = block.T @ (stiffness @ block)
    small_g = -(block.T @ (geometric @ block))
    small_k, small_g = (small_k + small_k.T)/2, (small_g + small_g.T)/2
    mu, coefficients = linalg.eigh(small_g, small_k)                       # small_k positive definite
    order = np.argsort(-mu)
    mu, coefficients = mu[order], coefficients[:, order]
    if np.any(mu <= 0):
        return values, vectors
    return 1/mu, block @ coefficients


def solve_linear_buckling_3d(mesh, *, youngs_modulus, poisson_ratio, prescribed_displacement,
                             body_force_density=None, traction=None, mode_count=1):
    """Smallest positive load factors and modes of linear buckling, in SI.

    mesh: a galerkin.Mesh3D (P1) or a straight-sided galerkin.QuadraticMesh3D (P2) in metres.
    youngs_modulus, poisson_ratio, prescribed_displacement, body_force_density, traction: as for
    solve_elasticity_3d, which computes the prebuckling state. Prescribed components are held
    at zero in the buckling modes; nonzero prescribed values load the solid (displacement control)
    and scale with the load factor. mode_count: the number of positive load factors, an integer
    >= 1.

    Returns a LinearBuckling3DResult with buckling_load_factor (n,), buckling_mode (n, nodes, 3)
    scaled to max |u| = 1, relative_residual (n,) = ||K phi + lambda K_sigma phi|| /
    (||K phi|| + lambda ||K_sigma phi||) and prebuckling, the Elasticity3DResult of the loads.
    Refuses supports that leave rigid motions, a load that leaves no stress, and loads that give
    fewer than mode_count positive load factors (tension only). A str for a quantity raises
    TypeError.
    """
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("prescribed_displacement", prescribed_displacement),
                        ("body_force_density", body_force_density), ("traction", traction),
                        ("mode_count", mode_count)):
        refuse_text(name, value)
    count = positive_integer(mode_count, "mode_count")
    parts = adapter.Discretisation(mesh, youngs_modulus, poisson_ratio)
    fixed = parts.constrained(prescribed_displacement)
    prebuckling = solve_elasticity_3d(mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
                                      prescribed_displacement=prescribed_displacement,
                                      body_force_density=body_force_density, traction=traction)
    displacement = np.asarray(prebuckling.displacement, dtype=float)
    if not np.any(displacement):
        raise ValueError("the loads leave the solid unstressed: linear buckling needs a load")
    geometric, _ = _geometric_stiffness(parts, displacement)
    free = np.setdiff1d(np.arange(3*parts.num_nodes), fixed)
    stiffness = parts.stiffness()[free][:, free]
    geometric = geometric[free][:, free]
    if count > len(free):
        raise ValueError(f"mode_count {count} exceeds the {len(free)} free displacement components")
    values, vectors = _eigenpairs(stiffness, geometric, count)
    if len(values) < count:
        raise ValueError(f"the loads give {len(values)} positive load factors, fewer than mode_count {count}: "
                         f"linear buckling needs compression")
    values, vectors = _refine(stiffness, geometric, values[:count], vectors[:, :count])
    elastic = stiffness @ vectors
    geometric_part = geometric @ vectors
    residual = np.linalg.norm(elastic + values*geometric_part, axis=0)/(
        np.linalg.norm(elastic, axis=0) + values*np.linalg.norm(geometric_part, axis=0))
    modes = np.zeros((count, 3*parts.num_nodes))
    modes[:, free] = vectors.T
    modes = modes.reshape(count, parts.num_nodes, 3)
    peak = np.max(np.abs(modes), axis=(1, 2))
    signs = np.sign(modes.reshape(count, -1)[np.arange(count), np.argmax(np.abs(modes.reshape(count, -1)), axis=1)])
    modes = modes/(peak*signs)[:, None, None]
    for array in (values, modes, residual):
        array.setflags(write=False)
    return LinearBuckling3DResult(values, modes, residual, prebuckling)
