# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Linear buckling of a supported 3D solid under a mechanical or thermal prestress.

The prestress sigma0 is the linear static solution of the given loads (tractions, a body force, a
temperature change) under ``prestress_displacement``. The buckling problem is

    (K + lambda K_sigma(sigma0)) phi = 0,    K_sigma = int grad(N)^T sigma0 grad(N) dV (per component),

on the free components of ``prescribed_displacement``. With theta = 1/lambda it is the symmetric
pencil (-K_sigma) phi = theta K phi with K positive definite; the lowest positive load factors are the
largest positive theta. A load factor multiplies every given load (for a temperature, the change from
the stress-free temperature).

Quadrature of K_sigma: one point on linear tetrahedra (sigma0 and the gradients are constant there);
on straight-sided ten-node tetrahedra the 14-point degree-5 rule with positive weights (``RULE14``),
exact for the integrand of degree 4 that a quadratic sigma0 gives (temperatures on all ten nodes).
K is the existing assembly of the static solvers.
"""
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
from scipy import linalg, sparse
from scipy.sparse.linalg import ArpackError, LinearOperator, eigsh
from .core.solve import splu

from . import _elasticity3d
from ._elimination import DEFINITE_COUPLINGS, of_components
from ._public import ResultSurface, refuse_text
from ._quadratic_bulk3d import QuadraticBulk, tet10_basis
from ._stress_level import stress_level
from .core.checks import positive_integer
from .core.eigen import arpack_rng, arpack_search, stalled
from .core.solve import spd_options
from .elasticity3d import solve_elasticity_3d
from .mesh3d import Mesh3D
from .quadratic_mesh3d import QuadraticMesh3D
from .slender_solid3d import slender_solids_reported, warn_slender_solids
from .thermoelasticity3d import solve_thermoelasticity_3d

__all__ = ["LinearBuckling3DResult", "solve_linear_buckling_3d", "RULE14", "ZERO_THETA"]


def _rule14():
    """The 14-point degree-5 rule for the tetrahedron with positive weights: barycentric points (14, 4),
    weights (14,) summing to 1 (multiply by the volume). Walkington, "Quadrature on simplices of
    arbitrary dimension" (2000), five-point-orbit rule of degree 5; the same values are tabulated by
    Jaskowiec and Sukumar, Int. J. Numer. Meth. Eng. 121 (2020) 2418-2436."""
    points, weights = [], []
    for a, w in ((0.0927352503108912, 0.0734930431163619), (0.3108859192633006, 0.1126879257180159)):
        for i in range(4):
            p = np.full(4, a)
            p[i] = 1 - 3 * a
            points.append(p)
            weights.append(w)
    a = 0.0455037041256496
    for i, j in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)):
        p = np.full(4, a)
        p[[i, j]] = 0.5 - a
        points.append(p)
        weights.append(0.0425460207770815)
    return np.array(points), np.array(weights)


#: theta (1/lambda) at most this fraction of the largest |theta| counts as zero, not as a positive factor
ZERO_THETA = 1e-10
#: iteration cap of the largest-algebraic search before the largest-magnitude one takes over
LA_ITERATIONS = 300
#: iterations of that search before a pencil is checked for a load factor below a given limit
FIRST_ITERATIONS = 20
#: largest set of the largest-magnitude search
LM_LIMIT = 256
#: (points, weights) of the positive degree-5 rule used for K_sigma on ten-node tetrahedra
RULE14 = _rule14()
N14, D14 = tet10_basis(RULE14[0])


@dataclass(frozen=True, eq=False)
class LinearBuckling3DResult(ResultSurface):
    """Ascending positive load factors, nodal Cartesian modes (mode, node, xyz) with max |u| = 1 and
    the largest-magnitude component positive, and the relative residuals of the pencil."""

    load_factor: np.ndarray
    buckling_displacement: np.ndarray
    relative_residual: np.ndarray

    BASIS = "3d"
    UNITS = MappingProxyType({"load_factor": "1", "buckling_displacement": "1", "relative_residual": "1"})


def prestress_state(mesh, *, youngs_modulus, poisson_ratio, prestress_displacement, traction, body_force_density,
               temperature, stress_free_temperature, linear_expansion_coefficient):
    """(sigma0 at the quadrature points (T, Q, 3, 3), the static solution)."""
    common = dict(youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
                  prescribed_displacement=prestress_displacement, body_force_density=body_force_density,
                  traction=traction)
    if temperature is None:
        if stress_free_temperature is not None or linear_expansion_coefficient is not None:
            raise ValueError("stress_free_temperature and linear_expansion_coefficient need a temperature")
        with slender_solids_reported():                             # the solver that asked for the prestress warns
            static = solve_elasticity_3d(mesh, **common)
    else:
        with slender_solids_reported():
            static = solve_thermoelasticity_3d(mesh, temperature=temperature, stress_free_temperature=stress_free_temperature,
                                               linear_expansion_coefficient=linear_expansion_coefficient, **common)
    if isinstance(mesh, Mesh3D):
        return np.asarray(static.stress, dtype=float)[:, None], static        # one point: the element stress
    thermal = None if temperature is None else (temperature, stress_free_temperature, linear_expansion_coefficient)
    return _quadratic_sigma(mesh, static.displacement, youngs_modulus, poisson_ratio, thermal), static


def _quadratic_sigma(mesh, displacement, youngs_modulus, poisson_ratio, thermal=None):
    """sigma0 (T, 14, 3, 3) at the points of RULE14 of a ten-node mesh's ``displacement`` (N, 3), less the thermal strain
    of ``thermal`` = (temperature, stress-free temperature, expansion coefficient) where given."""
    bulk = QuadraticBulk(mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio)
    grad = np.einsum("qak,tkj->tqaj", D14, bulk.gradients)             # (T, Q, 10, 3)
    u = np.asarray(displacement, dtype=float)[mesh.tets]                 # (T, 10, 3)
    du = np.einsum("tqaj,tai->tqij", grad, u)                            # d u_i / d x_j
    strain = (du + du.swapaxes(-1, -2)) / 2
    if thermal is not None:
        from ._tetra_materials import region_property
        temperature, stress_free_temperature, linear_expansion_coefficient = thermal
        alpha = region_property(mesh.linear_mesh, linear_expansion_coefficient, "linear_expansion_coefficient",
                                positive=False)
        delta = np.asarray(temperature, dtype=float) - float(stress_free_temperature)
        local = bulk.thermal_strain(delta, alpha)                        # (T, 10)
        strain = strain - np.einsum("qa,ta->tq", N14, local)[:, :, None, None] * np.eye(3)
    trace = np.trace(strain, axis1=-2, axis2=-1)
    return (bulk.lame[:, None, None, None] * trace[:, :, None, None] * np.eye(3)
            + 2 * bulk.shear[:, None, None, None] * strain)


def _linear_sigma(mesh, displacement, youngs_modulus, poisson_ratio):
    """sigma0 (T, 1, 3, 3) of a four-node mesh's ``displacement`` (N, 3): the element stress, as the static solve reports
    it."""
    gradients, _ = _elasticity3d.element_geometry(mesh)
    _, _, shear, lame = _elasticity3d.elastic_moduli(mesh, youngs_modulus, poisson_ratio)
    _, stress = _elasticity3d.strain_stress(mesh, np.asarray(displacement, dtype=float), gradients, shear, lame)
    return np.asarray(stress, dtype=float)[:, None]


def geometric_stiffness(mesh, sigma):
    """K_sigma (3N, 3N): the same scalar block int grad(N_a) . sigma0 grad(N_b) dV on each component."""
    if isinstance(mesh, Mesh3D):
        gradients, volumes = _elasticity3d.element_geometry(mesh)
        grad, weights, tets = gradients[:, None], volumes[:, None], mesh.tets      # one point
    else:
        gradients, volumes = _elasticity3d.element_geometry(mesh.linear_mesh)
        grad = np.einsum("qak,tkj->tqaj", D14, gradients)
        weights, tets = volumes[:, None] * RULE14[1][None, :], mesh.tets
    scalar = np.einsum("tq,tqai,tqij,tqbj->tab", weights, grad, sigma, grad)   # (T, n, n)
    n = tets.shape[1]
    rows = np.repeat(tets, n, axis=1).ravel()
    cols = np.tile(tets, (1, n)).ravel()
    s = sparse.coo_matrix((scalar.ravel(), (rows, cols)), shape=(mesh.num_nodes, mesh.num_nodes)).tocsr()
    return sparse.kron(s, sparse.identity(3, format="csr"), format="csr")


def elastic_stiffness(mesh, youngs_modulus, poisson_ratio):
    if isinstance(mesh, Mesh3D):
        gradients, volumes = _elasticity3d.element_geometry(mesh)
        _, _, shear, lame = _elasticity3d.elastic_moduli(mesh, youngs_modulus, poisson_ratio)
        return _elasticity3d.stiffness_matrix(mesh, gradients, volumes, shear, lame)
    return QuadraticBulk(mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio).stiffness


class NoPositive(ValueError):
    """No positive theta among the largest |theta| searched: the words of the refusal and the depth."""


def _stress_limit(mesh, sigma, youngs_modulus, poisson_ratio):
    """(load factor at which the prestress reaches Young's modulus, the words for the region where most of it does).

    The prestress is measured by ``stress_level`` of its largest principal stress over the modulus of the element."""
    linear = mesh if isinstance(mesh, Mesh3D) else mesh.linear_mesh
    young = _elasticity3d.elastic_moduli(linear, youngs_modulus, poisson_ratio)[0]
    volumes = _elasticity3d.element_geometry(linear)[1][:, None] * (RULE14[1] if sigma.shape[1] > 1 else np.ones(1))
    ratio = np.max(np.abs(np.linalg.eigvalsh(sigma)), axis=2) / np.broadcast_to(young, len(sigma))[:, None]
    level = stress_level(ratio, volumes)
    where, names = "", linear.region_names
    if names is not None and len(names) > 1:
        share = np.bincount(np.asarray(linear.regions), np.sum(np.where(ratio >= level, ratio * volumes, 0.0), axis=1), len(names))
        where = f" in region {names[int(np.argmax(share))]!r}"
    return 1 / level, where


def definite_factor(matrix):
    """The LU of a sparse symmetric matrix with diagonal pivots if it is positive definite, else None (Sylvester: the
    pivots have the signs of the eigenvalues; for a definite matrix the factorization needs no pivoting)."""
    try:
        factor = splu(matrix.tocsc(), **spd_options())
    except RuntimeError:                                       # a pivot vanished
        return None
    return factor if np.array_equal(factor.perm_r, factor.perm_c) and np.all(factor.U.diagonal() > 0) else None


def _inverse(minus_ksigma, stiffness, count, limit):
    """The ``count`` + 4 largest theta when K + ``limit`` K_sigma is not positive definite: inverse iteration from a definite
    shift within a factor of 2 under the lowest positive load factor."""
    above, shift, factor = limit, limit, None
    while factor is None:
        above, shift = shift, shift / 16
        factor = definite_factor(stiffness - shift * minus_ksigma)
        if shift < 1e-16 * limit:
            raise ValueError("the supported stiffness is not positive definite; check the supports and the mesh")
    while above > 2 * shift:
        middle = float(np.sqrt(above * shift))
        closer = definite_factor(stiffness - middle * minus_ksigma)
        above, shift, factor = (middle, shift, factor) if closer is None else (above, middle, closer)
    size = stiffness.shape[0]
    inverse = LinearOperator(stiffness.shape, matvec=lambda x: -shift * factor.solve(x), dtype=float)
    theta, vectors = arpack_search(eigsh, minus_ksigma, k=min(size - 1, count + 4), M=stiffness, sigma=1 / shift, OPinv=inverse,
                                   which="LM", v0=np.random.default_rng(0).standard_normal(size), **arpack_rng("eigsh"))
    order = np.argsort(theta)[::-1]
    return theta[order], vectors[:, order]


def largest_theta(minus_ksigma, stiffness, count, limit=None, dissected=None):
    """The ``count`` largest positive theta of (-K_sigma) phi = theta K phi and their vectors, descending.

    Small pencils: dense. Otherwise ARPACK for the largest algebraic theta, with an iteration cap: it
    converges when the wanted theta stand apart, but not when none is positive, because the largest
    algebraic ones are then the cluster at theta = 0 of K_sigma's null directions. Then the largest
    |theta| are taken in growing sets (they converge, the cluster being smallest in magnitude): a
    positive theta of a set is a true largest one once it exceeds the smallest |theta| of the set (every
    theta outside it is smaller in magnitude). If no positive theta is found by the cap, ``NoPositive``
    names how far down in |theta| the search went.

    dissected: the ``_elimination.Elimination`` of the stiffness, whose factor is taken when it gives one; otherwise, and
    without it, SciPy's default ordering with partial pivoting.

    With a ``limit``, ``NoPositive`` is raised, without words, when the lowest load factor lies above it. K + lambda K_sigma
    is positive definite up to that factor, so its definiteness at ``limit`` answers this whatever the numbering of the
    nodes and however the other factors cluster; and where neither search finds the factors, inverse iteration does.
    """
    size = stiffness.shape[0]
    if size <= 96 or count >= size - 1:
        theta, vectors = linalg.eigh(minus_ksigma.toarray(), stiffness.toarray())
        order = np.argsort(theta)[::-1]
        if limit is not None and not theta[order[0]] * limit >= 1:
            raise NoPositive
        return theta[order], vectors[:, order]
    matrix = stiffness.tocsc()
    factor = None if dissected is None else dissected(splu, matrix)
    if factor is None:
        factor = splu(matrix)
    minv = LinearOperator(stiffness.shape, matvec=factor.solve, dtype=float)
    start = np.random.default_rng(0).standard_normal(size)
    # with a limit the search stops early once, so that a pencil without a factor below it is told by one factorization
    checked = False
    for iterations in (LA_ITERATIONS,) if limit is None else (min(FIRST_ITERATIONS, LA_ITERATIONS), LA_ITERATIONS):
        try:
            theta, vectors = eigsh(minus_ksigma, k=min(size - 1, count + 4), M=stiffness, Minv=minv, which="LA",
                                   v0=start, maxiter=iterations, **arpack_rng("eigsh"))
        except ArpackError as exc:
            if not stalled(exc):
                raise
            if limit is not None and not checked and definite_factor(stiffness - limit * minus_ksigma) is not None:
                raise NoPositive from None
            checked = True
            continue
        order = np.argsort(theta)[::-1]
        if limit is not None and not theta[order[0]] * limit >= 1:
            raise NoPositive
        return theta[order], vectors[:, order]
    k = count + 4
    while True:
        k = min(k, size - 1)
        theta, vectors = arpack_search(eigsh, minus_ksigma, k=k, M=stiffness, Minv=minv, which="LM", v0=start,
                                       **arpack_rng("eigsh"))
        floor = float(np.min(np.abs(theta)))
        order = np.argsort(theta)[::-1]
        theta, vectors = theta[order], vectors[:, order]
        trusted = theta > floor
        if np.sum(trusted) >= count:
            return theta, vectors
        if k >= min(size - 1, LM_LIMIT):
            if limit is not None:
                return _inverse(minus_ksigma, stiffness, count, limit)
            if np.any(trusted):
                return theta[trusted], vectors[:, trusted]
            raise NoPositive(f"no positive load factor: the prestress does not compress any mode (none among the "
                              f"{k} largest |1/load factor|, down to {floor:.6g})")
        k *= 4


#: each pair's relative residual ||K v + lambda K_sigma v|| / (||K v|| + ||lambda K_sigma v||) must be at most this
RESIDUAL_LIMIT = 1e-6
#: factors within this fraction of each other are refined together, so that equal factors keep apart shapes
CLUSTER = 1e-2
#: the shift of a refinement, this fraction below the group's lowest factor (K + shift K_sigma stays definite)
SHIFT_BELOW = 1e-6


def _residuals(stiffness, ksigma, vectors, factor):
    elastic = stiffness @ vectors
    geometric = (ksigma @ vectors) * factor
    return np.linalg.norm(elastic + geometric, axis=0) / (
        np.linalg.norm(elastic, axis=0) + np.linalg.norm(geometric, axis=0))


def _refined(stiffness, ksigma, factor, vectors, residual):
    """The pairs whose residual is above ``RESIDUAL_LIMIT``, each group of factors within ``CLUSTER`` of each other refined
    by one step of inverse iteration shifted ``SHIFT_BELOW`` under the group's lowest factor, and a Rayleigh-Ritz solve of
    the pencil on the group's refined vectors. On a thin or slender part the search leaves the stiff, membrane directions
    in its vectors at rounding level, amplified by |K| |v| / |K v|; one such step removes them down to the floor that
    rounding sets, and the same limit then judges the result. A group is replaced only where every residual improves."""
    factor, vectors, residual = factor.copy(), vectors.copy(), residual.copy()
    order = list(range(len(factor)))
    groups, group = [], [order[0]]
    for k in order[1:]:
        if factor[k] <= factor[group[0]] * (1 + CLUSTER):
            group.append(k)
        else:
            groups.append(group)
            group = [k]
    groups.append(group)
    for group in groups:
        if not np.any(residual[group] > RESIDUAL_LIMIT):
            continue
        shift = factor[group[0]] * (1 - SHIFT_BELOW)
        lu = splu((stiffness + shift * ksigma).tocsc())
        step = np.column_stack([lu.solve(stiffness @ vectors[:, k]) for k in group])
        step, _ = np.linalg.qr(step)
        theta, small = linalg.eigh(-(step.T @ (ksigma @ step)), step.T @ (stiffness @ step))
        keep = np.argsort(theta)[::-1][:len(group)]
        new_factor, new_vectors = 1 / theta[keep], step @ small[:, keep]
        new_residual = _residuals(stiffness, ksigma, new_vectors, new_factor)
        if np.all(new_residual < residual[group]) and np.all(new_factor > 0):
            factor[group], vectors[:, group], residual[group] = new_factor, new_vectors, new_residual
    order = np.argsort(factor, kind="stable")
    return factor[order], vectors[:, order], residual[order]


def solve_linear_buckling_3d(mesh, *, youngs_modulus, poisson_ratio, prescribed_displacement, traction=None,
                             body_force_density=None, temperature=None, stress_free_temperature=None,
                             linear_expansion_coefficient=None, prestress_displacement=None, mode_count=1,
                             static_displacement=None):
    """The lowest positive load factors and modes of a supported solid under the prestress of the given loads.

    ``mesh`` is a ``Mesh3D`` (linear tetrahedra; they lock in bending, so slender members need a
    ``QuadraticMesh3D``) or a straight-sided ``QuadraticMesh3D``, in metres. E (Pa), Poisson's ratio,
    tractions, a body force and temperatures are those of ``solve_elasticity_3d`` and
    ``solve_thermoelasticity_3d``. The prestress is solved with ``prestress_displacement`` (default:
    ``prescribed_displacement``); the buckling problem with the zero values of ``prescribed_displacement``.
    A load factor multiplies every given load. Only positive load factors are returned (a negative one is
    a positive one of the reversed load). Beyond the load at which the prestress reaches ``youngs_modulus`` linear buckling
    has no meaning, so a solid whose lowest factor is larger is refused (``_stress_level.stress_level`` measures it). Refused: that, a zero prestress (before any
    eigensolve), and fewer positive load factors than ``mode_count`` (theta = 1/lambda within ``ZERO_THETA`` of the
    largest |theta| counts as zero).

    ``static_displacement`` (N, 3), in metres: the static solution of the loads, solved by the caller on this mesh with
    these supports (for instance by a solver of its own). The prestress is then the stress of that displacement, and no
    static solve is made here; ``traction``, ``body_force_density``, ``temperature`` and ``prestress_displacement`` are
    not given with it. A thermal prestress cannot be given this way: the stress of a displacement has no thermal strain.
    """
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("prescribed_displacement", prescribed_displacement), ("mode_count", mode_count)):
        refuse_text(name, value)
    if not isinstance(mesh, (Mesh3D, QuadraticMesh3D)):
        raise TypeError("buckling takes a galerkin.Mesh3D or a QuadraticMesh3D")
    count = positive_integer(mode_count, "mode_count")
    given = static_displacement is not None
    if given:
        refuse_text("static_displacement", static_displacement)
        if any(x is not None for x in (traction, body_force_density, temperature, stress_free_temperature,
                                       linear_expansion_coefficient, prestress_displacement)):
            raise ValueError("static_displacement is the prestress's static solution: give it or the loads and supports of "
                             "the static solve, not both")
        displacement = np.asarray(static_displacement, dtype=float)
        if displacement.shape != (mesh.num_nodes, 3):
            raise ValueError(f"static_displacement must have shape ({mesh.num_nodes}, 3), one vector per node")
    elif traction is None and body_force_density is None and temperature is None:
        raise ValueError("the prestress is zero: there is no buckling load (give a traction, a body force or a "
                         "temperature)")
    fixed = _elasticity3d.constrained_dofs(mesh, prescribed_displacement)
    if any(value != 0 for value in fixed.values()):
        raise ValueError("buckling supports (prescribed_displacement) must be zero")
    free = np.setdiff1d(np.arange(3 * mesh.num_nodes), np.fromiter(fixed, dtype=int))
    if count > free.size:
        raise ValueError(f"mode_count must not exceed the number of free displacement components ({free.size})")
    warn_slender_solids(mesh, prescribed_displacement)
    if given:
        sigma = (_linear_sigma(mesh, displacement, youngs_modulus, poisson_ratio) if isinstance(mesh, Mesh3D)
                 else _quadratic_sigma(mesh, displacement, youngs_modulus, poisson_ratio))
    else:
        sigma, _static = prestress_state(
            mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
            prestress_displacement=prescribed_displacement if prestress_displacement is None else prestress_displacement,
            traction=traction, body_force_density=body_force_density, temperature=temperature,
            stress_free_temperature=stress_free_temperature, linear_expansion_coefficient=linear_expansion_coefficient)
    if not np.isfinite(sigma).all():
        raise ValueError("the prestress is not finite")
    if not np.any(sigma):
        raise ValueError("the prestress is zero: there is no buckling load")
    stiffness = elastic_stiffness(mesh, youngs_modulus, poisson_ratio)[free][:, free]
    ksigma = geometric_stiffness(mesh, sigma)[free][:, free]
    # Tension on a held face leaves compression beside it, so the discrete pencil often has positive factors at stresses of
    # many times Young's modulus. They follow the mesh, not the solid.
    limit, where = _stress_limit(mesh, sigma, youngs_modulus, poisson_ratio)
    try:
        theta, vectors = largest_theta(-ksigma, stiffness, count, limit,
                                       of_components(mesh.nodes, free, DEFINITE_COUPLINGS, definite=True))
    except NoPositive:
        raise ValueError(f"no positive load factor up to {limit:.3g}, the load at which the prestress{where} reaches Young's "
                         "modulus: linear buckling has no meaning beyond it, and a larger factor of the discrete equations is "
                         "not returned") from None
    # K_sigma has exact null directions (a uniaxial prestress does not see gradients across it); round-off
    # leaves them as tiny theta of either sign, so theta within 1e-10 of the largest |theta| counts as zero.
    positive = int(np.sum(theta > ZERO_THETA * np.max(np.abs(theta))))
    if positive < count:
        raise ValueError(f"only {positive} positive load factor(s) found, fewer than mode_count = {count}")
    theta, vectors = theta[:count], vectors[:, :count]
    factor = 1 / theta
    residual = _residuals(stiffness, ksigma, vectors, factor)
    if np.any(residual > RESIDUAL_LIMIT):
        factor, vectors, residual = _refined(stiffness, ksigma, factor, vectors, residual)
    if not np.all(np.isfinite(residual) & (residual <= RESIDUAL_LIMIT)):
        raise ValueError(("buckling eigenpair residual exceeds 1e-6; check supports and mesh conditioning; the solid may also "
                         "be too slender or thin: rounding alone can cause this from a length of about 100 times the thickness"))
    shapes = np.zeros((count, 3 * mesh.num_nodes))
    shapes[:, free] = vectors.T
    shapes = shapes.reshape(count, mesh.num_nodes, 3)
    for k in range(count):
        flat = shapes[k].ravel()
        big = flat[np.argmax(np.abs(flat))]
        shapes[k] /= big
    from ._structural_eigen import warn_buckling_locking              # it imports this module
    warn_buckling_locking(mesh, shapes, youngs_modulus, poisson_ratio)
    return LinearBuckling3DResult(factor, shapes, residual)
