# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Adaptive remeshing for 2D linear elasticity: residual error estimate, Doerfler marking, remesh.

``solve_elasticity_adaptive`` solves plane-stress or plane-strain isotropic elasticity on P1 triangles with
``galerkin.elasticity.solve_elasticity``, estimates the energy error of each triangle and remeshes through the
caller's mesher until the estimate is small enough, with the marking, size function and stop rules of
``galerkin.adaptive``. See docs/packages/galerkin/adaptive_elasticity.md.

Estimator, for triangle K with longest edge h_K and edges E of length h_E, sigma_h constant on K::

    eta_K^2 = h_K^2/c_K ||f||_K^2
            + 1/2 sum_{E interior} h_E/c_E ||[[sigma_h n]]||_E^2                 (c_E the larger c)
            +     sum_{E exterior} h_E/c_K ||(t - sigma_h n) on the free components||_E^2

c is the smallest eigenvalue of the plane law on symmetric tensors, min(2 mu, 2 mu + 2 lambda). The free
components of an exterior edge are those without a prescribed displacement; t is the traction there, zero
without one. Prescribed displacements enter by nodal interpolation and their oscillation is not estimated.
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType
import time

import numpy as np

from ._mechanics_kernels import PLANES, lame as _lame
from ._public import ResultSurface, refuse_tagged_text, refuse_text
from .adaptive import Assessment, adaptive_loop, remesher
from .core.checks import one_of
from .core.materials import region_property
from .core.quadrature import triangle_product_rule
from .core.triangles import edge_table, triangle_geometry
from .elasticity import solve_elasticity
from .mesh import Mesh

__all__ = ["AdaptiveElasticityResult", "solve_elasticity_adaptive"]

_GAUSS, _WEIGHTS = np.polynomial.legendre.leggauss(3)
_GAUSS, _WEIGHTS = 0.5 * (_GAUSS + 1.0), 0.5 * _WEIGHTS          # on [0, 1], sum 1


@dataclass(frozen=True)
class AdaptiveElasticityResult(ResultSurface):
    """The last iteration of ``solve_elasticity_adaptive`` and the history of all of them.

    mesh: the last mesh (galerkin.Mesh). displacement (N, 2) m at its nodes. strain (M, 3) = [exx, eyy,
    gamma_xy] and stress (M, 3) Pa = [sxx, syy, sxy], constant on each triangle. error_indicator_share (M,):
    each triangle's eta_K^2 over the sum. relative_error_estimate: eta over the energy norm of the solution,
    sqrt(integral sigma_h : eps_h). history: one ``galerkin.adaptive.AdaptiveIteration`` per solve. reason: why
    the loop stopped, one of ``galerkin.adaptive.STOP_REASONS`` (None in the results given to ``on_iteration``
    before the last). plane: "stress" or "strain".
    """
    mesh: Mesh
    displacement: np.ndarray
    strain: np.ndarray
    stress: np.ndarray
    error_indicator_share: np.ndarray
    relative_error_estimate: float
    history: tuple
    reason: str | None
    plane: str

    BASIS = "planar"
    UNITS = MappingProxyType({"displacement": "m", "strain": "1", "stress": "Pa", "error_indicator_share": "1",
                              "relative_error_estimate": "1"})


def _edge_ids(mesh, keys, tag, name):
    """The rows of the edge table that ``mesh.boundary_edges[tag]`` lists."""
    n = len(mesh.nodes)
    if tag not in mesh.boundary_edges:
        raise ValueError(f"{name}: no boundary edge tag {tag!r} on the mesh; tags: {sorted(mesh.boundary_edges)}")
    pairs = np.sort(np.asarray(mesh.boundary_edges[tag], dtype=np.int64).reshape(-1, 2), axis=1)
    wanted = pairs[:, 0] * n + pairs[:, 1]
    ids = np.searchsorted(keys, wanted)
    if np.any(ids >= len(keys)) or np.any(keys[np.minimum(ids, len(keys) - 1)] != wanted):
        raise ValueError(f"{name}: boundary_edges[{tag!r}] holds a pair that is not a mesh edge")
    return ids


def _body_squared(body_force, points):
    """|f|^2 at quadrature points (M, Q, 2)."""
    flat = points.reshape(-1, 2)
    force = np.asarray(body_force(flat) if callable(body_force) else body_force, dtype=float)
    return np.sum(np.broadcast_to(force, flat.shape) ** 2, axis=1).reshape(points.shape[:2])


def _estimate(mesh, stress, young, poisson, plane, prescribed, traction, body_force):
    """(element, jump, exterior) parts of eta_K^2, (M,) each, and the triangles' longest edges."""
    nodes, triangles, area, _, _, _ = triangle_geometry(mesh)
    m, n = len(triangles), len(nodes)
    lam, mu = _lame(young, poisson, plane)
    c = np.broadcast_to(np.minimum(2.0 * mu, 2.0 * mu + 2.0 * lam), (m,))
    p = nodes[triangles]
    along = p[:, [1, 2, 0]] - p                                          # local edge e: vertex e to e + 1
    lengths = np.linalg.norm(along, axis=2)
    diameter = lengths.max(axis=1)
    element = np.zeros(m)
    if body_force is not None:
        bary, weights = triangle_product_rule()
        points = np.einsum("qa,mad->mqd", bary, p)
        element = diameter ** 2 / c * (_body_squared(body_force, points) @ weights) * area

    # sigma_h n on every local edge, outward for the counter-clockwise triangles of triangle_geometry
    normal = np.stack([along[..., 1], -along[..., 0]], axis=2) / lengths[..., None]
    tensor = stress[:, [0, 2, 2, 1]].reshape(m, 2, 2)
    flux = np.einsum("mij,mej->mei", tensor, normal).reshape(3 * m, 2)
    edges, counts, slots = (np.asarray(a) for a in edge_table(triangles, n))
    start = np.concatenate([[0], np.cumsum(counts)[:-1]])
    first = slots[start]
    length = lengths.ravel()[first]

    interior = counts == 2
    one, two = first[interior], slots[start[interior] + 1]
    jump = np.zeros(m)
    stiffer = np.maximum(c[one // 3], c[two // 3])
    term = 0.5 * length[interior] ** 2 / stiffer * np.sum((flux[one] + flux[two]) ** 2, axis=1)
    np.add.at(jump, one // 3, term)
    np.add.at(jump, two // 3, term)

    keys = edges[:, 0].astype(np.int64) * n + edges[:, 1]
    free = np.zeros((len(edges), 2), dtype=bool)
    free[counts == 1] = True
    for tag, component in prescribed:
        free[_edge_ids(mesh, keys, tag, "prescribed_displacement"), component] = False
    applied = np.zeros((len(edges), len(_GAUSS), 2))
    for tag, value in (traction or {}).items():
        ids = _edge_ids(mesh, keys, tag, "traction")
        slot = first[ids]
        outward = normal.reshape(3 * m, 2)[slot]
        if callable(value):
            origin, step = p.reshape(3 * m, 2)[slot], along.reshape(3 * m, 2)[slot]
            points = origin[:, None] + _GAUSS[None, :, None] * step[:, None]
            value = np.asarray(value(points.reshape(-1, 2), np.repeat(outward, len(_GAUSS), axis=0)),
                               dtype=float).reshape(points.shape)
        applied[ids] = value
    outer = np.flatnonzero(counts == 1)
    owner = first[outer] // 3
    mismatch = (applied[outer] - flux[first[outer]][:, None]) ** 2 * free[outer][:, None]
    exterior = np.zeros(m)
    np.add.at(exterior, owner, length[outer] ** 2 / c[owner] * (mismatch.sum(axis=2) @ _WEIGHTS))
    return element, jump, exterior, diameter


def _checked_prescribed(prescribed):
    if not isinstance(prescribed, Mapping) or not prescribed:
        raise ValueError("prescribed_displacement must map (boundary edge tag, component) to displacements")
    for key in prescribed:
        if not (isinstance(key, tuple) and len(key) == 2 and isinstance(key[0], str) and key[1] in (0, 1)
                and not isinstance(key[1], (bool, np.bool_))):
            raise ValueError("prescribed_displacement keys must be (boundary edge tag, component 0 or 1): node numbers "
                             f"change with every mesh; got {key!r}")


def solve_elasticity_adaptive(mesher, *, youngs_modulus, poisson_ratio, plane, prescribed_displacement, traction=None,
                              body_force_density=None, relative_tolerance=1e-1, node_count_limit=50_000,
                              iteration_limit=30, marking_fraction=0.5, on_iteration=None):
    """Solve 2D isotropic linear elasticity on adaptively remeshed P1 triangles, in SI.

    mesher(size_fn) returns a mesh that galerkin.from_mesher accepts: mesher(None) the first, then meshes whose
    triangles near (x, y) are no larger than size_fn(x, y) (target edge lengths in m, arrays in and out), as
    meshine.generate(..., size_fn=size_fn) does. The physical arguments are those of
    galerkin.elasticity.solve_elasticity with element_order=1: youngs_modulus (Pa) and poisson_ratio, numbers or
    {region name: value}; plane "stress" or "strain"; prescribed_displacement {(boundary edge tag, component 0 or
    1): m, a number or a callback(points (Q, 2)) -> (Q,)}, by tag only, since node numbers change; traction
    {boundary edge tag: (2,) Pa or callable(points, outward_normals) -> (Q, 2)}; body_force_density (2,) N/m^3 or
    callable(points) -> (Q, 2).

    The loop stops after the first solve whose estimated relative energy error is at most relative_tolerance, or
    whose mesh has at least node_count_limit nodes, or after iteration_limit solves. Between solves, Doerfler
    marking with marking_fraction (0 < theta <= 1) picks the triangles; the next size is half the longest edge
    there and the longest edge elsewhere. Returns an AdaptiveElasticityResult. on_iteration(result) is called
    after every solve. P2 elements, thermal strain, contact, nonlinear materials, coarsening and JAX/PyTorch
    values are not supported. The estimate is of the energy error: at a re-entrant corner or a point load the
    stress itself has no finite limit. A str for a quantity raises TypeError.
    """
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("prescribed_displacement", prescribed_displacement),
                        ("body_force_density", body_force_density), ("relative_tolerance", relative_tolerance),
                        ("node_count_limit", node_count_limit), ("iteration_limit", iteration_limit),
                        ("marking_fraction", marking_fraction)):
        refuse_text(name, value)
    refuse_tagged_text("traction", traction)
    one_of(plane, PLANES, "plane")
    _checked_prescribed(prescribed_displacement)

    def assess(mesh):
        young = np.asarray(region_property(mesh, youngs_modulus, "youngs_modulus", positive=True), dtype=float)
        poisson = np.asarray(region_property(mesh, poisson_ratio, "poisson_ratio", lower=-1.0, upper=0.5), dtype=float)
        solved = solve_elasticity(mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, plane=plane,
                                  prescribed_displacement=prescribed_displacement, traction=traction,
                                  body_force_density=body_force_density)
        solved_at = time.perf_counter()
        element, jump, exterior, diameter = _estimate(mesh, solved.stress, young, poisson, plane,
                                                      prescribed_displacement, traction, body_force_density)
        nodes, triangles, area, _, _, _ = triangle_geometry(mesh)
        energy = float(np.sum(np.sum(solved.strain * solved.stress, axis=1) * area))
        eta2 = element + jump + exterior

        def result(total, relative, history, reason):
            share = eta2 / total if total > 0 else np.zeros_like(eta2)
            return AdaptiveElasticityResult(mesh, solved.displacement, solved.strain, solved.stress, share, relative,
                                            tuple(history), reason, plane)
        return Assessment(2 * len(nodes), eta2, energy, solved_at, result, nodes[triangles].mean(axis=1), diameter)

    return adaptive_loop(remesher(mesher), assess, relative_tolerance=relative_tolerance, node_count_limit=node_count_limit,
                         iteration_limit=iteration_limit, marking_fraction=marking_fraction, on_iteration=on_iteration)
