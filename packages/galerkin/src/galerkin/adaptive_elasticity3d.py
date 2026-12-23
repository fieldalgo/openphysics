# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Adaptive refinement for 3D linear elasticity on P1 tetrahedra: residual estimate, Doerfler marking and
newest-vertex bisection.

``solve_elasticity_adaptive_3d`` solves with ``galerkin.elasticity3d.solve_elasticity_3d``, estimates the energy
error of each tetrahedron and bisects the marked ones, with the Kuhn meshes and bisection of
``galerkin.adaptive3d`` and the marking and stop rules of ``galerkin.adaptive``. See
docs/packages/galerkin/adaptive_elasticity3d.md.

Estimator, for tetrahedron K with longest edge h_K and faces F with longest edge h_F, sigma_h constant on K::

    eta_K^2 = h_K^2/c_K ||f||_K^2
            + 1/2 sum_{F interior} h_F/c_F ||[[sigma_h n]]||_F^2                 (c_F the larger c)
            +     sum_{F exterior} h_F/c_K ||(t - sigma_h n) on the free components||_F^2

c is the smallest eigenvalue of the elastic law on symmetric tensors, min(2 mu, 2 mu + 3 lambda). The free
components of an exterior face are those without a prescribed displacement; t is the traction there, zero
without one. Prescribed displacements enter by nodal interpolation and their oscillation is not estimated.
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType
import time

import numpy as np

from ._public import ResultSurface, refuse_tagged_text, refuse_text
from ._tetra_materials import region_property
from .adaptive import Assessment, adaptive_loop
from .adaptive3d import bisector, face_geometry, face_table
from .elasticity3d import solve_elasticity_3d
from .slender_solid3d import slender_solids_reported, warn_slender_solids
from .mesh3d import Mesh3D

__all__ = ["AdaptiveElasticity3DResult", "solve_elasticity_adaptive_3d"]

_EDGES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))


@dataclass(frozen=True)
class AdaptiveElasticity3DResult(ResultSurface):
    """The last iteration of ``solve_elasticity_adaptive_3d`` and the history of all of them.

    mesh: the last mesh (galerkin.Mesh3D). displacement (N, 3) m at its nodes. strain (T, 3, 3) and stress
    (T, 3, 3) Pa, constant on each tetrahedron. error_indicator_share (T,): each tetrahedron's eta_K^2 over the
    sum. relative_error_estimate: eta over the energy norm of the solution, sqrt(integral sigma_h : eps_h).
    history: one ``galerkin.adaptive.AdaptiveIteration`` per solve. reason: why the loop stopped, one of
    ``galerkin.adaptive.STOP_REASONS`` (None in the results given to ``on_iteration`` before the last).
    """
    mesh: Mesh3D
    displacement: np.ndarray
    strain: np.ndarray
    stress: np.ndarray
    error_indicator_share: np.ndarray
    relative_error_estimate: float
    history: tuple
    reason: str | None

    BASIS = "3d"
    UNITS = MappingProxyType({"displacement": "m", "strain": "1", "stress": "Pa", "error_indicator_share": "1",
                              "relative_error_estimate": "1"})


def _face_rule():
    """Barycentric points (9, 3) and weights (sum 1) of the 3 x 3 collapsed Gauss rule, exact to degree 4."""
    x, w = np.polynomial.legendre.leggauss(3)
    x, w = 0.5 * (x + 1.0), 0.5 * w
    a, b = np.meshgrid(x, x, indexing="ij")
    bary = np.stack([(1 - a) * (1 - b), a, (1 - a) * b], axis=-1).reshape(-1, 3)
    return bary, (2.0 * w[:, None] * w[None, :] * (1 - a)).ravel()


def _tag_faces(mesh, tag, name):
    if tag not in mesh.tagged_faces or not len(mesh.tagged_faces[tag]):
        raise ValueError(f"{name}: no exterior face tag {tag!r} on the mesh; tags: {sorted(mesh.tagged_faces)}")
    return np.asarray(mesh.tagged_faces[tag], dtype=np.int64)


def _held(mesh, prescribed):
    """{(node, component): m} of the tag-wise prescribed displacements; two different values at a node are refused."""
    out = {}
    for (tag, component), value in prescribed.items():
        nodes = np.unique(_tag_faces(mesh, tag, "prescribed_displacement"))
        values = np.asarray(value(mesh.nodes[nodes].copy()) if callable(value) else value, dtype=float)
        if values.shape != ((len(nodes),) if callable(value) else ()) or not np.all(np.isfinite(values)):
            raise ValueError(f"prescribed_displacement[{(tag, component)!r}] must be a finite number or a callback of "
                             "the points (Q, 3) that returns finite values of shape (Q,)")
        values = np.broadcast_to(values, (len(nodes),))
        close = 1e-12 * float(np.max(np.abs(values), initial=0.0))
        for node, v in zip(nodes.tolist(), values.tolist()):
            if abs(out.setdefault((node, component), v) - v) > close:
                raise ValueError(f"prescribed_displacement: tag {tag!r} gives node {node} a second, different value")
    return out


def _estimate(mesh, stress, young, poisson, prescribed, traction, body_force):
    """(element, jump, exterior) parts of eta_K^2, (T,) each."""
    nodes, tets = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.tets, dtype=np.int64)
    count, n = len(tets), np.int64(len(nodes))
    lam = young * poisson / ((1.0 + poisson) * (1.0 - 2.0 * poisson))
    mu = young / (2.0 * (1.0 + poisson))
    c = np.broadcast_to(np.minimum(2.0 * mu, 2.0 * mu + 3.0 * lam), (count,))
    p = nodes[tets]
    diameter = np.max([np.linalg.norm(p[:, a] - p[:, b], axis=1) for a, b in _EDGES], axis=0)
    element = np.zeros(count)
    if body_force is not None:
        volume = np.abs(np.linalg.det(p[:, 1:] - p[:, :1])) / 6.0
        element = diameter ** 2 / c * float(np.sum(np.asarray(body_force, dtype=float) ** 2)) * volume

    faces, occurrences = face_table(mesh)                                  # sorted node triples, 4 * tet + local
    normal, area, longest = face_geometry(nodes, faces)
    one = occurrences[:, 0] // 4
    interior = occurrences[:, 1] >= 0
    two = occurrences[interior, 1] // 4
    flux = np.einsum("fij,fj->fi", stress[one], normal)
    jump = np.zeros(count)
    difference = flux[interior] - np.einsum("fij,fj->fi", stress[two], normal[interior])
    term = 0.5 * longest[interior] / np.maximum(c[one[interior]], c[two]) * area[interior] * np.sum(difference ** 2, axis=1)
    np.add.at(jump, one[interior], term)
    np.add.at(jump, two, term)

    # exterior faces with the outward normal: away from the vertex the face omits
    outer = np.flatnonzero(~interior)
    owner = one[outer]
    apex = nodes[tets[owner, occurrences[outer, 0] % 4]]
    inward = np.einsum("fd,fd->f", normal[outer], apex - nodes[faces[outer, 0]]) > 0
    sign = np.where(inward, -1.0, 1.0)[:, None]
    keys = (faces[outer, 0] * n + faces[outer, 1]) * n + faces[outer, 2]
    order = np.argsort(keys)

    def rows(tag, name):
        tri = np.sort(_tag_faces(mesh, tag, name), axis=1)
        wanted = (tri[:, 0] * n + tri[:, 1]) * n + tri[:, 2]
        at = np.minimum(np.searchsorted(keys[order], wanted), len(keys) - 1)
        if np.any(keys[order][at] != wanted):
            raise ValueError(f"{name}: tagged_faces[{tag!r}] holds a face that is not an exterior face")
        return order[at]

    free = np.ones((len(outer), 3), dtype=bool)
    for tag, component in prescribed:
        free[rows(tag, "prescribed_displacement"), component] = False
    bary, weights = _face_rule()
    applied = np.zeros((len(outer), len(weights), 3))
    for tag, value in (traction or {}).items():
        at = rows(tag, "traction")
        if callable(value):
            points = np.einsum("qa,fad->fqd", bary, nodes[faces[outer[at]]])
            outward = np.repeat(sign[at] * normal[outer[at]], len(weights), axis=0)
            value = np.asarray(value(points.reshape(-1, 3), outward), dtype=float).reshape(points.shape)
        applied[at] = value
    mismatch = (applied - (sign * flux[outer])[:, None]) ** 2 * free[:, None]
    exterior = np.zeros(count)
    np.add.at(exterior, owner, longest[outer] / c[owner] * area[outer] * (mismatch.sum(axis=2) @ weights))
    return element, jump, exterior


def _checked_prescribed(prescribed):
    if not isinstance(prescribed, Mapping) or not prescribed:
        raise ValueError("prescribed_displacement must map (exterior face tag, component) to displacements")
    for key in prescribed:
        if not (isinstance(key, tuple) and len(key) == 2 and isinstance(key[0], str) and key[1] in (0, 1, 2)
                and not isinstance(key[1], (bool, np.bool_))):
            raise ValueError("prescribed_displacement keys must be (exterior face tag, component 0, 1 or 2): node "
                             f"numbers change with every mesh; got {key!r}")


def solve_elasticity_adaptive_3d(mesh, *, youngs_modulus, poisson_ratio, prescribed_displacement, traction=None,
                                 body_force_density=None, relative_tolerance=2e-1, node_count_limit=100_000,
                                 iteration_limit=60, marking_fraction=0.5, preconditioner="diagonal",
                                 on_iteration=None):
    """Solve 3D isotropic linear elasticity on adaptively bisected P1 tetrahedra, in SI.

    mesh: the Kuhn subdivision of cells of one axis-aligned grid (``galerkin.box_mesh`` or
    ``galerkin.adaptive3d.kuhn_mesh``); any other mesh raises galerkin.adaptive3d.MeshNotKuhnError. The physical
    arguments are those of galerkin.elasticity3d.solve_elasticity_3d: youngs_modulus (Pa) and poisson_ratio,
    numbers or {region name: value}; prescribed_displacement {(exterior face tag, component 0, 1 or 2): m, a
    number or a callback(points (Q, 3)) -> (Q,)}, by tag only, since node numbers change; traction {exterior face
    tag: (3,) Pa or callable(points, outward_normals) -> (Q, 3)}; body_force_density a constant (3,) N/m^3.

    The loop stops after the first solve whose estimated relative energy error is at most relative_tolerance, or
    whose mesh has at least node_count_limit nodes, or after iteration_limit solves. Between solves, Doerfler
    marking with marking_fraction (0 < theta <= 1) picks tetrahedra, which are bisected once with a conforming
    closure. preconditioner: "diagonal" or "amg", as in solve_elasticity_3d. Returns an
    AdaptiveElasticity3DResult. on_iteration(result) is called after every solve. P2 elements, interfaces, thermal
    strain, contact, nonlinear materials, coarsening and JAX/PyTorch values are not supported. The estimate is of
    the energy error: at a re-entrant edge the stress itself has no finite limit. A str for a quantity raises
    TypeError.
    """
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("prescribed_displacement", prescribed_displacement),
                        ("body_force_density", body_force_density), ("relative_tolerance", relative_tolerance),
                        ("node_count_limit", node_count_limit), ("iteration_limit", iteration_limit),
                        ("marking_fraction", marking_fraction)):
        refuse_text(name, value)
    refuse_tagged_text("traction", traction)
    if not isinstance(mesh, Mesh3D):
        raise ValueError("mesh must be a galerkin.Mesh3D (galerkin.box_mesh or galerkin.adaptive3d.kuhn_mesh)")
    if preconditioner not in ("diagonal", "amg"):
        raise ValueError('preconditioner must be "diagonal" or "amg"')
    _checked_prescribed(prescribed_displacement)

    def assess(current):
        young = region_property(current, youngs_modulus, "youngs_modulus", positive=True)
        poisson = region_property(current, poisson_ratio, "poisson_ratio", positive=False)
        with slender_solids_reported():                     # the mesh that is returned is judged, once
            solved = solve_elasticity_3d(current, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
                                         prescribed_displacement=_held(current, prescribed_displacement),
                                         body_force_density=body_force_density, traction=traction,
                                         preconditioner=preconditioner)
        solved_at = time.perf_counter()
        eta2 = sum(_estimate(current, solved.stress, young, poisson, prescribed_displacement, traction,
                             body_force_density))
        p = current.nodes[current.tets]
        volume = np.abs(np.linalg.det(p[:, 1:] - p[:, :1])) / 6.0
        energy = float(np.sum(np.sum(solved.strain * solved.stress, axis=(1, 2)) * volume))

        def result(total, relative, history, reason):
            share = eta2 / total if total > 0 else np.zeros_like(eta2)
            return AdaptiveElasticity3DResult(current, solved.displacement, solved.strain, solved.stress, share,
                                              relative, tuple(history), reason)
        return Assessment(3 * len(current.nodes), eta2, energy, solved_at, result)

    result = adaptive_loop(bisector(mesh), assess, relative_tolerance=relative_tolerance,
                           node_count_limit=node_count_limit, iteration_limit=iteration_limit,
                           marking_fraction=marking_fraction, on_iteration=on_iteration)
    warn_slender_solids(result.mesh, _held(result.mesh, prescribed_displacement))
    return result
