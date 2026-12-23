# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Adaptive remeshing for 2D steady heat conduction: residual error estimate, Doerfler marking, remesh.

``solve_steady_heat_adaptive`` solves -div(k grad T) = Q on conforming P1 or P2 triangles,
estimates the error of each element with the residual estimator, marks the elements that
carry a fixed share of the estimate (Doerfler marking), asks the caller's mesher for a new
mesh with half the size there, and repeats until the estimate is small enough or a node or
iteration limit is reached. Each iteration solves afresh on its new mesh; no solution is
transferred between meshes.

The mesher is the caller's: a callable that takes a size function ``size_fn(x, y)`` (or
None for the first mesh) and returns a mesh ``galerkin.from_mesher`` accepts. With meshine
that is ``lambda size_fn: meshine.generate(domain, names, size_fn=size_fn)``; galerkin
does not import a mesher. See docs/packages/galerkin/adaptive2d.md.

Estimator, for element K with diameter h_K (its longest edge) and edges E of length h_E::

    eta_K^2 = h_K^2/k_K ||Q + div(k_K grad T_h)||_K^2
            + 1/2 sum_{E interior} h_E/k_E ||[[k grad T_h . n]]||_E^2      (k_E the larger k)
            +     sum_{E insulated} h_E/k_K ||k_K grad T_h . n||_E^2

Volume integrals use the 36-point Duffy product rule (exact to degree 10), edge integrals a
3-point Gauss-Legendre rule (exact for the squared P2 jump). Dirichlet data enter by nodal
interpolation and their oscillation is not part of the estimate.
"""
from __future__ import annotations

from collections.abc import Callable, Mapping
from dataclasses import dataclass
from types import MappingProxyType
import time

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu
from scipy.spatial import cKDTree

from .core.checks import positive_integer, positive_real
from .core.materials import is_per_region, region_property
from .core.quadrature import triangle_product_rule
from .core.triangles import edge_table, triangle_geometry
from .interop import from_mesher
from .mesh import Mesh
from ._public import ResultSurface, refuse_text

__all__ = ["AdaptiveIteration", "AdaptiveSteadyHeatResult", "solve_steady_heat_adaptive"]

#: local edge e of a triangle joins vertices e and (e + 1) % 3 (the order of core.triangles.edge_table)
_LOCAL_EDGES = ((0, 1), (1, 2), (2, 0))
_EDGE_POINTS, _EDGE_WEIGHTS = np.polynomial.legendre.leggauss(3)
_EDGE_POINTS = 0.5 * (_EDGE_POINTS + 1.0)          # on [0, 1]
_EDGE_WEIGHTS = 0.5 * _EDGE_WEIGHTS                 # sum to 1: multiply by the edge length

STOP_REASONS = ("relative tolerance reached", "node count limit reached", "iteration limit reached")


@dataclass(frozen=True)
class AdaptiveIteration:
    """One solve of ``solve_steady_heat_adaptive``: its mesh size, estimate and wall times.

    mesh_node_count: vertices of the mesh; degree_of_freedom_count: unknowns including the prescribed
    ones (P1: the vertices, P2: vertices and edges); relative_error_estimate: the estimate eta
    over the energy norm of the solution, ||k^1/2 grad T_h||; marked_element_count: elements marked for the next
    mesh (0 on the last iteration); mesh_wall_time, solve_wall_time and estimate_wall_time in s.
    """
    mesh_node_count: int
    degree_of_freedom_count: int
    relative_error_estimate: float
    marked_element_count: int
    mesh_wall_time: float
    solve_wall_time: float
    estimate_wall_time: float

    UNITS = MappingProxyType({"mesh_node_count": "1", "degree_of_freedom_count": "1", "relative_error_estimate": "1",
                              "marked_element_count": "1", "mesh_wall_time": "s", "solve_wall_time": "s",
                              "estimate_wall_time": "s"})

    @property
    def units(self):
        """{field: canonical SI unit} of every quantity field (read-only)."""
        return self.UNITS


@dataclass(frozen=True)
class AdaptiveSteadyHeatResult(ResultSurface):
    """The last iteration of ``solve_steady_heat_adaptive`` and the history of all of them.

    mesh: the last mesh (galerkin.Mesh). temperature in K: P1, one value per mesh node; P2,
    the mesh nodes first and then one value per row of ``edges`` (the midpoint of that edge).
    edges: (E, 2) the mesh edges as (low, high) node pairs, P2 only (None for P1).
    heat_flux (M, 2) W/m^2: -k grad T at each triangle's centroid. error_indicator_share (M,):
    each triangle's eta_K^2 over the sum. relative_error_estimate: eta / ||k^1/2 grad T_h|| of
    the last iteration. history: one AdaptiveIteration per solve. reason: why the loop stopped,
    one of ``STOP_REASONS`` (None in the results given to ``on_iteration`` before the last).
    """
    mesh: Mesh
    temperature: np.ndarray
    edges: np.ndarray | None
    heat_flux: np.ndarray
    error_indicator_share: np.ndarray
    relative_error_estimate: float
    history: tuple
    reason: str | None

    BASIS = "planar"
    UNITS = MappingProxyType({"temperature": "K", "heat_flux": "W/m^2", "error_indicator_share": "1",
                              "relative_error_estimate": "1"})


# -- discretization --------------------------------------------------------------------------------

class _Space:
    """P1 or P2 Lagrange space on a checked triangle mesh, with the edge table it needs."""

    def __init__(self, mesh, order):
        nodes, triangles, area, _, _, _ = triangle_geometry(mesh)
        self.mesh, self.order = mesh, order
        self.nodes, self.triangles, self.area = nodes, triangles, area
        n = len(nodes)
        edges, counts, slots = edge_table(triangles, n)
        self.edges, self.counts = np.asarray(edges), np.asarray(counts)
        # element -> edge ids, in local edge order
        edge_of_slot = np.repeat(np.arange(len(self.edges)), self.counts)
        element_edges = np.empty(3 * len(triangles), dtype=np.int64)
        element_edges[np.asarray(slots)] = edge_of_slot
        self.element_edges = element_edges.reshape(-1, 3)
        self.slots = np.asarray(slots)
        if order == 1:
            self.dofs = triangles.astype(np.int64)
            self.size = n
        else:
            self.dofs = np.hstack([triangles.astype(np.int64), n + self.element_edges])
            self.size = n + len(self.edges)
        # constant gradients of the barycentric coordinates, (M, 3, 2)
        p = nodes[triangles]
        b = np.stack([p[:, 1, 1] - p[:, 2, 1], p[:, 2, 1] - p[:, 0, 1], p[:, 0, 1] - p[:, 1, 1]], axis=1)
        c = np.stack([p[:, 2, 0] - p[:, 1, 0], p[:, 0, 0] - p[:, 2, 0], p[:, 1, 0] - p[:, 0, 0]], axis=1)
        self.grad_lambda = np.stack([b, c], axis=-1) / (2.0 * area)[:, None, None]
        lengths = np.linalg.norm(p[:, [1, 2, 0]] - p, axis=2)       # local edge e: vertex e to e + 1
        self.diameter = lengths.max(axis=1)

    def dof_positions(self):
        if self.order == 1:
            return self.nodes
        return np.vstack([self.nodes, 0.5 * (self.nodes[self.edges[:, 0]] + self.nodes[self.edges[:, 1]])])

    def basis(self, bary):
        """Shape values (Q, D) at barycentric points (Q, 3)."""
        if self.order == 1:
            return bary
        lam = bary
        vertex = lam * (2.0 * lam - 1.0)
        edge = np.stack([4.0 * lam[:, a] * lam[:, b] for a, b in _LOCAL_EDGES], axis=1)
        return np.hstack([vertex, edge])

    def gradients(self, bary):
        """Shape gradients (M, Q, D, 2) at barycentric points (Q, 3)."""
        g = self.grad_lambda                                            # (M, 3, 2)
        if self.order == 1:
            return np.broadcast_to(g[:, None, :, :], (len(g), len(bary), 3, 2))
        lam = bary                                                      # (Q, 3)
        vertex = (4.0 * lam - 1.0)[None, :, :, None] * g[:, None, :, :]
        edge = np.stack([4.0 * (lam[:, a][None, :, None] * g[:, None, b, :] + lam[:, b][None, :, None] * g[:, None, a, :])
                         for a, b in _LOCAL_EDGES], axis=2)
        return np.concatenate([vertex, edge], axis=2)

    def laplacians(self):
        """Laplacian of each shape function, (M, D), constant per element (zero for P1)."""
        g = self.grad_lambda
        if self.order == 1:
            return np.zeros((len(g), 3))
        dots = np.einsum("mad,mbd->mab", g, g)
        vertex = 4.0 * np.einsum("maa->ma", dots)
        edge = np.stack([8.0 * dots[:, a, b] for a, b in _LOCAL_EDGES], axis=1)
        return np.hstack([vertex, edge])


def _conductivity(mesh, value):
    k = region_property(mesh, value, "thermal_conductivity", positive=True)
    return np.broadcast_to(np.asarray(k, dtype=float), (len(mesh.triangles),)).copy()


def _source_at(mesh, source, points):
    """Q at quadrature points (M, Q, 2) as (M, Q)."""
    m, q = points.shape[:2]
    if source is None:
        return np.zeros((m, q))
    if callable(source):
        values = np.asarray(source(points.reshape(-1, 2)), dtype=float)
        if values.shape != (m * q,) or not np.all(np.isfinite(values)):
            raise ValueError("heat_source_density callback must return finite values of shape (Q,)")
        return values.reshape(m, q)
    if is_per_region(source):
        values = region_property(mesh, source, "heat_source_density")
        return np.broadcast_to(np.asarray(values, dtype=float)[..., None], (m, q)).copy()
    value = np.asarray(source)
    if value.shape != () or value.dtype.kind not in "iuf" or isinstance(source, (bool, np.bool_)) \
            or not np.isfinite(value):
        raise ValueError("heat_source_density must be a finite number, {region name: number} or a callback")
    return np.full((m, q), float(value))


def _prescribed_dofs(space, prescribed):
    """(dof indices, values) of the prescribed temperatures, by boundary edge tag."""
    mesh, n = space.mesh, len(space.nodes)
    keys = space.edges[:, 0] * n + space.edges[:, 1]
    chosen_nodes, chosen_edges, values_of = [], [], []
    positions = space.dof_positions()
    for tag, value in prescribed.items():
        if tag not in mesh.boundary_edges:
            raise ValueError(f"prescribed_temperature: no boundary edge tag {tag!r} on the mesh; "
                             f"tags: {sorted(mesh.boundary_edges)}")
        pairs = np.sort(np.asarray(mesh.boundary_edges[tag], dtype=np.int64).reshape(-1, 2), axis=1)
        ids = np.searchsorted(keys, pairs[:, 0] * n + pairs[:, 1])
        if np.any(ids >= len(keys)) or np.any(keys[np.minimum(ids, len(keys) - 1)] != pairs[:, 0] * n + pairs[:, 1]):
            raise ValueError(f"prescribed_temperature: boundary_edges[{tag!r}] holds a pair that is not a mesh edge")
        dofs = np.unique(pairs.ravel())
        if space.order == 2:
            dofs = np.concatenate([dofs, n + np.unique(ids)])
        if callable(value):
            v = np.asarray(value(positions[dofs]), dtype=float)
            if v.shape != (len(dofs),) or not np.all(np.isfinite(v)):
                raise ValueError(f"prescribed_temperature[{tag!r}] callback must return finite values of shape (Q,)")
        else:
            v = np.full(len(dofs), _finite_number(value, f"prescribed_temperature[{tag!r}]"))
        chosen_nodes.append(dofs)
        values_of.append(v)
        chosen_edges.append(ids)
    dofs = np.concatenate(chosen_nodes)
    values = np.concatenate(values_of)
    order = np.argsort(dofs, kind="stable")            # a shared corner: the first tag given wins
    dofs, values = dofs[order], values[order]
    first = np.concatenate([[True], dofs[1:] != dofs[:-1]])
    return dofs[first], values[first], np.unique(np.concatenate(chosen_edges))


def _finite_number(value, name):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float, np.integer, np.floating)) \
            or not np.isfinite(float(value)):
        raise ValueError(f"{name} must be a finite number or a callback")
    return float(value)


def _solve(space, k, source, prescribed):
    bary, weights = triangle_product_rule()
    phi = space.basis(bary)                                                     # (Q, D)
    grads = space.gradients(bary)                                               # (M, Q, D, 2)
    area = space.area
    stiffness = np.einsum("q,mqid,mqjd->mij", weights, grads, grads) * (k * area)[:, None, None]
    points = np.einsum("qa,mad->mqd", bary, space.nodes[space.triangles])
    q_values = _source_at(space.mesh, source, points)
    load_local = np.einsum("q,qi,mq->mi", weights, phi, q_values) * area[:, None]
    d = space.dofs
    rows = np.repeat(d, d.shape[1], axis=1).ravel()
    cols = np.tile(d, (1, d.shape[1])).ravel()
    K = sp.csr_array((stiffness.ravel(), (rows, cols)), shape=(space.size, space.size))
    f = np.zeros(space.size)
    np.add.at(f, d.ravel(), load_local.ravel())
    fixed, fixed_values, dirichlet_edges = _prescribed_dofs(space, prescribed)
    free = np.setdiff1d(np.arange(space.size), fixed)
    T = np.zeros(space.size)
    T[fixed] = fixed_values
    if len(free):
        Kff = sp.csc_array(K[free][:, free])
        rhs = f[free] - K[free][:, fixed] @ fixed_values
        T[free] = splu(Kff).solve(rhs)
    return T, q_values, points, dirichlet_edges


def _estimate(space, k, T, q_values, dirichlet_edges):
    """The residual estimator: (element part (M,), edge part (M,), energy ||k^1/2 grad T_h||^2, grad T_h).

    eta_K^2 is the sum of the two parts; grad T_h is at the 36 product-rule points, (M, 36, 2).
    """
    bary, weights = triangle_product_rule()
    area, h = space.area, space.diameter
    local = T[space.dofs]                                                       # (M, D)
    grads = space.gradients(bary)
    grad_t = np.einsum("mqid,mi->mqd", grads, local)                            # (M, Q, 2)
    energy = float(np.sum(np.einsum("q,mqd,mqd->m", weights, grad_t, grad_t) * k * area))
    laplacian = np.einsum("mi,mi->m", space.laplacians(), local)
    residual = q_values + (k * laplacian)[:, None]
    element_part = h ** 2 / k * np.einsum("q,mq->m", weights, residual ** 2) * area
    eta2 = np.zeros(len(element_part))                                         # the edge part

    # edge terms: flux k grad T . n at Gauss points of each occurrence of each edge
    m = len(space.triangles)
    lengths = np.linalg.norm(space.nodes[space.edges[:, 1]] - space.nodes[space.edges[:, 0]], axis=1)
    flux_n = np.empty((3 * m, len(_EDGE_POINTS)))
    for e, (a, b) in enumerate(_LOCAL_EDGES):
        pa, pb = space.nodes[space.triangles[:, a]], space.nodes[space.triangles[:, b]]
        tangent = pb - pa
        normal = np.stack([tangent[:, 1], -tangent[:, 0]], axis=1) / np.linalg.norm(tangent, axis=1)[:, None]
        # outward for a counter-clockwise triangle
        edge_bary = np.zeros((len(_EDGE_POINTS), 3))
        edge_bary[:, a] = 1.0 - _EDGE_POINTS
        edge_bary[:, b] = _EDGE_POINTS
        g = np.einsum("mqid,mi->mqd", space.gradients(edge_bary), local)       # (M, G, 2)
        flux_n[e::3] = k[:, None] * np.einsum("mqd,md->mq", g, normal)
    # group the occurrences by edge: slots are grouped by edge, ascending element within a group
    slots = space.slots
    counts = space.counts
    start = np.concatenate([[0], np.cumsum(counts)[:-1]])
    first = slots[start]
    elem_first = first // 3
    interior = counts == 2
    boundary = counts == 1
    # interior edges: the second occurrence runs the edge the other way; reverse its Gauss points
    second = slots[start[interior] + 1]
    jump = flux_n[first[interior]] + flux_n[second][:, ::-1]
    k_e = np.maximum(k[elem_first[interior]], k[second // 3])
    term = 0.5 * lengths[interior] / k_e * lengths[interior] * (jump ** 2 @ _EDGE_WEIGHTS)
    np.add.at(eta2, elem_first[interior], term)
    np.add.at(eta2, second // 3, term)
    # insulated boundary edges: every boundary edge not prescribed
    insulated = np.zeros(len(space.edges), dtype=bool)
    insulated[boundary] = True
    insulated[dirichlet_edges] = False
    ids = np.flatnonzero(insulated)
    if len(ids):
        occ = first[ids]
        el = occ // 3
        term = lengths[ids] / k[el] * lengths[ids] * (flux_n[occ] ** 2 @ _EDGE_WEIGHTS)
        np.add.at(eta2, el, term)
    return element_part, eta2, energy, grad_t


# -- marking, remeshing and the loop, shared by the adaptive solvers ---------------------------------

def doerfler_marking(eta2, fraction):
    """The fewest elements whose squared indicators sum to ``fraction`` of the total, as a bool array."""
    order = np.argsort(-eta2, kind="stable")
    cumulative = np.cumsum(eta2[order])
    count = int(np.searchsorted(cumulative, fraction * cumulative[-1], side="left")) + 1
    marked = np.zeros(len(eta2), dtype=bool)
    marked[order[:min(count, len(eta2))]] = True
    return marked


def size_function(centroids, diameter, marked):
    """size_fn(x, y): the target of the old triangle whose centroid is nearest (lower index on a tie)."""
    target = np.where(marked, 0.5 * diameter, diameter)
    tree = cKDTree(centroids)
    two = min(2, len(centroids))

    def size_fn(x, y):
        points = np.column_stack([np.asarray(x, dtype=float).ravel(), np.asarray(y, dtype=float).ravel()])
        dist, idx = tree.query(points, k=two)
        if two == 1:
            return target[idx]
        tie = dist[:, 0] == dist[:, 1]
        chosen = np.where(tie, np.minimum(idx[:, 0], idx[:, 1]), idx[:, 0])
        return target[chosen]

    return size_fn


@dataclass(frozen=True)
class Assessment:
    """One solve and its estimate for ``adaptive_loop``: unknowns including the prescribed ones, each element's
    squared indicator, the squared energy norm of the solution, the time at which the solve ended,
    ``result(total, relative, history, reason)`` and, for ``remesher``, each element's centroid and diameter."""
    unknowns: int
    eta2: np.ndarray
    energy: float
    solved_at: float
    result: Callable
    centroids: np.ndarray | None = None
    diameter: np.ndarray | None = None


def remesher(mesher):
    """``next_mesh`` of ``adaptive_loop`` through a caller's ``mesher(size_fn)``."""
    if not callable(mesher):
        raise ValueError("mesher must be a callable mesher(size_fn) returning a mesh")

    def next_mesh(previous, marked):
        start = time.perf_counter()
        mesh = from_mesher(mesher(None if previous is None else
                                  size_function(previous.centroids, previous.diameter, marked)))
        if not isinstance(mesh, Mesh):
            raise ValueError("mesher must return a planar triangle mesh")
        return mesh, time.perf_counter() - start
    return next_mesh


def adaptive_loop(next_mesh, assess, *, relative_tolerance, node_count_limit, iteration_limit, marking_fraction,
                  on_iteration):
    """``next_mesh(None, None)``, ``assess(mesh)`` (an Assessment), then stop, or mark and ask for
    ``next_mesh(assessment, marked)``; the last result. ``next_mesh`` returns the mesh and the seconds it took.
    Checks its own options."""
    if on_iteration is not None and not callable(on_iteration):
        raise ValueError("on_iteration must be None or a callable on_iteration(result)")
    tolerance = positive_real(relative_tolerance, "relative_tolerance")
    node_limit = positive_integer(node_count_limit, "node_count_limit")
    iterations = positive_integer(iteration_limit, "iteration_limit")
    fraction = positive_real(marking_fraction, "marking_fraction")
    if fraction > 1.0:
        raise ValueError("marking_fraction must be in (0, 1]")
    history, a, marked = [], None, None
    while True:
        mesh, mesh_time = next_mesh(a, marked)
        t1 = time.perf_counter()
        a = assess(mesh)
        total = float(np.sum(a.eta2))
        relative = float(np.sqrt(total / a.energy)) if a.energy > 0 else (0.0 if total == 0 else float("inf"))
        reason = None
        if relative <= tolerance:
            reason = STOP_REASONS[0]
        elif len(mesh.nodes) >= node_limit:
            reason = STOP_REASONS[1]
        elif len(history) + 1 >= iterations:
            reason = STOP_REASONS[2]
        marked = None if reason else doerfler_marking(a.eta2, fraction)
        t3 = time.perf_counter()
        history.append(AdaptiveIteration(len(mesh.nodes), a.unknowns, relative,
                                         0 if marked is None else int(marked.sum()), mesh_time, a.solved_at - t1,
                                         t3 - a.solved_at))
        result = a.result(total, relative, history, reason)
        if on_iteration is not None:
            on_iteration(result)
        if reason:
            return result


def solve_steady_heat_adaptive(mesher, *, thermal_conductivity, prescribed_temperature, heat_source_density=None,
                               element_order=1, relative_tolerance=1e-2, node_count_limit=100_000,
                               iteration_limit=30, marking_fraction=0.5, on_iteration=None):
    """Solve -div(k grad T) = Q in 2D on adaptively remeshed P1 or P2 triangles, in SI.

    mesher(size_fn) returns a mesh that galerkin.from_mesher accepts: mesher(None) the first,
    then meshes whose triangles near (x, y) are no larger than size_fn(x, y) (target edge
    lengths in m, arrays in and out), as meshine.generate(..., size_fn=size_fn) does.
    thermal_conductivity: k > 0 in W/(m K), scalar or {region name: k}. prescribed_temperature
    maps boundary edge tags to temperatures in K, a number or a callback(positions (Q, 2) m)
    -> (Q,); where two tags meet, the first given wins; untagged boundary edges are insulated.
    heat_source_density: Q in W/m^3, a number, {region name: Q} or a callback(positions) ->
    (Q,); None is no source. element_order 1 or 2.

    The loop stops after the first solve whose relative estimate is at most
    relative_tolerance, or whose mesh has at least node_count_limit nodes, or after
    iteration_limit solves. Between solves, Doerfler marking with marking_fraction (0 < theta
    <= 1) picks the triangles; the next size is half the diameter there and the diameter
    elsewhere. Returns an AdaptiveSteadyHeatResult. Inward flux, convection, radiation,
    axisymmetric coordinates, nonlinear conductivity and JAX/PyTorch values are not supported.
    A str for a quantity raises TypeError.
    """
    for name, value in (("thermal_conductivity", thermal_conductivity),
                        ("prescribed_temperature", prescribed_temperature),
                        ("heat_source_density", heat_source_density), ("relative_tolerance", relative_tolerance),
                        ("node_count_limit", node_count_limit), ("iteration_limit", iteration_limit),
                        ("marking_fraction", marking_fraction)):
        if not (name == "prescribed_temperature" and isinstance(value, Mapping)):
            refuse_text(name, value)
    if isinstance(prescribed_temperature, Mapping):
        for tag, value in prescribed_temperature.items():
            refuse_text(f"prescribed_temperature[{tag!r}]", value)
    if not isinstance(prescribed_temperature, Mapping) or not prescribed_temperature:
        raise ValueError("prescribed_temperature must map at least one boundary edge tag to a temperature")
    if element_order not in (1, 2) or isinstance(element_order, (bool, np.bool_)):
        raise ValueError("element_order must be 1 or 2")

    def assess(mesh):
        space = _Space(mesh, element_order)
        k = _conductivity(mesh, thermal_conductivity)
        T, q_values, _, dirichlet_edges = _solve(space, k, heat_source_density, prescribed_temperature)
        solved_at = time.perf_counter()
        element_part, edge_part, energy, _ = _estimate(space, k, T, q_values, dirichlet_edges)
        eta2 = element_part + edge_part
        return Assessment(space.size, eta2, energy, solved_at, lambda *outcome: _result(space, k, T, eta2, *outcome),
                          space.nodes[space.triangles].mean(axis=1), space.diameter)

    return adaptive_loop(remesher(mesher), assess, relative_tolerance=relative_tolerance, node_count_limit=node_count_limit,
                         iteration_limit=iteration_limit, marking_fraction=marking_fraction, on_iteration=on_iteration)


def _result(space, k, T, eta2, total, relative, history, reason):
    bary = np.full((1, 3), 1.0 / 3.0)
    centroid_grad = np.einsum("mqid,mi->mqd", space.gradients(bary), T[space.dofs])[:, 0, :]
    share = eta2 / total if total > 0 else np.zeros_like(eta2)
    return AdaptiveSteadyHeatResult(mesh=space.mesh, temperature=T.copy(),
                                    edges=space.edges.copy() if space.order == 2 else None,
                                    heat_flux=-k[:, None] * centroid_grad, error_indicator_share=share,
                                    relative_error_estimate=relative, history=tuple(history), reason=reason)
