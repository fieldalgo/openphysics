# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Quadratic (P2, 10-node) Lagrange tetrahedra for 3D heat on straight-sided meshes.

Internal module, consistent units: not part of galerkin's public API.

Degrees of freedom are the mesh nodes (0..N-1) followed by one per mesh edge (N..N+E-1, the edge
midpoints), the edges sorted by their endpoint pair, as galerkin's 2D quadratic space numbers
them. Element tables are (T, 10): the four vertices, then the edges (v0 v1), (v1 v2), (v2 v0),
(v0 v3), (v1 v3), (v2 v3). A face table is (F, 6): its three vertices, then (v0 v1), (v1 v2),
(v2 v0), keeping the face's winding. Basis functions in barycentric coordinates:
lambda_i (2 lambda_i - 1) at the vertices and 4 lambda_i lambda_j at the edges.

The mesh stays the P1 mesh: straight edges and flat faces. On a curved boundary the geometry is
the polygonal body, as for P1.

The stiffness integrand (a product of two linear gradients) has degree 2 and is integrated by the
symmetric four-point rule, exact for it; the load of a constant source is closed-form, so both are
exact for coefficients constant on each tetrahedron.

``solve_steady_heat`` is the private entry of the solve. Its inputs, their checks and their
refusals are the P1 solver's (``galerkin.thermal3d.solve_steady_heat_3d``): the same helper
functions validate them. Prescribed temperatures are nodal and are taken as linear along an edge:
the mid-edge dof of an edge of an exterior triangle whose three vertices are all prescribed is
fixed at the mean of its endpoints. Two prescribed nodes that span no such triangle (a single
node, a line of nodes) leave the dof between them free. The residual and heat-balance checks are
the P1 solver's, with its constants, on the full dof vector.

Inward flux and convection are constant on a tag, as for P1, and exact on the 6-node faces
(``FACE_LOAD``, ``FACE_MASS``). Every face the validator yields is assembled. A face whose six
dofs are all prescribed loads prescribed rows only: it enters the reactions and the heat-rate
ledger and never a free equation. With natural data the system is solved for the rise above a
reference temperature per connected component (its first prescribed value, or the ambient of a
convecting face), as the P1 solver does, so that a rise far smaller than the temperature keeps
its digits.
"""
from dataclasses import dataclass
from typing import NamedTuple

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components

from ._public import refuse_text
from ._tetra_materials import region_property
from ._thermal3d import element_source, natural_faces, prescribed_nodes
from .core.tets import tet_gradients
from .mesh3d import Mesh3D
from .solver import solve_dirichlet as _solve_dirichlet

_RESIDUAL_TOLERANCE = 1e-10
_BALANCE_TOLERANCE = 1e-10

LOCAL_EDGES = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))
_FACE_EDGES = LOCAL_EDGES[:3]
# the symmetric four-point rule on a tetrahedron, exact to degree 2 (weights 1/4 of the volume)
_A, _B = (5 + 3 * np.sqrt(5.0)) / 20, (5 - np.sqrt(5.0)) / 20
_QUAD_BARY = np.full((4, 4), _B) + (_A - _B) * np.eye(4)
#: the element load of a unit source over the volume: vertices, then edges
_LOAD_WEIGHTS = np.repeat([-1 / 20, 1 / 5], [4, 6])
#: a straight 6-node face per unit area: the integrals of phi_i (the load of a unit flux) and of
#: phi_i phi_j (the exact P2 triangle mass matrix; a vertex and the edge opposite it share -4 / 180)
FACE_LOAD = np.repeat([0.0, 1 / 3], [3, 3])
FACE_MASS = np.array([[6, -1, -1, 0, -4, 0],
                      [-1, 6, -1, 0, 0, -4],
                      [-1, -1, 6, -4, 0, 0],
                      [0, 0, -4, 32, 16, 16],
                      [-4, 0, 0, 16, 32, 16],
                      [0, -4, 0, 16, 16, 32]]) / 180.0


class Tet10Space(NamedTuple):
    """The P2 degrees of freedom of a ``Mesh3D``: ``edges`` (E, 2) sorted node pairs in sorted
    order, ``cells`` (T, 10) dof table, ``nodes`` N and ``size`` N + E."""
    edges: np.ndarray
    cells: np.ndarray
    nodes: int
    size: int


def space(mesh) -> Tet10Space:
    tets = np.asarray(mesh.tets)
    n = len(mesh.nodes)
    local = np.sort(np.stack([tets[:, list(pair)] for pair in LOCAL_EDGES], axis=1), axis=2)   # (T, 6, 2)
    edges, inverse = np.unique(local.reshape(-1, 2), axis=0, return_inverse=True)
    cells = np.concatenate([tets, n + inverse.reshape(-1, 6)], axis=1)
    return Tet10Space(edges, cells, n, n + len(edges))


def dof_points(mesh, space_) -> np.ndarray:
    """(size, 3) coordinates of every dof: the nodes, then the edge midpoints."""
    nodes = np.asarray(mesh.nodes)
    return np.concatenate([nodes, nodes[space_.edges].mean(axis=1)])


def edge_dofs(space_, pairs) -> np.ndarray:
    """The dof of each node pair of ``pairs`` (..., 2), in either order. Every pair must be an edge
    of the mesh."""
    pairs = np.sort(np.asarray(pairs, dtype=np.int64), axis=-1)
    n = np.int64(space_.nodes)
    keys = space_.edges[:, 0].astype(np.int64) * n + space_.edges[:, 1]              # increasing: edges are sorted
    wanted = pairs[..., 0] * n + pairs[..., 1]
    found = np.searchsorted(keys, wanted)
    if np.any(found >= len(keys)) or np.any(keys[np.minimum(found, len(keys) - 1)] != wanted):
        raise ValueError("a face holds a pair of nodes that is not an edge of the mesh")
    return space_.nodes + found


def lift_faces(space_, faces) -> np.ndarray:
    """(F, 6) dof table of the triangles ``faces`` (F, 3): the vertices, then the edge dofs of
    (v0 v1), (v1 v2), (v2 v0). Every pair must be an edge of the mesh."""
    faces = np.asarray(faces, dtype=np.int64).reshape(-1, 3)
    pairs = np.stack([faces[:, list(pair)] for pair in _FACE_EDGES], axis=1)                      # (F, 3, 2)
    return np.concatenate([faces, edge_dofs(space_, pairs)], axis=1)


def basis(bary) -> np.ndarray:
    """(Q, 10) values of the P2 basis at barycentric points (Q, 4)."""
    lam = np.asarray(bary, dtype=float)
    vertex = lam * (2 * lam - 1)
    edge = np.stack([4 * lam[:, i] * lam[:, j] for i, j in LOCAL_EDGES], axis=1)
    return np.concatenate([vertex, edge], axis=1)


def basis_gradients(grad, bary) -> np.ndarray:
    """(T, Q, 10, 3) gradients of the P2 basis at barycentric points (Q, 4), from the barycentric
    gradients ``grad`` (T, 4, 3)."""
    lam = np.asarray(bary, dtype=float)[None, :, :, None]                         # (1, Q, 4, 1)
    g = grad[:, None, :, :]                                                      # (T, 1, 4, 3)
    vertex = (4 * lam - 1) * g
    edge = [4 * (lam[:, :, j] * g[:, :, i] + lam[:, :, i] * g[:, :, j]) for i, j in LOCAL_EDGES]
    return np.concatenate([np.broadcast_to(vertex, (grad.shape[0], lam.shape[1], 4, 3)),
                           np.stack(edge, axis=2)], axis=2)


def unit_stiffness(mesh) -> np.ndarray:
    """(T, 10, 10) integral of grad phi_i . grad phi_j over each tetrahedron, per unit conductivity."""
    grad, volume = tet_gradients(mesh)
    g = basis_gradients(grad, _QUAD_BARY)
    return np.einsum("t,tqid,tqjd->tij", volume / 4, g, g)


def unit_load(mesh) -> np.ndarray:
    """(T, 10) integral of phi_i over each tetrahedron, per unit source density."""
    return mesh.volumes()[:, None] * _LOAD_WEIGHTS


def lump(space_, values) -> np.ndarray:
    """(N,) node values of a dof vector of rates: each edge dof's value split half to each endpoint,
    so the sum over any set of nodes and the edges between them is kept."""
    values = np.asarray(values)
    out = values[:space_.nodes].copy()
    np.add.at(out, space_.edges[:, 0], 0.5 * values[space_.nodes:])
    np.add.at(out, space_.edges[:, 1], 0.5 * values[space_.nodes:])
    return out


def assemble(space_, local) -> sp.csr_matrix:
    """The (size, size) matrix of element matrices ``local`` (T, 10, 10)."""
    rows = np.repeat(space_.cells, 10, axis=1).ravel()
    cols = np.tile(space_.cells, (1, 10)).ravel()
    return sp.coo_matrix((local.ravel(), (rows, cols)), shape=(space_.size, space_.size)).tocsr()


def boundary_system(space_, samples, dof_labels, offsets):
    """The convection matrix, the outward prescribed heat rate and the ambient load of the natural
    faces (``natural_faces``'s samples), per dof: the P2 counterparts of the P1 solver's."""
    n = space_.size
    outward = np.zeros(n)
    ambient = np.zeros(n)
    robin = sp.csr_matrix((n, n))
    for kind, faces, area, value in samples:
        lifted = lift_faces(space_, faces)
        if kind == "inward_heat_flux":
            np.add.at(outward, lifted, -value * area[:, None] * FACE_LOAD)
            continue
        h, temperature = value
        if h == 0:
            continue
        weighted_area = h * area
        np.add.at(ambient, lifted,
                  (weighted_area * (temperature - offsets[dof_labels[lifted[:, 0]]]))[:, None] * FACE_LOAD)
        entries = weighted_area[:, None, None] * FACE_MASS
        robin += sp.coo_matrix((entries.ravel(), (np.repeat(lifted, 6, axis=1).ravel(),
                                                   np.tile(lifted, (1, 6)).ravel())), shape=(n, n))
    return robin, outward, ambient


def _reference_temperatures(count, labels, prescribed, samples):
    """One reference temperature per connected component, and which components are anchored: the
    P1 solver's rule (the first prescribed value, else the ambient of a convecting face)."""
    anchored = np.zeros(count, dtype=bool)
    offsets = np.zeros(count)
    for node, value in prescribed.items():
        component = labels[node]
        if not anchored[component]:
            offsets[component] = value
            anchored[component] = True
    for kind, faces, _, value in samples:
        if kind == "convection" and value[0] > 0:
            components = np.unique(labels[faces[:, 0]])
            unanchored = components[~anchored[components]]
            offsets[unanchored] = value[1]
            anchored[unanchored] = True
    return offsets, anchored


def prescribed_dofs(space_, exterior_faces, prescribed, edge_values=None) -> dict:
    """{dof: temperature}: the prescribed nodes, and the mid-edge dof of every edge of an exterior
    triangle whose three vertices are prescribed, at the mean of its endpoints (data linear along
    the edge). ``edge_values`` {(i, j): T} gives such an edge its own value instead (private: data
    that is not linear along an edge)."""
    fixed = dict(prescribed)
    if not prescribed:
        return fixed
    member = np.zeros(space_.nodes, dtype=bool)
    member[list(prescribed)] = True
    faces = np.asarray(exterior_faces)
    full = faces[member[faces].all(axis=1)]
    values = np.zeros(space_.nodes)
    values[list(prescribed)] = list(prescribed.values())
    for dof in np.unique(lift_faces(space_, full)[:, 3:]).tolist():
        a, b = space_.edges[dof - space_.nodes]
        fixed[dof] = 0.5 * (values[a] + values[b])
    for (a, b), value in (edge_values or {}).items():
        dof = int(edge_dofs(space_, [a, b]))
        if dof not in fixed:
            raise ValueError(f"edge ({a}, {b}) is not an edge of a fully prescribed exterior face")
        fixed[dof] = float(value)
    return fixed


@dataclass(frozen=True, eq=False)
class Tet10Heat:
    """The quadratic solve: ``full_*`` arrays hold every dof (nodes, then edges); the others are the
    P1 result's shapes: ``temperature`` the vertex values (N,), the rates (N,) W lumped by ``lump``,
    ``heat_flux`` (T, 3) W/m^2 at each tetrahedron's centroid. The reaction is positive into the
    domain and zero at free dofs. ``unknowns`` counts the free dofs."""
    space: Tet10Space
    full_temperature: np.ndarray
    temperature: np.ndarray
    heat_flux: np.ndarray
    full_generated_heat_rate: np.ndarray
    full_reaction_heat_rate: np.ndarray
    full_residual_heat_rate: np.ndarray
    full_outward_prescribed_heat_rate: np.ndarray
    full_outward_convective_heat_rate: np.ndarray
    generated_heat_rate: np.ndarray
    reaction_heat_rate: np.ndarray
    residual_heat_rate: np.ndarray
    outward_prescribed_heat_rate: np.ndarray
    outward_convective_heat_rate: np.ndarray
    thermal_conductivity: np.ndarray
    heat_source_density: np.ndarray
    relative_conservation_residual: float
    prescribed_dofs: np.ndarray
    unknowns: int


def solve_steady_heat(mesh, *, thermal_conductivity, prescribed_temperature, heat_source_density=None,
                      inward_heat_flux=None, convection=None, prescribed_edge_temperature=None) -> Tet10Heat:
    """Solve -div(k grad T) = Q with prescribed temperatures, inward flux and convection on the
    10-node space of ``mesh``.

    The inputs are ``solve_steady_heat_3d``'s (SI numbers; ``thermal_conductivity`` and
    ``heat_source_density`` constant on each tetrahedron; ``prescribed_temperature`` {exterior node:
    K}; ``inward_heat_flux`` {exterior face tag: W/m^2}; ``convection`` {exterior face tag:
    (h W/(m^2 K), ambient K)}). ``prescribed_edge_temperature`` {(i, j): K} is private: the value of the mid-edge dof of a
    fully prescribed exterior face's edge when the data is not linear along it. Raises ValueError as
    the P1 solver does, in its words, and on a failed residual or heat-balance check."""
    for name, value in (("thermal_conductivity", thermal_conductivity),
                        ("prescribed_temperature", prescribed_temperature),
                        ("heat_source_density", heat_source_density), ("inward_heat_flux", inward_heat_flux),
                        ("convection", convection)):
        refuse_text(name, value)
    if not isinstance(mesh, Mesh3D):
        raise TypeError("solve_steady_heat takes a galerkin.Mesh3D (use from_mesher)")
    k = region_property(mesh, thermal_conductivity, "thermal_conductivity", positive=True)
    source = element_source(mesh, 0.0 if heat_source_density is None else heat_source_density)
    exterior_faces = mesh.boundary_faces()
    prescribed = prescribed_nodes(mesh, exterior_faces, prescribed_temperature)
    pairs = mesh.tets[:, [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]].reshape(-1, 2)
    graph = sp.coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(mesh.num_nodes,) * 2)
    samples = list(natural_faces(mesh, exterior_faces, prescribed, inward_heat_flux, convection))
    count, labels = connected_components(graph, directed=False)
    offsets, anchored = _reference_temperatures(count, labels, prescribed, samples)
    shifted = bool(samples)
    if not anchored.all():
        raise ValueError("each connected component of the mesh needs a Dirichlet node or positive convection; "
                         f"components {np.flatnonzero(~anchored).tolist()} have neither")
    space_ = space(mesh)
    dof_labels = np.concatenate([labels, labels[space_.edges[:, 0]]])
    fixed_values = prescribed_dofs(space_, exterior_faces, prescribed, prescribed_edge_temperature)
    fixed = np.array(sorted(fixed_values), dtype=int)
    stiffness = assemble(space_, k[:, None, None] * unit_stiffness(mesh))
    load = np.zeros(space_.size)
    np.add.at(load, space_.cells, source[:, None] * unit_load(mesh))
    robin, outward, ambient = boundary_system(space_, samples, dof_labels, offsets)
    dof_offsets = offsets[dof_labels]
    rhs = load
    if samples:
        rhs = load - outward + ambient
        stiffness = stiffness + robin
    if not (np.all(np.isfinite(stiffness.data)) and np.all(np.isfinite(rhs))):
        raise ValueError("assembled heat system exceeds floating-point range")
    values = np.array([fixed_values[d] for d in fixed.tolist()])
    try:
        increment = _solve_dirichlet(stiffness, rhs, {tuple(fixed.tolist()): values - dof_offsets[fixed]
                                                      if shifted else values})
    except (RuntimeError, ValueError) as exc:
        raise ValueError("singular or ill-conditioned constrained heat system") from exc
    temperature = increment
    if shifted:
        temperature = increment + dof_offsets
        temperature[fixed] = values
    residual = stiffness @ increment - rhs
    if not (np.all(np.isfinite(temperature)) and np.all(np.isfinite(residual))):
        raise ValueError("nonfinite heat solution or residual")
    free = np.setdiff1d(np.arange(space_.size), fixed)
    nodal_scale = abs(stiffness) @ np.abs(increment) + np.abs(rhs)
    scale = max(float(np.linalg.norm(nodal_scale, np.inf)), np.finfo(float).tiny)
    if len(free) and np.linalg.norm(residual[free], np.inf) > _RESIDUAL_TOLERANCE * scale:
        raise ValueError("heat solve failed the normalized free residual tolerance")
    reaction = np.zeros(space_.size)
    reaction[fixed] = residual[fixed]
    convective = robin @ increment - ambient
    rates = (load, reaction, -outward, -convective)
    balance_scale = max(sum(float(np.abs(rate).sum()) for rate in rates), np.finfo(float).tiny)
    balance_error = abs(sum(float(rate.sum()) for rate in rates)) / balance_scale
    if not np.isfinite(balance_scale) or not np.isfinite(balance_error) or balance_error > _BALANCE_TOLERANCE:
        raise ValueError("heat solve failed the normalized heat balance tolerance")
    centroid = basis_gradients(tet_gradients(mesh)[0], np.full((1, 4), 0.25))[:, 0]       # (T, 10, 3)
    flux = -k[:, None] * np.einsum("tid,ti->td", centroid, temperature[space_.cells])
    return Tet10Heat(space_, temperature, temperature[:space_.nodes].copy(), flux, load, reaction, residual,
                     outward, convective, lump(space_, load), lump(space_, reaction), lump(space_, residual),
                     lump(space_, outward), lump(space_, convective), k, source, balance_error, fixed, len(free))
