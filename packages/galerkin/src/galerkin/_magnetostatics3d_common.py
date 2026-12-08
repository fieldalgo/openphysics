# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What the 3D magnetostatics and eddy-current solvers share: the edge numbering of a tetrahedron,
the Whitney integrals and curls, flux-wall faces, the tree-cotree gauge, region masks, the
permeability input and the current load.

Package-private: galerkin.magnetostatics3d and galerkin.eddy_current3d import these names so that
neither reads the other's private helpers. Moved unchanged from galerkin.magnetostatics3d.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp
from scipy.constants import mu_0
from scipy.sparse.csgraph import breadth_first_order, connected_components, depth_first_order

from .core.checks import real_array
from .core.spaces import TET_LOCAL_EDGES, EdgeSpace3D, edge_ids
from .core.tets import tet_gradients
from .mesh3d import Mesh3D

EDGE_TAILS = np.array([e[0] for e in TET_LOCAL_EDGES])
EDGE_HEADS = np.array([e[1] for e in TET_LOCAL_EDGES])
# The 6-point Gauss-Legendre rule of the wall line integrals (magnetostatics3d and its live path).
EDGE_LINE_GAUSS = np.polynomial.legendre.leggauss(6)


def face_edges(space: EdgeSpace3D, faces) -> np.ndarray:
    faces = np.asarray(faces, dtype=int).reshape(-1, 3)
    if not len(faces):
        return np.zeros(0, dtype=int)
    pairs = np.concatenate([faces[:, [0, 1]], faces[:, [0, 2]], faces[:, [1, 2]]])
    return np.unique(edge_ids(space, np.unique(np.sort(pairs, axis=1), axis=0)))


def wall_faces(mesh: Mesh3D, flux_walls) -> np.ndarray:
    if isinstance(flux_walls, str):
        raise TypeError("flux_walls must be a collection of face tag names, not a str")
    names = list(flux_walls)
    missing = [n for n in names if n not in mesh.tagged_faces]
    if missing:
        raise ValueError(f"flux_walls names no tagged faces: {missing!r}; the mesh has "
                         f"{sorted(mesh.tagged_faces)!r}")
    if not names:
        return np.zeros((0, 3), dtype=int)
    return np.concatenate([mesh.tagged_faces[n] for n in names])


def whitney_integrals(g, vol, signs):
    """int_T W_e dV = V (grad lam_j - grad lam_i)/4 with the edge sign: (T, 6, 3)."""
    return (0.25 * vol)[:, None, None] * (g[:, EDGE_HEADS, :] - g[:, EDGE_TAILS, :]) * signs[:, :, None]


def curls(g, signs):
    """curl W_e = 2 grad lam_i x grad lam_j with the edge sign: (T, 6, 3)."""
    return 2.0 * np.cross(g[:, EDGE_TAILS, :], g[:, EDGE_HEADS, :]) * signs[:, :, None]


@dataclass(frozen=True)
class MagnetostaticGauge:
    """The tree-cotree split of one mesh and wall set.

    wall_edges: edges on flux walls (prescribed); tree_edges: the spanning tree, set to zero;
    cotree_edges: the unknowns. label: node -> vertex of the gauge graph (a free node keeps a vertex
    of its own, each connected wall is one vertex); kernel_dimension = number of vertices - 1 =
    len(tree_edges). incidence: (free edges x vertices) gradient matrix, the kernel basis used by
    the compatibility check.
    """
    wall_edges: np.ndarray
    tree_edges: np.ndarray
    cotree_edges: np.ndarray
    free_edges: np.ndarray
    label: np.ndarray
    num_vertices: int
    wall_components: int
    incidence: sp.csr_array

    @property
    def kernel_dimension(self) -> int:
        return self.num_vertices - 1


def gauge(space: EdgeSpace3D, wall_faces, tree="bfs", merged_edges=None) -> MagnetostaticGauge:
    """Tree-cotree split. ``merged_edges``: further edges whose endpoints join one super node (the
    edges of conducting tetrahedra in an eddy-current problem, where sigma removes the kernel)."""
    mesh = space.mesh
    n = mesh.num_nodes
    wall_edges = face_edges(space, wall_faces)
    extra = np.zeros(0, dtype=int) if merged_edges is None else np.unique(np.asarray(merged_edges, dtype=int))
    join = np.union1d(wall_edges, extra)
    super_nodes = np.unique(space.edges[join]) if len(join) else np.zeros(0, dtype=int)
    label = np.arange(n)
    ncomp = 0
    if len(super_nodes):
        je = space.edges[join]
        graph = sp.coo_array((np.ones(len(je)), (je[:, 0], je[:, 1])), shape=(n, n)).tocsr()
        _, comp = connected_components(graph, directed=False)
        # renumber the components of the joined nodes only
        _, joined_comp = np.unique(comp[super_nodes], return_inverse=True)
        ncomp = int(joined_comp.max()) + 1
        free_nodes = np.setdiff1d(np.arange(n), super_nodes)
        label = np.empty(n, dtype=int)
        label[free_nodes] = np.arange(len(free_nodes))
        label[super_nodes] = len(free_nodes) + joined_comp
        nv = len(free_nodes) + ncomp
    else:
        nv = n
    is_wall = np.zeros(space.num_edges, dtype=bool)
    is_wall[wall_edges] = True
    free_edges = np.flatnonzero(~is_wall)
    u, v = label[space.edges[free_edges, 0]], label[space.edges[free_edges, 1]]
    keep = u != v
    cand, cu, cv = free_edges[keep], u[keep], v[keep]
    lo, hi = np.minimum(cu, cv), np.maximum(cu, cv)
    key = lo.astype(np.int64) * nv + hi
    _, first = np.unique(key, return_index=True)
    cand, lo, hi = cand[first], lo[first], hi[first]
    graph = sp.coo_array((cand + 1.0, (lo, hi)), shape=(nv, nv)).tocsr()
    graph = (graph + graph.T).tocsr()
    root = nv - 1 if ncomp else 0
    if tree == "bfs":
        order, pred = breadth_first_order(graph, root, directed=False, return_predecessors=True)
    elif tree == "dfs":
        order, pred = depth_first_order(graph, root, directed=False, return_predecessors=True)
    else:
        raise ValueError(f"tree must be 'bfs' or 'dfs', got {tree!r}")
    if len(order) != nv:
        raise ValueError(f"the gauge graph is disconnected: {nv - len(order)} of {nv} vertices "
                         "unreachable from the root (a mesh in several pieces)")
    child = order[1:]
    parent = pred[child]
    if len(child):
        tree_edges = np.sort(np.asarray(graph[parent, child]).ravel().astype(np.int64) - 1)
    else:                                      # a single vertex: nothing to fix
        tree_edges = np.zeros(0, dtype=np.int64)
    is_tree = np.zeros(space.num_edges, dtype=bool)
    is_tree[tree_edges] = True
    cotree = np.flatnonzero(~is_wall & ~is_tree)
    fe = space.edges[free_edges]
    m = len(free_edges)
    rows = np.concatenate([np.arange(m), np.arange(m)])
    cols = np.concatenate([label[fe[:, 1]], label[fe[:, 0]]])
    vals = np.concatenate([np.ones(m), -np.ones(m)])
    inc = sp.coo_array((vals, (rows, cols)), shape=(m, nv)).tocsr()
    inc.sum_duplicates()
    return MagnetostaticGauge(wall_edges, tree_edges, cotree, free_edges, label, nv, ncomp, inc)


def region_mask(mesh: Mesh3D, regions) -> np.ndarray:
    if isinstance(regions, str):
        regions = [regions]
    regions = list(regions)
    if mesh.regions is None or mesh.region_names is None:
        raise ValueError("the mesh carries no named regions")
    unknown = [r for r in regions if r not in mesh.region_names]
    if unknown:
        raise ValueError(f"unknown regions {unknown!r}; the mesh has {mesh.region_names!r}")
    ids = [mesh.region_names.index(r) for r in regions]
    return np.isin(mesh.regions, ids)


def reluctivity(mesh, relative_permeability):
    if isinstance(relative_permeability, dict):
        raise TypeError("relative_permeability: a scalar or a per-tetrahedron array "
                        "(region_permeability builds one from region names)")
    try:
        mur = real_array(relative_permeability, "relative_permeability")
    except ValueError as err:
        raise ValueError(f"relative_permeability must be finite and positive ({err})") from None
    if mur.ndim == 0:
        mur = np.full(mesh.num_tets, float(mur))
    if mur.shape != (mesh.num_tets,):
        raise ValueError(f"relative_permeability must be a scalar or shape ({mesh.num_tets},), got "
                         f"{mur.shape}")
    if not (np.all(np.isfinite(mur)) and np.all(mur > 0)):
        raise ValueError("relative_permeability must be finite and positive")
    return mur, 1.0 / (mu_0 * mur)


def current_load(space, J):
    g, vol = tet_gradients(space.mesh)
    I = whitney_integrals(g, vol, space.signs)
    Jm = real_array(J, "current_density")
    if Jm.ndim == 2:
        Jm = Jm[:, :, None]
    if Jm.shape[:2] != (space.mesh.num_tets, 3):
        raise ValueError(f"current_density must be (T, 3) or (T, 3, k) with T = {space.mesh.num_tets}")
    vals = np.einsum("ted,tdk->tek", I, Jm)
    b = np.zeros((space.num_edges, Jm.shape[2]))
    for k in range(Jm.shape[2]):
        b[:, k] = np.bincount(space.tet_edges.ravel(), weights=vals[:, :, k].ravel(),
                              minlength=space.num_edges)
    return b
