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

from ._pivot_check import clearly_regular as _clearly_regular
from .core.checks import real_array
from .core.dissection import cross_section, dissected_factor, nested_dissection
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


def curlcurl_product(space, curls, weight, a):
    """``(curl-curl matrix) @ a`` for the edge values a (E, k), summed from the flux density of each tetrahedron; ``weight``
    is ``nu V``. The assembled matrix carries the rounding of the largest reluctivity in every entry, this does not."""
    flux = np.einsum("tek,ted->tdk", a[space.tet_edges], curls) * weight[:, None, None]
    out = np.zeros_like(a, dtype=float)
    np.add.at(out, space.tet_edges, np.einsum("ted,tdk->tek", curls, flux))
    return out


def rounding_dominates(reluctivity) -> bool:
    """Whether the ratio of the permeabilities (above 4,500) lets the rounding of the assembled matrix reach 1e-12 of B."""
    return 2.0 ** -52 * float(reluctivity.max() / reluctivity.min()) > 1e-12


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


# ----------------------------------------------------------------------------- nonlinear B-H (moved from magnetostatics3d,
# unchanged, so that the 3D transient engine shares one implementation)

#: Newton stops at the first iterate whose free residual (max-norm over the load scale) and Newton
#: correction (max-norm over max |a|) are both at most this; the rule of galerkin.magnetostatics.
NEWTON_TOLERANCE = 1e-10
ARMIJO = 1e-4
HALVINGS = 30
#: the line search's round-off regime: when the Armijo decrease it asks for, ARMIJO |slope|, is at most this
#: times the functional's scale |a.K0 a / 2| + |W| + |b . a|, the energy cannot tell a decrease from rounding. If the
#: Armijo halvings then all fail, a trial is accepted when its free residual is below the current one; convergence is
#: still decided only by NEWTON_TOLERANCE. Chosen after a Frohlich case that stalled with a free residual of
#: 1.65e-10 and a slope of 1.3e-13 times the scale (energy noise about 1e-13 times the scale).
ROUNDOFF = 1e-12


class NonlinearMaterial3D:
    """Nonlinear tetrahedra: B = curl A is constant on each, so every integral below is exact.

    Functional: 1/2 a.K0 a + sum_T V_T [w(|B_T|) - nu0_T |B_T|^2/2] - b.a, K0 the curl-curl matrix
    with the curves' initial reluctivity nu0 on these tetrahedra.
    """

    def __init__(self, space, curves, tets, vol, curls):
        self.space, self.tets = space, tets
        self.vol, self.curls = vol[tets], curls[tets]            # (n,), (n, 6, 3)
        self.edges = space.tet_edges[tets]
        self.groups = curves                                       # [(B-H law, local index array)]
        self.nu0 = np.empty(len(tets))
        for law, local in curves:
            self.nu0[local] = law.nu0()

    def state(self, a):
        B = np.einsum("te,ted->td", a[self.edges], self.curls)
        size = np.linalg.norm(B, axis=1)
        H, dH, w = (np.empty_like(size) for _ in range(3))
        for law, local in self.groups:
            H[local], dH[local], w[local] = law.h(size[local]), law.dh(size[local]), law.w(size[local])
        nu = np.where(size > 0, H / np.where(size > 0, size, 1.0), dH)
        return B, size, H, dH, w, nu

    def force(self, st):
        B, _, _, _, _, nu = st
        local = (self.vol * (nu - self.nu0))[:, None] * np.einsum("ted,td->te", self.curls, B)
        return np.bincount(self.edges.ravel(), weights=local.ravel(), minlength=self.space.num_edges)

    def tangent(self, st):
        B, size, _, dH, _, nu = st
        unit = np.where(size[:, None] > 0, B / np.where(size > 0, size, 1.0)[:, None], 0.0)
        D = (nu - self.nu0)[:, None, None] * np.eye(3)[None] + (dH - nu)[:, None, None] * np.einsum(
            "tk,tl->tkl", unit, unit)
        local = self.vol[:, None, None] * np.einsum("tek,tkl,tfl->tef", self.curls, D, self.curls)
        rows = np.repeat(self.edges, 6, axis=1).ravel()
        cols = np.tile(self.edges, (1, 6)).ravel()
        n = self.space.num_edges
        return sp.coo_array((local.ravel(), (rows, cols)), shape=(n, n)).tocsr()

    def energy(self, st):
        _, size, _, _, w, _ = st
        return float(np.sum(self.vol * (w - 0.5 * self.nu0 * size * size)))

    def coenergy(self, st):
        _, size, H, _, _, _ = st
        ws = np.empty_like(size)
        for law, local in self.groups:
            ws[local] = law.coenergy(size[local], H[local])
        return float(np.sum(self.vol * ws))


def material_tets(mesh, magnetic_material, mur):
    from ._bh_laws import material_law
    from .magnetostatics import BHCurve, FrohlichBH
    if not isinstance(magnetic_material, dict) or not magnetic_material:
        raise ValueError("magnetic_material must map region names to FrohlichBH or BHCurve curves")
    curves, tets = [], []
    taken = np.zeros(mesh.num_tets, dtype=bool)
    offset = 0
    for name, curve in magnetic_material.items():
        if not isinstance(curve, (FrohlichBH, BHCurve)):
            raise ValueError(f"magnetic_material[{name!r}] must be a FrohlichBH or a BHCurve")
        mask = region_mask(mesh, name)
        if np.any(mur[mask] != 1.0):
            raise ValueError(f"region {name!r} has both a relative_permeability and a magnetic_material")
        if np.any(taken & mask):
            raise ValueError(f"region {name!r} is named twice in magnetic_material")
        taken |= mask
        ids = np.flatnonzero(mask)
        curves.append((material_law(curve), offset + np.arange(len(ids))))
        tets.append(ids)
        offset += len(ids)
    return curves, np.concatenate(tets)


def line_search(a, step, *, slope, current, relative, count, energy, free_residual, scale, armijo=ARMIJO,
                halvings=HALVINGS, roundoff=ROUNDOFF):
    """(trial a + fraction step, fraction) of a Newton iterate.

    First the Armijo halvings on the energy functional (``energy(x)``), with the bailout for a slope at the
    rounding of ``current``. If they all fail and the decrease they ask for, ARMIJO |slope|, is at most
    ROUNDOFF times the functional's scale (``scale()``), the energy cannot tell a decrease from rounding: the
    halvings run again and accept the first trial whose free residual (``free_residual(x)``) is below
    ``relative``. Otherwise, or if none is below, the solve is refused. The step is never a convergence exit:
    the caller's NEWTON_TOLERANCE test decides convergence.
    """
    fraction = 1.0
    for _ in range(halvings):
        trial = a + fraction * step
        value = energy(trial)
        if value <= current + armijo * fraction * slope or abs(slope) <= 1e-13 * max(abs(current), 1e-300):
            return trial, fraction
        fraction *= 0.5
    if not armijo * abs(slope) <= roundoff * scale():
        raise ValueError(f"the line search found no decrease of the energy after {halvings} halvings "
                         f"at Newton iteration {count}")
    fraction = 1.0                     # round-off regime: the free residual decides instead
    for _ in range(halvings):
        trial = a + fraction * step
        if free_residual(trial) < relative:
            return trial, fraction
        fraction *= 0.5
    raise ValueError(f"the line search found no decrease of the energy or the free residual after "
                     f"{halvings} halvings at Newton iteration {count}")


def check_driven_metal(mesh, sigma, walls, conductors):
    """Refuse solid conductors whose port current would not be that of their terminals. ``conductors`` is
    ``{label: (mask, terminals)}``, ``walls`` the (F, 3) flux-wall faces.

    The unit potential of a conductor is solved in its own regions and is zero elsewhere; it must be zero on the terminals of
    the others, and other metal in contact is held at 0 V where it meets a flux wall. So refused: terminals of one conductor
    on the metal of another, or sharing nodes with it (each of two copper bars side by side had a fifth of its resistance),
    and metal in contact that meets a flux wall off the terminals of the others. Conductors joined only away from their
    terminals are right: their second terminals are one 0 V."""
    tets, n = np.asarray(mesh.tets, dtype=np.int64), mesh.num_nodes

    def pieces(mask):
        metal = tets[mask]
        links = (np.ones(3 * len(metal)), (np.repeat(metal[:, 0], 3), metal[:, 1:].ravel()))
        return connected_components(sp.coo_array(links, shape=(n, n)), directed=False)[1]       # of each node

    def keys(faces):
        return np.sort(np.asarray(faces, dtype=np.int64).reshape(-1, 3), axis=1) @ np.array([n * n, n, 1], dtype=np.int64)
    ends = {label: np.unique(np.concatenate([np.ravel(np.asarray(f, dtype=int)) for f in terminals]))
            for label, (_mask, terminals) in conductors.items()}
    own = {}
    for label, (mask, _terminals) in conductors.items():
        body = pieces(mask)
        own[label] = np.isin(body, np.unique(body[ends[label]]))                  # the nodes where its potential is not zero
    labels = list(conductors)
    for k, label in enumerate(labels):
        for other in labels[:k]:
            if own[other][ends[label]].any() or own[label][ends[other]].any():
                raise ValueError(f"{other} and {label} share metal at a terminal: the current of one would pass through the "
                                 "terminal of the other, so there is no resistance of each. Give one piece of metal one entry "
                                 "with two terminals, or leave a gap that does not conduct")
    body = pieces(sigma > 0)
    for label, (mask, _terminals) in conductors.items():
        around = tets[(sigma > 0) & ~(mask & own[label][tets[:, 0]])]        # also another piece of its own regions
        around = around[np.isin(body[around[:, 0]], np.unique(body[ends[label]]))]
        faces = np.concatenate([around[:, list(f)] for f in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3))])
        held = np.setdiff1d(keys(walls), keys(np.concatenate([np.concatenate([np.reshape(f, (-1, 3)) for f in terminals])
                                                              for _mask, terminals in conductors.values()])))
        if np.isin(keys(faces), held).any():
            raise ValueError(f"{label} is in contact with other metal that meets a flux wall: the wall would hold that metal at "
                             "0 V and draw current from the conductor. Make the two one region, end the other metal short of "
                             "the flux walls, or leave a gap that does not conduct")


# -- the factor of the cotree block --------------------------------------------------------------

#: The cotree block is factored in a nested-dissection order when the mesh has at least this many layers of edges and
#: this many couplings in a section (``core.dissection.cross_section``): the limits of transient_eddy_current3d, whose
#: step matrices have the same pattern.
DISSECTION_LAYERS, DISSECTION_COUPLINGS = 14, 10500


def elimination_order(matrix, points):
    """The nested-dissection order of the cotree block's unknowns at the edge midpoints ``points``; None on a small,
    thin or slender mesh, where making it takes longer than it saves. Only the pattern of ``matrix`` is read."""
    layers, couplings = cross_section(matrix, points)
    if layers >= DISSECTION_LAYERS and couplings >= DISSECTION_COUPLINGS:
        return nested_dissection(matrix, points)
    return None


def cotree_factor(factor, matrix, order):
    """``factor`` (SciPy's ``splu``) of the symmetric positive definite cotree block in ``order``; without one, and
    when that factor fails its checks, in SuperLU's minimum-degree order without pivoting."""
    if order is not None:
        lu = dissected_factor(factor, matrix, None, order=order, accepted=_clearly_regular)
        if lu is not None:
            return lu
    return factor(matrix, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options={"SymmetricMode": True})
