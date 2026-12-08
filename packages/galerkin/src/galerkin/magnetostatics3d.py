# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D magnetostatics on lowest-order Nedelec tetrahedra, with a tree-cotree gauge and inductances.

Internal module, consistent units (SI here: metres, amperes, henries, teslas): not part of
galerkin's public API yet. The public keyword-only SI surface waits for the magnetostatic quantity names of the 2D
module (magnetic_vector_potential, magnetic_flux_density, magnetic_energy, inductance) to enter
the registry; until then the tests and studies call these functions directly.

Solves ``curl(nu curl A) = J`` for the magnetic vector potential A on a galerkin.Mesh3D in metres,
nu = 1/(mu0 mu_r) constant per tetrahedron; see docs/packages/galerkin/magnetostatics_3d.md for the
SI contract and the validation.

- A lives in the edge space of galerkin.edge3d: one degree of freedom per edge, its line integral
  from the lower to the higher node id. B = curl A is constant per tetrahedron.
- Boundaries: the faces of the named tags (``flux_walls``) carry n x A = n x A_wall (zero unless a
  wall vector potential is given), i.e. a prescribed normal flux, zero by default (a perfect
  conductor). Every other exterior face is natural: n x H = 0 (a magnetic wall).
- Gauge: tree-cotree. The curl-curl operator is singular on the gradients; the degrees of freedom
  of a spanning tree of the node graph are set to zero, which removes exactly those gradients. The
  Dirichlet nodes of each connected wall form one super node of that graph, so the tree has
  (free nodes + wall components - 1) edges, the dimension of the kernel. No parameter is involved,
  so K a = b holds exactly on the remaining (cotree) edges and the energy a.K.a/2 equals half the
  source work b.a to solver precision. The domain must be topologically trivial (no holes through
  the mesh, H^1 cohomology zero); otherwise the factorization reports a singular block.
- Sources are piecewise-constant current densities J (T, 3) that must be discretely compatible:
  the load b_e = int J . W_e must be orthogonal to every kernel gradient (the discrete
  ``div J = 0`` with ``J . n = 0`` on natural faces, and no net current between two disconnected
  walls). The two builders here guarantee that by construction:

  * ``conduction_current_density`` -- the DC conduction distribution in a conductor, driven between
    two terminal face sets (which must lie on flux walls) or around a closed loop through a cut
    surface, where the potential jumps by one. G^T b = 0 on the free nodes is then the conduction
    finite-element equation itself.
  * ``curl_current_density`` -- J = curl(Pi T) for a vector field T, Pi the Nedelec interpolant.
    By the commuting diagram this is the Whitney 2-form interpolant of curl T, divergence free
    exactly whatever the mesh.

  ``solve`` refuses a load whose compatibility residual exceeds ``COMPATIBILITY_LIMIT``.
- Inductance: for excitations k with currents I_k, the linkage matrix L_ij = b_i . a_j / (I_i I_j)
  and the energy matrix from a_k . K a_k and its polarisation agree to solver precision. A loop
  closes through the flux walls; a partial (PEEC) inductance of an open segment is not defined in
  a bounded domain and is not offered.

NumPy and SciPy only, real quantities only.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.constants import mu_0
from scipy.sparse.csgraph import breadth_first_order, connected_components, depth_first_order

from ._magnetostatics3d_live import live_inputs, solve_magnetostatics_3d_live
from .core.checks import readonly_copy, real_array, refuse_live
from .core.spaces import TET_LOCAL_EDGES, EdgeSpace3D, edge_ids
from .core.tets import tet_gradients
from .edge3d import assemble_curlcurl_3d
from .mesh3d import Mesh3D

COMPATIBILITY_LIMIT = 1e-12
_I = np.array([e[0] for e in TET_LOCAL_EDGES])
_J = np.array([e[1] for e in TET_LOCAL_EDGES])
_GAUSS = np.polynomial.legendre.leggauss(6)


# ----------------------------------------------------------------------------- geometry helpers

def _face_edges(space: EdgeSpace3D, faces) -> np.ndarray:
    faces = np.asarray(faces, dtype=int).reshape(-1, 3)
    if not len(faces):
        return np.zeros(0, dtype=int)
    pairs = np.concatenate([faces[:, [0, 1]], faces[:, [0, 2]], faces[:, [1, 2]]])
    return np.unique(edge_ids(space, np.unique(np.sort(pairs, axis=1), axis=0)))


def _wall_faces(mesh: Mesh3D, flux_walls) -> np.ndarray:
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


def _whitney_integrals(g, vol, signs):
    """int_T W_e dV = V (grad lam_j - grad lam_i)/4 with the edge sign: (T, 6, 3)."""
    return (0.25 * vol)[:, None, None] * (g[:, _J, :] - g[:, _I, :]) * signs[:, :, None]


def _curls(g, signs):
    """curl W_e = 2 grad lam_i x grad lam_j with the edge sign: (T, 6, 3)."""
    return 2.0 * np.cross(g[:, _I, :], g[:, _J, :]) * signs[:, :, None]


# ----------------------------------------------------------------------------- gauge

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


def _gauge(space: EdgeSpace3D, wall_faces, tree="bfs", merged_edges=None) -> MagnetostaticGauge:
    """Tree-cotree split. ``merged_edges``: further edges whose endpoints join one super node (the
    edges of conducting tetrahedra in an eddy-current problem, where sigma removes the kernel)."""
    mesh = space.mesh
    n = mesh.num_nodes
    wall_edges = _face_edges(space, wall_faces)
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


def compatibility_residual(gauge: MagnetostaticGauge, load: np.ndarray) -> float:
    """max_v |G_v . b| / max_v (|G_v| . |b|) over the kernel gradients G_v (free edges)."""
    b = np.asarray(load)[gauge.free_edges]
    num = np.abs(gauge.incidence.T @ b)
    den = abs(gauge.incidence).T @ np.abs(b)
    scale = den.max() if den.size else 0.0
    return float(num.max() / scale) if scale > 0 else 0.0


# ----------------------------------------------------------------------------- sources

def _region_mask(mesh: Mesh3D, regions) -> np.ndarray:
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


def _cut_sides(mesh: Mesh3D, ctets: np.ndarray, cut_faces: np.ndarray):
    """Positions in ``ctets`` of the conductor tets on the + side of the cut that touch it."""
    cut_faces = np.asarray(cut_faces, dtype=int).reshape(-1, 3)
    if not len(cut_faces):
        raise ValueError("cut_faces is empty")
    cut_nodes = np.unique(cut_faces)
    tets = mesh.tets[ctets]
    star = np.isin(tets, cut_nodes).any(axis=1)
    sidx = np.flatnonzero(star)
    st = tets[sidx]
    # faces of the star tets, keyed; adjacency through faces that are not cut faces
    loc = [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]
    f = np.sort(np.concatenate([st[:, list(l)] for l in loc]), axis=1)
    owner = np.tile(np.arange(len(st)), 4)
    n = mesh.num_nodes
    key = (f[:, 0].astype(np.int64) * n + f[:, 1]) * n + f[:, 2]
    cs = np.sort(cut_faces, axis=1)
    ckey = (cs[:, 0].astype(np.int64) * n + cs[:, 1]) * n + cs[:, 2]
    order = np.argsort(key, kind="stable")
    k, o = key[order], owner[order]
    same = np.flatnonzero(k[1:] == k[:-1])
    a, b = o[same], o[same + 1]
    crossing = np.isin(k[same], ckey)
    if np.count_nonzero(np.isin(ckey, k[same])) != len(ckey):
        raise ValueError("every cut face must be an interior face of the conductor")
    g = sp.coo_array((np.ones(np.count_nonzero(~crossing)), (a[~crossing], b[~crossing])),
                     shape=(len(st),) * 2)
    ncomp, comp = connected_components(g, directed=False)
    if ncomp != 2:
        raise ValueError(f"the cut does not split its neighbourhood in the conductor into two sides "
                         f"({ncomp} pieces): it must be a surface spanning the conductor's hole")
    # orientation: the tet across a cut face on the side its (right-hand) normal points to is '+'
    p = mesh.nodes
    c0 = cs if False else cut_faces
    normal = np.cross(p[c0[:, 1]] - p[c0[:, 0]], p[c0[:, 2]] - p[c0[:, 0]])
    ci = np.flatnonzero(np.isin(k[same], ckey))
    plus_votes = np.zeros(2)
    ckey_raw = {int(v): i for i, v in enumerate(ckey)}
    for s in ci:
        face = ckey_raw[int(k[same][s])]
        for t in (a[s], b[s]):
            centre = p[st[t]].mean(axis=0)
            side = np.dot(centre - p[c0[face, 0]], normal[face])
            plus_votes[comp[t]] += np.sign(side)
    plus = int(np.argmax(plus_votes))
    if plus_votes[plus] <= 0 or plus_votes[1 - plus] >= 0:
        raise ValueError("the cut faces are not consistently wound: their normals must all point "
                         "to one side")
    return sidx[comp == plus], cut_nodes


def conduction_current_density(mesh: Mesh3D, conductor, *, current: float,
                               terminals=None, cut_faces=None):
    """DC conduction current density (T, 3) in A/m^2 carrying ``current`` through ``conductor``.

    conductor: region name(s) of the mesh. Exactly one of
      terminals: (inflow faces, outflow faces), (F, 3) node triples on the conductor surface; the
                 current enters through the first and leaves through the second. For the
                 magnetostatic load to be compatible they must lie on flux walls.
      cut_faces: (F, 3) faces inside the conductor spanning the hole of a closed loop, wound so their
                 right-hand normals point the way the current crosses them.
    The conductivity is uniform in the conductor (its value does not change the distribution).
    Returns (J, info) with info = {"conductance_ratio": I/(sigma V) in m, "current": I}.
    """
    current = real_array(current, "current")
    if current.ndim != 0:
        raise ValueError("current must be a scalar")
    current = float(current)
    if (terminals is None) == (cut_faces is None):
        raise ValueError("give exactly one of terminals and cut_faces")
    mask = _region_mask(mesh, conductor)
    ctets = np.flatnonzero(mask)
    g, vol = tet_gradients(mesh)
    tets = mesh.tets[ctets]
    gc, vc = g[ctets], vol[ctets]
    nodes = np.unique(tets)
    local = np.full(mesh.num_nodes, -1)
    local[nodes] = np.arange(len(nodes))
    lt = local[tets]
    Ke = np.einsum("tad,tbd->tab", gc, gc) * vc[:, None, None]
    rows = np.repeat(lt, 4, axis=1).ravel()
    cols = np.tile(lt, (1, 4)).ravel()
    K = sp.coo_array((Ke.ravel(), (rows, cols)), shape=(len(nodes),) * 2).tocsr()
    jump = np.zeros((len(ctets), 4))           # per-tet local potential offset (cut)
    if terminals is not None:
        fin, fout = (np.unique(np.asarray(f, dtype=int)) for f in terminals)
        if np.intersect1d(fin, fout).size:
            raise ValueError("the two terminals share nodes")
        if not (np.isin(fin, nodes).all() and np.isin(fout, nodes).all()):
            raise ValueError("terminal faces must lie on the conductor")
        fixed = np.concatenate([local[fin], local[fout]])
        values = np.concatenate([np.ones(len(fin)), np.zeros(len(fout))])
        rhs = np.zeros(len(nodes))
    else:
        plus, cut_nodes = _cut_sides(mesh, ctets, cut_faces)   # plus: indices into ctets
        jump[plus] = np.isin(tets[plus], cut_nodes)
        fe = np.einsum("tab,tb->ta", Ke, jump)
        rhs = -np.bincount(lt.ravel(), weights=fe.ravel(), minlength=len(nodes))
        fixed = np.array([0])                  # pure Neumann: one gauge node
        values = np.zeros(1)
    phi = np.zeros(len(nodes))
    phi[fixed] = values
    free = np.setdiff1d(np.arange(len(nodes)), fixed)
    rhs_f = rhs[free] - K[free][:, fixed] @ values
    Kff = K[free][:, free].tocsc()
    lu = spla.splu(Kff, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0,
                   options={"SymmetricMode": True})
    x = lu.solve(rhs_f)
    x += lu.solve(rhs_f - Kff @ x)             # one step of iterative refinement
    phi[free] = x
    loc_phi = phi[lt] + jump
    grad = np.einsum("ta,tad->td", loc_phi, gc)
    power = float(np.sum(vc * np.einsum("td,td->t", grad, grad)))   # = I/(sigma V) with V = 1
    if not power > 0:
        raise ValueError("the conductor carries no current: terminals or cut do not drive it")
    J = np.zeros((mesh.num_tets, 3))
    J[ctets] = -grad * (current / power)
    info = {"conductance_ratio": power, "current": current}
    if terminals is not None:                  # the unit-voltage potential, 0 off the conductor
        potential = np.zeros(mesh.num_nodes)
        potential[nodes] = phi
        info["potential"] = potential
    return J, info


def _edge_line_integrals(space: EdgeSpace3D, field) -> np.ndarray:
    """int_e F . dl from the lower to the higher node, 6-point Gauss-Legendre on each edge."""
    p = space.mesh.nodes
    a, b = p[space.edges[:, 0]], p[space.edges[:, 1]]
    x, w = _GAUSS
    t = 0.5 * (x + 1.0)
    d = b - a
    total = np.zeros(space.num_edges)
    for ti, wi in zip(t, w):
        F = np.asarray(field(a + ti * d), dtype=float)
        total += 0.5 * wi * np.einsum("ed,ed->e", F, d)
    return total


def curl_current_density(mesh: Mesh3D, field, space: EdgeSpace3D | None = None) -> np.ndarray:
    """J = curl(Pi T) per tetrahedron (T, 3): the Whitney 2-form interpolant of curl T.

    field: callable (P, 3) points -> (P, 3) values of T in A/m (an H-like field whose curl is the
    wanted current density). The current through any surface made of mesh faces is the
    circulation of Pi T around its rim; the result is divergence free exactly.
    """
    space = space or EdgeSpace3D(mesh)
    t = _edge_line_integrals(space, field)
    g, _ = tet_gradients(mesh)
    return np.einsum("te,ted->td", t[space.tet_edges], _curls(g, space.signs))


# ----------------------------------------------------------------------------- solve

@dataclass(frozen=True)
class Magnetostatics3DResult:
    """vector potential edge dofs (E,) in Wb (line integrals), flux density (T, 3) in T, energies in J."""
    mesh: Mesh3D
    space: EdgeSpace3D
    gauge: MagnetostaticGauge
    vector_potential: np.ndarray       # (E,) or (E, k)
    magnetic_flux_density: np.ndarray  # (T, 3) or (T, 3, k)
    load: np.ndarray                   # (E,) or (E, k)
    stiffness: sp.csr_array
    magnetic_energy: np.ndarray | float
    source_work: np.ndarray | float    # b . a (the linkage form, twice the energy when walls are 0)
    compatibility: float
    magnetic_coenergy: float | None = None   # nonlinear solves: int w*(H) dV (J)
    newton_history: tuple = ()               # nonlinear solves: (count, residual, update, fraction, energy)
    tangent: sp.csr_array | None = None      # nonlinear solves: the consistent tangent at the solution
    residual: np.ndarray | None = None       # nonlinear solves: internal force - load at the solution
    last_step: np.ndarray | None = None      # nonlinear solves: the Newton correction not applied at the stop
    remanent_flux_density: np.ndarray | None = None   # (T, 3) B_r per tetrahedron (0 off magnets)
    reluctivity: np.ndarray | None = None             # (T,) nu = 1/(mu0 mu_r)
    current_density: np.ndarray | None = None         # (T, 3) or (T, 3, k), as given
    magnet_load: np.ndarray | None = None             # (E,) int nu B_r . curl W_e
    solver_info: dict | None = None                   # solver="hx-pcg": path, iterations, corrections, levels


def _nu(mesh, relative_permeability):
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


def region_permeability(mesh: Mesh3D, values: dict, default: float = 1.0) -> np.ndarray:
    """Per-tetrahedron mu_r from {region name: mu_r}; unnamed regions take ``default``."""
    mur = np.full(mesh.num_tets, float(default))
    for name, v in values.items():
        mur[_region_mask(mesh, name)] = float(v)
    return mur


def _load(space, J):
    g, vol = tet_gradients(space.mesh)
    I = _whitney_integrals(g, vol, space.signs)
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


def solve_magnetostatics_3d(mesh: Mesh3D, *, current_density, relative_permeability=1.0,
                            flux_walls=(), wall_vector_potential=None, tree="bfs",
                            space: EdgeSpace3D | None = None, magnetic_material=None,
                            iteration_limit=50, permanent_magnet=None, solver="direct") -> Magnetostatics3DResult:
    """curl(nu curl A) = J with n x A = n x A_wall on ``flux_walls`` and n x H = 0 elsewhere.

    current_density: (T, 3) A/m^2, or (T, 3, k) for k excitations solved with one factorisation.
    relative_permeability: scalar or (T,). wall_vector_potential: optional callable
    (P, 3) -> (P, 3) in Wb/m whose tangential trace is imposed on the flux walls.
    magnetic_material: {region name: FrohlichBH or BHCurve} (galerkin.magnetostatics), nonlinear
    single-valued isotropic curves; relative_permeability must then be 1 on those tetrahedra (a
    region takes one or the other). The solve is a Newton iteration with an Armijo line search on
    the energy functional (see _newton3d); one excitation only.
    permanent_magnet: {region name: (remanent_flux_density (3,) T, recoil_relative_permeability)},
    linear magnets B = mu0 mu_rec H + B_r with the load int nu B_r . curl v (exact: B_r and nu are
    constant per tetrahedron) and the energy 1/2 int nu |B - B_r|^2; relative_permeability must be 1
    on magnet regions. Not combinable with magnetic_material.
    solver: "direct" (default: the tree-cotree gauge and SuperLU, unchanged) or "hx-pcg" (linear
    problems without magnets: conjugate gradients on the ungauged free edges with an auxiliary-space
    preconditioner, galerkin._curl_iterate; needs the optional PyAMG dependency, galerkin[amg]). An
    iteration that is not accepted falls back to the direct solve; ``solver_info`` says which ran.
    """
    if solver not in ("direct", "hx-pcg"):
        raise ValueError(f'solver must be "direct" or "hx-pcg", got {solver!r}')
    if solver == "hx-pcg" and (magnetic_material is not None or permanent_magnet is not None):
        raise ValueError('solver="hx-pcg" takes linear problems without magnets (no magnetic_material '
                         'or permanent_magnet)')
    if solver == "hx-pcg":
        from . import _amg
        _amg.require()
    if live_inputs(mesh, current_density, relative_permeability, wall_vector_potential):
        if magnetic_material is not None or permanent_magnet is not None:
            raise TypeError("solve_magnetostatics_3d: JAX or PyTorch inputs are differentiated on the linear path "
                            "only; with magnetic_material or permanent_magnet pass NumPy numbers")
        return solve_magnetostatics_3d_live(mesh, solve=solve_magnetostatics_3d, current_density=current_density,
                                            relative_permeability=relative_permeability, flux_walls=flux_walls,
                                            wall_vector_potential=wall_vector_potential, tree=tree, space=space,
                                            solver=solver)
    if magnetic_material is not None and permanent_magnet is not None:
        raise ValueError("permanent_magnet and magnetic_material cannot be combined (linear magnets only)")
    if magnetic_material is not None:
        return _solve_nonlinear(mesh, current_density=current_density,
                                relative_permeability=relative_permeability, flux_walls=flux_walls,
                                wall_vector_potential=wall_vector_potential, tree=tree, space=space,
                                magnetic_material=magnetic_material, iteration_limit=iteration_limit)
    refuse_live(current_density, "current_density")
    if not isinstance(mesh, Mesh3D):
        raise TypeError("mesh must be a galerkin Mesh3D")
    space = space or EdgeSpace3D(mesh)
    mur, nu = _nu(mesh, relative_permeability)
    remanence = np.zeros((mesh.num_tets, 3))
    if permanent_magnet is not None:
        mur, remanence = _magnets(mesh, permanent_magnet, mur)
        nu = 1.0 / (mu_0 * mur)
    walls = _wall_faces(mesh, flux_walls)
    gauge = _gauge(space, walls, tree)
    b = _load(space, current_density)
    g, vol = tet_gradients(mesh)
    curls = _curls(g, space.signs)
    magnet_load = np.bincount(space.tet_edges.ravel(), weights=(
        (vol * nu)[:, None] * np.einsum("ted,td->te", curls, remanence)).ravel(), minlength=space.num_edges)
    b = b + magnet_load[:, None]
    single = np.asarray(current_density).ndim == 2
    compat = max(compatibility_residual(gauge, b[:, k]) for k in range(b.shape[1]))
    if not compat <= COMPATIBILITY_LIMIT:
        raise ValueError(f"the current density is not discretely divergence free on this mesh and "
                         f"wall set (compatibility residual {compat:.3e} > {COMPATIBILITY_LIMIT:g}): "
                         "current leaves through a natural face, or a net current flows between two "
                         "disconnected flux walls")
    K = assemble_curlcurl_3d(space, nu).tocsr()
    a = np.zeros_like(b)
    if wall_vector_potential is not None:
        dirichlet = _edge_line_integrals(space, wall_vector_potential)[gauge.wall_edges]
        a[gauge.wall_edges] = dirichlet[:, None]
    info = None
    if solver == "hx-pcg":
        a, info = _solve_hx(space, gauge, K, a, b, curls)
    if info is None or info["path"] == "direct-fallback":
        cot = gauge.cotree_edges
        rhs = b[cot] - K[cot][:, gauge.wall_edges] @ a[gauge.wall_edges]
        Kcc = K[cot][:, cot].tocsc()
        lu = spla.splu(Kcc, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0,
                       options={"SymmetricMode": True})
        a[gauge.free_edges] = 0.0
        a[cot] = lu.solve(rhs)
        if not np.all(np.isfinite(a)):
            raise ValueError("the cotree block is singular: the domain is not topologically trivial")
    B = np.einsum("tek,ted->tdk", a[space.tet_edges], curls)
    Ka = K @ a
    self_energy = 0.5 * float(np.sum(vol * nu * np.sum(remanence ** 2, axis=1)))
    energy = 0.5 * np.einsum("ek,ek->k", a, Ka) - magnet_load @ a + self_energy
    work = np.einsum("ek,ek->k", b - magnet_load[:, None], a)     # b_J . a: the linkage of the currents
    extra = dict(remanent_flux_density=remanence, reluctivity=nu, current_density=np.asarray(current_density),
                 magnet_load=magnet_load, solver_info=info)
    if single:
        return Magnetostatics3DResult(mesh, space, gauge, a[:, 0], B[:, :, 0], b[:, 0], K,
                                      float(energy[0]), float(work[0]), compat, **extra)
    return Magnetostatics3DResult(mesh, space, gauge, a, B, b, K, energy, work, compat, **extra)


def _solve_hx(space, gauge, K, a, b, curls):
    """(a, info): conjugate gradients with the auxiliary-space preconditioner on the free edges
    (galerkin._curl_iterate). info["path"] is "hx-pcg", or "direct-fallback" when the iteration is
    not accepted (a is then returned with its wall values only, for the direct solve)."""
    from . import _curl_iterate
    free = gauge.free_edges
    walls = gauge.wall_edges
    Kf = K[free][:, free].tocsr()
    rhs = b[free] - K[free][:, walls] @ a[walls]
    Pi = _curl_iterate.nodal_interpolation(space, free)

    def curl_of(x):
        full = np.zeros(space.num_edges)
        full[free] = x
        return np.einsum("te,ted->td", full[space.tet_edges], curls)
    counts = {}
    x = _curl_iterate.solve(Kf, rhs, free, curl_of, Pi=Pi, counts=counts, incidence=gauge.incidence)
    info = dict(counts, path="hx-pcg" if x is not None else "direct-fallback")
    if x is None:
        return a, info
    a = a.copy()
    a[free] = x
    G = gauge.incidence
    norm = np.linalg.norm(x, axis=0)
    info["kernel_component"] = float(np.max(np.linalg.norm(G.T @ x, axis=0) / np.where(norm > 0, norm, 1.0)))
    return a, info


def _magnets(mesh, permanent_magnet, mur):
    """(mu_r with mu_rec on magnets, B_r per tetrahedron) from {region: (B_r (3,), mu_rec)}."""
    if not isinstance(permanent_magnet, dict) or not permanent_magnet:
        raise ValueError("permanent_magnet must map region names to (remanent_flux_density (3,), "
                         "recoil_relative_permeability)")
    mur = mur.copy()
    remanence = np.zeros((mesh.num_tets, 3))
    taken = np.zeros(mesh.num_tets, dtype=bool)
    for name, spec in permanent_magnet.items():
        if not isinstance(spec, (tuple, list)) or len(spec) != 2:
            raise ValueError(f"permanent_magnet[{name!r}] must be (remanent_flux_density (3,), "
                             "recoil_relative_permeability)")
        if np.iscomplexobj(spec[0]) or np.iscomplexobj(spec[1]):
            raise ValueError(f"permanent_magnet[{name!r}] must be real")
        br = real_array(spec[0], f"permanent_magnet[{name!r}] remanent_flux_density")
        if br.shape != (3,):
            raise ValueError(f"permanent_magnet[{name!r}] remanent_flux_density must have three components")
        rec = real_array(spec[1], f"permanent_magnet[{name!r}] recoil_relative_permeability")
        if rec.ndim != 0 or not rec > 0:
            raise ValueError(f"permanent_magnet[{name!r}] recoil_relative_permeability must be a positive scalar")
        mask = _region_mask(mesh, name)
        if np.any(mur[mask] != 1.0):
            raise ValueError(f"region {name!r} has both a relative_permeability and a permanent_magnet")
        if np.any(taken & mask):
            raise ValueError(f"region {name!r} is named twice in permanent_magnet")
        taken |= mask
        mur[mask] = float(rec)
        remanence[mask] = br
    return mur, remanence


# ----------------------------------------------------------------------------- nonlinear B-H

#: Newton stops at the first iterate whose free residual (max-norm over the load scale) and Newton
#: correction (max-norm over max |a|) are both at most this; the rule of galerkin.magnetostatics.
NEWTON_TOLERANCE = 1e-10
_ARMIJO = 1e-4
_HALVINGS = 30


class _Material3D:
    """Nonlinear tetrahedra: B = curl A is constant on each, so every integral below is exact.

    Functional: 1/2 a.K0 a + sum_T V_T [w(|B_T|) - nu0_T |B_T|^2/2] - b.a, K0 the curl-curl matrix
    with the curves' initial reluctivity nu0 on these tetrahedra.
    """

    def __init__(self, space, curves, tets, vol, curls):
        self.space, self.tets = space, tets
        self.vol, self.curls = vol[tets], curls[tets]            # (n,), (n, 6, 3)
        self.edges = space.tet_edges[tets]
        self.groups = curves                                       # [(curve, local index array)]
        self.nu0 = np.empty(len(tets))
        for curve, local in curves:
            self.nu0[local] = curve._nu0()

    def state(self, a):
        B = np.einsum("te,ted->td", a[self.edges], self.curls)
        size = np.linalg.norm(B, axis=1)
        H, dH, w = (np.empty_like(size) for _ in range(3))
        for curve, local in self.groups:
            H[local], dH[local], w[local] = curve._h(size[local]), curve._dh(size[local]), curve._w(size[local])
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
        for curve, local in self.groups:
            ws[local] = curve._coenergy(size[local], H[local])
        return float(np.sum(self.vol * ws))


def _material_tets(mesh, magnetic_material, mur):
    from .magnetostatics import BHCurve, FrohlichBH
    if not isinstance(magnetic_material, dict) or not magnetic_material:
        raise ValueError("magnetic_material must map region names to FrohlichBH or BHCurve curves")
    curves, tets = [], []
    taken = np.zeros(mesh.num_tets, dtype=bool)
    offset = 0
    for name, curve in magnetic_material.items():
        if not isinstance(curve, (FrohlichBH, BHCurve)):
            raise ValueError(f"magnetic_material[{name!r}] must be a FrohlichBH or a BHCurve")
        mask = _region_mask(mesh, name)
        if np.any(mur[mask] != 1.0):
            raise ValueError(f"region {name!r} has both a relative_permeability and a magnetic_material")
        if np.any(taken & mask):
            raise ValueError(f"region {name!r} is named twice in magnetic_material")
        taken |= mask
        ids = np.flatnonzero(mask)
        curves.append((curve, offset + np.arange(len(ids))))
        tets.append(ids)
        offset += len(ids)
    return curves, np.concatenate(tets)


def _solve_nonlinear(mesh, *, current_density, relative_permeability, flux_walls, wall_vector_potential,
                     tree, space, magnetic_material, iteration_limit):
    refuse_live(current_density, "current_density")
    if not isinstance(mesh, Mesh3D):
        raise TypeError("mesh must be a galerkin Mesh3D")
    if np.asarray(current_density).ndim != 2:
        raise ValueError("a nonlinear solve takes one excitation: current_density of shape (T, 3)")
    if isinstance(iteration_limit, bool) or not isinstance(iteration_limit, (int, np.integer)) or iteration_limit < 1:
        raise ValueError("iteration_limit must be a positive integer")
    space = space or EdgeSpace3D(mesh)
    mur, nu = _nu(mesh, relative_permeability)
    curves, tets = _material_tets(mesh, magnetic_material, mur)
    walls = _wall_faces(mesh, flux_walls)
    gauge = _gauge(space, walls, tree)
    b = _load(space, current_density)[:, 0]
    compat = compatibility_residual(gauge, b)
    if not compat <= COMPATIBILITY_LIMIT:
        raise ValueError(f"the current density is not discretely divergence free on this mesh and "
                         f"wall set (compatibility residual {compat:.3e} > {COMPATIBILITY_LIMIT:g})")
    g, vol = tet_gradients(mesh)
    curls = _curls(g, space.signs)
    material = _Material3D(space, curves, tets, vol, curls)
    nu0 = nu.copy()
    nu0[tets] = material.nu0
    K0 = assemble_curlcurl_3d(space, nu0).tocsr()
    a = np.zeros(space.num_edges)
    if wall_vector_potential is not None:
        a[gauge.wall_edges] = _edge_line_integrals(space, wall_vector_potential)[gauge.wall_edges]
    cot = gauge.cotree_edges

    def factor_solve(matrix, rhs):
        lu = spla.splu(matrix[cot][:, cot].tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0,
                       options={"SymmetricMode": True})
        out = lu.solve(rhs)
        if not np.all(np.isfinite(out)):
            raise ValueError("the cotree block is singular: the domain is not topologically trivial")
        return out

    a[cot] = factor_solve(K0, b[cot] - K0[cot][:, gauge.wall_edges] @ a[gauge.wall_edges])
    absK = abs(K0)

    def functional(a, st):
        return 0.5 * float(a @ (K0 @ a)) + material.energy(st) - float(b @ a)

    history, fraction = [], 1.0
    for count in range(1, iteration_limit + 1):
        st = material.state(a)
        fnl = material.force(st)
        internal = K0 @ a + fnl
        residual = internal - b
        scale = max(float(np.max(absK @ np.abs(a) + np.abs(b) + np.abs(fnl))), np.finfo(float).tiny)
        relative = float(np.max(np.abs(residual[cot])) / scale) if len(cot) else 0.0
        if not np.isfinite(relative):
            raise ValueError(f"nonfinite residual at Newton iteration {count}")
        T = (K0 + material.tangent(st)).tocsr()
        step = np.zeros_like(a)
        step[cot] = factor_solve(T, -residual[cot])
        update = float(np.max(np.abs(step)) / max(float(np.max(np.abs(a))), np.finfo(float).tiny))
        current = functional(a, st)
        history.append((count, relative, update, fraction, current + float(b @ a)))
        if relative <= NEWTON_TOLERANCE and update <= NEWTON_TOLERANCE:
            B = np.einsum("te,ted->td", a[space.tet_edges], curls)
            energy = current + float(b @ a)
            lin = np.ones(mesh.num_tets, dtype=bool)
            lin[tets] = False
            co = material.coenergy(st) + 0.5 * float(np.sum(vol[lin] * nu[lin] * np.sum(B[lin] ** 2, axis=1)))
            return Magnetostatics3DResult(mesh, space, gauge, a, B, b, K0, energy, float(b @ a), compat,
                                          magnetic_coenergy=co, newton_history=tuple(history), tangent=T,
                                          residual=residual, last_step=step)
        slope = float(residual @ step)
        fraction = 1.0
        for _ in range(_HALVINGS):
            trial = a + fraction * step
            value = functional(trial, material.state(trial))
            if value <= current + _ARMIJO * fraction * slope or abs(slope) <= 1e-13 * max(abs(current), 1e-300):
                break
            fraction *= 0.5
        else:
            raise ValueError(f"the line search found no decrease of the energy after {_HALVINGS} halvings "
                             f"at Newton iteration {count}")
        a = trial
    raise ValueError(f"Newton did not reach a relative residual and correction of {NEWTON_TOLERANCE:g} "
                     f"within iteration_limit = {iteration_limit} iterates")


def inductance_matrix_3d(mesh: Mesh3D, *, current_densities, currents, relative_permeability=1.0,
                         flux_walls=(), tree="bfs"):
    """Inductance matrix (k, k) in H from k excitations (each (T, 3) carrying currents[k] A).

    Returns (L_linkage, L_energy, result): L_linkage[i, j] = b_i . a_j / (I_i I_j) (flux linkage),
    L_energy from the energies a_k K a_k / 2 and their polarisation. The walls carry zero
    tangential A (perfect conductors closing the loops).
    """
    refuse_live(current_densities, "current_densities")
    refuse_live(relative_permeability, "relative_permeability")
    J = np.stack([np.asarray(j, dtype=float) for j in current_densities], axis=2)
    I = real_array(currents, "currents") if np.ndim(currents) else np.zeros(0)
    if I.shape != (J.shape[2],) or not np.all(np.isfinite(I)) or np.any(I == 0):
        raise ValueError("currents: one finite non-zero current per excitation")
    res = solve_magnetostatics_3d(mesh, current_density=J, relative_permeability=relative_permeability,
                                  flux_walls=flux_walls, tree=tree)
    a, b, K = res.vector_potential, res.load, res.stiffness
    link = (b.T @ a) / np.outer(I, I)
    E = a.T @ (K @ a)                      # E_ij = a_i K a_j; energy of i+j = (E_ii+E_jj+2E_ij)/2
    W = 0.5 * np.diag(E)
    Wsum = 0.5 * (np.diag(E)[:, None] + np.diag(E)[None, :] + 2 * E)
    energy = (Wsum - W[:, None] - W[None, :]) / np.outer(I, I)
    np.fill_diagonal(energy, 2 * W / I ** 2)
    return link, energy, res


# ----------------------------------------------------------------------------- force and moment

@dataclass(frozen=True)
class MagneticForce3DResult:
    """Force (3,) N and moment (3,) N m about moment_origin on a body; the shell's tetrahedra."""
    force: np.ndarray
    moment: np.ndarray
    moment_origin: np.ndarray
    shell_tet_ids: np.ndarray
    shell_weight: np.ndarray       # g per node


def _point_triangle_distance(p, tri):
    """Exact distances (P, F) from points (P, 3) to triangles (F, 3, 3) (Ericson's region tests)."""
    a, b, c = tri[None, :, 0], tri[None, :, 1], tri[None, :, 2]
    p = p[:, None, :]
    ab, ac, ap = b - a, c - a, p - a
    d1, d2 = np.sum(ab * ap, -1), np.sum(ac * ap, -1)
    bp = p - b
    d3, d4 = np.sum(ab * bp, -1), np.sum(ac * bp, -1)
    cp = p - c
    d5, d6 = np.sum(ab * cp, -1), np.sum(ac * cp, -1)
    va = d3 * d6 - d5 * d4
    vb = d5 * d2 - d1 * d6
    vc = d1 * d4 - d3 * d2
    denom = va + vb + vc
    with np.errstate(invalid="ignore", divide="ignore"):
        v = np.where(denom != 0, vb / denom, 0.0)
        w = np.where(denom != 0, vc / denom, 0.0)
    q = a + v[..., None] * ab + w[..., None] * ac                       # interior projection
    # edges and vertices
    with np.errstate(invalid="ignore", divide="ignore"):
        t_ab = np.clip(d1 / np.where(d1 - d3 != 0, d1 - d3, 1.0), 0, 1)
        t_ac = np.clip(d2 / np.where(d2 - d6 != 0, d2 - d6, 1.0), 0, 1)
        t_bc = np.clip((d4 - d3) / np.where((d4 - d3) + (d5 - d6) != 0, (d4 - d3) + (d5 - d6), 1.0), 0, 1)
    cands = [a + t_ab[..., None] * ab, a + t_ac[..., None] * ac, b + t_bc[..., None] * (c - b)]
    inside = (va >= 0) & (vb >= 0) & (vc >= 0) & (denom > 0)
    dist = np.min(np.stack([np.linalg.norm(p - x, axis=-1) for x in cands]), axis=0)
    return np.where(inside, np.linalg.norm(p - q, axis=-1), dist)


def _shell_weight(mesh, body_mask, thickness):
    """g = 1 on body nodes, max(0, 1 - d/thickness) elsewhere, d the exact distance to the body surface."""
    tets = mesh.tets[body_mask]
    loc = [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]
    faces = np.concatenate([tets[:, list(q)] for q in loc])
    _, idx, cnt = np.unique(np.sort(faces, axis=1), axis=0, return_index=True, return_counts=True)
    surface = faces[idx[cnt == 1]]
    tri = mesh.nodes[surface]
    body_nodes = np.unique(tets)
    g = np.zeros(mesh.num_nodes)
    g[body_nodes] = 1.0
    lo, hi = tri.reshape(-1, 3).min(axis=0) - thickness, tri.reshape(-1, 3).max(axis=0) + thickness
    near = np.flatnonzero(np.all((mesh.nodes >= lo) & (mesh.nodes <= hi), axis=1))
    near = np.setdiff1d(near, body_nodes)
    for chunk in np.array_split(near, max(1, len(near) // 256)):
        if len(chunk):
            d = _point_triangle_distance(mesh.nodes[chunk], tri).min(axis=1)
            g[chunk] = np.maximum(0.0, 1.0 - d / thickness)
    return g


def magnetic_force_3d(result: Magnetostatics3DResult, *, body, thickness, moment_origin=None):
    """Force (N) and moment (N m) on ``body`` (region names) by shell virtual work.

    F = -sum_T V_T T_T grad g_T with the Maxwell stress T = nu0 (B (x) B - |B|^2 I / 2) and g = 1 on the
    body, max(0, 1 - d/thickness) at distance d from its surface, linear on each tetrahedron. The
    moment is the virtual work of the interpolated rotation u_n = g_n w x (x_n - x0):
    tau_i = -sum_T V_T T_T : grad u^(e_i), the exact derivative of the discrete energy. The shell
    (tetrahedra where g varies) must be current-free vacuum (mu_r = 1, no magnet, no nonlinear
    material) and clear of the outer boundary. One excitation only.
    """
    if not isinstance(result, Magnetostatics3DResult):
        raise TypeError("magnetic_force_3d needs a solve_magnetostatics_3d result")
    if result.newton_history:
        raise ValueError("magnetic_force_3d takes a linear solve (no magnetic_material)")
    B = np.asarray(result.magnetic_flux_density)
    if B.ndim != 2:
        raise ValueError("magnetic_force_3d takes a single excitation")
    t = real_array(thickness, "thickness")
    if t.ndim != 0 or not t > 0:
        raise ValueError("thickness must be a positive scalar")
    origin = np.zeros(3) if moment_origin is None else real_array(moment_origin, "moment_origin")
    if origin.shape != (3,):
        raise ValueError("moment_origin must have three components")
    mesh = result.mesh
    body_mask = _region_mask(mesh, body)
    g = _shell_weight(mesh, body_mask, float(t))
    gt = g[mesh.tets]
    shell = np.flatnonzero(np.ptp(gt, axis=1) > 0)
    boundary_nodes = np.unique(mesh.boundary_faces())
    if np.any(g[boundary_nodes] > 0):
        raise ValueError("the body and its shell reach the outer boundary; keep a margin of thickness inside")
    J = result.current_density
    J = np.zeros((mesh.num_tets, 3)) if J is None else np.asarray(J).reshape(mesh.num_tets, 3)
    bad = ((np.abs(result.reluctivity[shell] * mu_0 - 1.0) > 1e-12)
           | np.any(result.remanent_flux_density[shell] != 0, axis=1)
           | np.any(J[shell] != 0, axis=1) | body_mask[shell])
    if np.any(bad):
        raise ValueError("the shell around the body must be current-free vacuum (mu_r = 1, no magnet, no "
                         "current) outside the body; reduce thickness or move other materials away")
    grads, vol = tet_gradients(mesh)
    Bs, Vs, Gs = B[shell], vol[shell], grads[shell]
    T = (np.einsum("ti,tj->tij", Bs, Bs) - 0.5 * np.sum(Bs ** 2, axis=1)[:, None, None] * np.eye(3)) / mu_0
    grad_g = np.einsum("ta,tad->td", gt[shell], Gs)
    force = -np.einsum("t,tij,tj->i", Vs, T, grad_g)
    rel = mesh.nodes[mesh.tets[shell]] - origin                      # (S, 4, 3)
    moment = np.empty(3)
    for i in range(3):
        w = np.eye(3)[i]
        u = gt[shell][:, :, None] * np.cross(np.broadcast_to(w, rel.shape), rel)   # (S, 4, 3) nodal u
        grad_u = np.einsum("tak,tal->tkl", u, Gs)
        moment[i] = -np.einsum("t,tkl,tkl->", Vs, T, grad_u)
    return MagneticForce3DResult(readonly_copy(force), readonly_copy(moment), readonly_copy(origin),
                                 readonly_copy(shell), readonly_copy(g))
