# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Steady fluid–structure interaction in 3D: the flow of ``galerkin.navier_stokes3d`` around a hyperelastic solid
of ``galerkin.hyperelasticity3d`` (St. Venant–Kirchhoff by default), in SI units.

``solve_fsi_steady_3d`` takes one conforming tetrahedral mesh (``Mesh3D``) holding a fluid and a solid region and
iterates a partitioned Dirichlet–Neumann fixed point on the displacement d of the solid's interface vertices:

- d moves the fluid mesh: it is extended into the fluid by a P1 Laplace problem per component whose element
  stiffness is scaled by 1/volume (small cells near the interface move almost rigidly) or is uniform; the motion is
  zero on the other fluid boundaries, except in the components a prescribed velocity leaves free there (a slip
  plane such as ``(None, None, 0.0)`` lets the mesh slide in its plane). The fluid's P2 mesh is the lift of the
  moved vertices, so its interface edge midpoints take the mean of their end vertices: the fluid's interface
  position is the linear interpolation T of d;
- the steady flow is solved on the moved mesh, no-slip on the interface (the flow is steady, so the mesh velocity
  is zero);
- the force of the fluid on the interface is the discrete momentum residual at the fluid's interface P2 degrees of
  freedom (consistent nodal forces, as ``fluid_boundary_force_3d``), and each of these forces loads the solid's P2
  node at the same place (vertex to vertex, edge midpoint to edge midpoint), as the 2D coupling does. Handing the
  midpoint forces to the vertices instead (T^T) keeps the total force but turns a pressure into point loads at the
  vertices of the quadratic solid, whose consistent load of a uniform pressure is zero there;
- the solid is solved by ``solve_hyperelastic_3d`` on its region, lifted to a straight-sided ``QuadraticMesh3D``,
  with these loads as nodal forces;
- IQN-ILS (interface quasi-Newton with an inverse least-squares Jacobian, by default) or Aitken relaxation updates
  d until the relative change of d is at most ``relative_tolerance``.

``fluid_boundary_force_3d`` gives the force a ``NavierStokes3DResult`` exerts on boundary tags by the same residual.
See docs/packages/galerkin/fsi3d.md.
"""
import warnings
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from . import _navier_stokes3d_krylov as _krylov
from . import _stokes3d_adapter as _adapter
from . import _stokes3d_common as _common
from ._public import ResultSurface, refuse_text
from .core.checks import readonly_copy
from .fsi import FsiConvergenceError
from .hyperelasticity3d import (HyperelasticConvergenceError, NeoHookean3DResult, StVenantKirchhoff,
                                solve_hyperelastic_3d)
from .mesh3d import OUTWARD_FACES, Mesh3D
from .navier_stokes import NavierStokesConvergenceError
from .navier_stokes3d import NavierStokes3DResult, solve_navier_stokes_3d
from .quadratic_mesh3d import QuadraticMesh3D

__all__ = ["EDGE_RATIO_LIMIT", "FsiConvergenceError", "SteadyFsi3DResult", "THIN_CELL_RATIO", "edge_ratio_3d",
           "fluid_boundary_force_3d", "momentum_residual_3d", "region_submesh_3d", "solve_fsi_steady_3d",
           "thin_cell_ratio_3d", "traction_load_3d"]

#: a "direct" flow solve above this many unknowns warns with the memory it is estimated to need
DIRECT_WARNING_UNKNOWNS = 150_000
#: the measured peak of a "direct" solve_navier_stokes_3d (unknowns, GiB) the estimate is scaled from
_DIRECT_MEMORY_RECORD = (115_700, 9.2)
#: the solid's Newton tolerance (solve_hyperelastic_3d's relative_tolerance)
SOLID_TOLERANCE = 1e-10
#: a converged moved fluid tetrahedron below this fraction of its reference volume warns
SQUEEZE_WARNING = 0.3
#: a solid tetrahedron longer than this many times its thickness warns (bending locking; see _thin_solid)
THIN_CELL_RATIO = 4.5
_FIRST_RELAXATION = 0.5             # the first update (IQN-ILS has no columns yet; Aitken's start)
_IQN_FILTER = 1e-3                  # IQN-ILS: drop columns whose R diagonal is below this fraction of the largest
_POINTS, _WEIGHTS = _common.duffy(4)  # exact for the convective term (degree 5) on affine tetrahedra
_CHUNK = 2048


def _positive(value, name):
    if isinstance(value, str):
        refuse_text(name, value)
    if isinstance(value, (bool, np.bool_)) or not np.isscalar(value) or not np.isreal(value):
        raise ValueError(f"{name} must be a real number")
    value = float(value)
    if not (np.isfinite(value) and value > 0):
        raise ValueError(f"{name} must be finite and > 0")
    return value


def _face_keys(faces, n):
    f = np.sort(np.asarray(faces, dtype=np.int64).reshape(-1, 3), axis=1)
    return (f[:, 0] * n + f[:, 1]) * n + f[:, 2]


# ============================================================================= submeshes

def region_submesh_3d(mesh, region):
    """(submesh, node_map) of the tetrahedra of one named region of a ``Mesh3D``: node_map (n_sub,) holds the parent
    node of every submesh node. The submesh keeps the parent's tagged faces that lie on it and tags "interface" its
    faces shared with tetrahedra of other regions, wound out of the region."""
    if not isinstance(mesh, Mesh3D):
        raise ValueError("mesh must be a galerkin.Mesh3D")
    if mesh.regions is None or mesh.region_names is None:
        raise ValueError("mesh must have regions and region_names")
    if region not in mesh.region_names:
        raise ValueError(f"region {region!r} is not one of the mesh's region_names {list(mesh.region_names)}")
    inside = mesh.regions == mesh.region_names.index(region)
    if not np.any(inside):
        raise ValueError(f"region {region!r} has no tetrahedra")
    n = mesh.num_nodes
    tets = mesh.tets[inside]
    mine = tets[:, OUTWARD_FACES].reshape(-1, 3)
    mine_keys = _face_keys(mine, n)
    other_keys = _face_keys(mesh.tets[~inside][:, OUTWARD_FACES].reshape(-1, 3), n)
    nodes_used = np.unique(tets)
    new = -np.ones(n, dtype=np.int64)
    new[nodes_used] = np.arange(len(nodes_used))
    tagged = {}
    for tag, faces in mesh.tagged_faces.items():
        faces = np.asarray(faces, dtype=np.int64).reshape(-1, 3)
        keep = np.isin(_face_keys(faces, n), mine_keys)
        if np.any(keep):
            tagged[tag] = new[faces[keep]]
    shared = np.isin(mine_keys, other_keys)
    if np.any(shared):
        tagged["interface"] = new[mine[shared]]
    sub = Mesh3D(np.asarray(mesh.nodes, dtype=float)[nodes_used], new[tets], tagged_faces=tagged)
    return sub, nodes_used


# ============================================================================= the fluid force

def _momentum_residual(qmesh, velocity, pressure, rho, mu):
    """The assembled momentum residual (n2, 3) of a Taylor–Hood flow on ``qmesh``: row (a, i) holds
    int rho ((u . grad) u)_i phi_a + mu (d_j u_i + d_i u_j) d_j phi_a - p d_i phi_a (no body force), by the collapsed
    4 x 4 x 4 Gauss rule; and int rho (u . grad) u dx (3,) by the same points."""
    linear = qmesh.linear_mesh
    gradients, volumes = _adapter.geometry(linear)
    values, deriv = _adapter.tet10_basis(_POINTS)                       # (Q, 10), (Q, 10, 4)
    U = np.asarray(velocity, dtype=float)
    P = np.asarray(pressure, dtype=float)
    out = np.zeros((qmesh.num_nodes, 3))
    convective = np.zeros(3)
    for start in range(0, qmesh.num_tets, _CHUNK):
        sl = slice(start, start + _CHUNK)
        tets = qmesh.tets[sl]
        w = 6.0 * volumes[sl, None] * _WEIGHTS[None, :]                  # (t, Q)
        grad = np.einsum("qnk,tki->tqni", deriv, gradients[sl])          # (t, Q, 10, 3)
        local = U[tets]                                                  # (t, 10, 3)
        u = np.einsum("qn,tnc->tqc", values, local)
        gu = np.einsum("tqnj,tnc->tqcj", grad, local)                    # du_c/dx_j
        p = np.einsum("qk,tk->tq", _POINTS, P[linear.tets[sl]])
        conv = rho * np.einsum("tqj,tqcj->tqc", u, gu)
        sym = mu * (gu + np.swapaxes(gu, -1, -2))
        re = (np.einsum("tq,qn,tqc->tnc", w, values, conv) + np.einsum("tq,tqcj,tqnj->tnc", w, sym, grad)
              - np.einsum("tq,tq,tqnc->tnc", w, p, grad))
        np.add.at(out, tets, re)
        convective += np.einsum("tq,tqc->c", w, conv)
    return out, convective


def _owning_tets(qmesh, faces):
    """(tet, position (F, 3) of the face's three corners among the tet's four vertices) of exterior faces (F, >= 3)."""
    linear = qmesh.linear_mesh
    n = linear.num_nodes
    tet_faces = linear.tets[:, OUTWARD_FACES].reshape(-1, 3)
    keys = _face_keys(tet_faces, n)
    order = np.argsort(keys)
    want = _face_keys(np.asarray(faces)[:, :3], n)
    at = order[np.searchsorted(keys[order], want)]
    if not np.array_equal(keys[at], want):
        raise RuntimeError("a boundary face is not a face of the mesh")
    tet = at // 4
    corners = np.asarray(faces)[:, :3]
    position = np.argmax(linear.tets[tet][:, None, :] == corners[:, :, None], axis=2)
    return tet, position


def _wall_share(qmesh, velocity, pressure, mu, faces, held):
    """int (sigma_h n)_i phi_a dS over exterior P2 faces (F, 6) of ``qmesh``, in the components ``held`` (F, 3) only:
    (n2, 3). sigma_h = -p_h I + mu (grad u_h + grad u_h^T) of the tetrahedron that owns the face, n its outward normal
    (the discrete traction of that face on the fluid), by the degree-6 face rule."""
    out = np.zeros((qmesh.num_nodes, 3))
    if not len(faces):
        return out
    linear = qmesh.linear_mesh
    gradients, _volumes = _adapter.geometry(linear)
    tet, position = _owning_tets(qmesh, faces)
    nq = len(_common.FACE_POINTS)
    bary = np.zeros((len(faces), nq, 4))
    rows = np.arange(len(faces))[:, None]
    for k in range(3):
        bary[rows, :, position[:, k:k + 1]] = _common.FACE_POINTS[None, :, k:k + 1].transpose(0, 2, 1)
    values, deriv = _adapter.tet10_basis(bary.reshape(-1, 4))
    values = values.reshape(len(faces), nq, 10)
    deriv = deriv.reshape(len(faces), nq, 10, 4)
    grad = np.einsum("fqnk,fki->fqni", deriv, gradients[tet])                   # (F, Q, 10, 3)
    local = np.asarray(velocity, dtype=float)[qmesh.tets[tet]]                  # (F, 10, 3)
    gu = np.einsum("fqnj,fnc->fqcj", grad, local)
    p = np.einsum("fqk,fk->fq", bary, np.asarray(pressure, dtype=float)[linear.tets[tet]])
    sigma = mu * (gu + np.swapaxes(gu, -1, -2)) - p[..., None, None] * np.eye(3)
    nodes = np.asarray(linear.nodes)
    corners = nodes[np.asarray(faces)[:, :3]]
    cross = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
    area2 = np.linalg.norm(cross, axis=1)
    normal = cross / area2[:, None]
    inward = nodes[linear.tets[tet]].mean(axis=1) - corners.mean(axis=1)
    normal[np.einsum("fi,fi->f", normal, inward) > 0] *= -1.0                   # out of the fluid
    t = np.einsum("fqij,fj->fqi", sigma, normal) * np.asarray(held, dtype=float)[:, None, :]
    w = area2[:, None] * _common.FACE_WEIGHTS[None, :]
    np.add.at(out, qmesh.tets[tet], np.einsum("fq,fqn,fqi->fni", w, values, t))
    return out


def _tag_nodes(qmesh, tags):
    if isinstance(tags, str):
        tags = (tags,)
    if isinstance(tags, (bytes, Mapping)) or not isinstance(tags, Sequence) or not len(tags):
        raise ValueError("tags must be a face tag or a nonempty sequence of face tags")
    found = []
    for tag in tags:
        if tag not in qmesh.tagged_faces or not len(qmesh.tagged_faces[tag]):
            raise ValueError(f"tag {tag!r} is not a nonempty exterior face tag of the result's mesh")
        found.append(np.asarray(qmesh.tagged_faces[tag]).ravel())
    return np.unique(np.concatenate(found))


def fluid_boundary_force_3d(result, tags, *, mass_density, dynamic_viscosity, prescribed_velocity=None,
                            traction=None):
    """The force (F_x, F_y, F_z) in N that the fluid of a ``NavierStokes3DResult`` exerts on the boundary ``tags``
    (a tag or a sequence): minus the sum of the discrete momentum residual tested with w = e_i on the P2 nodes of
    those faces (vertices and edge midpoints), consistent with the discrete solution. mass_density and
    dynamic_viscosity are the flow's constants (scalars). The residual has no body-force term: for a flow driven by
    a body force the result leaves out the body force's share on those nodes. On a face whose velocity is prescribed
    only in some components the free components' residual is the solver's own (about zero).

    prescribed_velocity and traction (the flow's own, {tag: value}; the interface of a coupled flow is a tag with
    the value (0, 0, 0)): when either is given, the other faces' share is taken out at the nodes the tags share with
    them, as the coupling does for its interface force: F = -sum_a (R_a - N_a - B_a), with N the consistent load of
    the tractions on faces not in ``tags`` and B, on the faces with a prescribed velocity not in ``tags``, the
    integral of their discrete traction against the node's P2 basis in the components they hold. Without them (the
    default) the residual at a shared node holds the neighbouring faces' reaction as well."""
    if not isinstance(result, NavierStokes3DResult):
        raise ValueError("result must be a galerkin.navier_stokes3d.NavierStokes3DResult")
    rho = _positive(mass_density, "mass_density")
    mu = _positive(dynamic_viscosity, "dynamic_viscosity")
    nodes = _tag_nodes(result.mesh, tags)
    residual, _c = _momentum_residual(result.mesh, result.velocity, result.pressure, rho, mu)
    if prescribed_velocity is None and traction is None:
        return -residual[nodes].sum(axis=0)
    own = {tags} if isinstance(tags, str) else set(tags)
    lifted = result.mesh.tagged_faces
    for name, given in (("prescribed_velocity", prescribed_velocity), ("traction", traction)):
        if given is not None and not isinstance(given, Mapping):
            raise ValueError(f"{name} must map face tags to values")
        for tag in given or {}:
            if tag not in lifted:
                raise ValueError(f"{name} names {tag!r}, which is not a face tag of the result's mesh")
    others = {t: v for t, v in (traction or {}).items() if t not in own}
    if others:
        residual = residual - _traction_load(result.mesh, others)
    on_tags = np.zeros(result.mesh.num_nodes, dtype=bool)
    on_tags[nodes] = True
    faces, held = [np.zeros((0, 6), dtype=np.int64)], [np.zeros((0, 3), dtype=bool)]
    for tag, value in (prescribed_velocity or {}).items():
        if tag in own:
            continue
        f = np.asarray(lifted[tag], dtype=np.int64)
        f = f[on_tags[f].any(axis=1)]
        if len(f):
            mask = np.zeros(3, dtype=bool)
            mask[list(_held_components(value))] = True
            faces.append(f)
            held.append(np.broadcast_to(mask, (len(f), 3)))
    residual = residual - _wall_share(result.mesh, result.velocity, result.pressure, mu, np.concatenate(faces),
                                      np.concatenate(held))
    return -residual[nodes].sum(axis=0)


def momentum_residual_3d(result, *, mass_density, dynamic_viscosity):
    """``(residual (n2, 3), convective (3,))`` of a ``NavierStokes3DResult``: the assembled momentum residual at its P2
    nodes (the residual ``fluid_boundary_force_3d`` sums, with no body-force or traction term) and int rho (u . grad) u
    dx by the same quadrature. The test functions sum to one, so the residual summed over every node equals
    ``convective`` up to rounding; a free row's residual is the solver's own (about zero, or a traction face's
    load)."""
    if not isinstance(result, NavierStokes3DResult):
        raise ValueError("result must be a galerkin.navier_stokes3d.NavierStokes3DResult")
    rho = _positive(mass_density, "mass_density")
    mu = _positive(dynamic_viscosity, "dynamic_viscosity")
    residual, convective = _momentum_residual(result.mesh, result.velocity, result.pressure, rho, mu)
    return readonly_copy(residual), readonly_copy(convective)


def traction_load_3d(result, traction):
    """The consistent load (n2, 3) in N of ``traction`` ({tag: (t_x, t_y, t_z) Pa}) on the P2 nodes of a
    ``NavierStokes3DResult``'s mesh, as the flow solver assembles it."""
    if not isinstance(result, NavierStokes3DResult):
        raise ValueError("result must be a galerkin.navier_stokes3d.NavierStokes3DResult")
    if not isinstance(traction, Mapping):
        raise ValueError("traction must map face tags to tractions (Pa)")
    return readonly_copy(_traction_load(result.mesh, traction))


#: the largest edge ratio of a tetrahedron for which solve_navier_stokes_3d's solver="gmres" is validated
EDGE_RATIO_LIMIT = float(_krylov.STRETCH_LIMIT)


def edge_ratio_3d(mesh):
    """The largest ratio of a tetrahedron's longest edge to its shortest over a ``Mesh3D`` (or a
    ``QuadraticMesh3D``'s vertices): the measure of the "gmres" warning of ``solve_fsi_steady_3d``."""
    if not isinstance(mesh, (Mesh3D, QuadraticMesh3D)):
        raise ValueError("mesh must be a galerkin.Mesh3D or QuadraticMesh3D")
    return float(_krylov.cell_stretch(mesh))


def thin_cell_ratio_3d(mesh):
    """The largest cell length over cell thickness of the tetrahedra of a ``Mesh3D`` (or a ``QuadraticMesh3D``'s
    vertices), about h/t for the cells of a plate h x h x t: the measure of the thin-solid warning of
    ``solve_fsi_steady_3d``, which warns above ``THIN_CELL_RATIO``."""
    if not isinstance(mesh, (Mesh3D, QuadraticMesh3D)):
        raise ValueError("mesh must be a galerkin.Mesh3D or QuadraticMesh3D")
    return _thin_solid(mesh.linear_mesh if isinstance(mesh, QuadraticMesh3D) else mesh)


# ============================================================================= the interface transfer

class _Interface:
    """The interface between the fluid's P2 mesh and the solid's P2 mesh.

    ``vertices`` are the fluid's interface vertices and ``solid_vertices`` the same points in the solid's numbering;
    ``midpoints`` are the fluid's interface edge-midpoint nodes, with their end vertices ``ends`` (positions in
    ``vertices``) and ``solid_midpoints`` the solid's midpoint nodes of the same edges. ``nodes`` (vertices, then
    midpoints) and ``solid_nodes`` correspond one to one. ``interpolate`` gives the fluid's interface positions from
    the solid's vertex values (T: a midpoint takes the mean of its end vertices); ``transfer`` hands each fluid
    interface force to the solid node at the same place."""

    def __init__(self, fluid_q, fmap, smap, solid_q):
        lifted = np.asarray(fluid_q.tagged_faces["interface"])
        nv = fluid_q.linear_mesh.num_nodes
        self.vertices = np.unique(lifted[:, :3])
        self.midpoints = np.unique(lifted[:, 3:])
        position = -np.ones(nv, dtype=np.int64)
        position[self.vertices] = np.arange(len(self.vertices))
        ends = fluid_q.edges[self.midpoints - nv]
        self.ends = position[ends]
        s_of = -np.ones(int(max(fmap.max(), smap.max())) + 1, dtype=np.int64)
        s_of[smap] = np.arange(len(smap))
        self.solid_vertices = s_of[fmap[self.vertices]]
        if np.any(self.solid_vertices < 0) or np.any(self.ends < 0):
            raise ValueError("the fluid's interface vertices are not all vertices of the solid region")
        pairs = np.sort(self.solid_vertices[self.ends], axis=1)
        nvs = solid_q.linear_mesh.num_nodes
        keys = pairs[:, 0] * np.int64(nvs) + pairs[:, 1]
        solid_keys = solid_q.edges[:, 0] * np.int64(nvs) + solid_q.edges[:, 1]
        at = np.searchsorted(solid_keys, keys)
        if np.any(at >= len(solid_keys)) or np.any(solid_keys[np.minimum(at, len(solid_keys) - 1)] != keys):
            raise ValueError("an interface edge of the fluid is not an edge of the solid region")
        self.solid_midpoints = nvs + at
        self.nodes = np.concatenate([self.vertices, self.midpoints])             # the fluid's interface P2 nodes
        self.solid_nodes = np.concatenate([self.solid_vertices, self.solid_midpoints])

    def interpolate(self, v):
        v = np.asarray(v, dtype=float)
        return np.concatenate([v, 0.5 * (v[self.ends[:, 0]] + v[self.ends[:, 1]])])

    def transfer(self, force):
        """(solid nodes, loads): the fluid's interface P2 forces, each on the solid node at the same place."""
        return self.solid_nodes, np.asarray(force, dtype=float).copy()


# ============================================================================= mesh motion

class _Extension:
    """The fluid mesh motion: per component, a P1 Laplace problem with element stiffness 1/volume ("volume") or 1
    ("uniform") times int grad N_a . grad N_b, the held (node, component) pairs given; its factorizations are kept."""

    def __init__(self, linear, held, weighting):
        gradients, volumes = _adapter.geometry(linear)
        k = np.einsum("tad,tbd->tab", gradients, gradients) * volumes[:, None, None]
        if weighting == "volume":
            k = k / volumes[:, None, None]
        tets = linear.tets
        n = linear.num_nodes
        self.K = sp.csr_matrix((k.ravel(), (np.repeat(tets, 4, axis=1).ravel(), np.tile(tets, (1, 4)).ravel())),
                               shape=(n, n)).tocsc()
        self.held = np.asarray(held, dtype=bool)                          # (n, 3)
        self.lu = []
        for c in range(3):
            free, fixed = np.flatnonzero(~self.held[:, c]), np.flatnonzero(self.held[:, c])
            rows = self.K[free]
            self.lu.append((free, fixed, rows[:, fixed].tocsr(),
                            splu(rows[:, free].tocsc()) if len(free) else None))

    def motion(self, values):
        """The displacement (n, 3) with ``values`` (n, 3) at the held pairs (other entries ignored)."""
        out = np.zeros(self.held.shape)
        for c, (free, fixed, coupling, lu) in enumerate(self.lu):
            out[fixed, c] = values[fixed, c]
            if lu is not None:
                out[free, c] = lu.solve(-(coupling @ out[fixed, c]))
        return out


# ============================================================================= inputs

def _held_components(value):
    """The velocity components a prescribed value holds (a constant with None entries leaves some free)."""
    if callable(value) or isinstance(value, (str, bytes)) or np.ndim(value) != 1 or len(value) != 3:
        return (0, 1, 2)
    return tuple(i for i, v in enumerate(value) if v is not None)


def _scaled(value, scale):
    """A prescribed velocity or traction multiplied by ``scale`` (None components stay None)."""
    if scale == 1.0:
        return value
    if callable(value):
        return lambda points, f=value: scale * np.asarray(f(points), dtype=float)
    return tuple(None if v is None else scale * float(v) for v in value)


def _traction_load(qmesh, traction):
    """The consistent load (n2, 3) of ``traction`` on the P2 nodes of ``qmesh``, as the flow solver assembles it."""
    shim = _common.Problem.__new__(_common.Problem)
    shim.mesh, shim.n2 = qmesh, qmesh.num_nodes
    return shim.traction_load(traction).reshape(-1, 3)


def _face_normals(mesh, tag):
    """The unit normals (F, 3) of the faces of ``tag`` (either orientation)."""
    p = np.asarray(mesh.nodes)[np.asarray(mesh.tagged_faces[tag])[:, :3]]
    n = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
    return n / np.linalg.norm(n, axis=1)[:, None]


def _holds_normal(mesh, tag, value):
    """Whether a prescribed velocity on ``tag`` holds the normal component on every face of it (no data: False)."""
    if value is None:
        return False
    comps = _held_components(value)
    free = [i for i in range(3) if i not in comps]
    if not free:
        return True
    return bool(np.max(np.abs(_face_normals(mesh, tag)[:, free])) <= 1e-9)


def _thin_solid(solid):
    """The largest cell length over cell thickness of the solid's tetrahedra: the square root of the ratio of the middle
    to the smallest eigenvalue of the second moment of each tetrahedron's vertices about their centroid (about h/t
    for the Kuhn cells of a plate h x h x t, and about 1 for a cell long in one direction only)."""
    p = np.asarray(solid.nodes, dtype=float)[np.asarray(solid.tets)]
    c = p - p.mean(axis=1, keepdims=True)
    lam = np.linalg.eigvalsh(np.einsum("tki,tkj->tij", c, c))
    return float(np.max(np.sqrt(lam[:, 1] / lam[:, 0])))


def _unpaired_faces(fluid, solid, prescribed_velocity, traction):
    """Warn about fluid faces that lie on the solid's boundary (the same three vertex positions) but share no nodes
    with it: they are not part of the interface."""
    xs, xf = np.asarray(solid.nodes, dtype=float), np.asarray(fluid.nodes, dtype=float)
    size = max(float(np.max(np.ptp(xf, axis=0))), float(np.max(np.ptp(xs, axis=0))))
    tol = 1e-9 * size

    def keys(x, faces):
        c = np.sort(np.round(x[np.asarray(faces)[:, :3]] / tol).astype(np.int64), axis=1)
        return {tuple(row) for row in c.reshape(len(c), -1).tolist()}
    solid_keys = set()
    for tag, faces in solid.tagged_faces.items():
        if tag != "interface":
            solid_keys |= keys(xs, faces)
    if not solid_keys:
        return
    for tag, faces in fluid.tagged_faces.items():
        if tag == "interface":
            continue
        c = np.sort(np.round(xf[np.asarray(faces)[:, :3]] / tol).astype(np.int64), axis=1)
        hits = sum(tuple(row) in solid_keys for row in c.reshape(len(c), -1).tolist())
        if not hits:
            continue
        if tag in prescribed_velocity:
            gets = "its prescribed velocity, and no load reaches the solid there"
        elif traction is not None and tag in traction:
            gets = "its traction, and no load reaches the solid there"
        else:
            gets = "zero traction (no data: the outflow condition), and the solid's side of them no load"
        warnings.warn(f"{hits} face(s) of the fluid tag {tag!r} lie on the solid's boundary but share no nodes with "
                      f"the solid, so they are not part of the coupled interface: the fluid there gets {gets}. Merge "
                      "the duplicate nodes so that the regions share them", UserWarning, stacklevel=4)


def _solid_constraints(solid_q, prescribed):
    """{(node, component): m} of the solid's QuadraticMesh3D from {tag: (u_x, u_y, u_z) with None for free}."""
    if not isinstance(prescribed, Mapping) or not prescribed:
        raise ValueError("prescribed_displacement must map solid face tags to displacements (m)")
    held = {}
    for tag, value in prescribed.items():
        if tag == "interface":
            raise ValueError("prescribed_displacement: the tag 'interface' is the coupled interface; the coupling "
                             "sets it")
        if tag not in solid_q.tagged_faces or not len(solid_q.tagged_faces[tag]):
            raise ValueError(f"prescribed_displacement tag {tag!r} is not an exterior face tag of the solid region "
                             f"({sorted(k for k in solid_q.tagged_faces if k != 'interface')})")
        refuse_text(f"prescribed_displacement[{tag!r}]", value)
        if isinstance(value, (bytes, Mapping)) or callable(value) or np.ndim(value) != 1 or len(value) != 3:
            raise ValueError(f"prescribed_displacement[{tag!r}] must be three components in m (None leaves one free)")
        comps = [(i, float(v)) for i, v in enumerate(value) if v is not None]
        if not comps or not all(np.isfinite(v) for _i, v in comps):
            raise ValueError(f"prescribed_displacement[{tag!r}] must hold at least one finite component")
        for node in np.unique(solid_q.tagged_faces[tag]).tolist():
            for i, v in comps:
                if (node, i) in held and held[(node, i)] != v:
                    raise ValueError(f"prescribed_displacement gives solid node {node} two values of component {i}")
                held[(node, i)] = v
    return held


def _int_at_least(value, name, minimum):
    if isinstance(value, str):
        refuse_text(name, value)
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)) or value < minimum:
        raise ValueError(f"{name} must be an integer >= {minimum}")
    return int(value)


def _choice(value, name, options):
    if not isinstance(value, str) or value not in options:
        raise ValueError(f"{name} must be one of {list(options)}, not {value!r}")
    return value


def estimated_direct_memory_gib(unknowns):
    """The memory (GiB) a "direct" flow solve of this many unknowns is estimated to need: the measured 9.2 GiB at
    115,700 unknowns scaled with the square of the unknowns (sparse LU fill of 3D meshes; a rough estimate)."""
    n, gib = _DIRECT_MEMORY_RECORD
    return gib * (unknowns / n) ** 2


# ============================================================================= the coupled problem

@dataclass(frozen=True, eq=False)
class SteadyFsi3DResult(ResultSurface):
    """A steady 3D fluid–structure equilibrium.

    flow: the ``NavierStokes3DResult`` on the deformed fluid mesh of the last iteration. solid: the
    ``NeoHookean3DResult`` of ``solve_hyperelastic_3d`` (whatever the model) on ``solid_mesh``, the straight-sided
    ``QuadraticMesh3D`` of the solid region in its reference configuration. fluid_mesh: the fluid region's
    ``Mesh3D`` in the reference configuration. fluid_node_map and solid_node_map: the parent node of each fluid and
    solid vertex. fluid_interface_nodes (M,) and fluid_interface_force (M, 3) N: the fluid's interface P2 nodes
    (vertices, then edge midpoints) and the force of the fluid on each (minus the momentum residual, less any
    traction load there); interface_nodes (M,): the solid's P2 nodes at the same places, and interface_force (M, 3) N
    the loads handed to them; coupling_history: the relative interface changes of the iterations of the last load
    step, load_step_histories those of every load step; smallest_volume_ratio: the smallest volume of a moved fluid
    tetrahedron over its reference volume."""
    flow: NavierStokes3DResult
    solid: NeoHookean3DResult
    solid_mesh: QuadraticMesh3D
    fluid_mesh: Mesh3D
    fluid_node_map: np.ndarray
    solid_node_map: np.ndarray
    interface_nodes: np.ndarray
    interface_force: np.ndarray
    fluid_interface_nodes: np.ndarray
    fluid_interface_force: np.ndarray
    coupling_history: tuple
    load_step_histories: tuple
    smallest_volume_ratio: float

    BASIS = "3d"
    UNITS = MappingProxyType({"interface_force": "N", "fluid_interface_force": "N", "coupling_history": "1",
                              "smallest_volume_ratio": "1"})


def _orientation(nodes, tets):
    p = nodes[tets]
    return np.einsum("ij,ij->i", np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), p[:, 3] - p[:, 0])


def _prepare(mesh, *, mass_density, dynamic_viscosity, prescribed_velocity, youngs_modulus, poisson_ratio,
             prescribed_displacement, model=None, fluid_region="fluid", solid_region="solid", coupling="iqn-ils",
             relative_tolerance=1e-8, iteration_limit=50, mesh_stiffness="volume", solver="direct",
             schur_complement=None, traction=None):
    """The checks and set-up of ``solve_fsi_steady_3d``: (_Problem, (tolerance, limit, coupling))."""
    for name, value in (("prescribed_velocity", prescribed_velocity), ("prescribed_displacement", prescribed_displacement),
                        ("fluid_region", fluid_region), ("solid_region", solid_region), ("traction", traction)):
        if not (name.endswith("_region") and isinstance(value, str)):
            refuse_text(name, value)
    if not isinstance(mesh, Mesh3D):
        raise ValueError("mesh must be a galerkin.Mesh3D with a fluid and a solid region")
    rho = _positive(mass_density, "mass_density")
    mu = _positive(dynamic_viscosity, "dynamic_viscosity")
    tolerance = _positive(relative_tolerance, "relative_tolerance")
    limit = _int_at_least(iteration_limit, "iteration_limit", 1)
    coupling = _choice(coupling, "coupling", ("iqn-ils", "aitken"))
    mesh_stiffness = _choice(mesh_stiffness, "mesh_stiffness", ("volume", "uniform"))
    _choice(solver, "solver", ("direct", "gmres"))
    model = StVenantKirchhoff() if model is None else model
    if not isinstance(prescribed_velocity, Mapping):
        raise ValueError("prescribed_velocity must map fluid face tags to velocities (m/s)")
    if mesh.regions is None or mesh.region_names is None:
        raise ValueError("mesh must have regions and region_names (a fluid and a solid region)")
    if fluid_region == solid_region:
        raise ValueError("fluid_region and solid_region must differ")
    for name, region in (("fluid_region", fluid_region), ("solid_region", solid_region)):
        if region not in mesh.region_names or not np.any(mesh.regions == mesh.region_names.index(region)):
            raise ValueError(f"{name} {region!r} is not a region of the mesh with tetrahedra "
                             f"(region_names {list(mesh.region_names)})")
    used = sorted({mesh.region_names[i] for i in np.unique(mesh.regions).tolist()} - {fluid_region, solid_region})
    if used:
        raise ValueError(f"the mesh has the region(s) {used} besides {fluid_region!r} and {solid_region!r}: "
                         "solve_fsi_steady_3d couples exactly one fluid and one solid region")
    if "interface" in mesh.tagged_faces or "interface" in prescribed_velocity or (
            isinstance(traction, Mapping) and "interface" in traction):
        raise ValueError("the tag 'interface' is reserved for the faces the fluid and solid regions share; rename "
                         "the mesh's or prescribed_velocity's tag 'interface'")
    f_in = mesh.regions == mesh.region_names.index(fluid_region)
    if not np.intersect1d(np.unique(mesh.tets[f_in]), np.unique(mesh.tets[~f_in])).size:
        raise ValueError(f"the regions {fluid_region!r} and {solid_region!r} share no interface nodes")
    fluid, fmap = region_submesh_3d(mesh, fluid_region)
    solid, smap = region_submesh_3d(mesh, solid_region)
    if "interface" not in fluid.tagged_faces:
        raise ValueError(f"the regions {fluid_region!r} and {solid_region!r} share no interface faces")
    exterior = sorted(t for t in fluid.tagged_faces if t != "interface")
    unknown = sorted(set(prescribed_velocity) - set(exterior))
    if unknown:
        raise ValueError(f"prescribed_velocity tags {unknown} are not exterior face tags of the fluid region "
                         f"({exterior})")
    if traction is not None:
        if not isinstance(traction, Mapping):
            raise ValueError("traction must map fluid face tags to tractions (Pa)")
        bad = sorted(set(traction) - set(exterior))
        if bad:
            raise ValueError(f"traction tags {bad} are not exterior face tags of the fluid region ({exterior})")
        both = sorted(set(traction) & set(prescribed_velocity))
        if both:
            raise ValueError(f"the tags {both} have both a prescribed velocity and a traction")
    if all(_holds_normal(fluid, tag, prescribed_velocity.get(tag)) for tag in exterior):
        raise ValueError(f"the fluid region {fluid_region!r} is enclosed: every one of its boundary tags {exterior} "
                         "holds its normal velocity, and the deforming solid closes the rest; an incompressible fluid "
                         "there has no solution for a moving interface. Leave the normal component of one boundary "
                         "free (no data, a traction, or None in that component)")
    _unpaired_faces(fluid, solid, prescribed_velocity, traction)
    thin = _thin_solid(solid)
    if thin > THIN_CELL_RATIO:
        warnings.warn(f"the solid has a tetrahedron {thin:.3g} times as long as it is thick (above "
                      f"{THIN_CELL_RATIO:g}): P2 tetrahedra that flat lock when the solid bends across them (one layer of "
                      "them in a clamped plate reached 0.80 of the plate's deflection at 6.3 and 0.03 at 50); refine "
                      "the solid along its plane or put more cells across its thickness",
                      UserWarning, stacklevel=3)
    fluid_q = QuadraticMesh3D(fluid)
    solid_q = QuadraticMesh3D(solid)
    held_solid = _solid_constraints(solid_q, prescribed_displacement)
    interface = _Interface(fluid_q, fmap, smap, solid_q)
    unknowns = 3 * fluid_q.num_nodes + fluid.num_nodes
    if solver == "gmres":
        stretch = _krylov.cell_stretch(fluid_q)
        if stretch > _krylov.STRETCH_LIMIT:
            warnings.warn(f"the fluid mesh has a tetrahedron whose longest edge is {stretch:.3g} times its shortest "
                          f"(above {_krylov.STRETCH_LIMIT:g}); solve_navier_stokes_3d's solver='gmres' is not validated "
                          "on stretched cells and may stall in the first coupling iteration; solver='direct' is the "
                          "validated choice there", UserWarning, stacklevel=3)
    if solver == "direct" and unknowns > DIRECT_WARNING_UNKNOWNS:
        warnings.warn(f"the flow has {unknowns} unknowns and solver='direct'; its sparse LU is estimated to need about "
                      f"{estimated_direct_memory_gib(unknowns):.0f} GiB (scaled from 9.2 GiB measured at 115,700 "
                      "unknowns); solver='gmres' needs far less", ResourceWarning, stacklevel=3)
    # the mesh motion: held at the interface and on the other fluid faces, except components left free by a slip
    # (a free component slides only where it is tangent to the face: an outflow (None, 0, 0) on a face normal to x
    # keeps its mesh in place in x)
    held = np.zeros((fluid.num_nodes, 3), dtype=bool)
    for tag in exterior:
        comps = _held_components(prescribed_velocity[tag]) if tag in prescribed_velocity else (0, 1, 2)
        normal = np.max(np.abs(_face_normals(fluid, tag)), axis=0)
        comps = sorted(set(comps) | {c for c in range(3) if normal[c] > 1e-9})
        nodes = np.unique(fluid.tagged_faces[tag])
        for c in comps:
            held[nodes, c] = True
    held[interface.vertices] = True
    extension = _Extension(fluid, held, mesh_stiffness)
    return _Problem(fluid, fmap, solid_q, smap, interface, extension, held_solid, prescribed_velocity, rho, mu,
                    youngs_modulus, poisson_ratio, model, solver, schur_complement,
                    traction), (tolerance, limit, coupling)


class _Problem:
    """One coupled problem after its checks: ``evaluate(d, flow)`` is one Dirichlet–Neumann pass from the interface
    displacement d (moved mesh, flow, transfer, solid)."""

    def __init__(self, fluid, fmap, solid_q, smap, interface, extension, held_solid, prescribed_velocity, rho, mu,
                 youngs_modulus, poisson_ratio, model, solver, schur_complement, traction=None):
        self.fluid, self.fmap, self.solid_q, self.smap = fluid, fmap, solid_q, smap
        self.interface, self.extension, self.held_solid = interface, extension, held_solid
        self.rho, self.mu, self.youngs_modulus, self.poisson_ratio, self.model = rho, mu, youngs_modulus, poisson_ratio, model
        self.solver, self.schur_complement = solver, schur_complement
        self.fluid_q_edges = QuadraticMesh3D(fluid).edges
        self.X0 = np.asarray(fluid.nodes, dtype=float)
        self.sign = np.sign(_orientation(self.X0, fluid.tets))
        self.extent = float(np.max(np.ptp(self.X0, axis=0)))
        self.velocity_bc = dict(prescribed_velocity)
        self.velocity_bc["interface"] = (0.0, 0.0, 0.0)
        self.traction = None if traction is None else dict(traction)
        self.positions = self.X0
        # the faces with a prescribed velocity that touch an interface node, with the components they hold
        lifted = QuadraticMesh3D(fluid).tagged_faces
        on_interface = np.zeros(QuadraticMesh3D(fluid).num_nodes, dtype=bool)
        on_interface[interface.nodes] = True
        faces, held = [np.zeros((0, 6), dtype=np.int64)], [np.zeros((0, 3), dtype=bool)]
        self.share_tags = []
        for tag, value in prescribed_velocity.items():
            f = np.asarray(lifted[tag], dtype=np.int64)
            f = f[on_interface[f].any(axis=1)]
            if len(f):
                mask = np.zeros(3, dtype=bool)
                mask[list(_held_components(value))] = True
                faces.append(f)
                held.append(np.broadcast_to(mask, (len(f), 3)))
                self.share_tags.append(tag)
        self.share_faces, self.share_held = np.concatenate(faces), np.concatenate(held)

    def fluid_force(self, flow, traction):
        """The force (M, 3) of the fluid on the solid at the fluid's interface P2 nodes."""
        residual, _conv = _momentum_residual(flow.mesh, flow.velocity, flow.pressure, self.rho, self.mu)
        # an interface node on another face: the residual there is the reaction of the boundary around it, the
        # interface's share and the other face's. A traction face's share is its traction load (a face without data:
        # zero); a face with a prescribed velocity takes, in the components it holds, the integral of its discrete
        # traction (and zero, its natural traction, in a free one)
        if traction is not None:
            residual = residual - _traction_load(flow.mesh, traction)
        residual = residual - _wall_share(flow.mesh, flow.velocity, flow.pressure, self.mu, self.share_faces,
                                          self.share_held)
        return -residual[self.interface.nodes]

    def volume_ratio(self):
        """The smallest volume of a tetrahedron of the last moved fluid mesh over its reference volume."""
        return float(np.min(_orientation(self.positions, self.fluid.tets) / _orientation(self.X0, self.fluid.tets)))

    def evaluate(self, d, flow, k, history, scale=1.0, where=""):
        """(flow, fluid interface force, solid loads, solid result, new interface displacement) from d, with the
        inflow and the tractions multiplied by ``scale`` (a load step)."""
        fluid, interface = self.fluid, self.interface
        values = np.zeros((fluid.num_nodes, 3))
        values[interface.vertices] = d
        x = self.X0 + self.extension.motion(values)
        bad = np.flatnonzero(_orientation(x, fluid.tets) * self.sign <= 0)
        if len(bad):
            raise FsiConvergenceError(f"the moved fluid mesh inverts or collapses tetrahedron {int(bad[0])} of the "
                                      f"fluid region ({len(bad)} such) in coupling iteration {k}{where}", history)
        self.positions = x
        moved = Mesh3D(x, fluid.tets, tagged_faces=fluid.tagged_faces)
        velocity_bc = {tag: _scaled(v, scale) for tag, v in self.velocity_bc.items()}
        traction = None if self.traction is None else {tag: _scaled(v, scale) for tag, v in self.traction.items()}
        try:
            flow = solve_navier_stokes_3d(moved, mass_density=self.rho, dynamic_viscosity=self.mu,
                                          prescribed_velocity=velocity_bc, traction=traction,
                                          initial_velocity=None if flow is None else np.asarray(flow.velocity),
                                          solver=self.solver, schur_complement=self.schur_complement)
        except ValueError as error:
            if "two values" not in str(error):
                raise
            moved_by = float(np.max(np.linalg.norm(d, axis=1))) if len(d) else 0.0
            raise ValueError(f"coupling iteration {k}{where}: {error}. The node is an interface node that also lies on "
                             f"a fluid face with a prescribed velocity ({', '.join(map(repr, self.share_tags))}); the "
                             "interface is no-slip (its velocity is zero), and the velocity prescribed on that face, "
                             "evaluated where the solid has moved the node (the interface moves by up to "
                             f"{moved_by:.3g} m now), is not zero. Hold the solid's interface edge on that face "
                             "(prescribed_displacement), or prescribe a velocity there that is zero wherever the moving "
                             "interface can meet the face") from error
        except NavierStokesConvergenceError as error:
            text = (str(error).replace("a Reynolds-number continuation through initial_velocity may help",
                                       "a ramp of the inflow through load_steps may help")
                    .replace("gradually through initial_velocity", "gradually through load_steps"))
            raise FsiConvergenceError(f"the flow solve failed in coupling iteration {k}{where}: {text}",
                                      history) from error
        if not np.array_equal(flow.edges, self.fluid_q_edges):
            raise RuntimeError("the moved fluid mesh changed its P2 numbering")
        fluid_force = self.fluid_force(flow, traction)
        nodes, load = interface.transfer(fluid_force)
        force = {}
        for n, f in zip(np.asarray(nodes).tolist(), load):
            force[int(n)] = tuple(np.asarray(force.get(int(n), (0.0, 0.0, 0.0))) + f)
        try:
            sres = solve_hyperelastic_3d(self.solid_q, youngs_modulus=self.youngs_modulus,
                                         poisson_ratio=self.poisson_ratio, prescribed_displacement=self.held_solid,
                                         model=self.model, force=force, load_steps=1, relative_tolerance=SOLID_TOLERANCE)
        except HyperelasticConvergenceError as error:
            raise FsiConvergenceError(f"the solid solve failed in coupling iteration {k}{where}: {error}; a ramp "
                                      "through load_steps may help", history) from error
        return flow, fluid_force, load, sres, np.asarray(sres.displacement)[interface.solid_vertices]


def solve_fsi_steady_3d(mesh, *, mass_density, dynamic_viscosity, prescribed_velocity, youngs_modulus, poisson_ratio,
                        prescribed_displacement, model=None, fluid_region="fluid", solid_region="solid",
                        coupling="iqn-ils", relative_tolerance=1e-8, iteration_limit=50, mesh_stiffness="volume",
                        solver="direct", schur_complement=None, traction=None, load_steps=1, on_iteration=None):
    """Steady 3D fluid–structure interaction on one conforming ``Mesh3D`` with a fluid and a solid region; returns a
    :class:`SteadyFsi3DResult`.

    mesh: a galerkin ``Mesh3D`` (for example ``galerkin.from_mesher`` of ``meshine.extrude``) with exactly the two
    regions ``fluid_region`` and ``solid_region``, sharing the nodes of their interface faces; every exterior face
    tagged, and no tag named "interface" (the coupling names the shared faces so).
    mass_density (kg/m^3) and dynamic_viscosity (Pa s): the fluid's constants. prescribed_velocity {tag: value}: the
    fluid's exterior face tags as in ``solve_navier_stokes_3d`` (a constant 3-vector, with None for a free component,
    or a callable of the points); the interface is no-slip; a fluid face without data is traction free
    (do-nothing); traction {tag: value} gives a fluid face the traction sigma n (Pa), as in ``solve_navier_stokes_3d``.
    A fluid whose every face holds its normal velocity (with the deforming solid closing the rest) is refused; a face
    with no data, a traction, or a free normal component (``(None, 0.0, 0.0)`` on a face normal to x) keeps it open.
    load_steps (1): the inflow and the tractions are ramped in this many equal steps, each coupled to the tolerance
    from the state of the step before (for a soft solid or a fast flow that fails from rest).
    youngs_modulus (Pa), poisson_ratio and model: the solid's material in ``solve_hyperelastic_3d`` (model None is
    ``StVenantKirchhoff()``, the law of the benchmarks; any of its models is accepted). prescribed_displacement
    {tag: (u_x, u_y, u_z)} in m on the solid's exterior face tags, None for a free component (for example
    ``(None, None, 0.0)`` on a plane-strain side); it holds every P2 node of those faces. The solid's Newton
    iteration runs to ``SOLID_TOLERANCE`` (1e-10) in one load step (halved by the solver when it fails). The fluid's
    interface P2 forces load the solid's P2 nodes at the same places.
    coupling: "iqn-ils" (default) or "aitken"; both start with the relaxation 0.5. relative_tolerance: the coupling
    stops when the change of the interface displacement is at most this fraction of its size (1e-8); after
    ``iteration_limit`` (50) updates FsiConvergenceError is raised with the change history, and no result.
    mesh_stiffness: "volume" (the extension's element stiffness 1/volume, default) or "uniform".
    solver and schur_complement: the flow's linear solver, as in ``solve_navier_stokes_3d``; a "direct" request
    above 150,000 unknowns warns (ResourceWarning) with the memory it is estimated to need, and "gmres" on a fluid
    mesh whose tetrahedra are stretched beyond the flow solver's validated edge ratio (4) warns (UserWarning) before
    the first solve.
    A moved fluid mesh that inverts a tetrahedron raises FsiConvergenceError naming it; a flow or solid solve that
    fails raises FsiConvergenceError with that error chained. Regions that share no
    interface, a third region, a tag "interface" and an enclosed fluid are refused (ValueError). A converged state
    whose moved fluid mesh has a tetrahedron squeezed below ``SQUEEZE_WARNING`` (0.3) of its reference volume warns
    (UserWarning).
    on_iteration: None, or a callable given one mapping after every coupling iteration: ``load_step`` (1-based),
    ``load_steps``, ``iteration`` (0-based), ``change`` (the relative interface change of that iteration) and
    ``converged``; when ``converged`` is True it also holds the load step's state, ``interface_displacement`` (the
    solid's interface vertices, m), ``flow`` (the ``NavierStokes3DResult``) and ``solid`` (the
    ``NeoHookean3DResult``). It is for progress records only: it is called after the iteration's numbers are fixed,
    its return value is ignored and it changes no computed number; an exception it raises propagates."""
    if on_iteration is not None and not callable(on_iteration):
        raise ValueError("on_iteration must be None or a callable of one mapping")
    problem, (tolerance, limit, coupling) = _prepare(
        mesh, mass_density=mass_density, dynamic_viscosity=dynamic_viscosity, prescribed_velocity=prescribed_velocity,
        youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, prescribed_displacement=prescribed_displacement,
        model=model, fluid_region=fluid_region, solid_region=solid_region, coupling=coupling,
        relative_tolerance=relative_tolerance, iteration_limit=iteration_limit, mesh_stiffness=mesh_stiffness,
        solver=solver, schur_complement=schur_complement, traction=traction)
    steps = _int_at_least(load_steps, "load_steps", 1)
    interface = problem.interface
    d = np.zeros((len(interface.vertices), 3))
    flow, histories = None, []
    for step in range(1, steps + 1):
        where = "" if steps == 1 else f" of load step {step} of {steps}"
        flow, d, fluid_force, load, sres, history = _couple(problem, d, flow, step / steps, where, tolerance, limit,
                                                            coupling, _reporter(on_iteration, step, steps))
        histories.append(tuple(history))
    ratio = problem.volume_ratio()
    if ratio < SQUEEZE_WARNING:
        warnings.warn(f"the converged fluid mesh squeezes a tetrahedron to {ratio:.3g} of its reference volume (below "
                      f"{SQUEEZE_WARNING:g}); the flow there is computed on badly shaped cells: refine near the "
                      "interface or use mesh_stiffness='volume'", UserWarning, stacklevel=2)
    return SteadyFsi3DResult(flow=flow, solid=sres, solid_mesh=problem.solid_q, fluid_mesh=problem.fluid,
                             fluid_node_map=readonly_copy(problem.fmap), solid_node_map=readonly_copy(problem.smap),
                             interface_nodes=readonly_copy(interface.solid_nodes),
                             interface_force=readonly_copy(load),
                             fluid_interface_nodes=readonly_copy(interface.nodes),
                             fluid_interface_force=readonly_copy(fluid_force), coupling_history=histories[-1],
                             load_step_histories=tuple(histories), smallest_volume_ratio=ratio)


def _reporter(on_iteration, step, steps):
    """The per-iteration call of ``on_iteration`` for one load step, or None."""
    if on_iteration is None:
        return None

    def report(k, change, converged, state=None):
        record = {"load_step": step, "load_steps": steps, "iteration": k, "change": change, "converged": converged}
        if state is not None:
            record.update(state)
        on_iteration(MappingProxyType(record))
    return report


def _couple(problem, d, flow, scale, where, tolerance, limit, coupling, report=None):
    """One load step: the Dirichlet–Neumann iteration from d to the tolerance."""
    history, res_hist, out_hist = [], [], []
    prev_r, omega = None, _FIRST_RELAXATION
    for k in range(limit + 1):
        flow, fluid_force, load, sres, out = problem.evaluate(d, flow, k, history, scale, where)
        r = (out - d).ravel()
        size = max(float(np.linalg.norm(out)), 1e-14 * problem.extent)
        change = float(np.linalg.norm(r)) / size
        history.append(change)
        if report is not None:
            done = change <= tolerance
            report(k, change, done, {"interface_displacement": readonly_copy(out), "flow": flow, "solid": sres}
                   if done else None)
        if change <= tolerance:
            break
        if k == limit:
            raise FsiConvergenceError(f"the coupling did not converge in {limit} iterations{where} (last change "
                                      f"{change:.3e})", history)
        if coupling == "aitken":
            if prev_r is not None:
                dr = r - prev_r
                den = float(dr @ dr)
                if den > 0:
                    omega = -omega * float(prev_r @ dr) / den
            prev_r = r
            d = d + omega * (out - d)
            continue
        res_hist.append(r)
        out_hist.append(out.ravel())
        V = [res_hist[i] - res_hist[i - 1] for i in range(len(res_hist) - 1, 0, -1)][:len(r)]
        W = [out_hist[i] - out_hist[i - 1] for i in range(len(out_hist) - 1, 0, -1)][:len(r)]
        while V:
            Q, Rm = np.linalg.qr(np.stack(V, axis=1))
            diag = np.abs(np.diag(Rm))
            low = np.flatnonzero(diag < _IQN_FILTER * max(float(diag.max()), np.finfo(float).tiny))
            if not len(low):
                break
            del V[int(low.max())], W[int(low.max())]                   # the oldest offending column
        if V:
            d = (out.ravel() + np.stack(W, axis=1) @ np.linalg.solve(Rm, -(Q.T @ r))).reshape(d.shape)
        else:
            d = d + _FIRST_RELAXATION * (out - d)
    return flow, out, fluid_force, load, sres, history
