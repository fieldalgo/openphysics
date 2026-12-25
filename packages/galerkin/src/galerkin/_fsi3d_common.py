# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The pieces of the 3D fluid–structure coupling shared by galerkin.fsi3d (steady) and galerkin.fsi3d_transient:
region submeshes, the interface between the fluid's and the solid's P2 meshes, the mesh extension, the share of a
neighbouring face with a prescribed velocity in the interface load, the input checks and the problem set-up.

Package-private: both solvers import it so that neither reads the other's private names. Moved unchanged from
galerkin.fsi3d.
"""
import warnings
from collections.abc import Mapping
from types import SimpleNamespace

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from . import _stokes3d_adapter as _adapter
from . import _stokes3d_common as _common
from ._public import refuse_text
from .hyperelasticity3d import StVenantKirchhoff
from .mesh3d import OUTWARD_FACES, Mesh3D
from .quadratic_mesh3d import QuadraticMesh3D

#: a solid tetrahedron longer than this many times its thickness warns (bending locking; see thin_solid)
THIN_CELL_RATIO = 4.5


def positive(value, name):
    if isinstance(value, str):
        refuse_text(name, value)
    if isinstance(value, (bool, np.bool_)) or not np.isscalar(value) or not np.isreal(value):
        raise ValueError(f"{name} must be a real number")
    value = float(value)
    if not (np.isfinite(value) and value > 0):
        raise ValueError(f"{name} must be finite and > 0")
    return value


def face_keys(faces, n):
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
    mine_keys = face_keys(mine, n)
    other_keys = face_keys(mesh.tets[~inside][:, OUTWARD_FACES].reshape(-1, 3), n)
    nodes_used = np.unique(tets)
    new = -np.ones(n, dtype=np.int64)
    new[nodes_used] = np.arange(len(nodes_used))
    tagged = {}
    for tag, faces in mesh.tagged_faces.items():
        faces = np.asarray(faces, dtype=np.int64).reshape(-1, 3)
        keep = np.isin(face_keys(faces, n), mine_keys)
        if np.any(keep):
            tagged[tag] = new[faces[keep]]
    shared = np.isin(mine_keys, other_keys)
    if np.any(shared):
        tagged["interface"] = new[mine[shared]]
    sub = Mesh3D(np.asarray(mesh.nodes, dtype=float)[nodes_used], new[tets], tagged_faces=tagged)
    return sub, nodes_used


def owning_tets(qmesh, faces):
    """(tet, position (F, 3) of the face's three corners among the tet's four vertices) of exterior faces (F, >= 3)."""
    linear = qmesh.linear_mesh
    n = linear.num_nodes
    tet_faces = linear.tets[:, OUTWARD_FACES].reshape(-1, 3)
    keys = face_keys(tet_faces, n)
    order = np.argsort(keys)
    want = face_keys(np.asarray(faces)[:, :3], n)
    at = order[np.searchsorted(keys[order], want)]
    if not np.array_equal(keys[at], want):
        raise RuntimeError("a boundary face is not a face of the mesh")
    tet = at // 4
    corners = np.asarray(faces)[:, :3]
    position = np.argmax(linear.tets[tet][:, None, :] == corners[:, :, None], axis=2)
    return tet, position


def wall_share(qmesh, velocity, pressure, mu, faces, held):
    """int (sigma_h n)_i phi_a dS over exterior P2 faces (F, 6) of ``qmesh``, in the components ``held`` (F, 3) only:
    (n2, 3). sigma_h = -p_h I + mu (grad u_h + grad u_h^T) of the tetrahedron that owns the face, n its outward normal
    (the discrete traction of that face on the fluid), by the degree-6 face rule."""
    out = np.zeros((qmesh.num_nodes, 3))
    if not len(faces):
        return out
    linear = qmesh.linear_mesh
    gradients, _volumes = _adapter.geometry(linear)
    tet, position = owning_tets(qmesh, faces)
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


# ============================================================================= the interface transfer

class Interface:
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

class Extension:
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

def held_components(value):
    """The velocity components a prescribed value holds (a constant with None entries leaves some free)."""
    if callable(value) or isinstance(value, (str, bytes)) or np.ndim(value) != 1 or len(value) != 3:
        return (0, 1, 2)
    return tuple(i for i, v in enumerate(value) if v is not None)


def face_normals(mesh, tag):
    """The unit normals (F, 3) of the faces of ``tag`` (either orientation)."""
    p = np.asarray(mesh.nodes)[np.asarray(mesh.tagged_faces[tag])[:, :3]]
    n = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
    return n / np.linalg.norm(n, axis=1)[:, None]


def holds_normal(mesh, tag, value):
    """Whether a prescribed velocity on ``tag`` holds the normal component on every face of it (no data: False)."""
    if value is None:
        return False
    comps = held_components(value)
    free = [i for i in range(3) if i not in comps]
    if not free:
        return True
    return bool(np.max(np.abs(face_normals(mesh, tag)[:, free])) <= 1e-9)


def thin_solid(solid):
    """The largest cell length over cell thickness of the solid's tetrahedra: the square root of the ratio of the middle
    to the smallest eigenvalue of the second moment of each tetrahedron's vertices about their centroid (about h/t
    for the Kuhn cells of a plate h x h x t, and about 1 for a cell long in one direction only)."""
    p = np.asarray(solid.nodes, dtype=float)[np.asarray(solid.tets)]
    c = p - p.mean(axis=1, keepdims=True)
    lam = np.linalg.eigvalsh(np.einsum("tki,tkj->tij", c, c))
    return float(np.max(np.sqrt(lam[:, 1] / lam[:, 0])))


def unpaired_faces(fluid, solid, prescribed_velocity, traction, stacklevel=4):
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


def solid_constraints(solid_q, prescribed):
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


def int_at_least(value, name, minimum):
    if isinstance(value, str):
        refuse_text(name, value)
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)) or value < minimum:
        raise ValueError(f"{name} must be an integer >= {minimum}")
    return int(value)


def choice(value, name, options):
    if not isinstance(value, str) or value not in options:
        raise ValueError(f"{name} must be one of {list(options)}, not {value!r}")
    return value


def orientation(nodes, tets):
    p = nodes[tets]
    return np.einsum("ij,ij->i", np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), p[:, 3] - p[:, 0])


def share_faces(fluid_q, interface, prescribed_velocity):
    """(faces (F, 6), held (F, 3), tags): the P2 faces with a prescribed velocity that touch an interface node, the
    components each holds, and their tags."""
    lifted = fluid_q.tagged_faces
    on_interface = np.zeros(fluid_q.num_nodes, dtype=bool)
    on_interface[interface.nodes] = True
    faces, held, tags = [np.zeros((0, 6), dtype=np.int64)], [np.zeros((0, 3), dtype=bool)], []
    for tag, value in prescribed_velocity.items():
        f = np.asarray(lifted[tag], dtype=np.int64)
        f = f[on_interface[f].any(axis=1)]
        if len(f):
            mask = np.zeros(3, dtype=bool)
            mask[list(held_components(value))] = True
            faces.append(f)
            held.append(np.broadcast_to(mask, (len(f), 3)))
            tags.append(tag)
    return np.concatenate(faces), np.concatenate(held), tags


def prepare(mesh, *, mass_density, dynamic_viscosity, prescribed_velocity, youngs_modulus, poisson_ratio,
             prescribed_displacement, model=None, fluid_region="fluid", solid_region="solid", coupling="iqn-ils",
             relative_tolerance=1e-8, iteration_limit=50, mesh_stiffness="volume", solver="direct",
             traction=None, caller="solve_fsi_steady_3d", stacklevel=3):
    """The checks and set-up shared by ``solve_fsi_steady_3d`` and ``solve_transient_fsi_3d``: a namespace of the
    regions, their meshes, the interface, the extension, the solid's held components and the checked numbers.
    ``stacklevel`` is that of a warning raised here as seen from the public solver's caller."""
    for name, value in (("prescribed_velocity", prescribed_velocity), ("prescribed_displacement", prescribed_displacement),
                        ("fluid_region", fluid_region), ("solid_region", solid_region), ("traction", traction)):
        if not (name.endswith("_region") and isinstance(value, str)):
            refuse_text(name, value)
    if not isinstance(mesh, Mesh3D):
        raise ValueError("mesh must be a galerkin.Mesh3D with a fluid and a solid region")
    rho = positive(mass_density, "mass_density")
    mu = positive(dynamic_viscosity, "dynamic_viscosity")
    tolerance = positive(relative_tolerance, "relative_tolerance")
    limit = int_at_least(iteration_limit, "iteration_limit", 1)
    coupling = choice(coupling, "coupling", ("iqn-ils", "aitken"))
    mesh_stiffness = choice(mesh_stiffness, "mesh_stiffness", ("volume", "uniform"))
    choice(solver, "solver", ("direct", "gmres"))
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
                         f"{caller} couples exactly one fluid and one solid region")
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
    if all(holds_normal(fluid, tag, prescribed_velocity.get(tag)) for tag in exterior):
        raise ValueError(f"the fluid region {fluid_region!r} is enclosed: every one of its boundary tags {exterior} "
                         "holds its normal velocity, and the deforming solid closes the rest; an incompressible fluid "
                         "there has no solution for a moving interface. Leave the normal component of one boundary "
                         "free (no data, a traction, or None in that component)")
    unpaired_faces(fluid, solid, prescribed_velocity, traction, stacklevel + 1)
    thin = thin_solid(solid)
    if thin > THIN_CELL_RATIO:
        warnings.warn(f"the solid has a tetrahedron {thin:.3g} times as long as it is thick (above "
                      f"{THIN_CELL_RATIO:g}): P2 tetrahedra that flat lock when the solid bends across them (one layer of "
                      "them in a clamped plate reached 0.80 of the plate's deflection at 6.3 and 0.03 at 50); refine "
                      "the solid along its plane or put more cells across its thickness",
                      UserWarning, stacklevel=stacklevel)
    fluid_q = QuadraticMesh3D(fluid)
    solid_q = QuadraticMesh3D(solid)
    held_solid = solid_constraints(solid_q, prescribed_displacement)
    interface = Interface(fluid_q, fmap, smap, solid_q)
    unknowns = 3 * fluid_q.num_nodes + fluid.num_nodes
    # the mesh motion: held at the interface and on the other fluid faces, except components left free by a slip
    # (a free component slides only where it is tangent to the face: an outflow (None, 0, 0) on a face normal to x
    # keeps its mesh in place in x)
    held = np.zeros((fluid.num_nodes, 3), dtype=bool)
    for tag in exterior:
        comps = held_components(prescribed_velocity[tag]) if tag in prescribed_velocity else (0, 1, 2)
        normal = np.max(np.abs(face_normals(fluid, tag)), axis=0)
        comps = sorted(set(comps) | {c for c in range(3) if normal[c] > 1e-9})
        nodes = np.unique(fluid.tagged_faces[tag])
        for c in comps:
            held[nodes, c] = True
    held[interface.vertices] = True
    extension = Extension(fluid, held, mesh_stiffness)
    return SimpleNamespace(fluid=fluid, fmap=fmap, fluid_q=fluid_q, solid_q=solid_q, smap=smap, interface=interface,
                           extension=extension, held_solid=held_solid, rho=rho, mu=mu, model=model, tolerance=tolerance,
                           limit=limit, coupling=coupling, unknowns=unknowns, exterior=exterior)
