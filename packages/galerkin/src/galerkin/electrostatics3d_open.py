# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D electrostatics in open space: the mesh ends on a sphere and a Kelvin-transformed ball carries the exterior.

Solves ``-div(eps0 eps_r grad V) = rho`` on a galerkin.Mesh3D in metres, as galerkin.electrostatics3d does,
but with ``V -> 0`` at infinity instead of an insulated or grounded outer wall; see
docs/packages/galerkin/electrostatics_3d_open.md. The mesh must end on a sphere ``|x - c| = R`` (a tagged
boundary) beyond which space is homogeneous and charge-free. Outside the sphere the potential ``u`` has the
Kelvin image ``w(y) = (R/|y - c|) u(c + R^2 (y - c)/|y - c|^2)``, harmonic and regular in the ball
``|y - c| < R``, equal to ``u`` on the sphere, with

    int_{|x-c|>R} |grad u|^2 = int_{|y-c|<R} |grad w|^2 + (1/R) int_S w^2.

The exterior energy is therefore a second P1 stiffness on an image ball, built here from the sphere's
triangulation and sharing its nodes, plus a surface mass term on the sphere. The global matrix stays sparse
and symmetric; there is no truncation error, only the discretisation error. galerkin.electrostatics3d is
not changed.

The public functions take keyword-only SI registry names; a str for a quantity raises TypeError. Complex
values follow exp(-i omega t) as in galerkin.electrostatics3d. NumPy and SciPy only.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from numbers import Integral
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.constants import epsilon_0
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu

from . import _electrostatics_common as common
from ._conventions import to_kernel, to_public
from ._potential_differences import edge_differences, flux, local_gradient
from ._public import ResultSurface, refuse_text
from ._tetra_materials import refuse_live_3d
from .core.checks import readonly_copy
from .core import tets as core_tets
from .mesh3d import Mesh3D

__all__ = ["OpenElectrostatics3DResult", "kelvin_image_mesh", "solve_electrostatics_3d_open",
           "capacitance_matrix_3d_open"]

#: nodes of the open boundary must lie on one sphere to this fraction of its radius
SPHERE_TOLERANCE = 1e-8
INFINITY = "infinity"


@dataclass(frozen=True)
class KelvinImage:
    """The Kelvin image of the exterior of an open boundary sphere.

    Fields: center (3,) m and radius m of the sphere; faces (F, 3), the sphere's triangles in mesh node ids,
    wound outward; mesh, the image ball (a Mesh3D in image coordinates, m, its exterior faces tagged
    ``"sphere"``); node_ids (M,), the node of the combined system for each image-mesh node: the sphere's own
    mesh node ids, then ``mesh.num_nodes + k`` for the image's interior nodes; layers, the number of
    concentric layers; center_node, the image-mesh index of the node at the centre (it stands for infinity);
    max_dihedral_angle, degrees, the largest dihedral angle of the image tetrahedra. With a plane (a half
    space): plane_nodes, the image-mesh indices of the image nodes on the plane, and plane_normal (3,), the unit
    normal of the plane pointing into the half space; the image is a half ball whose flat faces are tagged
    ``"plane"``. Both are None for a full sphere.
    """
    center: np.ndarray
    radius: float
    faces: np.ndarray
    mesh: Mesh3D
    node_ids: np.ndarray
    layers: int
    center_node: int
    max_dihedral_angle: float
    plane_nodes: np.ndarray = None
    plane_normal: np.ndarray = None


@dataclass(frozen=True)
class OpenElectrostatics3DResult(ResultSurface):
    """A 3D electrostatic result in open space, in SI.

    The fields of galerkin.electrostatics3d.Electrostatics3DResult (potential, E and D per tetrahedron,
    permittivity, applied/reaction/residual nodal charges, conductor node ids, charges per conductor and
    the free charge), on the given mesh, with: stored_energy, the energy of all space (exterior included);
    charge[``"infinity"``], the charge at infinity, minus the flux through the sphere, so that conductor,
    free and infinity charges sum to zero; image, the KelvinImage; image_potential (M,) V, the image
    function w on image.mesh (its value at the centre node is ``Q_net / (4 pi eps0 eps_out R)``);
    exterior_relative_permittivity. Arrays are read-only snapshots; ``.units`` maps quantity fields to SI.
    """
    mesh: Mesh3D
    electric_potential: np.ndarray
    electric_field: np.ndarray
    electric_flux_density: np.ndarray
    relative_permittivity: np.ndarray
    stored_energy: float
    applied_charge: np.ndarray
    reaction_charge: np.ndarray
    residual_charge: np.ndarray
    conductor_node_ids: dict
    charge: dict
    free_charge: float
    image: KelvinImage
    image_potential: np.ndarray
    exterior_relative_permittivity: complex

    BASIS = "3d"
    PER_DEPTH_KIND = "charges and energies"
    UNITS = MappingProxyType({
        "electric_potential": "V", "electric_field": "V/m", "electric_flux_density": "C/m^2",
        "relative_permittivity": "1", "stored_energy": "J", "applied_charge": "C", "reaction_charge": "C",
        "residual_charge": "C", "charge": "C", "free_charge": "C", "image_potential": "V",
        "exterior_relative_permittivity": "1"})


def _number(value):
    value = np.asarray(value)
    return complex(value) if value.dtype.kind == "c" else float(value)


def _geometry(mesh):
    if not isinstance(mesh, Mesh3D):
        raise TypeError("the open-boundary 3D electrostatic solve takes a galerkin.Mesh3D (use from_mesher)")
    mesh.check()
    if not mesh.num_tets or not np.all(np.isfinite(mesh.nodes)):
        raise ValueError("electrostatic solve requires a nonempty mesh with finite coordinates")
    try:
        gradients, volumes = core_tets.tet_gradients(mesh)
    except np.linalg.LinAlgError as exc:
        raise ValueError("electrostatic mesh has a singular tetrahedron") from exc
    if np.any(volumes <= 0) or not np.all(np.isfinite(volumes)):
        raise ValueError("electrostatic mesh must have positive finite tetrahedron volumes")
    core_tets.refuse_subnormal_volumes(volumes)
    return gradients, volumes


def _exterior_faces(mesh):
    """(F, 3) exterior faces wound outward and the tetrahedron each belongs to."""
    local = np.array([[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]])
    faces = mesh.tets[:, local].reshape(-1, 3)
    owner = np.repeat(np.arange(mesh.num_tets), 4)
    key = np.sort(faces, axis=1)
    _, inverse, counts = np.unique(key, axis=0, return_inverse=True, return_counts=True)
    inverse = inverse.reshape(-1)
    once = counts[inverse] == 1
    faces, owner = faces[once], owner[once]
    # orient outward from the owning tetrahedron's fourth vertex
    p = mesh.nodes
    normal = np.cross(p[faces[:, 1]] - p[faces[:, 0]], p[faces[:, 2]] - p[faces[:, 0]])
    centroid = p[mesh.tets[owner]].mean(axis=1)
    flip = np.einsum("ij,ij->i", normal, p[faces[:, 0]] - centroid) < 0
    faces[flip] = faces[flip][:, [0, 2, 1]]
    return faces, owner


def _boundary_faces(mesh, open_boundary):
    if not isinstance(open_boundary, str):
        raise TypeError("open_boundary must be the name of a tagged boundary of the mesh (a str)")
    faces, owner = _exterior_faces(mesh)
    if open_boundary in mesh.tagged_faces:
        wanted = {tuple(sorted(f)) for f in mesh.tagged_faces[open_boundary].tolist()}
    elif open_boundary in mesh.boundary:
        nodes = np.zeros(mesh.num_nodes, dtype=bool)
        nodes[np.asarray(mesh.boundary[open_boundary], dtype=int)] = True
        wanted = {tuple(sorted(f)) for f in faces[np.all(nodes[faces], axis=1)].tolist()}
    else:
        raise ValueError(f"open_boundary {open_boundary!r} is not a tagged boundary of the mesh")
    keep = np.array([tuple(sorted(f)) in wanted for f in faces.tolist()], dtype=bool)
    if not keep.any() or keep.sum() != len(wanted):
        raise ValueError(f"open_boundary {open_boundary!r} must be a set of exterior faces of the mesh")
    return faces[keep], owner[keep]


def _fit_sphere(points):
    """Centre and radius of the sphere through ``points`` (least squares, then checked)."""
    A = np.c_[2 * points, np.ones(len(points))]
    b = np.sum(points ** 2, axis=1)
    solution, *_ = np.linalg.lstsq(A, b, rcond=None)
    center = solution[:3]
    radii = np.linalg.norm(points - center, axis=1)
    radius = float(np.mean(radii))
    if not np.isfinite(radius) or radius <= 0 or np.max(np.abs(radii - radius)) > SPHERE_TOLERANCE * radius:
        raise ValueError(f"open boundary nodes must lie on one sphere to {SPHERE_TOLERANCE:g} of its radius")
    return center, radius


def _fit_plane(points, center, radius):
    """Unit normal and offset of the plane through ``points``; the sphere centre must lie on it."""
    mean = points.mean(axis=0)
    _, _, vt = np.linalg.svd(points - mean, full_matrices=False)
    normal = vt[2]
    if np.max(np.abs((points - mean) @ normal)) > SPHERE_TOLERANCE * radius:
        raise ValueError(f"the plane's nodes must lie on one plane to {SPHERE_TOLERANCE:g} of the sphere radius")
    if abs((center - mean) @ normal) > SPHERE_TOLERANCE * radius:
        raise ValueError("the centre of the open boundary sphere must lie on the plane")
    return normal


def _check_hemisphere(faces, nodes, center, normal, radius):
    """The open boundary of a half space: closed except along its rim, and the rim on the plane."""
    edges = np.sort(np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]]), axis=1)
    unique, counts = np.unique(edges, axis=0, return_counts=True)
    if np.any(counts > 2) or not np.any(counts == 1):
        raise ValueError("the open boundary of a half space must be a hemisphere whose rim lies on the plane")
    rim = np.unique(unique[counts == 1])
    if np.max(np.abs((nodes[rim] - center) @ normal)) > SPHERE_TOLERANCE * radius:
        raise ValueError("the open boundary of a half space must be a hemisphere whose rim lies on the plane")


def _check_closed(faces):
    edges = np.sort(np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]]), axis=1)
    _, counts = np.unique(edges, axis=0, return_counts=True)
    if np.any(counts != 2):
        raise ValueError("the open boundary must be a closed sphere: every edge in exactly two faces")


def _dihedral_max(nodes, tets):
    """Largest dihedral angle of the tetrahedra, degrees."""
    p = nodes[tets]
    local = np.array([[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]])
    normals = []
    for f in local:
        a, b, c = p[:, f[0]], p[:, f[1]], p[:, f[2]]
        n = np.cross(b - a, c - a)
        normals.append(n / np.linalg.norm(n, axis=1, keepdims=True))
    worst = 0.0
    for i in range(4):
        for j in range(i + 1, 4):
            cosine = -np.einsum("ij,ij->i", normals[i], normals[j])
            worst = max(worst, float(np.degrees(np.max(np.arccos(np.clip(cosine, -1, 1))))))
    return worst


def kelvin_image_mesh(mesh: Mesh3D, open_boundary, *, plane=None, image_layers=None) -> KelvinImage:
    """The Kelvin image ball of the exterior of the sphere ``open_boundary`` of ``mesh``.

    The sphere's triangles are copied at radii ``R (1 - k/L)``, ``k = 0 .. L-1``, toward its centre; the
    prisms between successive copies are split into three tetrahedra by the global vertex order (on each
    quadrilateral face the diagonal joins the lower-index outer vertex to the higher-index inner one, so
    neighbouring prisms agree) and the innermost copy is joined to a centre node. ``image_layers`` is L,
    an integer >= 1; by default ``ceil(R / mean edge of the sphere)``. Returns a KelvinImage.

    plane: for a half space, the face tag of the plane the mesh stands on; ``open_boundary`` is then a
    hemisphere centred on that plane (its rim on the plane), and the image is a half ball. The copies are
    scaled toward the centre, which lies on the plane, so the image keeps the plane: its flat faces are the
    rim's copies and the centre node, tagged ``"plane"``.
    """
    if not isinstance(mesh, Mesh3D):
        raise TypeError("kelvin_image_mesh takes a galerkin.Mesh3D")
    faces, _ = _boundary_faces(mesh, open_boundary)
    normal = None
    if plane is None:
        _check_closed(faces)
        surface = np.unique(faces)
        center, radius = _fit_sphere(mesh.nodes[surface])
    else:
        plane_faces, _ = _boundary_faces(mesh, plane)
        surface = np.unique(faces)
        center, radius = _fit_sphere(mesh.nodes[surface])
        normal = _fit_plane(mesh.nodes[np.unique(plane_faces)], center, radius)
        side = (mesh.nodes[surface] - center) @ normal
        if np.max(side) < -np.min(side):
            normal = -normal
            side = -side
        if np.min(side) < -SPHERE_TOLERANCE * radius:
            raise ValueError("the hemisphere must lie on one side of the plane")
        _check_hemisphere(faces, mesh.nodes, center, normal, radius)
    edges = np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]])
    mean_edge = float(np.mean(np.linalg.norm(mesh.nodes[edges[:, 0]] - mesh.nodes[edges[:, 1]], axis=1)))
    if image_layers is None:
        layers = max(1, int(np.ceil(radius / mean_edge)))
    else:
        if isinstance(image_layers, bool) or not isinstance(image_layers, Integral) or image_layers < 1:
            raise ValueError("image_layers must be an integer >= 1")
        layers = int(image_layers)
    S = len(surface)
    local = np.searchsorted(surface, faces)                      # surface-local indices
    directions = mesh.nodes[surface] - center
    coords = [mesh.nodes[surface]]
    for k in range(1, layers):
        coords.append(center + directions * (1.0 - k / layers))
    coords.append(center[None, :])
    nodes = np.vstack(coords)
    center_node = layers * S
    tets = []
    ordered = np.sort(local, axis=1)
    a, b, c = ordered[:, 0], ordered[:, 1], ordered[:, 2]
    for k in range(layers - 1):
        o, i = k * S, (k + 1) * S
        tets += [np.c_[a + o, b + o, c + o, c + i], np.c_[a + o, b + o, b + i, c + i],
                 np.c_[a + o, a + i, b + i, c + i]]
    o = (layers - 1) * S
    tets.append(np.c_[a + o, b + o, c + o, np.full(len(a), center_node)])
    tets = np.vstack(tets)
    p = nodes[tets]
    volume = np.einsum("ij,ij->i", p[:, 1] - p[:, 0], np.cross(p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]))
    tets[volume < 0] = tets[volume < 0][:, [0, 2, 1, 3]]
    boundary_faces = local.copy()                                 # outward on the image ball as on the mesh
    node_ids = np.concatenate([surface, mesh.num_nodes + np.arange(len(nodes) - S)])
    if normal is None:
        image = Mesh3D(nodes, tets, tagged_faces={"sphere": boundary_faces})
        return KelvinImage(readonly_copy(center), radius, readonly_copy(faces), image, readonly_copy(node_ids),
                           layers, center_node, _dihedral_max(nodes, tets))
    flat = _flat_faces(nodes, tets, boundary_faces)
    image = Mesh3D(nodes, tets, tagged_faces={"sphere": boundary_faces, "plane": flat})
    on_plane = np.flatnonzero(np.abs((nodes - center) @ normal) <= SPHERE_TOLERANCE * radius)
    return KelvinImage(readonly_copy(center), radius, readonly_copy(faces), image, readonly_copy(node_ids),
                       layers, center_node, _dihedral_max(nodes, tets), readonly_copy(on_plane),
                       readonly_copy(normal))


def _flat_faces(nodes, tets, sphere_faces):
    """The exterior faces of the image half ball other than the sphere's, wound outward."""
    local = np.array([[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]])
    faces = tets[:, local].reshape(-1, 3)
    owner = np.repeat(np.arange(len(tets)), 4)
    _, inverse, counts = np.unique(np.sort(faces, axis=1), axis=0, return_inverse=True, return_counts=True)
    once = counts[inverse.reshape(-1)] == 1
    faces, owner = faces[once], owner[once]
    sphere = {tuple(sorted(f)) for f in sphere_faces.tolist()}
    keep = np.array([tuple(sorted(f)) not in sphere for f in faces.tolist()], dtype=bool)
    faces, owner = faces[keep], owner[keep]
    normal = np.cross(nodes[faces[:, 1]] - nodes[faces[:, 0]], nodes[faces[:, 2]] - nodes[faces[:, 0]])
    inward = np.einsum("ij,ij->i", normal, nodes[faces[:, 0]] - nodes[tets[owner]].mean(axis=1)) < 0
    faces[inward] = faces[inward][:, [0, 2, 1]]
    return faces


def _per_tet(mesh, value, label, scalar):
    refuse_live_3d(value, label)
    if isinstance(value, Mapping):
        if mesh.regions is None or mesh.region_names is None:
            raise ValueError(f"{label} per region needs mesh.regions and mesh.region_names")
        names = list(mesh.region_names)
        unknown = [k for k in value if k not in names]
        missing = [n for n in names if n not in value]
        if unknown or missing:
            raise ValueError(f"{label} regions must match mesh.region_names exactly; "
                             f"missing {missing}, unknown {unknown}")
        return np.asarray([scalar(value[n], f"{label} in region {n!r}") for n in names])[mesh.regions]
    array = np.asarray(value)
    if array.ndim == 0:
        return np.full(mesh.num_tets, scalar(value, label))
    if array.shape != (mesh.num_tets,):
        raise ValueError(f"{label} must be a scalar, a region table or one value per tetrahedron, "
                         f"shape ({mesh.num_tets},); got shape {array.shape}")
    return np.asarray([scalar(v, label) for v in array.tolist()])


def _permittivity(mesh, value):
    def scalar(v, label):
        kernel = to_kernel(v) if isinstance(v, (complex, np.complexfloating)) else v
        return common.permittivity_scalar(kernel, label)
    return _per_tet(mesh, value, "relative_permittivity", scalar)


def _density(mesh, value):
    def scalar(v, label):
        if isinstance(v, (bool, np.bool_)):
            raise ValueError(f"{label} must not be a boolean")
        a = np.asarray(v)
        if a.shape != () or a.dtype.kind not in "iuf" or not np.isfinite(a):
            raise ValueError(f"{label} must be a finite real scalar in C/m^3")
        return float(a)
    if value is None:
        return np.zeros(mesh.num_tets)
    return _per_tet(mesh, value, "free_charge_density", scalar)


def _stiffness_triplets(tets, gradients, volumes, coefficient):
    local = np.einsum("tmd,tnd->tmn", gradients, gradients) * (coefficient * volumes)[:, None, None]
    rows = np.repeat(tets, 4, axis=1).reshape(-1)
    cols = np.tile(tets, (1, 4)).reshape(-1)
    return rows, cols, local.reshape(-1)


def _surface_mass_triplets(nodes, faces, coefficient):
    p = nodes[faces]
    area = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
    pattern = (np.ones((3, 3)) + np.eye(3)) / 12.0
    local = (coefficient * area)[:, None, None] * pattern
    rows = np.repeat(faces, 3, axis=1).reshape(-1)
    cols = np.tile(faces, (1, 3)).reshape(-1)
    return rows, cols, local.reshape(-1)


PLANE_CONDITIONS = ("ground", "insulated")


def _setup(mesh, relative_permittivity, open_boundary, image_layers, conductors, ground, plane=None,
           plane_condition=None):
    """Everything shared by the solves of one mesh: the combined stiffness, the image, the Robin matrix."""
    if plane is not None and plane_condition not in PLANE_CONDITIONS:
        raise ValueError(f"plane_condition must be one of {PLANE_CONDITIONS} when a plane is given")
    if plane is None and plane_condition is not None:
        raise ValueError("plane_condition needs a plane")
    gradients, volumes = _geometry(mesh)
    eps_r = _permittivity(mesh, relative_permittivity)
    if plane is None:
        image = kelvin_image_mesh(mesh, open_boundary, image_layers=image_layers)
    else:
        image = kelvin_image_mesh(mesh, open_boundary, plane=plane, image_layers=image_layers)
    _, owner = _boundary_faces(mesh, open_boundary)
    outside = np.unique(eps_r[owner])
    if len(outside) != 1:
        raise ValueError("the permittivity next to the open boundary must be one value (a homogeneous exterior)")
    eps_out = outside[0]
    n_mesh = mesh.num_nodes
    n = n_mesh + image.mesh.num_nodes - len(np.unique(image.faces))
    image_gradients, image_volumes = core_tets.tet_gradients(image.mesh)
    image_tets = image.node_ids[image.mesh.tets]
    r1, c1, v1 = _stiffness_triplets(mesh.tets, gradients, volumes, epsilon_0 * eps_r)
    r2, c2, v2 = _stiffness_triplets(image_tets, image_gradients, image_volumes,
                                     np.full(image.mesh.num_tets, epsilon_0 * eps_out))
    r3, c3, v3 = _surface_mass_triplets(mesh.nodes, image.faces, 1.0)
    robin = sp.csr_array((v3, (r3, c3)), shape=(n, n))
    robin.sum_duplicates()
    robin = robin * (epsilon_0 * eps_out / image.radius)
    dtype = np.result_type(v1.dtype, v2.dtype, robin.dtype)
    K = sp.csr_array((np.concatenate([v1, v2]).astype(dtype), (np.concatenate([r1, r2]), np.concatenate([c1, c2]))),
                     shape=(n, n))
    K.sum_duplicates()
    volume = K                       # the two balls: rows that sum to zero, which the Robin rows do not
    K = (K + robin).tocsr()
    if not np.all(np.isfinite(K.data)):
        raise ValueError("assembled electrostatic stiffness exceeds floating-point range")
    if isinstance(conductors, Mapping) and INFINITY in conductors:
        raise ValueError(f"{INFINITY!r} names the charge at infinity; rename that conductor")
    shared = {"gradients": gradients, "volumes": volumes, "eps_r": eps_r, "eps_out": eps_out, "image": image,
              "K": K, "volume": volume, "robin": robin, "n": n, "factors": {},
              "image_field": (image_tets, image_gradients, epsilon_0 * eps_out * image_volumes)}
    if plane is not None:
        plane_faces, _ = _boundary_faces(mesh, plane)
        shared["plane_condition"] = plane_condition
        shared["plane_nodes"] = np.union1d(np.unique(plane_faces), image.node_ids[image.plane_nodes])
    return shared


def _symmetric_solve(K, load, fixed, values, cache):
    """``K V = load`` with ``V[fixed] = values``; the free block is factored once per fixed set and kept.

    The matrix is symmetric (complex symmetric for a lossy dielectric, with a positive definite real part),
    so SuperLU runs in its symmetric mode: a minimum-degree ordering of ``A^T + A`` and no row pivoting,
    which keeps the fill of the exterior image ball about half that of the default column ordering.
    """
    n = K.shape[0]
    free = np.setdiff1d(np.arange(n), fixed)
    key = (fixed.tobytes(), np.dtype(K.dtype).str)
    if key not in cache:
        A = K[free][:, free].tocsc()
        try:
            cache[key] = splu(A, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0,
                              options={"SymmetricMode": True})
        except RuntimeError as exc:
            raise ValueError("singular or ill-conditioned electrostatic system") from exc
    potential = np.zeros(n, dtype=K.dtype)
    potential[fixed] = values
    rhs = load[free] - K[free][:, fixed] @ values if len(fixed) else load[free]
    potential[free] = cache[key].solve(rhs)
    return potential


def _solve(mesh, shared, conductors, ground, density):
    """One solve in the kernel convention; ``shared`` from _setup."""
    for label, value in (("conductors", conductors), ("ground", ground)):
        refuse_live_3d(list(value.values()) if isinstance(value, Mapping) else value, label)
    K, n, image = shared["K"], shared["n"], shared["image"]
    n_mesh = mesh.num_nodes
    sets = common.conductors(conductors, ground, n_mesh)
    reported = {name: nodes for name, (nodes, _) in sets.items()}
    if shared.get("plane_condition") == "ground":
        plane_nodes = shared["plane_nodes"]
        for name, (nodes, _) in sets.items():
            if name != "ground" and np.isin(nodes, plane_nodes).any():
                raise ValueError(f"conductor {name!r} has a node on the grounded plane")
        held = np.union1d(sets["ground"][0], plane_nodes) if "ground" in sets else plane_nodes
        sets["ground"] = (held, 0.0)
        reported["ground"] = held[held < n_mesh]
        on_sphere = np.zeros(n, dtype=bool)
        on_sphere[image.faces] = True
        on_sphere[plane_nodes] = False
    else:
        on_sphere = np.zeros(n_mesh, dtype=bool)
        on_sphere[image.faces] = True
    prescribed = {int(node): volts for nodes, volts in sets.values() for node in nodes}
    if any(on_sphere[node] for node in prescribed):
        raise ValueError("a conductor or ground node lies on the open boundary; the boundary must be free")
    count, labels = connected_components(K, directed=False)
    anchored = np.zeros(count, dtype=bool)
    anchored[labels[image.node_ids]] = True
    for node in prescribed:
        anchored[labels[node]] = True
    if not anchored.all():
        raise ValueError("every connected part of the mesh must reach the open boundary or hold a conductor")
    load = np.zeros(n)
    np.add.at(load, mesh.tets, (density * shared["volumes"] / 4.0)[:, None])
    if not np.all(np.isfinite(load)):
        raise ValueError("assembled free charge exceeds floating-point range")
    fixed = np.array(sorted(prescribed), dtype=int)
    values = np.array([prescribed[node] for node in fixed.tolist()], dtype=K.dtype)
    potential = _symmetric_solve(K, load.astype(K.dtype), fixed, values, shared["factors"])
    # One correction with the same factor, and the volume's K V from potential differences (_potential_differences).
    volume, robin = shared["volume"], shared["robin"]
    differences = edge_differences(volume, potential)
    correction = _symmetric_solve(K, load - flux(volume, differences) - robin @ potential, fixed,
                                  np.zeros_like(values), shared["factors"])
    if np.any(potential[fixed] != values):
        raise ValueError("electrostatic solve moved a prescribed potential")
    parts = (potential, correction)
    differences = differences + edge_differences(volume, correction)
    potential = potential + correction
    residual = flux(volume, differences) + robin @ potential - load
    free = np.setdiff1d(np.arange(n), fixed)
    # the size of the flux itself: smaller than |K| |V|, which grows with the permittivity whatever the flux
    scale = max(np.max(flux(abs(volume), abs(differences)) + abs(robin) @ abs(potential) + abs(load)),
                np.finfo(float).tiny)
    if not np.all(np.isfinite(potential)) or not np.all(np.isfinite(residual)):
        raise ValueError("nonfinite electrostatic solution or residual")
    if len(free) and np.max(abs(residual[free])) > 1e-10 * scale:
        raise ValueError("electrostatic solve failed the normalized free residual tolerance")
    reaction = np.zeros(n, dtype=residual.dtype)
    reaction[fixed] = residual[fixed]
    infinity = -np.sum(robin @ potential)
    balance = max(np.sum(abs(reaction)) + np.sum(abs(load)) + abs(infinity), np.finfo(float).tiny)
    if abs(np.sum(reaction) + np.sum(load) + infinity) > 1e-10 * balance:
        raise ValueError("electrostatic solve failed the charge balance with infinity")
    electric = -local_gradient(shared["gradients"], mesh.tets, parts)
    displacement = (epsilon_0 * shared["eps_r"])[:, None] * electric
    image_tets, image_gradients, weights = shared["image_field"]
    beyond = local_gradient(image_gradients, image_tets, parts)
    inside = common.element_flux(n, mesh.tets, shared["volumes"][:, None], shared["gradients"][:, None],
                                 displacement[:, None])
    outside = common.element_flux(n, image_tets, weights[:, None], image_gradients[:, None], -beyond[:, None])
    common.check_charges(sets, residual, load, inside[0] + outside[0] + robin @ potential,
                         inside[1] + outside[1] + abs(robin) @ abs(potential))
    energy = 0.5 * (potential @ (residual + load))
    charge = {name: _number(np.sum(reaction[nodes])) for name, (nodes, _) in sets.items()}
    charge[INFINITY] = _number(infinity)
    conductor_nodes = {name: readonly_copy(nodes) for name, nodes in reported.items()}
    return {"potential": potential, "electric": electric, "displacement": displacement, "energy": _number(energy),
            "load": load, "reaction": reaction, "residual": residual, "conductor_nodes": conductor_nodes,
            "charge": charge, "total": _number(np.sum(load)), "beyond": beyond}


def _refuse_text(*pairs):
    for name, value in pairs:
        refuse_text(name, value)


def solve_electrostatics_3d_open(mesh: Mesh3D, *, relative_permittivity, conductors, open_boundary, ground=None,
                                 free_charge_density=None, image_layers=None, plane=None,
                                 plane_condition=None) -> OpenElectrostatics3DResult:
    """Solve ``-div(eps0 eps_r grad V) = rho`` with P1 tetrahedra in metres and ``V -> 0`` at infinity.

    open_boundary: the name of a tagged boundary of ``mesh`` (``mesh.tagged_faces`` or ``mesh.boundary``)
    whose faces form one closed sphere (nodes on it to 1e-8 of its radius), with the permittivity of the
    tetrahedra along it one value: space beyond it is that homogeneous, charge-free dielectric. Its nodes
    must not be conductor or ground nodes. relative_permittivity, conductors, ground and
    free_charge_density as for galerkin.electrostatics3d.solve_electrostatics_3d (a conductor must not be
    named ``"infinity"``). Every connected part of the mesh must reach the sphere or hold a conductor; no
    reference potential is needed. image_layers: see kelvin_image_mesh. Returns an
    OpenElectrostatics3DResult whose node arrays are on ``mesh`` and whose charges include
    ``charge["infinity"]``.

    plane, plane_condition: a half space above an infinite plane. plane is the face tag of the mesh on the
    plane (its nodes on one plane to 1e-8 R) and open_boundary is then a hemisphere centred on the plane;
    plane_condition is ``"ground"`` (the whole plane at 0 V: its mesh nodes and the image's are held, and
    their charge is ``charge["ground"]``, merged with the ground argument) or ``"insulated"`` (zero normal D
    on the whole plane: a mirror plane). No conductor node may lie on a grounded plane.
    """
    _refuse_text(("relative_permittivity", relative_permittivity), ("conductors", conductors),
                 ("ground", ground), ("free_charge_density", free_charge_density))
    shared = _setup(mesh, relative_permittivity, open_boundary, image_layers, conductors, ground, plane,
                    plane_condition)
    density = _density(mesh, free_charge_density)
    raw = _solve(mesh, shared, conductors, ground, density)
    n_mesh = mesh.num_nodes
    frozen = (lambda v: readonly_copy(to_public(v)))
    image = shared["image"]
    eps_out = to_public(shared["eps_out"]) if np.iscomplexobj(shared["eps_out"]) else float(shared["eps_out"])
    return OpenElectrostatics3DResult(
        mesh, frozen(raw["potential"][:n_mesh]), frozen(raw["electric"]), frozen(raw["displacement"]),
        frozen(shared["eps_r"]), to_public(raw["energy"]), frozen(raw["load"][:n_mesh]),
        frozen(raw["reaction"][:n_mesh]), frozen(raw["residual"][:n_mesh]), MappingProxyType(raw["conductor_nodes"]),
        MappingProxyType({name: to_public(q) for name, q in raw["charge"].items()}), raw["total"], image,
        frozen(raw["potential"][image.node_ids]), eps_out)


def capacitance_matrix_3d_open(mesh: Mesh3D, *, relative_permittivity, conductors, open_boundary, ground=None,
                               image_layers=None, plane=None, plane_condition=None):
    """Maxwell capacitance matrix (F) of the named conductors in open space.

    conductors: ``{name: node ids}`` in matrix order; ground: optional node ids at 0 V; infinity is at 0 V
    in every column. Column j is the solve with conductor j at 1 V and every other conductor and the ground
    at 0 V; entry (i, j) is the charge on conductor i. One stiffness and one factor serve every column. The
    energy ``int E_i . D_j`` of the element fields, with the exterior's, must agree with the charge route to 1e-10 of
    the largest entry (ValueError otherwise); the charge matrix is then symmetrised and returned.
    open_boundary, relative_permittivity, image_layers, plane, plane_condition: as for
    solve_electrostatics_3d_open (a grounded plane is at 0 V in every column).
    """
    _refuse_text(("relative_permittivity", relative_permittivity), ("conductors", conductors),
                 ("ground", ground))
    if (not isinstance(conductors, Mapping) or not conductors
            or not all(isinstance(k, str) for k in conductors)):
        raise ValueError("conductors must map at least one conductor name to its node ids")
    for reserved in ("ground", INFINITY):
        if reserved in conductors:
            raise ValueError(f"{reserved!r} is reserved; rename that conductor")
    shared = _setup(mesh, relative_permittivity, open_boundary, image_layers, conductors, ground, plane,
                    plane_condition)
    density = np.zeros(mesh.num_tets)
    names = list(conductors)
    results = []
    for excited in names:
        spec = {name: (nodes, 1.0 if name == excited else 0.0) for name, nodes in conductors.items()}
        results.append(_solve(mesh, shared, spec, ground, density))
    # The energy route integrates the element fields of the two balls and the Robin term on the sphere: it reads
    # neither the stiffness nor the reactions.
    weights, beyond = shared["image_field"][2], [r["beyond"] for r in results]
    energy = np.array([[shared["volumes"] @ np.einsum("tj,tj->t", a["electric"], b["displacement"])
                        + weights @ np.einsum("tj,tj->t", e, f) + a["potential"] @ (shared["robin"] @ b["potential"])
                        for b, f in zip(results, beyond)] for a, e in zip(results, beyond)])
    charge = np.array([[r["charge"][name] for r in results] for name in names])
    scale = max(np.max(np.abs(charge)), np.finfo(float).tiny)
    if np.max(np.abs(energy - charge)) > common.ROUTE_TOLERANCE * scale:
        raise ValueError("capacitance energy and charge routes disagree beyond 1e-10 of the largest entry")
    return to_public(0.5 * (charge + charge.T))
