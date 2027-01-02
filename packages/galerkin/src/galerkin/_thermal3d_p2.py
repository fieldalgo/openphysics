# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Quadratic (P2, 10-node) Lagrange tetrahedra for 3D heat on straight-sided meshes.

Internal module, consistent units: not part of galerkin's public API.

The space is ``galerkin.QuadraticMesh3D`` (its public surface only): the mesh nodes, then one node
per mesh edge at its midpoint, the edges sorted by their endpoint pair; a tetrahedron lists its four
vertices, then the edges (v0 v1), (v1 v2), (v2 v0), (v0 v3), (v1 v3), (v2 v3); a face its three
vertices, then (v0 v1), (v1 v2), (v2 v0), keeping its winding. galerkin has one ten-node numbering,
that class's. Lifting a mesh runs ``Mesh3D.check`` and refuses a midpoint that coincides with an
endpoint, which the P1 solver does not; ``solve_steady_heat`` says so when the check fails. Basis
functions in barycentric coordinates: lambda_i (2 lambda_i - 1) at the vertices and
4 lambda_i lambda_j at the edges.

The mesh stays the P1 mesh: straight edges and flat faces. On a curved boundary the geometry is
the polygonal body, as for P1.

The stiffness integrand (a product of two linear gradients) has degree 2 and is integrated by the
symmetric four-point rule, exact for it; the load of a constant source is closed-form, so both are
exact for coefficients constant on each tetrahedron.

``solve_steady_heat`` is the private entry of the solve. Its material, source and natural-boundary
inputs, their checks and their refusals are the P1 solver's
(``galerkin.thermal3d.solve_steady_heat_3d``): the same helper functions validate them. The
residual and heat-balance checks are the P1 solver's, with its constants, on the full dof vector.

Prescribed temperatures fix exactly the dofs their keys name (``prescribed_dofs``): a face tag
gives one temperature to every vertex and mid-edge node of the tag's faces, an integer is one node
of the quadratic space. Nothing is inferred from a set of vertices: three prescribed vertices of a
triangle do not make its mid-edge nodes prescribed, because that triangle may lie on a face nobody
prescribed (one layer of tetrahedra between two prescribed faces has such triangles all around
it). A dict in the P1 form, vertices only, that names both ends of an exterior edge is refused
with the remedy (``refuse_vertex_only``), since it would leave the nodes between them free.

What limits the order: the element gives L2 order 3 and H1 order 2 only for data in its space.
Boundary values that are linear along each edge where the field curves on the face (vertex data,
a constant per tag on a face that is not isothermal in truth) give L2 order 2.0 and H1 order 1.5,
and a source constant per tetrahedron gives L2 order 2 (studies/thermal3d_p2_order_limits.py
holds the measured rows: 1.948 and 1.995, 1.509 and 1.527; 2.161 and 2.055).

Inward flux and convection are constant on a tag, as for P1, and exact on the 6-node faces
(``FACE_LOAD``, ``FACE_MASS``). A natural tag whose every face has its six nodes prescribed is
refused in the P1 solver's words (``natural_samples``); every face of an accepted tag is assembled. A face whose six
dofs are all prescribed loads prescribed rows only: it enters the reactions and the heat-rate
ledger and never a free equation. The system is always solved for the rise above a reference
temperature per connected component (its first prescribed value, or the ambient of a convecting
face), as the P1 solver does, so that a rise far smaller than the temperature keeps its digits
and a body at one temperature is solved, not refused by the rounding of K T.

The linear solve is direct at every size unless ``preconditioner`` is given. With "diagonal" or
"amg" a system of more than ``_spd_solve.ITERATIVE_ABOVE`` (10,000) free dofs takes the P1 solver's
iteration (``_spd_solve.iterate_dirichlet``, the same correction limit 1e-10); "amg" builds one
smoothed-aggregation hierarchy on the P2 matrix with a constant near-null vector (``galerkin._amg``).
A result that is not accepted, or that the residual or balance check refuses (a balance accepted
only by the rounding floor included), is replaced by the direct solve, which decides; the retry
with estimated regional references does the same. Measured on the harmonic field of the order test
(12 x 12 x 12 Kuhn mesh, 12,167 free dofs, 2026-12-08): "amg" 61 iterations and "diagonal" 276,
both with one correction and within 1.3e-15 of the exact solution (tests/galerkin/test_thermal3d_p2_iterate.py).
"""
from collections.abc import Mapping
from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components

from . import _curved_heat3d, _spd_solve
from ._public import refuse_text
from ._heat_balance import FloorOnlyAcceptance, balance_decision
from ._tetra_materials import conduction_flux, conductivity_level, conductivity_property, refuse_live_3d
from ._thermal3d import conductivity_regions as _conductivity_regions
from ._thermal3d import cross_region_rates as _cross_region_rates
from ._thermal3d import element_source, fully_prescribed_tag, natural_faces
from ._thermal3d import regional_references as _regional_references
from .core.checks import finite_scalar
from .core.tets import refuse_subnormal_volumes, tet_gradients
from .curved_mesh3d import CurvedMesh3D
from .mesh3d import Mesh3D, MeshCheckError
from .quadratic_mesh3d import QuadraticMesh3D
from .core.solve import scipy_solve_dirichlet as _scipy_solve_dirichlet


def _solve_dirichlet(K, f, dirichlet):
    """The direct solve of the steady heat system: ``solver.solve_dirichlet`` on NumPy data, the free
    block (conduction plus convection, symmetric positive definite) factored with a symmetric ordering and
    no pivoting (``core.solve.spd_options``)."""
    return _scipy_solve_dirichlet(K, f, dirichlet, spd=True)


_CHECK_FIRST = ("element_order=2 needs a mesh that passes Mesh3D.check() (every exterior face tagged once and wound "
                "outward, as from_mesher and box_mesh give); element_order=1 does not:")
_RESIDUAL_TOLERANCE = 1e-10
_BALANCE_TOLERANCE = 1e-10
#: the iteration's correction limit, as the P1 solve (thermal3d._CORRECTION_LIMIT)
_CORRECTION_LIMIT = 1e-10

LOCAL_EDGES = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))
_FACE_EDGES = LOCAL_EDGES[:3]
# the symmetric four-point rule on a tetrahedron, exact to degree 2 (weights 1/4 of the volume)
_A, _B = (5 + 3 * np.sqrt(5.0)) / 20, (5 - np.sqrt(5.0)) / 20
_QUAD_BARY = np.full((4, 4), _B) + (_A - _B) * np.eye(4)
#: the four points at which the product of two P2 gradients is integrated exactly
STIFFNESS_POINTS = _QUAD_BARY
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


def edge_nodes(quad, pairs) -> np.ndarray:
    """The mid-edge node of each node pair of ``pairs`` (..., 2), in either order, looked up in the
    space's public ``edges``. Every pair must be an edge of the mesh."""
    pairs = np.sort(np.asarray(pairs, dtype=np.int64), axis=-1)
    n = np.int64(quad.linear_mesh.num_nodes)
    keys = quad.edges[:, 0].astype(np.int64) * n + quad.edges[:, 1]                  # increasing: edges are sorted
    wanted = pairs[..., 0] * n + pairs[..., 1]
    found = np.searchsorted(keys, wanted)
    if np.any(found >= len(keys)) or np.any(keys[np.minimum(found, len(keys) - 1)] != wanted):
        raise ValueError("a pair of nodes is not an edge of the mesh")
    return n + found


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


def element_stiffness(mesh, k) -> np.ndarray:
    """(T, 10, 10) integral of (k grad phi_i) . grad phi_j over each tetrahedron; k (T,) or (T, 3, 3)."""
    if k.ndim == 1:
        return k[:, None, None] * unit_stiffness(mesh)
    grad, volume = tet_gradients(mesh)
    g = basis_gradients(grad, _QUAD_BARY)
    return np.einsum("t,tqid,tde,tqje->tij", volume / 4, g, k, g, optimize=True)


def unit_load(mesh) -> np.ndarray:
    """(T, 10) integral of phi_i over each tetrahedron, per unit source density."""
    return mesh.volumes()[:, None] * _LOAD_WEIGHTS


#: int phi_i lambda_v over a straight tetrahedron, over its volume: the load of a source linear inside it, rows the ten
#: dofs (vertices, then LOCAL_EDGES), columns its value at each vertex. A vertex dof takes 0 of its own vertex and -1/60 of
#: each other; an edge dof 1/15 of each of its ends and 1/30 of each other vertex. Each row sums to _LOAD_WEIGHTS.
_LINEAR_LOAD = np.array([[0.0 if i == v else -1 / 60 for v in range(4)] for i in range(4)]
                        + [[1 / 15 if v in edge else 1 / 30 for v in range(4)] for edge in LOCAL_EDGES])


def linear_load(space_, tets, values) -> np.ndarray:
    """(size,) the load of a source linear inside each straight tetrahedron: ``values`` (T, 4) W/m^3 at the vertices of
    ``tets`` (the caller's mesh.tets), in that order, matched to the space's own vertex order by node."""
    values = np.asarray(values, dtype=float)
    tets, own = np.asarray(tets), np.asarray(space_.tets)[:, :4]
    if values.shape != own.shape or tets.shape != own.shape or not np.all(np.isfinite(values)):
        raise ValueError("linear_heat_source_density must hold four finite values per tetrahedron (T, 4) W/m^3")
    match = own[:, :, None] == tets[:, None, :]
    if not np.all(match.sum(axis=2) == 1):
        raise ValueError("linear_heat_source_density: a tetrahedron's vertices are not those of mesh.tets")
    at = np.take_along_axis(values, np.argmax(match, axis=2), axis=1)             # in the space's vertex order
    load = np.zeros(space_.num_nodes)
    np.add.at(load, space_.tets, space_.linear_mesh.volumes()[:, None] * (at @ _LINEAR_LOAD.T))
    return load


def lump(quad, values) -> np.ndarray:
    """(N,) node values of a dof vector of rates: each edge dof's value split half to each endpoint.
    The total is kept. The sum over a set of nodes equals the sum over those nodes and the edges
    between them only when no edge with a nonzero value leaves the set: an edge from the set to a
    node outside it gives the set half of its value. Two prescribed faces that share a rim each
    count the rim's dofs, so their per-face sums add up to more than the total."""
    values = np.asarray(values)
    n = quad.linear_mesh.num_nodes
    out = values[:n].copy()
    np.add.at(out, quad.edges[:, 0], 0.5 * values[n:])
    np.add.at(out, quad.edges[:, 1], 0.5 * values[n:])
    return out


def assemble(quad, local) -> sp.csr_matrix:
    """The matrix over every node of the space of element matrices ``local`` (T, 10, 10)."""
    rows = np.repeat(quad.tets, 10, axis=1).ravel()
    cols = np.tile(quad.tets, (1, 10)).ravel()
    return sp.coo_matrix((local.ravel(), (rows, cols)), shape=(quad.num_nodes, quad.num_nodes)).tocsr()


def boundary_system(quad, samples, dof_labels, offsets):
    """The convection matrix, the outward prescribed heat rate and the ambient load of the natural
    faces (``natural_faces``'s samples), per dof: the P2 counterparts of the P1 solver's."""
    n = quad.num_nodes
    outward = np.zeros(n)
    ambient = np.zeros(n)
    robin = sp.csr_matrix((n, n))
    for kind, faces, area, value in samples:
        lifted = quad.lift_faces(faces)
        curved = isinstance(quad, CurvedMesh3D)
        if kind == "inward_heat_flux":
            np.add.at(outward, lifted, -value * quad.face_shape_areas(lifted) if curved
                      else -value * area[:, None] * FACE_LOAD)
            continue
        h, temperature = value
        if h == 0:
            continue
        if curved:
            rise = (temperature - offsets[dof_labels[lifted[:, 0]]])[:, None]
            np.add.at(ambient, lifted, h * rise * quad.face_shape_areas(lifted))
            entries = h * quad.face_shape_products(lifted)
            robin += sp.coo_matrix((entries.ravel(), (np.repeat(lifted, 6, axis=1).ravel(),
                                                       np.tile(lifted, (1, 6)).ravel())), shape=(n, n))
            continue
        weighted_area = h * area
        np.add.at(ambient, lifted,
                  (weighted_area * (temperature - offsets[dof_labels[lifted[:, 0]]]))[:, None] * FACE_LOAD)
        entries = weighted_area[:, None, None] * FACE_MASS
        robin += sp.coo_matrix((entries.ravel(), (np.repeat(lifted, 6, axis=1).ravel(),
                                                   np.tile(lifted, (1, 6)).ravel())), shape=(n, n))
    return robin, outward, ambient


def convection_straddle(quad, samples, dof_reference):
    """``H T0`` minus what ``boundary_system`` already shifted (one reference per face, its first
    dof's), on convective faces whose dofs have different references: the P2 counterpart of
    ``_thermal3d.convection_straddle``."""
    rates = np.zeros(quad.num_nodes)
    for kind, faces, area, value in samples:
        if kind != "convection" or value[0] == 0:
            continue
        lifted = quad.lift_faces(faces)
        jump = dof_reference[lifted] - dof_reference[lifted[:, :1]]
        mixed = np.any(jump != 0, axis=1)
        if mixed.any() and isinstance(quad, CurvedMesh3D):
            mass = quad.face_shape_products(lifted[mixed])
            np.add.at(rates, lifted[mixed], value[0] * np.einsum("fj,fji->fi", jump[mixed], mass))
        elif mixed.any():
            np.add.at(rates, lifted[mixed], (value[0] * area[mixed])[:, None] * (jump[mixed] @ FACE_MASS))
    return rates


def _reference_temperatures(count, labels, prescribed, samples):
    """One reference temperature per connected component, and which components are anchored: the
    P1 solver's rule (the first prescribed value, else the ambient of a convecting face). A copy of
    ``thermal3d._reference_temperatures``, which this module cannot import (that module is to
    import this one); a test holds the two to the same answers."""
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


def prescribed_dofs(quad, exterior_faces, prescribed) -> dict:
    """{dof: temperature}: exactly the dofs the keys of ``prescribed`` name. A text key is an exterior
    face tag with faces: every vertex and mid-edge node of its faces takes the value. An integer key
    is one node of the quadratic space (the mesh nodes, then the mid-edge nodes) on the exterior.
    A dof given two different temperatures is refused, naming both sources; the same value twice
    is one entry. No dof is fixed that no key names."""
    if not isinstance(prescribed, Mapping):
        raise ValueError("prescribed_temperature must map exterior node indices to temperatures in K")
    linear = quad.linear_mesh
    exterior = np.zeros(quad.num_nodes, dtype=bool)
    exterior[quad.lift_faces(exterior_faces)] = True
    fixed, origin = {}, {}

    def put(dofs, value, source):
        for dof in dofs:
            if fixed.setdefault(dof, value) != value:
                raise ValueError(f"prescribed_temperature gives node {dof} two temperatures: {fixed[dof]!r} K from "
                                 f"{origin[dof]} and {value!r} K from {source}")
            origin.setdefault(dof, source)

    for key, value in prescribed.items():
        if isinstance(key, str):
            if key not in linear.tagged_faces or not len(linear.tagged_faces[key]):
                tags = sorted(tag for tag, faces in linear.tagged_faces.items() if len(faces))
                raise ValueError(f"prescribed_temperature names {key!r}, which is not a tag with faces on this mesh "
                                 f"(tags with faces: {tags}); name its node ids instead, numbered as "
                                 "galerkin.QuadraticMesh3D(mesh).nodes")
            dofs = np.unique(quad.tagged_faces[key])
            if not exterior[dofs].all():
                raise ValueError(f"prescribed_temperature on {key!r} includes a non-exterior face")
            refuse_live_3d(value, "Dirichlet temperature")
            put(dofs.tolist(), finite_scalar(value, "Dirichlet temperature"), f"tag {key!r}")
            continue
        if isinstance(key, (bool, np.bool_)) or not isinstance(key, (int, np.integer)):
            raise ValueError("Dirichlet node indices must be integers")
        if not 0 <= key < quad.num_nodes or not exterior[key]:
            raise ValueError(f"Dirichlet node {key} must lie on the exterior mesh boundary")
        refuse_live_3d(value, "Dirichlet temperature")
        put([int(key)], finite_scalar(value, "Dirichlet temperature"), "its own entry")
    return fixed


def refuse_vertex_only(quad, exterior_faces, prescribed, fixed) -> None:
    """Refuse the P1 form of a prescribed face or line: no tag, no mid-edge node, and both ends of
    an exterior edge named. Taken as written it would fix the two ends and leave the node between
    them free. Vertices that share no exterior edge are taken as written."""
    n = quad.linear_mesh.num_nodes
    if not fixed or any(isinstance(key, str) for key in prescribed) or max(fixed) >= n:
        return
    member = np.zeros(n, dtype=bool)
    member[list(fixed)] = True
    edges = quad.edges[np.unique(quad.lift_faces(exterior_faces)[:, 3:]) - n]
    both = edges[member[edges].all(axis=1)]
    if len(both):
        a, b = (int(i) for i in both[0])
        count = f"{len(both)} exterior edge" + ("s" if len(both) > 1 else "")
        raise ValueError(f"prescribed_temperature names both ends of {count} (e.g. ({a}, {b})) and no mid-edge "
                         "node; with element_order=2 give the face tag ({'z0': 300.0}) or the mid-edge nodes as "
                         "well, numbered as galerkin.QuadraticMesh3D(mesh).nodes")


def natural_samples(quad, exterior_faces, fixed, inward_heat_flux, convection) -> list:
    """The P1 validator's samples (``natural_faces``) for the natural tags. A face counts as
    prescribed when its six nodes are all fixed, not when its three vertices are. As in the P1
    solver, a tag is refused, in its words, only when every face of it is prescribed: such a tag
    would change no temperature. A prescribed face in a tag with other faces is assembled."""
    samples = list(natural_faces(quad.linear_mesh, exterior_faces, {}, inward_heat_flux, convection))
    names = [f"{kind} on {tag!r}" for kind, data in (("inward_heat_flux", inward_heat_flux), ("convection", convection))
             for tag in (data or {})]
    member = np.zeros(quad.num_nodes, dtype=bool)
    member[list(fixed)] = True
    for label, (_kind, faces, _area, _value) in zip(names, samples):
        if member[quad.lift_faces(faces)].all(axis=1).all():
            raise ValueError(fully_prescribed_tag(label))
    return samples


@dataclass(frozen=True, eq=False)
class Tet10Heat:
    """The quadratic solve on ``space``, a ``QuadraticMesh3D``: ``full_*`` arrays hold every node of
    the space (the mesh nodes, then the mid-edge nodes); the others are the
    P1 result's shapes: ``temperature`` the vertex values (N,), the rates (N,) W lumped by ``lump``,
    ``heat_flux`` (T, 3) W/m^2 at each tetrahedron's centroid. The reaction is positive into the
    domain and zero at free dofs. ``unknowns`` counts the free dofs."""
    space: QuadraticMesh3D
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
    solver_path: object = None          # ``SteadyHeat3DResult.solver_path``


def solve_steady_heat(mesh, *, thermal_conductivity, prescribed_temperature, heat_source_density=None,
                      inward_heat_flux=None, convection=None, preconditioner=None,
                      before_factorization=None, linear_heat_source_density=None) -> Tet10Heat:
    """Solve -div(k grad T) = Q with prescribed temperatures, inward flux and convection on the
    10-node space of ``mesh``.

    ``mesh`` may be a ``CurvedMesh3D``: then that is the space, and its curved elements and faces
    are integrated by quadrature (``_curved_heat3d``) in place of the closed forms.

    The inputs are ``solve_steady_heat_3d``'s (SI numbers; ``thermal_conductivity`` and
    ``heat_source_density`` constant on each tetrahedron; ``inward_heat_flux`` {exterior face tag:
    W/m^2}; ``convection`` {exterior face tag: (h W/(m^2 K), ambient K)}), except
    ``prescribed_temperature``: {exterior face tag: K} and {node of ``QuadraticMesh3D(mesh)``: K},
    which fix exactly the dofs they name (``prescribed_dofs``, ``refuse_vertex_only``). Data that
    is not constant on a tag is given node by node, evaluated at ``QuadraticMesh3D(mesh).nodes``.
    Raises ValueError as the P1 solver does, in its words, and on a failed residual or heat-balance
    check. A mesh that fails ``Mesh3D.check`` is refused first, as that check's ``MeshCheckError``
    with a first line that says the quadratic space needs it (the P1 solver does not run it).

    ``preconditioner``: None (the default) keeps the direct solve at every size, as before the
    keyword existed. "diagonal" or "amg" (PyAMG smoothed aggregation, the optional extra
    ``galerkin[amg]``) solves a system of more than 10,000 free dofs by the P1 solver's iteration
    (``galerkin._spd_solve``: conjugate gradients accepted by a correction of at most 1e-10 of the
    largest unknown); a result that is not accepted, or that the residual or balance check refuses,
    goes to the direct solve, which decides.

    ``before_factorization``: None, or a callable ``before_factorization(free)`` called with the number of free dofs
    just before that direct solve, after an iteration whose result was not accepted or was refused by a check. What it
    raises ends the solve unchanged (nothing is factored); a return lets the factorization go on. It is not called where
    no iteration was asked for or the system is solved directly at its size.

    ``linear_heat_source_density``: None, or (T, 4) W/m^3 at the four vertices of each tetrahedron of ``mesh.tets``, in
    that order, linear inside it and added to ``heat_source_density``; on straight tetrahedra only (``linear_load``)."""
    if before_factorization is not None and not callable(before_factorization):
        raise TypeError("before_factorization must be None or a callable")
    if not (preconditioner is None or (isinstance(preconditioner, str) and preconditioner in ("diagonal", "amg"))):
        raise ValueError('preconditioner must be None, "diagonal" or "amg"')
    if preconditioner == "amg":
        from . import _amg
        _amg.require()
    for name, value in (("thermal_conductivity", thermal_conductivity),
                        ("prescribed_temperature", prescribed_temperature),
                        ("heat_source_density", heat_source_density), ("inward_heat_flux", inward_heat_flux),
                        ("convection", convection)):
        refuse_text(name, value)
    curved = isinstance(mesh, CurvedMesh3D)
    if not curved and not isinstance(mesh, Mesh3D):
        raise TypeError("solve_steady_heat takes a galerkin.Mesh3D (use from_mesher)")
    try:
        space_ = mesh if curved else QuadraticMesh3D(mesh)
    except MeshCheckError as exc:
        # The linear solver takes a mesh that fails its own check (two tags only, a sub-patch tag);
        # the ten-node space does not. Said first, before any other input is read, with what to do.
        refusal = MeshCheckError(exc.problems)
        refusal.args = (_CHECK_FIRST + "\n- " + "\n- ".join(exc.problems),)
        raise refusal from None
    # Everything below reads one mesh, the space's own positively oriented copy: the caller's may
    # have been edited in place since it was built (a mirrored coordinate, a re-listed
    # tetrahedron), and then its vertex order is not the order of ``space_.tets``.
    linear = space_.linear_mesh
    refuse_subnormal_volumes(linear.volumes())
    size, vertices = space_.num_nodes, linear.num_nodes
    k = conductivity_property(linear, thermal_conductivity)
    source = element_source(linear, 0.0 if heat_source_density is None else heat_source_density)
    exterior_faces = linear.boundary_faces()
    fixed_values = prescribed_dofs(space_, exterior_faces, prescribed_temperature)
    refuse_vertex_only(space_, exterior_faces, prescribed_temperature, fixed_values)
    pairs = linear.tets[:, [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]].reshape(-1, 2)
    graph = sp.coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(vertices,) * 2)
    samples = natural_samples(space_, exterior_faces, fixed_values, inward_heat_flux, convection)
    count, labels = connected_components(graph, directed=False)
    dof_labels = np.concatenate([labels, labels[space_.edges[:, 0]]])
    offsets, anchored = _reference_temperatures(count, dof_labels, fixed_values, samples)
    if not anchored.all():
        raise ValueError("each connected component of the mesh needs a Dirichlet node or positive convection; "
                         f"components {np.flatnonzero(~anchored).tolist()} have neither")
    fixed = np.array(sorted(fixed_values), dtype=int)
    conduction = assemble(space_, _curved_heat3d.element_stiffness(space_, k) if curved else element_stiffness(linear, k))
    load = np.zeros(size)
    np.add.at(load, space_.tets, source[:, None] * (space_.shape_volumes() if curved else unit_load(linear)))
    if linear_heat_source_density is not None:
        if curved:
            raise ValueError("linear_heat_source_density is taken on straight tetrahedra only")
        load = load + linear_load(space_, mesh.tets, linear_heat_source_density)
    # Regions of equal conductivity take their own references, as in the linear solver
    # (_thermal3d.regional_references): a dof takes the largest conductivity of its tetrahedra, and
    # the terms between regions enter by _cross_region_rates and convection_straddle.
    local_pairs = np.array([(a, b) for a in range(10) for b in range(a + 1, 10)])
    refined = _regional_references(
        _conductivity_regions(size, space_.tets, space_.tets[:, local_pairs].reshape(-1, 2), conductivity_level(k)),
        dof_labels, offsets, fixed_values, samples)
    regional = estimated = None
    if refined is not None:
        dof_labels, offsets, regional, estimated = refined
    values = np.array([fixed_values[d] for d in fixed.tolist()])
    free = np.setdiff1d(np.arange(size), fixed)
    centroid = (_curved_heat3d.centroid_gradients(space_) if curved                          # (T, 10, 3)
                else basis_gradients(tet_gradients(linear)[0], np.full((1, 4), 0.25))[:, 0])
    solved = {}
    path = _spd_solve.SolverPath(preconditioner)

    def attempt(offsets, final=False):
        robin, outward, ambient = boundary_system(space_, samples, dof_labels, offsets)
        dof_offsets = offsets[dof_labels]
        rhs, stiffness = load, conduction
        if samples:
            rhs = load - outward + ambient
            stiffness = conduction + robin
        straddle = cross_scale = None
        if regional is not None:
            cross, cross_scale = _cross_region_rates(conduction, dof_offsets)
            straddle = convection_straddle(space_, samples, dof_offsets)
            rhs = rhs - cross - straddle
        if not (np.all(np.isfinite(stiffness.data)) and np.all(np.isfinite(rhs))):
            raise ValueError("assembled heat system exceeds floating-point range")
        def finish(increment, final):
            return _finish(increment, final, stiffness, rhs, dof_offsets, robin, outward, ambient, straddle,
                           cross_scale)

        if preconditioner is not None and len(free) > _spd_solve.ITERATIVE_ABOVE:
            # Above _spd_solve.ITERATIVE_ABOVE free dofs, when asked for: the P1 rule (thermal3d) -- conjugate
            # gradients with the chosen preconditioner, accepted by a correction; a result that is not
            # accepted, or that a check below refuses, goes to the direct solve, which decides. An iterated
            # balance that only the rounding floor accepts is not final (galerkin._heat_balance).
            accepted = _spd_solve.iterate_dirichlet(stiffness, rhs, dict(zip(fixed.tolist(),
                                                                             (values - dof_offsets[fixed]).tolist())),
                                                    correction_limit=_CORRECTION_LIMIT, counts=path.counts,
                                                    preconditioner=preconditioner)
            path.iterated()
            if accepted is not None:
                try:
                    return finish(accepted, False)
                except ValueError:
                    pass
            solved.clear()
            if before_factorization is not None:
                before_factorization(len(free))   # may refuse the factorization (its exception ends the solve)
        path.factorized = True
        try:
            # for the rise above each region's reference, with or without natural faces (the linear
            # solver's rule): K annihilates constants, so the shift is exact, and K T at T ~ 300 K, whose
            # rounding would enter the reactions and the heat balance, is never formed
            increment = _solve_dirichlet(stiffness, rhs, {tuple(fixed.tolist()): values - dof_offsets[fixed]})
        except (RuntimeError, ValueError) as exc:
            raise ValueError("singular or ill-conditioned constrained heat system") from exc
        return finish(increment, final)

    def _finish(increment, final, stiffness, rhs, dof_offsets, robin, outward, ambient, straddle, cross_scale):
        temperature = increment + dof_offsets
        temperature[fixed] = values
        residual = stiffness @ increment - rhs
        if not (np.all(np.isfinite(temperature)) and np.all(np.isfinite(residual))):
            raise ValueError("nonfinite heat solution or residual")
        solved["temperature"] = temperature
        nodal_scale = abs(stiffness) @ np.abs(increment) + np.abs(rhs)
        if cross_scale is not None:
            nodal_scale += cross_scale
        scale = max(float(np.linalg.norm(nodal_scale, np.inf)), np.finfo(float).tiny)
        if len(free) and np.linalg.norm(residual[free], np.inf) > _RESIDUAL_TOLERANCE * scale:
            raise ValueError("heat solve failed the normalized free residual tolerance")
        reaction = np.zeros(size)
        reaction[fixed] = residual[fixed]
        convective = robin @ increment - ambient
        if straddle is not None:
            convective += straddle
        rates = (load, reaction, -outward, -convective)
        balance_scale = max(sum(float(np.abs(rate).sum()) for rate in rates), np.finfo(float).tiny)
        imbalance = sum(float(rate.sum()) for rate in rates)
        balance_error = abs(imbalance) / balance_scale
        # 1e-10 of the throughput; a refusal that would end the call also allows the rounding floor of the sum,
        # and one that the second solve follows still leads to it (galerkin._heat_balance)
        decision = balance_decision(balance_error, balance_scale, imbalance, float(nodal_scale.sum()),
                                    _BALANCE_TOLERANCE)
        if decision is None:
            raise ValueError("heat solve failed the normalized heat balance tolerance")
        # of the solved rise plus the reference differences inside a tetrahedron (exact, and zero inside
        # a region)
        rise = increment[space_.tets] + (dof_offsets[space_.tets] - dof_offsets[space_.tets[:, :1]])
        flux = conduction_flux(k, np.einsum("tid,ti->td", centroid, rise))
        result = Tet10Heat(space_, temperature, temperature[:vertices].copy(), flux, load, reaction, residual,
                           outward, convective, lump(space_, load), lump(space_, reaction), lump(space_, residual),
                           lump(space_, outward), lump(space_, convective), k, source, balance_error, fixed,
                           len(free), path.report())
        if decision == "floor" and not final:
            raise FloorOnlyAcceptance(result)
        return result

    try:
        return attempt(offsets)
    except ValueError as exc:
        # Only a residual or balance refusal of a finite solution leaves its temperature here; then a
        # region without its own prescribed value takes its mean temperature, once. A balance that only the
        # rounding floor accepts ends the call when no second solve follows.
        if estimated is None or not estimated.any() or "temperature" not in solved:
            if isinstance(exc, FloorOnlyAcceptance):
                return exc.result
            raise
    mean = np.bincount(dof_labels, weights=solved["temperature"], minlength=len(offsets)) / np.bincount(
        dof_labels, minlength=len(offsets))
    offsets = offsets.copy()
    offsets[estimated] = mean[estimated]
    return attempt(offsets, final=True)
