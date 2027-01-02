# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D steady conjugate heat transfer: advection–diffusion of heat through solid and fluid regions together.

Solves, on one conforming straight-sided tetrahedral mesh in metres,

    rho_c u . grad T - div(k grad T) = Q,

for the temperature T (K), with the thermal conductivity k (W/(m K)) and the volumetric heat capacity rho_c
(J/(m^3 K), 0 allowed, e.g. in solids) constant or per region, a given velocity u (m/s; one-way coupling) and the
heat source density Q (W/m^3). T is one continuous field over every region, so a fluid–solid interface needs no
data. The temperature is continuous Lagrange P1 (``element_order=1``) or P2 (``element_order=2``, the nodes of
galerkin.QuadraticMesh3D). The velocity is held as a P2 field on every tetrahedron; it can come from
galerkin.navier_stokes3d or galerkin.stokes3d solved on the fluid part (``region_submesh_3d``). The default
``stabilization="supg"`` adds the streamline upwind Petrov–Galerkin term; ``"none"`` is the plain Galerkin form.
The linear system is solved by sparse LU. NumPy only. See docs/packages/galerkin/conjugate_heat3d.md.
"""
import warnings
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from .core.kept_factor import kept_factor
from .core.solve import splu
from scipy.spatial import cKDTree

from . import _conjugate_resolution as _resolution
from . import _stokes3d_adapter as adapter
from . import _stokes3d_common as common
from ._elimination import Elimination
from ._conjugate_heat_common import SUBMESH_REMEDY as _SUBMESH_REMEDY
from ._conjugate_heat_common import advected_regions as _advected_regions
from ._conjugate_heat_common import advected_regions_message as _advected_regions_message
from ._conjugate_heat_common import on_a_submesh as _on_a_submesh
from ._public import ResultSurface, refuse_tagged_text, refuse_text
from ._tetra_materials import refuse_live_3d, region_property
from .core.checks import finite_scalar, readonly_copy
from .mesh3d import OUTWARD_FACES, Mesh3D, face_owners
from .conjugate_heat import AdvectedRegionsWarning
from .navier_stokes3d import NavierStokes3DResult
from .quadratic_mesh3d import TET10_EDGES, QuadraticMesh3D
from .stokes3d import Stokes3DResult

__all__ = ["ConjugateHeat3DResolutionWarning", "ConjugateHeat3DResult", "region_submesh_3d", "solve_conjugate_heat_3d"]

MAX_UNKNOWNS = 300_000
_RESIDUAL_TOLERANCE = 1e-10      # normalized free residual
_MATCH = 1e-12                   # coordinate match of a sub-mesh, relative to the mesh extent
_NO_SLIP = 1e-12                 # interface speed, relative to the largest speed of the sub-mesh result
_SERIES = 1e-3                   # below this cell Peclet number, coth(Pe) - 1/Pe by its series
_COUPLINGS = 10_000                # in a section of the mesh, from which on nested dissection beats COLAMD (measured)
_CHUNK = 4096                    # tetrahedra per block of the element assembly
_BLOCK = 256                     # of them at once in the products at the points, which take 100 kB and more for each


class ConjugateHeat3DResolutionWarning(_resolution.ResolutionWarning):
    """The mesh does not resolve the temperature: linear elements above cell Peclet number 1 across a change of
    temperature (``coarse``), or a temperature outside the range its data allow (``outside``). The result is unchanged."""


@dataclass(frozen=True, eq=False)
class ConjugateHeat3DResult(ResultSurface):
    """A 3D steady conjugate heat solution; heat rates are totals in W. Arrays are read-only.

    temperature (n,) K at the temperature dofs: the mesh nodes (element_order 1), or the nodes of
    QuadraticMesh3D(mesh) — vertices, then the midpoints of ``edges`` (element_order 2; None for 1);
    heat_flux (T, 3) W/m^2, the conductive flux -k grad T at each tetrahedron's centroid. Heat rates per dof, as
    galerkin.thermal3d names them: generated (int Q phi), residual (the full system residual), reaction (the
    residual at prescribed dofs, zero elsewhere: the heat the prescribed temperature injects), outward_prescribed
    (G = -int q_in phi; None without inward_heat_flux), ambient_convective (B = int h T_amb phi) and
    outward_convective (H T - B; both None without convection), and advective (the rows of the advection and SUPG
    terms, summing to int rho_c u . grad T): sum(generated) + sum(reaction) - sum(G) - sum(C) = sum(advective).
    outward_enthalpy_flow {tag: int rho_c T u . n} (W) over each tag of mesh.tagged_faces;
    exterior_enthalpy_outflow over the whole exterior; velocity_divergence_heat_rate = -int rho_c T div u;
    interior_jump_heat_rate, the interior faces' int [rho_c u . n] T: sum(advective) = exterior + divergence +
    interior jump. peclet_number (T,), the cell Peclet number rho_c |u_K| h_K / (2 k) at each centroid.
    """
    temperature: np.ndarray
    edges: np.ndarray | None
    element_order: int
    stabilization: str
    heat_flux: np.ndarray
    generated_heat_rate: np.ndarray
    residual_heat_rate: np.ndarray
    reaction_heat_rate: np.ndarray
    outward_prescribed_heat_rate: np.ndarray | None
    ambient_convective_heat_rate: np.ndarray | None
    outward_convective_heat_rate: np.ndarray | None
    advective_heat_rate: np.ndarray
    outward_enthalpy_flow: dict
    exterior_enthalpy_outflow: float
    velocity_divergence_heat_rate: float
    interior_jump_heat_rate: float
    peclet_number: np.ndarray

    coordinate_system = "cartesian"
    BASIS = "3d"
    UNITS = MappingProxyType({
        "temperature": "K", "heat_flux": "W/m^2",
        **{name: "W" for name in (
            "generated_heat_rate", "residual_heat_rate", "reaction_heat_rate", "outward_prescribed_heat_rate",
            "ambient_convective_heat_rate", "outward_convective_heat_rate", "advective_heat_rate",
            "outward_enthalpy_flow", "exterior_enthalpy_outflow", "velocity_divergence_heat_rate",
            "interior_jump_heat_rate")},
        "peclet_number": "1"})


# -- faces and sub-mesh ----------------------------------------------------------------------

def _local_faces(tets):
    """(T, 4, 3) outward-wound local faces (the face opposite each vertex)."""
    return tets[:, OUTWARD_FACES]


def _exterior_mask(tets, num_nodes):
    """(T, 4) True where a tetrahedron's local face is on the exterior."""
    keys = np.sort(_local_faces(tets).reshape(-1, 3), axis=1).astype(np.int64)
    key = (keys[:, 0] * num_nodes + keys[:, 1]) * num_nodes + keys[:, 2]
    _uniq, inverse, counts = np.unique(key, return_inverse=True, return_counts=True)
    return (counts[inverse] == 1).reshape(-1, 4)


def region_submesh_3d(mesh, kept_regions, interface_tag="interface"):
    """The Mesh3D of the tetrahedra in the regions named by ``kept_regions`` (for example the fluid, to solve the
    flow on).

    Nodes are renumbered in their original order. Every ``mesh.tagged_faces`` tag keeps the faces still on the
    exterior of the sub-mesh; the faces on its exterior that are interior to ``mesh`` are tagged
    ``interface_tag`` (outward from the sub-mesh). Node sets ``boundary`` follow the face tags. The regions keep
    their names; a tag left with no face is dropped. ``interior_faces`` keep the faces with a kept region on both sides.
    """
    if not isinstance(mesh, Mesh3D):
        raise ValueError("mesh must be a galerkin.Mesh3D")
    if mesh.regions is None or mesh.region_names is None:
        raise ValueError("region_submesh_3d needs a mesh with named regions")
    names = [kept_regions] if isinstance(kept_regions, str) else list(kept_regions)
    unknown = [n for n in names if n not in mesh.region_names]
    if not names or unknown:
        raise ValueError(f"kept_regions must name regions of the mesh {mesh.region_names}; unknown {unknown}")
    if not isinstance(interface_tag, str) or interface_tag in mesh.tagged_faces:
        raise ValueError("interface_tag must be a str that is not already a tagged_faces tag")
    chosen = np.isin(mesh.regions, [mesh.region_names.index(n) for n in names])
    if not chosen.any():
        raise ValueError(f"the regions {names} hold no tetrahedron")
    tets = mesh.tets[chosen]
    used = np.unique(tets)
    renumber = np.full(mesh.num_nodes, -1)
    renumber[used] = np.arange(len(used))
    parent_exterior = _exterior_mask(mesh.tets, mesh.num_nodes)[chosen]
    sub_exterior = _exterior_mask(tets, mesh.num_nodes)
    faces = _local_faces(tets)
    outer = {tuple(sorted(f)) for f in faces[sub_exterior & parent_exterior].tolist()}
    tagged = {}
    for tag, tag_faces in mesh.tagged_faces.items():
        kept = np.array([f for f in np.asarray(tag_faces, dtype=int).reshape(-1, 3).tolist()
                         if tuple(sorted(f)) in outer], dtype=int).reshape(-1, 3)
        if len(kept):
            tagged[tag] = renumber[kept]
    interface = faces[sub_exterior & ~parent_exterior]
    if len(interface):
        tagged[interface_tag] = renumber[interface]
    interior = {}
    for tag, inner in mesh.interior_faces.items():
        kept = inner[face_owners(tets, mesh.num_nodes, inner)[1] == 2]
        if len(kept):
            interior[tag] = renumber[kept]
    region_ids = sorted(set(mesh.regions[chosen].tolist()))
    index = {old: new for new, old in enumerate(region_ids)}
    regions = np.array([index[r] for r in mesh.regions[chosen].tolist()], dtype=int)
    return Mesh3D(mesh.nodes[used].copy(), renumber[tets], regions=regions,
                  region_names=[mesh.region_names[r] for r in region_ids], tagged_faces=tagged,
                  interior_faces=interior)


# -- inputs ----------------------------------------------------------------------------------

def _per_tet(mesh, value, label, positive):
    out = region_property(mesh, value, label, positive=positive)
    if np.any(out < 0):
        raise ValueError(f"{label} must be >= 0")
    return np.asarray(out, dtype=float)


def _source(mesh, value, points):
    """Q at the quadrature points (T, Q)."""
    shape = points.shape[:2]
    if value is None:
        return np.zeros(shape)
    if callable(value):
        raw = value(readonly_copy(points.reshape(-1, 3)))
        refuse_live_3d(raw, "heat_source_density")
        array = np.asarray(raw)
        if array.dtype.kind not in "iuf" or array.shape != (shape[0] * shape[1],):
            raise ValueError("a heat_source_density callback must return a real (Q,) array for (Q, 3) positions")
        array = array.astype(float).reshape(shape)
        if not np.all(np.isfinite(array)):
            raise ValueError("heat_source_density must be finite")
        return array
    values = region_property(mesh, value, "heat_source_density", positive=False, elements=True)
    return np.broadcast_to(np.asarray(values, dtype=float)[:, None], shape).copy()


def _check_velocity(array, shape):
    refuse_live_3d(array, "prescribed_velocity")
    array = np.asarray(array)
    if array.dtype.kind not in "iuf":
        raise ValueError("prescribed_velocity must be real")
    array = np.broadcast_to(array.astype(float), shape)
    if not np.all(np.isfinite(array)):
        raise ValueError("prescribed_velocity must be finite")
    return array


def _velocity(velocity, quad, linear):
    """The velocity as (T, 10, 3) values at every tetrahedron's P2 points."""
    if isinstance(velocity, (Stokes3DResult, NavierStokes3DResult)):
        return _from_flow_result(velocity, quad, linear)
    points = quad.nodes[quad.tets]                                                  # (T, 10, 3)
    if callable(velocity):
        raw = velocity(readonly_copy(points.reshape(-1, 3)))
        return _check_velocity(raw, (points.shape[0] * 10, 3)).reshape(points.shape).copy()
    array = np.asarray(velocity) if not hasattr(velocity, "__array_namespace__") else velocity
    if getattr(array, "shape", None) == (quad.num_nodes, 3):
        return _check_velocity(array, (quad.num_nodes, 3))[quad.tets].copy()
    if getattr(array, "shape", None) == (3,):
        return np.broadcast_to(_check_velocity(array, (3,)), points.shape).copy()
    raise ValueError(f"prescribed_velocity must be a galerkin.stokes3d or galerkin.navier_stokes3d result, a "
                     f"({quad.num_nodes}, 3) array at the P2 nodes of QuadraticMesh3D(mesh), a callable of "
                     "(n, 3) points returning (n, 3), or a constant 3-vector")


def _from_flow_result(result, quad, linear):
    sub = result.mesh
    sub_linear = sub.linear_mesh
    p = linear.nodes
    extent = max(float(np.ptp(p, axis=0).max()), np.finfo(float).tiny)
    distance, parent = cKDTree(p).query(np.asarray(sub_linear.nodes, dtype=float))
    if np.any(distance > _MATCH * extent):
        raise ValueError("the prescribed_velocity result's mesh is not a sub-mesh of this mesh: a node of it "
                         f"matches no node (largest distance {float(distance.max()):.3e} m)")
    lookup = {tuple(sorted(t)): k for k, t in enumerate(linear.tets.tolist())}
    matched = np.zeros(linear.num_tets, dtype=bool)
    for tet in parent[np.asarray(sub_linear.tets)].tolist():
        k = lookup.get(tuple(sorted(tet)))
        if k is None:
            raise ValueError("the prescribed_velocity result's mesh is not a sub-mesh of this mesh: a "
                             "tetrahedron of it is not a tetrahedron of this mesh")
        matched[k] = True
    n = linear.num_nodes
    keys = quad.edges[:, 0].astype(np.int64) * n + quad.edges[:, 1]
    values = np.zeros((quad.num_nodes, 3))
    sub_u = np.asarray(result.velocity, dtype=float)
    n_sub = sub_linear.num_nodes
    values[parent] = sub_u[:n_sub]
    pairs = np.sort(parent[np.asarray(result.edges, dtype=int)], axis=1).astype(np.int64)
    where = np.searchsorted(keys, pairs[:, 0] * n + pairs[:, 1])
    values[n + where] = sub_u[n_sub:]
    inside = np.zeros(quad.num_nodes, dtype=bool)
    inside[quad.tets[matched].ravel()] = True
    outside = np.zeros(quad.num_nodes, dtype=bool)
    outside[quad.tets[~matched].ravel()] = True
    speed = np.linalg.norm(values, axis=1)
    top = float(speed.max()) if len(speed) else 0.0
    shared = inside & outside
    if np.any(speed[shared] > _NO_SLIP * top):
        raise ValueError("the velocity is not zero on the interface between the flow result's mesh and the rest of "
                         f"this mesh (largest interface speed {float(speed[shared].max()):.3e} m/s): the "
                         "fluid–solid interface must be a no-slip wall")
    local = values[quad.tets]
    local[~matched] = 0.0
    return local


def _prescribed(prescribed, order, quad, linear, n_dof, exterior_faces):
    if not isinstance(prescribed, Mapping):
        raise ValueError("prescribed_temperature must map face tags or dof indices to temperatures in K")
    fixed, origin = {}, {}

    def put(dofs, value, source):
        for dof in dofs:
            if fixed.setdefault(dof, value) != value:
                raise ValueError(f"prescribed_temperature gives dof {dof} two temperatures: {fixed[dof]!r} K from "
                                 f"{origin[dof]} and {value!r} K from {source}")
            origin.setdefault(dof, source)

    for key, value in prescribed.items():
        refuse_live_3d(value, "prescribed_temperature")
        value = finite_scalar(value, "prescribed_temperature value")
        if isinstance(key, str):
            if key not in linear.tagged_faces or not len(linear.tagged_faces[key]):
                raise ValueError(f"prescribed_temperature names {key!r}, which is not a face tag of this mesh "
                                 f"(tags: {sorted(linear.tagged_faces)})")
            faces = np.asarray(linear.tagged_faces[key], dtype=int)
            dofs = quad.lift_faces(faces) if order == 2 else faces
            put(np.unique(dofs).tolist(), value, f"tag {key!r}")
            continue
        if isinstance(key, (bool, np.bool_)) or not isinstance(key, (int, np.integer)):
            raise ValueError("prescribed_temperature keys must be face tags (str) or dof indices (int)")
        if not 0 <= key < n_dof:
            raise ValueError(f"prescribed_temperature dof {key} is outside the {n_dof} temperature dofs")
        put([int(key)], value, "its own entry")
    if order == 2 and fixed and not any(isinstance(k, str) for k in prescribed) and max(fixed) < linear.num_nodes:
        member = np.zeros(linear.num_nodes, dtype=bool)
        member[list(fixed)] = True
        edges = np.unique(np.sort(exterior_faces[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1), axis=0)
        both = edges[member[edges].all(axis=1)]
        if len(both):
            a, b = (int(i) for i in both[0])
            raise ValueError(f"prescribed_temperature names both ends of {len(both)} exterior edge(s) "
                             f"(e.g. ({a}, {b})) "
                             "and no midpoint dof; with element_order=2 give the face tag or the midpoint dofs "
                             "(numbered as QuadraticMesh3D(mesh).nodes) as well")
    return fixed


def _tau(speed, h, rho_c, k, order):
    tau = np.zeros_like(speed)
    on = (speed > 0) & (rho_c > 0) & (h > 0)
    pe = rho_c[on] * speed[on] * h[on] / (2 * order * k[on])
    safe = np.maximum(pe, _SERIES)
    xi = np.where(pe < _SERIES, pe / 3 - pe**3 / 45, 1 / np.tanh(safe) - 1 / safe)
    tau[on] = h[on] / (2 * order * speed[on]) * xi
    return tau


# -- the solve -------------------------------------------------------------------------------

def solve_conjugate_heat_3d(mesh, *, thermal_conductivity, volumetric_heat_capacity, prescribed_velocity,
                            prescribed_temperature, heat_source_density=None, inward_heat_flux=None,
                            convection=None, element_order=1, stabilization="supg") -> ConjugateHeat3DResult:
    """Solve rho_c u . grad T - div(k grad T) = Q on every region of a Mesh3D; returns a ConjugateHeat3DResult.

    thermal_conductivity: k > 0 W/(m K), a scalar or {region name: k}.
    volumetric_heat_capacity: rho_c >= 0 J/(m^3 K), a scalar or {region name: rho_c}.
    prescribed_velocity (m/s): the given flow field everywhere (not boundary values, as it is in galerkin.stokes3d):
        a galerkin.stokes3d Stokes3DResult or galerkin.navier_stokes3d NavierStokes3DResult solved on ``mesh`` or
        on a sub-mesh of it (for example ``region_submesh_3d(mesh, ["fluid"])``; nodes matched by coordinates to
        1e-12 of the mesh extent; zero on the tetrahedra outside it, and a nonzero velocity at a node shared with
        them is refused: the interface must be a no-slip wall); an (N + E, 3) array at the nodes of
        QuadraticMesh3D(mesh); a callable of (n, 3) points returning (n, 3), evaluated at every tetrahedron's ten
        P2 points; or a constant 3-vector. Inside every tetrahedron the velocity is the P2 field of those values.
    prescribed_temperature: {face tag: K} (every temperature dof of the tag's faces) and {dof index: K} (a
        vertex, or with element_order=2 a node of QuadraticMesh3D(mesh)). With element_order=2, naming both
        ends of an exterior edge by index and not its midpoint is refused.
    heat_source_density: Q W/m^3, a scalar, {region name: Q}, a (T,) array in tetrahedron order or a callable of
        (n, 3) points returning (n,); None is 0.
    inward_heat_flux: {face tag: q W/m^2 entering the body}; convection: {face tag: (h W/(m^2 K) >= 0,
        ambient K)}; scalars. Untagged exterior faces have zero conductive flux (insulated; at an outlet the
        usual outflow condition).
    element_order: 1 (P1) or 2 (P2). stabilization: "supg" (the default; zero where u = 0 or rho_c = 0) or
        "none".

    Every connected part of the mesh needs a prescribed temperature or a positive convection coefficient. The
    system is solved by sparse LU (refused above 300,000 unknowns). Raises ValueError for invalid input, a
    singular system, or a normalized free residual above 1e-10. Issues one ConjugateHeat3DResolutionWarning when
    the mesh does not resolve the temperature (see the Limits of the page).
    """
    for name, value in (("thermal_conductivity", thermal_conductivity),
                        ("volumetric_heat_capacity", volumetric_heat_capacity),
                        ("heat_source_density", heat_source_density)):
        if not callable(value):
            refuse_text(name, value)
    flow_result = isinstance(prescribed_velocity, (Stokes3DResult, NavierStokes3DResult))
    if not flow_result and not callable(prescribed_velocity):
        refuse_text("prescribed_velocity", prescribed_velocity)
    for name, value in (("prescribed_temperature", prescribed_temperature), ("inward_heat_flux", inward_heat_flux),
                        ("convection", convection)):
        refuse_tagged_text(name, value)
    if not isinstance(mesh, Mesh3D):
        raise ValueError("mesh must be a galerkin.Mesh3D")
    if isinstance(element_order, (bool, np.bool_)) or element_order not in (1, 2):
        raise ValueError("element_order must be 1 or 2")
    order = int(element_order)
    if not isinstance(stabilization, str) or stabilization not in ("supg", "none"):
        raise ValueError('stabilization must be "supg" or "none"')
    quad = QuadraticMesh3D(mesh)
    linear = quad.linear_mesh
    n_dof = linear.num_nodes if order == 1 else quad.num_nodes
    if n_dof > MAX_UNKNOWNS:
        raise ValueError(f"the system has {n_dof} unknowns, above the direct-solve limit of {MAX_UNKNOWNS}")
    k = _per_tet(linear, thermal_conductivity, "thermal_conductivity", positive=True)
    rho_c = _per_tet(linear, volumetric_heat_capacity, "volumetric_heat_capacity", positive=False)
    gradients, volumes = adapter.geometry(linear)                                    # (T, 4, 3), (T,)
    u_local = _velocity(prescribed_velocity, quad, linear)                          # (T, 10, 3)
    # one velocity over every region with rho_c > 0 (more than one) carries a solid with the flow, as in the 2D
    # engines; a flow result on a sub-mesh is zero outside it
    moved = [] if _on_a_submesh(prescribed_velocity, linear.num_tets) else _advected_regions(linear, u_local, rho_c > 0)
    if len(moved) > 1:
        warnings.warn(_advected_regions_message(moved, _SUBMESH_REMEDY), AdvectedRegionsWarning, stacklevel=2)
    bary, weights = common.VOLUME_POINTS, common.VOLUME_WEIGHTS                      # (Q, 4), sum 1/6
    p2_values, p2_deriv = adapter.tet10_basis(bary)                                  # (Q, 10), (Q, 10, 4)
    corners = linear.nodes[linear.tets]                                              # (T, 4, 3)
    cells = linear.tets if order == 1 else quad.tets
    nb = cells.shape[1]
    centroid_values, _ = adapter.tet10_basis(np.full((1, 4), 0.25))
    u_c = np.einsum("n,tnd->td", centroid_values[0], u_local)
    speed = np.linalg.norm(u_c, axis=1)
    projected = np.abs(np.einsum("td,tad->ta", u_c, gradients)).sum(axis=1)
    h_stream = np.where(projected > 0, 2 * speed / np.where(projected > 0, projected, 1.0), 0.0)
    peclet = rho_c * speed * h_stream / (2 * k)
    tau = _tau(speed, h_stream, rho_c, k, order) if stabilization == "supg" else np.zeros(len(k))
    if order == 2:
        gg = np.einsum("tad,tbd->tab", gradients, gradients)
        start, end = TET10_EDGES.T
        lap = np.concatenate([4 * np.einsum("taa->ta", gg), 8 * gg[:, start, end]], axis=1)  # (T, 10)
    else:
        lap = np.zeros((len(k), 4))

    rows_K, rows_A, load, supg_load = [], [], np.zeros(n_dof), np.zeros(n_dof)
    divergence_parts, source_range = [], []

    def element_blocks(sl):
        """Of the tetrahedra ``sl``: diffusion, advection with its stabilization, the weights of the stabilized source, div u."""
        g, wk = gradients[sl], 6 * volumes[sl, None] * weights[None, :]              # (t, Q)
        u_q = p2_values @ u_local[sl]
        p2_grad = (p2_deriv.reshape(-1, 4) @ g).reshape(len(g), -1, 10, 3)           # (t, Q, 10, 3)
        dphi = np.broadcast_to(g[:, None], (g.shape[0], len(bary), 4, 3)) if order == 1 else p2_grad
        stream = np.einsum("tqd,tqjd->tqj", u_q, dphi)
        # sums over the points (and directions) as products of (t, nb, points) and (t, points, nb)
        slopes = np.moveaxis(dphi, 2, 1).reshape(len(g), dphi.shape[2], -1)
        diffusion = (slopes * np.repeat(k[sl, None] * wk, 3, axis=1)[:, None, :]) @ np.swapaxes(slopes, 1, 2)
        advection = (phi.T * (rho_c[sl, None] * wk)[:, None, :]) @ stream
        operator = rho_c[sl, None, None] * stream - (k[sl, None] * lap[sl])[:, None, :]
        against = np.swapaxes(stream, 1, 2) * (tau[sl, None] * wk)[:, None, :]
        return diffusion, advection + against @ operator, against, np.einsum("tqnd,tnd->tq", p2_grad, u_local[sl])

    phi = bary if order == 1 else p2_values
    for lo in range(0, len(k), _CHUNK):
        sl = slice(lo, min(lo + _CHUNK, len(k)))
        w = 6 * volumes[sl, None] * weights[None, :]
        q_source = _source_block(linear, heat_source_density, np.einsum("qa,tad->tqd", bary, corners[sl]), sl)
        source_range += [float(np.min(q_source)), float(np.max(q_source))]
        c, t, parts = cells[sl], sl.stop - lo, []
        for at in range(0, t, _BLOCK):                                               # a product of one tetrahedron does not depend on the others
            part = slice(at, min(at + _BLOCK, t))
            diffusion, advection, against, div_u = element_blocks(slice(lo + part.start, lo + part.stop))
            parts.append((diffusion, advection, against @ q_source[part, :, None], div_u))
        diffusion, advection, stabilized, div_u = (np.concatenate(found) for found in zip(*parts))
        rows_K.append((c, diffusion))
        rows_A.append((c, advection))
        # the sums into the loads run over a whole chunk: their order, and so their last bits, depend on it
        load += np.bincount(c.ravel(), weights=((w * q_source) @ phi).ravel(), minlength=n_dof)
        supg_load += np.bincount(c.ravel(), weights=stabilized.ravel(), minlength=n_dof)
        divergence_parts.append((sl, w, div_u, phi))

    def matrix(blocks):
        rows = np.concatenate([np.repeat(c, nb, axis=1).ravel() for c, _ in blocks])
        cols = np.concatenate([np.tile(c, (1, nb)).ravel() for c, _ in blocks])
        vals = np.concatenate([v.ravel() for _, v in blocks])
        return sp.csr_matrix((vals, (rows, cols)), (n_dof, n_dof))

    K, CS = matrix(rows_K), matrix(rows_A)

    # exterior faces: outward-wound, with their owning tetrahedron and local face
    exterior_local = _exterior_mask(linear.tets, linear.num_nodes)
    owner, local_face = np.nonzero(exterior_local)
    exterior_faces = _local_faces(linear.tets)[owner, local_face]
    key_of = {tuple(sorted(f)): (int(t), int(lf)) for f, t, lf in zip(exterior_faces.tolist(), owner, local_face)}

    def tag_rows(tag, name):
        if tag not in linear.tagged_faces:
            raise ValueError(f"{name} tag {tag!r} is not a face tag of this mesh (tags: {sorted(linear.tagged_faces)})")
        out = []
        for f in np.asarray(linear.tagged_faces[tag], dtype=int).reshape(-1, 3).tolist():
            hit = key_of.get(tuple(sorted(f)))
            if hit is None:
                raise ValueError(f"{name} tag {tag!r} holds a face {tuple(f)} that is not on the exterior")
            out.append(hit)
        return np.array(out, dtype=int).reshape(-1, 2)

    fpts, fwts = common.FACE_POINTS, common.FACE_WEIGHTS                              # (Q, 3), sum 1/2
    face_shape = fpts if order == 1 else common.tri6_basis(fpts)

    def face_data(rows):
        """Face dofs (F, nb_f) and twice the face areas (F,), for faces given as (tet, local face)."""
        verts = _local_faces(linear.tets)[rows[:, 0], rows[:, 1]]
        dofs = verts if order == 1 else quad.lift_faces(verts)
        x = linear.nodes[verts]
        area2 = np.linalg.norm(np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]), axis=1)
        return dofs, area2

    G = None
    if inward_heat_flux is not None:
        if not isinstance(inward_heat_flux, Mapping):
            raise ValueError("inward_heat_flux must map face tags to W/m^2")
        G = np.zeros(n_dof)
        for tag, value in inward_heat_flux.items():
            refuse_live_3d(value, "inward_heat_flux")
            q_in = finite_scalar(value, f"inward_heat_flux[{tag!r}]")
            dofs, area2 = face_data(tag_rows(tag, "inward_heat_flux"))
            local = -q_in * area2[:, None] * (fwts @ face_shape)[None, :]
            G += np.bincount(dofs.ravel(), weights=local.ravel(), minlength=n_dof)
    H = sp.csr_matrix((n_dof, n_dof))
    B = None
    if convection is not None:
        if not isinstance(convection, Mapping):
            raise ValueError("convection must map face tags to (h, ambient_temperature) pairs")
        B = np.zeros(n_dof)
        mass = np.einsum("q,qi,qj->ij", fwts, face_shape, face_shape)
        for tag, pair in convection.items():
            refuse_live_3d(pair, "convection")
            if not isinstance(pair, (tuple, list)) or len(pair) != 2:
                raise ValueError(f"convection[{tag!r}] must be an (h, ambient_temperature) pair")
            h = finite_scalar(pair[0], f"convection[{tag!r}] heat_transfer_coefficient")
            ambient = finite_scalar(pair[1], f"convection[{tag!r}] ambient_temperature")
            if h < 0:
                raise ValueError(f"convection[{tag!r}] heat_transfer_coefficient must be >= 0")
            dofs, area2 = face_data(tag_rows(tag, "convection"))
            m = dofs.shape[1]
            local = h * area2[:, None, None] * mass[None]
            H = H + sp.csr_matrix((local.ravel(), (np.repeat(dofs, m, axis=1).ravel(), np.tile(dofs, (1, m)).ravel())),
                                  (n_dof, n_dof))
            ambient_load = h * ambient * area2[:, None] * (fwts @ face_shape)[None, :]
            B += np.bincount(dofs.ravel(), weights=ambient_load.ravel(), minlength=n_dof)

    fixed_values = _prescribed(prescribed_temperature, order, quad, linear, n_dof, exterior_faces)
    for name, loads in (("inward_heat_flux", inward_heat_flux), ("convection", convection)):
        for tag in loads or ():
            if tag in prescribed_temperature:                                                      # a mesh gives a face one tag only
                raise ValueError(f"tag {tag!r} is in both {name} and prescribed_temperature; the {name} would have no effect there. Give each face one "
                                 "condition")
    pairs = linear.tets[:, [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]].reshape(-1, 2)
    graph = sp.coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(linear.num_nodes,) * 2)
    count, labels = connected_components(graph, directed=False)
    dof_labels = labels if order == 1 else np.concatenate([labels, labels[quad.edges[:, 0]]])
    supported = np.zeros(count, dtype=bool)
    for dof in fixed_values:
        supported[dof_labels[dof]] = True
    robin_rows = np.flatnonzero(np.asarray(abs(H).sum(axis=1)).ravel() > 0)
    supported[np.unique(dof_labels[robin_rows])] = True
    if not supported.all():
        raise ValueError("each connected component requires prescribed_temperature or a positive convection "
                         "heat_transfer_coefficient")

    A = (K + CS + H).tocsr()
    ambients = [float(pair[1]) for pair in (convection or {}).values()]
    anchor = (float(np.mean(list(fixed_values.values()))) if fixed_values
              else float(np.mean(ambients)) if ambients else 0.0)
    held = H @ np.full(n_dof, anchor)
    rhs = load + supg_load + (0.0 if B is None else B - held) - (0.0 if G is None else G)
    if not (np.all(np.isfinite(A.data)) and np.all(np.isfinite(rhs))):
        raise ValueError("assembled conjugate heat system exceeds floating-point range")
    fixed = np.array(sorted(fixed_values), dtype=int)
    free = np.setdiff1d(np.arange(n_dof), fixed)
    increment = np.zeros(n_dof)
    increment[fixed] = [fixed_values[d] - anchor for d in fixed.tolist()]
    if len(free):
        try:
            rows = A[free]
            matrix = rows[:, free].tocsc()                                            # its pattern is symmetric
            points = (linear if order == 1 else quad).nodes[free]

            def factor():
                lu = Elimination(points, _COUPLINGS, refine=True)(splu, matrix)
                return splu(matrix, permc_spec="COLAMD") if lu is None else lu
            lu = kept_factor("conjugate heat", matrix, points, factor)
            increment[free] = lu.solve(rhs[free] - rows[:, fixed] @ increment[fixed])
        except RuntimeError as exc:
            raise ValueError("singular conjugate heat system") from exc
    residual = A @ increment - rhs
    scale = max(float(np.max(abs(A) @ np.abs(increment) + np.abs(rhs))), np.finfo(float).tiny)
    if not np.all(np.isfinite(increment)) or (
            len(free) and float(np.max(np.abs(residual[free]))) > _RESIDUAL_TOLERANCE * scale):
        raise ValueError("conjugate heat solve failed the normalized free residual tolerance")
    temperature = increment + anchor
    reaction = np.zeros(n_dof)
    reaction[fixed] = residual[fixed]
    sources = source_range + [float(q) for q in (inward_heat_flux or {}).values()]
    found = _resolution.finding(
        cells, temperature, order, peclet, h_stream,
        list(fixed_values.values()) + [float(pair[1]) for pair in (convection or {}).values() if pair[0] > 0],
        (min(sources), max(sources)), cell_height=1.0 / np.linalg.norm(gradients, axis=-1).max(axis=1),
        stabilized=stabilization == "supg")
    if any(found):
        warnings.warn(ConjugateHeat3DResolutionWarning(*found), stacklevel=2)
    advective = CS @ increment - supg_load
    convective = None if B is None else H @ increment - (B - held)

    # int rho_c u . grad T = exterior enthalpy outflow + divergence term + interior jump
    T_local = temperature[cells]
    divergence = -float(sum(np.einsum("t,tq,tq,qi,ti->", rho_c[sl], w, div_u, phi, T_local[sl])
                            for sl, w, div_u, phi in divergence_parts))
    face_flow = np.zeros((len(k), 4))
    for lf in range(4):
        embed = np.zeros((len(fpts), 4))
        embed[:, OUTWARD_FACES[lf]] = fpts
        u_values, _ = adapter.tet10_basis(embed)
        t_values = embed if order == 1 else u_values
        verts = corners[:, OUTWARD_FACES[lf]]
        normal2 = np.cross(verts[:, 1] - verts[:, 0], verts[:, 2] - verts[:, 0])    # outward, |n| = twice the area
        u_f = np.einsum("qn,tnd->tqd", u_values, u_local)
        T_f = np.einsum("qi,ti->tq", t_values, T_local)
        face_flow[:, lf] = rho_c * np.einsum("q,tqd,td,tq->t", fwts, u_f, normal2, T_f)
    exterior_total = float(face_flow[exterior_local].sum())
    jump = float(face_flow[~exterior_local].sum())
    by_tag = {tag: float(face_flow[rows[:, 0], rows[:, 1]].sum()) if len(rows) else 0.0
              for tag, rows in ((tag, tag_rows(tag, "outward_enthalpy_flow")) for tag in linear.tagged_faces)}

    if order == 1:
        gradient = np.einsum("tad,ta->td", gradients, T_local)
    else:
        _, d_c = adapter.tet10_basis(np.full((1, 4), 0.25))
        gradient = np.einsum("nk,tkd,tn->td", d_c[0], gradients, T_local)
    heat_flux = -k[:, None] * gradient

    def ro(a):
        return None if a is None else readonly_copy(a)

    return ConjugateHeat3DResult(
        temperature=ro(temperature), edges=ro(quad.edges) if order == 2 else None, element_order=order,
        stabilization=stabilization, heat_flux=ro(heat_flux), generated_heat_rate=ro(load),
        residual_heat_rate=ro(residual), reaction_heat_rate=ro(reaction), outward_prescribed_heat_rate=ro(G),
        ambient_convective_heat_rate=ro(B), outward_convective_heat_rate=ro(convective),
        advective_heat_rate=ro(advective), outward_enthalpy_flow=MappingProxyType(by_tag),
        exterior_enthalpy_outflow=exterior_total, velocity_divergence_heat_rate=divergence,
        interior_jump_heat_rate=jump, peclet_number=ro(peclet))


def _source_block(linear, value, points, sl):
    """Q at a block's quadrature points (t, Q)."""
    if value is None or callable(value):
        return _source(linear, value, points)
    values = region_property(linear, value, "heat_source_density", positive=False, elements=True)
    return np.broadcast_to(np.asarray(values, dtype=float)[sl, None], points.shape[:2]).copy()
