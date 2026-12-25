# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D variably saturated flow (the Richards equation) on P1 tetrahedra, in totals.

    dW(h)/dt + div q = 0,    q = -K(h) (grad h - g_hat),    W(h) = theta(h) + S_s max(h, 0),    g_hat in R^3

for the pressure head h (m) on one galerkin.Mesh3D of linear tetrahedra in metres: the equation, the soils and
the rules of galerkin.richards (2D) on tetrahedra. Mixed form with backward Euler, lumped (row-sum, vol/4) storage
by default, the element conductivity the mean of its four nodal K, Newton (default) or modified Picard. Prescribed
heads, inward fluxes, free drainage and seepage faces are given per tag of ``mesh.tagged_faces``; untagged exterior
faces carry no flow. The soil classes and RichardsConvergenceError are galerkin.richards' own objects; the
nonlinear iteration (the stopping rule with its rounding floor, the backtracking line search and the seepage
switching) is that engine's own code, run on this module's tetrahedral assembly. The atmospheric boundary and the
water level are not offered yet. NumPy and SciPy only. See docs/packages/galerkin/richards3d.md.
"""
import math
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp

from . import _porous_common as pc
from ._public import ResultSurface, refuse_text
from .core.checks import finite_scalar
from .mesh import Mesh
from .mesh3d import OUTWARD_FACES, Mesh3D, face_owners
from .richards import ENGINE_INTERNALS as _r2
from .richards import (AIR_ENTRY_NEAR_SATURATION, BALANCE_SCALE_FLOOR, DRAINAGE_GUESS_CAP, EVAPORATION_HEAD_LIMIT,
                       PONDING_FACTOR, ExponentialGardner, RichardsConvergenceError, VanGenuchtenMualem)

#: the 2D engine's rule: after a rescue by the near-saturation map, the map first (a test switches it off)
_MAP_FIRST_AFTER_RESCUE = True

__all__ = ["ExponentialGardner", "Richards3DResult", "RichardsConvergenceError", "SteadyRichards3DResult",
           "VanGenuchtenMualem", "solve_richards_3d", "solve_steady_richards_3d"]

_MODULE = "galerkin.richards3d"
_DRAINAGE_FACING_UP = -1e-12
#: the result's warnings add a sentence on the cost above this many nodes (amendment 1 of the registration)
LARGE_MESH_NODES = 40000
#: s per Newton iteration at 33^3 = 35937 nodes, one thread: the registration's cost table (section 9, the splu
#: stand-in times 1.11)
LARGE_MESH_SECONDS = 8.5

# Dunavant's symmetric 7-point rule on a triangle, exact for degree 5: barycentric points and weights (sum 1)
_A1, _B1 = 0.059715871789770, 0.470142064105115
_A2, _B2 = 0.797426985353087, 0.101286507323456
_FACE_POINTS = np.array([[1 / 3, 1 / 3, 1 / 3],
                         [_A1, _B1, _B1], [_B1, _A1, _B1], [_B1, _B1, _A1],
                         [_A2, _B2, _B2], [_B2, _A2, _B2], [_B2, _B2, _A2]])
_FACE_WEIGHTS = np.array([0.225] + [0.132394152788506] * 3 + [0.125939180544827] * 3)


# -- results -----------------------------------------------------------------------------------------------------

@dataclass(frozen=True)
class Richards3DResult(ResultSurface):
    """A transient 3D variably saturated flow, in totals; index 0 is the initial state. Arrays are read-only.

    The fields of galerkin.richards.RichardsResult (without the atmospheric and water-level fields) with totals for
    the per-depth values: time (S+1,) s; pressure_head (S+1, N) m; water_content and saturation (S+1, N) (an
    interface node: the volume-weighted mean over its soils); darcy_flux (S+1, T, 3) m/s at the centroids;
    outward_flow_rate {tag: (S+1,) m^3/s} (index 0 is 0; a prescribed-head or active seepage row gives minus its
    residual, shared equally among the tags that prescribe it; a substepped interval the dt-weighted mean);
    cumulative_inflow {tag: (S+1,) m^3}; stored_water (S+1,) m^3; mass_balance_residual and
    mass_balance_step_residual (S+1,), as 2D (the scale at least BALANCE_SCALE_FLOOR x the largest stored water);
    iterations, substeps, seepage_passes (S+1,) int; seepage_active {tag: (S+1, n) bool} at seepage_nodes
    {tag: (n,)}; max_flux_tag_head {tag: (S+1,) m}; infiltration_head {tag: (S+1,) m}, the largest head on the
    tag's faces that face upwards (n . (-g_hat) > 0) and take an infiltration, NaN where none; front_resolution and
    front_conductivity_ratio (over an element's four nodes), reported only; warnings, plain sentences (the
    infiltration warning, and the cost of a mesh above LARGE_MESH_NODES nodes).
    """
    time: np.ndarray
    pressure_head: np.ndarray
    water_content: np.ndarray
    saturation: np.ndarray
    darcy_flux: np.ndarray
    outward_flow_rate: Mapping
    cumulative_inflow: Mapping
    stored_water: np.ndarray
    mass_balance_residual: np.ndarray
    mass_balance_step_residual: np.ndarray
    iterations: np.ndarray
    substeps: np.ndarray
    seepage_passes: np.ndarray
    seepage_active: Mapping
    seepage_nodes: Mapping
    max_flux_tag_head: Mapping
    infiltration_head: Mapping
    front_resolution: float
    front_conductivity_ratio: float
    warnings: tuple

    coordinate_system = "cartesian"
    BASIS = "3d"
    PER_DEPTH_KIND = "flow rates, inflows and stored water"
    UNITS = MappingProxyType({"time": "s", "pressure_head": "m", "water_content": "1", "saturation": "1",
                              "darcy_flux": "m/s", "outward_flow_rate": "m^3/s", "cumulative_inflow": "m^3",
                              "stored_water": "m^3", "mass_balance_residual": "1", "mass_balance_step_residual": "1",
                              "max_flux_tag_head": "m", "infiltration_head": "m", "front_resolution": "1",
                              "front_conductivity_ratio": "1"})


@dataclass(frozen=True)
class SteadyRichards3DResult(ResultSurface):
    """A steady 3D variably saturated flow, in totals. Arrays are read-only.

    The fields of Richards3DResult without the time axis (no inflows, balances or substeps), with balance_residual =
    (sum of the tag rates) / (sum of their absolute values) and iterations, the Newton iterations of all
    continuation steps and seepage passes; stored_water a float (m^3); infiltration_head a float per tag."""
    pressure_head: np.ndarray
    water_content: np.ndarray
    saturation: np.ndarray
    darcy_flux: np.ndarray
    outward_flow_rate: Mapping
    stored_water: float
    balance_residual: float
    iterations: int
    seepage_passes: int
    seepage_active: Mapping
    seepage_nodes: Mapping
    max_flux_tag_head: Mapping
    infiltration_head: Mapping
    front_resolution: float
    front_conductivity_ratio: float
    warnings: tuple

    coordinate_system = "cartesian"
    BASIS = "3d"
    PER_DEPTH_KIND = "flow rates and stored water"
    UNITS = MappingProxyType({"pressure_head": "m", "water_content": "1", "saturation": "1", "darcy_flux": "m/s",
                              "outward_flow_rate": "m^3/s", "stored_water": "m^3", "balance_residual": "1",
                              "max_flux_tag_head": "m", "infiltration_head": "m", "front_resolution": "1",
                              "front_conductivity_ratio": "1"})


# -- inputs ------------------------------------------------------------------------------------------------------

def _mapping(value, name):
    if value is None:
        return {}
    if not isinstance(value, Mapping):
        raise ValueError(f"{name} must map tags of mesh.tagged_faces to values")
    for key in value:
        if not isinstance(key, str):
            raise ValueError(f"{name} keys must be tags of mesh.tagged_faces (str)")
    return dict(value)


def _tags(value, name):
    if isinstance(value, str):
        value = (value,)
    if isinstance(value, Mapping) or not isinstance(value, (list, tuple, set, frozenset)):
        raise ValueError(f"{name} must be a sequence of tags of mesh.tagged_faces")
    out = list(dict.fromkeys(value))
    for key in out:
        if not isinstance(key, str):
            raise ValueError(f"{name} entries must be tags of mesh.tagged_faces (str)")
    return out


def _gravity(value):
    refuse_text("gravity_direction", value)
    pc.numpy_only(value, "gravity_direction", _MODULE)
    g = np.asarray(value)
    if g.dtype.kind not in "iuf" or g.shape != (3,) or not np.all(np.isfinite(g)):
        raise ValueError("gravity_direction must be a finite (3,) vector")
    g = g.astype(float)
    norm = math.sqrt(float(g @ g))
    if norm != 0 and abs(norm - 1.0) > 1e-12:
        raise ValueError("gravity_direction must have unit length (to 1e-12), or be (0, 0, 0) for no gravity")
    return g


def _mesh(mesh):
    if isinstance(mesh, Mesh):
        raise ValueError("mesh is a 2D galerkin.mesh.Mesh: galerkin.richards3d takes a galerkin.Mesh3D of linear "
                         "tetrahedra; solve a 2D mesh with galerkin.richards (solve_richards, solve_steady_richards)")
    try:
        from .quadratic_mesh3d import QuadraticMesh3D
    except ImportError:                                  # pragma: no cover
        QuadraticMesh3D = ()
    if QuadraticMesh3D and isinstance(mesh, QuadraticMesh3D):
        raise ValueError("element_order: galerkin.richards3d is P1 only; a QuadraticMesh3D is a P2 mesh (row-sum "
                         "lumping of P2 tetrahedra gives negative vertex masses); pass its linear Mesh3D")
    if not isinstance(mesh, Mesh3D):
        raise ValueError("mesh must be a galerkin.Mesh3D (box_mesh, from_mesher or read_msh)")
    if not len(mesh.tets) or mesh.tets.min() < 0 or mesh.tets.max() >= mesh.num_nodes \
            or np.unique(mesh.tets).size != mesh.num_nodes:
        raise ValueError("mesh must hold tetrahedra, and every node must belong to one")
    volumes = mesh.volumes()
    if not np.all(np.isfinite(volumes) & (volumes > 0)):
        raise ValueError("mesh tetrahedra must have finite positive volumes")
    return mesh


def _region_ids(mesh):
    regions, names = mesh.regions, mesh.region_names
    if regions is None or names is None:
        raise ValueError("a per-region soil needs mesh.regions and mesh.region_names")
    return np.asarray(regions, dtype=int), list(names)


def _soils(mesh, soil):
    """(list of soils, (T,) index of each tetrahedron's soil)."""
    if isinstance(soil, Mapping):
        regions, names = _region_ids(mesh)
        unknown = [k for k in soil if k not in names]
        missing = [n for n in names if n not in soil]
        if unknown or missing:
            raise ValueError(f"soil regions must match mesh.region_names exactly; missing {missing}, unknown {unknown}")
        table = [soil[n] for n in names]
        for n, s in zip(names, table):
            if not isinstance(s, _r2.SOILS):
                raise TypeError(f"soil in region {n!r} must be a VanGenuchtenMualem or ExponentialGardner")
        unique = list(dict.fromkeys(table))
        index = np.array([unique.index(s) for s in table])[regions]
        return unique, index
    if not isinstance(soil, _r2.SOILS):
        raise TypeError("soil must be a VanGenuchtenMualem or ExponentialGardner, or {region name: one of them}")
    return [soil], np.zeros(len(mesh.tets), dtype=int)


def _per_tet(mesh, value, name):
    """(T,) float >= 0 from a scalar or an exact {region name: scalar} table."""
    def check(v, where):
        v = finite_scalar(v, f"{name}{where}")
        if v < 0:
            raise ValueError(f"{name}{where} must be >= 0.0")
        return v
    if not isinstance(value, Mapping):
        return np.full(len(mesh.tets), check(value, ""))
    regions, names = _region_ids(mesh)
    unknown = [k for k in value if k not in names]
    missing = [n for n in names if n not in value]
    if unknown or missing:
        raise ValueError(f"{name} regions must match mesh.region_names exactly; missing {missing}, unknown {unknown}")
    return np.array([check(value[n], f" in region {n!r}") for n in names])[regions]


def _not_offered(element_order, time_integration, atmospheric_boundary, water_level_elevation):
    if element_order is not None and (isinstance(element_order, (bool, np.bool_)) or element_order != 1):
        raise ValueError("element_order: galerkin.richards3d is P1 only (row-sum lumping of P2 tetrahedra gives "
                         "negative vertex masses, and the monotonicity of the lumped scheme is a P1 property)")
    if time_integration is not None:
        raise ValueError("time_integration: galerkin.richards3d takes backward Euler only (steps are halved on "
                         "failure and seepage switches per step); do not pass time_integration")
    if atmospheric_boundary is not None:
        raise ValueError("atmospheric_boundary: galerkin.richards3d does not offer the atmospheric boundary yet (it "
                         "has its own registration, after this engine); give atmospheric_boundary=None, and use an "
                         "inward_volumetric_flux, or galerkin.richards in 2D")
    if water_level_elevation is not None:
        raise ValueError("water_level_elevation: galerkin.richards3d does not offer the water level yet (it has its "
                         "own registration, after this engine); give water_level_elevation=None, and hold the pool "
                         "with prescribed_pressure_head (h = z_w - z) beside a seepage_face")


def _face_keys(faces):
    return {tuple(sorted(f)) for f in np.asarray(faces, dtype=int).reshape(-1, 3).tolist()}


def _refuse_shared_faces(faces_of, name, tags, others=()):
    """ValueError when two of ``tags`` (data of ``name``) hold one face, or one of them a face of an ``others`` tag."""
    held = {}
    for tag in tags:
        for key in sorted(_face_keys(faces_of(tag))):
            first = held.setdefault(key, tag)
            if first != tag:
                count = len(_face_keys(faces_of(first)) & _face_keys(faces_of(tag)))
                raise ValueError(f"{name}: tags {first!r} and {tag!r} share {count} mesh face{'s' * (count > 1)}, such "
                                 f"as the one of nodes {key}; it would be applied twice there. Give each face one entry")
    for other_name, other_tags in others:
        for other in other_tags:
            if other in tags:
                continue
            shared = sorted(_face_keys(faces_of(other)) & held.keys())
            if shared:
                raise ValueError(f"{name} tag {held[shared[0]]!r} and {other_name} tag {other!r} share {len(shared)} "
                                 f"mesh face{'s' * (len(shared) > 1)}, such as the one of nodes {shared[0]}. Give each "
                                 "face one condition")


def _refuse_dropped_faces(faces_of, name, tags, other_name, others):
    """ValueError when data of ``name`` lie on a face where ``other_name`` prescribes the head: no effect there."""
    others = {other: _face_keys(faces_of(other)) for other in others}
    for tag in tags:
        own = _face_keys(faces_of(tag))
        for other, faces in others.items():
            shared = sorted(own & faces)
            if shared:
                raise ValueError(f"{name} tag {tag!r} and {other_name} tag {other!r} share {len(shared)} mesh "
                                 f"face{'s' * (len(shared) > 1)}, such as the one of nodes {shared[0]}; the {name} "
                                 "would have no effect there. Give each face one condition")


class _Faces:
    """The faces of each tag of ``mesh.tagged_faces`` that a condition uses: exterior, with outward unit normals."""

    def __init__(self, mesh):
        self.mesh = mesh
        self.nodes = np.asarray(mesh.nodes, dtype=float)
        self.tets = np.asarray(mesh.tets, dtype=int)
        self.cache = {}

    def faces(self, tag, name):
        if tag not in self.mesh.tagged_faces:
            raise ValueError(f"{name} tag {tag!r} is not a tag of mesh.tagged_faces (it has "
                             f"{sorted(self.mesh.tagged_faces)})")
        faces = np.asarray(self.mesh.tagged_faces[tag], dtype=int).reshape(-1, 3)
        if not len(faces):
            raise ValueError(f"{name} tag {tag!r} holds no face")
        return faces

    def geometry(self, tag, name):
        """((F, 3) faces, (F,) areas, (F, 3) outward unit normals, (F,) owner tetrahedra, (F, 3) local indices)."""
        if tag in self.cache:
            return self.cache[tag]
        faces = self.faces(tag, name)
        slots, count = face_owners(self.tets, len(self.nodes), faces)
        if np.any(count != 1):
            bad = faces[np.argmax(count != 1)].tolist()
            raise ValueError(f"{name} tag {tag!r} holds a face {bad} that is not exterior")
        owner = slots[:, 0] // 4
        opposite = self.tets[owner, slots[:, 0] % 4]
        p = self.nodes[faces]
        cross = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
        twice = np.linalg.norm(cross, axis=1)
        normal = cross / twice[:, None]
        inward = np.einsum("fd,fd->f", self.nodes[opposite] - p[:, 0], normal) > 0
        normal[inward] *= -1.0                            # away from the tetrahedron's fourth vertex
        local = np.stack([np.argmax(self.tets[owner] == faces[:, k:k + 1], axis=1) for k in range(3)], axis=1)
        out = (faces, 0.5 * twice, normal, owner, local)
        self.cache[tag] = out
        return out

    def rule(self, tag, name):
        """(F, 7, 3) points, (F, 7) weights times area, (F, 3) normals, (F, 3) nodes: the degree-5 face rule."""
        faces, area, normal, _owner, _local = self.geometry(tag, name)
        points = np.einsum("gk,fkd->fgd", _FACE_POINTS, self.nodes[faces])
        return points, area[:, None] * _FACE_WEIGHTS[None, :], normal, faces


# -- the discrete problem ----------------------------------------------------------------------------------------

def _tet_gradients(nodes, tets):
    """((T, 4, 3) gradients of the barycentric coordinates, (T,) volumes)."""
    p = nodes[tets]
    J = np.stack([p[:, 1] - p[:, 0], p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]], axis=1)      # rows: edges from vertex 0
    vol = np.linalg.det(J) / 6.0
    g123 = np.transpose(np.linalg.inv(J), (0, 2, 1))
    return np.concatenate([-g123.sum(axis=1, keepdims=True), g123], axis=1), vol


class _Problem:
    """Geometry, soils and boundary data of one Mesh3D; the residual and its matrices. It offers the interface that
    galerkin.richards' nonlinear iteration reads (flux_load, residual, rates, the seepage node sets) with empty
    atmospheric and water-level sets."""

    def __init__(self, mesh, soil, gravity, prescribed, flux, drainage, seepage, storage, mass, transient):
        self.mesh = mesh
        self.nodes = np.asarray(mesh.nodes, dtype=float)
        self.tets = np.asarray(mesh.tets, dtype=int)
        self.tris = self.tets                     # the element table under the 2D engine's name (its shared hints)
        N, T = len(self.nodes), len(self.tets)
        self.N, self.M = N, T
        self.soils, self.soil_index = _soils(mesh, soil)
        self.groups = [np.nonzero(self.soil_index == k)[0] for k in range(len(self.soils))]
        # the 2D engine's near-saturation map of Newton's step, by its rule on the tetrahedra (registered before the code)
        self.kink = _r2.near_saturation_map(self.soils, self.groups, self.tets, N)
        self.g = gravity
        self.grad, self.vol = _tet_gradients(self.nodes, self.tets)                  # (T, 4, 3), (T,)
        self.stiff = self.vol[:, None, None] * np.einsum("tid,tjd->tij", self.grad, self.grad)
        self.gload = self.vol[:, None] * np.einsum("tid,d->ti", self.grad, gravity)
        self.mass_kind = mass
        self.cons = (self.vol[:, None, None] / 20.0) * (np.ones((4, 4)) + np.eye(4))
        self.ss = storage
        self.rows = np.repeat(self.tets, 4, axis=1).ravel()
        self.cols = np.tile(self.tets, (1, 4)).ravel()
        faces = _Faces(mesh)
        kinds = {}
        for kind, tags in (("prescribed_pressure_head", list(prescribed)), ("inward_volumetric_flux", list(flux)),
                           ("free_drainage", drainage), ("seepage_face", seepage)):
            for tag in tags:
                if tag in kinds:
                    raise ValueError(f"tag {tag!r} is under both {kinds[tag]} and {kind}; a tag takes one kind")
                kinds[tag] = kind
                faces.faces(tag, kind)
        faces_of = lambda tag: faces.faces(tag, kinds[tag])          # noqa: E731
        heads, fluxes, drains, seeps = tuple(prescribed), tuple(flux), tuple(drainage), tuple(seepage)
        _refuse_shared_faces(faces_of, "inward_volumetric_flux", fluxes, [("free_drainage", drains),
                                                                          ("seepage_face", seeps)])
        _refuse_dropped_faces(faces_of, "inward_volumetric_flux", fluxes, "prescribed_pressure_head", heads)
        _refuse_shared_faces(faces_of, "free_drainage", drains, [("seepage_face", seeps),
                                                                 ("prescribed_pressure_head", heads)])
        _refuse_shared_faces(faces_of, "seepage_face", seeps, [("prescribed_pressure_head", heads)])
        for tag in list(drainage) + list(seepage) + list(flux):
            faces.geometry(tag, kinds[tag])                         # exterior faces only
        self.head_rows = pc.Rows()
        for tag, value in prescribed.items():
            fn = _r2.sampler(value, "prescribed_pressure_head", "value", transient)
            for node in np.unique(faces.faces(tag, "prescribed_pressure_head")).tolist():
                self.head_rows.put(node, fn, self.nodes[node], f"tag {tag!r}", tag)
        self.fixed_heads = np.array(sorted(self.head_rows.entries), dtype=int)
        self.fluxes = {}
        for tag, value in flux.items():
            fn = _r2.flux_mean(value, transient)
            points, weights, normals, dofs = faces.rule(tag, "inward_volumetric_flux")
            self.fluxes[tag] = (fn, points, weights, normals, dofs, _FACE_POINTS, np.unique(dofs))
        self.drainage = {}
        for tag in drainage:
            fc, area, normals, owner, local = faces.geometry(tag, "free_drainage")
            gn = normals @ gravity
            if np.any(gn < _DRAINAGE_FACING_UP):
                raise ValueError(f"free_drainage tag {tag!r} has a face facing against gravity (g_hat . n < 0): "
                                 "free drainage there would be an inflow")
            self.drainage[tag] = (fc, gn * area, owner, local)
        self.seepage_tags = list(seepage)
        self.seepage_nodes = {}
        seep_tags_of = {}
        for tag in seepage:
            nodes = [n for n in np.unique(faces.faces(tag, "seepage_face")).tolist() if n not in self.head_rows.entries]
            self.seepage_nodes[tag] = np.array(nodes, dtype=int)
            for n in nodes:
                seep_tags_of.setdefault(n, []).append(tag)
        self.seep = np.array(sorted(seep_tags_of), dtype=int)
        self.seep_tags_of = seep_tags_of
        # the 2D engine's atmospheric and water-level sets, empty: its iteration reads them
        self.atmospheric, self.levels, self.level_nodes = {}, {}, {}
        self.atm = np.zeros(0, dtype=int)
        self.hcrit = self.hpond = np.zeros(0)
        self.tags = list(kinds)
        self.flat = self.tets.ravel()
        rows, cols = [self.rows], [self.cols]
        for fc, *_ in self.drainage.values():
            for a in range(3):
                for b in range(3):
                    rows.append(fc[:, a])
                    cols.append(fc[:, b])
        keys = np.concatenate(cols).astype(np.int64) * N + np.concatenate(rows)
        unique, self.pattern = np.unique(keys, return_inverse=True)
        self.pattern = self.pattern.reshape(-1)
        self.pattern_col, self.pattern_row = unique // N, unique % N
        self.indptr = np.concatenate([[0], np.cumsum(np.bincount(self.pattern_col, minlength=N))])
        self.diagonal = np.searchsorted(unique, np.arange(N, dtype=np.int64) * N + np.arange(N))

    def scatter(self, local):
        return np.bincount(self.flat, weights=np.asarray(local).ravel(), minlength=self.N)

    def matrix(self, values, fixed):
        """The CSC matrix of the pattern's summed values, with the rows and columns of ``fixed`` made identity."""
        data = np.bincount(self.pattern, weights=values, minlength=len(self.pattern_row))
        if np.any(fixed):
            data[fixed[self.pattern_row] | fixed[self.pattern_col]] = 0.0
            data[self.diagonal[fixed]] = 1.0
        return sp.csc_matrix((data, self.pattern_row, self.indptr), shape=(self.N, self.N))

    def local(self, h, need_derivatives=True):
        """(W, C, K, dK), each (T, 4): the tetrahedron's own soil at its four nodes."""
        H = h[self.tets]
        W = np.empty_like(H)
        C = np.empty_like(H)
        K = np.empty_like(H)
        dK = np.empty_like(H)
        for soil, idx in zip(self.soils, self.groups):
            x = H[idx]
            W[idx] = _r2.theta(soil, x)
            K[idx], dK[idx] = _r2.k_and_derivative(soil, x)
            if need_derivatives:
                C[idx] = _r2.capacity(soil, x)
        if self.ss is not None:
            sat = H > 0
            W += self.ss[:, None] * np.maximum(H, 0.0)
            if need_derivatives:
                C += np.where(sat, self.ss[:, None], 0.0)
        return W, C, K, dK

    def saturated_everywhere(self, h):
        H = h[self.tets]
        for soil, idx in zip(self.soils, self.groups):
            head = getattr(soil, "air_entry_head", None)
            if np.any(H[idx] < (0.0 if head is None else head)):
                return False
        return True

    def stored(self, h=None, W=None):
        W = self.local(h, need_derivatives=False)[0] if W is None else W
        return float(np.sum(self.vol[:, None] / 4.0 * W))

    def storage_terms(self, W, W_old, dt):
        diff = W - W_old
        if self.mass_kind == "lumped":
            local = self.vol[:, None] / 4.0 * diff
        else:
            local = np.einsum("tij,tj->ti", self.cons, diff)
        return self.scatter(local) / dt

    def flux_load(self, t):
        """(N,) load, {tag: inflow rate m^3/s} and None (no atmospheric tag) of the step ``t`` = (t0, t1), or of the
        steady problem (None). Each tag's (F,) face inflows are kept in ``face_inflow``."""
        load = np.zeros(self.N)
        given = {}
        self.face_inflow = {}
        for tag, (fn, points, weights, normals, dofs, shapes, _) in self.fluxes.items():
            F, G = weights.shape
            q = fn(points.reshape(-1, 3), np.repeat(normals, G, axis=0), t).reshape(F, G)
            np.add.at(load, dofs, np.einsum("fg,fg,gi->fi", q, weights, shapes))
            given[tag] = float(np.sum(q * weights))
            self.face_inflow[tag] = np.sum(q * weights, axis=1)
        return load, given, None

    def node_state(self, h, t, previous=None):
        """The seepage activity of a step (or of the steady solve): from ``previous``, or initially h >= 0."""
        active = (h[self.seep] >= 0) if previous is None else previous["active"].copy()
        return {"held": {}, "held_tags": {}, "seep_free": np.ones(len(self.seep), dtype=bool),
                "atm_free": np.zeros(0, dtype=bool), "active": active, "state": np.zeros(0, dtype=np.int8),
                "dry": np.zeros(0, dtype=bool), "atm_b": None}

    def infiltration_heads(self, h):
        out = {}
        for tag, (_fn, _points, _weights, normals, dofs, _shapes, _nodes) in self.fluxes.items():
            up = -(normals @ self.g) > 0
            wet = up & (self.face_inflow[tag] > 0)
            if np.any(wet):
                out[tag] = float(np.max(h[np.unique(dofs[wet])]))
        return out

    def refuse_evaporation(self, h, t1):
        for tag, (_fn, _points, _weights, _normals, dofs, _shapes, _nodes) in self.fluxes.items():
            out = self.face_inflow[tag] < 0
            if not np.any(out):
                continue
            lowest = float(np.min(h[np.unique(dofs[out])]))
            if lowest < EVAPORATION_HEAD_LIMIT:
                error = RichardsConvergenceError(
                    f"solve_richards_3d: at t = {float(t1)!r} s the outward flux of inward_volumetric_flux tag {tag!r} "
                    f"drives the pressure head on its faces to {lowest:.4g} m, below {EVAPORATION_HEAD_LIMIT:g} m: the "
                    "soil cannot supply that evaporation, and a forced flux has no limit; lower the outward flux "
                    "(galerkin.richards3d does not offer the switching atmospheric boundary yet)")
                error.evaporation_tag = tag
                raise error

    def drainage_terms(self, K, dK, h):
        """(N,) outward drainage K(h) g_hat . n with the nodal K interpolant, {tag: rate}, its Jacobian values."""
        out = np.zeros(self.N)
        rates = {}
        vals = []
        for tag, (fc, ga, owner, local) in self.drainage.items():
            k = K[owner[:, None], local]                      # (F, 3) the owner's soil at the face nodes
            d = dK[owner[:, None], local]
            w = ga[:, None] / 12.0
            r = w * (k + k.sum(axis=1, keepdims=True))        # area/12 (2 K_i + K_j + K_k)
            for a in range(3):
                out += np.bincount(fc[:, a], weights=r[:, a], minlength=self.N)
            rates[tag] = float(np.sum(r))
            for a in range(3):
                for b in range(3):
                    vals.append(w[:, 0] * (2.0 if a == b else 1.0) * d[:, b])
        return out, rates, (np.concatenate(vals) if vals else None)

    def absolute(self, h, W, Ke, dt):
        conduction = self.scatter(np.abs(Ke)[:, None] * np.einsum("tij,tj->ti", np.abs(self.stiff),
                                                                    np.abs(h[self.tets])))
        gravity = np.abs(self.scatter(Ke[:, None] * self.gload))
        if dt is None:
            return conduction + gravity
        return dt * (conduction + gravity) + self.scatter(self.vol[:, None] / 4.0 * np.abs(W))

    def residual(self, h, W_old, dt, load, newton=False, fixed=None):
        """(R, storage rate, drainage rates, W, matrix, absolute), as galerkin.richards' _Problem.residual."""
        W, C, K, dK = self.local(h)
        Ke = K.mean(axis=1)
        e = np.einsum("tij,tj->ti", self.stiff, h[self.tets]) - self.gload
        R = self.scatter(Ke[:, None] * e)
        drain, drain_rates, drain_jac = self.drainage_terms(K, dK, h) if self.drainage else (0.0, {}, None)
        R = R + drain - load
        if dt is not None:
            store = self.storage_terms(W, W_old, dt)
            R = R + store
        else:
            store = None
        if fixed is None:
            return R, store, drain_rates, W, None, None
        local = Ke[:, None, None] * self.stiff
        if newton:
            local = local + e[:, :, None] * (dK[:, None, :] / 4.0)
        if dt is not None:
            if self.mass_kind == "lumped":
                diag = (self.vol[:, None] / 4.0) * C / dt
                local = local + diag[:, :, None] * np.eye(4)[None]
            else:
                local = local + self.cons * (C[:, None, :] / dt)
        v = local.ravel() if drain_jac is None else np.concatenate([local.ravel(), drain_jac])
        return R, store, drain_rates, W, self.matrix(v, fixed), self.absolute(h, W, Ke, dt)

    def rates(self, R, st, given, drain_rates):
        """({tag: outward flow rate m^3/s}, {}, {}): a held row's reaction shared equally among the tags that
        prescribe it (the porous_flow rule)."""
        out = {tag: 0.0 for tag in self.tags}
        for tag, value in pc.share(R, self.head_rows).items():
            out[tag] = -value
        for n in self.seep[st["active"]]:
            tags = self.seep_tags_of[int(n)]
            for tag in tags:
                out[tag] -= R[n] / len(tags)
        for tag, value in given.items():
            out[tag] = -value
        for tag, value in drain_rates.items():
            out[tag] = value
        return out, {}, {}


# -- hints -------------------------------------------------------------------------------------------------------

def _drainage_guess(problem):
    """(guess, q_mean) of the steady default where only free drainage sets the level, or (None, None): the 2D
    engine's rule with its amendment 1 and its review (E1), the projected length replaced by D = sum (g_hat . n) area
    over the free-drainage faces: an inflow above the drains' capacity sum Ks (g_hat . n) area (the soil of each
    face's tetrahedron) is refused before Newton."""
    if not problem.drainage or len(problem.fixed_heads) or problem.seepage_tags:
        return None, None
    drained = sum(float(np.sum(item[1])) for item in problem.drainage.values())
    if not drained > 0:
        return None, None
    _, given, _ = problem.flux_load(None)
    inflow = sum(given[tag] for tag in problem.fluxes)
    if not inflow > 0:
        return None, None
    mean = inflow / drained
    # the most the drains can take: sum over their faces of Ks (g_hat . n) area with the soil of the face's
    # tetrahedron (the 2D rule after its review, E1: the soil at the drain limits the outlet)
    ks = np.array([s.saturated_hydraulic_conductivity for s in problem.soils])
    capacity = sum(float(np.sum(ks[problem.soil_index[item[2]]] * item[1])) for item in problem.drainage.values())
    if inflow > capacity:
        raise RichardsConvergenceError(
            f"solve_steady_richards_3d: no steady state exists: more water enters ({inflow:.4g} m^3/s) than the "
            f"free-drainage faces can let out by gravity ({capacity:.4g} m^3/s, the sum over them of the "
            "saturated_hydraulic_conductivity of the soil at the face times its projected area): free drainage takes "
            "at most Ks per unit of projected area and the body has no other outlet; no start, air_entry_head or "
            "transient run changes that; add a seepage_face or a prescribed_pressure_head, or let less water in")
    guess = np.full(problem.N, np.inf)
    for soil, idx in zip(problem.soils, problem.groups):
        k = min(mean, DRAINAGE_GUESS_CAP * soil.saturated_hydraulic_conductivity)
        nodes = np.unique(problem.tets[idx])
        guess[nodes] = np.minimum(guess[nodes], _r2.head_of_conductivity(soil, k))
    guess[~np.isfinite(guess)] = 0.0
    return guess, mean


def _drainage_saturation_hint(problem, guess):
    if guess is None:
        return ""
    found = []
    for soil, idx in zip(problem.soils, problem.groups):
        if not (isinstance(soil, VanGenuchtenMualem) and soil.air_entry_head is None
                and soil.van_genuchten_exponent < 2):
            continue
        head = float(np.max(guess[np.unique(problem.tets[idx])]))
        if head > -AIR_ENTRY_NEAR_SATURATION:
            found.append((soil.van_genuchten_exponent, head))
    if not found:
        return ""
    n, head = min(found)
    return (f"; under free drainage alone the steady state lies within {AIR_ENTRY_NEAR_SATURATION:g} m of saturation "
            f"in a soil with van_genuchten_exponent {n:g} < 2 (its unit-gradient head is {head:.3g} m), where K has an "
            "unbounded slope and Newton may find no steady solution from any guess: give the soil an air_entry_head "
            "(for example -0.02 m), or run solve_richards_3d from a drier state until the heads stop changing")


def _warnings(problem, infiltration, head_tol):
    out = []
    threshold = PONDING_FACTOR * head_tol
    for tag in problem.fluxes:
        heads = np.atleast_1d(np.asarray(infiltration[tag], dtype=float))
        above = np.nonzero(np.nan_to_num(heads, nan=-np.inf) > threshold)[0]
        if len(above):
            out.append(f"infiltration on inward_volumetric_flux tag {tag!r}: the pressure head on its upward-facing "
                       f"faces reaches {float(np.nanmax(heads[above])):.4g} m (above {threshold:g} m) while water is "
                       "forced in; ponding is not modelled, so the flux is still forced in and the head there is not "
                       "physical (it is not a ponding depth); the water that could not have entered is not estimated")
    if problem.N > LARGE_MESH_NODES:
        out.append(f"the mesh has {problem.N} nodes, above {LARGE_MESH_NODES}: every Newton iteration factors the "
                   f"Jacobian by a direct sparse LU (scipy splu), about {LARGE_MESH_SECONDS:g} s per iteration at 35937 "
                   "nodes on one thread and growing faster than the node count; no iterative solver is offered")
    return tuple(out)


def _fields(problem, h):
    """water_content, saturation (volume-weighted over the soils at a node), the Darcy flux and the two front
    measures over the tetrahedra (reported only)."""
    p = problem
    H = h[p.tets]
    theta = np.empty_like(H)
    sat = np.empty_like(H)
    K = np.empty_like(H)
    span = np.empty(len(H))
    for soil, idx in zip(p.soils, p.groups):
        theta[idx] = _r2.theta(soil, H[idx])
        sat[idx] = theta[idx] / soil.saturated_water_content
        K[idx] = _r2.k_and_derivative(soil, H[idx])[0]
        span[idx] = soil.saturated_water_content - soil.residual_water_content
    weight = p.scatter(np.repeat(p.vol[:, None], 4, axis=1))
    weight = np.where(weight > 0, weight, 1.0)
    wc = p.scatter(p.vol[:, None] * theta)
    sa = p.scatter(p.vol[:, None] * sat)
    grad = np.einsum("tid,ti->td", p.grad, H)
    flux = -K.mean(axis=1)[:, None] * (grad - p.g[None, :])
    front = float(np.max((theta.max(axis=1) - theta.min(axis=1)) / span))
    ratio = float(np.max(K.max(axis=1) / np.maximum(K.min(axis=1), np.finfo(float).tiny)))
    return wc / weight, sa / weight, flux, front, ratio


def _common(mesh, soil, gravity_direction, prescribed_pressure_head, inward_volumetric_flux, free_drainage,
            seepage_face, specific_storage, mass, transient):
    mesh = _mesh(mesh)
    g = _gravity(gravity_direction)
    prescribed = _mapping(prescribed_pressure_head, "prescribed_pressure_head")
    flux = _mapping(inward_volumetric_flux, "inward_volumetric_flux")
    drainage = _tags(free_drainage, "free_drainage")
    seepage = _tags(seepage_face, "seepage_face")
    storage = None
    if specific_storage is not None:
        pc.numpy_only(specific_storage, "specific_storage", _MODULE)
        storage = _per_tet(mesh, specific_storage, "specific_storage")
        if not np.any(storage > 0):
            storage = None
    mass = _r2.choice(mass, "mass", ("lumped", "consistent"))
    return _Problem(mesh, soil, g, prescribed, flux, drainage, seepage, storage, mass, transient)


# -- transient ---------------------------------------------------------------------------------------------------

def solve_richards_3d(mesh, *, soil, gravity_direction, time, initial_pressure_head, prescribed_pressure_head=None,
                      inward_volumetric_flux=None, free_drainage=(), seepage_face=(), specific_storage=None,
                      mass="lumped", nonlinear_solver="newton", head_tolerance=None, residual_tolerance=1e-10,
                      iteration_limit=100, step_halvings=8, seepage_passes=20, element_order=None,
                      time_integration=None, atmospheric_boundary=None, water_level_elevation=None):
    """Solve dW(h)/dt - div(K(h)(grad h - g_hat)) = 0 on a Mesh3D by backward Euler on ``time``; returns a
    Richards3DResult.

    The arguments of galerkin.richards.solve_richards, in 3D: mesh a galerkin.Mesh3D of linear tetrahedra in metres
    (box_mesh, from_mesher, read_msh) whose ``tagged_faces`` name the boundary; soil tables match
    ``mesh.region_names``; gravity_direction a (3,) unit vector (to 1e-12), or (0, 0, 0); callbacks receive (Q, 3)
    points and outward unit normals. inward_volumetric_flux is integrated on each face by a 7-point rule exact for
    degree 5, and each step takes its mean over the step (exact through integral, else 3-point Gauss-Legendre);
    free_drainage tags give the outflow K(h) g_hat . n with the nodal K interpolant (a face with g_hat . n < -1e-12
    is refused); seepage_face nodes are held at h = 0 while they seep. The stopping rule, the step halving, the
    seepage passes, Newton with backtracking and modified Picard are those of galerkin.richards, with the volumes for
    the areas. Rates are totals (m^3/s). atmospheric_boundary and water_level_elevation are not offered yet and must
    be None; element_order and time_integration are refused (P1, backward Euler).
    """
    _r2.refuse_text_all(soil=soil, gravity_direction=gravity_direction, time=time,
                         initial_pressure_head=initial_pressure_head, prescribed_pressure_head=prescribed_pressure_head,
                         inward_volumetric_flux=inward_volumetric_flux, specific_storage=specific_storage,
                         head_tolerance=head_tolerance, residual_tolerance=residual_tolerance,
                         atmospheric_boundary=atmospheric_boundary, water_level_elevation=water_level_elevation)
    for name, value in (("time", time), ("initial_pressure_head", initial_pressure_head),
                        ("prescribed_pressure_head", prescribed_pressure_head),
                        ("inward_volumetric_flux", inward_volumetric_flux)):
        pc.numpy_only(value, name, _MODULE)
    _not_offered(element_order, time_integration, atmospheric_boundary, water_level_elevation)
    problem = _common(mesh, soil, gravity_direction, prescribed_pressure_head, inward_volumetric_flux,
                      free_drainage, seepage_face, specific_storage, mass, True)
    solver = _r2.choice(nonlinear_solver, "nonlinear_solver", ("picard", "newton"))
    head_tol = _r2.positive(head_tolerance, "head_tolerance", _r2.HEAD_TOLERANCE)
    res_tol = _r2.positive(residual_tolerance, "residual_tolerance", None)
    limit = _r2.count(iteration_limit, "iteration_limit", 1)
    halvings = _r2.count(step_halvings, "step_halvings", 0)
    passes = _r2.count(seepage_passes, "seepage_passes", 1)
    times, _nominal = pc.time_grid(time, "backward_euler")
    h = _r2.initial_head(initial_pressure_head, problem.nodes)
    if (not len(problem.fixed_heads) and not len(problem.seep) and problem.ss is None
            and problem.saturated_everywhere(h)):
        raise ValueError("the soil starts saturated with specific_storage 0 and no prescribed_pressure_head or "
                         "seepage_face: the storage has no derivative and the head has no level")
    stepper = _r2.Stepper(problem, solver == "newton", head_tol, res_tol, limit, passes)
    first = problem.node_state(h, times[0])

    rescued = [False]                # a step of this run was solved by the mapped retry

    def advance(h, t0, t1, st, depth):
        dt = t1 - t0
        W_old = problem.local(h, need_derivatives=False)[0]
        start = problem.node_state(h, t1, st)
        try:
            heads = problem.head_rows.values(t1)
            if rescued[0]:
                # after a rescue the map first, then the step in h (registered: a run never rescued is unchanged)
                try:
                    out = stepper.solve(h, W_old, dt, (t0, t1), start, heads, mapped=True)
                except _r2.Failure:
                    out = stepper.solve(h, W_old, dt, (t0, t1), start, heads)
            else:
                try:
                    out = stepper.solve(h, W_old, dt, (t0, t1), start, heads)
                except _r2.Failure as first:
                    if depth < halvings or not (stepper.newton and problem.kink is not None):
                        raise
                    try:                 # at the last halving, once more with the near-saturation map before refusing
                        out = stepper.solve(h, W_old, dt, (t0, t1), start, heads, mapped=True)
                    except _r2.Failure:
                        raise first from None
                    rescued[0] = _MAP_FIRST_AFTER_RESCUE
        except _r2.Failure as why:
            if depth >= halvings:
                hint = ('; nonlinear_solver="newton" may converge where modified Picard does not (the solver is not '
                        "switched automatically)") if solver == "picard" else ""
                hint += (_r2.air_entry_hint(problem, getattr(why, "h", None), getattr(why, "update", None))
                         + _r2.closed_body_hint(problem, h, t0))
                raise RichardsConvergenceError(
                    f"solve_richards_3d: the step to t = {float(t1)!r} s failed after {depth} halvings: {why}{hint}"
                ) from why
            mid = t0 + 0.5 * dt
            a = advance(h, t0, mid, st, depth + 1)
            b = advance(a["h"], mid, t1, a["st"], depth + 1)
            weight = (mid - t0) / dt
            ponded = dict(a["ponded"])
            for k, v in b["ponded"].items():
                ponded[k] = max(v, ponded.get(k, v))
            return {"h": b["h"], "st": b["st"], "iterations": a["iterations"] + b["iterations"],
                    "substeps": a["substeps"] + b["substeps"], "passes": a["passes"] + b["passes"],
                    "rates": {k: weight * a["rates"][k] + (1 - weight) * b["rates"][k] for k in a["rates"]},
                    "ponded": ponded}
        h1, R, store, st1, its, npass, given, drain_rates = out
        problem.refuse_evaporation(h1, t1)
        rates = problem.rates(R, st1, given, drain_rates)[0]
        return {"h": h1, "st": st1, "iterations": its, "substeps": 1, "passes": npass, "rates": rates,
                "ponded": problem.infiltration_heads(h1)}

    heads, states, ponded = [h], [first], []
    tags = problem.tags
    rates = {tag: [0.0] for tag in tags}
    iterations, substeps, npasses = [0], [0], [0]
    stored = [problem.stored(h)]
    for step in range(1, len(times)):
        r = advance(heads[-1], times[step - 1], times[step], states[-1], 0)
        heads.append(r["h"])
        ponded.append(r["ponded"])
        states.append(r["st"])
        for tag in tags:
            rates[tag].append(r["rates"][tag])
        iterations.append(r["iterations"])
        substeps.append(r["substeps"])
        npasses.append(r["passes"])
        stored.append(problem.stored(r["h"]))
    dts = np.diff(times)
    defects, scales = [0.0], [0.0]
    for step in range(1, len(times)):
        dW = stored[step] - stored[step - 1]
        net_out = math.fsum(rates[tag][step] for tag in tags)
        defects.append(dW + dts[step - 1] * net_out)
        scales.append(abs(dW) + dts[step - 1] * sum(abs(rates[tag][step]) for tag in tags))
    floor = BALANCE_SCALE_FLOOR * max(abs(w) for w in stored)
    largest = max(max(scales[1:], default=0.0), floor)
    balance = [d / largest if largest > 0 else 0.0 for d in defects]
    step_balance = [0.0] + [d / max(s, floor) if max(s, floor) > 0 else 0.0 for d, s in zip(defects[1:], scales[1:])]
    pressure = np.array(heads)
    fields = [_fields(problem, x) for x in pressure]
    front = max((f[3] for f in fields[1:]), default=0.0)
    ratio = max((f[4] for f in fields[1:]), default=1.0)
    infiltration = {tag: _r2.frozen([np.nan] + [p.get(tag, np.nan) for p in ponded]) for tag in problem.fluxes}
    cumulative = {tag: np.concatenate([[0.0], np.cumsum(-dts * np.array(rates[tag][1:]))]) for tag in tags}
    seep_active = {}
    for tag, nodes in problem.seepage_nodes.items():
        pos = np.searchsorted(problem.seep, nodes)
        seep_active[tag] = _r2.frozen(np.array([st["active"][pos] for st in states],
                                                dtype=bool).reshape(len(times), len(nodes)))
    ponding = {tag: _r2.frozen(pressure[:, problem.fluxes[tag][6]].max(axis=1)) for tag in problem.fluxes}
    return Richards3DResult(
        time=_r2.frozen(times), pressure_head=_r2.frozen(pressure),
        water_content=_r2.frozen([f[0] for f in fields]), saturation=_r2.frozen([f[1] for f in fields]),
        darcy_flux=_r2.frozen([f[2] for f in fields]),
        outward_flow_rate=MappingProxyType({t: _r2.frozen(v) for t, v in rates.items()}),
        cumulative_inflow=MappingProxyType({t: _r2.frozen(v) for t, v in cumulative.items()}),
        stored_water=_r2.frozen(stored), mass_balance_residual=_r2.frozen(balance),
        mass_balance_step_residual=_r2.frozen(step_balance),
        iterations=_r2.frozen(np.array(iterations, dtype=int)), substeps=_r2.frozen(np.array(substeps, dtype=int)),
        seepage_passes=_r2.frozen(np.array(npasses, dtype=int)), seepage_active=MappingProxyType(seep_active),
        seepage_nodes=MappingProxyType({t: _r2.frozen(v) for t, v in problem.seepage_nodes.items()}),
        max_flux_tag_head=MappingProxyType(ponding), infiltration_head=MappingProxyType(infiltration),
        front_resolution=front, front_conductivity_ratio=ratio, warnings=_warnings(problem, infiltration, head_tol))


# -- steady ------------------------------------------------------------------------------------------------------

def solve_steady_richards_3d(mesh, *, soil, gravity_direction, prescribed_pressure_head=None,
                             inward_volumetric_flux=None, free_drainage=(), seepage_face=(),
                             initial_pressure_head=None, head_tolerance=None, residual_tolerance=1e-10,
                             iteration_limit=100, continuation_steps=4, seepage_passes=20, element_order=None,
                             atmospheric_boundary=None, water_level_elevation=None):
    """Solve -div(K(h)(grad h - g_hat)) = 0 on a Mesh3D by Newton with backtracking; returns a
    SteadyRichards3DResult.

    The boundary arguments of solve_richards_3d, with callbacks of the forms without t. The rules of
    galerkin.richards.solve_steady_richards: continuation_steps equal fractions of the inward fluxes and of
    (h_data - h_guess) at the prescribed heads, each solved by Newton from the last, the seepage switching within
    each; initial_pressure_head is the guess, None the mean of the prescribed heads, or, where only free drainage
    sets the level and water enters, the unit-gradient state (each node at the head where K is the net inflow over
    sum (g_hat . n) area of the free-drainage faces, at most DRAINAGE_GUESS_CAP Ks, the smallest where soils meet;
    more inflow than the drains let out, sum Ks (g_hat . n) area with each face's soil, is refused; where Newton fails
    from that start h = 0 is tried once before refusing), else 0. A steady solve needs a prescribed_pressure_head,
    seepage_face or free_drainage tag.
    """
    _r2.refuse_text_all(soil=soil, gravity_direction=gravity_direction,
                         prescribed_pressure_head=prescribed_pressure_head,
                         inward_volumetric_flux=inward_volumetric_flux, initial_pressure_head=initial_pressure_head,
                         head_tolerance=head_tolerance, residual_tolerance=residual_tolerance,
                         atmospheric_boundary=atmospheric_boundary, water_level_elevation=water_level_elevation)
    for name, value in (("initial_pressure_head", initial_pressure_head),
                        ("prescribed_pressure_head", prescribed_pressure_head),
                        ("inward_volumetric_flux", inward_volumetric_flux)):
        pc.numpy_only(value, name, _MODULE)
    _not_offered(element_order, None, atmospheric_boundary, water_level_elevation)
    problem = _common(mesh, soil, gravity_direction, prescribed_pressure_head, inward_volumetric_flux,
                      free_drainage, seepage_face, None, "lumped", False)
    if not len(problem.fixed_heads) and not problem.seepage_tags and not problem.drainage:
        raise ValueError("a steady solve needs a prescribed_pressure_head, seepage_face or free_drainage tag: "
                         "without one the head has no level")
    level_nodes = [problem.fixed_heads] + list(problem.seepage_nodes.values())
    level_nodes += [np.asarray(item[0]).ravel() for item in problem.drainage.values()]
    body_count = _r2.refuse_bodies_without_level(problem, np.concatenate(level_nodes), "solve_steady_richards_3d")
    head_tol = _r2.positive(head_tolerance, "head_tolerance", _r2.HEAD_TOLERANCE)
    res_tol = _r2.positive(residual_tolerance, "residual_tolerance", None)
    limit = _r2.count(iteration_limit, "iteration_limit", 1)
    steps = _r2.count(continuation_steps, "continuation_steps", 1)
    passes = _r2.count(seepage_passes, "seepage_passes", 1)
    data = problem.head_rows.values(None)
    drainage_guess = None
    if initial_pressure_head is None:
        values = list(data.values())
        drainage_guess, _mean = _drainage_guess(problem)
        if drainage_guess is not None:
            guess = drainage_guess.copy()
        else:
            guess = np.full(problem.N, float(np.mean(values)) if values else 0.0)
    else:
        guess = _r2.initial_head(initial_pressure_head, problem.nodes)
    stepper = _r2.Stepper(problem, True, head_tol, res_tol, limit, passes)
    fluxes = problem.fluxes

    def attempt(guess, mapped):
        """The continuation from ``guess``: (h, R, st, given, drain_rates, iterations, passes); the failure carries
        its continuation step as ``step``."""
        h = guess.copy()
        st = problem.node_state(h, None)
        total_its = total_passes = 0
        k = 0
        try:
            for k in range(1, steps + 1):
                s = k / steps
                problem.fluxes = {tag: (_r2.scaled(v[0], s),) + v[1:] for tag, v in fluxes.items()}
                heads = {row: guess[row] + s * (value - guess[row]) for row, value in data.items()}
                h, R, _, st, its, npass, given, drain_rates = stepper.solve(h, None, None, None, st, heads, mapped)
                total_its += its
                total_passes += npass
        except _r2.Failure as why:
            why.step = k
            raise
        finally:
            problem.fluxes = fluxes
        return h, R, st, given, drain_rates, total_its, total_passes

    # the free-drainage start first; where Newton fails from it, the old default (0) once before refusing (the 2D
    # rule after its review, E2)
    starts = [guess]
    if drainage_guess is not None:
        starts.append(np.full(problem.N, float(np.mean(values)) if values else 0.0))
    # from each start first with the near-saturation map, then without it, as in 2D; a refusal reports the attempts
    # without it
    failures, done = [], None
    for start in starts:
        for mapped in (True, False) if problem.kink is not None else (False,):
            try:
                done = attempt(start, mapped)
                break
            except _r2.Failure as why:
                if not mapped:
                    failures.append(why)
        if done is not None:
            h, R, st, given, drain_rates, total_its, total_passes = done
            break
    else:
        why = failures[0]
        air = _r2.air_entry_hint(problem, getattr(why, "h", None), getattr(why, "update", None))
        tried = ""
        if len(failures) > 1:
            tried = (f"; the starts tried were the unit-gradient state and h = 0 (from h = 0: no converged solution at "
                     f"continuation step {failures[1].step} of {steps}: {failures[1]}); another start may still "
                     "converge: give initial_pressure_head, for example -1 m")
        raise RichardsConvergenceError(
            f"solve_steady_richards_3d: no converged solution at continuation step {why.step} of {steps}: {why}{air}"
            f"{_r2.outward_flux_hint(problem)}{_drainage_saturation_hint(problem, drainage_guess)}{tried}"
            f"{_r2.bodies_hint(body_count, initial_pressure_head)}") from why
    rates = problem.rates(R, st, given, drain_rates)[0]
    terms = list(rates.values())
    absolute = sum(abs(v) for v in terms)
    wc, sat, flux, front, ratio = _fields(problem, h)
    infiltration = problem.infiltration_heads(h)
    infiltration = {tag: infiltration.get(tag, np.nan) for tag in fluxes}
    seep_active = {tag: _r2.frozen(st["active"][np.searchsorted(problem.seep, nodes)])
                   for tag, nodes in problem.seepage_nodes.items()}
    return SteadyRichards3DResult(
        pressure_head=_r2.frozen(h), water_content=_r2.frozen(wc), saturation=_r2.frozen(sat),
        darcy_flux=_r2.frozen(flux), outward_flow_rate=MappingProxyType(rates), stored_water=problem.stored(h),
        balance_residual=float(math.fsum(terms) / absolute) if absolute > 0 else 0.0, iterations=int(total_its),
        seepage_passes=int(total_passes), seepage_active=MappingProxyType(seep_active),
        seepage_nodes=MappingProxyType({t: _r2.frozen(v) for t, v in problem.seepage_nodes.items()}),
        max_flux_tag_head=MappingProxyType({tag: float(np.max(h[fluxes[tag][6]])) for tag in fluxes}),
        infiltration_head=MappingProxyType(infiltration), front_resolution=front, front_conductivity_ratio=ratio,
        warnings=_warnings(problem, infiltration, head_tol))
