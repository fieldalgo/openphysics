# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The coupled (u, p, T) system behind galerkin.buoyant_flow3d (package-private).

The flow of every face-connected fluid part is the Taylor-Hood system of galerkin.navier_stokes3d
(``_stokes3d_common.Setup`` and ``_navier_stokes3d_common.System``) on that part's sub-mesh; the temperature is P2
on the whole mesh with the terms, SUPG parameter and boundary conditions of galerkin.conjugate_heat3d (written
again here from its documented definitions: that module keeps them private). The buoyancy couples the two:
-rho beta (T - T_ref) g on the velocity rows, and u . grad T on the heat rows.

Velocity vectors are node-major per part (3 n2), the parts one after another; pressures per part; temperatures in
the numbering of QuadraticMesh3D(mesh) (vertices, then edge midpoints).
"""
from collections.abc import Mapping

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu

from . import _navier_stokes3d_common as ns_common
from ._buoyant_flow3d_krylov import block_solve
from ._rounding_floor import at_rounding, floor_excess, floored_ratio, rounding_multiple
from ._buoyant_flow_common import TOLERANCE
from . import _stokes3d_adapter as adapter
from . import _stokes3d_common as common
from ._tetra_materials import refuse_live_3d, region_property
from .conjugate_heat3d import region_submesh_3d
from .core.checks import finite_scalar, readonly_copy
from .mesh3d import OUTWARD_FACES, Mesh3D
from .quadratic_mesh3d import TET10_EDGES, QuadraticMesh3D

INTERFACE = "interface"
START = "mean"                   # Newton's start: the prescribed mean per connected component
_CHUNK = 512                     # tetrahedra per block of the heat assembly
#: the P2 basis derivatives at the points of galerkin._navier_stokes3d_common (duffy(4)), (Q, 10, 4), for the convection blocks
_NS_DERIV = adapter.tet10_basis(common.duffy(4)[0])[1]
_SERIES = 1e-3                   # below this cell Peclet number, coth(Pe) - 1/Pe by its series (conjugate_heat3d)

#: test hooks for the registered fault injections (amendment item 9 and G12); the defaults are the solver
INJECT = {"buoyancy_sign": 1.0,            # -1 flips the buoyancy
          "drop_gravity_component": None,  # 0, 1 or 2: that component of g left out of the buoyancy
          "density_for_heat_capacity": False,  # rho in place of rho_c in the fluid's heat advection
          "reference_temperature": True,   # False: T_ref taken as 0 in the buoyancy
          "interface_slip": False,         # True: the interface holds only its normal velocity component
          "one_gauge": False,              # True: only the first enclosed fluid part holds a pressure node
          "buoyancy_jacobian": True}       # False: dR_u/dT left out of the Newton matrix


def tau(speed, h, rho_c, k):
    """The SUPG parameter of galerkin.conjugate_heat3d for P2: h / (4 |u|) (coth Pe - 1/Pe), Pe = rho_c |u| h / (4 k)."""
    out = np.zeros_like(speed)
    on = (speed > 0) & (rho_c > 0) & (h > 0)
    pe = rho_c[on] * speed[on] * h[on] / (4 * k[on])
    safe = np.maximum(pe, _SERIES)
    xi = np.where(pe < _SERIES, pe / 3 - pe**3 / 45, 1 / np.tanh(safe) - 1 / safe)
    out[on] = h[on] / (4 * speed[on]) * xi
    return out


def exterior_mask(tets, num_nodes):
    """(T, 4) True where a tetrahedron's local face (opposite each vertex, outward) is on the exterior."""
    keys = np.sort(tets[:, OUTWARD_FACES].reshape(-1, 3), axis=1).astype(np.int64)
    key = (keys[:, 0] * num_nodes + keys[:, 1]) * num_nodes + keys[:, 2]
    _u, inverse, counts = np.unique(key, return_inverse=True, return_counts=True)
    return (counts[inverse.ravel()] == 1).reshape(-1, 4)


def face_keys(faces):
    return {tuple(sorted(f)) for f in np.asarray(faces, dtype=int).reshape(-1, 3).tolist()}


def prescribed_temperatures(prescribed, quad, linear, exterior_faces):
    """{P2 dof: K} from {face tag: K} and {dof index: K}, as galerkin.conjugate_heat3d with element_order=2."""
    if not isinstance(prescribed, Mapping):
        raise ValueError("prescribed_temperature must map face tags or dof indices to temperatures in K")
    n_dof = quad.num_nodes
    fixed, origin = {}, {}

    def put(dofs, value, source):
        for dof in dofs:
            if fixed.setdefault(dof, value) != value:
                raise ValueError(f"prescribed_temperature gives dof {dof} two temperatures: {fixed[dof]!r} K from "
                                 f"{origin[dof]} and {value!r} K from {source}, where the two boundaries meet; give "
                                 "them the same temperature, heat one of them by inward_heat_flux or convection "
                                 "instead, or tag the boundaries so that the two temperatures do not share an edge")
            origin.setdefault(dof, source)

    for key, value in prescribed.items():
        refuse_live_3d(value, "prescribed_temperature")
        value = finite_scalar(value, "prescribed_temperature value")
        if isinstance(key, str):
            if key not in linear.tagged_faces or not len(linear.tagged_faces[key]):
                raise ValueError(f"prescribed_temperature names {key!r}, which is not a face tag of this mesh "
                                 f"(tags: {sorted(linear.tagged_faces)})")
            put(np.unique(quad.lift_faces(np.asarray(linear.tagged_faces[key], dtype=int))).tolist(), value,
                f"tag {key!r}")
            continue
        if isinstance(key, (bool, np.bool_)) or not isinstance(key, (int, np.integer)):
            raise ValueError("prescribed_temperature keys must be face tags (str) or dof indices (int)")
        if not 0 <= key < n_dof:
            raise ValueError(f"prescribed_temperature dof {key} is outside the {n_dof} temperature dofs")
        put([int(key)], value, "its own entry")
    if fixed and not any(isinstance(k, str) for k in prescribed) and max(fixed) < linear.num_nodes:
        member = np.zeros(linear.num_nodes, dtype=bool)
        member[list(fixed)] = True
        edges = np.unique(np.sort(exterior_faces[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1), axis=0)
        both = edges[member[edges].all(axis=1)]
        if len(both):
            a, b = (int(i) for i in both[0])
            raise ValueError(f"prescribed_temperature names both ends of {len(both)} exterior edge(s) (e.g. ({a}, "
                             f"{b})) and no midpoint dof; give the face tag or the midpoint dofs (numbered as "
                             "QuadraticMesh3D(mesh).nodes) as well")
    return fixed


# -- fluid parts ------------------------------------------------------------------------------

class Part:
    """One face-connected part of the fluid: its tetrahedra and nodes in the fluid sub-mesh, its flow system."""

    def __init__(self, tets, nodes, mesh):
        self.tets, self.nodes, self.mesh = tets, nodes, mesh

    @property
    def region_names(self):
        return tuple(self.mesh.region_names)

    def label(self, index):
        return f"fluid part {index} (regions {', '.join(repr(n) for n in self.region_names)})"


def _components(tets, num_nodes):
    """Face-connected components of a tetrahedron list: an id per tetrahedron, numbered by first tetrahedron."""
    keys = np.sort(tets[:, OUTWARD_FACES].reshape(-1, 3), axis=1).astype(np.int64)
    key = (keys[:, 0] * num_nodes + keys[:, 1]) * num_nodes + keys[:, 2]
    owner = np.repeat(np.arange(len(tets)), 4)
    order = np.argsort(key, kind="stable")
    same = key[order][1:] == key[order][:-1]
    a, b = owner[order][:-1][same], owner[order][1:][same]
    graph = sp.coo_matrix((np.ones(len(a)), (a, b)), shape=(len(tets),) * 2)
    _count, labels = connected_components(graph, directed=False)
    _u, first = np.unique(labels, return_index=True)
    rank = np.empty(len(first), dtype=int)
    rank[np.argsort(first)] = np.arange(len(first))
    return rank[labels]


def _part_mesh(fluid, tets):
    used = np.unique(fluid.tets[tets])
    renumber = np.full(fluid.num_nodes, -1)
    renumber[used] = np.arange(len(used))
    tagged = {}
    for tag, faces in fluid.tagged_faces.items():
        faces = np.asarray(faces, dtype=int).reshape(-1, 3)
        inside = np.all(renumber[faces] >= 0, axis=1)
        if inside.any():
            tagged[tag] = renumber[faces[inside]]
    ids = sorted(set(fluid.regions[tets].tolist()))
    index = {old: new for new, old in enumerate(ids)}
    regions = np.array([index[r] for r in fluid.regions[tets].tolist()], dtype=int)
    return Mesh3D(fluid.nodes[used].copy(), renumber[fluid.tets[tets]], regions=regions,
                  region_names=[fluid.region_names[r] for r in ids], tagged_faces=tagged), used


def _subset(value, names):
    return {n: value[n] for n in names} if isinstance(value, Mapping) else value


def fluid_parts(fluid, rho, mu, prescribed, traction, force):
    """The fluid's face-connected parts, each with its own Navier-Stokes system. Parts that share only a vertex or
    an edge are refused."""
    ids = _components(fluid.tets, fluid.num_nodes)
    count = int(ids.max()) + 1
    for name, tags in (("prescribed_velocity", prescribed), ("traction", traction or {})):
        for tag in tags:
            if tag != INTERFACE and tag not in fluid.tagged_faces:
                raise ValueError(f"{name} tag {tag!r} is not a face tag of the fluid regions' boundary (tags: "
                                 f"{sorted(t for t in fluid.tagged_faces if t != INTERFACE)})")
    if count > 1:
        owners = np.full(fluid.num_nodes, -1)
        for k in range(count):
            nodes = np.unique(fluid.tets[ids == k])
            shared = nodes[owners[nodes] >= 0]
            if len(shared):
                point = fluid.nodes[shared[0]]
                raise ValueError(f"fluid parts touch at ({point[0]:.6g}, {point[1]:.6g}, {point[2]:.6g}) without "
                                 "sharing a face: two fluid parts that share a vertex or an edge but no face are not "
                                 "supported (join them by a face or separate them by a solid layer)")
            owners[nodes] = k
    parts = []
    for k in range(count):
        tets = np.flatnonzero(ids == k)
        if count == 1:
            mesh, nodes = fluid, np.arange(fluid.num_nodes)
        else:
            mesh, nodes = _part_mesh(fluid, tets)
        part = Part(tets, nodes, mesh)
        own = set(mesh.tagged_faces)
        held = {tag: v for tag, v in prescribed.items() if tag in own}
        pushed = None if traction is None else {tag: v for tag, v in traction.items() if tag in own}
        quad = QuadraticMesh3D(mesh)
        try:
            setup = common.Setup(quad, _subset(mu, mesh.region_names), held, pushed, force)
        except ValueError as exc:
            if count == 1 or "zero net flux" not in str(exc):
                raise
            raise ValueError(f"of the fluid part with regions {', '.join(map(repr, part.region_names))}: "
                             f"{exc}") from exc
        part.quad, part.setup = quad, setup
        part.traction = bool(pushed)
        part.held_tags = list(held)
        part.flow = ns_common.System(setup, ns_common.density(quad, _subset(rho, mesh.region_names)))
        parts.append(part)
    return parts


def _interface_velocity(fluid):
    """The interface condition: no slip, or (injection) only the dominant normal component held."""
    if not INJECT["interface_slip"]:
        return (0.0, 0.0, 0.0)
    faces = np.asarray(fluid.tagged_faces[INTERFACE])
    x = fluid.nodes[faces]
    normal = np.abs(np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0])).sum(axis=0)
    axis = int(np.argmax(normal))
    return tuple(0.0 if i == axis else None for i in range(3))


# -- the coupled system ----------------------------------------------------------------------

class Coupled:
    """The residual and Jacobian of the coupled (u, p, T) system for a fraction ``s`` of gravity."""

    def __init__(self, mesh, fluid_regions, rho, mu, beta, k, rho_c, t_ref, g, prescribed_velocity, traction,
                 prescribed_temperature, heat_source_density, inward_heat_flux, convection, stabilization,
                 body_force_density=None):
        # the inputs after the mesh, so that the same system can be built on a finer mesh (the onset's extrapolation)
        self.arguments = (fluid_regions, rho, mu, beta, k, rho_c, t_ref, g, prescribed_velocity, traction,
                          prescribed_temperature, heat_source_density, inward_heat_flux, convection, stabilization,
                          body_force_density)
        names = [fluid_regions] if isinstance(fluid_regions, str) else list(fluid_regions)
        if not names or not all(isinstance(n, str) for n in names):
            raise ValueError("fluid_regions must be a region name or a list of region names")
        self.fluid = region_submesh_3d(mesh, names, INTERFACE)
        self.mesh = mesh
        self.quad = QuadraticMesh3D(mesh)
        self.linear = linear = self.quad.linear_mesh
        self.cells = self.quad.tets
        self.n_t = self.quad.num_nodes
        chosen = np.isin(linear.regions, [linear.region_names.index(n) for n in names])
        self.chosen = np.flatnonzero(chosen)
        self.fluid_nodes = np.unique(linear.tets[chosen])
        self.fluid_quad = QuadraticMesh3D(self.fluid)
        prescribed = dict(prescribed_velocity or {})
        if INTERFACE in prescribed or INTERFACE in (traction or {}):
            raise ValueError(f"prescribed_velocity and traction: {INTERFACE!r} is the fluid-solid interface, held "
                             "at zero velocity by this solver")
        if INTERFACE in self.fluid.tagged_faces:
            prescribed[INTERFACE] = _interface_velocity(self.fluid)
        self.user_velocity_tags = set(prescribed_velocity or {}) | set(traction or {})
        for name, value in (("mass_density", rho), ("dynamic_viscosity", mu)):
            region_property(self.fluid, value, name, positive=False)     # the names checked on the whole fluid
        self.parts = fluid_parts(self.fluid, rho, mu, prescribed, traction, body_force_density)
        self.rho_f = region_property(self.fluid, rho, "mass_density", positive=False)
        self.mu_f = region_property(self.fluid, mu, "dynamic_viscosity", positive=False)
        self.beta = region_property(self.fluid, beta, "isobaric_expansion_coefficient", positive=False)
        self.t_ref, self.g = t_ref, g
        self.stabilization = stabilization
        self.k_input, self.rho_c_input, self.temperature_input = k, rho_c, prescribed_temperature
        self.k = region_property(linear, k, "thermal_conductivity", positive=True)
        self.rho_c = region_property(linear, rho_c, "volumetric_heat_capacity", positive=False)
        if np.any(self.rho_c < 0):
            raise ValueError("volumetric_heat_capacity must be >= 0")
        if np.any(self.rho_c[self.chosen] <= 0):
            raise ValueError("volumetric_heat_capacity must be > 0 in every fluid region")
        self.pyamg = None                                 # set by the caller for solver="gmres"
        self.block_iterations = []
        self._heat_setup(heat_source_density, inward_heat_flux, convection, prescribed_temperature)
        self._part_maps()

    # setup ----------------------------------------------------------------------------------
    def _heat_setup(self, source, flux, convection, prescribed_temperature):
        linear, quad, n_t = self.linear, self.quad, self.n_t
        self.gradients, self.volumes = adapter.geometry(linear)
        self.bary, self.qw = common.VOLUME_POINTS, common.VOLUME_WEIGHTS
        self.p2_values, self.p2_deriv = adapter.tet10_basis(self.bary)
        gg = np.einsum("tad,tbd->tab", self.gradients, self.gradients)
        start, end = TET10_EDGES.T
        self.lap = np.concatenate([4 * np.einsum("taa->ta", gg), 8 * gg[:, start, end]], axis=1)   # (T, 10)
        corners = linear.nodes[linear.tets]
        points = np.einsum("qa,tad->tqd", self.bary, corners)
        self.source = self._source(source, points)                                                  # (T, Q) or None
        cells = self.cells
        rows, cols, vals = [], [], []
        F = np.zeros(n_t)
        for lo in range(0, linear.num_tets, _CHUNK):
            sl = slice(lo, min(lo + _CHUNK, linear.num_tets))
            w = 6 * self.volumes[sl, None] * self.qw[None, :]
            dphi = _gradients(self.p2_deriv, self.gradients[sl])
            a = (dphi * np.sqrt(self.k[sl, None] * w)[:, :, None, None]).transpose(0, 1, 3, 2)
            a = a.reshape(len(a), -1, 10)
            local = np.matmul(a.transpose(0, 2, 1), a)
            rows.append(np.repeat(cells[sl], 10, axis=1).ravel())
            cols.append(np.tile(cells[sl], (1, 10)).ravel())
            vals.append(local.ravel())
            if self.source is not None:
                F += np.bincount(cells[sl].ravel(), weights=np.einsum("tq,qi,tq->ti", w, self.p2_values,
                                                                      self.source[sl]).ravel(), minlength=n_t)
        self.K = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), (n_t, n_t))
        self.F = F
        # exterior faces and their tags
        ext = exterior_mask(linear.tets, linear.num_nodes)
        owner, local_face = np.nonzero(ext)
        self.exterior_local = ext
        self.exterior_faces = linear.tets[:, OUTWARD_FACES][owner, local_face]
        key_of = {tuple(sorted(f)): (int(t), int(lf))
                  for f, t, lf in zip(self.exterior_faces.tolist(), owner, local_face)}
        self.key_of = key_of
        fpts, fwts = common.FACE_POINTS, common.FACE_WEIGHTS
        shape = common.tri6_basis(fpts)
        self.fixed_t = prescribed_temperatures(prescribed_temperature, quad, linear, self.exterior_faces)
        self.temperature_tags = frozenset(prescribed_temperature or {})
        held_faces = set()
        for key in prescribed_temperature:
            if isinstance(key, str):
                held_faces |= face_keys(linear.tagged_faces[key])
        if self.fixed_t:
            member = np.zeros(n_t, dtype=bool)
            member[list(self.fixed_t)] = True
            lifted = quad.lift_faces(self.exterior_faces)
            held_faces |= face_keys(self.exterior_faces[member[lifted].all(axis=1)])
        self.held_faces = held_faces
        self.cooled_faces = set(held_faces)                    # the non-adiabatic walls: held or convective

        def face_data(tag, name):
            if tag not in linear.tagged_faces:
                raise ValueError(f"{name} tag {tag!r} is not a face tag of this mesh "
                                 f"(tags: {sorted(linear.tagged_faces)})")
            faces = np.asarray(linear.tagged_faces[tag], dtype=int).reshape(-1, 3)
            for f in faces.tolist():
                if tuple(sorted(f)) not in key_of:
                    raise ValueError(f"{name} tag {tag!r} holds a face {tuple(f)} that is not on the exterior")
            clash = len(face_keys(faces) & held_faces)
            if clash:
                raise ValueError(f"{name} tag {tag!r} holds {clash} face(s) that are held at a prescribed "
                                 "temperature: give each face one heat condition (a prescribed temperature, an "
                                 "inward heat flux or a convection)")
            x = linear.nodes[faces]
            area2 = np.linalg.norm(np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]), axis=1)
            return quad.lift_faces(faces), area2

        self.G = None
        self.flux_values = []                                   # the inward fluxes as given, W/m^2
        if flux is not None:
            self.G = np.zeros(n_t)
            for tag, value in flux.items():
                refuse_live_3d(value, "inward_heat_flux")
                q_in = finite_scalar(value, f"inward_heat_flux[{tag!r}]")
                self.flux_values.append(q_in)
                dofs, area2 = face_data(tag, "inward_heat_flux")
                local = -q_in * area2[:, None] * (fwts @ shape)[None, :]
                self.G += np.bincount(dofs.ravel(), weights=local.ravel(), minlength=n_t)
        self.H = sp.csr_matrix((n_t, n_t))
        self.B = None
        self.ambients = []                                      # (dofs, ambient) per convection tag
        if convection is not None:
            self.B = np.zeros(n_t)
            mass = np.einsum("q,qi,qj->ij", fwts, shape, shape)
            for tag, pair in convection.items():
                refuse_live_3d(pair, "convection")
                if not isinstance(pair, (tuple, list)) or len(pair) != 2:
                    raise ValueError(f"convection[{tag!r}] must be an (h, ambient_temperature) pair")
                h = finite_scalar(pair[0], f"convection[{tag!r}] heat_transfer_coefficient")
                ambient = finite_scalar(pair[1], f"convection[{tag!r}] ambient_temperature")
                if h < 0:
                    raise ValueError(f"convection[{tag!r}] heat_transfer_coefficient must be >= 0")
                dofs, area2 = face_data(tag, "convection")
                local = h * area2[:, None, None] * mass[None]
                self.H = self.H + sp.csr_matrix((local.ravel(), (np.repeat(dofs, 6, axis=1).ravel(),
                                                                 np.tile(dofs, (1, 6)).ravel())), (n_t, n_t))
                self.B += np.bincount(dofs.ravel(), weights=(h * ambient * area2[:, None]
                                                             * (fwts @ shape)[None, :]).ravel(), minlength=n_t)
                if h > 0:
                    self.ambients.append((np.unique(dofs), ambient))
                    self.cooled_faces |= face_keys(linear.tagged_faces[tag])
        self.H = self.H.tocsr()
        # connected components and their support
        pairs = linear.tets[:, [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]].reshape(-1, 2)
        graph = sp.coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(linear.num_nodes,) * 2)
        count, labels = connected_components(graph, directed=False)
        self.dof_labels = np.concatenate([labels, labels[quad.edges[:, 0]]])
        supported = np.zeros(count, dtype=bool)
        for dof in self.fixed_t:
            supported[self.dof_labels[dof]] = True
        robin = np.flatnonzero(np.asarray(abs(self.H).sum(axis=1)).ravel() > 0)
        supported[np.unique(self.dof_labels[robin])] = True
        if not supported.all():
            raise ValueError("each connected component requires prescribed_temperature or a positive convection "
                             "heat_transfer_coefficient")
        self.fixed_tt = np.array(sorted(self.fixed_t), dtype=int)
        self.free_t = np.setdiff1d(np.arange(n_t), self.fixed_tt)

    def _source(self, value, points):
        if value is None:
            return None
        shape = points.shape[:2]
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
        values = region_property(self.linear, value, "heat_source_density", positive=False)
        return np.broadcast_to(np.asarray(values, dtype=float)[:, None], shape).copy()

    def _part_maps(self):
        """Each part's P2 dofs in the whole mesh's P2 numbering, its unknown offsets, gauge and free sets."""
        n_t = self.n_t
        u_offset = p_offset = 0
        for index, part in enumerate(self.parts):
            setup, quad = part.setup, part.quad
            parent = self.chosen[part.tets]
            whole = self.cells[parent]                                                   # (Tp, 10)
            dof_map = np.full(quad.num_nodes, -1)
            dof_map[quad.tets] = whole
            if np.any(dof_map < 0) or not np.array_equal(dof_map[quad.tets], whole):
                raise AssertionError("fluid part numbering does not match the mesh")
            part.dof_map = dof_map
            part.vertex_map = dof_map[:quad.linear_mesh.num_nodes]
            part.parent = parent
            part.n2, part.n1 = quad.num_nodes, quad.linear_mesh.num_nodes
            part.u_offset, part.p_offset = u_offset, p_offset
            u_offset, p_offset = u_offset + 3 * part.n2, p_offset + part.n1
            part.fixed_u = setup.keys
            part.free_u = setup.free
            part.gauge = bool(setup.enclosed) and not (INJECT["one_gauge"] and index > 0)
            part.free_p = np.arange(1, part.n1) if part.gauge else np.arange(part.n1)
            # the buoyancy mass on the part (P2 x P2, exact by the volume rule)
            part.mass = np.einsum("q,qi,qj->ij", self.qw, self.p2_values, self.p2_values)    # x 6 V per tet
            part.coeff = -self.rho_f[part.tets] * self.beta[part.tets] * 6 * self.volumes[parent]
        self.n_u, self.n_p = u_offset, p_offset
        rows, colsv = [], []
        for part in self.parts:
            rows.append((3 * part.dof_map[:, None] + np.arange(3)).ravel())
            colsv.append(part.u_offset + np.arange(3 * part.n2))
        rows, colsv = np.concatenate(rows), np.concatenate(colsv)
        self.P = sp.csr_matrix((np.ones(len(rows)), (rows, colsv)), (3 * n_t, self.n_u))
        self.fixed_u = np.concatenate([part.fixed_u + part.u_offset for part in self.parts])
        self.free_u = np.concatenate([part.free_u + part.u_offset for part in self.parts])
        self.free_p = np.concatenate([part.free_p + part.p_offset for part in self.parts])
        self.gauge = any(part.gauge for part in self.parts)
        self.fluid_dof_maps()

    def fluid_dof_maps(self):
        """Each part's P2 dofs and vertices in the fluid sub-mesh's P2 numbering."""
        fluid_tets = self.fluid_quad.tets
        for part in self.parts:
            fmap = np.full(part.n2, -1)
            fmap[part.quad.tets] = fluid_tets[part.tets]
            part.fluid_map = fmap
            part.fluid_vertices = fmap[:part.n1]

    @property
    def unknowns(self):
        return self.n_u + self.n_p + self.n_t

    def velocity_slice(self, part):
        return slice(part.u_offset, part.u_offset + 3 * part.n2)

    def pressure_slice(self, part):
        return slice(part.p_offset, part.p_offset + part.n1)

    def zero_mean(self, pressure):
        pressure = pressure.copy()
        for part in self.parts:
            if part.gauge:
                mean, sl = part.setup.problem.mean, self.pressure_slice(part)
                pressure[sl] = pressure[sl] - (mean @ pressure[sl]) / mean.sum()
        return pressure

    def to_fluid(self, u, pressure):
        """(velocity (n_f2, 3), pressure (n_f,)) on the fluid sub-mesh's P2 nodes and vertices."""
        velocity = np.zeros((self.fluid_quad.num_nodes, 3))
        out = np.zeros(self.fluid.num_nodes)
        for part in self.parts:
            velocity[part.fluid_map] = u[self.velocity_slice(part)].reshape(-1, 3)
            out[part.fluid_vertices] = pressure[self.pressure_slice(part)]
        return velocity, out

    def from_fluid(self, velocity, pressure):
        u, p = np.zeros(self.n_u), np.zeros(self.n_p)
        for part in self.parts:
            u[self.velocity_slice(part)] = velocity[part.fluid_map].ravel()
            p[self.pressure_slice(part)] = pressure[part.fluid_vertices]
        return u, p

    def whole_velocity(self, u):
        return (self.P @ u).reshape(-1, 3)

    # starts -----------------------------------------------------------------------------------
    def held_state(self):
        u = np.zeros(self.n_u)
        for part in self.parts:
            u[self.velocity_slice(part)] = part.setup.u
        temperature = np.zeros(self.n_t)
        for dof, value in self.fixed_t.items():
            temperature[dof] = value
        return u, np.zeros(self.n_p), self.mean_start(temperature)

    def mean_start(self, temperature):
        """The prescribed temperatures, and every free temperature at the mean of the prescribed ones in its
        connected component (with none there, the mean ambient temperature of its convection conditions)."""
        out = temperature.copy()
        labels = self.dof_labels
        fixed = self.fixed_tt
        for component in np.unique(labels):
            members = labels == component
            held = fixed[members[fixed]] if len(fixed) else fixed
            if len(held):
                level = float(np.mean(temperature[held]))
            else:
                ambient = [a for dofs, a in self.ambients if np.any(members[dofs])]
                level = float(np.mean(ambient)) if ambient else 0.0
            free = members.copy()
            if len(fixed):
                free[fixed] = False
            out[free] = level
        return out

    # heat -----------------------------------------------------------------------------------
    def heat_parts(self, velocity, temperature, jacobian=True, advect=True):
        """(A_T, rhs, F_supg, dR_T/du (n_t, n_u) or None) at the whole-mesh velocity (n_t, 3); the advection and
        SUPG are assembled on the fluid tetrahedra only (u = 0 elsewhere)."""
        n_t, cells = self.n_t, self.cells
        rows, cols, vals = [], [], []
        drows, dcols, dvals = [], [], []
        F_supg = np.zeros(n_t)
        fluid = self.chosen if advect else self.chosen[:0]
        centroid = adapter.tet10_basis(np.full((1, 4), 0.25))[0][0]
        phi = self.p2_values
        pp = (phi[:, :, None] * phi[:, None, :]).reshape(len(phi), 100)                   # (Q, 100)
        rc_all = self.rho_c
        if INJECT["density_for_heat_capacity"]:
            rc_all = rc_all.copy()
            rc_all[self.chosen] = self.rho_f
        for lo in range(0, len(fluid), _CHUNK):
            t = fluid[lo:lo + _CHUNK]
            c = cells[t]
            g = self.gradients[t]
            w = 6 * self.volumes[t, None] * self.qw[None, :]
            rc, k = rc_all[t], self.k[t]
            dphi = _gradients(self.p2_deriv, g)                                        # (t, Q, 10, 3)
            u_local = velocity[c]                                                      # (t, 10, 3)
            u_q = np.matmul(phi, u_local)                                              # (t, Q, 3)
            stream = np.matmul(dphi, u_q[..., None])[..., 0]                           # (t, Q, 10)
            T_local = temperature[c]
            dT = np.matmul(dphi.transpose(0, 1, 3, 2), T_local[:, None, :, None])[..., 0]   # (t, Q, 3)
            wr = rc[:, None] * w                                                       # (t, Q)
            local = np.matmul((wr[:, :, None] * phi[None]).transpose(0, 2, 1), stream)
            if jacobian:
                d_local = np.matmul((wr[:, :, None] * dT).transpose(0, 2, 1), pp)          # (t, 3, 100)
                d_local = d_local.reshape(-1, 3, 10, 10).transpose(0, 2, 3, 1)
            if self.stabilization == "supg":
                u_c = np.einsum("n,tnd->td", centroid, u_local)
                speed = np.linalg.norm(u_c, axis=1)
                projected = np.abs(np.einsum("td,tad->ta", u_c, g)).sum(axis=1)
                h = np.where(projected > 0, 2 * speed / np.where(projected > 0, projected, 1.0), 0.0)
                tt = tau(speed, h, rc, k)                                               # lagged
                lap = self.lap[t]
                operator = rc[:, None, None] * stream - (k[:, None] * lap)[:, None, :]
                wt = tt[:, None] * w
                ws = wt[:, :, None] * stream                                            # (t, Q, 10)
                local = local + np.matmul(ws.transpose(0, 2, 1), operator)
                q = self.source[t] if self.source is not None else np.zeros(w.shape)
                F_supg += np.bincount(c.ravel(), weights=np.einsum("tqi,tq->ti", ws, q).ravel(), minlength=n_t)
                if jacobian:
                    lap_T = np.einsum("tj,tj->t", lap, T_local)
                    strong = rc[:, None] * np.einsum("tqd,tqd->tq", u_q, dT) - (k * lap_T)[:, None] - q
                    first = ((wt * strong)[:, :, None, None] * dphi).transpose(0, 2, 3, 1) @ phi   # (t, i, d, j)
                    second = np.matmul((rc[:, None, None] * ws).transpose(0, 2, 1),
                                       (phi[None, :, :, None] * dT[:, :, None, :]).reshape(len(t), -1, 30))
                    d_local = d_local + first.transpose(0, 1, 3, 2) + second.reshape(-1, 10, 10, 3)
            rows.append(np.repeat(c, 10, axis=1).ravel())
            cols.append(np.tile(c, (1, 10)).ravel())
            vals.append(local.ravel())
            if jacobian:
                drows.append(np.broadcast_to(c[:, :, None, None], d_local.shape).ravel())
                dcols.append(np.broadcast_to(3 * c[:, None, :, None] + np.arange(3), d_local.shape).ravel())
                dvals.append(d_local.ravel())
        CS = sp.csr_matrix((np.concatenate(vals) if vals else [], (np.concatenate(rows) if rows else [],
                                                                   np.concatenate(cols) if cols else [])),
                           (n_t, n_t))
        A_T = (self.K + CS + self.H).tocsr()
        rhs = self.F + F_supg + (0.0 if self.B is None else self.B) - (0.0 if self.G is None else self.G)
        D = None
        if jacobian:
            D = sp.csr_matrix((np.concatenate(dvals) if dvals else [], (np.concatenate(drows) if drows else [],
                                                                        np.concatenate(dcols) if dcols else [])),
                              (n_t, 3 * n_t))
            D = (D @ self.P).tocsr()
        return A_T, CS, rhs, F_supg, D

    @property
    def anchor(self):
        """The level the heat rows are measured from (amendment item 4, as galerkin.buoyant_flow): the mean
        prescribed temperature, else the mean ambient temperature of the convection conditions, else 0."""
        if self.fixed_t:
            return float(np.mean(list(self.fixed_t.values())))
        if self.ambients:
            return float(np.mean([ambient for _dofs, ambient in self.ambients]))
        return 0.0

    def heat_residual(self, A_T, rhs, temperature):
        """The heat residual and its row scales in increments from the anchor, and the same terms at the absolute
        level, where T (in K) is stored (galerkin._rounding_floor)."""
        anchor = self.anchor
        increment = temperature - anchor
        held = self.H @ np.full(self.n_t, anchor)
        r_t = A_T @ increment - (rhs - held)
        absolute = abs(A_T)
        s_t = absolute @ np.abs(increment) + np.abs(rhs - held)
        return r_t, s_t, absolute @ np.abs(temperature) + np.abs(rhs) + np.abs(held)

    def solve_temperature(self, A_T, rhs, temperature):
        """The temperature-block solve at fixed A_T, the prescribed values kept: sparse LU of the free block, or
        with solver="gmres" flexible GMRES with the T-block V-cycle to 1e-12 (``self.block_iterations``)."""
        ft, fixed = self.free_t, self.fixed_tt
        out = temperature.copy()
        out[fixed] = [self.fixed_t[d] for d in fixed.tolist()]
        if len(ft):
            increment = out - self.anchor
            held = self.H @ np.full(self.n_t, self.anchor)
            load = (rhs - held) - A_T[:, fixed] @ increment[fixed]
            if self.pyamg is not None:
                x, count = block_solve(self.pyamg, A_T[ft][:, ft], load[ft])
                self.block_iterations.append(count)
            else:
                block = A_T[ft][:, ft].tocsc()
                lu = splu(block, permc_spec="COLAMD")
                x = lu.solve(load[ft])
                x += lu.solve(load[ft] - block @ x)
            out[ft] = x + self.anchor
        return out

    # buoyancy -------------------------------------------------------------------------------
    def gravity(self, s):
        g = s * self.g * INJECT["buoyancy_sign"]
        if INJECT["drop_gravity_component"] is not None:
            g = g.copy()
            g[INJECT["drop_gravity_component"]] = 0.0
        return g

    def buoyancy(self, temperature, s):
        """The buoyancy load on the velocity rows (n_u,) and its derivative in T (n_u, n_t)."""
        g = self.gravity(s)
        t_ref = self.t_ref if INJECT["reference_temperature"] else 0.0
        loads, dloads = [], []
        for part in self.parts:
            n_u = 3 * part.n2
            cells_t = self.cells[part.parent]
            T_local = temperature[cells_t] - t_ref
            base = np.einsum("t,ij,tj->ti", part.coeff, part.mass, T_local)                 # (Tp, 10)
            load = (base[:, :, None] * g[None, None, :])                                     # (Tp, 10, 3)
            rows = 3 * part.quad.tets[:, :, None] + np.arange(3)                             # (Tp, 10, 3)
            vec = np.bincount(rows.ravel(), weights=load.ravel(), minlength=n_u)
            local = part.coeff[:, None, None, None] * part.mass[None, :, None, :] * g[None, None, :, None]
            R = np.broadcast_to(rows[:, :, :, None], local.shape)
            C = np.broadcast_to(cells_t[:, None, None, :], local.shape)
            loads.append(vec)
            dloads.append(sp.csr_matrix((local.ravel(), (R.ravel(), C.ravel())), (n_u, self.n_t)))
        return np.concatenate(loads), sp.vstack(dloads, format="csr")

    # convection -----------------------------------------------------------------------------
    @staticmethod
    def convection(part, u_k, newton=True):
        """C(u) and N(u) of galerkin._navier_stokes3d_common.System on the part (the same quadrature and entries,
        assembled with matrix products): C(u) int rho N_a (u . grad N_b) on matching components, N(u) int rho N_a
        N_b du_i/dx_j at row (a, i), column (b, j)."""
        fl = part.flow
        values, deriv = fl.values, _NS_DERIV           # the derivatives System no longer keeps
        n = 3 * part.n2
        pp = (values[:, :, None] * values[:, None, :]).reshape(len(values), 100)
        U = u_k.reshape(-1, 3)
        comp = np.arange(3)
        c_rows, c_cols, c_vals, n_rows, n_cols, n_vals = [], [], [], [], [], []
        for start in range(0, len(fl.tets), _CHUNK):
            sl = slice(start, start + _CHUNK)
            tets = fl.tets[sl]
            w = fl.weights[sl]
            grad = _gradients(deriv, part.setup.problem.gradients[sl])                          # (t, Q, 10, 3)
            local_u = U[tets]
            u_q = np.matmul(values, local_u)
            stream = np.matmul(grad, u_q[..., None])[..., 0]
            scalar = np.matmul((w[:, :, None] * values[None]).transpose(0, 2, 1), stream)        # (t, a, b)
            local = np.broadcast_to(scalar[:, :, :, None], scalar.shape + (3,))
            r = 3 * tets[:, :, None, None] + comp[None, None, None, :]
            c = 3 * tets[:, None, :, None] + comp[None, None, None, :]
            c_rows.append(np.broadcast_to(r, local.shape).ravel())
            c_cols.append(np.broadcast_to(c, local.shape).ravel())
            c_vals.append(local.ravel())
            if newton:
                g = np.matmul(grad.transpose(0, 1, 3, 2), local_u[:, None])                   # (t, Q, j, i)
                g = g.transpose(0, 1, 3, 2).reshape(len(tets), -1, 9)                          # du_i/dx_j
                block = np.matmul((w[:, :, None] * g).transpose(0, 2, 1), pp)                  # (t, 9, 100)
                block = block.reshape(-1, 3, 3, 10, 10).transpose(0, 3, 1, 4, 2)              # (t, a, i, b, j)
                r = 3 * tets[:, :, None, None, None] + comp[None, None, :, None, None]
                c = 3 * tets[:, None, None, :, None] + comp[None, None, None, None, :]
                n_rows.append(np.broadcast_to(r, block.shape).ravel())
                n_cols.append(np.broadcast_to(c, block.shape).ravel())
                n_vals.append(block.ravel())
        C = sp.csr_matrix((np.concatenate(c_vals), (np.concatenate(c_rows), np.concatenate(c_cols))), shape=(n, n))
        if not newton:
            return C, None
        N = sp.csr_matrix((np.concatenate(n_vals), (np.concatenate(n_rows), np.concatenate(n_cols))), shape=(n, n))
        return C, N

    # residual and Jacobian ------------------------------------------------------------------
    def residual(self, u, pressure, temperature, s, jacobian=False):
        """(normalized residual, residual vector on the free unknowns[, Jacobian]) at fraction s of gravity.

        Every part's momentum and continuity rows are normalized by their own scale and the heat rows by theirs,
        each scale at least the rows' own rounding at the absolute temperature level (galerkin._rounding_floor:
        the heat rows' terms with |T|, the buoyancy with |T| + |T_ref|); the normalized residual is the largest."""
        f_b, df_b = self.buoyancy(temperature, s)
        velocity = self.whole_velocity(u)
        A_T, _CS, rhs, _F, D = self.heat_parts(velocity, temperature, jacobian=jacobian)
        flows, part_norms, groups = [], [], []
        dynamic_max = scale_max = 0.0
        absolute_b = abs(df_b) @ (np.abs(temperature) + abs(self.t_ref))
        for part in self.parts:
            setup = part.setup
            problem = setup.problem
            sl = self.velocity_slice(part)
            u_k, p_k, f_k = u[sl], pressure[self.pressure_slice(part)], f_b[sl]
            Cu, Nu = self.convection(part, u_k, newton=jacobian)
            r_u = problem.A @ u_k + Cu @ u_k + problem.B.T @ p_k - setup.load - f_k
            s_u = abs(problem.A) @ np.abs(u_k) + abs(Cu) @ np.abs(u_k) + abs(problem.B.T) @ np.abs(p_k) \
                + np.abs(setup.load) + np.abs(f_k)
            r_p = (problem.B @ u_k)[part.free_p]
            s_p = (abs(problem.B) @ np.abs(u_k))[part.free_p]
            a_u = absolute_b[sl][part.free_u]
            flows.append((r_u[part.free_u], s_u[part.free_u], r_p, s_p, Cu, Nu))
            # the flow's own terms (viscous and convective) beside the whole momentum scale, which also holds the
            # pressure and the load: where a hydrostatic load and its pressure fill the scale, a residual small
            # against it can still be large against the flow (galerkin.buoyant_flow3d, the hydrostatic warning)
            dynamic = (abs(problem.A) @ np.abs(u_k) + abs(Cu) @ np.abs(u_k))[part.free_u]
            dynamic_max = max(dynamic_max, float(np.max(dynamic)) if len(dynamic) else 0.0)
            scale_max = max(scale_max, float(np.max(s_u[part.free_u])) if len(dynamic) else 0.0)
            groups += [(r_u[part.free_u], s_u[part.free_u], a_u), (r_p, s_p, np.abs(s_p))]
            part_norms.append(max(floored_ratio(r_u[part.free_u], s_u[part.free_u], a_u, TOLERANCE),
                                  floored_ratio(r_p, s_p, np.abs(s_p), TOLERANCE)))
        r_t, s_t, absolute_t = self.heat_residual(A_T, rhs, temperature)
        ft = self.free_t
        groups.append((r_t[ft], s_t[ft], absolute_t[ft]))
        # for galerkin._buoyant_flow_stop.Settled, in the order of the residual vector and of the unknowns: the size
        # of every row's terms as they are formed (the buoyancy from T - T_ref, the heat rows from T - anchor: their
        # own scales), and of every unknown as stored. The absolute temperature level enters through the stored T
        # only, whose rounding a solve returns as it is; taken as rounding of the rows instead (the 2D engine's
        # terms) it is amplified by the solve: on the air cube at Ra 2.8e5 it read 2.05 of the speed and 0.27 of the
        # temperature range, while Newton went on to 1.3e-5 and the temperature's estimate settled at 3.7e-4
        self.terms = np.concatenate([f[1] for f in flows] + [f[3] for f in flows] + [s_t[ft]])
        self.stored = np.concatenate([np.abs(u[self.free_u]), np.abs(pressure[self.free_p]), np.abs(temperature[ft])])
        norm = max(floored_ratio(r, sc, a, TOLERANCE) for r, sc, a in groups)
        # the same against the rows' own scale, without the floor: what Newton drives down (galerkin.buoyant_flow3d)
        own = [floored_ratio(r, sc, np.zeros(1), TOLERANCE) for r, sc, _a in groups]
        self.own_norm = max(own)
        # how many roundings of their terms the groups still above the tolerance in their own scale are: what
        # galerkin._rounding_floor.rounding_stop needs to tell rounding from a slow Newton phase
        self.rounding_multiple = max([rounding_multiple(r, a) for (r, _sc, a), o in zip(groups, own) if o > TOLERANCE],
                                     default=0.0)
        self.at_rounding = all(at_rounding(r, a) for r, _sc, a in groups)
        self.heat_floor_excess = floor_excess(s_t[ft], absolute_t[ft], TOLERANCE)
        self.part_norms = part_norms
        self.momentum_scales = (dynamic_max, scale_max)
        vector = np.concatenate([f[0] for f in flows] + [f[2] for f in flows] + [r_t[ft]])
        if not jacobian:
            return norm, vector
        J_uu, Bs = [], []
        for part, f in zip(self.parts, flows):
            problem = part.setup.problem
            J = (problem.A + f[4] + f[5]).tocsr()
            J_uu.append(J[part.free_u][:, part.free_u])
            Bs.append(problem.B.tocsr()[part.free_p][:, part.free_u])
        J_uu = J_uu[0] if len(J_uu) == 1 else sp.block_diag(J_uu, format="csr")
        Bm = Bs[0] if len(Bs) == 1 else sp.block_diag(Bs, format="csr")
        fu = self.free_u
        coupling = -df_b[fu][:, ft] if INJECT["buoyancy_jacobian"] else None
        blocks = [[J_uu, Bm.T, coupling],
                  [Bm, None, None],
                  [D[ft][:, fu], None, A_T[ft][:, ft]]]
        if coupling is None:
            blocks[0][2] = sp.csr_matrix((len(fu), len(ft)))
        return norm, vector, sp.bmat(blocks, format="csc")

    def without_flow_forcing(self, u, pressure, s):
        """u and the pressure with every part that nothing drives set to zero, as the 2D engine's hook
        (galerkin._buoyant_flow_common): where s g beta = 0 over the part, it has no body force and no traction, and
        every prescribed velocity is zero, u = 0 and p = 0 solve that part's rows exactly, and a Newton step leaves
        there only round-off (about 1e-24 m/s), which its own rows' scale, itself round-off, cannot judge."""
        g = self.gravity(s)
        out = None
        for part in self.parts:
            setup = part.setup
            buoyant = bool(np.any(g != 0)) and bool(np.any(self.beta[part.tets] != 0))
            if buoyant or part.traction or np.any(setup.load) or np.any(setup.u):
                continue
            if out is None:
                out = u.copy(), pressure.copy()
            out[0][self.velocity_slice(part)] = 0.0
            out[1][self.pressure_slice(part)] = 0.0
        return (u, pressure) if out is None else out

    def update(self, u, pressure, temperature, step):
        fu, ft = self.free_u, self.free_t
        u, pressure, temperature = u.copy(), pressure.copy(), temperature.copy()
        a = len(fu)
        u[fu] += step[:a]
        b = a + len(self.free_p)
        pressure[self.free_p] += step[a:b]
        temperature[ft] += step[b:]
        return u, pressure, temperature


def _gradients(deriv, gradients):
    """(t, Q, 10, 3) P2 shape gradients from the barycentric derivatives (Q, 10, 4) and gradients (t, 4, 3)."""
    q, n, _four = deriv.shape
    return np.matmul(deriv.reshape(q * n, 4), gradients).reshape(len(gradients), q, n, 3)
