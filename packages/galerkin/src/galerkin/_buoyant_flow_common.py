# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 2D buoyant flow pieces shared by galerkin.buoyant_flow and galerkin.transient_buoyant_flow: the input checks,
the fluid parts, the coupled (u, p, T) system with its time-step hooks, and the warnings. Package-private; see
galerkin.buoyant_flow for the model and docs/packages/galerkin/buoyant_flow.md."""
from collections.abc import Mapping

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from . import _conjugate_resolution as _resolution
from . import _electrostatics_p2 as _p2
from ._navier_stokes_common import NavierStokes
from ._rounding_floor import (FACTOR, STOP_ERROR, STOP_REPORTED, WARN_EXCESS, at_rounding, floor_excess, floored_ratio,
                              rounding_multiple)
from ._saddle_point import Elimination, balanced
from ._conjugate_heat_common import (EDGE_POINTS, EDGE_WEIGHTS, exterior_mask, local_edges, per_triangle,
                                     prescribed_temperatures, source_values, supg_tau, tag_edges)
from .conjugate_heat import region_submesh
from .core.backend import is_live
from .core.checks import finite_scalar
from .core.materials import region_property
from .core.triangles import triangle_geometry
from .mesh import Mesh

TOLERANCE = 1e-10                 # normalized residual of the coupled system, as galerkin.navier_stokes
NON_BOUSSINESQ = 0.1              # beta * max|T - T_ref| over the fluid above this: warned
TURBULENT_RAYLEIGH = 1e8          # a Rayleigh estimate above this: warned
ONSET_RAYLEIGH = 1708.0           # onset of an unbounded layer between rigid plates (a closed cavity's is higher)
START = "mean"                    # Newton's start: "mean" (prescribed mean per component) or "conduction"
REST_PECLET = 1.0                 # ... with max|u| L / alpha below this is warned (the rest state is usually unstable)
INTERFACE = "interface"
#: the steady engines' relative_energy_balance has a scale of at least eps * sum(|A| |T|) over the heat rows over
#: this: a balance whose every term is rounding (a closed cavity at one temperature, heat rates about 1e-27 W/m) reads
#: at most this, as galerkin.transient_buoyant_flow's HEAT_DEFECT
BALANCE_ROUNDING = 1e-3


# -- inputs ----------------------------------------------------------------------------------

def vector2(value, name):
    if is_live(value):
        raise TypeError(f"{name}: galerkin.buoyant_flow takes NumPy values only")
    array = np.asarray(value)
    if array.shape != (2,) or array.dtype.kind not in "iuf" or not np.all(np.isfinite(array.astype(float))):
        raise ValueError(f"{name} must be a finite real 2-vector")
    return array.astype(float)


def fluid_property(fluid_mesh, value, name, positive):
    if is_live(value) or (isinstance(value, Mapping) and any(is_live(v) for v in value.values())):
        raise TypeError(f"{name}: galerkin.buoyant_flow takes NumPy values only")
    out = region_property(fluid_mesh, value, name, positive=positive)
    out = np.broadcast_to(np.asarray(out, dtype=float), (len(fluid_mesh.triangles),)).copy()
    if np.any(out < 0):
        raise ValueError(f"{name} must be >= 0")
    return out


# -- fluid parts ------------------------------------------------------------------------------

class Part:
    """One edge-connected part of the fluid: its triangles and nodes in the fluid sub-mesh, its flow system."""

    def __init__(self, triangles, nodes, flow):
        self.triangles, self.nodes, self.flow = triangles, nodes, flow

    @property
    def region_names(self):
        fluid_regions = self.flow.mesh.region_names
        return tuple(fluid_regions[r] for r in sorted(set(self.flow.mesh.regions.tolist())))

    def label(self, index):
        return f"fluid part {index} (regions {', '.join(repr(n) for n in self.region_names)})"


def components(triangles):
    """The edge-connected components of a triangle list: a component id per triangle, numbered by first triangle."""
    n = len(triangles)
    parent = np.arange(n)

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    local = np.sort(np.concatenate([triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]]]), axis=1)
    owner = np.tile(np.arange(n), 3)
    _keys, inverse = np.unique(local, axis=0, return_inverse=True)
    first = {}
    for edge, tri in zip(inverse.ravel().tolist(), owner.tolist()):
        if edge in first:
            a, b = root(first[edge]), root(tri)
            if a != b:
                parent[max(a, b)] = min(a, b)
        else:
            first[edge] = tri
    roots = np.array([root(i) for i in range(n)])
    _u, ids = np.unique(roots, return_inverse=True)       # roots are the smallest triangle of each component
    return ids.ravel()


def part_mesh(fluid, triangles):
    """The sub-mesh of the fluid triangles ``triangles`` (one part): nodes in their fluid order, every tag's edges
    that lie in the part, the fluid's region names (a part may hold only some of them)."""
    tri = fluid.triangles[triangles]
    used = np.unique(tri)
    renumber = np.full(len(fluid.nodes), -1)
    renumber[used] = np.arange(len(used))
    boundary_edges = {}
    for tag, edges in fluid.boundary_edges.items():
        edges = np.asarray(edges, dtype=int).reshape(-1, 2)
        inside = np.all(renumber[edges] >= 0, axis=1)
        if inside.any():
            boundary_edges[tag] = renumber[edges[inside]]
    boundary = {tag: np.unique(edges) for tag, edges in boundary_edges.items()}
    return Mesh(fluid.nodes[used].copy(), renumber[tri], boundary, boundary_edges, fluid.regions[triangles],
                fluid.region_names), used


def fluid_parts(fluid, rho, mu, prescribed, traction, force, flow_class=NavierStokes):
    """The fluid's edge-connected parts, each with its own Navier–Stokes system (one connected fluid: one part,
    on the fluid sub-mesh itself). Parts that share only a vertex are refused. ``flow_class`` builds each part's
    system from (mesh, rho, mu, prescribed, traction, force); galerkin.transient_buoyant_flow passes its transient
    one."""
    ids = components(fluid.triangles)
    count = int(ids.max()) + 1
    if count == 1:
        return [Part(np.arange(len(fluid.triangles)), np.arange(len(fluid.nodes)),
                      flow_class(fluid, rho, mu, prescribed, traction, force))]
    owners = np.full(len(fluid.nodes), -1)
    for k in range(count):
        nodes = np.unique(fluid.triangles[ids == k])
        shared = nodes[owners[nodes] >= 0]
        if len(shared):
            point = fluid.nodes[shared[0]]
            raise ValueError(f"fluid parts touch at the single point ({point[0]:.6g}, {point[1]:.6g}): two fluid "
                             "parts that share a vertex but no edge are not supported (join them by an edge or "
                             "separate them by a solid layer)")
        owners[nodes] = k
    for name, tags in (("prescribed_velocity", prescribed), ("traction", traction or {})):
        for tag in tags:
            if tag not in fluid.boundary_edges and tag not in fluid.boundary:
                raise ValueError(f"{name} tag {tag!r} is not a tag of mesh.boundary_edges or mesh.boundary")
    parts = []
    for k in range(count):
        triangles = np.flatnonzero(ids == k)
        mesh, nodes = part_mesh(fluid, triangles)
        own = set(mesh.boundary_edges)
        parts.append(Part(triangles, nodes, flow_class(
            mesh, rho, mu, {tag: v for tag, v in prescribed.items() if tag in own},
            None if traction is None else {tag: v for tag, v in traction.items() if tag in own}, force)))
    return parts


def stacked(blocks, horizontal=False):
    if len(blocks) == 1:
        return blocks[0]
    return (sp.hstack if horizontal else sp.vstack)(blocks, format="csr")


def diagonal(blocks):
    return blocks[0] if len(blocks) == 1 else sp.block_diag(blocks, format="csr")


# -- the coupled system ----------------------------------------------------------------------

def basis_products(values):
    """(Q, I * I) the products phi_i phi_j of the basis values (Q, I): ``f @ basis_products(phi)`` integrates f phi_i phi_j
    with f's weights in it, one matrix product for all elements."""
    return (values[:, :, None] * values[:, None, :]).reshape(len(values), -1)


class CoupledSystem:
    """The residual and Jacobian of the coupled (u, p, T) system for a fraction ``s`` of gravity."""

    tolerance = TOLERANCE      # the normalized residual Newton stops at; the rounding floor is relative to it
    storage_fixes_level = False  # a time step's heat mass fixes the level of a component without a held temperature

    def __init__(self, mesh, fluid_regions, rho, mu, beta, k, rho_c, t_ref, g, prescribed_velocity, traction,
                 prescribed_temperature, heat_source_density, inward_heat_flux, convection, stabilization,
                 body_force_density=None, flow_class=NavierStokes):
        names = [fluid_regions] if isinstance(fluid_regions, str) else list(fluid_regions)
        self.fluid = region_submesh(mesh, names, INTERFACE)
        p, t, _area, _boundary, components, labels = triangle_geometry(mesh)
        self.mesh, self.p, self.t = mesh, p, t
        chosen = np.isin(mesh.regions, [mesh.region_names.index(n) for n in names])
        self.chosen = np.flatnonzero(chosen)
        self.fluid_nodes = np.unique(mesh.triangles[chosen])
        prescribed = dict(prescribed_velocity or {})
        if INTERFACE in prescribed:
            raise ValueError(f"prescribed_velocity: {INTERFACE!r} is the fluid–solid interface, held at zero "
                             "velocity by this solver")
        if INTERFACE in self.fluid.boundary_edges:
            prescribed[INTERFACE] = (0.0, 0.0)
        self.parts = self.fluid_parts(self.fluid, rho, mu, prescribed, traction, body_force_density, flow_class)
        self.flow = self.parts[0].flow                    # the first (with one connected fluid, the only) part
        if len(self.parts) == 1:
            self.rho_f, self.mu_f = self.flow.rho, self.flow.mu
        else:
            self.rho_f, self.mu_f = np.empty(len(self.fluid.triangles)), np.empty(len(self.fluid.triangles))
            for part in self.parts:
                self.rho_f[part.triangles], self.mu_f[part.triangles] = part.flow.rho, part.flow.mu
        self.k_input, self.rho_c_input, self.temperature_input = k, rho_c, prescribed_temperature
        self.source_input, self.flux_input, self.convection_input = heat_source_density, inward_heat_flux, convection
        self.beta = fluid_property(self.fluid, beta, "isobaric_expansion_coefficient", positive=False)
        self.t_ref = t_ref
        self.g = g
        # heat on the whole mesh (P2), as galerkin.conjugate_heat with element_order=2
        space = _p2.space(mesh)
        self.space = space
        self.n_t = space.size
        self.k = per_triangle(mesh, k, "thermal_conductivity", positive=True)
        self.rho_c = per_triangle(mesh, rho_c, "volumetric_heat_capacity", positive=False)
        if np.any(self.rho_c[self.chosen] <= 0):
            raise ValueError("volumetric_heat_capacity must be > 0 in every fluid region")
        grad, area, bary, weights, points = _p2.affine_geometry(mesh)
        self.grad = grad
        self.w = area[:, None] * weights[None, :]
        self.q = source_values(mesh, heat_source_density, points)
        self.phi = _p2.basis(bary)                                      # (Q, 6)
        self.dphi = _p2.basis_gradients(grad, bary)                     # (T, Q, 6, 2)
        gg = np.einsum("tad,tbd->tab", grad, grad)
        self.lap = np.concatenate([4 * np.einsum("taa->ta", gg),
                                   np.stack([8 * gg[:, i, j] for i, j in _p2.LOCAL_EDGES], axis=1)], axis=1)
        self.stabilization = stabilization
        cells = space.cells
        self.cells = cells
        self.K = self._matrix(np.einsum("t,tq,tqid,tqjd->tij", self.k, self.w, self.dphi, self.dphi))
        self.F = np.bincount(cells.ravel(), weights=np.einsum("tq,qi,tq->ti", self.w, self.phi, self.q).ravel(),
                             minlength=self.n_t)
        exterior_local = exterior_mask(t)
        tri_index, local_index = np.nonzero(exterior_local)
        ab = local_edges(t)[tri_index, local_index]
        exterior_oriented = np.concatenate([ab, tri_index[:, None]], axis=1)
        exterior_key = {(min(a, b), max(a, b)): (a, b, k_) for a, b, k_ in exterior_oriented.tolist()}

        def tagged(tag, name):
            return tag_edges(mesh, exterior_oriented, exterior_key, tag, name)

        s = EDGE_POINTS
        edge_shape = np.stack([(1 - s) * (1 - 2 * s), s * (2 * s - 1), 4 * s * (1 - s)], axis=1)

        def edge_dofs(rows):
            return np.concatenate([rows[:, :2], np.array([[space.edge_dof[(min(a, b), max(a, b))]]
                                                          for a, b in rows[:, :2].tolist()],
                                                         dtype=int).reshape(-1, 1)], axis=1)

        def lengths(rows):
            return np.linalg.norm(p[rows[:, 1]] - p[rows[:, 0]], axis=1)

        self.G = np.zeros(self.n_t)
        for tag, value in (inward_heat_flux or {}).items():
            q_in = finite_scalar(value, f"inward_heat_flux[{tag!r}]")
            rows = tagged(tag, "inward_heat_flux")
            local = -q_in * lengths(rows)[:, None] * (EDGE_WEIGHTS @ edge_shape)[None, :]
            self.G += np.bincount(edge_dofs(rows).ravel(), weights=local.ravel(), minlength=self.n_t)
        self.H = sp.csr_matrix((self.n_t, self.n_t))
        self.ambient = []                                   # (dofs, ambient temperature) per convection tag
        self.Bc = np.zeros(self.n_t)
        mass = np.einsum("q,qi,qj->ij", EDGE_WEIGHTS, edge_shape, edge_shape)
        for tag, pair in (convection or {}).items():
            if not isinstance(pair, (tuple, list)) or len(pair) != 2:
                raise ValueError(f"convection[{tag!r}] must be an (h, ambient_temperature) pair")
            h = finite_scalar(pair[0], f"convection[{tag!r}] heat_transfer_coefficient")
            ambient = finite_scalar(pair[1], f"convection[{tag!r}] ambient_temperature")
            if h < 0:
                raise ValueError(f"convection[{tag!r}] heat_transfer_coefficient must be >= 0")
            rows = tagged(tag, "convection")
            dofs = edge_dofs(rows)
            self.ambient.append((np.unique(dofs), ambient))
            local = h * lengths(rows)[:, None, None] * mass[None]
            self.H = self.H + sp.csr_matrix((local.ravel(), (np.repeat(dofs, 3, axis=1).ravel(),
                                                             np.tile(dofs, (1, 3)).ravel())), (self.n_t, self.n_t))
            self.Bc += np.bincount(dofs.ravel(), weights=(h * ambient * lengths(rows)[:, None]
                                                          * (EDGE_WEIGHTS @ edge_shape)[None, :]).ravel(),
                                   minlength=self.n_t)
        self.fixed_t = prescribed_temperatures(mesh, prescribed_temperature, 2, space, self.n_t,
                                               exterior_oriented[:, :2], tagged)
        dof_labels = _p2.labels(space, labels)
        self.dof_labels = dof_labels
        supported = np.zeros(components, dtype=bool)
        for dof in self.fixed_t:
            supported[dof_labels[dof]] = True
        robin = np.flatnonzero(np.asarray(abs(self.H).sum(axis=1)).ravel() > 0)
        supported[np.unique(dof_labels[robin])] = True
        if self.storage_fixes_level:                       # in time, a component that stores heat is well posed
            supported[np.unique(labels[mesh.triangles[self.rho_c > 0, 0]])] = True
        if not supported.all():
            raise ValueError("each connected component requires prescribed_temperature or a positive convection "
                             "heat_transfer_coefficient")
        # each part's P2 dofs in the whole mesh's P2 numbering (the sub-meshes keep every triangle's vertex order)
        u_offset = p_offset = 0
        for part in self.parts:
            fl = part.flow
            nodes = self.fluid_nodes[part.nodes]
            part.dof_map = np.concatenate([nodes, np.array([space.edge_dof[tuple(sorted((int(nodes[a]), int(nodes[b]))))]
                                                            for a, b in fl.space.edges.tolist()], dtype=int)])
            assert len(part.dof_map) == fl.n2 and len(part.nodes) == fl.n1
            # the part's triangles' P2 dofs in the whole mesh (aligned with fl.space.cells)
            part.cells_t = cells[self.chosen[part.triangles]]
            part.u_offset, part.p_offset = u_offset, p_offset
            u_offset, p_offset = u_offset + 2 * fl.n2, p_offset + fl.n1
            part.fixed_u = np.concatenate([fl.fixed, fl.fixed + fl.n2])
            part.free_u = np.setdiff1d(np.arange(2 * fl.n2), part.fixed_u)
            # enclosed: the part's pressure is fixed up to a constant; one of its pressure nodes is held at 0 during
            # the solve (its continuity row, implied by the others, is dropped) and the result is shifted to zero
            # mean over the part. A mean-value multiplier gives the same solution but a dense row that multiplies
            # the LU fill.
            part.gauge = fl.enclosed()
            if part.gauge:
                self._check_zero_net_flux(part, len(self.parts))
            part.free_p = self._free_pressure(part)
        self.n_u, self.n_p = u_offset, p_offset
        self.P = stacked([sp.csr_matrix((np.ones(2 * part.flow.n2),
                                          (np.concatenate([part.dof_map, part.dof_map + self.n_t]),
                                           np.arange(2 * part.flow.n2))), (2 * self.n_t, 2 * part.flow.n2))
                           for part in self.parts], horizontal=True)
        # unknowns: velocity (every part's x then y components, part after part), pressure (part after part),
        # temperature
        self.fixed_u = np.concatenate([part.fixed_u + part.u_offset for part in self.parts])
        self.free_u = np.concatenate([part.free_u + part.u_offset for part in self.parts])
        self.free_p = np.concatenate([part.free_p + part.p_offset for part in self.parts])
        self.gauge = any(part.gauge for part in self.parts)
        self.fixed_tt = np.array(sorted(self.fixed_t), dtype=int)
        self.free_t = np.setdiff1d(np.arange(self.n_t), self.fixed_tt)
        self.elimination = None                    # of the Jacobians, which share a pattern

    @staticmethod
    def fluid_parts(fluid, rho, mu, prescribed, traction, force, flow_class):
        """The fluid's parts (``fluid_parts``); galerkin.buoyant_flow's system calls its module's own name."""
        if flow_class is NavierStokes:
            return fluid_parts(fluid, rho, mu, prescribed, traction, force)
        return fluid_parts(fluid, rho, mu, prescribed, traction, force, flow_class)

    @staticmethod
    def _check_zero_net_flux(part, count):
        """An enclosed part's prescribed velocity must carry zero net flux, as galerkin.navier_stokes requires: its
        continuity rows then sum to zero, which is what lets one of them be dropped for the held pressure node."""
        fl = part.flow
        u = np.zeros(2 * fl.n2)
        if len(fl.fixed):
            values = np.array([fl.held[d] for d in fl.fixed.tolist()])
            u[fl.fixed], u[fl.fixed + fl.n2] = values[:, 0], values[:, 1]
        flux = fl.boundary_flux(u)
        scale = fl.boundary_flux(u, absolute=True)
        if abs(flux) > 1e-12 * max(scale, np.finfo(float).tiny):
            which = "" if count == 1 else f" of the fluid part with regions {', '.join(map(repr, part.region_names))}"
            raise ValueError(f"with velocity prescribed on the whole boundary{which} it must carry zero net flux (it "
                             f"carries {flux:.3e} m^2/s per metre of depth): incompressible flow has nowhere to go; "
                             "open a boundary (a traction or no condition) or balance the inflow and outflow")

    @staticmethod
    def _free_pressure(part):
        """The part's pressure unknowns: all its nodes, or all but the first when the part is enclosed."""
        return np.arange(1, part.flow.n1) if part.gauge else np.arange(part.flow.n1)

    def zero_mean(self, pressure):
        """The pressure with its mean over each enclosed part removed, as galerkin.navier_stokes."""
        pressure = pressure.copy()
        for part in self.parts:
            if part.gauge:
                fl, sl = part.flow, slice(part.p_offset, part.p_offset + part.flow.n1)
                pressure[sl] = pressure[sl] - (fl.mean @ pressure[sl]) / fl.mean.sum()
        return pressure

    @property
    def n_fluid_dofs(self):
        return len(self.fluid.nodes) + len(self.fluid_space.edges)

    @property
    def fluid_space(self):
        if not hasattr(self, "_fluid_space"):
            self._fluid_space = self.flow.space if len(self.parts) == 1 else _p2.space(self.fluid)
        return self._fluid_space

    def fluid_dofs(self, part):
        """The part's P2 dofs in the fluid sub-mesh's P2 numbering (its nodes, then its edges' midpoints)."""
        if len(self.parts) == 1:
            return np.arange(part.flow.n2)
        space = self.fluid_space
        return np.concatenate([part.nodes, np.array([space.edge_dof[tuple(sorted((int(part.nodes[a]),
                                                                                  int(part.nodes[b]))))]
                                                     for a, b in part.flow.space.edges.tolist()], dtype=int)])

    def to_fluid(self, u, pressure):
        """(velocity (n_f + e_f, 2), pressure (n_f,), edges) on the fluid sub-mesh from the unknowns."""
        if len(self.parts) == 1:
            n2 = self.flow.n2
            return np.stack([u[:n2], u[n2:]], axis=1), pressure, self.flow.space.edges
        velocity, out = np.zeros((self.n_fluid_dofs, 2)), np.zeros(len(self.fluid.nodes))
        for part in self.parts:
            u_k, n2 = u[self.velocity_slice(part)], part.flow.n2
            velocity[self.fluid_dofs(part)] = np.stack([u_k[:n2], u_k[n2:]], axis=1)
            out[part.nodes] = pressure[self.pressure_slice(part)]
        return velocity, out, self.fluid_space.edges

    def from_fluid(self, velocity, pressure):
        """The unknowns (u, pressure) from a velocity and pressure on the fluid sub-mesh."""
        if len(self.parts) == 1:
            return np.concatenate([velocity[:, 0], velocity[:, 1]]), pressure.copy()
        u, p = np.zeros(self.n_u), np.zeros(self.n_p)
        for part in self.parts:
            dofs = self.fluid_dofs(part)
            u[self.velocity_slice(part)] = np.concatenate([velocity[dofs, 0], velocity[dofs, 1]])
            p[self.pressure_slice(part)] = pressure[part.nodes]
        return u, p

    def velocity_slice(self, part):
        return slice(part.u_offset, part.u_offset + 2 * part.flow.n2)

    def pressure_slice(self, part):
        return slice(part.p_offset, part.p_offset + part.flow.n1)

    def _matrix(self, local, cols=None):
        cells = self.cells
        rows = np.repeat(cells, 6, axis=1).ravel()
        c = np.tile(cells if cols is None else cols, (1, 6)).ravel()
        return sp.csr_matrix((local.ravel(), (rows, c)), (self.n_t, self.n_t))

    def held_state(self):
        """u with its prescribed values, zero pressure and T with its prescribed values."""
        u = np.zeros(self.n_u)
        for part in self.parts:
            fl, o = part.flow, part.u_offset
            if len(fl.fixed):
                values = np.array([fl.held[d] for d in fl.fixed.tolist()])
                u[o + fl.fixed], u[o + fl.fixed + fl.n2] = values[:, 0], values[:, 1]
        temperature = np.zeros(self.n_t)
        for dof, value in self.fixed_t.items():
            temperature[dof] = value
        return u, np.zeros(self.n_p), 0.0, (self.conduction(temperature) if START == "conduction"
                                            else self.mean_start(temperature))

    @property
    def anchor(self):
        """The level the heat rows are measured from: the mean prescribed temperature, else the mean ambient
        temperature of the convection conditions (a convection-only case), else 0."""
        if self.fixed_t:
            return float(np.mean(list(self.fixed_t.values())))
        if self.ambient:
            return float(np.mean([ambient for _dofs, ambient in self.ambient]))
        return 0.0

    def mean_start(self, temperature):
        """The prescribed temperatures, and every free temperature at the mean of the prescribed ones in its
        connected component (with none there, the mean ambient temperature of its convection conditions): a start at
        0 K would put a false layer of the full temperature scale next to every wall, and the conduction solution is a
        poorer start for the flow than a uniform field (registered comparison in the docs)."""
        out = temperature.copy()
        labels = self.dof_labels
        fixed = np.array(sorted(self.fixed_t), dtype=int)
        for component in np.unique(labels):
            members = labels == component
            held = fixed[members[fixed]] if len(fixed) else fixed
            if len(held):
                level = float(np.mean(temperature[held]))
            else:
                ambient = [a for dofs, a in self.ambient if np.any(members[dofs])]
                level = float(np.mean(ambient)) if ambient else 0.0
            free = members.copy()
            if len(fixed):
                free[fixed] = False
            out[free] = level
        return out

    def conduction(self, temperature):
        """The conduction solution at rest (u = 0) with the prescribed temperatures, the start of Newton: a start at
        0 K would put a false layer of the full temperature scale next to every wall."""
        A_T, rhs, _dT_du = self.heat_parts(np.zeros(self.n_u), temperature)
        ft, fixed = self.free_t, self.fixed_tt
        out = temperature.copy()
        if len(ft):
            load = rhs - A_T[:, fixed] @ temperature[fixed] if len(fixed) else rhs
            out[ft] = splu(A_T[ft][:, ft].tocsc(), permc_spec="COLAMD").solve(load[ft])
        return out

    # heat -----------------------------------------------------------------------------------
    def _velocity_local(self, u):
        whole = self.P @ u
        return np.stack([whole[:self.n_t], whole[self.n_t:]], axis=-1)[self.cells]      # (T, 6, 2)

    def heat_parts(self, u, temperature, time_term=None):
        """The heat residual pieces and the Jacobian blocks dR_T/dT and dR_T/du (u in the fluid numbering).

        time_term: None (steady), or (c, h, anchor) for a time step whose discrete derivative is c T - h (h a field
        at the P2 dofs; anchor the temperature the rows' increments are taken from): the matrix gains c M_T
        (``self.mass_t``, int rho_c phi_i phi_j), the right-hand side M_T (h - c anchor), and the SUPG strong
        residual rho_c (c T - h)."""
        u_local = self._velocity_local(u)
        u_q = self.phi @ u_local                                                  # (T, Q, 2)
        stream = np.matmul(self.dphi, u_q[..., None])[..., 0]                     # u . grad phi_j
        T_local = temperature[self.cells]
        dT = np.matmul(T_local[:, None, None, :], self.dphi)[:, :, 0]              # grad T
        lap_T = np.einsum("tj,tj->t", self.lap, T_local)                           # Laplacian of T (constant)
        rc = self.rho_c
        w_rc = rc[:, None] * self.w
        advection = np.matmul(np.swapaxes(w_rc[..., None] * self.phi, 1, 2), stream)
        # d/du of int rho_c phi_i (u . grad T): component c, column N_j (u's P2 basis = phi)
        products = basis_products(self.phi)
        d_adv = [((w_rc * dT[..., c]) @ products).reshape(-1, 6, 6) for c in range(2)]
        if self.stabilization == "supg":
            centroid = _p2.basis(np.full((1, 3), 1.0 / 3.0))[0]
            u_c = np.einsum("i,tic->tc", centroid, u_local)
            speed = np.linalg.norm(u_c, axis=1)
            projected = np.abs(np.einsum("tc,tac->ta", u_c, self.grad)).sum(axis=1)
            h_stream = np.where(projected > 0, 2 * speed / np.where(projected > 0, projected, 1.0), 0.0)
            tau = supg_tau(speed, h_stream, rc, self.k, 2)                             # lagged: not differentiated
            operator = rc[:, None, None] * stream - (self.k[:, None] * self.lap)[:, None, :]
            w_tau = tau[:, None] * self.w
            streamed = np.swapaxes(w_tau[..., None] * stream, 1, 2)                    # (T, 6, Q)
            supg_load = np.matmul(streamed, self.q[..., None])[..., 0]
            strong = rc[:, None] * np.einsum("tqc,tqc->tq", u_q, dT) - (self.k * lap_T)[:, None] - self.q  # (T, Q)
            if time_term is not None:                      # rho_c (c T - h) in the strong residual
                c, h, anchor = time_term
                h_q = h[self.cells] @ self.phi.T
                operator = operator + c * rc[:, None, None] * self.phi[None]
                supg_load = supg_load + np.matmul(streamed, (rc[:, None] * (h_q - c * anchor))[..., None])[..., 0]
                strong = strong + rc[:, None] * (c * (T_local @ self.phi.T) - h_q)
            supg = np.matmul(streamed, operator)
            d_supg = [np.matmul(np.swapaxes((w_tau * strong)[..., None] * self.dphi[..., c]
                                            + (w_tau * rc[:, None] * dT[..., c])[..., None] * stream, 1, 2), self.phi)
                      for c in range(2)]
        else:
            supg = np.zeros_like(advection)
            supg_load = np.zeros((len(self.t), 6))
            d_supg = [0.0, 0.0]
        C, S = self._matrix(advection), self._matrix(supg)
        F_supg = np.bincount(self.cells.ravel(), weights=supg_load.ravel(), minlength=self.n_t)
        A_T = (self.K + C + S + self.H).tocsr()
        rhs = self.F + F_supg + self.Bc - self.G
        if time_term is not None:
            c, h, anchor = time_term
            A_T = (A_T + c * self.mass_t).tocsr()
            rhs = rhs + self.mass_t @ (h - c * anchor)
        D = sp.hstack([self._matrix(d_adv[c] + d_supg[c]) for c in range(2)]).tocsr()   # (n_t, 2 n_t) whole u
        return A_T, rhs, (D @ self.P).tocsr()

    # buoyancy -------------------------------------------------------------------------------
    def buoyancy(self, temperature, s):
        """The buoyancy load on the velocity rows and its derivative in T (columns in the whole T numbering)."""
        loads, dloads = [], []
        g = s * self.g
        for part in self.parts:
            fl = part.flow
            n_u = 2 * fl.n2
            T_q = temperature[part.cells_t] @ fl.p2_values.T                                      # (Tf, Q)
            coeff = -fl.rho * self.beta[part.triangles]                                           # (Tf,)
            load = np.zeros(n_u)
            rows, cols, vals = [], [], []
            mass = (fl.weights @ basis_products(fl.p2_values)).reshape(-1, 6, 6)
            for c in range(2):
                local = ((coeff * g[c])[:, None] * fl.weights * (T_q - self.t_ref)) @ fl.p2_values
                load += np.bincount((fl.space.cells + c * fl.n2).ravel(), weights=local.ravel(), minlength=n_u)
                rows.append(np.repeat(fl.space.cells + c * fl.n2, 6, axis=1).ravel())
                cols.append(np.tile(part.cells_t, (1, 6)).ravel())
                vals.append(((coeff * g[c])[:, None, None] * mass).ravel())
            loads.append(load)
            dloads.append(sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                                        (n_u, self.n_t)))
        if len(self.parts) == 1:
            return loads[0], dloads[0]
        return np.concatenate(loads), sp.vstack(dloads, format="csr")

    # residual and Jacobian ------------------------------------------------------------------
    def flow_residuals(self, u, pressure, f_b):
        """Per part: (momentum rows at its free velocity dofs, their scale, continuity rows, their scale)."""
        out = []
        for part in self.parts:
            fl = part.flow
            u_k, p_k, f_k = u[self.velocity_slice(part)], pressure[self.pressure_slice(part)], f_b[self.velocity_slice(part)]
            Cu = fl.oseen(u_k)
            r_u = fl.A @ u_k + Cu @ u_k + fl.B.T @ p_k - fl.load - f_k
            s_u = abs(fl.A) @ np.abs(u_k) + abs(Cu) @ np.abs(u_k) + abs(fl.B.T) @ np.abs(p_k) + np.abs(fl.load) \
                + np.abs(f_k)
            extra = self.momentum_term(part, u_k)
            if extra is not None:                          # a time step's c M u - M h and its scale
                r_u, s_u = r_u + extra[0], s_u + extra[1]
            r_p = (fl.B @ u_k)[part.free_p]
            s_p = (abs(fl.B) @ np.abs(u_k))[part.free_p]
            out.append((r_u[part.free_u], s_u[part.free_u], r_p, s_p, Cu))
        return out

    def residual(self, u, pressure, multiplier, temperature, s, jacobian=False):
        """(normalized residual, residual vector on the unknowns[, Jacobian]) at fraction s of gravity.

        Every part's momentum and continuity rows are normalized by their own scale (a slow part is not measured
        against a fast one); the normalized residual is the largest of them and the heat rows'."""
        f_b, df_b = self.buoyancy(temperature, s)
        flows = self.flow_residuals(u, pressure, f_b)
        anchor = self.anchor
        term = self.heat_time_term(anchor)
        A_T, rhs, dT_du = self.heat_parts(u, temperature) if term is None else self.heat_parts(u, temperature, term)
        increment = temperature - anchor
        held = self.H @ np.full(self.n_t, anchor)
        r_t = A_T @ increment - (rhs - held)
        s_t = abs(A_T) @ np.abs(increment) + np.abs(rhs - held)
        # the scales never fall below the rows' own rounding at the absolute level, where T (in K) is stored
        # (galerkin._rounding_floor): the heat rows' terms with |T|, the buoyancy with |T| + |T_ref|; continuity
        # rows are bounded by their own scale |B| |u|
        absolute_t = abs(A_T) @ np.abs(temperature) + np.abs(rhs) + np.abs(held)
        if term is not None:                               # a time step's history at its absolute level
            absolute_t = absolute_t + self.heat_time_absolute(term)
        # the heat terms' size at the absolute level summed over every heat row: the rounding of a heat rate is a
        # few eps of it (galerkin.transient_buoyant_flow does not warn of a balance whose largest term is there)
        self.heat_absolute = float(np.sum(absolute_t))
        absolute_t = absolute_t[self.free_t]
        absolute_b = abs(df_b) @ (np.abs(temperature) + abs(self.t_ref))
        # with a velocity scale (a time step's hook), the momentum and continuity rows' sizes at it join them
        least = [self.velocity_floor(part) for part in self.parts]
        absolute_u = [np.append(absolute_b[self.velocity_slice(part)][part.free_u], m) if m else
                      absolute_b[self.velocity_slice(part)][part.free_u] for part, (m, _c) in zip(self.parts, least)]
        absolute_p = [np.append(np.abs(f[3]), c) if c else np.abs(f[3]) for f, (_m, c) in zip(flows, least)]
        # the size of every row's terms, whose roundings galerkin._buoyant_flow_stop estimates the effect of
        self.terms = np.concatenate([f[1] + absolute_b[self.velocity_slice(part)][part.free_u]
                                     for part, f in zip(self.parts, flows)] + [f[3] for f in flows] + [absolute_t])
        # below FACTOR eps the floor would exceed the terms themselves: a smaller tolerance floors at them
        tolerance = max(self.tolerance, FACTOR * float(np.finfo(float).eps))
        groups = []
        for f, a_u, a_p in zip(flows, absolute_u, absolute_p):
            groups += [(f[0], f[1], a_u), (f[2], f[3], a_p)]
        groups.append((r_t[self.free_t], s_t[self.free_t], absolute_t))
        norm = max(floored_ratio(r, sc, a, tolerance) for r, sc, a in groups)
        # the same in the rows' own scale, without the floor, and how many roundings of their terms the groups still
        # above the tolerance there are: what galerkin._rounding_floor.rounding_stop needs
        own = [floored_ratio(r, sc, np.zeros(1), tolerance) for r, sc, _a in groups]
        self.own_norm = max(own)
        self.rounding_multiple = max([rounding_multiple(r, a) for (r, _sc, a), o in zip(groups, own) if o > tolerance],
                                     default=0.0)
        self.at_rounding = all(at_rounding(r, a) for r, _sc, a in groups)
        # measured at the default tolerance whatever the run's: the resolution rounding allows does not depend on it
        self.heat_floor_excess = floor_excess(s_t[self.free_t], absolute_t, TOLERANCE)
        self.part_norms = [max(floored_ratio(f[0], f[1], a_u, tolerance), floored_ratio(f[2], f[3], a_p, tolerance))
                           for f, a_u, a_p in zip(flows, absolute_u, absolute_p)]
        vector = np.concatenate([f[0] for f in flows] + [f[2] for f in flows] + [r_t[self.free_t]])
        if not jacobian:
            return norm, vector
        J_uu, B = [], []
        for part, f in zip(self.parts, flows):
            fl, u_k = part.flow, u[self.velocity_slice(part)]
            J = fl.A + f[4] + fl.newton_part(u_k)
            extra = self.momentum_jacobian(part)
            J = (J if extra is None else J + extra).tocsr()
            J_uu.append(J[part.free_u][:, part.free_u])
            B.append(fl.B.tocsr()[part.free_p][:, part.free_u])
        J_uu, B = diagonal(J_uu), diagonal(B)
        fu, ft = self.free_u, self.free_t
        blocks = [[J_uu, B.T, -df_b[fu][:, ft]],
                  [B, None, None],
                  [dT_du[ft][:, fu], None, A_T[ft][:, ft]]]
        return norm, vector, sp.bmat(blocks, format="csc")

    def factor(self, matrix):
        """The factorization of a Jacobian."""
        return splu(matrix, permc_spec="COLAMD")

    # time-step hooks: none in the steady system (galerkin.transient_buoyant_flow overrides them)
    def momentum_term(self, part, u_k):
        """An extra term of the part's momentum rows and its scale, or None."""
        return None

    def momentum_jacobian(self, part):
        """Its derivative in the part's velocity, or None."""
        return None

    def heat_time_term(self, anchor):
        """``heat_parts``'s time_term, or None."""
        return None

    def heat_time_absolute(self, term):
        """The time term's size at the absolute temperature level on every heat row, for the rounding floor."""
        return 0.0

    def velocity_floor(self, part):
        """(momentum, continuity) row sizes at an absolute velocity scale, for the rounding floor: none here."""
        return 0.0, 0.0

    def without_flow_forcing(self, u, pressure, s):
        """u and the pressure with every part that nothing drives set to zero (a steady solve's hook): with s g = 0, no
        body force or traction and every prescribed velocity zero, u = 0 and p = 0 solve that part's rows exactly, and
        a Newton step leaves there only round-off (about 1e-35 m/s), which its own rows' scale, itself round-off,
        cannot judge."""
        if np.any(s * self.g != 0):
            return u, pressure
        u, pressure = u.copy(), pressure.copy()
        for part in self.parts:
            fl = part.flow
            held = all(not np.any(np.asarray(fl.held[d], dtype=float)) for d in fl.fixed.tolist())
            if held and not np.any(fl.load):
                u[self.velocity_slice(part)] = 0.0
                pressure[self.pressure_slice(part)] = 0.0
        return u, pressure

    def newton_step(self, splu, J, vector):
        """(step, lu) with J step = -vector after one step of iterative refinement; RuntimeError when J is singular.
        J may have further unknowns after the velocities, pressures and temperatures: the parts' absolute pressures of
        galerkin.low_mach_buoyant_flow.

        A J large enough is factored by nested dissection with diagonal pivots; when that step does not solve every
        equation to 1e-10 of its terms, and when J is small, with partial pivoting. splu: SciPy's, as the calling
        module names it."""
        def solution(lu):
            step = lu.solve(-vector)
            return step + lu.solve(-vector - J @ step), lu
        if not sp.issparse(J):                                  # a magnetic field's Jacobian: a sparse one and a rank-one part
            return solution(self.factor(J))
        if self.elimination is None:
            nodes = np.concatenate([np.tile(part.dof_map, 2)[part.free_u] for part in self.parts]
                                   + [part.dof_map[part.free_p] for part in self.parts] + [self.free_t])
            pressure = np.zeros(len(nodes), dtype=bool)
            pressure[len(self.free_u):len(self.free_u) + len(self.free_p)] = True
            points, edges = self.mesh.nodes, self.space.edges
            points = np.concatenate([points, 0.5 * (points[edges[:, 0]] + points[edges[:, 1]])])
            fields = np.arange(len(nodes))
            self.elimination = Elimination(points[nodes], nodes, pressure, kept=fields,
                                           tail=np.arange(len(nodes), J.shape[0]))
        sizes = [len(self.free_u), len(self.free_p), len(self.free_t)]
        sizes.append(J.shape[0] - sum(sizes))
        if self.elimination.pays(J):
            try:
                with np.errstate(all="ignore"):                    # a wrong factor may overflow
                    step, lu = solution(self.elimination.factor(splu, J))
                    if balanced(J, step, -vector, sizes):
                        return step, lu
            except RuntimeError:
                pass
            self.elimination.failed = True
            result = solution(self.factor(J))
            self.elimination.pivoted()
            return result
        return solution(self.factor(J))

    def update(self, u, pressure, multiplier, temperature, step):
        fu, ft = self.free_u, self.free_t
        u, pressure, temperature = u.copy(), pressure.copy(), temperature.copy()
        a = len(fu)
        u[fu] += step[:a]
        b = a + len(self.free_p)
        pressure[self.free_p] += step[a:b]
        temperature[ft] += step[b:]
        return u, pressure, multiplier, temperature


def refuse_two_conditions(first, a, second, b):
    """A boundary tag in both ``first`` and ``second`` would get two conditions; only string tags are compared."""
    both = sorted(t for t in (a or {}) if isinstance(t, str) and t in (b or {}))
    if both:
        raise ValueError(f"boundary tag(s) {both} are in both {first} and {second}: give each boundary one condition")


def outside_data(system, temperature):
    """[what galerkin.conjugate_heat says about a temperature outside its data] for the coupled solution's own heat."""
    ambient = [float(pair[1]) for pair in (system.convection_input or {}).values() if pair[0] > 0]
    sources = [float(system.q.min()), float(system.q.max())] + [float(q) for q in (system.flux_input or {}).values()]
    text = _resolution.finding(system.cells, temperature, 2, None, None, temperature[system.fixed_tt].tolist() + ambient,
                               (min(sources), max(sources)))[1]
    return [text] if text else []


def flow_warnings(system, temperature, velocity=None):
    out = []
    fluid_dofs = np.unique(np.concatenate([part.cells_t.ravel() for part in system.parts]))
    T_f = temperature[fluid_dofs]
    beta_max = float(system.beta.max()) if len(system.beta) else 0.0
    spread = float(np.max(np.abs(T_f - system.t_ref))) if len(T_f) else 0.0
    if beta_max * spread > NON_BOUSSINESQ:
        out.append(f"non-Boussinesq: beta * max|T - T_ref| over the fluid is {beta_max * spread:.3g} (above "
                   f"{NON_BOUSSINESQ:g}); the density changes too much for the Boussinesq model, whose results "
                   "then lose accuracy; for a gas, galerkin.low_mach_buoyant_flow.solve_low_mach_buoyant_flow models the "
                   "variable density (an ideal gas in enclosed fluid parts, steady)"
                   + ("; the temperature laws for mu and k do not change that: the density is still constant "
                      "(Boussinesq) except in the buoyancy, so the large-dT density effect is not modelled"
                      if getattr(system, "variable", False) else ""))
    levels = list(system.fixed_t.values()) + [ambient for _dofs, ambient in system.ambient]
    driven = (len(levels) > 1 and float(np.ptp(levels)) > 0) or bool(np.any(system.G)) or bool(np.any(system.F))
    excess = float(getattr(system, "heat_floor_excess", 0.0))
    if driven and excess > WARN_EXCESS:
        level = float(np.max(np.abs(temperature)))
        spread = float(np.ptp(temperature))
        resolved = np.finfo(float).eps * level / spread if spread > 0 else np.inf
        # a stop above the rounding of the terms (rounding_multiple x > STOP_REPORTED; the rounding itself is
        # 0.1-0.25) leaves the velocity at least about STOP_ERROR x eps T0 / dT off: say so, not the converged value
        multiple = float(getattr(system, "stop_rounding_multiple", 0.0))
        if multiple > STOP_REPORTED:
            accuracy = (f"Newton stopped with its residual at {multiple:.2g} eps of its terms, above their rounding, "
                        f"so the velocity can be wrong by at least about {STOP_ERROR * multiple * resolved:.1e} "
                        f"(eps T0 / dT = {resolved:.1e} once converged)")
        else:
            accuracy = (f"The velocity can be wrong by at least about eps T0 / dT = {resolved:.1e}, with or without "
                        "convection")
        # neither number is a bound: both were measured on a side-heated air square, and with heat entering through
        # a wall flux or a volume source the error was larger
        out.append(f"rounding limits the resolution: temperature differences of {spread:.2g} K at a level of "
                   f"{level:.6g} K are below the rounding of the heat rows (their floor is {excess:.2g} times their own "
                   f"scale). {accuracy}; solve with temperatures measured from a nearby level (T - T_ref) where the "
                   "inputs allow it, or with larger differences")
    rayleigh = {}
    g = float(np.linalg.norm(system.g))
    fl = system.fluid
    direction = system.g / g if g > 0 else np.array([0.0, -1.0])
    for r, name in enumerate(fl.region_names):
        tri = np.flatnonzero(fl.regions == r)
        if not len(tri):
            continue
        dofs = np.unique(system.cells[system.chosen[tri]])
        dT = float(np.ptp(temperature[dofs]))
        nodes = fl.nodes[np.unique(fl.triangles[tri])]
        extent = float(np.ptp(nodes @ direction))
        parent = system.chosen[tri]
        rho = float(system.rho_f[tri].mean())
        mu = float(system.mu_f[tri].mean())
        k = float(system.k[parent].mean())
        rc = float(system.rho_c[parent].mean())
        beta = float(system.beta[tri].mean())
        ra = g * beta * dT * extent**3 / ((mu / rho) * (k / rc))
        rayleigh[name] = ra
        if ra > TURBULENT_RAYLEIGH:
            out.append(f"turbulence likely: the Rayleigh estimate of fluid region {name!r} is {ra:.3g} (above "
                       f"{TURBULENT_RAYLEIGH:g}); this steady laminar model may not hold there")
        if velocity is not None and ra > ONSET_RAYLEIGH and g > 0:
            peclet = float(np.max(np.linalg.norm(velocity[dofs], axis=1))) * extent / (k / rc)
            # the area mean of grad T . g over the region (exact for P2: the gradient is linear on each triangle)
            gradient = np.einsum("tqid,ti->tqd", system.dphi[parent], temperature[system.cells[parent]])
            along = float(np.einsum("tq,tqd,d->", system.w[parent], gradient, direction))
            if peclet < REST_PECLET and along > 0:
                out.append(f"at rest above onset: fluid region {name!r} is heated from below (its temperature rises "
                           f"along g) with a Rayleigh estimate of {ra:.3g}, above {ONSET_RAYLEIGH:g} (the onset of an unbounded layer), yet its flow is at "
                           f"rest (max|u| L / alpha = {peclet:.2g}). The rest state solves the equations but is "
                           "usually unstable here, and Newton found it; to reach the convective state, solve once "
                           "with a body_force_density of the size of the buoyancy rho beta dT |g|, shaped as one roll, "
                           "and pass that result as initial=")
    return out, rayleigh
