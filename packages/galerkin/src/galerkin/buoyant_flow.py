# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""2D steady laminar buoyant flow: Boussinesq natural convection in fluid regions, conduction in solid regions.

Solves, per metre of depth, on one conforming triangle mesh in metres,

    rho (u . grad) u - div(2 mu eps(u)) + grad p = -rho beta (T - T_ref) g,   div u = 0      in the fluid,
    rho_c u . grad T - div(k grad T) = Q                                                      everywhere,

with u = 0 in the solids and on the fluid–solid interface (no slip), and T continuous across it. The velocity
is Taylor–Hood P2 and the pressure P1 on the fluid regions' sub-mesh (``galerkin.conjugate_heat.region_submesh``);
the temperature is P2 on the whole mesh. The heat terms, their SUPG stabilization and the boundary conditions are
``galerkin.conjugate_heat``'s; the flow terms are ``galerkin.navier_stokes``'s. rho, mu and beta are constant per
fluid region, k and rho_c per region (Boussinesq: the density varies only in the buoyancy term).

The coupled system in (u, p, T) is solved by Newton's method with the full Jacobian (the convection, the
buoyancy's dependence on T and the heat advection's dependence on u), except that the SUPG parameter tau is
evaluated at the current iterate and not differentiated: with ``stabilization="none"`` the Jacobian is exact.
When Newton does not reach the tolerance, gravity is ramped (continuation): g/2^k, ..., g, each step started
from the last. The result keeps the path.

The fluid may fall into parts that share no edge (two air gaps with a pane between them): each part gets its own
Navier–Stokes block in the one Newton system, with its own pressure gauge and its own residual scale; parts that
share only a vertex are refused.

The returned temperature and heat rates are those of ``galerkin.conjugate_heat.solve_conjugate_heat`` called
with the converged velocity (so its heat-rate identities hold as documented there); they agree with the coupled
solution's temperature to the Newton tolerance (``temperature_agreement``). NumPy and SciPy only. See
docs/packages/galerkin/buoyant_flow.md.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from . import _electrostatics_p2 as _p2
from ._navier_stokes_common import NavierStokes
from ._public import ResultSurface, refuse_tagged_text, refuse_text
from ._rounding_floor import (FACTOR, STOP_ERROR, STOP_NOISE, STOP_REPORTED, STOP_ROUNDING, WARN_EXCESS, at_rounding,
                              floor_excess, floored_ratio, rounding_multiple, rounding_stop)
from ._conjugate_heat_common import (EDGE_POINTS, EDGE_WEIGHTS, exterior_mask, local_edges, per_triangle,
                                     prescribed_temperatures, source_values, supg_tau, tag_edges)
from .conjugate_heat import ConjugateHeatResult, region_submesh
from .conjugate_heat import solve_conjugate_heat as _solve_heat   # renamed: the conjugation scan matches the word
from .core.backend import is_live
from .core.checks import finite_scalar, readonly_copy
from .core.materials import region_property
from .core.triangles import triangle_geometry
from .mesh import Mesh

__all__ = ["BuoyantFlowConvergenceError", "BuoyantFlowResult", "solve_buoyant_flow"]

TOLERANCE = 1e-10                 # normalized residual of the coupled system, as galerkin.navier_stokes
NEWTON_ITERATIONS = 30            # per continuation step
STALL_AFTER, STALL_DROP = 10, 1e-3  # a step stops early when, after 10 iterations, the residual has not fallen 1e3-fold
CONTINUATION_STEPS = 8            # default largest number of gravity steps
NON_BOUSSINESQ = 0.1              # beta * max|T - T_ref| over the fluid above this: warned
TURBULENT_RAYLEIGH = 1e8          # a Rayleigh estimate above this: warned
ONSET_RAYLEIGH = 1708.0           # onset of an unbounded layer between rigid plates (a closed cavity's is higher)
START = "mean"                    # Newton's start: "mean" (prescribed mean per component) or "conduction"
REST_PECLET = 1.0                 # ... with max|u| L / alpha below this is warned (the rest state is usually unstable)
INTERFACE = "interface"


class BuoyantFlowConvergenceError(RuntimeError):
    """Newton with continuation did not reach the tolerance; no result is returned.

    ``fraction`` is the largest fraction of g at which the coupled system converged (0.0 if none), ``residual``
    the normalized residual of the last attempt and ``path`` the steps tried (fraction, iterations, residual,
    converged)."""

    def __init__(self, message, fraction, residual, path):
        super().__init__(message)
        self.fraction, self.residual, self.path = fraction, residual, tuple(path)


@dataclass(frozen=True)
class BuoyantFlowResult(ResultSurface):
    """A steady buoyant flow, per metre of depth. Arrays are read-only.

    fluid_mesh: the fluid regions' sub-mesh (``region_submesh``; its interface tag is ``"interface"``);
    fluid_nodes (n_f,) the index in ``mesh`` of each fluid_mesh node. velocity (n_f + e_f, 2) m/s at the
    fluid_mesh's P2 dofs (its nodes, then the midpoints of ``velocity_edges``); pressure (n_f,) Pa at its nodes
    (the dynamic pressure: the hydrostatic rho g . x at T_ref is not included). fluid_parts: one entry per
    edge-connected part of the fluid, in the order of its first fluid triangle, each a mapping with ``regions`` (its
    fluid region names), ``nodes`` (its fluid_mesh node indices) and ``enclosed`` (the velocity is prescribed on its
    whole boundary: its pressure then has zero mean over the part, a zero of its own). temperature (N + E,) K at the P2 dofs of ``mesh`` (nodes, then
    the midpoints of ``edges``) and ``heat``, the galerkin.conjugate_heat result for the converged velocity, with
    its heat rates per dof and per tag. relative_energy_balance: |heat in - enthalpy out| over the largest term
    (heat in = generated + prescribed-temperature reactions - outward flux - outward convection; the terms include
    the gross enthalpy flow through the boundary and the gross convective heat; Taylor–Hood's discrete divergence makes it nonzero). newton_residuals: the normalized residual after every Newton step of
    the last continuation step; continuation: one entry per step tried, (fraction of g, Newton iterations,
    final residual, converged); continuation_requested: the step limit asked for. rayleigh_number: the estimate
    g beta dT L^3 / (nu alpha) per fluid region (dT the region's temperature range, L its extent along g);
    warnings: strings. stopped_at_rounding: whether the last Newton stopped at the rounding level of its terms (its
    residual in the rows' own scale still above the tolerance, the floored one below it, and stalled) rather than at
    the tolerance itself.
    """
    mesh: Mesh
    fluid_mesh: Mesh
    fluid_nodes: np.ndarray
    velocity: np.ndarray
    velocity_edges: np.ndarray
    fluid_parts: tuple
    pressure: np.ndarray
    temperature: np.ndarray
    edges: np.ndarray
    heat: ConjugateHeatResult
    temperature_agreement: float
    relative_energy_balance: float
    newton_residuals: tuple
    continuation: tuple
    continuation_requested: int
    rayleigh_number: Mapping
    peclet_number: np.ndarray
    warnings: tuple
    stopped_at_rounding: bool

    coordinate_system = "cartesian"
    BASIS = "planar"
    UNITS = MappingProxyType({"velocity": "m/s", "pressure": "Pa", "temperature": "K", "peclet_number": "1",
                              "rayleigh_number": "1", "relative_energy_balance": "1"})


# -- inputs ----------------------------------------------------------------------------------

def _vector2(value, name):
    if is_live(value):
        raise TypeError(f"{name}: galerkin.buoyant_flow takes NumPy values only")
    array = np.asarray(value)
    if array.shape != (2,) or array.dtype.kind not in "iuf" or not np.all(np.isfinite(array.astype(float))):
        raise ValueError(f"{name} must be a finite real 2-vector")
    return array.astype(float)


def _fluid_property(fluid_mesh, value, name, positive):
    if is_live(value) or (isinstance(value, Mapping) and any(is_live(v) for v in value.values())):
        raise TypeError(f"{name}: galerkin.buoyant_flow takes NumPy values only")
    out = region_property(fluid_mesh, value, name, positive=positive)
    out = np.broadcast_to(np.asarray(out, dtype=float), (len(fluid_mesh.triangles),)).copy()
    if np.any(out < 0):
        raise ValueError(f"{name} must be >= 0")
    return out


# -- fluid parts ------------------------------------------------------------------------------

class _Part:
    """One edge-connected part of the fluid: its triangles and nodes in the fluid sub-mesh, its flow system."""

    def __init__(self, triangles, nodes, flow):
        self.triangles, self.nodes, self.flow = triangles, nodes, flow

    @property
    def region_names(self):
        fluid_regions = self.flow.mesh.region_names
        return tuple(fluid_regions[r] for r in sorted(set(self.flow.mesh.regions.tolist())))

    def label(self, index):
        return f"fluid part {index} (regions {', '.join(repr(n) for n in self.region_names)})"


def _components(triangles):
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


def _part_mesh(fluid, triangles):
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


def _fluid_parts(fluid, rho, mu, prescribed, traction, force, flow_class=NavierStokes):
    """The fluid's edge-connected parts, each with its own Navier–Stokes system (one connected fluid: one part,
    on the fluid sub-mesh itself). Parts that share only a vertex are refused. ``flow_class`` builds each part's
    system from (mesh, rho, mu, prescribed, traction, force); galerkin.transient_buoyant_flow passes its transient
    one."""
    ids = _components(fluid.triangles)
    count = int(ids.max()) + 1
    if count == 1:
        return [_Part(np.arange(len(fluid.triangles)), np.arange(len(fluid.nodes)),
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
        mesh, nodes = _part_mesh(fluid, triangles)
        own = set(mesh.boundary_edges)
        parts.append(_Part(triangles, nodes, flow_class(
            mesh, rho, mu, {tag: v for tag, v in prescribed.items() if tag in own},
            None if traction is None else {tag: v for tag, v in traction.items() if tag in own}, force)))
    return parts


def _stacked(blocks, horizontal=False):
    if len(blocks) == 1:
        return blocks[0]
    return (sp.hstack if horizontal else sp.vstack)(blocks, format="csr")


def _diagonal(blocks):
    return blocks[0] if len(blocks) == 1 else sp.block_diag(blocks, format="csr")


# -- the coupled system ----------------------------------------------------------------------

class _Coupled:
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
        self.parts = (_fluid_parts(self.fluid, rho, mu, prescribed, traction, body_force_density)
                      if flow_class is NavierStokes else
                      _fluid_parts(self.fluid, rho, mu, prescribed, traction, body_force_density, flow_class))
        self.flow = self.parts[0].flow                    # the first (with one connected fluid, the only) part
        if len(self.parts) == 1:
            self.rho_f, self.mu_f = self.flow.rho, self.flow.mu
        else:
            self.rho_f, self.mu_f = np.empty(len(self.fluid.triangles)), np.empty(len(self.fluid.triangles))
            for part in self.parts:
                self.rho_f[part.triangles], self.mu_f[part.triangles] = part.flow.rho, part.flow.mu
        self.k_input, self.rho_c_input, self.temperature_input = k, rho_c, prescribed_temperature
        self.source_input, self.flux_input, self.convection_input = heat_source_density, inward_heat_flux, convection
        self.beta = _fluid_property(self.fluid, beta, "isobaric_expansion_coefficient", positive=False)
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
        self.P = _stacked([sp.csr_matrix((np.ones(2 * part.flow.n2),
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
        u_q = np.einsum("qi,tic->tqc", self.phi, u_local)
        stream = np.einsum("tqc,tqjc->tqj", u_q, self.dphi)                       # u . grad phi_j
        T_local = temperature[self.cells]
        dT = np.einsum("tqjd,tj->tqd", self.dphi, T_local)                         # grad T
        lap_T = np.einsum("tj,tj->t", self.lap, T_local)                           # Laplacian of T (constant)
        rc = self.rho_c
        advection = np.einsum("t,tq,qi,tqj->tij", rc, self.w, self.phi, stream)
        # d/du of int rho_c phi_i (u . grad T): component c, column N_j (u's P2 basis = phi)
        d_adv = [np.einsum("t,tq,qi,qj,tq->tij", rc, self.w, self.phi, self.phi, dT[..., c]) for c in range(2)]
        if self.stabilization == "supg":
            centroid = _p2.basis(np.full((1, 3), 1.0 / 3.0))[0]
            u_c = np.einsum("i,tic->tc", centroid, u_local)
            speed = np.linalg.norm(u_c, axis=1)
            projected = np.abs(np.einsum("tc,tac->ta", u_c, self.grad)).sum(axis=1)
            h_stream = np.where(projected > 0, 2 * speed / np.where(projected > 0, projected, 1.0), 0.0)
            tau = supg_tau(speed, h_stream, rc, self.k, 2)                             # lagged: not differentiated
            operator = rc[:, None, None] * stream - (self.k[:, None] * self.lap)[:, None, :]
            supg_load = np.einsum("t,tq,tqi,tq->ti", tau, self.w, stream, self.q)
            strong = rc[:, None] * np.einsum("tqc,tqc->tq", u_q, dT) - (self.k * lap_T)[:, None] - self.q  # (T, Q)
            if time_term is not None:                      # rho_c (c T - h) in the strong residual
                c, h, anchor = time_term
                h_q = np.einsum("qi,ti->tq", self.phi, h[self.cells])
                operator = operator + c * rc[:, None, None] * self.phi[None]
                supg_load = supg_load + np.einsum("t,tq,tqi,tq->ti", tau * rc, self.w, stream, h_q - c * anchor)
                strong = strong + rc[:, None] * (c * np.einsum("qi,ti->tq", self.phi, T_local) - h_q)
            supg = np.einsum("t,tq,tqi,tqj->tij", tau, self.w, stream, operator)
            d_supg = [np.einsum("t,tq,qj,tqi,tq->tij", tau, self.w, self.phi, self.dphi[..., c], strong)
                      + np.einsum("t,tq,tqi,qj,tq->tij", tau * rc, self.w, stream, self.phi, dT[..., c])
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
            T_q = np.einsum("qi,ti->tq", fl.p2_values, temperature[part.cells_t])                 # (Tf, Q)
            coeff = -fl.rho * self.beta[part.triangles]                                           # (Tf,)
            load = np.zeros(n_u)
            rows, cols, vals = [], [], []
            mass = np.einsum("tq,qi,qj->tij", fl.weights, fl.p2_values, fl.p2_values)
            for c in range(2):
                local = np.einsum("t,tq,qi,tq->ti", coeff * g[c], fl.weights, fl.p2_values, T_q - self.t_ref)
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
        absolute_t = absolute_t[self.free_t]
        absolute_b = abs(df_b) @ (np.abs(temperature) + abs(self.t_ref))
        # with a velocity scale (a time step's hook), the momentum and continuity rows' sizes at it join them
        least = [self.velocity_floor(part) for part in self.parts]
        absolute_u = [np.append(absolute_b[self.velocity_slice(part)][part.free_u], m) if m else
                      absolute_b[self.velocity_slice(part)][part.free_u] for part, (m, _c) in zip(self.parts, least)]
        absolute_p = [np.append(np.abs(f[3]), c) if c else np.abs(f[3]) for f, (_m, c) in zip(flows, least)]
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
        J_uu, B = _diagonal(J_uu), _diagonal(B)
        fu, ft = self.free_u, self.free_t
        blocks = [[J_uu, B.T, -df_b[fu][:, ft]],
                  [B, None, None],
                  [dT_du[ft][:, fu], None, A_T[ft][:, ft]]]
        return norm, vector, sp.bmat(blocks, format="csc")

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

    def update(self, u, pressure, multiplier, temperature, step):
        fu, ft = self.free_u, self.free_t
        u, pressure, temperature = u.copy(), pressure.copy(), temperature.copy()
        a = len(fu)
        u[fu] += step[:a]
        b = a + len(self.free_p)
        pressure[self.free_p] += step[a:b]
        temperature[ft] += step[b:]
        return u, pressure, multiplier, temperature


def _newton(system, state, s, iterations):
    u, pressure, multiplier, temperature = state
    history = []
    norm, vector, J = system.residual(u, pressure, multiplier, temperature, s, jacobian=True)
    history.append(norm)
    own = [system.own_norm]                       # the same residuals in the rows' own scale (no rounding floor)

    def at_its_rounding():
        # the floor's test, and the residual at the rounding of its terms (not only within the floor's FACTOR eps)
        return norm <= TOLERANCE and system.rounding_multiple <= STOP_NOISE
    stop = None
    for it in range(iterations):
        stop = rounding_stop(own, TOLERANCE, at_its_rounding())
        if stop is not None:                      # the floor accepts a stalled iteration at rounding only
            break
        if it >= STALL_AFTER and norm > STALL_DROP * history[0]:
            break                                                  # stalled: the caller ramps gravity instead
        if not (np.isfinite(norm) and np.all(np.isfinite(J.data))):
            break
        try:
            lu = splu(J, permc_spec="COLAMD")
        except RuntimeError:
            break
        step = lu.solve(-vector)
        step += lu.solve(-vector - J @ step)                       # one refinement step
        u, pressure, multiplier, temperature = system.update(u, pressure, multiplier, temperature, step)
        norm, vector, J = system.residual(u, pressure, multiplier, temperature, s, jacobian=True)
        history.append(norm)
        own.append(system.own_norm)
    if stop is None:                              # no iteration left (or none possible): the same test, stall included;
        stop = rounding_stop(own, TOLERANCE, at_its_rounding())   # a state still falling is not at rounding
    system.stopped_at_rounding = stop == STOP_ROUNDING
    system.stop_rounding_multiple = system.rounding_multiple if system.stopped_at_rounding else 0.0
    return (u, pressure, multiplier, temperature), history, stop is not None


def solve_buoyant_flow(mesh, *, fluid_regions, mass_density, dynamic_viscosity, thermal_conductivity,
                       volumetric_heat_capacity, isobaric_expansion_coefficient, reference_temperature,
                       gravitational_acceleration,
                       prescribed_velocity=None, traction=None, prescribed_temperature=None,
                       inward_heat_flux=None, convection=None, heat_source_density=None, body_force_density=None,
                       stabilization="supg", initial=None, continuation_steps=None, newton_iterations=NEWTON_ITERATIONS):
    """Solve 2D steady laminar Boussinesq convection in the fluid regions with conduction in the solids.

    mesh: a galerkin.mesh.Mesh with named regions, in metres; fluid_regions: the fluid region name(s).
    mass_density rho kg/m^3 > 0, dynamic_viscosity mu Pa s > 0, isobaric_expansion_coefficient beta 1/K >= 0:
        scalars or {fluid region: value}.
    thermal_conductivity k > 0 W/(m K) and volumetric_heat_capacity rho_c J/(m^3 K): scalars or {region: value}
        on every region (rho_c > 0 in the fluid; any value >= 0 in a solid, where u = 0).
    reference_temperature T_ref (K) and gravitational_acceleration g (m/s^2, a 2-vector such as (0, -9.81)).
    prescribed_velocity, traction: as galerkin.navier_stokes, on the fluid sub-mesh's tags. A fluid edge with neither
        is open (zero traction), not a wall: name every wall with (0, 0). The fluid–solid interface is
        no-slip (the tag "interface" is reserved). A fluid triangle with three vertices on prescribed edges
        is refused (split it).
    prescribed_temperature, inward_heat_flux, convection, heat_source_density, stabilization: as
        galerkin.conjugate_heat (element_order 2), on the whole mesh.
    body_force_density: an extra force N/m^3 on the fluid besides the buoyancy, as galerkin.navier_stokes (a
        constant 2-vector or a callback (x, y) -> (..., 2)); None is none.
    initial: an earlier BuoyantFlowResult on the same mesh to start from (for example at a lower Rayleigh number).
    continuation_steps: the largest number of gravity steps (default 8): Newton is tried at full gravity first, then
        from g/2^(n-1) upward, each step started from the last; newton_iterations per step (default 30).

    Raises BuoyantFlowConvergenceError when no path reaches the normalized residual 1e-10 at full gravity, and
    ValueError for invalid input.
    """
    for name, value in (("mass_density", mass_density), ("dynamic_viscosity", dynamic_viscosity),
                        ("thermal_conductivity", thermal_conductivity),
                        ("volumetric_heat_capacity", volumetric_heat_capacity),
                        ("isobaric_expansion_coefficient", isobaric_expansion_coefficient),
                        ("heat_source_density", heat_source_density), ("body_force_density", body_force_density),
                        ("reference_temperature", reference_temperature),
                        ("gravitational_acceleration", gravitational_acceleration)):
        refuse_text(name, value)
    for name, value in (("prescribed_velocity", prescribed_velocity), ("traction", traction),
                        ("prescribed_temperature", prescribed_temperature), ("inward_heat_flux", inward_heat_flux),
                        ("convection", convection)):
        refuse_tagged_text(name, value)
    if not isinstance(mesh, Mesh) or mesh.regions is None or mesh.region_names is None:
        raise ValueError("mesh must be a galerkin.mesh.Mesh with named regions")
    for name, value, what in (("prescribed_velocity", prescribed_velocity, "velocities (m/s)"),
                              ("traction", traction, "tractions (Pa)"),
                              ("prescribed_temperature", prescribed_temperature, "temperatures (K)"),
                              ("inward_heat_flux", inward_heat_flux, "inward heat fluxes (W/m^2)"),
                              ("convection", convection, "(heat_transfer_coefficient, ambient_temperature) pairs")):
        if value is not None and not isinstance(value, Mapping):
            raise ValueError(f"{name} must map boundary tags to {what}, such as {{'left': ...}}; got "
                             f"{type(value).__name__}")
    _refuse_two_conditions("prescribed_velocity", prescribed_velocity, "traction", traction)
    for other, value in (("inward_heat_flux", inward_heat_flux), ("convection", convection)):
        _refuse_two_conditions("prescribed_temperature", prescribed_temperature, other, value)
    if not isinstance(stabilization, str) or stabilization not in ("supg", "none"):
        raise ValueError('stabilization must be "supg" or "none"')
    if prescribed_temperature is None:
        prescribed_temperature = {}
    t_ref = finite_scalar(reference_temperature, "reference_temperature")
    g = _vector2(gravitational_acceleration, "gravitational_acceleration")
    steps_limit = CONTINUATION_STEPS if continuation_steps is None else continuation_steps
    if isinstance(steps_limit, (bool, np.bool_)) or not isinstance(steps_limit, (int, np.integer)) or steps_limit < 1:
        raise ValueError("continuation_steps must be an int >= 1 (the largest number of gravity steps)")
    if isinstance(newton_iterations, (bool, np.bool_)) or not isinstance(newton_iterations, (int, np.integer)) \
            or newton_iterations < 1:
        raise ValueError("newton_iterations must be an int >= 1")
    system = _Coupled(mesh, fluid_regions, mass_density, dynamic_viscosity, isobaric_expansion_coefficient,
                      thermal_conductivity, volumetric_heat_capacity, t_ref, g, prescribed_velocity, traction,
                      prescribed_temperature, heat_source_density, inward_heat_flux, convection, stabilization,
                      body_force_density)
    if np.any(system.rho_f <= 0):
        raise ValueError("mass_density must be > 0 in every fluid region")
    if np.any(system.beta < 0):
        raise ValueError("isobaric_expansion_coefficient must be >= 0")
    start = system.held_state()
    if initial is not None:
        if not isinstance(initial, BuoyantFlowResult) or initial.temperature.shape != (system.n_t,) \
                or initial.velocity.shape != (system.n_fluid_dofs, 2):
            raise ValueError("initial must be a BuoyantFlowResult of the same mesh and fluid regions")
        u0, _p0, _m0, t0 = start
        u, pressure = system.from_fluid(np.asarray(initial.velocity, dtype=float),
                                        np.asarray(initial.pressure, dtype=float))
        u[system.fixed_u] = u0[system.fixed_u]
        temperature = np.asarray(initial.temperature, dtype=float).copy()
        temperature[system.fixed_tt] = t0[system.fixed_tt]
        start = (u, pressure, 0.0, temperature)
    path, part_norms = [], None
    state, history, ok = _newton(system, start, 1.0, newton_iterations)
    part_norms = list(system.part_norms)
    path.append((1.0, len(history) - 1, history[-1], ok))
    reached = 1.0 if ok else 0.0
    if not ok and steps_limit > 1:
        fractions = [2.0 ** -(steps_limit - 1 - i) for i in range(steps_limit)]
        state, reached = start, 0.0
        for fraction in fractions:
            trial, history, ok = _newton(system, state, fraction, newton_iterations)
            path.append((fraction, len(history) - 1, history[-1], ok))
            part_norms = list(system.part_norms)
            if not ok:
                break
            state, reached = trial, fraction
        ok = ok and reached == 1.0
    if not ok:
        where = ""
        if len(system.parts) > 1:
            worst = int(np.argmax(part_norms))
            where = (f"; of the flow rows, {system.parts[worst].label(worst)} has the largest residual "
                     f"{part_norms[worst]:.3e}")
        raise BuoyantFlowConvergenceError(
            f"Newton did not reach the normalized residual {TOLERANCE:g} at full gravity: the largest fraction of g "
            f"reached is {reached:g}, the last residual {path[-1][2]:.3e} after {path[-1][1]} iterations at "
            f"{path[-1][0]:g} g ({len(path)} attempt(s), continuation_steps {steps_limit}){where}; raise "
            "continuation_steps or newton_iterations, start from a solution at lower gravity (initial=...), or the "
            "flow may have no steady solution here"
            + ("; the residual is at the rounding level of its terms (eps |A| |x|), which no iteration lowers"
               if getattr(system, "at_rounding", False) else ""), reached, path[-1][2], path)
    u, pressure, _multiplier, temperature = state
    if system.gauge:                                     # zero mean over each enclosed part, as galerkin.navier_stokes
        pressure = system.zero_mean(pressure)
    return _result(system, u, pressure, temperature, history, path, steps_limit)


def _refuse_two_conditions(first, a, second, b):
    """A boundary tag in both ``first`` and ``second`` would get two conditions; only string tags are compared."""
    both = sorted(t for t in (a or {}) if isinstance(t, str) and t in (b or {}))
    if both:
        raise ValueError(f"boundary tag(s) {both} are in both {first} and {second}: give each boundary one condition")


def _result(system, u, pressure, temperature, history, path, steps_limit):
    mesh = system.mesh
    whole = system.P @ u
    velocity_whole = np.stack([whole[:system.n_t], whole[system.n_t:]], axis=1)
    heat = _heat_result(system, velocity_whole)
    agreement = float(np.max(np.abs(np.asarray(heat.temperature) - temperature))
                      / max(float(np.ptp(temperature)), np.finfo(float).tiny))
    gen = float(np.sum(heat.generated_heat_rate_per_depth))
    reaction = float(np.sum(heat.reaction_heat_rate_per_depth))
    flux = 0.0 if heat.outward_prescribed_heat_rate_per_depth is None else float(
        np.sum(heat.outward_prescribed_heat_rate_per_depth))
    conv = 0.0 if heat.outward_convective_heat_rate_per_depth is None else float(
        np.sum(heat.outward_convective_heat_rate_per_depth))
    outflow = float(heat.exterior_enthalpy_outflow_per_depth)
    # the scale also holds the gross enthalpy flow through the boundary (half the sum of |int rho_c T u . n| per tag),
    # so a through-flow whose net enthalpy flow is round-off is not measured against round-off
    gross = sum(abs(float(v)) for v in heat.outward_enthalpy_flow_per_depth.values()) / 2
    # and the gross convective heat (half the sum of |per dof|): heat in through one convecting wall and out through
    # another has a net convective term of round-off
    gross_conv = 0.0 if heat.outward_convective_heat_rate_per_depth is None else float(
        np.sum(np.abs(heat.outward_convective_heat_rate_per_depth))) / 2
    terms = [gen, reaction, flux, conv, outflow,
             float(np.sum(np.abs(heat.reaction_heat_rate_per_depth))) / 2, gross, gross_conv]
    balance = abs(gen + reaction - flux - conv - outflow) / max(max(abs(x) for x in terms), np.finfo(float).tiny)
    warnings, rayleigh = _warnings(system, np.asarray(heat.temperature), velocity_whole)
    velocity, pressure, velocity_edges = system.to_fluid(u, pressure)
    parts = tuple(MappingProxyType({"regions": part.region_names, "nodes": readonly_copy(part.nodes),
                                    "enclosed": bool(part.gauge)}) for part in system.parts)
    return BuoyantFlowResult(
        mesh=mesh, fluid_mesh=system.fluid, fluid_nodes=readonly_copy(system.fluid_nodes),
        velocity=readonly_copy(velocity), velocity_edges=readonly_copy(velocity_edges), fluid_parts=parts,
        pressure=readonly_copy(pressure), temperature=readonly_copy(np.asarray(heat.temperature)),
        edges=readonly_copy(system.space.edges), heat=heat, temperature_agreement=agreement,
        relative_energy_balance=balance, newton_residuals=tuple(history), continuation=tuple(path),
        continuation_requested=int(steps_limit), rayleigh_number=MappingProxyType(rayleigh),
        peclet_number=heat.peclet_number, warnings=tuple(warnings),
        stopped_at_rounding=bool(getattr(system, "stopped_at_rounding", False)))


def _heat_result(system, velocity_whole):
    """galerkin.conjugate_heat for the converged velocity, with the same per-triangle data."""
    return _solve_heat(system.mesh, thermal_conductivity=system.k_input,
                       volumetric_heat_capacity=system.rho_c_input, prescribed_velocity=velocity_whole,
                       prescribed_temperature=system.temperature_input, heat_source_density=system.source_input,
                       inward_heat_flux=system.flux_input, convection=system.convection_input, element_order=2,
                       stabilization=system.stabilization)


def _warnings(system, temperature, velocity=None):
    out = []
    fluid_dofs = np.unique(np.concatenate([part.cells_t.ravel() for part in system.parts]))
    T_f = temperature[fluid_dofs]
    beta_max = float(system.beta.max()) if len(system.beta) else 0.0
    spread = float(np.max(np.abs(T_f - system.t_ref))) if len(T_f) else 0.0
    if beta_max * spread > NON_BOUSSINESQ:
        out.append(f"non-Boussinesq: beta * max|T - T_ref| over the fluid is {beta_max * spread:.3g} (above "
                   f"{NON_BOUSSINESQ:g}); the density changes too much for the Boussinesq model, whose results "
                   "then lose accuracy")
    levels = list(system.fixed_t.values()) + [ambient for _dofs, ambient in system.ambient]
    driven = (len(levels) > 1 and float(np.ptp(levels)) > 0) or bool(np.any(system.G)) or bool(np.any(system.F))
    excess = float(getattr(system, "heat_floor_excess", 0.0))
    if driven and excess > WARN_EXCESS:
        level = float(np.max(np.abs(temperature)))
        spread = float(np.ptp(temperature))
        resolved = np.finfo(float).eps * level / spread if spread > 0 else np.inf
        # a stop above the rounding of the terms (rounding_multiple x > STOP_REPORTED; the rounding itself is 0.1-0.25)
        # leaves the velocity at least about STOP_ERROR x eps T0 / dT off: say so rather than the converged value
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


# The coupled system and the input and warning helpers under public names, for galerkin.transient_buoyant_flow,
# which steps this system in time (not part of this module's API: they are not in __all__).
CoupledSystem = _Coupled
refuse_two_conditions = _refuse_two_conditions
vector2 = _vector2
flow_warnings = _warnings
