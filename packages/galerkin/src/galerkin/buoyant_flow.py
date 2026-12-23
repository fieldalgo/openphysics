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

Temperature-dependent properties: ``dynamic_viscosity`` (fluid regions) and ``thermal_conductivity`` (any region) may
be a temperature law (``galerkin.property_laws.SutherlandLaw`` or ``TemperatureLaw``, or a
``galerkin.thermal.ThermalConductivityModel``) in place of a constant, alone or per region, and ``prandtl_number``
may give the fluid's conductivity as k(T) = mu(T) c_p / Pr with c_p = rho_c / rho. A law is evaluated at every
quadrature point from the P2 temperature, and its derivative enters the Jacobian (the viscous term's dmu/dT and the
conduction's dk/dT), so without SUPG Newton stays quadratic. The density stays constant except in the buoyancy.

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
solution's temperature to the Newton tolerance (``temperature_agreement``). With a temperature law they are those of
the same heat rows with k (and the SUPG strong form) frozen at the converged temperature, solved once more for T.
NumPy and SciPy only. See docs/packages/galerkin/buoyant_flow.md.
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
from ._rounding_floor import (STOP_ERROR, STOP_NOISE, STOP_REPORTED, STOP_ROUNDING, WARN_EXCESS, at_rounding, floor_excess,
                              floored_ratio, rounding_multiple, rounding_stop)
from ._conjugate_heat_common import (EDGE_POINTS, EDGE_WEIGHTS, enthalpy_terms, exterior_mask, local_edges,
                                     per_triangle, prescribed_temperatures, source_values, supg_tau, tag_edges)
from ._heat_newton import MAX_HALVINGS
from .conjugate_heat import ConjugateHeatResult, region_submesh
from .conjugate_heat import solve_conjugate_heat as _solve_heat   # renamed: the conjugation scan matches the word
from .core.backend import is_live
from .core.checks import finite_scalar, readonly_copy
from .core.materials import region_property
from .core.triangles import triangle_geometry
from .mesh import Mesh
from .property_laws import as_law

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
    warnings: strings. dynamic_viscosity {fluid region: (min, max)} Pa s and thermal_conductivity {region: (min, max)}
    W/(m K): the properties over the quadrature points at the solution (a constant gives (value, value)); with a
    temperature law ``heat`` holds the coupled solution's own heat rates (k at the points) and temperature_agreement is
    0. stopped_at_rounding: whether the last Newton stopped at the rounding level of its terms (its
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
    dynamic_viscosity: Mapping
    thermal_conductivity: Mapping

    coordinate_system = "cartesian"
    BASIS = "planar"
    UNITS = MappingProxyType({"velocity": "m/s", "pressure": "Pa", "temperature": "K", "peclet_number": "1",
                              "rayleigh_number": "1", "relative_energy_balance": "1",
                              "dynamic_viscosity": "Pa s", "thermal_conductivity": "W/(m K)"})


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


def _fluid_parts(fluid, rho, mu, prescribed, traction, force):
    """The fluid's edge-connected parts, each with its own Navier–Stokes system (one connected fluid: one part,
    on the fluid sub-mesh itself). Parts that share only a vertex are refused."""
    ids = _components(fluid.triangles)
    count = int(ids.max()) + 1
    if count == 1:
        return [_Part(np.arange(len(fluid.triangles)), np.arange(len(fluid.nodes)),
                      NavierStokes(fluid, rho, mu, prescribed, traction, force))]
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
        parts.append(_Part(triangles, nodes, NavierStokes(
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

    variable = False                      # constant properties (temperature laws: _VariableCoupled)

    def __init__(self, mesh, fluid_regions, rho, mu, beta, k, rho_c, t_ref, g, prescribed_velocity, traction,
                 prescribed_temperature, heat_source_density, inward_heat_flux, convection, stabilization,
                 body_force_density=None):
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
        self.parts = _fluid_parts(self.fluid, rho, mu, prescribed, traction, body_force_density)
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

    def heat_parts(self, u, temperature):
        """The heat residual pieces and the Jacobian blocks dR_T/dT and dR_T/du (u in the fluid numbering)."""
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
            supg = np.einsum("t,tq,tqi,tqj->tij", tau, self.w, stream, operator)
            supg_load = np.einsum("t,tq,tqi,tq->ti", tau, self.w, stream, self.q)
            strong = rc[:, None] * np.einsum("tqc,tqc->tq", u_q, dT) - (self.k * lap_T)[:, None] - self.q  # (T, Q)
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
        A_T, rhs, dT_du = self.heat_parts(u, temperature)
        anchor = self.anchor
        increment = temperature - anchor
        held = self.H @ np.full(self.n_t, anchor)
        r_t = A_T @ increment - (rhs - held)
        s_t = abs(A_T) @ np.abs(increment) + np.abs(rhs - held)
        # the scales never fall below the rows' own rounding at the absolute level, where T (in K) is stored
        # (galerkin._rounding_floor): the heat rows' terms with |T|, the buoyancy with |T| + |T_ref|; continuity
        # rows are bounded by their own scale |B| |u|
        absolute_t = (abs(A_T) @ np.abs(temperature) + np.abs(rhs) + np.abs(held))[self.free_t]
        absolute_b = abs(df_b) @ (np.abs(temperature) + abs(self.t_ref))
        absolute_u = [absolute_b[self.velocity_slice(part)][part.free_u] for part in self.parts]
        groups = []
        for f, a_u in zip(flows, absolute_u):
            groups += [(f[0], f[1], a_u), (f[2], f[3], np.abs(f[3]))]
        groups.append((r_t[self.free_t], s_t[self.free_t], absolute_t))
        norm = max(floored_ratio(r, sc, a, TOLERANCE) for r, sc, a in groups)
        # the same in the rows' own scale, without the floor, and how many roundings of their terms the groups still
        # above the tolerance there are: what galerkin._rounding_floor.rounding_stop needs
        own = [floored_ratio(r, sc, np.zeros(1), TOLERANCE) for r, sc, _a in groups]
        self.own_norm = max(own)
        self.rounding_multiple = max([rounding_multiple(r, a) for (r, _sc, a), o in zip(groups, own) if o > TOLERANCE],
                                     default=0.0)
        self.at_rounding = all(at_rounding(r, a) for r, _sc, a in groups)
        self.heat_floor_excess = floor_excess(s_t[self.free_t], absolute_t, TOLERANCE)
        self.part_norms = [max(floored_ratio(f[0], f[1], a_u, TOLERANCE), floored_ratio(f[2], f[3], np.abs(f[3]),
                                                                                      TOLERANCE))
                           for f, a_u in zip(flows, absolute_u)]
        vector = np.concatenate([f[0] for f in flows] + [f[2] for f in flows] + [r_t[self.free_t]])
        if not jacobian:
            return norm, vector
        J_uu, B = [], []
        for part, f in zip(self.parts, flows):
            fl, u_k = part.flow, u[self.velocity_slice(part)]
            J = (fl.A + f[4] + fl.newton_part(u_k)).tocsr()
            J_uu.append(J[part.free_u][:, part.free_u])
            B.append(fl.B.tocsr()[part.free_p][:, part.free_u])
        J_uu, B = _diagonal(J_uu), _diagonal(B)
        fu, ft = self.free_u, self.free_t
        blocks = [[J_uu, B.T, -df_b[fu][:, ft]],
                  [B, None, None],
                  [dT_du[ft][:, fu], None, A_T[ft][:, ft]]]
        return norm, vector, sp.bmat(blocks, format="csc")

    def update(self, u, pressure, multiplier, temperature, step):
        fu, ft = self.free_u, self.free_t
        u, pressure, temperature = u.copy(), pressure.copy(), temperature.copy()
        a = len(fu)
        u[fu] += step[:a]
        b = a + len(self.free_p)
        pressure[self.free_p] += step[a:b]
        temperature[ft] += step[b:]
        return u, pressure, multiplier, temperature

    def advance(self, u, pressure, multiplier, temperature, step):
        """The next Newton iterate: the full step (a temperature law halves it, _VariableCoupled)."""
        return self.update(u, pressure, multiplier, temperature, step)


# -- temperature-dependent properties ----------------------------------------------------------

class _LawRefusal(Exception):
    """A temperature law refused an iterate, or a step stayed outside a law's range after the halvings."""


def _split_laws(value, name):
    """(value with every law replaced by 1.0, {region name or None (every region): law})."""
    law = as_law(value)
    if law is not None:
        return 1.0, {None: law}
    if isinstance(value, Mapping):
        laws = {region: as_law(v) for region, v in value.items()}
        laws = {region: law for region, law in laws.items() if law is not None}
        if laws:
            return {region: (1.0 if region in laws else v) for region, v in value.items()}, laws
    return value, {}


def _viscous_blocks(gradients, wmu):
    """The blocks (c, d) of int 2 mu eps(u) : eps(v) per triangle, for the weights w_q mu_q ``wmu`` (T, Q):
    mu (grad u : grad v + grad u^T : grad v), as galerkin._stokes_common assembles it with a constant mu."""
    weighted = gradients * wmu[..., None, None]
    part = {(d, c): np.matmul(np.swapaxes(weighted[..., d], 1, 2), gradients[..., c]) for d in range(2)
            for c in range(2)}                                    # sum_q w_q mu_q dN_i/dx_d dN_j/dx_c
    gg = part[0, 0] + part[1, 1]
    return {(c, d): (gg if c == d else 0.0) + part[d, c] for c in range(2) for d in range(2)}


def _viscous_flux(grad_u):
    """The viscous term's flux per unit mu, grad u + grad u^T (T, Q, 2, 2) [component, derivative]."""
    return grad_u + np.swapaxes(grad_u, 2, 3)


class _VariableCoupled(_Coupled):
    """The coupled system with temperature laws for mu (fluid regions) and k (any region) at the quadrature points:
    the residual's viscous and conduction terms take mu(T_q) and k(T_q), and the Jacobian their derivatives."""

    variable = True

    def set_laws(self, mu_laws, k_laws, prandtl):
        """mu_laws, k_laws: {region name or None: law}; prandtl: (Tf,) Pr per fluid triangle or None."""
        fl, mesh = self.fluid, self.mesh
        regions_f, regions = np.asarray(fl.regions), np.asarray(mesh.regions)
        self.mu_groups = []                             # (label, fluid triangle mask, law)
        for r, name in enumerate(fl.region_names):
            law = mu_laws.get(name, mu_laws.get(None))
            if law is not None:
                self.mu_groups.append((f"the dynamic_viscosity law of fluid region {name!r}", regions_f == r, law))
        fluid_names = set(fl.region_names)
        self.k_groups = []                              # (label, triangle mask on the whole mesh, law)
        for r, name in enumerate(mesh.region_names):
            if prandtl is not None and name in fluid_names:
                continue
            law = k_laws.get(name, k_laws.get(None))
            if law is not None:
                self.k_groups.append((f"the thermal_conductivity law of region {name!r}", regions == r, law))
        self.prandtl = prandtl
        if prandtl is not None:                          # k = mu c_p / Pr, c_p = rho_c / rho
            self.k_factor = (self.rho_c[self.chosen] / self.rho_f / prandtl)[:, None]

    # properties at the quadrature points ---------------------------------------------------------
    def _point_basis(self):
        """d T_q / d T_j: the P2 basis at the quadrature points (Q, 6)."""
        return self.phi

    def _at_points(self, temperature):
        """The temperature at every triangle's quadrature points (T, Q), from its P2 dofs."""
        return np.einsum("qi,ti->tq", self.phi, temperature[self.cells])

    @staticmethod
    def _law(label, law, temperature):
        try:
            return law.values(temperature=temperature), law.slopes(temperature=temperature)
        except ValueError as exc:
            raise _LawRefusal(f"{label} refused an iterate: {exc}") from exc

    def _viscosity(self, T_f):
        """mu and dmu/dT at the fluid triangles' points (Tf, Q)."""
        mu = np.broadcast_to(self.mu_f[:, None], T_f.shape).copy()
        dmu = np.zeros(T_f.shape)
        for label, mask, law in self.mu_groups:
            if mask.any():
                mu[mask], dmu[mask] = self._law(label, law, T_f[mask])
        return mu, dmu

    def _conductivity(self, T_q):
        """k and dk/dT at every triangle's points (T, Q)."""
        k = np.broadcast_to(self.k[:, None], T_q.shape).copy()
        dk = np.zeros(T_q.shape)
        for label, mask, law in self.k_groups:
            if mask.any():
                k[mask], dk[mask] = self._law(label, law, T_q[mask])
        if self.prandtl is not None:
            mu, dmu = self._viscosity(T_q[self.chosen])
            k[self.chosen], dk[self.chosen] = mu * self.k_factor, dmu * self.k_factor
        return k, dk

    def properties(self, temperature):
        """(T_q, mu_q (Tf, Q), dmu_q, k_q (T, Q), dk_q) at the temperature."""
        T_q = self._at_points(temperature)
        mu, dmu = self._viscosity(T_q[self.chosen])
        k, dk = self._conductivity(T_q)
        return T_q, mu, dmu, k, dk

    def _law_triangles(self):
        """(label, law, triangle mask on the whole mesh) of every law, the conductivity from Pr included."""
        out = []
        for label, mask, law in self.mu_groups:
            whole = np.zeros(len(self.t), dtype=bool)
            whole[self.chosen[mask]] = True
            out.append((label, law, whole))
        out += [(label, law, mask) for label, mask, law in self.k_groups]
        return out

    def outside(self, temperature):
        """None when every law triangle's dofs and points lie inside its law's range and above 0 K; else
        (label, law, the offending temperature)."""
        T_q = self._at_points(temperature)
        for label, law, mask in self._law_triangles():
            lo, hi = law.temperature_range
            for values in (temperature[self.cells[mask]], T_q[mask]):
                bad = ~np.isfinite(values) | (values <= 0) | (values < lo) | (values > hi)
                if np.any(bad):
                    return label, law, float(values[bad].flat[0])
        return None

    def refuse_prescribed(self, prescribed_temperature):
        """ValueError before any solve when a prescribed temperature on a triangle that uses a law lies outside that
        law's range or at or below 0 K, naming the tag (or dof) and the law."""
        for label, law, mask in self._law_triangles():
            lo, hi = law.temperature_range
            dofs = set(np.unique(self.cells[mask]).tolist())
            for dof, value in self.fixed_t.items():
                if dof in dofs and not (value > 0 and lo <= value <= hi):
                    tags = sorted((repr(k) for k, v in prescribed_temperature.items()
                                   if np.ndim(v) == 0 and float(v) == float(value)), key=str)
                    raise ValueError(f"prescribed_temperature {', '.join(tags) or dof} = {value!r} K is outside the "
                                     f"range [{lo!r}, {hi!r}] K of {label}" + (" (at or below 0 K)" if value <= 0
                                                                               else ""))

    # residual and Jacobian -------------------------------------------------------------------------
    def _viscous_matrix(self, part, mu_q):
        """The part's viscous matrix with mu at its quadrature points (Tf_k, Q)."""
        fl = part.flow
        cells, n2 = fl.space.cells, fl.n2
        rows, cols, vals = [], [], []
        for (c, d), block in _viscous_blocks(fl.gradients, fl.weights * mu_q).items():
            rows.append((np.repeat(cells, 6, axis=1) + c * n2).ravel())
            cols.append((np.tile(cells, (1, 6)) + d * n2).ravel())
            vals.append(np.broadcast_to(block, (len(cells), 6, 6)).ravel())
        return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), (2 * n2, 2 * n2))

    def _viscosity_tangent(self, part, u_k, dmu_q):
        """d/dT of the part's viscous rows, int dmu/dT phi_j (grad u + grad u^T) : grad v, (2 n2, n_t)."""
        fl = part.flow
        cells, n2 = fl.space.cells, fl.n2
        uc = np.stack([u_k[:n2][cells], u_k[n2:][cells]], axis=-1)                  # (T, 6, 2)
        grad_u = np.einsum("tqid,tic->tqcd", fl.gradients, uc)
        flux = _viscous_flux(grad_u)
        basis = self._point_basis()
        rows, cols, vals = [], [], []
        for c in range(2):
            local = np.einsum("tq,tqe,tqie,qj->tij", fl.weights * dmu_q, flux[:, :, c, :], fl.gradients, basis, optimize=True)
            rows.append(np.repeat(cells + c * n2, 6, axis=1).ravel())
            cols.append(np.tile(part.cells_t, (1, 6)).ravel())
            vals.append(local.ravel())
        return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), (2 * n2, self.n_t))

    def _conductivity_tangent(self, temperature, dk_q):
        """d/dT of int k grad T . grad w through k: int dk/dT phi_j grad T . grad phi_i, (n_t, n_t)."""
        dT = np.einsum("tqjd,tj->tqd", self.dphi, temperature[self.cells])
        local = np.einsum("tq,tqd,tqid,qj->tij", self.w * dk_q, dT, self.dphi, self._point_basis(), optimize=True)
        return self._matrix(local)

    def heat_terms(self, u, temperature, k_q, dk_q):
        """The heat pieces with k at the points: (K, C, S, F_supg, J_TT without H, dR_T/du, k at the centroids)."""
        u_local = self._velocity_local(u)
        u_q = np.einsum("qi,tic->tqc", self.phi, u_local)
        stream = np.einsum("tqc,tqjc->tqj", u_q, self.dphi)
        T_local = temperature[self.cells]
        dT = np.einsum("tqjd,tj->tqd", self.dphi, T_local)
        lap_T = np.einsum("tj,tj->t", self.lap, T_local)
        rc = self.rho_c
        K = self._matrix(np.einsum("tq,tq,tqid,tqjd->tij", k_q, self.w, self.dphi, self.dphi, optimize=True))
        advection = np.einsum("t,tq,qi,tqj->tij", rc, self.w, self.phi, stream, optimize=True)
        d_adv = [np.einsum("t,tq,qi,qj,tq->tij", rc, self.w, self.phi, self.phi, dT[..., c], optimize=True) for c in range(2)]
        basis = self._point_basis()
        if self.stabilization == "supg":
            centroid = _p2.basis(np.full((1, 3), 1.0 / 3.0))[0]
            u_c = np.einsum("i,tic->tc", centroid, u_local)
            speed = np.linalg.norm(u_c, axis=1)
            projected = np.abs(np.einsum("tc,tac->ta", u_c, self.grad)).sum(axis=1)
            h_stream = np.where(projected > 0, 2 * speed / np.where(projected > 0, projected, 1.0), 0.0)
            tau = supg_tau(speed, h_stream, rc, k_q.mean(axis=1), 2)              # lagged: not differentiated
            grad_dot = np.einsum("tqd,tqjd->tqj", dT, self.dphi)                    # grad T . grad phi_j
            # the strong form rho_c u.grad T - k lap T - k' |grad T|^2 - Q, linear in T for the residual
            operator = (rc[:, None, None] * stream - k_q[..., None] * self.lap[:, None, :]
                        - dk_q[..., None] * grad_dot)
            supg = np.einsum("t,tq,tqi,tqj->tij", tau, self.w, stream, operator, optimize=True)
            # its T-derivative with tau and d2k/dT2 not differentiated
            operator_j = (rc[:, None, None] * stream - k_q[..., None] * self.lap[:, None, :]
                          - (dk_q * lap_T[:, None])[..., None] * basis[None] - 2 * dk_q[..., None] * grad_dot)
            supg_j = np.einsum("t,tq,tqi,tqj->tij", tau, self.w, stream, operator_j, optimize=True)
            supg_load = np.einsum("t,tq,tqi,tq->ti", tau, self.w, stream, self.q, optimize=True)
            strong = (rc[:, None] * np.einsum("tqc,tqc->tq", u_q, dT) - k_q * lap_T[:, None]
                      - dk_q * np.einsum("tqd,tqd->tq", dT, dT) - self.q)
            d_supg = [np.einsum("t,tq,qj,tqi,tq->tij", tau, self.w, self.phi, self.dphi[..., c], strong, optimize=True)
                      + np.einsum("t,tq,tqi,qj,tq->tij", tau * rc, self.w, stream, self.phi, dT[..., c], optimize=True)
                      for c in range(2)]
        else:
            supg = supg_j = np.zeros_like(advection)
            supg_load = np.zeros((len(self.t), 6))
            d_supg = [0.0, 0.0]
        C, S, S_j = self._matrix(advection), self._matrix(supg), self._matrix(supg_j)
        F_supg = np.bincount(self.cells.ravel(), weights=supg_load.ravel(), minlength=self.n_t)
        J_TT = (K + self._conductivity_tangent(temperature, dk_q) + C + S_j).tocsr()
        D = sp.hstack([self._matrix(d_adv[c] + d_supg[c]) for c in range(2)]).tocsr()
        return K, C, S, F_supg, J_TT, (D @ self.P).tocsr()

    def residual(self, u, pressure, multiplier, temperature, s, jacobian=False):
        """As _Coupled.residual, with mu and k at the quadrature points and their derivatives in the Jacobian."""
        _T_q, mu_q, dmu_q, k_q, dk_q = self.properties(temperature)
        f_b, df_b = self.buoyancy(temperature, s)
        flows = []
        for part in self.parts:
            fl = part.flow
            u_k, p_k = u[self.velocity_slice(part)], pressure[self.pressure_slice(part)]
            f_k = f_b[self.velocity_slice(part)]
            A = self._viscous_matrix(part, mu_q[part.triangles])
            Cu = fl.oseen(u_k)
            r_u = A @ u_k + Cu @ u_k + fl.B.T @ p_k - fl.load - f_k
            s_u = abs(A) @ np.abs(u_k) + abs(Cu) @ np.abs(u_k) + abs(fl.B.T) @ np.abs(p_k) + np.abs(fl.load) \
                + np.abs(f_k)
            r_p = (fl.B @ u_k)[part.free_p]
            s_p = (abs(fl.B) @ np.abs(u_k))[part.free_p]
            flows.append((r_u[part.free_u], s_u[part.free_u], r_p, s_p, Cu, A))
        K, C, S, F_supg, J_TT, dT_du = self.heat_terms(u, temperature, k_q, dk_q)
        A_T = (K + C + S + self.H).tocsr()
        rhs = self.F + F_supg + self.Bc - self.G
        anchor = self.anchor
        increment = temperature - anchor
        held = self.H @ np.full(self.n_t, anchor)
        r_t = A_T @ increment - (rhs - held)
        s_t = abs(A_T) @ np.abs(increment) + np.abs(rhs - held)
        absolute_t = (abs(A_T) @ np.abs(temperature) + np.abs(rhs) + np.abs(held))[self.free_t]
        absolute_b = abs(df_b) @ (np.abs(temperature) + abs(self.t_ref))
        absolute_u = [absolute_b[self.velocity_slice(part)][part.free_u] for part in self.parts]
        groups = []
        for f, a_u in zip(flows, absolute_u):
            groups += [(f[0], f[1], a_u), (f[2], f[3], np.abs(f[3]))]
        groups.append((r_t[self.free_t], s_t[self.free_t], absolute_t))
        norm = max(floored_ratio(r, sc, a, TOLERANCE) for r, sc, a in groups)
        own = [floored_ratio(r, sc, np.zeros(1), TOLERANCE) for r, sc, _a in groups]
        self.own_norm = max(own)
        self.rounding_multiple = max([rounding_multiple(r, a) for (r, _sc, a), o in zip(groups, own) if o > TOLERANCE],
                                     default=0.0)
        self.at_rounding = all(at_rounding(r, a) for r, _sc, a in groups)
        self.heat_floor_excess = floor_excess(s_t[self.free_t], absolute_t, TOLERANCE)
        self.part_norms = [max(floored_ratio(f[0], f[1], a_u, TOLERANCE), floored_ratio(f[2], f[3], np.abs(f[3]),
                                                                                      TOLERANCE))
                           for f, a_u in zip(flows, absolute_u)]
        vector = np.concatenate([f[0] for f in flows] + [f[2] for f in flows] + [r_t[self.free_t]])
        if not jacobian:
            return norm, vector
        J_uu, B, J_ut = [], [], []
        for part, f in zip(self.parts, flows):
            fl, u_k = part.flow, u[self.velocity_slice(part)]
            J = (f[5] + f[4] + fl.newton_part(u_k)).tocsr()
            J_uu.append(J[part.free_u][:, part.free_u])
            B.append(fl.B.tocsr()[part.free_p][:, part.free_u])
            J_ut.append(self._viscosity_tangent(part, u_k, dmu_q[part.triangles]))
        J_uu, B = _diagonal(J_uu), _diagonal(B)
        J_ut = (_stacked(J_ut) - df_b).tocsr()
        fu, ft = self.free_u, self.free_t
        blocks = [[J_uu, B.T, J_ut[fu][:, ft]],
                  [B, None, None],
                  [dT_du[ft][:, fu], None, (J_TT + self.H).tocsr()[ft][:, ft]]]
        return norm, vector, sp.bmat(blocks, format="csc")

    def advance(self, u, pressure, multiplier, temperature, step):
        """The full step, halved (at most MAX_HALVINGS times) while the trial temperature leaves a law's range or
        reaches 0 K at a law triangle's dof or point; then the solve's convergence error, naming the law."""
        fraction = 1.0
        for _ in range(MAX_HALVINGS + 1):
            trial = self.update(u, pressure, multiplier, temperature, fraction * step)
            bad = self.outside(trial[3])
            if bad is None:
                return trial
            fraction /= 2
        label, law, value = bad
        lo, hi = law.temperature_range
        raise _LawRefusal(f"a Newton step left the range [{lo!r}, {hi!r}] K of {label} after {MAX_HALVINGS} "
                          f"halvings (a trial temperature of {value!r} K)")

    # results ---------------------------------------------------------------------------------------
    def property_ranges(self, temperature):
        """({fluid region: (min, max) mu at the points}, {region: (min, max) k at the points})."""
        _T_q, mu_q, _dmu, k_q, _dk = self.properties(temperature)
        fl, mesh = self.fluid, self.mesh
        mu = {name: (float(mu_q[fl.regions == r].min()), float(mu_q[fl.regions == r].max()))
              for r, name in enumerate(fl.region_names) if np.any(np.asarray(fl.regions) == r)}
        k = {name: (float(k_q[mesh.regions == r].min()), float(k_q[mesh.regions == r].max()))
             for r, name in enumerate(mesh.region_names) if np.any(np.asarray(mesh.regions) == r)}
        return mu, k

    def at_region_means(self, temperature):
        """Set mu_f and k per triangle to the laws at each region's area-mean temperature (the Rayleigh estimate and
        the warnings read them)."""
        T_q = self._at_points(temperature)
        mean_t = np.empty(len(self.t))
        regions = np.asarray(self.mesh.regions)
        for r in range(len(self.mesh.region_names)):
            tri = regions == r
            if tri.any():
                mean_t[tri] = float(np.sum(self.w[tri] * T_q[tri]) / np.sum(self.w[tri]))
        level = np.broadcast_to(mean_t[:, None], T_q.shape).copy()
        mu, _dmu = self._viscosity(level[self.chosen])
        k, _dk = self._conductivity(level)
        self.mu_f, self.k = mu[:, 0].copy(), k[:, 0].copy()

    def law_heat(self, u, temperature):
        """As galerkin.conjugate_heat for the converged velocity (a ConjugateHeatResult): the heat rows with k (and the
        SUPG strong form) frozen at the converged temperature are solved once more for T, and the heat rates are that
        linear system's consistent reactions, so its identities hold as there."""
        _T_q, _mu, _dmu, k_q, dk_q = self.properties(temperature)
        K, C, S, F_supg, _J, _D = self.heat_terms(u, temperature, k_q, dk_q)
        A = (K + C + S + self.H).tocsr()
        anchor = self.anchor
        held = self.H @ np.full(self.n_t, anchor)
        with_convection = self.convection_input is not None
        rhs = self.F + F_supg + ((self.Bc - held) if with_convection else 0.0) - (
            self.G if self.flux_input is not None else 0.0)
        fixed, free = self.fixed_tt, self.free_t
        increment = np.zeros(self.n_t)
        increment[fixed] = temperature[fixed] - anchor
        if len(free):
            increment[free] = splu(A[free][:, free].tocsc()).solve(rhs[free] - A[free][:, fixed] @ increment[fixed])
        temperature = increment + anchor
        residual = A @ increment - rhs
        reaction = np.zeros(self.n_t)
        reaction[self.fixed_tt] = residual[self.fixed_tt]
        advective = (C + S) @ increment - F_supg
        convective = self.H @ increment - (self.Bc - held) if with_convection else None
        u_local = self._velocity_local(u)
        div_u = np.einsum("tqid,tid->tq", self.dphi, u_local)
        exterior_local = exterior_mask(self.t)
        tri_index, local_index = np.nonzero(exterior_local)
        ab = local_edges(self.t)[tri_index, local_index]
        exterior_oriented = np.concatenate([ab, tri_index[:, None]], axis=1)
        exterior_key = {(min(a, b), max(a, b)): (a, b, k_) for a, b, k_ in exterior_oriented.tolist()}

        def tagged(tag, name):
            return tag_edges(self.mesh, exterior_oriented, exterior_key, tag, name)
        T_local = temperature[self.cells]
        divergence, exterior_total, jump, by_tag = enthalpy_terms(self.mesh, self.p, self.t, self.rho_c, self.w,
                                                                  div_u, self.phi, T_local, u_local, 2, tagged)
        centre = np.full((1, 3), 1 / 3)
        gradient = np.einsum("tad,ta->td", _p2.basis_gradients(self.grad, centre)[:, 0], T_local)
        T_c = np.einsum("i,ti->t", _p2.basis(centre)[0], T_local)
        k_c, _dk = self._conductivity(T_c[:, None])
        centroid = _p2.basis(centre)[0]
        u_c = np.einsum("i,tic->tc", centroid, u_local)
        speed = np.linalg.norm(u_c, axis=1)
        projected = np.abs(np.einsum("tc,tac->ta", u_c, self.grad)).sum(axis=1)
        h_stream = np.where(projected > 0, 2 * speed / np.where(projected > 0, projected, 1.0), 0.0)
        peclet = self.rho_c * speed * h_stream / (2 * k_c[:, 0])

        def ro(a):
            return None if a is None else readonly_copy(a)
        return ConjugateHeatResult(
            temperature=ro(temperature), edges=ro(self.space.edges), element_order=2, stabilization=self.stabilization,
            heat_flux=ro(-k_c[:, 0][:, None] * gradient), generated_heat_rate_per_depth=ro(self.F),
            residual_heat_rate_per_depth=ro(residual), reaction_heat_rate_per_depth=ro(reaction),
            outward_prescribed_heat_rate_per_depth=ro(self.G) if self.flux_input is not None else None,
            ambient_convective_heat_rate_per_depth=ro(self.Bc) if with_convection else None,
            outward_convective_heat_rate_per_depth=ro(convective), advective_heat_rate_per_depth=ro(advective),
            outward_enthalpy_flow_per_depth=MappingProxyType(by_tag),
            exterior_enthalpy_outflow_per_depth=exterior_total,
            velocity_divergence_heat_rate_per_depth=divergence, interior_jump_heat_rate_per_depth=jump,
            peclet_number=ro(peclet))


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
        u, pressure, multiplier, temperature = system.advance(u, pressure, multiplier, temperature, step)
        norm, vector, J = system.residual(u, pressure, multiplier, temperature, s, jacobian=True)
        history.append(norm)
        own.append(system.own_norm)
    if stop is None:                              # no iteration left (or none possible): the same test, stall included;
        stop = rounding_stop(own, TOLERANCE, at_its_rounding())   # a state still falling is not at rounding
    system.stopped_at_rounding = stop == STOP_ROUNDING
    system.stop_rounding_multiple = system.rounding_multiple if system.stopped_at_rounding else 0.0
    return (u, pressure, multiplier, temperature), history, stop is not None


def solve_buoyant_flow(mesh, *, fluid_regions, mass_density, dynamic_viscosity, volumetric_heat_capacity,
                       isobaric_expansion_coefficient, reference_temperature, gravitational_acceleration,
                       thermal_conductivity=None, prandtl_number=None,
                       prescribed_velocity=None, traction=None, prescribed_temperature=None,
                       inward_heat_flux=None, convection=None, heat_source_density=None, body_force_density=None,
                       stabilization="supg", initial=None, continuation_steps=None, newton_iterations=NEWTON_ITERATIONS):
    """Solve 2D steady laminar Boussinesq convection in the fluid regions with conduction in the solids.

    mesh: a galerkin.mesh.Mesh with named regions, in metres; fluid_regions: the fluid region name(s).
    mass_density rho kg/m^3 > 0, dynamic_viscosity mu Pa s > 0, isobaric_expansion_coefficient beta 1/K >= 0:
        scalars or {fluid region: value}; mu may also be a temperature law (galerkin.property_laws.SutherlandLaw or
        TemperatureLaw, or a galerkin.thermal.ThermalConductivityModel), alone or per fluid region.
    thermal_conductivity k > 0 W/(m K) and volumetric_heat_capacity rho_c J/(m^3 K): scalars or {region: value}
        on every region (rho_c > 0 in the fluid; any value >= 0 in a solid, where u = 0); k may also be a
        temperature law, alone or per region.
    prandtl_number Pr > 0 (scalar or {fluid region: value}; None is none): the fluid's conductivity as
        k(T) = mu(T) c_p / Pr with c_p = rho_c / rho; thermal_conductivity then names the solid regions only (None
        without solids). A law is evaluated at the quadrature points from the P2 temperature and refused outside its
        range and at or below 0 K: a prescribed temperature outside it is refused before the solve, and a Newton step
        that leaves it is halved (at most 30 times).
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

    Raises BuoyantFlowConvergenceError when no path reaches the normalized residual 1e-10 at full gravity (and when
    a law refuses an iterate, with the law's refusal as its cause, or a step stays outside a law's range after the
    halvings), and ValueError for invalid input.
    """
    system, start, steps_limit = _prepared(
        mesh, fluid_regions, mass_density, dynamic_viscosity, volumetric_heat_capacity, isobaric_expansion_coefficient,
        reference_temperature, gravitational_acceleration, thermal_conductivity, prandtl_number, prescribed_velocity,
        traction, prescribed_temperature, inward_heat_flux, convection, heat_source_density, body_force_density,
        stabilization, initial, continuation_steps, newton_iterations)
    try:
        return _solved(system, start, steps_limit, newton_iterations)
    except _LawRefusal as exc:
        raise BuoyantFlowConvergenceError(f"Newton stopped: {exc}", 0.0, float("nan"), ()) from (exc.__cause__ or exc)


def _prepared(mesh, fluid_regions, mass_density, dynamic_viscosity, volumetric_heat_capacity,
              isobaric_expansion_coefficient, reference_temperature, gravitational_acceleration, thermal_conductivity,
              prandtl_number, prescribed_velocity, traction, prescribed_temperature, inward_heat_flux, convection,
              heat_source_density, body_force_density, stabilization, initial, continuation_steps, newton_iterations):
    """(system, start state, continuation step limit) of solve_buoyant_flow's validated inputs."""
    for name, value in (("mass_density", mass_density), ("dynamic_viscosity", dynamic_viscosity),
                        ("thermal_conductivity", thermal_conductivity), ("prandtl_number", prandtl_number),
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
    mu_input, mu_laws = _split_laws(dynamic_viscosity, "dynamic_viscosity")
    k_input, k_laws = _split_laws(thermal_conductivity, "thermal_conductivity")
    if prandtl_number is not None:
        k_input = _without_fluid_conductivity(mesh, fluid_regions, k_input, k_laws)
    elif thermal_conductivity is None:
        raise ValueError("thermal_conductivity is required (or prandtl_number for the fluid regions, with "
                         "thermal_conductivity for the solid regions)")
    variable = bool(mu_laws or k_laws or prandtl_number is not None)
    system = (_VariableCoupled if variable else _Coupled)(
        mesh, fluid_regions, mass_density, mu_input, isobaric_expansion_coefficient, k_input,
        volumetric_heat_capacity, t_ref, g, prescribed_velocity, traction, prescribed_temperature,
        heat_source_density, inward_heat_flux, convection, stabilization, body_force_density)
    if np.any(system.rho_f <= 0):
        raise ValueError("mass_density must be > 0 in every fluid region")
    if np.any(system.beta < 0):
        raise ValueError("isobaric_expansion_coefficient must be >= 0")
    if variable:
        prandtl = None if prandtl_number is None else _fluid_property(system.fluid, prandtl_number, "prandtl_number",
                                                                     positive=True)
        system.set_laws(mu_laws, k_laws, prandtl)
        system.refuse_prescribed(prescribed_temperature)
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
    if variable:
        bad = system.outside(start[3])
        if bad is not None:
            raise ValueError(f"the start temperature {bad[2]!r} K (the mean prescribed or ambient temperature, or "
                             f"initial=) lies outside the range {bad[1].temperature_range} K of {bad[0]}")
    return system, start, steps_limit


def _without_fluid_conductivity(mesh, fluid_regions, k_input, k_laws):
    """thermal_conductivity with prandtl_number: it may name the solid regions only; the fluid's entries are
    placeholders (k comes from mu c_p / Pr)."""
    names = [fluid_regions] if isinstance(fluid_regions, str) else list(fluid_regions)
    solids = [n for n in mesh.region_names if n not in names]
    if k_input is None:
        if solids:
            raise ValueError(f"thermal_conductivity is required for the solid regions {solids} (prandtl_number gives "
                             "the fluid's only)")
        return 1.0
    if not isinstance(k_input, Mapping) or any(n in k_input for n in names):
        raise ValueError("prandtl_number and a thermal_conductivity for a fluid region are both given: give the "
                         "fluid's conductivity once (thermal_conductivity then maps the solid regions only)")
    return {**{n: 1.0 for n in names}, **dict(k_input)}


def _solved(system, start, steps_limit, newton_iterations):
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
    if system.variable:                   # the coupled solution's own heat rates, with k at the points
        heat = system.law_heat(u, temperature)
        mu_range, k_range = system.property_ranges(temperature)
        system.at_region_means(temperature)
    else:
        heat = _heat_result(system, velocity_whole)
        mu_range, k_range = _constant_ranges(system)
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
        stopped_at_rounding=bool(getattr(system, "stopped_at_rounding", False)),
        dynamic_viscosity=MappingProxyType(mu_range), thermal_conductivity=MappingProxyType(k_range))


def _constant_ranges(system):
    """({fluid region: (min, max) mu}, {region: (min, max) k}) of constant properties."""
    fl, mesh = system.fluid, system.mesh
    regions_f, regions = np.asarray(fl.regions), np.asarray(mesh.regions)
    mu = {name: (float(system.mu_f[regions_f == r].min()), float(system.mu_f[regions_f == r].max()))
          for r, name in enumerate(fl.region_names) if np.any(regions_f == r)}
    k = {name: (float(system.k[regions == r].min()), float(system.k[regions == r].max()))
         for r, name in enumerate(mesh.region_names) if np.any(regions == r)}
    return mu, k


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
