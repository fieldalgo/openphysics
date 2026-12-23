# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Transport of diluted species with mass-action reactions on 2D triangle meshes (planar, per metre of depth).

N species ``c_i`` (mol/m^3) obey, in the advective form,

    dc_i/dt + u . grad c_i - div(D_i grad c_i) = R_i(c, T) + s_i,     R_i = sum_j nu_ij r_j,

with mass-action rates ``r_j = k_f,j prod_i c_i^a_ij - k_r,j prod_i c_i^b_ij``. Every unknown is P1. The
weak form is Galerkin, with optional SUPG (``stabilization="supg"``). Steady problems are solved by full
Newton with the analytic Jacobian; transient ones by TR-BDF2 (gamma = 2 - sqrt 2, L-stable, second order),
each stage a Newton solve, with a fixed step sequence or with error-controlled steps.

Boundary conditions are given per boundary tag. ``inward_species_flux`` and ``mass_transfer`` are
*diffusive* fluxes ``n . D grad c`` (n the outward normal; positive into the body): the equation is advective, so
an inlet whose total flux must be ``u c_in`` (Danckwerts) takes ``mass_transfer`` with ``k_m = u`` and ``c_b = c_in``, which
gives the diffusive flux ``u (c_in - c)`` and, with the advective ``u c``, the total ``u c_in``. An edge with
no condition has zero diffusive flux (outflow, or symmetry).

SUPG (see ``_p1_transport.supg_tau``): ``tau_K = (tau_adv^-2 + sigma_K^2)^(-1/2)`` with the streamline
length of the centroid velocity, the diffusivity along it ``D_u = u^T D u / |u|^2``, and
``sigma_K = |dR_i/dc_i|`` at the centroid state of the previous Newton iterate, held fixed within an
iteration (the Jacobian is exact for that frozen tau). For P1 the element diffusion term of the residual is
zero. Nothing is clipped: each result reports the minimum concentration and the count of nodes below zero.

Balances (``balance`` of a result, per species, mol/s per metre of depth, or mol per metre of depth per step):
the diffusive inflow per tag (read from the residual at prescribed nodes, from the conditions elsewhere),
the advective inflow ``-int c u.n ds`` per tag, the divergence term ``int c div u_h dA``, production, sources,
accumulation; ``closure`` uses the advection term as assembled, ``int (u.grad c) w``, and measures the solve;
``integration_by_parts_defect`` is the boundary form minus the assembled one (non-zero for a velocity that
is not exactly solenoidal, and from quadrature) and has no bound.
"""
from dataclasses import dataclass, field
from collections.abc import Mapping
import inspect
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from . import _p1_transport as p1
from . import _time_data
from ._time_data import LoadResolutionWarning
from ._public import ResultSurface
from .mesh import Mesh, refuse_untagged
from ._species_core import (  # the shared, dimension-free core (S0); its public names are re-exported here
    NEWTON_TOLERANCE, STEADY_CLOSURE_LIMIT, NEWTON_MAX_ITERATIONS, LINE_SEARCH_HALVINGS, ORDERING as _ORDERING, GAMMA,
    W0 as _W0, WG as _WG, W1 as _W1, A1 as _A1, A0 as _A0, STAGE_SHARES as _STAGE_SHARES,
    STAGE_WEIGHTS as _STAGE_WEIGHTS, refuse as _refuse, InflowWithoutInletValueWarning, CellPecletWarning,
    MissingInitialConcentrationWarning, NegativeConcentrationWarning, warn_peclet as _warn_peclet,
    SpeciesTransportConvergenceError, DilutedSpecies, ArrheniusRateConstant, MassActionReaction, MassTransfer,
    real as _real, Reaction as _Reaction, rates as _rates, newton as _newton, Stage as _Stage, undetermined_levels,
    level_text, steady_reactions as _steady_reactions, add_balance as _add_balance, error_norm as _error_norm,
    dirichlet_tags as _dirichlet_tags, balance_tables as _balance, initial_state as _initial,
    steady_anchored as _steady_anchored, steady_start as _steady_start, peclet_number as _peclet,
    tr_bdf2_step as _tr_bdf2, Refinements as _Refinements, solve as _solve)

# the public objects keep this module as their home (repr, pickling, documentation, the API scan's scope)
for _obj in (InflowWithoutInletValueWarning, CellPecletWarning, MissingInitialConcentrationWarning,
             NegativeConcentrationWarning, SpeciesTransportConvergenceError, DilutedSpecies, ArrheniusRateConstant,
             MassActionReaction, MassTransfer, undetermined_levels, level_text):
    _obj.__module__ = __name__
del _obj


_PATHS = {}


def _einsum(subscripts, *operands):
    """``numpy.einsum``, with contraction-order optimisation for three or more operands. The order is that of
    ``optimize=True``, found once for the shapes: on a small mesh finding it takes longer than the sum."""
    if len(operands) < 3:
        return np.einsum(subscripts, *operands)
    key = (subscripts, *(np.shape(a) for a in operands))
    if key not in _PATHS:
        if len(_PATHS) >= 256:
            _PATHS.clear()
        _PATHS[key] = np.einsum_path(subscripts, *operands, optimize=True)[0]
    return np.einsum(subscripts, *operands, optimize=_PATHS[key])

__all__ = ["InflowWithoutInletValueWarning", "CellPecletWarning", "MissingInitialConcentrationWarning",
           "NegativeConcentrationWarning", "NEGATIVE_CONCENTRATION_TOLERANCE",
           "SpeciesTransportConvergenceError", "DilutedSpecies", "ArrheniusRateConstant", "MassActionReaction",
           "MassTransfer", "SpeciesTransportResult", "TransientSpeciesTransportResult", "solve_species_transport",
           "species_transport_residual", "undetermined_levels", "level_text", "STEADY_CLOSURE_LIMIT",
           "MAX_STEP_SHARE", "LoadResolutionWarning"]

#: a converged steady solve whose balance of a species is open by more than this share of its largest term takes one Newton
#: step more: Newton's stop bounds each row, and the balance adds the rows up
BALANCE = 1e-10
#: a solved concentration below -this share of its own species' largest |c| in the result warns
#: (``NegativeConcentrationWarning``); a deficit within round-off of the largest |c| of any species does not
NEGATIVE_CONCENTRATION_TOLERANCE = 1e-3
#: two concentrations of one node that differ by at most this share of the larger are the same value
_SAME_VALUE = 1e-12
#: inflows into one node that differ by at most this share of the larger are equal
_SAME_INFLOW = 1e-9
#: the default bound of an adaptive step, as a share of the output interval it lies in (read at call time): from the
#: initial state's small error estimate the controller grew a step over a whole interval, so a source pulse of 1 s at
#: t = 5 in outputs [0, 10] added nothing (independent review, 2026-12-23)
MAX_STEP_SHARE = 1.0 / 8.0
# phi_a(q) phi_b(q) at the edge-midpoint points, (q, a*3 + b)
_PHI_PHI = (p1.MIDPOINT_SHAPES[:, :, None] * p1.MIDPOINT_SHAPES[:, None, :]).reshape(3, 9)


@dataclass(frozen=True, kw_only=True)
class SpeciesTransportResult(ResultSurface):
    """A steady solution, or one state of a transient run (its ``balance`` is then that step's)."""
    species: tuple
    concentration: Mapping
    reaction_rate: np.ndarray
    reaction_heat_source_density: np.ndarray | None
    balance: Mapping
    minimum_concentration: Mapping
    negative_node_count: Mapping
    maximum_cell_peclet_number: float
    iteration_count: int
    relative_residual: float
    #: {species: {tag: {"requested", "actual"}}} of the tags with a prescribed concentration where the velocity
    #: enters: int c max(0, -u . n) ds of the tag's own values and of the solution, mol/(m s)
    prescribed_inflow: Mapping = field(default_factory=dict)
    #: {species: {tag: {other tag: nodes}}}: the nodes of ``tag`` that hold the different value of ``other tag``
    shared_nodes: Mapping = field(default_factory=dict)

    BASIS = "planar"
    UNITS = MappingProxyType({"concentration": "mol/m^3", "reaction_rate": "mol/(m^3 s)",
                              "reaction_heat_source_density": "W/m^3", "minimum_concentration": "mol/m^3",
                              "maximum_cell_peclet_number": "1", "relative_residual": "1",
                              "prescribed_inflow": "mol/(m s)",
                              "balance": "mol/(m s) (steady) or mol/m per step (transient)"})


@dataclass(frozen=True, kw_only=True)
class TransientSpeciesTransportResult(ResultSurface):
    """``time (K+1,)`` and ``states`` (index 0 the initial state), the accepted step sizes, the accepted and
    rejected step counts (``rejected_steps`` includes the ``probe_cut_steps``, the adaptive steps the time-data
    probe cut), ``time_step_limit (K,)``, the bound of the steps in each output interval (a fixed run without
    ``time_step_limit``: the interval), ``step_error_estimates (steps, S)``, the largest error over the nodes that the
    integrator estimates for each accepted step and species (the adaptive control judges the same estimate; a fixed run
    only records it), and ``balance`` over the run, with ``first_instant_inflow``:
    what the prescribed nodes took up at the first time because the given initial state differs there (part of
    ``diffusive_inflow``)."""
    time: np.ndarray
    states: tuple
    step_sizes: np.ndarray
    accepted_steps: int
    rejected_steps: int
    probe_cut_steps: int
    time_step_limit: np.ndarray
    step_error_estimates: np.ndarray
    balance: Mapping

    BASIS = "planar"
    UNITS = MappingProxyType({"time": "s", "step_sizes": "s", "time_step_limit": "s",
                              "step_error_estimates": "mol/m^3", "balance": "mol/m over the run"})


# ---- input checks ---------------------------------------------------------------------------------------


def _tensor(value, name):
    a = np.asarray(value, dtype=float)
    if a.shape == ():
        d = _real(value, name, positive=True)
        return np.array([[d, 0.0], [0.0, d]])
    if a.shape != (2, 2) or not np.all(np.isfinite(a)) or abs(a[0, 1] - a[1, 0]) > 1e-12 * np.abs(a).max():
        raise ValueError(f"{name} must be a positive scalar or a symmetric 2x2 tensor")
    if np.min(np.linalg.eigvalsh(a)) <= 0:
        raise ValueError(f"{name} must be positive definite")
    return a


def _held_way_out(rx, i, names):
    """The advice of the refusal of a surface reaction that changes species ``i`` where it is held: a reaction that
    consumes it can keep its rate in that species by writing only the other species, with its orders (review,
    2026-12-23)."""
    def num(v):
        return int(v) if float(v) == int(v) else float(v)
    if rx.nu[i] < 0 and rx.reverse is None:
        rest = {names[k]: num(v) for k, v in enumerate(rx.nu) if v and k != i}
        orders = {names[k]: num(v) for k, v in enumerate(rx.a) if v}
        if rest:
            return (f"to keep its rate in {names[i]!r} without changing it, write the reaction as stoichiometry "
                    f"{rest} with forward_orders {orders}; or prescribe it elsewhere")
    return "prescribe it elsewhere or leave the reaction out"


# ---- velocity --------------------------------------------------------------------------------------------

class _Velocity:
    """The velocity at the edge midpoints (``(T, 3, 2)``), the centroids (``(T, 2)``) and its divergence at the
    midpoints, at a time."""

    def __init__(self, mesh, geo, value, transient):
        self.kind = "none"
        self.geo, self.transient = geo, transient
        if value is None:
            return
        from .navier_stokes import NavierStokesResult
        from .stokes import StokesResult
        if isinstance(value, (NavierStokesResult, StokesResult)):
            flow_mesh = value.mesh
            if (flow_mesh.nodes.shape != mesh.nodes.shape or not np.array_equal(flow_mesh.nodes, mesh.nodes)
                    or not np.array_equal(flow_mesh.triangles, mesh.triangles)):
                raise ValueError("advection_velocity: the flow result is on another mesh")
            u = np.asarray(value.velocity, dtype=float)
            edges = np.asarray(value.edges)
            index = {tuple(sorted(e)): k for k, e in enumerate(edges.tolist())}
            t = geo.triangles
            local = [(0, 1), (1, 2), (2, 0)]
            ids = np.array([[index[tuple(sorted((tri[a], tri[b])))] for a, b in local] for tri in t.tolist()])
            n = mesh.nodes.shape[0]
            self.kind = "p2"
            self.vertices = u[:n]
            self.mid = u[n + ids]                                        # (T, 3, 2): P2 dofs at the midpoints
            vert = u[t]                                                  # (T, 3, 2)
            self.centroid = -vert.sum(axis=1) / 9.0 + 4.0 * self.mid.sum(axis=1) / 9.0
            # div of the P2 field at the midpoints: grad phi of P2 at midpoint (a,b) is 4 (l_a grad l_b + ...)
            g = geo.gradients                                            # (T, 3, 2) grads of lambda
            div = np.zeros((len(t), 3))
            lam = p1.MIDPOINT_SHAPES                                     # (q, 3) barycentric at midpoints
            for q in range(3):
                for a in range(3):                                      # vertex functions l(2l-1): grad (4l-1) grad l
                    div[:, q] += (4 * lam[q, a] - 1) * _einsum("ti,ti->t", vert[:, a], g[:, a])
                for e, (a, b) in enumerate(local):                      # edge functions 4 l_a l_b
                    grad = 4 * (lam[q, a] * g[:, b] + lam[q, b] * g[:, a])
                    div[:, q] += _einsum("ti,ti->t", self.mid[:, e], grad)
            self.div = div
            return
        if callable(value):
            n_args = len(inspect.signature(value).parameters)
            if n_args != (3 if transient else 2):
                raise ValueError(f"advection_velocity: a callback takes (x, y{', t' if transient else ''})")
            self.kind, self.callback = "callback", value
            return
        a = np.asarray(value, dtype=float)
        if a.shape == (2,) and np.all(np.isfinite(a)):
            self.kind, self.constant = "constant", a
            return
        if a.shape == (mesh.nodes.shape[0], 2) and np.all(np.isfinite(a)):
            self.kind, self.nodal = "nodal", a
            g = geo.gradients
            self.mid = geo.at_midpoints(a)
            self.centroid = a[geo.triangles].mean(axis=1)
            self.div = np.repeat(_einsum("tai,tai->t", a[geo.triangles], g)[:, None], 3, axis=1)
            return
        raise ValueError("advection_velocity must be None, a 2-vector, an (N, 2) nodal array, a callback or a "
                         "Stokes/Navier-Stokes result on the same mesh")

    def call(self, points, time, check=True):
        x, y = points[..., 0], points[..., 1]
        u = np.asarray(self.callback(x, y, time) if self.transient else self.callback(x, y), dtype=float)
        u = np.broadcast_to(u, points.shape).copy() if u.shape != points.shape else u
        if check and not np.all(np.isfinite(u)):
            raise ValueError("advection_velocity: the callback returned non-finite values")
        return u

    def at(self, time, divergence=False):
        """``(midpoint velocity (T, 3, 2), centroid velocity (T, 2), divergence at midpoints (T, 3))``."""
        geo = self.geo
        T = len(geo.triangles)
        if self.kind == "none":
            return np.zeros((T, 3, 2)), np.zeros((T, 2)), np.zeros((T, 3))
        if self.kind == "constant":
            return (np.broadcast_to(self.constant, (T, 3, 2)).copy(), np.broadcast_to(self.constant, (T, 2)).copy(),
                    np.zeros((T, 3)))
        if self.kind in ("p2", "nodal"):
            return self.mid, self.centroid, self.div
        cache = self.__dict__.setdefault("_cache", {})
        key = (float(time), bool(divergence))
        if key in cache:                    # a step evaluates each stage time several times; the arrays are read-only
            return cache[key]
        if len(cache) >= 8:
            cache.pop(next(iter(cache)))
        cache[key] = self._evaluate(time, divergence)
        return cache[key]

    def _evaluate(self, time, divergence):
        geo = self.geo
        T = len(geo.triangles)
        mid = self.call(geo.midpoints, time)
        cen = self.call(geo.centroids, time)
        if not divergence:
            return mid, cen, np.zeros((T, 3))
        # divergence of a callback by central differences at the midpoints, step 1e-6 of the element size
        h = 1e-6 * np.sqrt(geo.area)[:, None]
        e = np.zeros_like(geo.midpoints)
        div = np.zeros((T, 3))
        for axis in (0, 1):
            e[...] = 0.0
            e[..., axis] = h
            div += (self.call(geo.midpoints + e, time)[..., axis] - self.call(geo.midpoints - e, time)[..., axis]) / (2 * h)
        return mid, cen, div


def _entering(u, normal):
    """``max(0, -u . n)`` at the edge quadrature points, 0 below 1e-12 of the largest speed."""
    out = -_einsum("eqi,ei->eq", u, normal)
    out[out <= 1e-12 * np.abs(u).max(initial=0.0)] = 0.0
    return out


# ---- the discrete problem --------------------------------------------------------------------------------

class _Problem:
    def __init__(self, mesh, species, reactions, advection_velocity, temperature, prescribed_concentration,
                 inward_species_flux, mass_transfer, surface_reactions, species_source_density, stabilization,
                 transient, times=(0.0,)):
        if not isinstance(mesh, Mesh):
            raise TypeError("mesh must be a galerkin.mesh.Mesh")
        if not species or not all(isinstance(s, DilutedSpecies) for s in species):
            raise TypeError("species must be a nonempty sequence of DilutedSpecies")
        self.names = [s.name for s in species]
        if len(set(self.names)) != len(self.names):
            raise ValueError("species names must be distinct")
        if stabilization not in ("none", "supg"):
            raise ValueError('stabilization must be "none" or "supg"')
        self.mesh, self.species, self.supg, self.transient = mesh, tuple(species), stabilization == "supg", transient
        self.newton_tolerance = NEWTON_TOLERANCE        # this module's constant, read when the solve starts
        self.geo = p1.Triangles(mesh.nodes, mesh.triangles)
        self.N, self.S, self.T = mesh.nodes.shape[0], len(species), len(mesh.triangles)
        self.tensor = np.stack([self._diffusivity(s) for s in species])           # (S, T, 2, 2)
        self.K = np.stack([self.geo.stiffness(self.tensor[i]) for i in range(self.S)])  # (S, T, 3, 3)
        self.mass = self.geo.mass()                                               # (T, 3, 3)
        # temperature at nodes and midpoints
        self.temperature_given = temperature is not None
        if temperature is None:
            self.temp_mid = self.temp_nodes = None
        else:
            _refuse(temperature=temperature)
            t = np.asarray(temperature, dtype=float)
            if t.shape == ():
                t = np.full(self.N, _real(temperature, "temperature", positive=True))
            if t.shape != (self.N,) or not np.all(np.isfinite(t)) or np.any(t <= 0):
                raise ValueError("temperature must be a positive scalar or a nodal (N,) array in K")
            self.temp_nodes, self.temp_mid = t, self.geo.at_midpoints(t)
        self.reactions = [_Reaction(r, self.names, self.temperature_given, f"reactions[{k}]")
                          for k, r in enumerate(reactions)]
        self._check_elements()
        _refuse(advection_velocity=advection_velocity)
        self.velocity = _Velocity(mesh, self.geo, advection_velocity, transient)
        self.dirichlet = self._dirichlet(prescribed_concentration)
        self.flux = self._per_tag(inward_species_flux, "inward_species_flux", self._flux_value)
        self.transfer = self._per_tag(mass_transfer, "mass_transfer", self._transfer_value)
        self.surface = {}
        if surface_reactions is not None:
            if not isinstance(surface_reactions, Mapping):
                raise ValueError("surface_reactions must be a mapping {tag: [MassActionReaction, ...]}")
            for tag, rxs in surface_reactions.items():
                self._edges(tag, "surface_reactions")
                rxs = [rxs] if isinstance(rxs, MassActionReaction) else list(rxs)
                self.surface[tag] = [_Reaction(r, self.names, self.temperature_given, f"surface_reactions[{tag!r}][{k}]")
                                     for k, r in enumerate(rxs)]
                for k, rx in enumerate(self.surface[tag]):
                    # surface reactions are element-checked as volume ones are (independent review, 2026-12-23)
                    self._conserves(rx, f"surface_reactions[{tag!r}][{k}]")
                    if rx.enthalpy is not None:
                        raise ValueError(f"surface_reactions[{tag!r}][{k}]: reaction_enthalpy is taken on volume "
                                         "reactions only (the heat source density); a surface reaction's heat would "
                                         "be a boundary heat flux, which this solver does not report")
        self.source = self._source(species_source_density)
        self.edge_geometry = {}
        self._refuse_doubled_edges()
        self._fix(times)
        self.free = np.flatnonzero(~self.fixed)
        self._pattern()

    # -- inputs
    def _diffusivity(self, s):
        _refuse(diffusion_coefficient=s.diffusion_coefficient)
        value = s.diffusion_coefficient
        if isinstance(value, Mapping):
            names = list(self.mesh.region_names or [])
            regions = np.asarray(self.mesh.regions) if self.mesh.regions is not None else None
            if regions is None:
                raise ValueError(f"{s.name}: a per-region diffusion_coefficient needs mesh regions")
            refuse_untagged(regions)
            missing = set(names[r] for r in np.unique(regions)) - set(value)
            if missing or set(value) - set(names):
                raise ValueError(f"{s.name}: diffusion_coefficient regions {sorted(value)} do not match the mesh "
                                 f"regions {sorted(names)}")
            table = {n: _tensor(v, f"{s.name}: diffusion_coefficient[{n!r}]") for n, v in value.items()}
            return np.stack([table[names[r]] for r in regions])
        return np.broadcast_to(_tensor(value, f"{s.name}: diffusion_coefficient"), (self.T, 2, 2)).copy()

    def _check_elements(self):
        comps = [s.elements for s in self.species]
        if all(c is None for c in comps):
            self.element_names, self.composition = [], np.zeros((self.S, 0))
            return
        if any(c is None for c in comps):
            raise ValueError("elements: give a composition for every species or for none")
        self.element_names = sorted({e for c in comps for e in c})
        self.composition = np.array([[_real(c.get(e, 0), f"elements of {s.name}", nonnegative=True)
                                      for e in self.element_names] for s, c in zip(self.species, comps)])
        for k, rx in enumerate(self.reactions):
            self._conserves(rx, f"reactions[{k}]")

    def _conserves(self, rx, label):
        """With element compositions given, a volume or surface reaction must conserve every element."""
        if not self.element_names:
            return
        imbalance = rx.nu @ self.composition
        if np.any(np.abs(imbalance) > 1e-12 * max(1.0, np.abs(self.composition).max())):
            raise ValueError(f"{label} does not conserve the elements: "
                             + ", ".join(f"{e} {v:+g}" for e, v in zip(self.element_names, imbalance) if v))

    def _edges(self, tag, what):
        edges = (self.mesh.boundary_edges or {}).get(tag)
        if edges is None:
            raise ValueError(f"{what}: the mesh has no boundary edges tagged {tag!r}")
        return np.asarray(edges, dtype=np.int64)

    def species_map(self, value, what):
        if not isinstance(value, Mapping):
            raise ValueError(f"{what} must be a mapping {{species: value}}")
        for name in value:
            if name not in self.names:
                raise ValueError(f"{what} names {name!r}, which is not a species of the system")
        return value

    def _dirichlet(self, given):
        out = {}
        if given is None:
            return out
        _refuse(prescribed_concentration=given)
        if not isinstance(given, Mapping):
            raise ValueError("prescribed_concentration must be a mapping {tag: {species: value}}")
        for tag, per in given.items():
            nodes = np.asarray((self.mesh.boundary or {}).get(tag, []), dtype=np.int64)
            if nodes.size == 0:
                raise ValueError(f"prescribed_concentration: the mesh has no boundary nodes tagged {tag!r}")
            for name, v in self.species_map(per, f"prescribed_concentration[{tag!r}]").items():
                i = self.names.index(name)
                if callable(v):
                    values = np.asarray(v(self.mesh.nodes[nodes]), dtype=float)
                else:
                    values = np.full(nodes.size, _real(v, f"prescribed_concentration[{tag!r}][{name!r}]"))
                if values.shape != (nodes.size,) or not np.all(np.isfinite(values)):
                    raise ValueError(f"prescribed_concentration[{tag!r}][{name!r}] must give finite values")
                out[(i, tag)] = (nodes, values)
        return out

    def _fix(self, times):
        """The fixed dofs, their values and the tag each belongs to (``owner``, ``{dof: tag}``).

        Where tags meet with different values, the node takes that of the tag through whose edges at the node the
        most fluid enters, integrated over ``times``: the inlet beside a wall carries the concentration it prescribes
        whatever the order of the tags. Equal inflows take the larger concentration; without inflow at the node, the
        tag given last sets the value. (Tags that share an edge were refused before.)"""
        N = self.N
        self.fixed = np.zeros(N * self.S, dtype=bool)
        self.fixed_values = np.zeros(N * self.S)
        given = {}                                                  # dof -> [(tag, value)] in the order given
        for (i, tag), (nodes, values) in self.dirichlet.items():
            self.fixed[i * N + nodes] = True
            self.fixed_values[i * N + nodes] = values
            for dof, value in zip((i * N + nodes).tolist(), values.tolist()):
                given.setdefault(dof, []).append((tag, value))
        # a node whose tags agree is divided between them in the balance (``shares``), by the length of their edges there
        self.owner = {dof: min((tag for tag, _ in held), key=str) for dof, held in given.items()}
        self.shared_nodes, self.shares = {}, {}
        inflow, lengths = {}, {}
        for dof, held in given.items():
            values = [v for _, v in held]
            if len(held) == 1:
                continue
            node = dof % N
            if max(values) - min(values) <= _SAME_VALUE * max(map(abs, values)):
                for tag, _ in held:
                    if tag not in lengths:
                        lengths[tag] = self._node_lengths(tag)
                at = {tag: lengths[tag][node] for tag, _ in held}
                if sum(at.values()) > 0:
                    self.shares[dof] = {tag: length / sum(at.values()) for tag, length in at.items() if length > 0}
                continue
            for tag, _ in held:
                if tag not in inflow:
                    inflow[tag] = self._node_inflow(tag, times)
            entering = [inflow[tag].get(node, 0.0) for tag, _ in held]
            top, winner = max(entering), len(held) - 1
            if top > 0:
                winner = max((k for k, q in enumerate(entering) if q >= (1 - _SAME_INFLOW) * top),
                             key=lambda k: values[k])
            tag, value = held[winner]
            self.owner[dof], self.fixed_values[dof] = tag, value
            counts = self.shared_nodes.setdefault(self.names[dof // N], {})
            for other, v in held:
                if abs(v - value) > _SAME_VALUE * max(abs(v), abs(value)):
                    of = counts.setdefault(other, {})
                    of[tag] = of.get(tag, 0) + 1

    def _node_lengths(self, tag):
        """(N,): half the length of the tag's edges at each node."""
        edges = np.asarray((self.mesh.boundary_edges or {}).get(tag, ()), dtype=np.int64).reshape(-1, 2)
        out = np.zeros(self.N)
        half = 0.5 * np.linalg.norm(self.mesh.nodes[edges[:, 1]] - self.mesh.nodes[edges[:, 0]], axis=1)
        np.add.at(out, edges.ravel(), np.repeat(half, 2))
        return out

    def _node_inflow(self, tag, times):
        """``{node: int max(0, -u . n) phi ds}`` over the tag's edges; for a velocity callback in time, its integral
        over ``times`` by the trapezoidal rule. An inflow below 1e-12 of the largest speed on the tag is left out."""
        edges = np.asarray((self.mesh.boundary_edges or {}).get(tag, ()), dtype=np.int64).reshape(-1, 2)
        if self.velocity.kind == "none" or not len(edges):
            return {}
        edges, pts, shape, wq, normal = self._edge_geo(tag)
        out = np.zeros(self.N)
        weights = [1.0]
        if self.velocity.kind == "callback" and self.transient and len(times) > 1:
            steps = np.diff(times)
            weights = 0.5 * (np.append(steps, 0.0) + np.insert(steps, 0, 0.0))
        for time, weight in zip(times, weights):
            u = self.boundary_velocity(edges, pts, shape, time)
            np.add.at(out, edges.ravel(), weight * _einsum("eq,qa,eq->ea", wq, shape, _entering(u, normal)).ravel())
        return {int(n): float(out[n]) for n in np.flatnonzero(out)}

    def prescribed_inflow(self, c, time):
        """``{species: {tag: {"requested", "actual"}}}``: ``int c max(0, -u . n) ds``, what the velocity carries in
        through each tag with a prescribed concentration, of the tag's own values and of ``c``. What leaves through
        the same tag is not subtracted."""
        out = {}
        if self.velocity.kind == "none":
            return out
        for (i, tag), (nodes, values) in self.dirichlet.items():
            if tag not in (self.mesh.boundary_edges or {}):
                continue
            edges, pts, shape, wq, normal = self._edge_geo(tag)
            entering = _entering(self.boundary_velocity(edges, pts, shape, time), normal)
            if not np.any(entering):
                continue
            asked = c[i * self.N:(i + 1) * self.N].copy()
            actual = float(_einsum("eq,qa,ea,eq->", wq, shape, asked[edges], entering))
            asked[nodes] = values
            requested = float(_einsum("eq,qa,ea,eq->", wq, shape, asked[edges], entering))
            out.setdefault(self.names[i], {})[tag] = {"requested": requested, "actual": actual}
        return out

    def _flux_value(self, v, label):
        if callable(v):
            return v
        return _real(v, label)

    def _transfer_value(self, v, label):
        if not isinstance(v, MassTransfer):
            raise TypeError(f"{label} must be a MassTransfer record")
        _refuse(mass_transfer_coefficient=v.mass_transfer_coefficient, bulk_concentration=v.bulk_concentration)
        return (_real(v.mass_transfer_coefficient, f"{label}.mass_transfer_coefficient", nonnegative=True),
                _real(v.bulk_concentration, f"{label}.bulk_concentration"))

    def _per_tag(self, given, what, convert):
        out = {}
        if given is None:
            return out
        _refuse(**{what: given})
        if not isinstance(given, Mapping):
            raise ValueError(f"{what} must be a mapping {{tag: {{species: value}}}}")
        for tag, per in given.items():
            self._edges(tag, what)
            for name, v in self.species_map(per, f"{what}[{tag!r}]").items():
                out[(self.names.index(name), tag)] = convert(v, f"{what}[{tag!r}][{name!r}]")
        return out

    def _source(self, given):
        out = {}
        if given is None:
            return out
        _refuse(species_source_density=given)
        for name, v in self.species_map(given, "species_source_density").items():
            out[self.names.index(name)] = v if callable(v) else _real(v, f"species_source_density[{name!r}]")
        return out

    def time_probe(self, concentration_tolerance=1e-12, fixed=False, origin=0.0):
        """The time-data probe of a transient run: the callables of time among the data, each reduced to its values
        at its own points (sources at the edge midpoints, fluxes at the edge quadrature points, a velocity callback at
        the edge midpoints), all rate data. Numbers, arrays, a flow result and the prescribed concentrations
        (callbacks of the nodes only) do not depend on time and are not probed.

        A source or velocity is judged per mesh region (its points grouped by the region of their triangle; one
        group without regions), a flux per tag. A source's tolerance is ``concentration_tolerance`` (mol/m^3 over a
        step), a flux's that divided by the largest ``1.5 L / A`` of its edges (L the edge's length, A the area of
        its triangle: a bound of the concentration change of the edge's lumped nodes); a velocity has none.
        ``origin``: the time the solver counts its steps from."""
        data, groups, tolerance = {}, {}, {}
        mid = self.geo.midpoints
        regions = None if self.mesh.regions is None else np.asarray(self.mesh.regions, dtype=int)
        for i, v in sorted(self.source.items()):
            if callable(v):
                name = f"species_source_density[{self.names[i]!r}]"
                data[name] = (_time_data.RATE, lambda t, v=v: v(mid, t))
                tolerance[name] = concentration_tolerance
                if regions is not None:
                    groups[name] = regions[:, None]
        for (i, tag), v in self.flux.items():
            if callable(v):
                edges, pts = self._edge_geo(tag)[:2]
                name = f"inward_species_flux[{tag!r}][{self.names[i]!r}]"
                data[name] = (_time_data.RATE, lambda t, v=v, pts=pts: v(pts, t))
                self._edge_centroids(edges)
                owner = np.array([self._edge_owner[tuple(sorted(e))] for e in edges.tolist()], dtype=int)
                length = np.linalg.norm(self.mesh.nodes[edges[:, 1]] - self.mesh.nodes[edges[:, 0]], axis=1)
                tolerance[name] = concentration_tolerance / float(np.max(1.5 * length / self.geo.area[owner]))
        if self.velocity.kind == "callback":
            data["advection_velocity"] = (_time_data.RATE, lambda t: self.velocity.call(mid, t, check=False))
            if regions is not None:
                groups["advection_velocity"] = regions[:, None, None]
        return _time_data.DataProbe(data, groups=groups, tolerance=tolerance, fixed=fixed, origin=origin)

    def _edge_geo(self, tag):
        if tag not in self.edge_geometry:
            self.edge_geometry[tag] = self._geometry(self._edges(tag, "boundary"))
        return self.edge_geometry[tag]

    def own_edge_geo(self, tag):
        """The geometry of the edges ``tag`` owns (``tags``): each boundary edge is counted once."""
        self.tags()
        return self._own_geometry[tag]

    def _geometry(self, edges):
        a, b = self.mesh.nodes[edges[:, 0]], self.mesh.nodes[edges[:, 1]]
        length = np.linalg.norm(b - a, axis=1)
        tangent = (b - a) / length[:, None]
        normal = np.stack([tangent[:, 1], -tangent[:, 0]], axis=1)
        # outward: away from the triangle that owns the edge
        centroid = self._edge_centroids(edges)
        flip = _einsum("ei,ei->e", normal, 0.5 * (a + b) - centroid) < 0
        normal[flip] *= -1
        points = a[:, None, :] + p1.GAUSS_EDGE_POINTS[None, :, None] * (b - a)[:, None, :]
        shape = np.stack([1 - p1.GAUSS_EDGE_POINTS, p1.GAUSS_EDGE_POINTS], axis=1)    # (3, 2)
        weights = length[:, None] * p1.GAUSS_EDGE_WEIGHTS[None, :]
        return (edges, points, shape, weights, normal)

    def _edge_centroids(self, edges):
        if not hasattr(self, "_edge_owner"):
            owner = {}
            for t, tri in enumerate(self.mesh.triangles.tolist()):
                for a, b in ((0, 1), (1, 2), (2, 0)):
                    owner[tuple(sorted((tri[a], tri[b])))] = t
            self._edge_owner = owner
        return self.geo.centroids[[self._edge_owner[tuple(sorted(e))] for e in edges.tolist()]]

    def _pattern(self):
        t = self.geo.triangles
        S, N = self.S, self.N
        idx = (np.arange(S)[None, :, None] * N + t[:, None, :]).reshape(len(t), 3 * S)   # (T, 3S) species-major
        self.elem_dofs = idx
        self.rows = np.repeat(idx, 3 * S, axis=1).ravel()
        self.cols = np.tile(idx, (1, 3 * S)).ravel()

    # -- the residual
    def tags(self):
        """The boundary tags in the order they claim edges, each with the edges no earlier tag holds (a tag whose
        edges all belong to earlier ones is left out): the tags with a condition or a surface reaction first (sorted),
        then the others, fewer edges first (a side before a selection that holds it). Advective inflows and the inflow warning count each edge once, so a selection
        that lies on a domain side does not double the side's inflow (independent review, 2026-12-23)."""
        if not hasattr(self, "_own_geometry"):
            given = {tag for (_i, tag) in (*self.dirichlet, *self.flux, *self.transfer)} | set(self.surface)
            every = sorted(set(self.mesh.boundary_edges or {}))
            claimed, order, self._own_geometry = set(), [], {}
            rest = sorted((t for t in every if t not in given), key=lambda t: (len(self._edges(t, "boundary")), t))
            for tag in [t for t in every if t in given] + rest:
                edges = self._edges(tag, "boundary").reshape(-1, 2)
                keys = [tuple(sorted(e)) for e in edges.tolist()]
                keep = np.array([k not in claimed for k in keys], dtype=bool)
                claimed.update(keys)
                if keep.any():
                    order.append(tag)
                    self._own_geometry[tag] = (self._edge_geo(tag) if keep.all() else self._geometry(edges[keep]))
            self._tag_order = sorted(order)
        return self._tag_order

    def _refuse_doubled_edges(self):
        """Two tags that share mesh edges may not both carry a condition for the same species, nor both a surface
        reaction: the condition would act twice on those edges. A prescribed concentration holds its nodes, so a
        flux, a mass transfer or a surface reaction that changes the same species on its edges (the same tag
        included) would be ignored there: it is refused (independent review, 2026-12-23)."""
        def keys(tag):
            return {tuple(sorted(e)) for e in self._edges(tag, "boundary").reshape(-1, 2).tolist()}
        labels = {"dirichlet": "prescribed_concentration", "flux": "inward_species_flux", "transfer": "mass_transfer"}
        for i, name in enumerate(self.names):
            held = [(labels[k], tag) for k in ("dirichlet", "flux", "transfer") for (j, tag) in getattr(self, k)
                    if j == i]
            for x, (ka, ta) in enumerate(held):
                for kb, tb in held[x + 1:]:
                    if ka == labels["dirichlet"] != kb and keys(ta) & keys(tb):
                        raise ValueError(f"{ka}[{ta!r}] and {kb}[{tb!r}] give species {name!r} a condition on the "
                                         f"same mesh edges: the prescribed concentration holds those nodes, so the "
                                         f"{kb} would be ignored; give that boundary one condition")
                    if ta != tb and keys(ta) & keys(tb):
                        raise ValueError(f"{ka}[{ta!r}] and {kb}[{tb!r}] give species {name!r} a condition on the "
                                         "same mesh edges; give that boundary one condition")
            for (j, ta) in self.dirichlet:
                if j != i:
                    continue
                for tb, rxs in self.surface.items():
                    acting = [rx for rx in rxs if rx.nu[i]]
                    if acting and keys(ta) & keys(tb):
                        raise ValueError(f"prescribed_concentration[{ta!r}] and surface_reactions[{tb!r}] act on "
                                         f"species {name!r} on the same mesh edges: the prescribed concentration "
                                         "holds those nodes, so the surface reaction's change of it would be "
                                         "ignored; " + _held_way_out(acting[0], i, self.names))
        tags = sorted(self.surface)
        for x, ta in enumerate(tags):
            for tb in tags[x + 1:]:
                if keys(ta) & keys(tb):
                    raise ValueError(f"surface_reactions[{ta!r}] and surface_reactions[{tb!r}] share mesh edges; give "
                                     "those edges their reactions once")

    def natural_inflow(self, time):
        """``{tag: [species]}`` of the tagged edges where the velocity enters (u . n < 0 at an edge quadrature point,
        beyond 1e-12 of the largest boundary speed) and a species has neither a prescribed concentration nor a mass
        transfer there: its inflow value is then not given."""
        if self.velocity.kind == "none":
            return {}
        speeds = {}
        for tag in self.tags():
            edges, pts, shape, wq, normal = self.own_edge_geo(tag)
            u = self.boundary_velocity(edges, pts, shape, time)
            speeds[tag] = (_einsum("eqi,ei->eq", u, normal), np.abs(u).max(initial=0.0))
        top = max((v[1] for v in speeds.values()), default=0.0)
        out = {}
        for tag, (un, _) in speeds.items():
            if top > 0 and np.any(un < -1e-12 * top):
                missing = [n for i, n in enumerate(self.names) if (i, tag) not in self.dirichlet
                           and (i, tag) not in self.transfer]
                if missing:
                    out[tag] = missing
        return out

    def factor(self, matrix):
        """SuperLU factors of a free-dof matrix (CSC). The last factorization is kept with a copy of its matrix and
        reused when the next matrix is exactly equal (the same structure and the same values), as the two stage
        matrices and the error filter M + beta J of a step are for a linear problem; the result is then the
        same to the bit."""
        last = getattr(self, "_last_factor", None)
        if (last is not None and last[0].shape == matrix.shape and np.array_equal(last[0].indptr, matrix.indptr)
                and np.array_equal(last[0].indices, matrix.indices) and np.array_equal(last[0].data, matrix.data)):
            return last[1]
        lu = splu(matrix, permc_spec=_ORDERING)
        self._last_factor = (matrix.copy(), lu)
        return lu

    def _advection_operators(self, time, umid, w):
        """``int (u.grad phi_b) phi_a`` per element (T, 3, 3) and ``u.grad phi_b`` at the midpoints (T, q, b);
        they depend on the velocity only, so the pairs of the last few times (a step's stage times) are reused."""
        key = float(time)
        cache = self.__dict__.setdefault("_advection_cache", {})
        if key not in cache:
            ug_op = (umid[:, :, None, :] * self.geo.gradients[:, None, :, :]).sum(-1)      # (T, q, b)
            adv_op = np.matmul(p1.MIDPOINT_SHAPES.T, w[:, :, None] * ug_op)               # (T, a, b)
            if len(cache) >= 4:
                cache.pop(next(iter(cache)))
            cache[key] = (adv_op, ug_op)
        return cache[key]

    def residual(self, c, time, tau=None, want_jacobian=True, parts=False):
        """Spatial residual ``F(c)`` (all dofs, Dirichlet rows unchanged) and its Jacobian; with ``parts``, the
        all-node integrals of each term for the balance."""
        S, N, T, geo = self.S, self.N, self.T, self.geo
        C = c.reshape(S, N)
        ce = C[:, geo.triangles]                                         # (S, T, 3)
        cq = _einsum("qa,sta->stq", p1.MIDPOINT_SHAPES, ce)            # (S, T, q)
        w = (geo.area / 3.0)[:, None]                                    # (T, q) weights
        umid, ucen, udiv = self.velocity.at(time, divergence=parts)
        gradc = _einsum("tai,sta->sti", geo.gradients, ce)             # (S, T, 2)
        F = np.zeros((S, T, 3))
        Je = np.zeros((T, S, 3, S, 3)) if want_jacobian else None
        # diffusion
        F += _einsum("stab,stb->sta", self.K, ce)
        # advection (u at the midpoints times the constant element gradient), tested with phi_a
        ugrad = _einsum("tqi,sti->stq", umid, gradc)                   # (S, T, q)
        F += (w * ugrad) @ p1.MIDPOINT_SHAPES
        adv_op, ug_op = self._advection_operators(time, umid, w)
        # reactions at the midpoints
        temp = self.temp_mid
        R = np.zeros((S, T, 3))
        dR = np.zeros((S, S, T, 3))
        if self.reactions:
            r, dr = _rates(self.reactions, cq, temp)
            nu = np.stack([rx.nu for rx in self.reactions])               # (J, S)
            R = _einsum("js,jtq->stq", nu, r)
            dR = _einsum("js,jktq->sktq", nu, dr)
        src = np.zeros((S, T, 3))
        for i, v in self.source.items():
            src[i] = (np.asarray(v(geo.midpoints, time), dtype=float).reshape(T, 3) if callable(v)
                      else np.full((T, 3), v))
        F -= (w * (R + src)) @ p1.MIDPOINT_SHAPES
        if want_jacobian:
            for i in range(S):
                Je[:, i, :, i, :] += self.K[i] + adv_op
            # sum_q w_tq phi_a(q) phi_b(q) dR_sktq, as (S, S, T, 3, 3) -> (T, S, 3, S, 3)
            Je -= ((dR * w) @ _PHI_PHI).reshape(S, S, T, 3, 3).transpose(2, 0, 3, 1, 4)
        # SUPG: tau (u_K . grad phi_a) [u . grad c - R - s]; the time term is in the mass matrix
        if self.supg and tau is not None:
            tau, wa = self.supg_weight(tau, ucen)                        # wa (T, 3): u_K . grad phi_a
            resid = ugrad - R - src                                      # (S, T, q)
            F += tau[:, :, None] * wa[None] * (w * resid).sum(-1)[..., None]
            if want_jacobian:
                wug = (w[:, :, None] * ug_op).sum(1)                       # (T, b): sum_q w u.grad phi_b
                for i in range(S):
                    Je[:, i, :, i, :] += tau[i][:, None, None] * wa[:, :, None] * wug[:, None, :]
                G = (dR * w) @ p1.MIDPOINT_SHAPES                          # (S, S, T, b)
                Je -= (tau[:, None, :, None, None] * wa[None, None, :, :, None]
                       * G[:, :, :, None, :]).transpose(2, 0, 3, 1, 4)
        Fv = np.zeros(S * N)
        np.add.at(Fv, self.elem_dofs.ravel(), F.transpose(1, 0, 2).reshape(T, 3 * S).ravel())
        data = Je.reshape(T, 3 * S, 3 * S).ravel() if want_jacobian else None
        rows, cols = [self.rows], [self.cols]
        datas = [data] if want_jacobian else []
        bparts = {}
        # boundary conditions (diffusive inward fluxes), subtracted from the residual
        for (i, tag), v in self.flux.items():
            edges, pts, shape, wq, _ = self._edge_geo(tag)
            q = np.asarray(v(pts, time), dtype=float) if callable(v) else np.full(pts.shape[:2], v)
            load = _einsum("eq,qa,eq->ea", wq, shape, q)
            np.add.at(Fv, i * N + edges.ravel(), -load.ravel())
            bparts[("flux", i, tag)] = float(load.sum())
        for (i, tag), (km, cb) in self.transfer.items():
            edges, pts, shape, wq, _ = self._edge_geo(tag)
            cqe = _einsum("qa,ea->eq", shape, C[i][edges])
            q = km * (cb - cqe)
            load = _einsum("eq,qa,eq->ea", wq, shape, q)
            np.add.at(Fv, i * N + edges.ravel(), -load.ravel())
            bparts[("transfer", i, tag)] = float(load.sum())
            if want_jacobian:
                block = km * _einsum("eq,qa,qb->eab", wq, shape, shape)
                d = i * N + edges
                rows.append(np.repeat(d, 2, axis=1).ravel()); cols.append(np.tile(d, (1, 2)).ravel())
                datas.append(block.ravel())
        for tag, rxs in self.surface.items():
            edges, pts, shape, wq, _ = self._edge_geo(tag)
            cqe = _einsum("qa,sea->seq", shape, C[:, edges])           # (S, E, q)
            tq = None if self.temp_nodes is None else _einsum("qa,ea->eq", shape, self.temp_nodes[edges])
            r, dr = _rates(rxs, cqe, tq)
            nu = np.stack([rx.nu for rx in rxs])
            flux = _einsum("js,jeq->seq", nu, r)                       # inward production per area
            dflux = _einsum("js,jkeq->skeq", nu, dr)
            for i in range(S):
                load = _einsum("eq,qa,eq->ea", wq, shape, flux[i])
                np.add.at(Fv, i * N + edges.ravel(), -load.ravel())
                bparts[("surface", i, tag)] = bparts.get(("surface", i, tag), 0.0) + float(load.sum())
            if want_jacobian:
                blk = -_einsum("eq,qa,qb,skeq->eskab", wq, shape, shape, dflux)   # (E, S, S, 2, 2)
                for i in range(S):
                    for k in range(S):
                        di, dk = i * N + edges, k * N + edges
                        rows.append(np.repeat(di, 2, axis=1).ravel()); cols.append(np.tile(dk, (1, 2)).ravel())
                        datas.append(blk[:, i, k].ravel())
        J = None
        if want_jacobian:
            J = sp.csr_matrix((np.concatenate(datas), (np.concatenate(rows), np.concatenate(cols))),
                              shape=(S * N, S * N))
        if not parts:
            return Fv, J
        integrals = {"production": _einsum("tq,stq->s", w, R), "source": _einsum("tq,stq->s", w, src),
                     "assembled_advection": _einsum("tq,stq->s", w, ugrad),
                     "divergence_term": _einsum("tq,stq,tq->s", w, cq, udiv),
                     "boundary": bparts, "advective_inflow": self._advective_inflow(C, time)}
        return Fv, J, integrals

    def _advective_inflow(self, C, time):
        out = {}
        for tag in self.tags():
            edges, pts, shape, wq, normal = self.own_edge_geo(tag)
            un = _einsum("eqi,ei->eq", self.boundary_velocity(edges, pts, shape, time), normal)
            cqe = _einsum("qa,sea->seq", shape, C[:, edges])
            out[tag] = -_einsum("eq,seq,eq->s", wq, cqe, un)
        return out

    def boundary_velocity(self, edges, pts, shape, time):
        v = self.velocity
        if v.kind == "none":
            return np.zeros(pts.shape)
        if v.kind == "constant":
            return np.broadcast_to(v.constant, pts.shape).copy()
        if v.kind == "callback":
            return v.call(pts, time)
        if v.kind == "nodal":
            return _einsum("qa,eai->eqi", shape, v.nodal[edges])
        # P2: vertex values and the edge's midpoint dof, quadratic along the edge
        if not hasattr(self, "_p2_edge_mid"):
            self._p2_edge_mid = {}
        key = id(edges)
        if key not in self._p2_edge_mid:
            t = self.geo.triangles.tolist()
            lookup = {}
            for k, tri in enumerate(t):
                for e, (a, b) in enumerate(((0, 1), (1, 2), (2, 0))):
                    lookup[tuple(sorted((tri[a], tri[b])))] = v.mid[k, e]
            self._p2_edge_mid[key] = np.array([lookup[tuple(sorted(e))] for e in edges.tolist()])
        mid = self._p2_edge_mid[key]
        s = p1.GAUSS_EDGE_POINTS
        n0, n1, nm = (1 - s) * (1 - 2 * s), s * (2 * s - 1), 4 * s * (1 - s)
        verts = v.vertices[edges]
        return (n0[None, :, None] * verts[:, 0][:, None, :] + n1[None, :, None] * verts[:, 1][:, None, :]
                + nm[None, :, None] * mid[:, None, :])

    def supg_tau(self, c, time):
        """Per species and element (S, T); and the largest cell Peclet number."""
        geo = self.geo
        _, ucen, _ = self.velocity.at(time)
        speed = np.linalg.norm(ucen, axis=1)
        length = p1.streamline_length(geo.gradients, ucen)
        with np.errstate(invalid="ignore", divide="ignore"):
            unit = np.where(speed[:, None] > 0, ucen / np.where(speed > 0, speed, 1.0)[:, None], 0.0)
        tau = np.zeros((self.S, self.T))
        pe_max = 0.0
        sigma = np.zeros((self.S, self.T))
        if self.reactions:
            C = c.reshape(self.S, self.N)
            cc = C[:, geo.triangles].mean(axis=2)                       # centroid states (S, T)
            tc = None if self.temp_nodes is None else self.temp_nodes[geo.triangles].mean(axis=1)
            _, dr = _rates(self.reactions, cc, tc)
            nu = np.stack([rx.nu for rx in self.reactions])
            dR = _einsum("js,jkt->skt", nu, dr)
            sigma = np.abs(np.stack([dR[i, i] for i in range(self.S)]))
        for i in range(self.S):
            du = _einsum("ti,tij,tj->t", unit, self.tensor[i], unit)
            du = np.where(speed > 0, du, self.tensor[i][:, 0, 0])
            tau[i], pe = p1.supg_tau(speed, length, du, sigma[i])
            pe_max = max(pe_max, float(pe.max(initial=0.0)))
        return tau, pe_max

    def supg_weight(self, tau, ucen):
        """``(tau, u_K . grad phi_a)`` of the SUPG test function. ``tau`` is an (S, T) array (the weighting velocity
        is the centroid velocity of the time being evaluated) or a step's frozen pair ``(tau, wa)``
        (``frozen_supg``), which a transient step holds for its stages, its mass matrix and its balance."""
        if isinstance(tau, tuple):
            return tau
        return tau, _einsum("tai,ti->ta", self.geo.gradients, ucen)

    def frozen_supg(self, c, time):
        """The SUPG weight of a step: tau and the weighting velocity together, from the state ``c`` and the velocity
        at ``time`` (``_tr_bdf2`` passes the step's start state and its middle time). With a velocity that varies
        in time, a weight that followed each stage's time gave a different mass matrix per stage, so the step
        balance did not close (independent review, 2026-12-23)."""
        tau = self.supg_tau(c, time)[0]
        _, ucen, _ = self.velocity.at(time)
        return (tau, _einsum("tai,ti->ta", self.geo.gradients, ucen))

    def supg_mass(self, tau, time):
        """``int tau (u_K . grad phi_a) phi_b``: (S, T, 3, 3), with phi_b by the midpoint rule (exact: linear)."""
        _, ucen, _ = self.velocity.at(time)
        tau, wa = self.supg_weight(tau, ucen)
        return _einsum("st,ta,t->sta", tau, wa, self.geo.area / 3.0)[:, :, :, None] * np.ones((1, 1, 1, 3))

    def mass_matrix(self, tau, time):
        """The time-derivative matrix: consistent mass, plus the SUPG mass when stabilized (without it always the same
        matrix, kept)."""
        S, N, T = self.S, self.N, self.T
        plain = not self.supg or tau is None
        if plain and getattr(self, "_plain_mass", None) is not None:
            return self._plain_mass
        blocks = np.zeros((T, S, 3, S, 3))
        for i in range(S):
            blocks[:, i, :, i, :] = self.mass
            if self.supg and tau is not None:
                blocks[:, i, :, i, :] += self.supg_mass(tau, time)[i]
        matrix = sp.csr_matrix((blocks.reshape(T, 3 * S, 3 * S).ravel(), (self.rows, self.cols)), shape=(S * N, S * N))
        if plain:
            self._plain_mass = matrix
        return matrix

    # -- what the shared balances, steady start and time loop read (galerkin._species_core)
    def integral(self, c):
        """``int c_i dA`` per species (``_integral``)."""
        return _integral(self, c)

    def negative_point(self, c, time, i, node):
        """Where species ``i`` is at its minimum, for ``NegativeConcentrationWarning``: the node's ``position`` (m),
        the largest cell Peclet number of the triangles at it (``supg_tau``'s, at ``time``), the smallest
        ``diffusivity`` there (the mean of the tensor's diagonal) and the ``length`` h, the longest edge there."""
        geo = self.geo
        at = np.flatnonzero(np.any(geo.triangles == node, axis=1))
        _, ucen, _ = self.velocity.at(time)
        speed = np.linalg.norm(ucen[at], axis=1)
        length = p1.streamline_length(geo.gradients[at], ucen[at])
        with np.errstate(invalid="ignore", divide="ignore"):
            unit = np.where(speed[:, None] > 0, ucen[at] / np.where(speed > 0, speed, 1.0)[:, None], 0.0)
        du = _einsum("ti,tij,tj->t", unit, self.tensor[i][at], unit)
        du = np.where(speed > 0, du, self.tensor[i][at][:, 0, 0])
        _, pe = p1.supg_tau(speed, length, du, np.zeros(len(at)))
        nodes = np.asarray(self.mesh.nodes, dtype=float)
        corners = nodes[geo.triangles[at]]
        edges = np.linalg.norm(corners - np.roll(corners, 1, axis=1), axis=2)
        diagonal = np.einsum("tii->t", self.tensor[i][at]) / 2.0
        return {"position": tuple(float(x) for x in nodes[node]), "peclet": float(pe.max(initial=0.0)),
                "diffusivity": float(diagonal.min()), "length": float(edges.max())}

    def given_maximum(self, i, initial):
        """The largest value given for species ``i``: its prescribed concentrations and, in a transient run, its
        ``initial`` state (an ``(S N,)`` array); None when nothing is given."""
        values = [float(np.max(v)) for (j, _tag), (_n, v) in self.dirichlet.items() if j == i and np.size(v)]
        if initial is not None:
            values.append(float(np.max(np.asarray(initial).reshape(self.S, self.N)[i])))
        return max(values) if values else None

    def length(self):
        """The square root of the domain's area (the steady start's diffusion level)."""
        return float(np.sqrt(np.sum(self.geo.area)))

    def node_shares(self):
        """Each node's share of the area, a third of each triangle it is a corner of (the first-instant inflow)."""
        return np.bincount(self.geo.triangles.ravel(), np.repeat(self.geo.area / 3.0, 3), self.N)

    def source_points(self):
        """The element midpoints, where the well-mixed start averages a source callback."""
        return self.geo.midpoints


# ---- Newton ----------------------------------------------------------------------------------------------


# ---- balances --------------------------------------------------------------------------------------------

def _integral(problem, c):
    """``int c_i dA`` per species."""
    C = c.reshape(problem.S, problem.N)
    return _einsum("t,sta->s", problem.geo.area / 3.0, C[:, problem.geo.triangles])


# ---- results ---------------------------------------------------------------------------------------------

def _state(problem, c, balance, iterations, relative, pe_max, time):
    S, N = problem.S, problem.N
    C = c.reshape(S, N)
    concentration = {n: C[i].copy() for i, n in enumerate(problem.names)}
    rates = np.zeros((len(problem.reactions), N))
    heat = None
    if problem.reactions:
        rates, _ = _rates(problem.reactions, C, problem.temp_nodes)
        if any(rx.enthalpy is not None for rx in problem.reactions):
            heat = -sum((rx.enthalpy or 0.0) * rates[j] for j, rx in enumerate(problem.reactions))
    return SpeciesTransportResult(
        species=tuple(problem.names), concentration=MappingProxyType(concentration), reaction_rate=rates,
        reaction_heat_source_density=heat, balance=MappingProxyType(balance),
        minimum_concentration={n: float(C[i].min()) for i, n in enumerate(problem.names)},
        negative_node_count={n: int((C[i] < 0).sum()) for i, n in enumerate(problem.names)},
        maximum_cell_peclet_number=pe_max, iteration_count=iterations, relative_residual=relative,
        prescribed_inflow=problem.prescribed_inflow(c, time), shared_nodes=problem.shared_nodes)


# ---- public API ------------------------------------------------------------------------------------------

def solve_species_transport(mesh, *, species, reactions=(), advection_velocity=None, temperature=None,
                            prescribed_concentration=None, inward_species_flux=None, mass_transfer=None,
                            surface_reactions=None, species_source_density=None, initial_concentration=None,
                            time=None, time_stepping="adaptive", relative_tolerance=None,
                            concentration_tolerance=None, stabilization="none", time_step_limit=None,
                            breakpoint_times=None, progress=None):
    """Steady (``time=None``) or transient transport of diluted species with reactions; see the module.

    ``prescribed_concentration``, ``inward_species_flux`` (mol/(m^2 s), diffusive, positive inward) and
    ``mass_transfer`` (``MassTransfer`` records) are ``{tag: {species: value}}``; ``surface_reactions`` is
    ``{tag: [MassActionReaction]}``; ``species_source_density`` is ``{species: value or callback(points, time)}``.
    A transient run takes ``time`` (s), the output times starting at the initial state's time, and
    ``initial_concentration`` ``{species: value, (N,) array or callback(nodes)}``. ``time_stepping="fixed"``
    steps exactly through ``time``; ``"adaptive"`` controls each step's error estimate with
    ``relative_tolerance`` (default 1e-6) and ``concentration_tolerance`` (default 1e-12 mol/m^3) and lands on
    every output time. ``time_step_limit`` (s) bounds every adaptive step (default ``MAX_STEP_SHARE`` of the output
    interval the step lies in); with ``"fixed"`` it splits each interval into equal steps of at most ``time_step_limit``
    (default: one step per interval). No step crosses a time of ``breakpoint_times`` (s): a step ends exactly at
    each one inside the run, for sources or fluxes that switch on or off at known times (one at an output time is
    one-sided on both sides). The callables of time among the data (source and flux callbacks, a velocity callback)
    are sampled within every candidate step (``_time_data``): an adaptive step whose stage times do not resolve one
    is halved while halving resolves it, down to the step floor, where it is accepted with
    ``LoadResolutionWarning``; a datum that switches exactly at an output time makes that time a breakpoint; a datum
    that does not settle under halving (noise) is not cut for; a fixed run is judged at its end and warns once with
    the count of such steps. A step-floor error names the datum the probe last found unresolved.

    A node where tags prescribe different concentrations takes that of the tag through which the most fluid enters
    beside the node (integrated over the output times, for a velocity callback); equal inflows take the larger concentration,
    and without inflow the tag given last. ``shared_nodes`` of a result counts these nodes and ``prescribed_inflow``
    has the requested and the actual advective inflow of each inlet.

    ``progress`` (a transient run only, optional): a callable ``progress(t, accepted, rejected)`` called after each
    accepted step with the time reached (s) and the run's accepted and rejected step counts so far. It only reads
    them: the result is the same with or without it.
    """
    _refuse(time=time, relative_tolerance=relative_tolerance, concentration_tolerance=concentration_tolerance,
            time_step_limit=time_step_limit, breakpoint_times=breakpoint_times)
    if progress is not None and not callable(progress):
        raise ValueError("progress is a callable progress(t, accepted, rejected), or None")
    transient = time is not None
    given_times = np.asarray(time, dtype=float).ravel() if transient else np.zeros(1)
    problem = _Problem(mesh, list(species), list(reactions), advection_velocity, temperature,
                       prescribed_concentration, inward_species_flux, mass_transfer, surface_reactions,
                       species_source_density, stabilization, transient, given_times[np.isfinite(given_times)])
    refinements = _Refinements(time_step_limit=time_step_limit, breakpoint_times=breakpoint_times,
                               max_step_share=MAX_STEP_SHARE, negative_tolerance=NEGATIVE_CONCENTRATION_TOLERANCE,
                               balanced_steady=True)
    return _solve(problem, time=time, time_stepping=time_stepping, relative_tolerance=relative_tolerance,
                  concentration_tolerance=concentration_tolerance, initial_concentration=initial_concentration,
                  state=_state, transient_result=TransientSpeciesTransportResult, levels=undetermined_levels,
                  stacklevel=2, closure_limit=STEADY_CLOSURE_LIMIT, refinements=refinements, step=_step,
                  balance_limit=BALANCE, progress=progress)


def _step(*args, **given):
    """The time loop's step: this module's ``_tr_bdf2``, looked up when a step is taken."""
    return _tr_bdf2(*args, **given)


def species_transport_residual(mesh, *, species, concentration, reactions=(), advection_velocity=None,
                               temperature=None, prescribed_concentration=None, inward_species_flux=None,
                               mass_transfer=None, surface_reactions=None, species_source_density=None,
                               stabilization="none"):
    """The steady discrete residual ``F (S N,)`` and its Jacobian (sparse, species-major dofs ``i N + node``)
    at the state ``concentration {species: (N,)}``, with SUPG's tau from that state; prescribed dofs keep their
    physical rows, and ``free`` (the third return value) lists the unknowns. For polishing a solution or
    checking the Jacobian; it solves nothing."""
    problem = _Problem(mesh, list(species), list(reactions), advection_velocity, temperature,
                       prescribed_concentration, inward_species_flux, mass_transfer, surface_reactions,
                       species_source_density, stabilization, False)
    c = _initial(problem, concentration, "concentration")
    tau = problem.supg_tau(c, 0.0)[0] if problem.supg else None
    F, J = problem.residual(c, 0.0, tau, want_jacobian=True)
    return F, J, problem.free.copy()
