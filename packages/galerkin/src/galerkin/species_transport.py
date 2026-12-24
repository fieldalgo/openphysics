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
import warnings

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from . import _p1_transport as p1
from . import _time_data
from ._time_data import LoadResolutionWarning
from ._public import ResultSurface, refuse_text
from .electrochemistry import MOLAR_GAS_CONSTANT
from .mesh import Mesh, refuse_untagged


def _einsum(*operands):
    """``numpy.einsum``, with contraction-order optimisation for three or more operands."""
    return np.einsum(*operands, optimize=len(operands) > 3)

__all__ = ["InflowWithoutInletValueWarning", "CellPecletWarning", "MissingInitialConcentrationWarning",
           "NegativeConcentrationWarning", "NEGATIVE_CONCENTRATION_TOLERANCE",
           "SpeciesTransportConvergenceError", "DilutedSpecies", "ArrheniusRateConstant", "MassActionReaction",
           "MassTransfer", "SpeciesTransportResult", "TransientSpeciesTransportResult", "solve_species_transport",
           "species_transport_residual", "undetermined_levels", "level_text", "STEADY_CLOSURE_LIMIT",
           "MAX_STEP_SHARE", "LoadResolutionWarning"]

NEWTON_TOLERANCE = 1e-10
#: the share of what a species takes in or makes that a steady solve may leave unaccounted for (the sum of its free
#: rows' residuals) without another Newton step: the rows of very flat elements are so large that the scaled residual
#: is met by a state far from the solution
STEADY_UNBALANCED = 1e-5
#: Newton steps in a row that may fail to halve that share before the solve ends (independent review, 2026-12-24: with 1,
#: solves that start far off were refused; 4 was the most that any of 2,570 strips needed, and more cost nothing)
BALANCE_PATIENCE = 8
#: a steady solve whose balance closure of a species exceeds this share of the largest balance term of any species is
#: refused: Newton's scaled residual can be small while a species' level is not determined (independent review,
#: 2026-12-23; the closure is then the whole production, a share of about 1). A converged solve's closure is the sum
#: of its residual rows, which grows with the mesh (1.2e-6 on a 405-node strip at Newton's 1e-10), so the limit
#: leaves that room
STEADY_CLOSURE_LIMIT = 1e-2
NEWTON_MAX_ITERATIONS = 50
#: a solved concentration below -this share of its own species' largest |c| in the result warns
#: (``NegativeConcentrationWarning``); a deficit within round-off of the largest |c| of any species does not
NEGATIVE_CONCENTRATION_TOLERANCE = 1e-3
LINE_SEARCH_HALVINGS = 30
# minimum degree on the pattern of A + A^T: the systems are structurally symmetric (FEM), and it fills about half as
# much as SciPy's default COLAMD (nx = 128, three species: 9.2e6 against 1.7e7 entries of L + U)
_ORDERING = "MMD_AT_PLUS_A"
#: two concentrations of one node that differ by at most this share of the larger are the same value
_SAME_VALUE = 1e-12
#: inflows into one node that differ by at most this share of the larger are equal
_SAME_INFLOW = 1e-9
GAMMA = 2.0 - np.sqrt(2.0)
#: the default bound of an adaptive step, as a share of the output interval it lies in (read at call time): from the
#: initial state's small error estimate the controller grew a step over a whole interval, so a source pulse of 1 s at
#: t = 5 in outputs [0, 10] added nothing (independent review, 2026-12-23)
MAX_STEP_SHARE = 1.0 / 8.0
# phi_a(q) phi_b(q) at the edge-midpoint points, (q, a*3 + b)
_PHI_PHI = (p1.MIDPOINT_SHAPES[:, :, None] * p1.MIDPOINT_SHAPES[:, None, :]).reshape(3, 9)
# weights of the quadratic interpolant of f on the stage times 0, gamma, 1 of a step, integrated over [0, 1]
_W0 = 0.5 - 1.0 / (6.0 * GAMMA)
_WG = 1.0 / (6.0 * GAMMA * (1.0 - GAMMA))
_W1 = (1.0 / 3.0 - GAMMA / 2.0) / (1.0 - GAMMA)
_A1 = 1.0 / (GAMMA * (2.0 - GAMMA))
_A0 = (1.0 - GAMMA) ** 2 / (GAMMA * (2.0 - GAMMA))
# the weights a step's balance gives the data at its stage times 0, gamma, 1 (shares of the step; they sum to 1): the
# scheme's own quadrature of a time-dependent datum, which the time-data probe compares with its samples
_STAGE_SHARES = np.array([0.0, GAMMA, 1.0])
_STAGE_WEIGHTS = np.array([_A1 * GAMMA / 2, _A1 * GAMMA / 2, GAMMA / 2])


def _refuse(**values):
    """``TypeError`` naming the first argument that is or holds a ``str`` (SI numbers only)."""
    for name, value in values.items():
        refuse_text(name, value)


class InflowWithoutInletValueWarning(UserWarning):
    """A tagged boundary where the velocity enters has, for some species, no prescribed concentration and no mass
    transfer (see ``solve_species_transport``)."""


class CellPecletWarning(UserWarning):
    """The largest cell Peclet number of a solve without stabilization is above 1: the Galerkin solution can
    oscillate (independent review, 2026-12-23)."""


class MissingInitialConcentrationWarning(UserWarning):
    """A transient solve's ``initial_concentration`` leaves out species, which then start at 0."""


#: evaluations of the reaction rates after which the batch behind a restarted steady solve stops where it is
BATCH_EVALUATIONS = 20000
#: adaptive steps in a row returned by Newton unsolved, with ``HELD_SHARE`` more such steps to the next output or breakpoint, after
#: which every step of the run takes at least one Newton iteration (a source switched on at t = 0.3137 s held the steps at 6e-12 s;
#: independent review, 2026-12-24)
HELD_STEPS = 20
HELD_SHARE = 1e5


class NegativeConcentrationWarning(UserWarning):
    """A solved concentration falls below zero by more than ``NEGATIVE_CONCENTRATION_TOLERANCE`` of the largest
    concentration of the result (P1 undershoot, or an unphysical root); nothing is clipped."""


def _warn_negative(problem, states):
    """``NegativeConcentrationWarning`` naming each species whose minimum over ``states`` (``(S N,)`` arrays) is
    below ``-NEGATIVE_CONCENTRATION_TOLERANCE`` times that species' own largest |c|, and beyond round-off (64 ulp) of
    the largest |c| of any species. One scale for all let a large inert species hide another's undershoot (an inert
    N at 1000 mol/m^3 silenced A's -0.18; review, 2026-12-23)."""
    C = np.stack([np.asarray(c).reshape(problem.S, problem.N) for c in states])
    own = np.abs(C).max(axis=(0, 2), initial=0.0)                                   # (S,)
    floor = 64 * np.finfo(float).eps * float(own.max(initial=0.0))
    low = C.min(axis=(0, 2))
    named = [f"{n!r} to {low[i]:.3g} mol/m^3 (its largest |c| {own[i]:.3g})" for i, n in enumerate(problem.names)
             if low[i] < -max(NEGATIVE_CONCENTRATION_TOLERANCE * own[i], floor)]
    if named:
        warnings.warn("the solved concentration falls below zero: " + ", ".join(named) + "; refine the mesh where it "
                      "changes fast, or check the root", NegativeConcentrationWarning, stacklevel=3)


def _warn_peclet(problem, pe):
    if not problem.supg and pe > 1.0:
        warnings.warn(f"the largest cell Peclet number is {pe:.3g} > 1 without stabilization: the Galerkin solution "
                      'can oscillate; use stabilization="supg" or refine the mesh', CellPecletWarning, stacklevel=3)


class SpeciesTransportConvergenceError(RuntimeError):
    """Newton did not reach the tolerance (or a step size fell below its floor); ``history`` has the
    scaled residuals of the last solve."""

    def __init__(self, message, history):
        super().__init__(message)
        self.history = tuple(history)


@dataclass(frozen=True, kw_only=True)
class DilutedSpecies:
    """A species: ``diffusion_coefficient`` (m^2/s) a scalar, a symmetric positive-definite 2x2 tensor, or
    ``{region name: scalar or tensor}``; ``elements`` an optional ``{element: count}`` composition."""
    name: str
    diffusion_coefficient: object
    elements: Mapping | None = None

    def __post_init__(self):
        _refuse(diffusion_coefficient=self.diffusion_coefficient, elements=self.elements)


@dataclass(frozen=True, kw_only=True)
class ArrheniusRateConstant:
    """``k = A T^beta exp(-E_a / (R T))``; ``pre_exponential_factor`` in the rate constant's SI unit at
    ``beta = 0`` (that unit times K^-beta otherwise), ``activation_energy`` in J/mol."""
    pre_exponential_factor: float
    activation_energy: float
    temperature_exponent: float = 0.0

    def __post_init__(self):
        _refuse(pre_exponential_factor=self.pre_exponential_factor, activation_energy=self.activation_energy,
                temperature_exponent=self.temperature_exponent)


@dataclass(frozen=True, kw_only=True)
class MassActionReaction:
    """``stoichiometry {species: nu}`` (nu < 0 consumed); rate constants in ``(mol/m^3)^(1-n)/s`` for a volume
    reaction (``(mol/m^3)^(1-n) m/s`` on a surface), n the sum of that direction's orders, each a number or an
    ``ArrheniusRateConstant``. ``forward_orders``/``reverse_orders`` ``{species: order}`` may name any species of
    the system, including one with nu = 0 (a catalyst) or nu > 0; the default is |nu| of the net reactants
    (forward) or products (reverse), which an elementary reaction with a species on both sides must not rely
    on. ``reaction_enthalpy`` (J/mol of reaction extent, negative exothermic) gives the one-way heat source."""
    stoichiometry: Mapping
    forward_rate_constant: object
    reverse_rate_constant: object = None
    forward_orders: Mapping | None = None
    reverse_orders: Mapping | None = None
    reaction_enthalpy: float | None = None

    def __post_init__(self):
        _refuse(stoichiometry=self.stoichiometry, forward_rate_constant=self.forward_rate_constant,
                reverse_rate_constant=self.reverse_rate_constant, forward_orders=self.forward_orders,
                reverse_orders=self.reverse_orders, reaction_enthalpy=self.reaction_enthalpy)


@dataclass(frozen=True, kw_only=True)
class MassTransfer:
    """The diffusive inward flux ``k_m (c_b - c)``: ``mass_transfer_coefficient`` (m/s), ``bulk_concentration``."""
    mass_transfer_coefficient: float
    bulk_concentration: float

    def __post_init__(self):
        _refuse(mass_transfer_coefficient=self.mass_transfer_coefficient, bulk_concentration=self.bulk_concentration)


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

def _real(value, name, positive=False, nonnegative=False):
    if isinstance(value, (bool, np.bool_)) or not np.isscalar(value) and np.ndim(value) != 0:
        raise ValueError(f"{name} must be a real number")
    v = float(value)
    if not np.isfinite(v):
        raise ValueError(f"{name} must be finite")
    if positive and v <= 0:
        raise ValueError(f"{name} must be positive")
    if nonnegative and v < 0:
        raise ValueError(f"{name} must be nonnegative")
    return v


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


def _orders(given, default, names, label):
    if given is None:
        for name, a in default.items():
            # the default orders are |nu|: the rule for a given order holds for them too (independent review)
            if a != int(a) and a < 1:
                raise ValueError(f"{label}: the default order of {name!r} is |nu| = {a:g}; a non-integer order must "
                                 "be at least 1 in stage 1 (the rate's derivative is unbounded at c = 0); give the "
                                 "orders explicitly")
        return dict(default)
    if not isinstance(given, Mapping):
        raise ValueError(f"{label} must be a mapping {{species: order}}")
    out = {}
    for name, order in given.items():
        if name not in names:
            raise ValueError(f"{label} names {name!r}, which is not a species of the system")
        a = _real(order, f"{label}[{name!r}]", nonnegative=True)
        if a != int(a) and a < 1:
            raise ValueError(f"{label}[{name!r}] = {a}: a non-integer order must be at least 1 in stage 1")
        if a > 0:
            out[name] = a
    return out


class _Reaction:
    """A checked mass-action reaction: index arrays and orders over the system's species."""

    def __init__(self, reaction, names, temperature_given, where):
        if not isinstance(reaction, MassActionReaction):
            raise TypeError(f"{where}: reactions must be MassActionReaction records")
        _refuse(forward_rate_constant=reaction.forward_rate_constant,
                    reverse_rate_constant=reaction.reverse_rate_constant,
                    reaction_enthalpy=reaction.reaction_enthalpy)
        if not isinstance(reaction.stoichiometry, Mapping) or not reaction.stoichiometry:
            raise ValueError(f"{where}: stoichiometry must be a nonempty mapping {{species: nu}}")
        self.nu = np.zeros(len(names))
        for name, nu in reaction.stoichiometry.items():
            if name not in names:
                raise ValueError(f"{where}: stoichiometry names {name!r}, which is not a species of the system")
            self.nu[names.index(name)] = _real(nu, f"{where}: nu[{name!r}]")
        if not np.any(self.nu):
            raise ValueError(f"{where}: every stoichiometric coefficient is zero")
        reactants = {n: -v for n, v in reaction.stoichiometry.items() if v < 0}
        products = {n: v for n, v in reaction.stoichiometry.items() if v > 0}
        fwd = _orders(reaction.forward_orders, reactants, names, f"{where}: forward_orders")
        self.forward = self._constant(reaction.forward_rate_constant, temperature_given, f"{where}: forward_rate_constant")
        self.a = np.zeros(len(names))
        for n, o in fwd.items():
            self.a[names.index(n)] = o
        self.reverse = None
        self.b = np.zeros(len(names))
        if reaction.reverse_rate_constant is not None:
            rev = _orders(reaction.reverse_orders, products, names, f"{where}: reverse_orders")
            self.reverse = self._constant(reaction.reverse_rate_constant, temperature_given,
                                          f"{where}: reverse_rate_constant")
            for n, o in rev.items():
                self.b[names.index(n)] = o
        elif reaction.reverse_orders is not None:
            raise ValueError(f"{where}: reverse_orders without a reverse_rate_constant")
        self.enthalpy = None if reaction.reaction_enthalpy is None else _real(reaction.reaction_enthalpy,
                                                                             f"{where}: reaction_enthalpy")

    @staticmethod
    def _constant(value, temperature_given, label):
        if isinstance(value, ArrheniusRateConstant):
            _refuse(pre_exponential_factor=value.pre_exponential_factor,
                        activation_energy=value.activation_energy,
                        temperature_exponent=value.temperature_exponent)
            if not temperature_given:
                raise ValueError(f"{label}: an Arrhenius rate constant needs a temperature")
            return (_real(value.pre_exponential_factor, f"{label}.pre_exponential_factor", positive=True),
                    _real(value.activation_energy, f"{label}.activation_energy", nonnegative=True),
                    _real(value.temperature_exponent, f"{label}.temperature_exponent"))
        return (_real(value, label, positive=True), 0.0, 0.0)


def _rate_constant(constant, temperature):
    a, e, beta = constant
    if e == 0.0 and beta == 0.0:
        return a if temperature is None else np.full(np.shape(temperature), a)
    return a * temperature ** beta * np.exp(-e / (MOLAR_GAS_CONSTANT * temperature))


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


def _power(c, a):
    """``c^a`` and its derivative, continued oddly below zero: ``c |c|^(a-1)`` (odd integer orders give ``c^a``).

    The sign is kept, so a negative concentration is not consumed further: with ``c^2``, 2A -> 0 from c = -0.1 in a
    closed box fell to -0.125 at t = 1 instead of -0.0833 (independent review, 2026-12-23). The 8-cell bar's excess
    amount (0.050 against 0.028 converged) is the mesh's, not the continuation's: it is 0.0511 with it."""
    if a == 0:
        return np.ones_like(c), np.zeros_like(c)
    if a == int(a) and int(a) % 2 == 1:
        a = int(a)
        return c ** a, a * c ** (a - 1)
    m = np.abs(c) ** (a - 1)
    return c * m, a * m


def _rates(reactions, c, temperature):
    """``(r (J, ...), dr/dc (J, S, ...))`` at states ``c (S, ...)``."""
    S = c.shape[0]
    r = np.zeros((len(reactions),) + c.shape[1:])
    dr = np.zeros((len(reactions), S) + c.shape[1:])
    for j, rx in enumerate(reactions):
        for orders, constant, sign in ((rx.a, rx.forward, 1.0), (rx.b, rx.reverse, -1.0)):
            if constant is None:
                continue
            k = _rate_constant(constant, temperature)
            values, derivs = zip(*(_power(c[i], orders[i]) for i in range(S)))
            prod = np.prod(np.stack(values), axis=0)
            r[j] += sign * k * prod
            for i in range(S):
                if orders[i]:
                    others = np.prod(np.stack([values[m] for m in range(S) if m != i]), axis=0) if S > 1 else 1.0
                    dr[j, i] += sign * k * derivs[i] * others
    return r, dr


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
        """The time-derivative matrix: consistent mass, plus the SUPG mass when stabilized."""
        S, N, T = self.S, self.N, self.T
        blocks = np.zeros((T, S, 3, S, 3))
        for i in range(S):
            blocks[:, i, :, i, :] = self.mass
            if self.supg and tau is not None:
                blocks[:, i, :, i, :] += self.supg_mass(tau, time)[i]
        return sp.csr_matrix((blocks.reshape(T, 3 * S, 3 * S).ravel(), (self.rows, self.cols)), shape=(S * N, S * N))


# ---- Newton ----------------------------------------------------------------------------------------------

def _species_scales(problem, J, c, G0):
    """Each species' own residual scale, max over its free rows of ``|J| |c| + |G(0)|`` (fixed per iteration),
    so that the stopping test does not depend on the concentration unit or on the other species."""
    scale = abs(J) @ np.abs(c) + np.abs(G0)
    S, N, free = problem.S, problem.N, problem.free
    out = []
    for i in range(S):
        rows = free[(free >= i * N) & (free < (i + 1) * N)]
        s = float(scale[rows].max()) if rows.size else 1.0
        out.append((rows, s if s > 0 else 1.0))
    return out


def _relative(scales, G):
    """The stopping measure: max over species of max over its free rows of ``|G| / scale``; inf when any of them is
    not finite (Python's max skips a NaN that follows a number, so a NaN species would count as converged)."""
    values = [float(np.abs(G[rows]).max()) / s for rows, s in scales if rows.size]
    if not all(np.isfinite(v) for v in values):
        return float("inf")
    return max(values, default=0.0)


def _merit(scales, G):
    """The line search's measure: the root mean square of the species-scaled residual."""
    parts = [(G[rows] / s) for rows, s in scales if rows.size]
    v = np.concatenate(parts) if parts else np.zeros(1)
    return float(np.sqrt(np.mean(v * v)))


class _Unbalanced:
    """Whether a steady state that meets the scaled residual also balances. Call it with ``(c, G, J)``: False asks for another
    Newton step. ``best`` is the state with the smallest imbalance; it ends the iteration where ``BALANCE_PATIENCE`` steps in a
    row have not halved that: far from the solution the first steps gain less than a half."""

    def __init__(self, problem, stage):
        self.problem, self.stage, self.best, self.least = problem, stage, None, np.inf
        self.reference, self.stalls = np.inf, 0         # the imbalance the next halving is measured from, and the steps since
        self.balance = self.noise = None               # of ``best``: its balance table, and ``rounding``

    def rounding(self, c, J):
        """Per species, an epsilon of the rows' terms, summed: what rounding does to the sum of the rows, for concentrations up to those of the
        data: a level that nothing fixes drifts to any size, and its rounding would hide the defect."""
        problem = self.problem
        given = [np.abs(v).max() for (_, _), (_, v) in problem.dirichlet.items()]
        given += [abs(cb) for (_, _), (_, cb) in problem.transfer.items()]
        size = np.minimum(np.abs(c), max(given, default=0.0))
        terms = np.asarray(abs(J) @ size).reshape(problem.S, problem.N)
        return np.finfo(float).eps * terms.sum(axis=1)

    def __call__(self, c, G, J):
        problem = self.problem
        left = np.zeros(problem.S * problem.N)
        left[problem.free] = np.abs(G[problem.free])
        left = left.reshape(problem.S, problem.N).sum(axis=1)
        F, _, parts = problem.residual(c, 0.0, self.stage.tau, want_jacobian=False, parts=True)
        balance, noise = _balance(problem, F, [parts], [1.0], np.zeros(problem.S)), self.rounding(c, J)
        flows = _throughput(balance, problem.names)
        excess = np.where(left > 4 * noise, left / np.maximum(flows, np.finfo(float).tiny), 0.0)
        worst = float(excess.max(initial=0.0))
        if worst <= 0.5 * self.reference:
            self.reference, self.stalls = worst, 0
        else:
            self.stalls += 1
        if worst < self.least:
            self.best, self.least, self.balance, self.noise = c, worst, balance, noise
        return worst <= STEADY_UNBALANCED or self.stalls >= BALANCE_PATIENCE

    def left(self):
        """A further step left the tolerance of the residual again: True ends the iteration at ``best``."""
        self.stalls += 1
        return self.stalls >= BALANCE_PATIENCE


def _throughput(balance, names):
    """Per species, the largest of its production, source and diffusive (prescribed) inflows; not the advective terms: a
    level that nothing fixes makes them as large as the drifted level, so they would hide the defect."""
    return np.array([max([abs(v) for v in (*balance[n]["diffusive_inflow"].values(), balance[n]["production"],
                                           balance[n]["source"])], default=0.0) for n in names])


def _newton(problem, stage, c0, what, balanced=None, least=0):
    """Solve ``stage(c, jac) -> (G, J)`` on the free dofs; ``stage`` refreshes tau from its argument. ``balanced(c, G, J)``,
    when given, is asked where the residual is met and may ask for more steps (``_Unbalanced``). ``least``: iterations to take even
    where the start meets the residual, unless they no longer lower it."""
    c = c0.copy()
    c[problem.fixed] = problem.fixed_values[problem.fixed]
    free = problem.free
    history = []
    zero = np.zeros_like(c)
    zero[problem.fixed] = problem.fixed_values[problem.fixed]
    # with tau fixed (a transient stage, or no SUPG) G(0) does not change within the solve, and an accepted
    # full-step trial evaluated with its Jacobian is exactly the next iteration's evaluation
    steady_tau = stage.fixed_tau or not problem.supg
    G0 = pending = None
    for iteration in range(NEWTON_MAX_ITERATIONS + 1):
        G, J = pending if pending is not None else stage(c, True)
        pending = None
        if G0 is None or not steady_tau:
            G0, _ = stage(zero, False, frozen=True)
        scales = _species_scales(problem, J, c, G0)
        rel = _relative(scales, G)
        history.append(rel)
        if not np.isfinite(rel):
            raise SpeciesTransportConvergenceError(f"{what}: the residual is not finite (a NaN or inf in a source, a "
                                                   "flux, a rate or the state)", history)
        if rel <= NEWTON_TOLERANCE and iteration >= least:
            if balanced is None:
                return c, iteration, rel, J
            if balanced(c, G, J) or iteration == NEWTON_MAX_ITERATIONS:
                return balanced.best, iteration, rel, J
        elif balanced is not None and balanced.best is not None and balanced.left():
            return balanced.best, iteration, rel, J
        if iteration == NEWTON_MAX_ITERATIONS:
            if balanced is not None and balanced.best is not None:
                return balanced.best, iteration, rel, J
            break
        Jff = J[free][:, free].tocsc()
        try:
            delta = problem.factor(Jff).solve(-G[free])
        except RuntimeError as error:
            raise SpeciesTransportConvergenceError(f"{what}: singular Jacobian ({error})", history) from None
        merit = _merit(scales, G)
        step = 1.0
        for _ in range(LINE_SEARCH_HALVINGS):
            trial = c.copy()
            trial[free] += step * delta
            G2, J2 = stage(trial, steady_tau and step == 1.0, frozen=True)
            if _merit(scales, G2) <= (1 - 1e-4 * step) * merit:      # Armijo on the scaled residual
                c = trial
                pending = (G2, J2) if J2 is not None else None
                break
            step *= 0.5
        else:
            if balanced is not None and balanced.best is not None:        # already met: at its rounding
                return balanced.best, iteration, rel, J
            if rel <= NEWTON_TOLERANCE:
                return c, iteration, rel, J
            raise SpeciesTransportConvergenceError(f"{what}: the line search found no decrease", history)
    raise SpeciesTransportConvergenceError(f"{what}: Newton did not reach {NEWTON_TOLERANCE:g} in "
                                           f"{NEWTON_MAX_ITERATIONS} iterations", history)


class _Stage:
    """``G(c) = M (c - ref) + beta F(c, t) + extra``, with tau from the latest Jacobian-requesting call."""

    def __init__(self, problem, time, beta=None, reference=None, extra=None, tau=None):
        self.p, self.time, self.beta, self.ref, self.extra = problem, time, beta, reference, extra
        self.fixed_tau = tau is not None
        self.tau = tau
        self.M = None

    def __call__(self, c, jac, frozen=False):
        p = self.p
        if p.supg and not self.fixed_tau and (not frozen or self.tau is None):
            self.tau, self.pe = p.supg_tau(c, self.time)
            self.M = None
        F, J = p.residual(c, self.time, self.tau, want_jacobian=jac)
        if self.beta is None:
            return F, J
        if self.M is None:
            self.M = p.mass_matrix(self.tau, self.time)
        G = self.M @ (c - self.ref) + self.beta * F + (0.0 if self.extra is None else self.extra)
        return G, (self.M + self.beta * J if jac else None)


# ---- balances --------------------------------------------------------------------------------------------

def _integral(problem, c):
    """``int c_i dA`` per species."""
    C = c.reshape(problem.S, problem.N)
    return _einsum("t,sta->s", problem.geo.area / 3.0, C[:, problem.geo.triangles])


def _balance(problem, residual, parts_list, weights, accumulation):
    """Species (and element) balance tables from all-dof residuals and per-stage integrals."""
    S, N = problem.S, problem.N
    owner = problem.owner
    combined = {k: sum(w * parts[k] for w, parts in zip(weights, parts_list))
                for k in ("production", "source", "assembled_advection", "divergence_term")}
    tables = {}
    for i, name in enumerate(problem.names):
        diffusive = {}
        for dof, tag in owner.items():
            if dof // N == i:
                # at a prescribed dof the residual row is the consistent inward diffusive flow
                for name_, share in problem.shares.get(dof, {tag: 1.0}).items():
                    diffusive[name_] = diffusive.get(name_, 0.0) + share * float(residual[dof])
        for w, parts in zip(weights, parts_list):
            for (kind, k, tag), value in parts["boundary"].items():
                if k == i:
                    diffusive[tag] = diffusive.get(tag, 0.0) + w * value
        advective = {tag: sum(w * float(parts["advective_inflow"][tag][i]) for w, parts in zip(weights, parts_list))
                     for tag in problem.tags()}
        # the registered closure, formed from the reported terms (advection as assembled, amendment 1)
        closure = (sum(diffusive.values()) - float(combined["assembled_advection"][i]) + float(combined["production"][i])
                   + float(combined["source"][i]) - float(accumulation[i]))
        boundary_form = sum(advective.values()) + float(combined["divergence_term"][i])
        tables[name] = {"diffusive_inflow": diffusive, "advective_inflow": advective,
                        "divergence_term": float(combined["divergence_term"][i]),
                        "assembled_advection": float(combined["assembled_advection"][i]),
                        "production": float(combined["production"][i]), "source": float(combined["source"][i]),
                        "accumulation": float(accumulation[i]), "closure": closure,
                        "integration_by_parts_defect": boundary_form + float(combined["assembled_advection"][i])}
    if problem.element_names:
        for e, element in enumerate(problem.element_names):
            row = problem.composition[:, e]
            table = {}
            for key in ("divergence_term", "assembled_advection", "production", "source", "accumulation", "closure",
                        "integration_by_parts_defect"):
                table[key] = float(sum(row[i] * tables[n][key] for i, n in enumerate(problem.names)))
            for key in ("diffusive_inflow", "advective_inflow"):
                tags = set().union(*(tables[n][key] for n in problem.names))
                table[key] = {t: float(sum(row[i] * tables[n][key].get(t, 0.0) for i, n in enumerate(problem.names)))
                              for t in tags}
            tables[f"element {element}"] = table
    return tables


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


def _initial(problem, given, what):
    c = np.zeros(problem.S * problem.N)
    if given is None:
        return c
    _refuse(initial_concentration=given)
    if not isinstance(given, Mapping):
        raise ValueError(f"{what} must be a mapping {{species: value or (N,) array}}")
    for name, v in problem.species_map(given, what).items():
        i = problem.names.index(name)
        a = np.asarray(v(problem.mesh.nodes) if callable(v) else v, dtype=float)
        a = np.full(problem.N, float(a)) if a.shape == () else a
        if a.shape != (problem.N,) or not np.all(np.isfinite(a)):
            raise ValueError(f"{what}[{name!r}] must be a number, an (N,) array or a callback of the nodes")
        c[i * problem.N:(i + 1) * problem.N] = a
    return c


def undetermined_levels(names, reactions, anchored):
    """What fixes nothing in a steady problem: ``[(kind, {species: weight}), ...]``, empty when every level is set.

    ``reactions`` is a sequence of ``(stoichiometry {species: nu}, reversible)`` or ``(stoichiometry, reversible,
    forward_orders, reverse_orders)`` (volume and surface reactions alike; orders ``{species: order}``, ``None`` for
    the default |nu| of the reactants or products); ``anchored`` the species that a boundary holds: a prescribed
    concentration or a mass transfer with k_m > 0. An advective outflow does not count: with zero diffusive flux on every edge without a condition, a
    constant solves the homogeneous problem at any velocity, because the entering fluid brings the unknown level
    with it (independent re-check, 2026-12-23). Two cases are found:

    - ``"no sink"``: a species that is not anchored and that no reaction consumes at a rate that depends on it
      (nu < 0 with a forward order > 0 in it, or nu > 0 in a reversible reaction with a reverse order > 0 in it).
      Whatever enters it or is produced has nowhere to go: no steady state exists, and a solve drifts to an
      arbitrary level. A consumption of order 0 in the species proceeds at a fixed rate whatever its level, so it
      does not hold one: balanced against a source, every level is a root (independent review, 2026-12-23).
    - ``"conserved"``: a combination sum w_i c_i of species that are not anchored, with sum_i w_i nu_ij = 0 for
      every reaction j. Reactions do not change it and no boundary sets it, so its level is free (closed A <=> B
      is ``{A: 1, B: 1}``)."""
    out = []
    free = [n for n in names if n not in anchored]
    reactions = [tuple(r) + (None, None) if len(r) == 2 else tuple(r) for r in reactions]

    def order(orders, nu, n, side):
        if orders is None:                                   # the default: |nu| of the reactants (or products)
            return abs(nu.get(n, 0)) if side * nu.get(n, 0) > 0 else 0
        return orders.get(n, 0)
    for n in free:
        consumed = any((nu.get(n, 0) < 0 and order(fwd, nu, n, -1) > 0)
                       or (nu.get(n, 0) > 0 and reversible and order(rev, nu, n, 1) > 0)
                       for nu, reversible, fwd, rev in reactions)
        if not consumed:
            out.append(("no sink", {n: 1.0}))
    sinkless = {n for _, combo in out for n in combo}
    rest = [n for n in free if n not in sinkless]
    if rest:
        M = np.array([[float(r[0].get(n, 0)) for n in rest] for r in reactions]).reshape(len(reactions), len(rest))
        _, sv, vt = np.linalg.svd(M) if M.size else (None, np.zeros(0), np.eye(len(rest)))
        rank = int(np.sum(sv > 1e-12 * max(1.0, float(sv.max(initial=0.0)))))
        for w in vt[rank:]:
            w = np.round(w / w[np.argmax(np.abs(w))], 12)
            w = -w if w[np.flatnonzero(w)[0]] < 0 else w
            out.append(("conserved", {n: float(v) for n, v in zip(rest, w) if abs(v) > 1e-12}))
    return out


def level_text(found):
    """One sentence per entry of ``undetermined_levels``."""
    lines = []
    for kind, combo in found:
        if kind == "no sink":
            (n,), = [tuple(combo)]
            lines.append(f"species {n!r} has no sink: no prescribed concentration, no mass transfer with k_m > 0 and no "
                         "reaction that consumes it at a rate of order > 0 in it (a consumption of order 0 does not "
                         "hold a level), so a steady state does not exist or its level is not determined")
        else:
            text = ""
            for k, (n, v) in enumerate(combo.items()):
                coef = "" if abs(v) == 1 else f"{abs(v):g} "
                text += (("-" if v < 0 else "") if k == 0 else (" - " if v < 0 else " + ")) + coef + n
            lines.append(f"the combination {text} is conserved by every reaction and no boundary holds it (no "
                         "prescribed concentration or mass transfer with k_m > 0 for its species), so its "
                         "steady level is not determined")
    return "; ".join(lines)


def _steady_anchored(problem):
    """The species a boundary holds in a steady solve (``undetermined_levels``): a prescribed concentration or a mass
    transfer with k_m > 0; an outflow does not."""
    anchored = {problem.names[i] for (i, _tag) in problem.dirichlet}
    anchored |= {problem.names[i] for (i, _tag), (k_m, _cb) in problem.transfer.items() if k_m > 0}
    return anchored


def _steady_reactions(problem):
    rxs = list(problem.reactions) + [r for rs in problem.surface.values() for r in rs]
    def orders(a):
        return {n: float(o) for n, o in zip(problem.names, a) if o}
    return [({n: float(v) for n, v in zip(problem.names, r.nu) if v}, r.reverse is not None, orders(r.a), orders(r.b))
            for r in rxs]


def _steady_start(problem):
    """Newton's start for a steady solve: each species at the mean of its prescribed values, else of its bulk
    values (mass transfer), else, for a species that only fluxes reach, at the diffusion level q l / D (q the
    largest constant inward flux, l the square root of the domain area, D its largest diffusivity), else 0.

    A species held by fluxes alone has a singular linear operator at c = 0 when its consumption is of order 2 or
    more (2A -> 0 fed by a flux: the Jacobian's reaction part vanishes there), so it starts above 0 (independent
    review, 2026-12-23). So does a species fed by a constant source or by the volume reactions (A -> B, 2B -> 0;
    2A -> 0 with a source s): it starts at its well-mixed level, the positive root x of R_i + s_i = 0 with c_i = x
    and the other species at their start values (at the mean temperature), when the supply at c_i = 0 is positive
    and the consumption overtakes it; from c = 0 the line search found no decrease (second review)."""
    c = np.zeros(problem.S * problem.N)
    length = float(np.sqrt(np.sum(problem.geo.area)))
    pending = []
    for i in range(problem.S):
        values = [v for (k, _), (_, v) in problem.dirichlet.items() if k == i]
        bulk = [cb for (k, _), (_, cb) in problem.transfer.items() if k == i]
        if values:
            c[i * problem.N:(i + 1) * problem.N] = float(np.mean(np.concatenate(values)))
        elif bulk:
            c[i * problem.N:(i + 1) * problem.N] = float(np.mean(bulk))
        else:
            fluxes = [abs(v) for (k, _), v in problem.flux.items() if k == i and not callable(v)]
            d = float(np.max(np.abs(problem.tensor[i])))
            if fluxes and max(fluxes) > 0 and d > 0:
                c[i * problem.N:(i + 1) * problem.N] = max(fluxes) * length / d
            else:
                pending.append(i)
    for _sweep in range(2):                       # a second sweep lets a species fed by another pending one start
        for i in pending:
            level = _mixed_level(problem, c.reshape(problem.S, problem.N)[:, 0].copy(), i)
            if level is not None:
                c[i * problem.N:(i + 1) * problem.N] = level
    return c


def _mixed_level(problem, state, i):
    """The positive root of ``R_i(state with c_i = x) + s_i = 0`` (a callback source by its mean at the element
    midpoints at t = 0), found by bracketing in decades and bisecting in log x; ``None`` when the supply at x -> 0
    is not positive or no root is bracketed."""
    source = problem.source.get(i, 0.0)
    if callable(source):
        values = np.asarray(source(problem.geo.midpoints, 0.0), dtype=float)
        source = float(np.mean(values)) if np.all(np.isfinite(values)) else 0.0
    if not problem.reactions and source <= 0:
        return None
    temp = None if problem.temp_nodes is None else np.array([float(np.mean(problem.temp_nodes))])
    nu = np.stack([rx.nu for rx in problem.reactions]) if problem.reactions else np.zeros((0, problem.S))

    def net(x):
        y = state.copy()
        y[i] = x
        r = _rates(problem.reactions, y[:, None], temp)[0][:, 0] if problem.reactions else np.zeros(0)
        return float(nu[:, i] @ r) + source
    if not net(0.0) > 0:
        return None
    lo, hi = 0.0, 1.0
    for _ in range(80):                            # bracket in decades from 1 mol/m^3
        if net(hi) < 0:
            break
        lo, hi = hi, hi * 10.0
    else:
        return None
    while lo == 0.0:
        low = hi / 10.0
        if net(low) > 0 or low < 1e-300:
            lo = low
        else:
            hi = low
    for _ in range(100):
        mid = np.sqrt(lo * hi)
        lo, hi = (mid, hi) if net(mid) > 0 else (lo, mid)
        if hi <= lo * (1 + 1e-12):
            break
    return float(np.sqrt(lo * hi))


def _negativity(problem, c):
    """The largest ``-min c_i / max |c_i|`` over the species (0 when none is below zero): how far a state's most
    negative species lies below zero against its own size."""
    C = c.reshape(problem.S, problem.N)
    top = np.abs(C).max(axis=1)
    return float(max((-C[i].min() / top[i] for i in range(problem.S) if top[i] > 0 and C[i].min() < 0), default=0.0))


class _BatchLimit(Exception):
    """``_batch_start`` has used its ``BATCH_EVALUATIONS``."""


def _batch_start(problem, start):
    """The restart of a steady solve whose root is clearly negative: every species uniform at the composition that
    the volume reactions reach in a closed, well-mixed batch from the start state's values (SciPy's BDF at the mean
    temperature; sources, fluxes and transport left out), prescribed nodes held. The batch runs to its steady state:
    from 1e6 s, the horizon doubles until two ends agree to 1e-8 of the largest value (a fixed 1e6 s stopped slow
    chemistry, k = 5e-7 m^3/(mol s), before it converted; review, 2026-12-23), or until ``BATCH_EVALUATIONS`` of the
    rates: near the equilibrium of a fast reversible reaction round-off can hold the integrator's steps (at 2e-5 s with
    rates of 1e5 1/s, for some constants and not for others), and 1e6 s would take days. The composition reached by then is the start. ``None``
    without volume reactions, when the integration fails, or when no steady state is reached by 1e30 s."""
    if not problem.reactions:
        return None
    from scipy.integrate import solve_ivp
    nu = np.stack([rx.nu for rx in problem.reactions])                     # (J, S)
    temp = None if problem.temp_nodes is None else np.array([float(np.mean(problem.temp_nodes))])

    reached = [0, None]                                                     # evaluations, and the last composition

    def rate(_t, y):
        if reached[0] == BATCH_EVALUATIONS:
            raise _BatchLimit
        reached[0] += 1
        reached[1] = y.copy()
        return nu.T @ _rates(problem.reactions, y[:, None], temp)[0][:, 0]

    def jacobian(_t, y):
        return _einsum("js,jk->sk", nu, _rates(problem.reactions, y[:, None], temp)[1][:, :, 0])
    y = start.reshape(problem.S, problem.N).mean(axis=1)
    atol = 1e-12 * float(np.abs(y).max())
    if atol == 0:                                   # nothing is there, and nothing reacts
        return None
    t, horizon = 0.0, 1e6
    while t < 1e30:
        with np.errstate(all="ignore"):
            try:
                batch = solve_ivp(rate, (t, t + horizon), y, method="BDF", jac=jacobian, rtol=1e-6, atol=atol)
            except _BatchLimit:
                return np.repeat(reached[1], problem.N) if np.all(np.isfinite(reached[1])) else None
        if not batch.success or not np.all(np.isfinite(batch.y[:, -1])):
            return None
        end = batch.y[:, -1]
        settled = np.max(np.abs(end - y)) <= 1e-8 * max(float(np.abs(end).max()), atol)
        t, y, horizon = t + horizon, end, 2.0 * horizon
        if settled:
            return np.repeat(y, problem.N)
    return None


def _peclet(problem, c, time):
    _, pe = problem.supg_tau(c, time)
    return pe


# ---- public API ------------------------------------------------------------------------------------------

def solve_species_transport(mesh, *, species, reactions=(), advection_velocity=None, temperature=None,
                            prescribed_concentration=None, inward_species_flux=None, mass_transfer=None,
                            surface_reactions=None, species_source_density=None, initial_concentration=None,
                            time=None, time_stepping="adaptive", relative_tolerance=None,
                            concentration_tolerance=None, stabilization="none", time_step_limit=None,
                            breakpoint_times=None):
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
    """
    _refuse(time=time, relative_tolerance=relative_tolerance, concentration_tolerance=concentration_tolerance,
            time_step_limit=time_step_limit, breakpoint_times=breakpoint_times)
    transient = time is not None
    given_times = np.asarray(time, dtype=float).ravel() if transient else np.zeros(1)
    problem = _Problem(mesh, list(species), list(reactions), advection_velocity, temperature,
                       prescribed_concentration, inward_species_flux, mass_transfer, surface_reactions,
                       species_source_density, stabilization, transient, given_times[np.isfinite(given_times)])
    entering = problem.natural_inflow(0.0 if time is None else float(np.asarray(time, dtype=float).ravel()[0]))
    if entering:
        warnings.warn("advection_velocity enters through "
                      + "; ".join(f"{tag!r} (no prescribed concentration or mass transfer for {', '.join(names)})"
                                  for tag, names in sorted(entering.items()))
                      + ": an inflow boundary needs its inlet value in the advective form; give "
                        "prescribed_concentration, or mass_transfer with k_m = u.n for a Danckwerts inlet, "
                        "or Newton can stall there", InflowWithoutInletValueWarning, stacklevel=2)
    if not transient:
        if initial_concentration is not None:
            raise ValueError("initial_concentration belongs to a transient run (give time)")
        if time_step_limit is not None or breakpoint_times is not None:
            raise ValueError("time_step_limit and breakpoint_times belong to a transient run (give time)")
        found = undetermined_levels(problem.names, _steady_reactions(problem), _steady_anchored(problem))
        if found:
            raise ValueError("steady solve: " + level_text(found) + "; give a prescribed concentration, a mass "
                             "transfer, or solve in time")
        stage = _Stage(problem, 0.0)
        start = _steady_start(problem)
        judged = _Unbalanced(problem, stage)
        c, iterations, rel, _ = _newton(problem, stage, start, "steady solve", judged)
        # a nonlinear steady problem can have roots with negative concentrations (A + B -> 2B, k = 50, inlet A = 1,
        # B = 0.01: B between -0.014 and 0.014, while the physical B rises to 1.007; independent review, 2026-12-23):
        # a clearly negative root is solved again from the batch composition, and the less negative root is kept
        if _negativity(problem, c) > NEGATIVE_CONCENTRATION_TOLERANCE:
            restart = _batch_start(problem, start)
            if restart is not None:
                again = _Stage(problem, 0.0)
                judged2 = _Unbalanced(problem, again)
                try:
                    c2, iterations2, rel2, _ = _newton(problem, again, restart, "steady solve (restart)", judged2)
                except SpeciesTransportConvergenceError:
                    c2 = None
                iterations += 0 if c2 is None else iterations2
                if c2 is not None and _negativity(problem, c2) < _negativity(problem, c):
                    c, rel, judged = c2, rel2, judged2
        balance = judged.balance
        # the largest term of any species; what rounding leaves of a problem at rest or at equilibrium, whose terms are all
        # near 0, is no defect
        scale = float(_throughput(balance, problem.names).max(initial=0.0))
        rounding = 64 * judged.noise
        for name, noise in zip(problem.names, rounding):
            closure = balance[name]["closure"]
            if abs(closure) > max(STEADY_CLOSURE_LIMIT * scale, noise):
                raise SpeciesTransportConvergenceError(
                    f"steady solve: the balance of {name!r} does not close ({closure:.3g} against the largest balance "
                    f"term {scale:.3g}, above {STEADY_CLOSURE_LIMIT:g} of it), although Newton's residual is met: either nothing "
                    "in the problem fixes its level, or the mesh has very flat elements, whose rows hide what is missing; "
                    "give the species a boundary value or a sink, or mesh without such elements", [rel])
        pe = _peclet(problem, c, 0.0) if problem.velocity.kind != "none" else 0.0
        _warn_peclet(problem, pe)
        _warn_negative(problem, [c])
        return _state(problem, c, balance, iterations, rel, pe, 0.0)
    times = np.asarray(time, dtype=float)
    if times.ndim != 1 or times.size < 2 or not np.all(np.isfinite(times)) or np.any(np.diff(times) <= 0):
        raise ValueError("time must be an increasing sequence of at least two finite times (s)")
    if time_stepping not in ("adaptive", "fixed"):
        raise ValueError('time_stepping must be "adaptive" or "fixed"')
    rtol = 1e-6 if relative_tolerance is None else _real(relative_tolerance, "relative_tolerance", positive=True)
    atol = 1e-12 if concentration_tolerance is None else _real(concentration_tolerance, "concentration_tolerance",
                                                               positive=True)
    bound = None if time_step_limit is None else _real(time_step_limit, "time_step_limit", positive=True)
    breaks = np.zeros(0)
    if breakpoint_times is not None:
        breaks = np.asarray(breakpoint_times, dtype=float).ravel()
        if not np.all(np.isfinite(breaks)):
            raise ValueError("breakpoint_times must be finite times (s)")
        breaks = np.unique(breaks[(breaks > times[0]) & (breaks <= times[-1])])
    c = _initial(problem, initial_concentration, "initial_concentration")
    missing = [n for n in problem.names if not (isinstance(initial_concentration, Mapping) and n in initial_concentration)]
    if missing:
        warnings.warn(f"initial_concentration does not give {', '.join(missing)}: "
                      f"{'it starts' if len(missing) == 1 else 'they start'} at 0 mol/m^3", MissingInitialConcentrationWarning,
                      stacklevel=2)
    given = c.copy()
    c[problem.fixed] = problem.fixed_values[problem.fixed]
    states = [_state(problem, c, {}, 0, 0.0, 0.0, float(times[0]))]
    totals = None
    held = least = 0
    estimates = []
    sizes, accepted, rejected, cut = [], 0, 0, 0
    bounds = []
    # the steps count the time from the start of the run: a short run that starts late would be lost in the rounding of t
    origin = float(times[0])
    marks = times - origin
    clock = {float(b - origin): float(b) for b in breaks}         # the breakpoints as given, by the time since the start
    breaks = np.array(list(clock))
    # the time-dependent data are sampled within every candidate step (see _time_data): an adaptive step that does
    # not resolve them is halved while halving resolves them, down to the step floor, where it is accepted and
    # flagged; a fixed run's steps are judged at its end
    probe = problem.time_probe(atol, fixed=time_stepping == "fixed", origin=origin)
    # the times at which the data are evaluated one-sided (1e-9 of the step inside it): the breakpoints, an output
    # time among them included on both sides, and an output time at which the probe finds a datum switching
    breakset = set(clock)
    outputs = {float(m) for m in marks}
    exact = {**{float(m): float(x) for m, x in zip(marks, times)}, **clock}     # those times as the caller wrote them

    def inside_start(t, h):
        # at least the next number: late in time 1e-9 of a step is lost in rounding, and the data would be those of the
        # other side
        return max(origin + (t + 1e-9 * h), float(np.nextafter(exact[t], np.inf)))

    def inside_end(t, h, target):
        return min(origin + (t + h - 1e-9 * h), float(np.nextafter(exact[float(target)], -np.inf)))

    def floor_error(text, history):
        return SpeciesTransportConvergenceError(text + probe.explain(t), history)
    t = 0.0
    h = (times[1] - times[0]) * (1e-6 if time_stepping == "adaptive" else 1.0)
    span = float(marks[-1])
    small = min(1.0, span)                          # with t, what the smallest step is measured by: never above the run
    for start, output in zip(marks[:-1], marks[1:]):
        # an adaptive step is at most time_step_limit, by default MAX_STEP_SHARE of its output interval; a fixed
        # run takes equal steps of at most time_step_limit between consecutive output times and breakpoints (one
        # without time_step_limit)
        limit = (MAX_STEP_SHARE * float(output - start) if time_stepping == "adaptive" else None) if bound is None \
            else bound
        bounds.append(float(output - start) if limit is None else float(limit))
        inside = breaks[(breaks > start) & (breaks < output)]
        for target in [*inside, output]:
            first, pieces = t, 1
            if time_stepping == "fixed" and limit is not None:
                pieces = max(1, int(np.ceil((target - t) / limit * (1 - 1e-12))))
            while target - t > 1e-14 * span:
                if time_stepping == "fixed":
                    taken = int(round((t - first) * pieces / (target - first)))
                    h_step = target - t if taken >= pieces - 1 else (target - first) / pieces
                else:
                    h_step = min(h, target - t, limit)
                # at a breakpoint the step's data are evaluated 1e-9 of the step inside it (inside_start, inside_end)
                reaches = h_step >= target - t
                ends = (inside_start(t, h_step) if t in breakset else None,
                        inside_end(t, h_step, target) if reaches and float(target) in breakset else None)
                if probe.active:
                    stages = t + _STAGE_SHARES * h_step
                    stages[0] = stages[0] if ends[0] is None else ends[0] - origin
                    stages[2] = stages[2] if ends[1] is None else ends[1] - origin
                    worst = probe.judge(t, h_step, stages, _STAGE_WEIGHTS)
                    # a datum that switches exactly at an output time: judged again with the stage there 1e-9 of the
                    # step inside it; if that resolves it, the output time is a breakpoint from then on
                    start_side = t in outputs and ends[0] is None
                    end_side = reaches and float(target) in outputs and ends[1] is None
                    if worst is not None and time_stepping == "adaptive" and (start_side or end_side):
                        sided = (inside_start(t, h_step) if start_side else ends[0],
                                 inside_end(t, h_step, target) if end_side else ends[1])
                        inner = stages.copy()
                        inner[0] = sided[0] - origin if start_side else inner[0]
                        inner[2] = sided[1] - origin if end_side else inner[2]
                        if probe.judge(t, h_step, inner, _STAGE_WEIGHTS) is None:
                            breakset.update(([t] if start_side else []) + ([float(target)] if end_side else []))
                            ends = sided
                            worst = None
                    if worst is not None:
                        if time_stepping == "adaptive" and h_step / 2 >= 1e-14 * max(target, small):
                            rejected += 1
                            cut += 1
                            probe.cut(worst, t, (start, output))
                            h = h_step / 2
                            continue
                        probe.flag(worst, t)
                try:
                    c_new, info = _tr_bdf2(problem, c, origin + t, h_step, *ends, least=least)
                except SpeciesTransportConvergenceError as error:
                    if time_stepping == "fixed":
                        raise
                    rejected += 1
                    h = h_step / 2
                    if h < 1e-14 * max(target, small):
                        if probe.explain(t):
                            raise floor_error(str(error), error.history) from error
                        raise
                    continue
                if time_stepping == "adaptive":
                    err = _error_norm(problem, info["estimate"], c, c_new, rtol, atol)
                    if not np.isfinite(err):
                        raise SpeciesTransportConvergenceError(f"the step from t = {origin + t:g} s has a non-finite error "
                                                               "estimate", [err])
                    factor = min(5.0, max(0.2, 0.9 * (err if err > 0 else 1e-300) ** (-1.0 / 3.0)))
                    if err > 1.0:
                        rejected += 1
                        h = h_step * factor
                        if h < 1e-14 * max(target, small):
                            raise floor_error(f"the step size fell below its floor at t = {origin + t:.9g} s", [err])
                        continue
                    # a step whose change is below Newton's tolerance beside a large concentration elsewhere is returned
                    # unsolved, while its estimate, judged at the small concentrations, still grows with it: the steps then
                    # stay at that size for good
                    unsolved = info["iterations"] == 0 and err > 0 and target - t > HELD_SHARE * h_step
                    held = held + 1 if unsolved else 0
                    least = max(least, int(held >= HELD_STEPS))
                    clipped = h_step < h
                    h = max(h, h_step * factor) if clipped else h_step * factor
                accepted += 1
                sizes.append(h_step)
                estimates.append(_largest_by_species(problem, info["estimate"]))
                if probe.active:
                    probe.step_accepted(t, h_step)
                t = float(target) if h_step >= target - t else t + h_step
                c = c_new
                totals = info["balance"] if totals is None else _add_balance(totals, info["balance"])
                last = info
        now = float(times[len(states)])
        pe = _peclet(problem, c, now) if problem.velocity.kind != "none" else 0.0
        states.append(_state(problem, c, last["balance"], last["iterations"], last["relative"], pe, now))
    _warn_peclet(problem, max(s.maximum_cell_peclet_number for s in states))
    _warn_negative(problem, [np.concatenate([s.concentration[n] for n in problem.names]) for s in states])
    probe.warn(time_stepping == "fixed", stacklevel=2)
    return TransientSpeciesTransportResult(time=times.copy(), states=tuple(states), step_sizes=np.array(sizes),
                                           accepted_steps=accepted, rejected_steps=rejected, probe_cut_steps=cut,
                                           time_step_limit=np.array(bounds),
                                           step_error_estimates=np.array(estimates).reshape(-1, problem.S),
                                           balance=MappingProxyType(_run_balance(problem, totals or {}, given, c)))


def _run_balance(problem, totals, given, last):
    """The run's balance from the sum of its steps. The steps start from the prescribed values; where those differ from
    the given initial state, the prescribed nodes take up ``int (c - given) dA`` in the first instant, which no step
    counts: it is ``first_instant_inflow``, part of ``diffusive_inflow``. ``accumulation`` is the content of the last state
    minus that of the given one, not the sum of the steps, so that ``closure`` compares two separate counts."""
    share = np.bincount(problem.geo.triangles.ravel(), np.repeat(problem.geo.area / 3.0, 3), problem.N)
    names = {**{n: {n: 1.0} for n in problem.names},
             **{f"element {e}": {n: float(problem.composition[i, k]) for i, n in enumerate(problem.names)}
                for k, e in enumerate(problem.element_names or ())}}
    first = {n: {} for n in problem.names}
    for dof, owner in problem.owner.items():
        i, node = divmod(dof, problem.N)
        taken = first[problem.names[i]]
        for tag, part in problem.shares.get(dof, {owner: 1.0}).items():
            taken[tag] = taken.get(tag, 0.0) + part * float(share[node] * (problem.fixed_values[dof] - given[dof]))
    change = dict(zip(problem.names, _integral(problem, last) - _integral(problem, given)))
    out = {}
    for key, table in totals.items():
        table, parts = dict(table), names[key]
        tags = [tag for tag in table["diffusive_inflow"] if any(tag in first[n] for n in parts)]
        instant = {tag: sum(v * first[n].get(tag, 0.0) for n, v in parts.items()) for tag in tags}
        table["diffusive_inflow"] = {tag: value + instant.get(tag, 0.0) for tag, value in table["diffusive_inflow"].items()}
        table["first_instant_inflow"] = instant
        table["accumulation"] = float(sum(v * change[n] for n, v in parts.items()))
        table["closure"] = (sum(table["diffusive_inflow"].values()) - table["assembled_advection"] + table["production"]
                            + table["source"] - table["accumulation"])
        out[key] = table
    return out


def _add_balance(a, b):
    out = {}
    for key in a:
        out[key] = {}
        for term, value in a[key].items():
            if isinstance(value, dict):
                tags = set(value) | set(b[key][term])
                out[key][term] = {t: value.get(t, 0.0) + b[key][term].get(t, 0.0) for t in tags}
            else:
                out[key][term] = value + b[key][term]
    return out


def _error_norm(problem, estimate, c0, c1, rtol, atol):
    free = problem.free
    weight = atol + rtol * np.maximum(np.abs(c0[free]), np.abs(c1[free]))
    return float(np.sqrt(np.mean((estimate / weight) ** 2))) if free.size else 0.0


def _largest_by_species(problem, free_values):
    """(S,) the largest size of ``free_values`` (one per free unknown) over each species' nodes."""
    values = np.zeros(problem.S * problem.N)
    values[problem.free] = np.abs(free_values)
    return values.reshape(problem.S, problem.N).max(axis=1)


def _tr_bdf2(problem, c_n, t, h, start_time=None, end_time=None, least=0):
    """One TR-BDF2 step; returns the new state and the estimate, balance and Newton data. ``start_time`` and
    ``end_time`` replace ``t`` and ``t + h`` where the data are evaluated at the step's ends (a step at a breakpoint
    evaluates its data just inside the step, the one-sided limit of a load switched there)."""
    t0 = t if start_time is None else start_time
    t1 = t + h if end_time is None else end_time
    beta = GAMMA * h / 2
    # SUPG's weight (tau and the weighting velocity) is evaluated from the step's start state with the velocity at
    # the middle of the step, and held for both stages and the mass matrix: the stage equations then combine into
    # the step's balance exactly, and the weight's change from step to step is centred, so a velocity that varies
    # in time keeps order 2 (at the step's start it fell to order 1 for u = 0.6 + 0.5 sin 6t; second review)
    tau = problem.frozen_supg(c_n, t + 0.5 * h) if problem.supg else None
    # stage 1 (trapezoidal to t + gamma h): M (c - c_n) + beta (F(c) + F(c_n)) = 0
    F_n, _, p_n = problem.residual(c_n, t0, tau, want_jacobian=False, parts=True)
    s1 = _Stage(problem, t + GAMMA * h, beta, c_n, extra=beta * F_n, tau=tau)
    c_g, it1, rel1, _ = _newton(problem, s1, c_n, f"TR stage at t = {t:g} s", least=least)
    # stage 2 (BDF2 to t + h): M (c - a1 c_g + a0 c_n) + beta F(c) = 0
    ref = _A1 * c_g - _A0 * c_n
    s2 = _Stage(problem, t1, beta, ref, tau=tau)
    c_1, it2, rel2, J2 = _newton(problem, s2, c_g, f"BDF2 stage at t = {t + h:g} s", least=least)
    M = problem.mass_matrix(tau, t + h)
    F_g, _, p_g = problem.residual(c_g, t + GAMMA * h, tau, want_jacobian=False, parts=True)
    F_1, _, p_1 = problem.residual(c_1, t1, tau, want_jacobian=False, parts=True)
    free = problem.free
    raw = (M @ (c_1 - c_n) + h * (_W0 * F_n + _WG * F_g + _W1 * F_1))[free]
    estimate = problem.factor(J2[free][:, free].tocsc()).solve(raw)          # J2 = M + beta dF/dc at c_1
    # step balance: a1 (stage 1 rows) + (stage 2 rows) = M (c_1 - c_n) + h (wn F_n + wg F_g + w1 F_1)
    wn = wg = _A1 * GAMMA / 2
    w1 = GAMMA / 2
    step_residual = M @ (c_1 - c_n) + h * (wn * F_n + wg * F_g + w1 * F_1)
    accumulation = _integral(problem, c_1) - _integral(problem, c_n)
    balance = _balance(problem, step_residual, [p_n, p_g, p_1], [h * wn, h * wg, h * w1], accumulation)
    return c_1, {"estimate": estimate, "balance": balance, "iterations": it1 + it2, "relative": max(rel1, rel2)}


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
