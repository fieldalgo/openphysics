# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Internal module, consistent units: the dimension-free core of diluted-species transport.

All quantities are SI. Nothing here knows a mesh. It holds the parts that ``galerkin.species_transport`` (2D,
triangles) and a 3D species engine share:

- the records (``DilutedSpecies``, ``ArrheniusRateConstant``, ``MassActionReaction``, ``MassTransfer``);
- the warnings and the convergence error;
- mass-action kinetics: orders, rate constants, rates and their derivatives;
- Newton with per-species scales and an Armijo line search, and the stage residual ``M (c - ref) + beta F + extra``;
- the TR-BDF2 constants (with the stage shares and weights the time-data probe reads), the step error norm and the
  balance sum;
- the rule that finds a steady level nothing fixes (``undetermined_levels``);
- the balance tables, the initial state, the steady start, the steady solve with its closure check and the TR-BDF2
  time loop (``solve``), with the 2D engine's refinements where it passes them (``Refinements``).

A problem object passed in supplies ``names``, ``free``, ``fixed``, ``fixed_values``, ``supg``, ``reactions``,
``surface``, ``residual``, ``supg_tau``, ``mass_matrix`` and ``factor`` (and, for the balances and the time loop,
the methods listed above ``dirichlet_tags``). Moved here from ``galerkin.species_transport`` (S0 of the 3D
registration) with the code unchanged: the 2D results are bitwise equal. The names the engines
use carry no underscore, so that they import them by name (galerkin's import rule); the 2D module keeps its old
private names as aliases.
"""

from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType
import warnings

import numpy as np

from ._public import refuse_text
from .electrochemistry import MOLAR_GAS_CONSTANT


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


LINE_SEARCH_HALVINGS = 30


# minimum degree on the pattern of A + A^T: the systems are structurally symmetric (FEM), and it fills about half as
# much as SciPy's default COLAMD (nx = 128, three species: 9.2e6 against 1.7e7 entries of L + U)
ORDERING = "MMD_AT_PLUS_A"


GAMMA = 2.0 - np.sqrt(2.0)


# weights of the quadratic interpolant of f on the stage times 0, gamma, 1 of a step, integrated over [0, 1]
W0 = 0.5 - 1.0 / (6.0 * GAMMA)


WG = 1.0 / (6.0 * GAMMA * (1.0 - GAMMA))


W1 = (1.0 / 3.0 - GAMMA / 2.0) / (1.0 - GAMMA)


A1 = 1.0 / (GAMMA * (2.0 - GAMMA))


A0 = (1.0 - GAMMA) ** 2 / (GAMMA * (2.0 - GAMMA))


# the weights a step's balance gives the data at its stage times 0, gamma, 1 (shares of the step; they sum to 1): the
# scheme's own quadrature of a time-dependent datum, which the time-data probe compares with its samples
STAGE_SHARES = np.array([0.0, GAMMA, 1.0])


STAGE_WEIGHTS = np.array([A1 * GAMMA / 2, A1 * GAMMA / 2, GAMMA / 2])


def refuse(**values):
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


def warn_peclet(problem, pe, stacklevel=3):
    if not problem.supg and pe > 1.0:
        warnings.warn(f"the largest cell Peclet number is {pe:.3g} > 1 without stabilization: the Galerkin solution "
                      'can oscillate; use stabilization="supg" or refine the mesh', CellPecletWarning,
                      stacklevel=stacklevel)


class LinearSolveError(Exception):
    """An iterative linear solve did not reach its tolerance (raised by a problem's ``factor(...).solve``); Newton
    and the step error estimate turn it into ``SpeciesTransportConvergenceError`` naming the step."""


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
        refuse(diffusion_coefficient=self.diffusion_coefficient, elements=self.elements)


@dataclass(frozen=True, kw_only=True)
class ArrheniusRateConstant:
    """``k = A T^beta exp(-E_a / (R T))``; ``pre_exponential_factor`` in the rate constant's SI unit at
    ``beta = 0`` (that unit times K^-beta otherwise), ``activation_energy`` in J/mol."""
    pre_exponential_factor: float
    activation_energy: float
    temperature_exponent: float = 0.0

    def __post_init__(self):
        refuse(pre_exponential_factor=self.pre_exponential_factor, activation_energy=self.activation_energy,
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
        refuse(stoichiometry=self.stoichiometry, forward_rate_constant=self.forward_rate_constant,
                reverse_rate_constant=self.reverse_rate_constant, forward_orders=self.forward_orders,
                reverse_orders=self.reverse_orders, reaction_enthalpy=self.reaction_enthalpy)


@dataclass(frozen=True, kw_only=True)
class MassTransfer:
    """The diffusive inward flux ``k_m (c_b - c)``: ``mass_transfer_coefficient`` (m/s), ``bulk_concentration``."""
    mass_transfer_coefficient: float
    bulk_concentration: float

    def __post_init__(self):
        refuse(mass_transfer_coefficient=self.mass_transfer_coefficient, bulk_concentration=self.bulk_concentration)


def real(value, name, positive=False, nonnegative=False):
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
        a = real(order, f"{label}[{name!r}]", nonnegative=True)
        if a != int(a) and a < 1:
            raise ValueError(f"{label}[{name!r}] = {a}: a non-integer order must be at least 1 in stage 1")
        if a > 0:
            out[name] = a
    return out


class Reaction:
    """A checked mass-action reaction: index arrays and orders over the system's species."""

    def __init__(self, reaction, names, temperature_given, where):
        if not isinstance(reaction, MassActionReaction):
            raise TypeError(f"{where}: reactions must be MassActionReaction records")
        refuse(forward_rate_constant=reaction.forward_rate_constant,
                    reverse_rate_constant=reaction.reverse_rate_constant,
                    reaction_enthalpy=reaction.reaction_enthalpy)
        if not isinstance(reaction.stoichiometry, Mapping) or not reaction.stoichiometry:
            raise ValueError(f"{where}: stoichiometry must be a nonempty mapping {{species: nu}}")
        self.nu = np.zeros(len(names))
        for name, nu in reaction.stoichiometry.items():
            if name not in names:
                raise ValueError(f"{where}: stoichiometry names {name!r}, which is not a species of the system")
            self.nu[names.index(name)] = real(nu, f"{where}: nu[{name!r}]")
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
        self.enthalpy = None if reaction.reaction_enthalpy is None else real(reaction.reaction_enthalpy,
                                                                             f"{where}: reaction_enthalpy")

    @staticmethod
    def _constant(value, temperature_given, label):
        if isinstance(value, ArrheniusRateConstant):
            refuse(pre_exponential_factor=value.pre_exponential_factor,
                        activation_energy=value.activation_energy,
                        temperature_exponent=value.temperature_exponent)
            if not temperature_given:
                raise ValueError(f"{label}: an Arrhenius rate constant needs a temperature")
            return (real(value.pre_exponential_factor, f"{label}.pre_exponential_factor", positive=True),
                    real(value.activation_energy, f"{label}.activation_energy", nonnegative=True),
                    real(value.temperature_exponent, f"{label}.temperature_exponent"))
        return (real(value, label, positive=True), 0.0, 0.0)


def _rate_constant(constant, temperature):
    a, e, beta = constant
    if e == 0.0 and beta == 0.0:
        return a if temperature is None else np.full(np.shape(temperature), a)
    return a * temperature ** beta * np.exp(-e / (MOLAR_GAS_CONSTANT * temperature))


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


def rates(reactions, c, temperature):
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
        balance, noise = balance_tables(problem, F, [parts], [1.0], np.zeros(problem.S)), self.rounding(c, J)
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


def newton(problem, stage, c0, what, balanced=None, least=0):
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
    # a problem may carry its own tolerance (read when the solve starts); the 2D engine uses this module's
    tolerance = getattr(problem, "newton_tolerance", NEWTON_TOLERANCE)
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
        if rel <= tolerance and iteration >= least:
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
        except LinearSolveError as error:
            raise SpeciesTransportConvergenceError(f"{what}: {error}", history) from None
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
            if rel <= tolerance:
                return c, iteration, rel, J
            rounded = getattr(stage, "rounded", None)
            if rounded is not None and rounded(c, G, free):      # at the rounding of its own summands
                return c, iteration, rel, J
            raise SpeciesTransportConvergenceError(f"{what}: the line search found no decrease", history)
    raise SpeciesTransportConvergenceError(f"{what}: Newton did not reach {tolerance:g} in "
                                           f"{NEWTON_MAX_ITERATIONS} iterations", history)


#: a stage residual within this many eps of its own summands is at their rounding (Stage.rounded)
ROUNDED_RESIDUAL = 16


class Stage:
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

    def rounded(self, c, G, free):
        """Whether every free row of ``G`` is within ROUNDED_RESIDUAL eps of its own summands, |M| (|c| + |ref|),
        |beta F| and |extra|: their sum cannot be resolved further, however small it is against the stopping scale
        (|J| |c| + |G(0)|, which holds neither the stage's reference nor its extra). Data zero up to rounding leave
        such a residual at states near 1e-32, where a Newton step changes M c by less than that rounding and the line
        search finds no decrease (two such noises failed on Linux, and sin^2 + cos^2 - 1 on macOS)."""
        if self.beta is None or self.M is None:
            return False
        F, _ = self.p.residual(c, self.time, self.tau, want_jacobian=False)
        level = abs(self.M) @ (np.abs(c) + np.abs(self.ref)) + abs(self.beta) * np.abs(F)
        if self.extra is not None:
            level = level + np.abs(self.extra)
        return bool(np.all(np.abs(G[free]) <= ROUNDED_RESIDUAL * np.finfo(float).eps * level[free]))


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


def steady_reactions(problem):
    rxs = list(problem.reactions) + [r for rs in problem.surface.values() for r in rs]
    def orders(a):
        return {n: float(o) for n, o in zip(problem.names, a) if o}
    return [({n: float(v) for n, v in zip(problem.names, r.nu) if v}, r.reverse is not None, orders(r.a), orders(r.b))
            for r in rxs]


def add_balance(a, b):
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


def error_norm(problem, estimate, c0, c1, rtol, atol):
    free = problem.free
    weight = atol + rtol * np.maximum(np.abs(c0[free]), np.abs(c1[free]))
    return float(np.sqrt(np.mean((estimate / weight) ** 2))) if free.size else 0.0


# ---- balances, the steady start and the time loop (moved from the 2D module for the 3D engine) ----------------
# A problem also supplies ``S``, ``N``, ``mesh.nodes``, ``tensor``, ``dirichlet``, ``transfer``, ``flux``,
# ``source``, ``temp_nodes``, ``element_names``, ``composition``, ``tags()``, ``species_map(value, what)``,
# ``velocity.kind``, ``natural_inflow(time)``, ``frozen_supg(c, time)``, ``integral(c)`` (int c_i over the domain),
# ``length()`` (the domain's size as a length) and, without ``balanced_steady``, ``closure_floor(value)`` (the smallest
# balance scale of a steady solve whose largest datum is ``value``), and may give ``owner`` (``{dof: tag}``, see ``dirichlet_tags``) and
# ``shares`` (``{dof: {tag: share}}``, a prescribed node that the balance divides between its tags); with
# ``Refinements``, also ``time_probe(concentration_tolerance, fixed, origin)``, ``node_shares()`` (each node's share
# of the domain) and ``source_points()`` (where a source callback is averaged for the well-mixed start).

def _largest_by_species(problem, free_values):
    """(S,) the largest size of ``free_values`` (one per free unknown) over each species' nodes."""
    values = np.zeros(problem.S * problem.N)
    values[problem.free] = np.abs(free_values)
    return values.reshape(problem.S, problem.N).max(axis=1)


def _einsum(*operands):
    """``numpy.einsum``, with contraction-order optimisation for three or more operands."""
    return np.einsum(*operands, optimize=len(operands) > 3)


#: below this many cells (the longest edge at the node) the diffusion layer sqrt(D t) of a transient run counts as a
#: change thinner than the mesh (a 1D P1 check: the dip is still there between one and two cells; review, 2026-12-24)
LAYER_CELLS = 2.0


def _warn_negative(problem, states, tolerance, stacklevel, times=None):
    """``NegativeConcentrationWarning`` naming each species whose minimum over ``states`` (``(S N,)`` arrays) is
    below ``-tolerance`` (the engine's ``NEGATIVE_CONCENTRATION_TOLERANCE``) times that species' own largest |c|, and
    beyond round-off (64 ulp) of the largest |c| of any species. One scale for all let a large inert species hide
    another's undershoot (an inert N at 1000 mol/m^3 silenced A's -0.18; review, 2026-12-23).

    For each, the text says where the minimum is (the output time of ``times``, the node's position) and its likely
    cause, by the cell Peclet number there (``problem.negative_point``): above 1 a front the mesh does not resolve;
    otherwise, in a transient run whose diffusion layer there, sqrt(D t) with t the time since the run's start, is
    thinner than LAYER_CELLS cells (h the longest edge at the node), a change thinner than the mesh (with the
    consistent mass; smaller steps do not remove it); else a change the mesh does not resolve. A rate that is
    nonlinear in a concentration can also have a second, negative root: then the text says so in either case. A
    species in no reaction that rises above the largest value given for it is told too."""
    C = np.stack([np.asarray(c).reshape(problem.S, problem.N) for c in states])
    own = np.abs(C).max(axis=(0, 2), initial=0.0)                                   # (S,)
    floor = 64 * np.finfo(float).eps * float(own.max(initial=0.0))
    low = C.min(axis=(0, 2))
    transient = times is not None
    nonlinear = any(float(np.sum(rx.a)) > 1 or float(np.sum(rx.b)) > 1 for rx in problem.reactions or ())
    involved = (np.any(np.stack([rx.nu for rx in problem.reactions]) != 0, axis=0) if problem.reactions
                else np.zeros(problem.S, dtype=bool))
    point = getattr(problem, "negative_point", None)
    named = []
    for i, n in enumerate(problem.names):
        if not low[i] < -max(tolerance * own[i], floor):
            continue
        k, node = np.unravel_index(int(np.argmin(C[:, i, :])), C[:, i, :].shape)
        text = f"{n!r} to {low[i]:.3g} mol/m^3 (its largest |c| {own[i]:.3g})"
        if point is None:
            named.append(text + "; refine the mesh where it changes fast" + (
                " (or the reaction has a second, negative solution: check the root)" if nonlinear else ""))
            continue
        at = point(np.asarray(states[k]), float(times[k]) if transient else 0.0, i, int(node))
        text += (f" at ({', '.join(f'{x:.4g}' for x in at['position'])}) m" + (f", t = {float(times[k]):.6g} s"
                 if transient else "") + f", where the cell Peclet number is {at['peclet']:.3g}")
        layer = (float(np.sqrt(at["diffusivity"] * (float(times[k]) - float(times[0])))) if transient else None)
        root = " (or the reaction has a second, negative solution: check the root)" if nonlinear else ""
        if at["peclet"] > 1:
            cause = (f"; a front that the mesh does not resolve is the likely cause{root}: refine the mesh there"
                     + ("; smaller time steps do not remove it" if transient else ""))
        elif layer is not None and layer < LAYER_CELLS * at["length"]:
            cause = (f"; a change thinner than the mesh is the likely cause{root}: the diffusion layer sqrt(D t) is "
                     f"{layer:.3g} m there against cells of {at['length']:.3g} m; refine the mesh there; smaller time "
                     "steps do not remove it")
        else:
            cause = f"; refine the mesh where it changes fast{root}"
        given = problem.given_maximum(i, np.asarray(states[0]) if transient else None) \
            if hasattr(problem, "given_maximum") else None
        high = float(C[:, i, :].max())
        if not involved[i] and given is not None and high > given + max(tolerance * own[i], floor):
            cause += f"; it also rises to {high:.3g} mol/m^3, above the largest value given for it, {given:.3g}"
        named.append(text + cause)
    if named:
        warnings.warn("the solved concentration" + (" at the output times" if transient else "") + " falls below "
                      "zero: " + "; and ".join(named), NegativeConcentrationWarning, stacklevel=stacklevel)


def dirichlet_tags(problem):
    """Each prescribed dof assigned to one tag, so corners are not counted twice: the problem's own ``owner`` where
    it gives one (the 2D problem: where tags prescribe different values, the tag through which the most fluid
    enters), else the first tag, sorted."""
    owner = getattr(problem, "owner", None)
    if owner is not None:
        return owner
    owner = {}
    for (i, tag) in sorted(problem.dirichlet, key=lambda k: (k[0], str(k[1]))):
        nodes, _ = problem.dirichlet[(i, tag)]
        for n in nodes.tolist():
            owner.setdefault(i * problem.N + n, tag)
    return owner


def balance_tables(problem, residual, parts_list, weights, accumulation):
    """Species (and element) balance tables from all-dof residuals and per-stage integrals."""
    S, N = problem.S, problem.N
    owner, shares = dirichlet_tags(problem), getattr(problem, "shares", {})
    combined = {k: sum(w * parts[k] for w, parts in zip(weights, parts_list))
                for k in ("production", "source", "assembled_advection", "divergence_term")}
    tables = {}
    for i, name in enumerate(problem.names):
        diffusive = {}
        for dof, tag in owner.items():
            if dof // N == i:
                # at a prescribed dof the residual row is the consistent inward diffusive flow
                for name_, share in shares.get(dof, {tag: 1.0}).items():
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


def initial_state(problem, given, what):
    c = np.zeros(problem.S * problem.N)
    if given is None:
        return c
    refuse(initial_concentration=given)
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


def steady_anchored(problem):
    """The species a boundary holds in a steady solve (``undetermined_levels``): a prescribed concentration or a mass
    transfer with k_m > 0; an outflow does not."""
    anchored = {problem.names[i] for (i, _tag) in problem.dirichlet}
    anchored |= {problem.names[i] for (i, _tag), (k_m, _cb) in problem.transfer.items() if k_m > 0}
    return anchored


def steady_start(problem, mixed=True):
    """Newton's start for a steady solve: each species at the mean of its prescribed values, else of its bulk
    values (mass transfer), else, for a species that only fluxes reach, at the diffusion level q l / D (q the
    largest constant inward flux, l the domain's size as a length, ``problem.length()``: the square root of the area
    in 2D; D its largest diffusivity), else 0.

    A species held by fluxes alone has a singular linear operator at c = 0 when its consumption is of order 2 or
    more (2A -> 0 fed by a flux: the Jacobian's reaction part vanishes there), so it starts above 0 (independent
    review, 2026-12-23). So does a species fed by a constant source or by the volume reactions (A -> B, 2B -> 0;
    2A -> 0 with a source s): it starts at its well-mixed level, the positive root x of R_i + s_i = 0 with c_i = x
    and the other species at their start values (at the mean temperature), when the supply at c_i = 0 is positive
    and the consumption overtakes it; from c = 0 the line search found no decrease (second review). ``mixed=False``
    leaves those species at 0 (the 3D engine's start, as registered)."""
    c = np.zeros(problem.S * problem.N)
    length = problem.length()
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
    for _sweep in range(2 if mixed else 0):       # a second sweep lets a species fed by another pending one start
        for i in pending:
            level = _mixed_level(problem, c.reshape(problem.S, problem.N)[:, 0].copy(), i)
            if level is not None:
                c[i * problem.N:(i + 1) * problem.N] = level
    return c


def _mixed_level(problem, state, i):
    """The positive root of ``R_i(state with c_i = x) + s_i = 0`` (a callback source by its mean at the problem's
    ``source_points()`` at t = 0: the element midpoints in 2D), found by bracketing in decades and bisecting in log x; ``None`` when the supply at x -> 0
    is not positive or no root is bracketed."""
    source = problem.source.get(i, 0.0)
    if callable(source):
        values = np.asarray(source(problem.source_points(), 0.0), dtype=float)
        source = float(np.mean(values)) if np.all(np.isfinite(values)) else 0.0
    if not problem.reactions and source <= 0:
        return None
    temp = None if problem.temp_nodes is None else np.array([float(np.mean(problem.temp_nodes))])
    nu = np.stack([rx.nu for rx in problem.reactions]) if problem.reactions else np.zeros((0, problem.S))

    def net(x):
        y = state.copy()
        y[i] = x
        r = rates(problem.reactions, y[:, None], temp)[0][:, 0] if problem.reactions else np.zeros(0)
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
        return nu.T @ rates(problem.reactions, y[:, None], temp)[0][:, 0]

    def jacobian(_t, y):
        return _einsum("js,jk->sk", nu, rates(problem.reactions, y[:, None], temp)[1][:, :, 0])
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


def peclet_number(problem, c, time):
    _, pe = problem.supg_tau(c, time)
    return pe


def _run_balance(problem, totals, given, last):
    """The run's balance from the sum of its steps. The steps start from the prescribed values; where those differ from
    the given initial state, the prescribed nodes take up ``int (c - given) dA`` in the first instant, which no step
    counts: it is ``first_instant_inflow``, part of ``diffusive_inflow`` (``problem.node_shares()`` gives each node's
    share of the domain). ``accumulation`` is the content of the last state minus that of the given one, not the sum
    of the steps, so that ``closure`` compares two separate counts."""
    share = problem.node_shares()
    names = {**{n: {n: 1.0} for n in problem.names},
             **{f"element {e}": {n: float(problem.composition[i, k]) for i, n in enumerate(problem.names)}
                for k, e in enumerate(problem.element_names or ())}}
    first = {n: {} for n in problem.names}
    shares = getattr(problem, "shares", {})
    for dof, owner in dirichlet_tags(problem).items():
        i, node = divmod(dof, problem.N)
        taken = first[problem.names[i]]
        for tag, part in shares.get(dof, {owner: 1.0}).items():
            taken[tag] = taken.get(tag, 0.0) + part * float(share[node] * (problem.fixed_values[dof] - given[dof]))
    change = dict(zip(problem.names, problem.integral(last) - problem.integral(given)))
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


def tr_bdf2_step(problem, c_n, t, h, start_time=None, end_time=None, least=0):
    """One TR-BDF2 step; returns the new state and the estimate, balance and Newton data. ``start_time`` and
    ``end_time`` replace ``t`` and ``t + h`` where the data are evaluated at the step's ends (a step at a breakpoint
    evaluates its data just inside the step, the one-sided limit of a load switched there). ``least``: see ``newton``."""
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
    s1 = Stage(problem, t + GAMMA * h, beta, c_n, extra=beta * F_n, tau=tau)
    c_g, it1, rel1, _ = newton(problem, s1, c_n, f"TR stage at t = {t:g} s", least=least)
    # stage 2 (BDF2 to t + h): M (c - a1 c_g + a0 c_n) + beta F(c) = 0
    ref = A1 * c_g - A0 * c_n
    s2 = Stage(problem, t1, beta, ref, tau=tau)
    c_1, it2, rel2, J2 = newton(problem, s2, c_g, f"BDF2 stage at t = {t + h:g} s", least=least)
    M = problem.mass_matrix(tau, t + h)
    F_g, _, p_g = problem.residual(c_g, t + GAMMA * h, tau, want_jacobian=False, parts=True)
    F_1, _, p_1 = problem.residual(c_1, t1, tau, want_jacobian=False, parts=True)
    free = problem.free
    raw = (M @ (c_1 - c_n) + h * (W0 * F_n + WG * F_g + W1 * F_1))[free]
    try:
        estimate = problem.factor(J2[free][:, free].tocsc()).solve(raw)          # J2 = M + beta dF/dc at c_1
    except LinearSolveError as error:
        raise SpeciesTransportConvergenceError(f"the error estimate of the step from t = {t:g} s: {error}",
                                               [max(rel1, rel2)]) from None
    except RuntimeError as error:                    # SuperLU: M + beta J singular (review, 2026-12-23)
        raise SpeciesTransportConvergenceError(f"the error estimate of the step from t = {t:g} s: singular matrix "
                                               f"M + beta J ({error})", [max(rel1, rel2)]) from None
    # step balance: a1 (stage 1 rows) + (stage 2 rows) = M (c_1 - c_n) + h (wn F_n + wg F_g + w1 F_1)
    wn = wg = A1 * GAMMA / 2
    w1 = GAMMA / 2
    step_residual = M @ (c_1 - c_n) + h * (wn * F_n + wg * F_g + w1 * F_1)
    accumulation = problem.integral(c_1) - problem.integral(c_n)
    balance = balance_tables(problem, step_residual, [p_n, p_g, p_1], [h * wn, h * wg, h * w1], accumulation)
    return c_1, {"estimate": estimate, "balance": balance, "iterations": it1 + it2, "relative": max(rel1, rel2)}


@dataclass(frozen=True, kw_only=True)
class Refinements:
    """What the engines' solves add to the steady solve and the time loop, passed by them to ``solve`` (the 2D
    engine's from the start; the 3D engine's since 2026-12-25, after it ran without them as first registered):

    - ``time_step_limit`` (s) bounds every adaptive step, by default ``max_step_share`` of its output interval; a
      fixed run splits each interval into equal steps of at most ``time_step_limit``; no step crosses a time of
      ``breakpoint_times`` (s);
    - the problem's ``time_probe(concentration_tolerance, fixed, origin)`` samples the time data within every
      candidate step (``galerkin._time_data``), and the result counts the probe's cuts and each interval's step bound;
    - a step at a breakpoint reads its data at least one number inside it (the steps of either engine count the time
      from the start of the run, and the step floor is measured by the run's length when it is below 1 s: a run that
      starts late is solved like one that starts at 0);
    - the run's balance counts what the prescribed nodes take up at the first time (``problem.node_shares()``);
    - a steady species fed by a source or by the reactions starts at its well-mixed level
      (``problem.source_points()``), and a clearly negative steady root is solved again from the batch composition;
    - a solved concentration below ``-negative_tolerance`` of its species' largest |c| warns
      (``NegativeConcentrationWarning``);
    - with ``balanced_steady`` (the 2D engine) a steady solve goes on until it also balances (``_Unbalanced``).

    ``max_step_share`` and ``negative_tolerance`` are the engine's public constants, read when it calls."""
    time_step_limit: object = None
    breakpoint_times: object = None
    max_step_share: float
    negative_tolerance: float
    balanced_steady: bool = False


class _Unprobed:
    """The time-data probe of a run without one: nothing is probed, cut or flagged."""
    active = False
    stacklevel = 2

    def explain(self, t):
        return ""

    def warn(self, fixed=None, stacklevel=None):
        pass


def balanced(problem, c, iterations, rel, stage, judged, limit):
    """``(c, iterations, rel, stage, judged)`` of a steady solve that meets the residual and ``judged`` (``_Unbalanced``), after one
    Newton step more where the closure of a species is above ``limit`` of its largest balance term. The step is kept if it meets both
    too and closes the balance better."""
    def open_share(c, J, balance):
        worst = 0.0
        for (rows, scale), name in zip(_species_scales(problem, J, c, np.zeros_like(c)), problem.names):
            t = balance[name]
            largest = max([abs(v) for v in (*t["diffusive_inflow"].values(), t["assembled_advection"], t["production"],
                                            t["source"])], default=0.0)
            if abs(t["closure"]) > np.finfo(float).eps*len(rows)*scale:          # else the rounding of the sum
                worst = max(worst, abs(t["closure"])/max(largest, np.finfo(float).tiny))
        return worst
    if judged.least > STEADY_UNBALANCED or iterations >= NEWTON_MAX_ITERATIONS:
        return c, iterations, rel, stage, judged
    free, further, again = problem.free, c.copy(), Stage(problem, 0.0)
    G, J = again(c, True)
    now = open_share(c, J, judged.balance)
    if now <= limit:
        return c, iterations, rel, stage, judged
    try:
        further[free] -= problem.factor(J[free][:, free].tocsc()).solve(G[free])
        G, J = again(further, True)
        zero = np.zeros_like(c)
        zero[problem.fixed] = problem.fixed_values[problem.fixed]
        rel2 = _relative(_species_scales(problem, J, further, again(zero, False, frozen=True)[0]), G)
        judged2 = _Unbalanced(problem, again)
        judged2(further, G, J)
        if (rel2 <= getattr(problem, "newton_tolerance", NEWTON_TOLERANCE) and judged2.least <= STEADY_UNBALANCED
                and open_share(further, J, judged2.balance) < now):
            return further, iterations + 1, rel2, again, judged2
    except (ValueError, RuntimeError, MemoryError):                 # the state at hand has converged
        pass
    return c, iterations + 1, rel, stage, judged


def solve(problem, *, time, time_stepping, relative_tolerance, concentration_tolerance, initial_concentration,
          state, transient_result, levels, stacklevel, closure_limit=STEADY_CLOSURE_LIMIT, refinements=None,
          step=None, balance_limit=None, progress=None):
    """The steady solve or the time loop of an engine's public solve, from its checked problem.

    ``progress(t, accepted, rejected)``, if given, is called after each accepted step of a run in time with the time
    reached (s) and the step counts so far; it only reads them.

    ``state(problem, c, balance, iterations, relative, pe, time)`` makes one state result at ``time`` (s), ``transient_result`` is the
    transient result class, ``levels`` the steady-level rule (looked up by the engine when it is called, so a
    test can switch it), ``stacklevel`` the warnings' level as the public solve would give it, ``closure_limit``
    the engine's own ``STEADY_CLOSURE_LIMIT``, read when it calls (a change of the engine's public constant then
    takes effect, as it did before the move; review, 2026-12-23), ``refinements`` the engine's ``Refinements``
    (``None``: the loop as the 3D engine registered it) and ``step`` the step function (``tr_bdf2_step`` by
    default; the 2D engine passes its own name for it, looked up when a step is taken). With a ``balance_limit`` a
    steady solve under ``balanced_steady`` whose balance is still open by more than that share takes one Newton step
    more (``balanced``)."""
    stacklevel += 1
    extra = refinements
    step = tr_bdf2_step if step is None else step
    transient = time is not None
    entering = problem.natural_inflow(0.0 if time is None else float(np.asarray(time, dtype=float).ravel()[0]))
    if entering:
        warnings.warn("advection_velocity enters through "
                      + "; ".join(f"{tag!r} (no prescribed concentration or mass transfer for {', '.join(names)})"
                                  for tag, names in sorted(entering.items()))
                      + ": an inflow boundary needs its inlet value in the advective form; give "
                        "prescribed_concentration, or mass_transfer with k_m = u.n for a Danckwerts inlet, "
                        "or Newton can stall there", InflowWithoutInletValueWarning, stacklevel=stacklevel)
    if not transient:
        if initial_concentration is not None:
            raise ValueError("initial_concentration belongs to a transient run (give time)")
        if extra is not None and (extra.time_step_limit is not None or extra.breakpoint_times is not None):
            raise ValueError("time_step_limit and breakpoint_times belong to a transient run (give time)")
        found = levels(problem.names, steady_reactions(problem), steady_anchored(problem))
        if found:
            raise ValueError("steady solve: " + level_text(found) + "; give a prescribed concentration, a mass "
                             "transfer, or solve in time")
        stage = Stage(problem, 0.0)
        start = steady_start(problem, mixed=extra is not None)
        judging = extra is not None and extra.balanced_steady
        judged = _Unbalanced(problem, stage) if judging else None
        c, iterations, rel, _ = newton(problem, stage, start, "steady solve", judged)
        # a nonlinear steady problem can have roots with negative concentrations (A + B -> 2B, k = 50, inlet A = 1,
        # B = 0.01: B between -0.014 and 0.014, while the physical B rises to 1.007; independent review, 2026-12-23):
        # a clearly negative root is solved again from the batch composition, and the less negative root is kept
        if extra is not None and _negativity(problem, c) > extra.negative_tolerance:
            restart = _batch_start(problem, start)
            if restart is not None:
                again = Stage(problem, 0.0)
                judged2 = _Unbalanced(problem, again) if judging else None
                try:
                    c2, iterations2, rel2, _ = newton(problem, again, restart, "steady solve (restart)", judged2)
                except SpeciesTransportConvergenceError:
                    c2 = None
                iterations += 0 if c2 is None else iterations2
                if c2 is not None and _negativity(problem, c2) < _negativity(problem, c):
                    c, rel, stage, judged = c2, rel2, again, judged2
        if judging and balance_limit is not None:
            c, iterations, rel, stage, judged = balanced(problem, c, iterations, rel, stage, judged, balance_limit)
        if judging:
            # what rounding leaves of a problem at rest or at equilibrium, whose terms are all near 0, is no defect
            balance, floor, allowed = judged.balance, 0.0, 64 * judged.noise
        else:
            F, _, parts = problem.residual(c, 0.0, stage.tau, want_jacobian=False, parts=True)
            balance, allowed = balance_tables(problem, F, [parts], [1.0], np.zeros(problem.S)), np.zeros(problem.S)
            # at least D c of the data (``problem.closure_floor``): a problem at rest or at equilibrium has every term near 0
            data = [np.abs(v).max() for (_, _), (_, v) in problem.dirichlet.items()]
            data += [abs(cb) for (_, _), (_, cb) in problem.transfer.items()]
            floor = problem.closure_floor(max(data, default=0.0))
        scale = max(float(_throughput(balance, problem.names).max(initial=0.0)), floor)      # the largest term of any species
        for name, noise in zip(problem.names, allowed):
            closure = balance[name]["closure"]
            if abs(closure) > max(closure_limit * scale, noise):
                raise SpeciesTransportConvergenceError(
                    f"steady solve: the balance of {name!r} does not close ({closure:.3g} against the largest balance "
                    f"term {scale:.3g}, above {closure_limit:g} of it), although Newton's residual is met: either nothing "
                    "in the problem fixes its level, or the mesh has very flat elements, whose rows hide what is missing; "
                    "give the species a boundary value or a sink, or mesh without such elements", [rel])
        pe = peclet_number(problem, c, 0.0) if problem.velocity.kind != "none" else 0.0
        warn_peclet(problem, pe, stacklevel + 1)
        if extra is not None:
            _warn_negative(problem, [c], extra.negative_tolerance, stacklevel + 1)
        return state(problem, c, balance, iterations, rel, pe, 0.0)
    times = np.asarray(time, dtype=float)
    if times.ndim != 1 or times.size < 2 or not np.all(np.isfinite(times)) or np.any(np.diff(times) <= 0):
        raise ValueError("time must be an increasing sequence of at least two finite times (s)")
    if time_stepping not in ("adaptive", "fixed"):
        raise ValueError('time_stepping must be "adaptive" or "fixed"')
    rtol = 1e-6 if relative_tolerance is None else real(relative_tolerance, "relative_tolerance", positive=True)
    atol = 1e-12 if concentration_tolerance is None else real(concentration_tolerance, "concentration_tolerance",
                                                               positive=True)
    given_limit = None if extra is None else extra.time_step_limit
    bound = None if given_limit is None else real(given_limit, "time_step_limit", positive=True)
    breaks = np.zeros(0)
    if extra is not None and extra.breakpoint_times is not None:
        breaks = np.asarray(extra.breakpoint_times, dtype=float).ravel()
        if not np.all(np.isfinite(breaks)):
            raise ValueError("breakpoint_times must be finite times (s)")
        breaks = np.unique(breaks[(breaks > times[0]) & (breaks <= times[-1])])
    c = initial_state(problem, initial_concentration, "initial_concentration")
    missing = [n for n in problem.names if not (isinstance(initial_concentration, Mapping) and n in initial_concentration)]
    if missing:
        warnings.warn(f"initial_concentration does not give {', '.join(missing)}: "
                      f"{'it starts' if len(missing) == 1 else 'they start'} at 0 mol/m^3", MissingInitialConcentrationWarning,
                      stacklevel=stacklevel)
    given = c.copy()
    c[problem.fixed] = problem.fixed_values[problem.fixed]
    states = [state(problem, c, {}, 0, 0.0, 0.0, float(times[0]))]
    totals = None
    held = least = 0
    # the largest estimate of each accepted step and species, for a result that has the field
    recorded = "step_error_estimates" in getattr(transient_result, "__dataclass_fields__", {})
    estimates = []
    sizes, accepted, rejected, cut = [], 0, 0, 0
    bounds = []
    # the time-dependent data are sampled within every candidate step (see _time_data): an adaptive step that does
    # not resolve them is halved while halving resolves them, down to the step floor, where it is accepted and
    # flagged; a fixed run's steps are judged at its end
    # the steps count the time from the start of the run: a short run that starts late would be lost in the rounding
    # of t (the 3D engine counted the time itself until 2026-12-25: at 2^30 s a run of 2^-20 s raised)
    origin = float(times[0])
    marks = times - origin
    clock = {float(b - origin): float(b) for b in breaks}         # the breakpoints as given, by the time since the start
    breaks = np.array(list(clock))
    probe = _Unprobed() if extra is None else problem.time_probe(atol, fixed=time_stepping == "fixed", origin=origin)
    probe.stacklevel = stacklevel             # its warnings during the run point at the public solve's caller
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
    t = float(marks[0])
    h = (times[1] - times[0]) * (1e-6 if time_stepping == "adaptive" else 1.0)
    span = float(times[-1] - times[0])
    # with t, what the smallest step is measured by: never above the run, so other time units behave alike
    small = min(1.0, span)
    for start, output in zip(marks[:-1], marks[1:]):
        # an adaptive step is at most time_step_limit, by default max_step_share of its output interval (unbounded
        # without refinements); a fixed run takes equal steps of at most time_step_limit between consecutive output
        # times and breakpoints (one without time_step_limit)
        share = None if extra is None else extra.max_step_share
        limit = ((share * float(output - start) if share is not None else None) if time_stepping == "adaptive"
                 else None) if bound is None else bound
        bounds.append(float(output - start) if limit is None else float(limit))
        inside = breaks[(breaks > start) & (breaks < output)]
        for target in [*inside, output]:
            first, pieces = t, 1
            if time_stepping == "fixed" and limit is not None:
                pieces = max(1, int(np.ceil((target - t) / limit * (1 - 1e-12))))
            # an interval ends within 4 ulp of its output time. The test was once target * (1 - 1e-14), which is above
            # a negative target (the loop never ended for times below 0; independent review), then 1e-14 of the run's
            # span, which skipped a short interval in a long run (time = [0, 1e-3, 1, 1e12]: the first interval was
            # never stepped; review, 2026-12-23)
            while target - t > 4 * np.spacing(max(abs(target), abs(t))):
                if time_stepping == "fixed":
                    taken = int(round((t - first) * pieces / (target - first)))
                    h_step = target - t if taken >= pieces - 1 else (target - first) / pieces
                else:
                    h_step = min(h, target - t) if limit is None else min(h, target - t, limit)
                # at a breakpoint the step's data are evaluated 1e-9 of the step inside it (inside_start, inside_end)
                reaches = h_step >= target - t
                ends = (inside_start(t, h_step) if t in breakset else None,
                        inside_end(t, h_step, target) if reaches and float(target) in breakset else None)
                if probe.active:
                    stages = t + STAGE_SHARES * h_step
                    stages[0] = stages[0] if ends[0] is None else ends[0] - origin
                    stages[2] = stages[2] if ends[1] is None else ends[1] - origin
                    worst = probe.judge(t, h_step, stages, STAGE_WEIGHTS)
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
                        if probe.judge(t, h_step, inner, STAGE_WEIGHTS) is None:
                            breakset.update(([t] if start_side else []) + ([float(target)] if end_side else []))
                            ends = sided
                            worst = None
                    if worst is not None:
                        if time_stepping == "adaptive" and h_step / 2 >= 1e-14 * max(abs(target), small):
                            rejected += 1
                            cut += 1
                            probe.cut(worst, t, (start, output))
                            h = h_step / 2
                            continue
                        probe.flag(worst, t)
                try:
                    c_new, info = step(problem, c, origin + t, h_step, *ends, least=least)
                except SpeciesTransportConvergenceError as error:
                    if time_stepping == "fixed":
                        raise
                    rejected += 1
                    h = h_step / 2
                    if h < 1e-14 * max(abs(target), small):
                        if probe.explain(t):
                            raise floor_error(str(error), error.history) from error
                        raise
                    continue
                if time_stepping == "adaptive":
                    err = error_norm(problem, info["estimate"], c, c_new, rtol, atol)
                    if not np.isfinite(err):
                        raise SpeciesTransportConvergenceError(f"the step from t = {origin + t:g} s has a non-finite error "
                                                               "estimate", [err])
                    factor = min(5.0, max(0.2, 0.9 * (err if err > 0 else 1e-300) ** (-1.0 / 3.0)))
                    if err > 1.0:
                        rejected += 1
                        h = h_step * factor
                        if h < 1e-14 * max(abs(target), small):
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
                if recorded:
                    estimates.append(_largest_by_species(problem, info["estimate"]))
                if probe.active:
                    probe.step_accepted(t, h_step)
                # a step to the output time lands on it: t + (target - t) can miss it by one ulp, and the loop would
                # then take a micro-step
                t = float(target) if h_step >= target - t else t + h_step
                if progress is not None:
                    progress(float(t), accepted, rejected)
                c = c_new
                totals = info["balance"] if totals is None else add_balance(totals, info["balance"])
                last = info
        # with refinements the output time as given, else the loop's time, as the 3D engine registered it
        now = float(times[len(states)]) if extra is not None else origin + t
        pe = peclet_number(problem, c, now) if problem.velocity.kind != "none" else 0.0
        states.append(state(problem, c, last["balance"], last["iterations"], last["relative"], pe, now))
    warn_peclet(problem, max(s.maximum_cell_peclet_number for s in states), stacklevel + 1)
    if extra is None:
        return transient_result(time=times.copy(), states=tuple(states), step_sizes=np.array(sizes),
                                accepted_steps=accepted, rejected_steps=rejected,
                                balance=MappingProxyType(totals or {}))
    _warn_negative(problem, [np.concatenate([s.concentration[n] for n in problem.names]) for s in states],
                   extra.negative_tolerance, stacklevel + 1, times=times)
    probe.warn(time_stepping == "fixed", stacklevel=stacklevel)
    return transient_result(time=times.copy(), states=tuple(states), step_sizes=np.array(sizes),
                            accepted_steps=accepted, rejected_steps=rejected, probe_cut_steps=cut,
                            time_step_limit=np.array(bounds),
                            **({"step_error_estimates": np.array(estimates).reshape(-1, problem.S)} if recorded else {}),
                            balance=MappingProxyType(_run_balance(problem, totals or {}, given, c)))
