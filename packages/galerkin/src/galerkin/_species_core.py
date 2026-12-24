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
- the rule that finds a steady level nothing fixes (``undetermined_levels``).

A problem object passed in supplies ``names``, ``free``, ``fixed``, ``fixed_values``, ``supg``, ``reactions``,
``surface``, ``residual``, ``supg_tau``, ``mass_matrix`` and ``factor``. Moved here unchanged from
``galerkin.species_transport`` (S0 of the 3D registration): the 2D results are bitwise equal. The names the engines
use carry no underscore, so that they import them by name (galerkin's import rule); the 2D module keeps its old
private names as aliases.
"""

from collections.abc import Mapping
from dataclasses import dataclass
import warnings

import numpy as np

from ._public import refuse_text
from .electrochemistry import MOLAR_GAS_CONSTANT


NEWTON_TOLERANCE = 1e-10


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


class NegativeConcentrationWarning(UserWarning):
    """A solved concentration falls below zero by more than ``NEGATIVE_CONCENTRATION_TOLERANCE`` of the largest
    concentration of the result (P1 undershoot, or an unphysical root); nothing is clipped."""


def warn_peclet(problem, pe):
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


def newton(problem, stage, c0, what):
    """Solve ``stage(c, jac) -> (G, J)`` on the free dofs; ``stage`` refreshes tau from its argument."""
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
        if rel <= NEWTON_TOLERANCE:
            return c, iteration, rel, J
        if iteration == NEWTON_MAX_ITERATIONS:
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
            raise SpeciesTransportConvergenceError(f"{what}: the line search found no decrease", history)
    raise SpeciesTransportConvergenceError(f"{what}: Newton did not reach {NEWTON_TOLERANCE:g} in "
                                           f"{NEWTON_MAX_ITERATIONS} iterations", history)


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
