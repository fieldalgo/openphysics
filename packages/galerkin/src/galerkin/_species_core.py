# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Internal module, consistent units: the dimension-free core of diluted-species transport.

All quantities are SI. Nothing here knows a mesh. It holds the parts that ``galerkin.species_transport`` (2D,
triangles) and a 3D species engine share:

- the records (``DilutedSpecies``, ``ArrheniusRateConstant``, ``MassActionReaction``, ``MassTransfer``);
- the warnings and the convergence error;
- mass-action kinetics: orders, rate constants, rates and their derivatives;
- Newton with per-species scales and an Armijo line search, and the stage residual ``M (c - ref) + beta F + extra``;
- the TR-BDF2 constants, the step error norm and the balance sum;
- the rule that finds a steady level nothing fixes (``undetermined_levels``).

A problem object passed in supplies ``names``, ``free``, ``fixed``, ``fixed_values``, ``supg``, ``reactions``,
``surface``, ``residual``, ``supg_tau``, ``mass_matrix`` and ``factor`` (and, for the balances and the time loop,
the methods listed above ``dirichlet_tags``). Moved here from ``galerkin.species_transport`` (S0 of the 3D
registration) with the code unchanged: the 2D results are bitwise equal. The names the engines use carry no
underscore, so that they import them by name (galerkin's import rule); the 2D module keeps its old private names
as aliases.
"""

from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType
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
    """``c^a`` and its derivative; non-integer orders (>= 1) use ``c |c|^(a-1)``."""
    if a == 0:
        return np.ones_like(c), np.zeros_like(c)
    if a == int(a):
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
        if rel <= tolerance:
            return c, iteration, rel, J
        if iteration == NEWTON_MAX_ITERATIONS:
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
            raise SpeciesTransportConvergenceError(f"{what}: the line search found no decrease", history)
    raise SpeciesTransportConvergenceError(f"{what}: Newton did not reach {tolerance:g} in "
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

    ``reactions`` is a sequence of ``(stoichiometry {species: nu}, reversible)`` (volume and surface reactions
    alike); ``anchored`` the species that a boundary holds: a prescribed concentration or a mass transfer with
    k_m > 0. An advective outflow does not count: with zero diffusive flux on every edge without a condition, a
    constant solves the homogeneous problem at any velocity, because the entering fluid brings the unknown level
    with it (independent re-check, 2026-12-23). Two cases are found:

    - ``"no sink"``: a species that is not anchored and that no reaction consumes (nu < 0, or nu > 0 in a
      reversible reaction). Whatever enters it or is produced has nowhere to go: no steady state exists, and a
      solve drifts to an arbitrary level.
    - ``"conserved"``: a combination sum w_i c_i of species that are not anchored, with sum_i w_i nu_ij = 0 for
      every reaction j. Reactions do not change it and no boundary sets it, so its level is free (closed A <=> B
      is ``{A: 1, B: 1}``)."""
    out = []
    free = [n for n in names if n not in anchored]
    for n in free:
        consumed = any(nu.get(n, 0) < 0 or (nu.get(n, 0) > 0 and reversible) for nu, reversible in reactions)
        if not consumed:
            out.append(("no sink", {n: 1.0}))
    sinkless = {n for _, combo in out for n in combo}
    rest = [n for n in free if n not in sinkless]
    if rest:
        M = np.array([[float(nu.get(n, 0)) for n in rest] for nu, _ in reactions]).reshape(len(reactions), len(rest))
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
                         "reaction that consumes it, so a steady state does not exist")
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
    return [({n: float(v) for n, v in zip(problem.names, r.nu) if v}, r.reverse is not None) for r in rxs]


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
# ``element_names``, ``composition``, ``tags()``, ``velocity.kind``, ``natural_inflow(time)``, ``integral(c)``
# (int c_i over the domain), ``length()`` (the domain's size as a length) and ``closure_floor(value)`` (the
# smallest balance scale of a steady solve whose largest datum is ``value``).

def dirichlet_tags(problem):
    """Each prescribed dof assigned to one tag (the first, sorted), so corners are not counted twice."""
    owner = {}
    for (i, tag) in sorted(problem.dirichlet, key=lambda k: (k[0], str(k[1]))):
        nodes, _ = problem.dirichlet[(i, tag)]
        for n in nodes.tolist():
            owner.setdefault(i * problem.N + n, tag)
    return owner


def balance_tables(problem, residual, parts_list, weights, accumulation):
    """Species (and element) balance tables from all-dof residuals and per-stage integrals."""
    S, N = problem.S, problem.N
    owner = dirichlet_tags(problem)
    combined = {k: sum(w * parts[k] for w, parts in zip(weights, parts_list))
                for k in ("production", "source", "assembled_advection", "divergence_term")}
    tables = {}
    for i, name in enumerate(problem.names):
        diffusive = {}
        for dof, tag in owner.items():
            if dof // N == i:
                # at a prescribed dof the residual row is the consistent inward diffusive flow
                diffusive[tag] = diffusive.get(tag, 0.0) + float(residual[dof])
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


def steady_start(problem):
    """Newton's start for a steady solve: each species at the mean of its prescribed values, else of its bulk
    values (mass transfer), else, for a species that only fluxes reach, at the diffusion level q l / D (q the
    largest constant inward flux, l the domain's size as a length, ``problem.length()``: the square root of the area
    in 2D; D its largest diffusivity), else 0.

    A species held by fluxes alone has a singular linear operator at c = 0 when its consumption is of order 2 or
    more (2A -> 0 fed by a flux: the Jacobian's reaction part vanishes there), so it starts above 0 (independent
    review, 2026-12-23)."""
    c = np.zeros(problem.S * problem.N)
    length = problem.length()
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
    return c


def peclet_number(problem, c, time):
    _, pe = problem.supg_tau(c, time)
    return pe


def tr_bdf2_step(problem, c_n, t, h):
    """One TR-BDF2 step; returns the new state and the estimate, balance and Newton data."""
    beta = GAMMA * h / 2
    # SUPG's weight (tau and the weighting velocity) is evaluated from the step's start state with the velocity at
    # the middle of the step, and held for both stages and the mass matrix: the stage equations then combine into
    # the step's balance exactly, and the weight's change from step to step is centred, so a velocity that varies
    # in time keeps order 2 (at the step's start it fell to order 1 for u = 0.6 + 0.5 sin 6t; second review)
    tau = problem.frozen_supg(c_n, t + 0.5 * h) if problem.supg else None
    # stage 1 (trapezoidal to t + gamma h): M (c - c_n) + beta (F(c) + F(c_n)) = 0
    F_n, _, p_n = problem.residual(c_n, t, tau, want_jacobian=False, parts=True)
    s1 = Stage(problem, t + GAMMA * h, beta, c_n, extra=beta * F_n, tau=tau)
    c_g, it1, rel1, _ = newton(problem, s1, c_n, f"TR stage at t = {t:g} s")
    # stage 2 (BDF2 to t + h): M (c - a1 c_g + a0 c_n) + beta F(c) = 0
    ref = A1 * c_g - A0 * c_n
    s2 = Stage(problem, t + h, beta, ref, tau=tau)
    c_1, it2, rel2, J2 = newton(problem, s2, c_g, f"BDF2 stage at t = {t + h:g} s")
    M = problem.mass_matrix(tau, t + h)
    F_g, _, p_g = problem.residual(c_g, t + GAMMA * h, tau, want_jacobian=False, parts=True)
    F_1, _, p_1 = problem.residual(c_1, t + h, tau, want_jacobian=False, parts=True)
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


def solve(problem, *, time, time_stepping, relative_tolerance, concentration_tolerance, initial_concentration,
           state, transient_result, levels, stacklevel, closure_limit=STEADY_CLOSURE_LIMIT):
    """The steady solve or the time loop of an engine's public solve, from its checked problem.

    ``state(problem, c, balance, iterations, relative, pe)`` makes one state result, ``transient_result`` is the
    transient result class, ``levels`` the steady-level rule (looked up by the engine when it is called, so a
    test can switch it), ``stacklevel`` the warnings' level as the public solve would give it, and ``closure_limit``
    the engine's own ``STEADY_CLOSURE_LIMIT``, read when it calls (a change of the engine's public constant then
    takes effect, as it did before the move; review, 2026-12-23)."""
    stacklevel += 1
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
        found = levels(problem.names, steady_reactions(problem), steady_anchored(problem))
        if found:
            raise ValueError("steady solve: " + level_text(found) + "; give a prescribed concentration, a mass "
                             "transfer, or solve in time")
        stage = Stage(problem, 0.0)
        c, iterations, rel, _ = newton(problem, stage, steady_start(problem), "steady solve")
        F, _, parts = problem.residual(c, 0.0, stage.tau, want_jacobian=False, parts=True)
        balance = balance_tables(problem, F, [parts], [1.0], np.zeros(problem.S))
        scales = {}
        for name in problem.names:
            t = balance[name]
            # production, sources and diffusive (prescribed) inflows, not the advective terms: a level that nothing
            # fixes makes the advective terms as large as the drifted level, so they would hide the defect
            scales[name] = max([abs(v) for v in (*t["diffusive_inflow"].values(), t["production"], t["source"])],
                               default=0.0)
        # the largest term of any species, but at least D c of the data (``problem.closure_floor``; mol/s per metre
        # of depth in 2D): a problem at rest or at equilibrium has every term near 0
        data = [np.abs(v).max() for (_, _), (_, v) in problem.dirichlet.items()]
        data += [abs(cb) for (_, _), (_, cb) in problem.transfer.items()]
        floor = problem.closure_floor(max(data, default=0.0))
        scale = max(max(scales.values(), default=0.0), floor)
        for name in problem.names:
            closure = balance[name]["closure"]
            if abs(closure) > closure_limit * scale:
                raise SpeciesTransportConvergenceError(
                    f"steady solve: the balance of {name!r} does not close ({closure:.3g} against the largest balance "
                    f"term {scale:.3g}, above {closure_limit:g} of it): its level is not determined by the "
                    "problem", [rel])
        pe = peclet_number(problem, c, 0.0) if problem.velocity.kind != "none" else 0.0
        warn_peclet(problem, pe, stacklevel + 1)
        return state(problem, c, balance, iterations, rel, pe)
    times = np.asarray(time, dtype=float)
    if times.ndim != 1 or times.size < 2 or not np.all(np.isfinite(times)) or np.any(np.diff(times) <= 0):
        raise ValueError("time must be an increasing sequence of at least two finite times (s)")
    if time_stepping not in ("adaptive", "fixed"):
        raise ValueError('time_stepping must be "adaptive" or "fixed"')
    rtol = 1e-6 if relative_tolerance is None else real(relative_tolerance, "relative_tolerance", positive=True)
    atol = 1e-12 if concentration_tolerance is None else real(concentration_tolerance, "concentration_tolerance",
                                                               positive=True)
    c = initial_state(problem, initial_concentration, "initial_concentration")
    missing = [n for n in problem.names if not (isinstance(initial_concentration, Mapping) and n in initial_concentration)]
    if missing:
        warnings.warn(f"initial_concentration does not give {', '.join(missing)}: "
                      f"{'it starts' if len(missing) == 1 else 'they start'} at 0 mol/m^3", MissingInitialConcentrationWarning,
                      stacklevel=stacklevel)
    c[problem.fixed] = problem.fixed_values[problem.fixed]
    states = [state(problem, c, {}, 0, 0.0, 0.0)]
    totals = None
    sizes, accepted, rejected = [], 0, 0
    t = float(times[0])
    h = (times[1] - times[0]) * (1e-6 if time_stepping == "adaptive" else 1.0)
    for target in times[1:]:
        # an interval ends within 4 ulp of its output time. The test was once target * (1 - 1e-14), which is above a
        # negative target (the loop never ended for times below 0; independent review), then 1e-14 of the run's
        # span, which skipped a short interval in a long run (time = [0, 1e-3, 1, 1e12]: the first interval was
        # never stepped; review, 2026-12-23)
        while target - t > 4 * np.spacing(max(abs(target), abs(t))):
            if time_stepping == "fixed":
                h_step = target - t
            else:
                h_step = min(h, target - t)
            try:
                c_new, info = tr_bdf2_step(problem, c, t, h_step)
            except SpeciesTransportConvergenceError:
                if time_stepping == "fixed":
                    raise
                rejected += 1
                h = h_step / 2
                if h < 4 * np.spacing(max(abs(target), abs(t))):
                    raise
                continue
            if time_stepping == "adaptive":
                err = error_norm(problem, info["estimate"], c, c_new, rtol, atol)
                if not np.isfinite(err):
                    raise SpeciesTransportConvergenceError(f"the step from t = {t:g} s has a non-finite error "
                                                           "estimate", [err])
                factor = min(5.0, max(0.2, 0.9 * (err if err > 0 else 1e-300) ** (-1.0 / 3.0)))
                if err > 1.0:
                    rejected += 1
                    h = h_step * factor
                    if h < 4 * np.spacing(max(abs(target), abs(t))):
                        raise SpeciesTransportConvergenceError("the step size fell below its floor", [err])
                    continue
                clipped = h_step < h
                h = max(h, h_step * factor) if clipped else h_step * factor
            accepted += 1
            sizes.append(h_step)
            # a step to the output time lands on it: t + (target - t) can miss it by one ulp, and the loop would then
            # take a micro-step
            t = float(target) if h_step == target - t else t + h_step
            c = c_new
            totals = info["balance"] if totals is None else add_balance(totals, info["balance"])
            last = info
        pe = peclet_number(problem, c, t) if problem.velocity.kind != "none" else 0.0
        states.append(state(problem, c, last["balance"], last["iterations"], last["relative"], pe))
    warn_peclet(problem, max(s.maximum_cell_peclet_number for s in states), stacklevel + 1)
    return transient_result(time=times.copy(), states=tuple(states), step_sizes=np.array(sizes),
                            accepted_steps=accepted, rejected_steps=rejected, balance=MappingProxyType(totals or {}))
