# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed forms and error bounds of the CAD stage 6a corpus (cad_physics_cases.json): transient
conduction, electric conduction and Joule heating on CAD models.

SI units throughout (m, s, K, W, J, V, A, S/m). Each formula takes a dict of parameters and returns
one number; ``evaluate(name, params)`` is what the corpus names. The bound functions give the
first-order discretization errors the corpus's tolerances are built from (backward Euler in time, P1
in space), so every registered bound can be recomputed from its parameters. Nothing here imports
the solvers it checks."""
import math

# ---- transient conduction ------------------------------------------------------------------------


def _slab_modes(p, count):
    """Modes of a slab 0 <= x <= L held at T1 at x = 0 and insulated at x = L, from T0: theta =
    (T - T1) / (T0 - T1) = sum_n (2 / mu_n) sin(mu_n x / L) exp(-mu_n^2 alpha t / L^2), mu_n = (2n + 1) pi / 2."""
    alpha = p["k"] / p["rho_c"]
    for n in range(count):
        mu = (2 * n + 1) * math.pi / 2
        yield mu, mu * mu * alpha / (p["L"] ** 2)


def slab_temperature(p):
    """Slab (k, rho_c, thickness L) from T0, its face x = 0 held at T1 from t = 0, x = L insulated:
    T(x, t) = T1 + (T0 - T1) sum_n (2 / mu_n) sin(mu_n x / L) exp(-lambda_n t) (K), summed until the
    terms are below 1e-16 of the leading one (at least 200 terms)."""
    theta = 0.0
    for mu, lam in _slab_modes(p, 2000):
        term = 2 / mu * math.sin(mu * p["x"] / p["L"]) * math.exp(-lam * p["t"])
        theta += term
        if mu > 200 * math.pi and abs(term) < 1e-17:
            break
    return p["T1"] + (p["T0"] - p["T1"]) * theta


def slab_stored_heat(p):
    """Heat taken in by slab_temperature's slab of face area A by time t: rho_c A L (T1 - T0)
    (1 - sum_n (2 / mu_n^2) exp(-lambda_n t)) (J)."""
    rest = sum(2 / (mu * mu) * math.exp(-lam * p["t"]) for mu, lam in _slab_modes(p, 20000))
    return p["rho_c"] * p["A"] * p["L"] * (p["T1"] - p["T0"]) * (1 - rest)


def semi_infinite_temperature(p):
    """Semi-infinite solid (k, rho_c) from T0, its face held at T1 from t = 0: T(x, t) = T1 + (T0 - T1)
    erf(x / (2 sqrt(alpha t))) (K)."""
    alpha = p["k"] / p["rho_c"]
    return p["T1"] + (p["T0"] - p["T1"]) * math.erf(p["x"] / (2 * math.sqrt(alpha * p["t"])))


def semi_infinite_heat(p):
    """Heat that semi_infinite_temperature's face of area A has let in by time t: 2 k (T1 - T0) A
    sqrt(t / (pi alpha)) (J)."""
    alpha = p["k"] / p["rho_c"]
    return 2 * p["k"] * (p["T1"] - p["T0"]) * p["A"] * math.sqrt(p["t"] / (math.pi * alpha))


def lumped_temperature(p):
    """A body of volume V and surface A convecting (coefficient h_c to T_inf) from T0, uniform inside
    (Biot number much below 1): T(t) = T_inf + (T0 - T_inf) exp(-h_c A t / (rho_c V)) (K)."""
    return p["T_inf"] + (p["T0"] - p["T_inf"]) * math.exp(-p["h_c"] * p["A"] * p["t"] / (p["rho_c"] * p["V"]))


def lumped_time_constant(p):
    """rho_c V / (h_c A) (s)."""
    return p["rho_c"] * p["V"] / (p["h_c"] * p["A"])


def biot_number(p):
    """h_c l / k with l a length of the body (dimensionless)."""
    return p["h_c"] * p["l"] / p["k"]


# ---- electric conduction and Joule heating --------------------------------------------------------


def bar_resistance(p):
    """A prism of length L and cross-section A between two terminal faces: L / (sigma A) (ohm)."""
    return p["L"] / (p["sigma"] * p["A"])


def bar_current(p):
    """bar_resistance's prism at a potential difference V: V sigma A / L (A)."""
    return p["V"] / bar_resistance(p)


def joule_power(p):
    """V^2 / R = I^2 R in bar_resistance's prism (W)."""
    return p["V"] ** 2 / bar_resistance(p)


def joule_density(p):
    """sigma (V / L)^2 in a prism with a uniform field (W/m^3)."""
    return p["sigma"] * (p["V"] / p["L"]) ** 2


def bar_potential(p):
    """The potential at distance x from the terminal at V along the prism: V (1 - x / L) (V)."""
    return p["V"] * (1 - p["x"] / p["L"])


def joule_bar_temperature(p):
    """Steady Joule heating in the prism, both terminal faces at T0, the other faces insulated:
    T(x) = T0 + q x (L - x) / (2 k), q = joule_density (K)."""
    return p["T0"] + joule_density(p) * p["x"] * (p["L"] - p["x"]) / (2 * p["k"])


def joule_bar_end_rate(p):
    """The heat each terminal face of joule_bar_temperature's prism lets out: q A L / 2 (W)."""
    return joule_density(p) * p["A"] * p["L"] / 2


def joule_adiabatic_temperature(p):
    """The prism with every face insulated, from T0: uniform T0 + q t / rho_c (K)."""
    return p["T0"] + joule_density(p) * p["t"] / p["rho_c"]


def series_resistance(p):
    """Two prisms of one cross-section A in series: L1 / (sigma1 A) + L2 / (sigma2 A) (ohm)."""
    return p["L1"] / (p["sigma1"] * p["A"]) + p["L2"] / (p["sigma2"] * p["A"])


def series_current(p):
    """V / series_resistance (A)."""
    return p["V"] / series_resistance(p)


def series_interface_potential(p):
    """The potential of the interface of series_resistance's prisms, the first one's far terminal at V
    and the second's at 0: V L2 / (sigma2 A series_resistance) (V)."""
    return p["V"] * p["L2"] / (p["sigma2"] * p["A"] * series_resistance(p))


def cylinder_resistance(p):
    """A cylinder of radius r and length L between its end discs: L / (sigma pi r^2) (ohm)."""
    return p["L"] / (p["sigma"] * math.pi * p["r"] ** 2)


def cylinder_current(p):
    """V / cylinder_resistance (A)."""
    return p["V"] / cylinder_resistance(p)


def product(p):
    """p["a"] * p["b"] (for a quantity that scales another, e.g. a current that doubles)."""
    return p["a"] * p["b"]


# ---- first-order discretization errors (the bases of the corpus's bounds) -----------------------


def be_factor(lam, t, dt):
    """Backward Euler's factor on a mode exp(-lam t) after t / dt steps: (1 + lam dt)^(-t/dt)."""
    return math.exp(-(t / dt) * math.log1p(lam * dt))


def p1_mode_rel_error(lam, t, h, c):
    """P1 with consistent capacity raises an eigenvalue by about lam (c h)^2 / 12 relative (c h the
    element size along the mode's gradient; 1D, first order), so exp(-lam_h t) is lower than exp(-lam t)
    by about lam^2 (c h)^2 t / 12 relative, and never by more than all of it."""
    return min(1.0, lam * lam * (c * h) ** 2 * t / 12)


def mode_error(lam, t, dt, h, c):
    """The error of one mode exp(-lam t) under backward Euler (exact factor) on P1 (first order), as a
    multiple of the mode's initial amplitude: |be_factor - exp(-lam t)| + exp(-lam t) p1_mode_rel_error."""
    exact = math.exp(-lam * t)
    return abs(be_factor(lam, t, dt) - exact) + exact * p1_mode_rel_error(lam, t, h, c)


def slab_temperature_bound(p):
    """A bound on the error of slab_temperature at (x, t) by backward Euler with step dt on P1 of size
    h: the sum over modes of |2 / mu_n sin(mu_n x / L)| mode_error, times |T0 - T1| and the margin, in K;
    c > 1 allows for an unstructured mesh's elements across the slab (the corpus writes c and the
    margin with their reasons)."""
    total = sum(abs(2 / mu * math.sin(mu * p["x"] / p["L"])) * mode_error(lam, p["t"], p["dt"], p["h"], p["c"])
                for mu, lam in _slab_modes(p, 400))
    return p["margin"] * abs(p["T0"] - p["T1"]) * total


def slab_stored_heat_bound(p):
    """As slab_temperature_bound for slab_stored_heat (each mode's weight 2 / mu_n^2), in J."""
    total = sum(2 / (mu * mu) * mode_error(lam, p["t"], p["dt"], p["h"], p["c"]) for mu, lam in _slab_modes(p, 400))
    return p["margin"] * p["rho_c"] * p["A"] * p["L"] * abs(p["T1"] - p["T0"]) * total


def lumped_temperature_bound(p):
    """A bound on the error of lumped_temperature against a run of the full body: the lumped model's own
    error (the slowest mode's rate is h_c A / (rho_c V) (1 - O(Bi)): at most Bi / 3 relative on the
    rate, Bi with the body's largest half-dimension l, since the slab's m^2 = Bi - Bi^2/3 + 4 Bi^3/45 - ...;
    so exp(Bi lam t / 3) - 1 relative on exp(-lam t)) plus
    backward Euler's (be_factor against exp(-lam t)), times |T0 - T_inf| and the margin, in K."""
    lam = 1 / lumped_time_constant(p)
    exact = math.exp(-lam * p["t"])
    model = exact * math.expm1(biot_number(p) / 3 * lam * p["t"])
    return p["margin"] * abs(p["T0"] - p["T_inf"]) * (model + abs(be_factor(lam, p["t"], p["dt"]) - exact))


FORMULAS = {f.__name__: f for f in (
    slab_temperature, slab_stored_heat, semi_infinite_temperature, semi_infinite_heat, lumped_temperature,
    lumped_time_constant, biot_number, bar_resistance, bar_current, joule_power, joule_density, bar_potential,
    joule_bar_temperature, joule_bar_end_rate, joule_adiabatic_temperature, series_resistance, series_current,
    series_interface_potential, cylinder_resistance, cylinder_current, product, slab_temperature_bound,
    slab_stored_heat_bound, lumped_temperature_bound)}


def evaluate(name, params):
    return FORMULAS[name](params)
