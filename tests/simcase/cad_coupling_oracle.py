# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed forms and error bounds of the CAD stage 7b corpus (cad_coupling_cases.json): temperature tables,
the coupled Joule solve (electric <-> heat) and temperature-dependent and coupled thermo-elasticity, as
contract version 14 section 15 states them (R1 to R10).

SI units throughout (m, s, K, W, J, V, A, S/m, Pa). Each formula takes a dict of parameters and returns one
number; ``evaluate(name, params)`` is what the corpus names. A table is ``{"kelvin": [...], "values": [...]}``,
linear between its points (version 14 section 4). The coupled bar of R2 is solved here by its first integral,
a root finder and adaptive quadrature in double precision (scipy, 1e-13 relative); the slab of R8 reuses stage
6a's series and bounds (cad_physics_oracle) with the coupled capacity. Nothing here imports the solvers it checks."""
import math
from itertools import pairwise

from scipy import integrate, optimize

try:
    from . import cad_physics_oracle as slab
except ImportError:                      # run from this directory
    import cad_physics_oracle as slab

# ---- tables ----------------------------------------------------------------------------------------


def table_value(table, t):
    """The table's value at t (linear between points); t must lie within the table."""
    ks, vs = table["kelvin"], table["values"]
    if not ks[0] <= t <= ks[-1]:
        raise ValueError(f"{t} K is outside the table [{ks[0]}, {ks[-1]}]")
    for i in range(len(ks) - 1):
        if t <= ks[i + 1]:
            return vs[i] + (vs[i + 1] - vs[i]) * (t - ks[i]) / (ks[i + 1] - ks[i])
    return vs[-1]


def table_integral(table, a, b):
    """The exact integral of the piecewise-linear table from a to b (b < a gives the negative), both within
    the table: the trapezoid of each piece, split at the points between a and b."""
    if b < a:
        return -table_integral(table, b, a)
    cuts = [a] + [k for k in table["kelvin"] if a < k < b] + [b]
    return sum((table_value(table, x) + table_value(table, y)) / 2 * (y - x) for x, y in pairwise(cuts))


def thermal_strain(p):
    """R3, R4: the thermal strain int_{T_ref}^{T} alpha (a table, or a number times T - T_ref)."""
    a = p["alpha"]
    return a * (p["T"] - p["T_ref"]) if isinstance(a, (int, float)) else table_integral(a, p["T_ref"], p["T"])


def free_extension_mm(p):
    """R3: a free bar's extension over a length l_mm: thermal_strain l_mm."""
    return thermal_strain(p) * p["l_mm"]


def clamped_stress(p):
    """R4: a bar held axially at a uniform temperature, sides free, nu = 0: -E(T) int alpha (Pa)."""
    e = p["E"] if isinstance(p["E"], (int, float)) else table_value(p["E"], p["T"])
    return -e * thermal_strain(p)


def clamped_reaction(p):
    """R4: the axial reaction on the face held at x = 0: -stress A (N, positive along +x for compression)."""
    return -clamped_stress(p) * p["A"]


# ---- R5: a bar held at both ends with a linear temperature and E(T) --------------------------------


def _e_of_x(p, x):
    t = p["T1"] + (p["T2"] - p["T1"]) * x / p["L"]
    return table_value(p["E"], t)


def linear_e_force(p):
    """R5: N = -A alpha int_0^L (T(x) - T_ref) dx / int_0^L dx / E(T(x)), T linear from T1 to T2 and E(T)
    linear on the range (one table piece), so 1/E integrates to L ln(E2 / E1) / (E2 - E1) (N)."""
    e1, e2 = _e_of_x(p, 0.0), _e_of_x(p, p["L"])
    inv = p["L"] / e1 if e1 == e2 else p["L"] * math.log(e2 / e1) / (e2 - e1)
    mean_rise = (p["T1"] + p["T2"]) / 2 - p["T_ref"]
    return -p["A"] * p["alpha"] * mean_rise * p["L"] / inv


def linear_e_reaction(p):
    """R5: the axial reaction on the face held at x = 0, -N (N)."""
    return -linear_e_force(p)


def linear_e_reaction_bound(p):
    """R5's bound: the tetrahedra take E at their mean temperature, so the compliance int dx / E is a
    midpoint rule over elements of size c h along x, relative error at most (c h)^2 / 24 int |(1/E)''| dx /
    int dx / E, with (1/E)'' = 2 E'^2 / E^3 for E linear in x; times |N| and the margin (N)."""
    e1, e2 = _e_of_x(p, 0.0), _e_of_x(p, p["L"])
    de = (e2 - e1) / p["L"]
    n = 400
    xs = [p["L"] * (i + 0.5) / n for i in range(n)]
    curv = sum(2 * de * de / _e_of_x(p, x) ** 3 for x in xs) * p["L"] / n
    inv = sum(1 / _e_of_x(p, x) for x in xs) * p["L"] / n
    return p["margin"] * abs(linear_e_force(p)) * (p["c"] * p["h"]) ** 2 / 24 * curv / inv


# ---- R1: an insulated bar with a linear sigma(T), transient -----------------------------------------


def _r1(p):
    """P0 = sigma0 A dV^2 / L (W), gamma (1/K) and C = rho_c V (J/K)."""
    return p["sigma0"] * p["A"] * p["dV"] ** 2 / p["L"], p["gamma"], p["rho_c"] * p["vol"]


def uniform_joule_temperature(p):
    """R1: theta(t) = (exp(gamma P0 t / C) - 1) / gamma; T0 + theta (K)."""
    p0, g, c = _r1(p)
    return p["T0"] + math.expm1(g * p0 * p["t"] / c) / g


def uniform_joule_be_temperature(p):
    """R1 under backward Euler with the coupled iteration converged (sigma at the new temperature): C
    (theta_{n+1} - theta_n) / dt = P0 (1 + gamma theta_{n+1}), from theta_0 = 0 over `steps` steps to t;
    the space error is zero (the temperature stays uniform), so this is the run's value (K)."""
    p0, g, c = _r1(p)
    dt = p["t"] / p["steps"]
    r = p0 * dt / c
    theta = 0.0
    for _ in range(p["steps"]):
        theta = (theta + r) / (1 - g * r)
    return p["T0"] + theta


def uniform_joule_current(p):
    """R1: I = sigma0 (1 + gamma theta) A dV / L at the temperature T (A)."""
    return p["sigma0"] * (1 + p["gamma"] * (p["T"] - p["T0"])) * p["A"] * p["dV"] / p["L"]


# ---- R2: a steady bar with both ends held, linear sigma(T) ------------------------------------------


def _dx_ds(j, tm, k, s0, g):
    """dx/ds = 2 theta_m s / theta'(theta) at theta = theta_m (1 - s^2), written with log1p and s^2 divided
    out, so that it stays exact as s -> 0 (where it tends to 2 theta_m / sqrt(2 J^2 theta_m / (sigma0 k (1 +
    gamma theta_m))))."""
    def dx(s):
        th = tm * (1 - s * s)
        u = 1 + g * th
        per_s2 = math.log1p(g * tm * s * s / u) / (s * s) if s > 0 else g * tm / (1 + g * tm)
        return 2 * tm / math.sqrt(2 * j * j / (s0 * g * k) * per_s2)
    return dx


def _quad(f, a, b):
    return integrate.quad(f, a, b, epsabs=0, epsrel=1e-13, limit=200)[0]


def _r2_solution(p):
    """J (A/m^2) and theta_m (K) of R2 from (k/2) theta'^2 = (J^2 / (sigma0 gamma)) ln((1 + gamma theta_m) /
    (1 + gamma theta)): L/2 = int_0^theta_m dtheta / theta' and dV = 2 int_0^theta_m J / sigma(theta) /
    theta' dtheta, with theta = theta_m (1 - s^2) to remove the square-root end point."""
    k, s0, g, length, dv = (p[n] for n in ("k", "sigma0", "gamma", "L", "dV"))
    j0 = s0 * dv / length
    t0 = j0 * j0 * length ** 2 / (8 * k * s0)

    def equations(v):
        j, tm = v[0] * j0, v[1] * t0
        dx = _dx_ds(j, tm, k, s0, g)
        half = _quad(dx, 0, 1)
        drop = 2 * _quad(lambda s: j / (s0 * (1 + g * tm * (1 - s * s))) * dx(s), 0, 1)
        return [half / (length / 2) - 1, drop / dv - 1]

    sol = optimize.root(equations, [1.0, 1.0], method="hybr", options={"xtol": 1e-15})
    # xtol = 1e-15 is about 4.5 machine epsilons: with the last bits of log1p and quad differing between
    # platforms, hybr may stop with status 3 ("no further improvement is possible") at the same root
    # instead of status 1. Either is accepted; the residual gate decides.
    assert sol.status in (1, 3) and max(abs(r) for r in equations(sol.x)) < 1e-13, sol
    return float(sol.x[0] * j0), float(sol.x[1] * t0)


def coupled_bar_current(p):
    """R2: I = J A (A)."""
    j, _ = _r2_solution(p)
    return j * p["A"]


def coupled_bar_midpoint_temperature(p):
    """R2: T0 + theta_m, the temperature at x = L/2 (K)."""
    _, tm = _r2_solution(p)
    return p["T0"] + tm


def coupled_bar_profile(p):
    """R2: the temperature T(x) (K) at p["x"] (m), from x(theta) = int_0^theta dtheta / theta' inverted by a
    bracketing root finder (symmetric about L/2)."""
    j, tm = _r2_solution(p)
    length = p["L"]
    x = min(p["x"], length - p["x"])
    if x <= 0:
        return p["T0"]
    if x >= length / 2:
        return p["T0"] + tm
    dx = _dx_ds(j, tm, p["k"], p["sigma0"], p["gamma"])
    th = optimize.brentq(lambda th: _quad(dx, math.sqrt(1 - th / tm), 1) - x, 0.0, tm, xtol=1e-14 * tm, rtol=1e-15)
    return p["T0"] + th


def coupled_bar_temperature_bound(p):
    """R2's temperature bound at element size h: twice P1's interpolation error of the profile's parabola,
    q h^2 / (8 k) with q = J^2 / sigma(theta_m), the largest heat density (stage 6a's EJ2 basis) (K)."""
    j, tm = _r2_solution(p)
    q = j * j / (p["sigma0"] * (1 + p["gamma"] * tm))
    return p["margin"] * q * p["h"] ** 2 / (8 * p["k"])


def coupled_bar_current_bound(p):
    """R2's current bound at element size h: a temperature error e (coupled_bar_temperature_bound) moves sigma
    by |gamma| e / (1 + gamma theta) relative at most, and the elements take sigma at their mean temperature, a
    midpoint rule of int dx / sigma over elements of size c h: (c h)^2 / 24 int |(1/sigma)''| dx / int dx /
    sigma; the sum times I and the margin (A)."""
    j, tm = _r2_solution(p)
    s0, g, k = p["sigma0"], p["gamma"], p["k"]
    e_t = coupled_bar_temperature_bound(p) / p["margin"]
    rel_t = abs(g) * e_t / min(1.0, 1 + g * tm)
    dx = _dx_ds(j, tm, k, s0, g)

    def curvature(s):                  # |(1/sigma)''| at theta = theta_m (1 - s^2), along x
        th = tm * (1 - s * s)
        u = 1 + g * th
        slope2 = 2 * j * j / (s0 * g * k) * math.log1p(g * tm * s * s / u)
        second = -j * j / (s0 * u * k)                     # k theta'' = -J^2 / sigma
        return abs((2 * g * g * slope2 / u ** 3 - g * second / u ** 2) / s0)

    curv = 2 * _quad(lambda s: curvature(s) * dx(s), 0, 1)
    inv = 2 * _quad(lambda s: dx(s) / (s0 * (1 + g * tm * (1 - s * s))), 0, 1)
    rel_q = (p["c"] * p["h"]) ** 2 / 24 * curv / inv
    return p["margin"] * j * p["A"] * (rel_t + rel_q)


# ---- R7 to R9: coupled thermo-elasticity ------------------------------------------------------------


def beta(p):
    """beta = E alpha / (1 - 2 nu) (Pa/K)."""
    return p["E"] * p["alpha"] / (1 - 2 * p["nu"])


def p_wave_modulus(p):
    """lambda + 2 mu = E (1 - nu) / ((1 + nu) (1 - 2 nu)) (Pa)."""
    return p["E"] * (1 - p["nu"]) / ((1 + p["nu"]) * (1 - 2 * p["nu"]))


def strain_capacity(p):
    """rho_c_eps = rho_c - 3 T0 alpha beta, the capacity at constant strain (J/(m^3 K))."""
    return p["rho_c"] - 3 * p["T0"] * p["alpha"] * beta(p)


def uniaxial_capacity(p):
    """R8: C = rho_c_eps + T0 beta^2 / (lambda + 2 mu) (J/(m^3 K))."""
    return strain_capacity(p) + p["T0"] * beta(p) ** 2 / p_wave_modulus(p)


def coupling_number(p):
    """delta = T0 beta^2 / (rho_c_eps (lambda + 2 mu))."""
    return p["T0"] * beta(p) ** 2 / (strain_capacity(p) * p_wave_modulus(p))


def free_heating_temperature(p):
    """R7: a free body heated by q from T0: T0 + q t / rho_c (K), as uncoupled."""
    return p["T0"] + p["q"] * p["t"] / p["rho_c"]


def held_heating_temperature(p):
    """R9: every displacement held: T0 + q t / rho_c_eps (K)."""
    return p["T0"] + p["q"] * p["t"] / strain_capacity(p)


def free_thermoelastic_rate(p):
    """R7: the thermoelastic heat over the body, -T0 beta tr(eps') V = -3 T0 alpha beta q V / rho_c (W)."""
    return -3 * p["T0"] * p["alpha"] * beta(p) * p["q"] * p["vol"] / p["rho_c"]


def free_stored_heat(p):
    """R7: the stored heat with the equation's capacity, rho_c_eps V theta (J)."""
    return strain_capacity(p) * p["vol"] * (free_heating_temperature(p) - p["T0"])


def held_stored_heat(p):
    """R9: rho_c_eps V theta = q V t (J)."""
    return strain_capacity(p) * p["vol"] * (held_heating_temperature(p) - p["T0"])


def held_stress(p):
    """R9: every strain zero, so each normal stress is -beta theta (Pa)."""
    return -beta(p) * (held_heating_temperature(p) - p["T0"])


def uniaxial_end_temperature(p):
    """R8: stage 6a's slab series at x = L with the capacity C (K)."""
    return slab.slab_temperature({**p, "rho_c": uniaxial_capacity(p), "x": p["L"]})


def uniaxial_end_displacement_mm(p):
    """R8: u(L) = beta / (lambda + 2 mu) int_0^L theta dx, the integral from the slab's stored heat with C (mm)."""
    c = uniaxial_capacity(p)
    q = slab.slab_stored_heat({**p, "rho_c": c})
    return 1e3 * beta(p) / p_wave_modulus(p) * q / (c * p["A"])


def uniaxial_end_temperature_bound(p):
    """R8: stage 6a's slab_temperature_bound with the capacity C (K)."""
    return slab.slab_temperature_bound({**p, "rho_c": uniaxial_capacity(p), "x": p["L"]})


def uniaxial_end_displacement_bound(p):
    """R8: stage 6a's slab_stored_heat_bound with C, as a displacement (mm)."""
    c = uniaxial_capacity(p)
    return 1e3 * beta(p) / p_wave_modulus(p) * slab.slab_stored_heat_bound({**p, "rho_c": c}) / (c * p["A"])


FORMULAS = {f.__name__: f for f in (
    thermal_strain, free_extension_mm, clamped_stress, clamped_reaction, linear_e_force, linear_e_reaction,
    linear_e_reaction_bound, uniform_joule_temperature, uniform_joule_be_temperature, uniform_joule_current,
    coupled_bar_current, coupled_bar_midpoint_temperature, coupled_bar_profile, coupled_bar_temperature_bound,
    coupled_bar_current_bound, beta, p_wave_modulus, strain_capacity, uniaxial_capacity, coupling_number,
    free_heating_temperature, held_heating_temperature, free_thermoelastic_rate, free_stored_heat,
    held_stored_heat, held_stress, uniaxial_end_temperature, uniaxial_end_displacement_mm,
    uniaxial_end_temperature_bound, uniaxial_end_displacement_bound)}


def evaluate(name, params):
    return FORMULAS[name](params)
