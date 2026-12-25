# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The made-up lithium-ion cell of the P2D validation and its independent references (D1-D6).

The parameter set is made up for these tests: values of a plausible size, none taken from a published set
(each value was compared with PyBaMM's Chen2020 and Marquis2019 files and differs from the same
quantity there; only T = 298.15 K, the standard 25 degC, is common). Reasons: a negative electrode with somewhat more
pore space (porosity 0.33) and 10 % binder and additive (active fraction 0.57); solid conductivities of the usual order
for graphite (150 S/m) and for an oxide conducting through its carbon (4 S/m); Bruggeman exponents above the spherical
1.5 (1.7 for flake graphite, 1.6 for the separator and the oxide); a 1.2 mol/L electrolyte. The other values (thicknesses,
radii, c_max, D_s, rate constants, initial stoichiometries, the OCP forms, the electrolyte laws, t+ = 0.3) are round
values chosen for distinct electrodes, so that a swapped or dropped term shows. The references are coded here
from their derivations (docs/packages/galerkin/lithium_ion.md), not from the engine: D1 the sphere with a constant
surface flux (eigenfunction series), D2 the single-particle model, D3 Newman-Tobias with linear kinetics and D3b the
same two potential problems with Butler-Volmer kinetics solved by scipy's solve_bvp, D4 the steady electrolyte with a
uniform reaction, D5 one cosine mode at zero current (continuous and discrete-exact), D5b the diffusion potential at
zero current, D6 the rest after a discharge.
"""
import functools
import math

import numpy as np
from scipy.integrate import solve_bvp
from scipy.optimize import brentq

from galerkin import lithium_ion as li

F, RG = li.FARADAY_CONSTANT, li.MOLAR_GAS_CONSTANT
T = 298.15
C_REF = 1000.0        # the reference concentration of the made-up electrolyte laws, mol/m^3
C0 = 1200.0           # the initial electrolyte concentration, mol/m^3
ONE_C = 25.0          # the set's "1C" label, A/m^2
#: the usable capacity, C/m^2: F eps_s,n L_n c_max,n theta_n,0 (the negative electrode limits)
USABLE = F * 0.57 * 80e-6 * 30000.0 * 0.8
CUT_OFF = 3.0

NEG = dict(thickness=80e-6, particle_radius=6e-6, porosity=0.33, active_material_volume_fraction=0.57,
           bruggeman_exponent=1.7, electrical_conductivity=150.0, maximum_concentration=30000.0,
           diffusion_coefficient=2e-14, intercalation_rate_constant=2e-6, initial_electrode_stoichiometry=0.8)
POS = dict(thickness=70e-6, particle_radius=4e-6, porosity=0.35, active_material_volume_fraction=0.55,
           bruggeman_exponent=1.6, electrical_conductivity=4.0, maximum_concentration=50000.0,
           diffusion_coefficient=1e-14, intercalation_rate_constant=1e-6, initial_electrode_stoichiometry=0.4)
SEP = dict(thickness=20e-6, porosity=0.45, bruggeman_exponent=1.6)


def u_neg(th):
    return 0.2 - 0.1 * th + 0.05 * np.log((1 - th) / th)


def u_pos(th):
    return 4.0 - 0.6 * th + 0.05 * np.log((1 - th) / th)


def du_neg(th):
    return -0.1 - 0.05 / (1 - th) - 0.05 / th


def du_pos(th):
    return -0.6 - 0.05 / (1 - th) - 0.05 / th


def d_e(c):
    return 2.5e-10 * np.exp(-0.6 * (c / C_REF - 1.0))


def kappa(c):
    return 1.2 * (c / C_REF) * np.exp(1.0 - c / C_REF)


def chi(c):
    return 1.0 + 0.6 * c / C_REF


def laws(lam=1.0, constant_d=False, unit_chi=False):
    rng = (0.0, 1e5)
    dl = lam * 2.5e-10 if constant_d else li.ConcentrationLaw(
        lambda c: lam * d_e(c), rng, lambda c: lam * d_e(c) * (-0.6 / C_REF))
    kl = li.ConcentrationLaw(lambda c: lam * kappa(c), rng,
                             lambda c: lam * 1.2 * np.exp(1.0 - c / C_REF) * (1.0 - c / C_REF) / C_REF)
    xl = 1.0 if unit_chi else li.ConcentrationLaw(chi, rng, lambda c: np.full_like(c, 0.6 / C_REF))
    return dl, kl, xl


def cell(lam=1.0, constant_d=False, unit_chi=False, uniform_eps=False, neg=None, pos=None, sep=None,
         electrolyte=None, temperature=T, swap_ocp=False):
    """The made-up cell; ``lam`` multiplies kappa, D_e and both sigma (the "lambda-scaled" variant)."""
    n, p, s = dict(NEG), dict(POS), dict(SEP)
    n["electrical_conductivity"] *= lam
    p["electrical_conductivity"] *= lam
    if uniform_eps:
        for d in (n, p, s):
            d["porosity"] = 0.4
            d["bruggeman_exponent"] = 1.6
    n.update(neg or {})
    p.update(pos or {})
    s.update(sep or {})
    ocp_n, ocp_p = ((u_pos, du_pos), (u_neg, du_neg)) if swap_ocp else ((u_neg, du_neg), (u_pos, du_pos))
    dl, kl, xl = laws(lam, constant_d, unit_chi)
    el = dict(initial_concentration=C0, transference_number=0.3, diffusion_coefficient=dl,
              electrical_conductivity=kl, thermodynamic_factor=xl)
    el.update(electrolyte or {})
    return li.Cell(negative_electrode=li.Electrode(**n, open_circuit_potential=ocp_n),
                   separator=li.Separator(**s), positive_electrode=li.Electrode(**p, open_circuit_potential=ocp_p),
                   electrolyte=li.Electrolyte(**el), temperature=temperature)


def level(m):
    return (8 * m, 2 * m, 7 * m)


def graded(first, ratio, until, step, end):
    """Geometric steps from ``first`` with ``ratio`` up to ``until``, then uniform ``step`` to ``end``."""
    t = [0.0]
    dt = first
    while t[-1] + dt < until:
        t.append(t[-1] + dt)
        dt *= ratio
    t.append(until)
    n = int(round((end - until) / step))
    return np.concatenate([t, until + step * np.arange(1, n + 1)])


def halved(times):
    """The same grid with every step cut in two."""
    t = np.asarray(times)
    return np.sort(np.concatenate([t, 0.5 * (t[1:] + t[:-1])]))


def ocv(th_n=NEG["initial_electrode_stoichiometry"], th_p=POS["initial_electrode_stoichiometry"]):
    return u_pos(th_p) - u_neg(th_n)


def area(e):
    return 3.0 * e["active_material_volume_fraction"] / e["particle_radius"]


def j0_of(e, cs, ce=C0):
    return e["intercalation_rate_constant"] * np.sqrt(ce * cs * (e["maximum_concentration"] - cs))


# -- D1: sphere, constant surface flux ------------------------------------------------------------------------------

@functools.lru_cache(maxsize=1)
def sphere_roots(n=4000):
    """The first n positive roots of tan(lam) = lam."""
    f = lambda x: math.sin(x) - x * math.cos(x)
    return np.array([brentq(f, k * math.pi + 1e-9, k * math.pi + 0.5 * math.pi - 1e-12) for k in range(1, n + 1)])


def sphere_surface(t, radius, diffusivity, c0, flux):
    """D1 at r = R: c0 - (q R/D) [3 tau + 1/5 - 2 sum exp(-lam^2 tau)/lam^2], tau = D t / R^2."""
    lam = sphere_roots()
    tau = diffusivity * np.asarray(t, float) / radius ** 2
    s = np.array([np.sum(np.exp(-lam ** 2 * x) / lam ** 2) for x in np.ravel(tau)]).reshape(np.shape(tau))
    return c0 - flux * radius / diffusivity * (3.0 * tau + 0.2 - 2.0 * s)


def sphere_profile(t, rho, radius, diffusivity, c0, flux):
    """D1 at r = rho R (rho in (0, 1]; the centre by its limit)."""
    lam = sphere_roots()
    tau = diffusivity * t / radius ** 2
    rho = np.asarray(rho, float)
    out = np.empty_like(rho)
    for i, x in enumerate(rho):
        shape = (np.sin(lam * x) / (x * lam ** 2 * np.sin(lam))) if x > 0 else (lam / (lam ** 2 * np.sin(lam)))
        out[i] = c0 - flux * radius / diffusivity * (3 * tau + 0.5 * x ** 2 - 0.3
                                                      - 2.0 * np.sum(shape * np.exp(-lam ** 2 * tau)))
    return out


# -- D2: single-particle model ---------------------------------------------------------------------------------------

def spm_voltage(t, current):
    """D2: uniform reaction, c_e = c_e,0, each electrode one particle by D1."""
    jn = current / (area(NEG) * NEG["thickness"])
    jp = -current / (area(POS) * POS["thickness"])
    cn = sphere_surface(t, NEG["particle_radius"], NEG["diffusion_coefficient"],
                        NEG["initial_electrode_stoichiometry"] * NEG["maximum_concentration"], jn / F)
    cp = sphere_surface(t, POS["particle_radius"], POS["diffusion_coefficient"],
                        POS["initial_electrode_stoichiometry"] * POS["maximum_concentration"], jp / F)
    f2 = 2 * RG * T / F
    return (u_pos(cp / POS["maximum_concentration"]) - u_neg(cn / NEG["maximum_concentration"])
            - f2 * (np.arcsinh(current / (2 * area(POS) * POS["thickness"] * j0_of(POS, cp)))
                    + np.arcsinh(current / (2 * area(NEG) * NEG["thickness"] * j0_of(NEG, cn)))))


# -- D3, D3b: the potential problem at t = 0 ------------------------------------------------------------------------

def _kappa_eff(d):
    return kappa(C0) * d["porosity"] ** d["bruggeman_exponent"]


def newman_tobias(e):
    """D3, one electrode: L/(kappa + sigma) [1 + (2 + (kappa/sigma + sigma/kappa) cosh nu)/(nu sinh nu)]."""
    f = F / (RG * T)
    L, s, k = e["thickness"], e["electrical_conductivity"], _kappa_eff(e)
    i0 = j0_of(e, e["initial_electrode_stoichiometry"] * e["maximum_concentration"])
    nu = L * math.sqrt(area(e) * i0 * f * (1 / k + 1 / s))
    return L / (k + s) * (1 + (2 + (k / s + s / k) * math.cosh(nu)) / (nu * math.sinh(nu)))


def cell_resistance(sep=SEP, neg=NEG, pos=POS):
    return newman_tobias(neg) + sep["thickness"] / _kappa_eff(sep) + newman_tobias(pos)


def _electrode_bvp(e, current, linear, which):
    f = F / (RG * T)
    L, s, k, a = e["thickness"], e["electrical_conductivity"], _kappa_eff(e), area(e)
    i0 = j0_of(e, e["initial_electrode_stoichiometry"] * e["maximum_concentration"])
    jf = (lambda eta: i0 * f * eta) if linear else (lambda eta: 2 * i0 * np.sinh(0.5 * f * eta))
    sign = 1.0 if which == "negative" else -1.0

    # xi from the separator face (0) into the electrode (L); y = (i_e, eta)
    def rhs(xi, y):
        ie, eta = y
        return np.vstack([-sign * a * jf(eta), -sign * (-(current - ie) / s + ie / k)])

    def bc(ya, yb):
        return np.array([ya[0] - current, yb[0]])

    xi = np.linspace(0, L, 401)
    sol = solve_bvp(rhs, bc, xi, np.vstack([current * (1 - xi / L), np.zeros_like(xi)]), tol=1e-9,
                    max_nodes=500000)
    assert sol.success, sol.message
    xx = np.linspace(0, L, 40001)
    ie, eta = sol.sol(xx)
    return eta[0], np.trapezoid((current - ie) / s, xx)


def bvp_voltage(current, linear=False):
    """D3b (or D3 with ``linear``): V(0+) from two electrode BVPs and the separator's Ohmic drop."""
    en, on = _electrode_bvp(NEG, current, linear, "negative")
    ep, op = _electrode_bvp(POS, current, linear, "positive")
    return ocv() + ep - en - current * SEP["thickness"] / _kappa_eff(SEP) - on - op


# -- D4: steady electrolyte, uniform reaction, constant D -----------------------------------------------------------

def steady_electrolyte(x, current, diffusivity=2.5e-10):
    """D4: c(x) - c_e,0 of the quasi-steady electrolyte (the lambda -> infinity limit, multiplied by lambda)."""
    G = (1 - 0.3) * current / F
    Ln, Ls, Lp = NEG["thickness"], SEP["thickness"], POS["thickness"]
    Dn, Ds, Dp = (diffusivity * d["porosity"] ** d["bruggeman_exponent"] for d in (NEG, SEP, POS))
    x = np.asarray(x, float)

    def shape(x):
        out = np.empty_like(x)
        a = x <= Ln
        out[a] = -G * x[a] ** 2 / (2 * Dn * Ln)
        cn = -G * Ln / (2 * Dn)
        b = (x > Ln) & (x <= Ln + Ls)
        out[b] = cn - G * (x[b] - Ln) / Ds
        cs = cn - G * Ls / Ds
        c = x > Ln + Ls
        xi = x[c] - Ln - Ls
        out[c] = cs - G * (Lp * xi - 0.5 * xi ** 2) / (Dp * Lp)
        return out

    xx = np.linspace(0, Ln + Ls + Lp, 170001)
    eps = np.where(xx <= Ln, NEG["porosity"], np.where(xx <= Ln + Ls, SEP["porosity"], POS["porosity"]))
    mean = np.trapezoid(eps * shape(xx), xx) / np.trapezoid(eps, xx)
    return shape(x) - mean


# -- D5, D5b: zero current ------------------------------------------------------------------------------------------

def cosine_rate(m=None, eps=0.4, b=1.6, diffusivity=2.5e-10):
    """D5: mu = pi^2 eps^(b-1) D/L^2; with a level m, the discrete mu_h of P1, consistent mass and uniform h."""
    L = NEG["thickness"] + SEP["thickness"] + POS["thickness"]
    k = eps ** (b - 1) * diffusivity
    if m is None:
        return math.pi ** 2 * k / L ** 2
    h = 10e-6 / m
    th = math.pi * h / L
    return k * 6 / h ** 2 * (1 - math.cos(th)) / (2 + math.cos(th))


def diffusion_potential(c, tplus=0.3, unit_chi=False):
    """D5b: phi_e(x) - phi_e(0) = (2RT/F)(1 - t+) [ln(c/c(0)) + 0.6 (c - c(0))/c_ref] at zero current."""
    c = np.asarray(c, float)
    extra = 0.0 if unit_chi else 0.6 * (c - c[0]) / C_REF
    return 2 * RG * T / F * (1 - tplus) * (np.log(c / c[0]) + extra)


# -- D6: rest after a discharge --------------------------------------------------------------------------------------

def rest_voltage(charge):
    """D6: U_p(theta_p) - U_n(theta_n) at the electrodes' mean stoichiometries after passing ``charge`` C/m^2."""
    def bar(e, sign):
        return e["initial_electrode_stoichiometry"] + sign * charge / (
            F * e["active_material_volume_fraction"] * e["thickness"] * e["maximum_concentration"])
    return u_pos(bar(POS, +1)) - u_neg(bar(NEG, -1))


def run(c=None, current=ONE_C, times=(0.0,), m=1, nr=5, **kw):
    """One quiet solve (warnings recorded by the caller). The radial estimate is off unless asked for: it never changes
    the solution, and the tests of the estimate turn it on."""
    kw.setdefault("radial_error_estimate", False)
    return li.solve_constant_current_discharge(cell() if c is None else c, current_density=current,
                                               time=np.asarray(times, float), elements=level(m),
                                               radial_elements=nr, **kw)
