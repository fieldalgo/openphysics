# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases of the buoyant flow 2D checks with temperature-dependent properties (V1-V15, the Boussinesq level): the
differentially heated cavity of Le Quere et al. (2005, Part 1) in the Boussinesq form, the manufactured solution
of V3, and helpers.

Benchmark data (Part 1, Section 1.3): P_0 = 101325 Pa, T_0 = 600 K, R = 287 J/(kg K), gamma = 1.4 (c_p = 1004.5),
Pr = 0.71, |g| = 9.81 m/s^2 downward; Sutherland's law with T* = 273 K, S = 110.5 K, mu* = 1.68e-5 Pa s, and
k(T) = mu(T) c_p / Pr. In the Boussinesq form rho = rho_0 = P_0 / (R T_0), beta = 1 / T_0, T_ref = T_0 and
rho_c = rho_0 c_p. L from Ra = Pr g rho_0^2 (T_h - T_c) L^3 / (T_0 mu_0^2), mu_0 = mu(T_0). Nu = Q_hot / (k(T_0) dT)
from the consistent wall reaction.

The air constants (1.716e-5 Pa s, 273.15 K, 110.4 K; often attributed to White, Viscous Fluid Flow) are user input
of the tests and docs only: galerkin holds no material data.
"""
import numpy as np

import buoyant_flow_cases as cases
from galerkin.buoyant_flow import solve_buoyant_flow
from galerkin.property_laws import SutherlandLaw, TemperatureLaw

P0, T0, R_GAS, GAMMA, PR, G_ABS = 101325.0, 600.0, 287.0, 1.4, 0.71, 9.81
CP = GAMMA * R_GAS / (GAMMA - 1)
BENCHMARK = dict(reference_value=1.68e-5, reference_temperature=273.0, sutherland_temperature=110.5)
AIR = dict(reference_value=1.716e-5, reference_temperature=273.15, sutherland_temperature=110.4)
RANGE = (100.0, 2000.0)


def sutherland(mu_star, t_star, s, T):
    """Sutherland's closed form, written here independently of galerkin.property_laws."""
    return mu_star * (T / t_star) ** 1.5 * (t_star + s) / (T + s)


def benchmark_law(constants=BENCHMARK, temperature_range=RANGE):
    return SutherlandLaw(**constants, temperature_range=temperature_range)


def side(ra, t0, d_t, mu0, rho0):
    """L from Ra = Pr g rho_0^2 dT L^3 / (T_0 mu_0^2)."""
    return (ra * t0 * mu0 ** 2 / (PR * G_ABS * rho0 ** 2 * d_t)) ** (1 / 3)


def cavity_data(n, ra, eps, *, t0=T0, viscosity=None, constants=BENCHMARK, conductivity="prandtl",
                stabilization="none", scale=None, length_law=None, **extra):
    """(mesh, keyword arguments of solve_buoyant_flow, scales) of the Boussinesq cavity at Ra, epsilon around t0.

    viscosity: a law (default: Sutherland with ``constants``) or a number; conductivity "prandtl" (k = mu c_p / Pr)
    or a law or a number. scale: (mu_factor, pressure_factor, temperature_factor) for V11 (mu* and L, P_0 and L, the
    temperatures with R and c_p). length_law: the law whose mu(T_0) sets L (default: the viscosity's)."""
    c_mu, c_p0, c_t = (1.0, 1.0, 1.0) if scale is None else scale
    p0, r_gas, cp = P0 * c_p0, R_GAS / c_t, CP / c_t
    t0, constants = t0 * c_t, dict(constants)
    constants["reference_value"] *= c_mu
    constants["reference_temperature"] *= c_t
    constants["sutherland_temperature"] *= c_t
    law = SutherlandLaw(**constants, temperature_range=(RANGE[0] * c_t, RANGE[1] * c_t)) if viscosity is None \
        else viscosity
    mu0 = float(law.values(temperature=np.array([t0]))[0]) if not np.isscalar(law) else float(law)
    rho0 = p0 / (r_gas * t0)
    t_h, t_c = t0 * (1 + eps), t0 * (1 - eps)
    mu_l = mu0 if length_law is None else float(length_law.values(temperature=np.array([t0]))[0])
    length = side(ra, t0, t_h - t_c, mu_l, rho0)
    m = cases.square(n, width=length, height=length)
    data = dict(fluid_regions="fluid", mass_density=rho0, dynamic_viscosity=law, volumetric_heat_capacity=rho0 * cp,
                isobaric_expansion_coefficient=1 / t0, reference_temperature=t0,
                gravitational_acceleration=(0.0, -G_ABS), prescribed_velocity={t: (0.0, 0.0) for t in cases.WALLS},
                prescribed_temperature={"left": t_h, "right": t_c}, stabilization=stabilization)
    if conductivity == "prandtl":
        data["prandtl_number"] = PR
        k0 = mu0 * cp / PR
    else:
        data["thermal_conductivity"] = conductivity
        k0 = float(conductivity.values(temperature=np.array([t0]))[0]) if not np.isscalar(conductivity) \
            else float(conductivity)
    data.update(extra)
    alpha0 = k0 / (rho0 * cp)
    return m, data, dict(length=length, t0=t0, t_h=t_h, t_c=t_c, k0=k0, alpha0=alpha0, mu0=mu0, rho0=rho0)


def cavity(n, ra, eps, **kwargs):
    m, data, scales = cavity_data(n, ra, eps, **kwargs)
    return m, solve_buoyant_flow(m, **data), scales


def mean_nusselt(result, scales):
    """(hot, cold) mean Nu = Q / (k(T_0) dT) from the consistent wall reactions."""
    hot, cold = cases.nusselt(result)
    d_t = scales["t_h"] - scales["t_c"]
    return hot / (scales["k0"] * d_t), cold / (scales["k0"] * d_t)


def constant_law(value, temperature_range):
    """A TemperatureLaw that is the constant ``value`` with derivative 0."""
    return TemperatureLaw(lambda T: np.full(T.shape, float(value)), temperature_range, lambda T: np.zeros(T.shape))


def table_law(table):
    return TemperatureLaw.from_table(table)


# -- V3: the manufactured solution --------------------------------------------------------------------------------

MMS_MU = dict(reference_value=0.7, reference_temperature=1.0, sutherland_temperature=0.4)
MMS_K = dict(reference_value=0.5, reference_temperature=1.0, sutherland_temperature=0.9)
MMS_RANGE = (0.5, 3.0)
MMS_RHO, MMS_BETA, MMS_RC, MMS_TREF, MMS_G = 1.0, 1e-3, 1.0, 1.5, 1e3 * 0.7 / 1e-3


def _mms_fields(layer):
    """Exact (u, v, p, T) and the sources (NumPy callables) of V3: T = 1.5 + 0.4 sin(pi x) cos(pi y / 2),
    u = curl psi with psi = 0.05 sin^2(pi x) sin^2(pi eta), eta = (y - y0)/(1 - y0), p = cos(pi x) sin(pi y), with
    Sutherland mu and k (k the same law in the solid layer y < layer)."""
    import sympy as s
    x, y = s.symbols("x y", real=True)
    y0 = 0 if layer is None else layer
    eta = (y - y0) / (1 - y0)
    psi = 0.05 * s.sin(s.pi * x) ** 2 * s.sin(s.pi * eta) ** 2
    u, v = s.diff(psi, y), -s.diff(psi, x)
    p = s.cos(s.pi * x) * s.sin(s.pi * y)
    T = 1.5 + 0.4 * s.sin(s.pi * x) * s.cos(s.pi * y / 2)

    def law(c):
        return c["reference_value"] * (T / c["reference_temperature"]) ** s.Rational(3, 2) \
            * (c["reference_temperature"] + c["sutherland_temperature"]) / (T + c["sutherland_temperature"])
    mu, k = law(MMS_MU), law(MMS_K)
    exx, eyy, exy = s.diff(u, x), s.diff(v, y), (s.diff(u, y) + s.diff(v, x)) / 2
    fx = MMS_RHO * (u * s.diff(u, x) + v * s.diff(u, y)) - s.diff(2 * mu * exx, x) - s.diff(2 * mu * exy, y) \
        + s.diff(p, x)
    fy = MMS_RHO * (u * s.diff(v, x) + v * s.diff(v, y)) - s.diff(2 * mu * exy, x) - s.diff(2 * mu * eyy, y) \
        + s.diff(p, y) - MMS_RHO * MMS_BETA * (T - MMS_TREF) * MMS_G
    conduction = -s.diff(k * s.diff(T, x), x) - s.diff(k * s.diff(T, y), y)
    q_f = MMS_RC * (u * s.diff(T, x) + v * s.diff(T, y)) + conduction
    lam = {name: s.lambdify((x, y), e, "numpy") for name, e in
           (("u", u), ("v", v), ("p", p), ("T", T), ("q_f", q_f), ("q_s", conduction))}
    grads = {name: s.lambdify((x, y), [s.diff(e, x), s.diff(e, y)], "numpy") for name, e in
             (("u", u), ("v", v), ("T", T))}
    force = s.lambdify((x, y), [fx, fy], "numpy")
    return lam, grads, force


_MMS_CACHE = {}


def mms(n, layer=None, stabilization="none"):
    """Solve V3 on the unit square at h = 1/n; returns the L2 errors of u, T and the mean-free p and the H1 seminorm
    errors of u and T."""
    import galerkin._electrostatics_p2 as p2
    if layer not in _MMS_CACHE:
        _MMS_CACHE[layer] = _mms_fields(layer)
    exact, grads, force = _MMS_CACHE[layer]
    mesh = cases.square(n, layer)
    walls = cases.WALLS if layer is None else ("left", "right", "top")
    mu = SutherlandLaw(**MMS_MU, temperature_range=MMS_RANGE)
    k = SutherlandLaw(**MMS_K, temperature_range=MMS_RANGE)

    def body(xq, yq):
        fx, fy = force(xq, yq)
        return np.stack(np.broadcast_arrays(fx, fy), axis=-1).astype(float)

    def source(points):
        xq, yq = points[:, 0], points[:, 1]
        if layer is None:
            return np.broadcast_to(exact["q_f"](xq, yq), xq.shape).astype(float)
        return np.where(yq > layer, exact["q_f"](xq, yq), exact["q_s"](xq, yq)).astype(float)

    result = solve_buoyant_flow(
        mesh, fluid_regions="fluid", mass_density=MMS_RHO, dynamic_viscosity=mu,
        thermal_conductivity=k if layer is None else {"solid": k, "fluid": k},
        volumetric_heat_capacity=MMS_RC if layer is None else {"solid": 0.0, "fluid": MMS_RC},
        isobaric_expansion_coefficient=MMS_BETA, reference_temperature=MMS_TREF,
        gravitational_acceleration=(0.0, -MMS_G), prescribed_velocity={t: (0.0, 0.0) for t in walls},
        prescribed_temperature={"left": 1.5, "right": 1.5, "top": 1.5}, heat_source_density=source,
        body_force_density=body, stabilization=stabilization)

    def errors(m, values, fns, gradfns):
        grad, area, bary, weights, points = p2.affine_geometry(m)
        space = p2.space(m)
        phi, dphi = p2.basis(bary), p2.basis_gradients(grad, bary)
        local = np.asarray(values)[space.cells]
        val = np.einsum("qi,ti...->tq...", phi, local)
        der = np.einsum("tqid,ti...->tq...d", dphi, local)
        w = area[:, None] * weights[None, :]
        xq, yq = points[..., 0], points[..., 1]
        ex, gx = fns(xq, yq), gradfns(xq, yq)
        return (float(np.sqrt(np.sum(w[..., None] * (val - ex) ** 2 if val.ndim == 3 else w * (val - ex) ** 2))),
                float(np.sqrt(np.sum(w[..., None, None] * (der - gx) ** 2 if der.ndim == 4 else
                                     w[..., None] * (der - gx) ** 2))))

    def u_exact(xq, yq):
        return np.stack([exact["u"](xq, yq) + 0 * xq, exact["v"](xq, yq) + 0 * xq], axis=-1)

    def u_grad(xq, yq):
        gu, gv = grads["u"](xq, yq), grads["v"](xq, yq)
        return np.stack([np.stack(np.broadcast_arrays(*gu), -1), np.stack(np.broadcast_arrays(*gv), -1)], axis=-2)

    def T_exact(xq, yq):
        return exact["T"](xq, yq) + 0 * xq

    def T_grad(xq, yq):
        return np.stack(np.broadcast_arrays(*grads["T"](xq, yq)), -1)

    fm = result.fluid_mesh
    eu = errors(fm, result.velocity, u_exact, u_grad)
    eT = errors(result.mesh, result.temperature, T_exact, T_grad)
    grad, area, bary, weights, points = p2.affine_geometry(fm)
    w = area[:, None] * weights[None, :]
    ph = np.einsum("qa,ta->tq", bary, np.asarray(result.pressure)[fm.triangles])
    pe = exact["p"](points[..., 0], points[..., 1]) + 0 * points[..., 0]
    ph, pe = ph - np.sum(w * ph) / w.sum(), pe - np.sum(w * pe) / w.sum()
    ep = float(np.sqrt(np.sum(w * (ph - pe) ** 2)))
    return {"u_L2": eu[0], "u_H1": eu[1], "T_L2": eT[0], "T_H1": eT[1], "p_L2": ep}, result


def nondimensional_fields(result, scales):
    """(coordinates / L, u / (alpha_0 / L), T / T_0, keyed) for V11."""
    length, alpha0, t0 = scales["length"], scales["alpha0"], scales["t0"]
    u = cases.keyed(np.round(cases.velocity_points(result) / length, 9), np.asarray(result.velocity) / (alpha0 / length))
    T = cases.keyed(np.round(cases.temperature_points(result) / length, 9), np.asarray(result.temperature) / t0)
    return u, T
