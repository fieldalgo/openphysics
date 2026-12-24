# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases of the low-Mach buoyant flow 2D checks (the variable-density level): the differentially heated cavity of
Le Quere et al. (2005, Part 1) in its low-Mach form, the manufactured solution of V3 with rho u = curl psi, the
two-gap glazing with different fill states, and helpers.

Benchmark data (Part 1, Section 1.3): P_0 = 101325 Pa, T_0 = 600 K, R = 287 J/(kg K), gamma = 1.4 (c_p = 1004.5),
Pr = 0.71, |g| = 9.81 m/s^2 downward, eps = 0.6; the cavity sealed at (P_0, T_0). T1: mu = mu* constant; T2 and T3:
Sutherland's law with T* = 273 K, S = 110.5 K, mu* = 1.68e-5 Pa s; k = mu c_p / Pr. L from
Ra = Pr g rho_0^2 (T_h - T_c) L^3 / (T_0 mu_0^2) with mu_0 = mu* (T1) or mu(T_0) (T2, T3). Nu = Q / (k(T_0) dT) from
the consistent wall reactions. Reference values (Part 1, Table 1): T1 Nu 8.85978, P/P_0 0.856338; T2 Nu 8.6866,
P/P_0 0.924487; T3 Nu 16.2410, P/P_0 0.92263.
"""
import numpy as np

import buoyant_flow_cases as cases
import buoyant_flow_variable_cases as vcases
from galerkin.low_mach_buoyant_flow import solve_low_mach_buoyant_flow
from galerkin.property_laws import SutherlandLaw

P0, T0, R_GAS, CP, PR, G_ABS = vcases.P0, vcases.T0, vcases.R_GAS, vcases.CP, vcases.PR, vcases.G_ABS
MU_STAR = vcases.BENCHMARK["reference_value"]
REFERENCE = {"T1": (8.85978, 0.856338), "T2": (8.6866, 0.924487), "T3": (16.2410, 0.92263)}
VIERENDEELS = {  # Part 2, Tables 1-3, the Vierendeels column: Nu(y = 0.5), Numax, Numin per wall (reported only)
    "T1": {"mid_hot": 7.81938, "mid_cold": 8.79636, "max_hot": 19.59642, "min_hot": 1.07345, "max_cold": 16.36225,
           "min_cold": 0.85512},
    "T2": {"mid_hot": 7.4593, "mid_cold": 8.6372, "max_hot": 20.2704, "min_hot": 1.0667, "max_cold": 15.5194,
           "min_cold": 0.7575},
    "T3": {"mid_hot": 13.189, "mid_cold": 15.512, "max_hot": 46.379, "min_hot": 1.454, "max_cold": 34.272,
           "min_cold": 1.089}}


def benchmark_data(n, ra, eps=0.6, *, case="T2", t0=T0, constants=vcases.BENCHMARK, viscosity=None,
                   conductivity="prandtl", stabilization="none", scale=None, length_law=None, grading=None, **extra):
    """(mesh, keyword arguments of solve_low_mach_buoyant_flow, scales) of the low-Mach cavity.

    case "T1" (constant mu = mu*) or "T2"/"T3" (Sutherland with ``constants``); viscosity: a law or number in place
    of the case's; conductivity "prandtl" or a law or number. scale: (mu_factor, pressure_factor,
    temperature_factor) for V11 (mu* and L, P_0, P_fill and L, the temperatures with R and c_p)."""
    c_mu, c_p0, c_t = (1.0, 1.0, 1.0) if scale is None else scale
    p0, r_gas, cp, t0 = P0 * c_p0, R_GAS / c_t, CP / c_t, t0 * c_t
    constants = dict(constants)
    constants["reference_value"] *= c_mu
    constants["reference_temperature"] *= c_t
    constants["sutherland_temperature"] *= c_t
    if viscosity is None:
        viscosity = constants["reference_value"] if case == "T1" else SutherlandLaw(
            **constants, temperature_range=(vcases.RANGE[0] * c_t, vcases.RANGE[1] * c_t))
    mu0 = float(viscosity) if np.isscalar(viscosity) else float(viscosity.values(temperature=np.array([t0]))[0])
    mu_l = mu0 if length_law is None else float(length_law.values(temperature=np.array([t0]))[0])
    rho0 = p0 / (r_gas * t0)
    t_h, t_c = t0 * (1 + eps), t0 * (1 - eps)
    length = vcases.side(ra, t0, t_h - t_c, mu_l, rho0)
    m = cases.square(n, width=length, height=length) if grading is None else graded_square(n, length, grading)
    data = dict(fluid_regions="fluid", dynamic_viscosity=viscosity, specific_heat_capacity=cp,
                specific_gas_constant=r_gas, reference_temperature=t0, gravitational_acceleration=(0.0, -G_ABS),
                fill_absolute_pressure=p0, fill_temperature=t0,
                prescribed_velocity={t: (0.0, 0.0) for t in cases.WALLS},
                prescribed_temperature={"left": t_h, "right": t_c}, stabilization=stabilization)
    if conductivity == "prandtl":
        data["prandtl_number"] = PR
        k0 = mu0 * cp / PR
    else:
        data["thermal_conductivity"] = conductivity
        k0 = float(conductivity) if np.isscalar(conductivity) else float(
            conductivity.values(temperature=np.array([t0]))[0])
    data.update(extra)
    alpha0 = k0 / (rho0 * cp)
    return m, data, dict(length=length, t0=t0, t_h=t_h, t_c=t_c, k0=k0, alpha0=alpha0, mu0=mu0, rho0=rho0, p0=p0,
                         cp=cp, viscosity=viscosity)


def graded_square(n, length, gamma):
    """The n x n square of side L with its nodes graded towards every wall, x = (L/2)(1 + tanh(gamma (2 xi - 1)) /
    tanh(gamma)) and the same in y (xi uniform on [0, 1]), the fluid's corners split as cases.square."""
    from galerkin.mesh import Mesh, rectangle_mesh
    m = rectangle_mesh(1.0, 1.0, n, n)
    nodes = 0.5 * length * (1 + np.tanh(gamma * (2 * m.nodes - 1)) / np.tanh(gamma))
    mesh = Mesh(nodes, m.triangles, m.boundary, m.boundary_edges, np.zeros(len(m.triangles), dtype=int), ["fluid"])
    return cases.split_fluid_corners(mesh, [0])


def benchmark(n, ra, eps=0.6, **kwargs):
    m, data, scales = benchmark_data(n, ra, eps, **kwargs)
    return m, solve_low_mach_buoyant_flow(m, **data), scales


def nusselt_conductivity(scales, wall_temperature):
    """The conductivity Nu is normalized by: k(T_0) (Part 1's definition; injection m replaces it with k(T_wall))."""
    return scales["k0"]


def mean_nusselt(result, scales):
    """(hot, cold) mean Nu = Q / (k(T_0) dT) from the consistent wall reactions per tag."""
    d_t = scales["t_h"] - scales["t_c"]
    rates = result.heat_rate_per_depth
    return (rates["left"] / (nusselt_conductivity(scales, scales["t_h"]) * d_t),
            -rates["right"] / (nusselt_conductivity(scales, scales["t_c"]) * d_t))


def pressure_ratio(result, scales):
    return result.thermodynamic_pressure[0] / scales["p0"]


def local_nusselt(result, scales, tag):
    """The local Nu along a wall from the consistent reactions: (y / L, Nu(y)) at its P2 dofs, the reaction of each
    dof divided by its share of the wall (the lumped trace mass of the P2 edge basis: 1/6, 2/3, 1/6 per edge)."""
    mesh, edges = result.mesh, np.asarray(result.edges)
    reaction = np.asarray(result.heat.reaction_heat_rate_per_depth)
    tagged = np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
    key = {tuple(sorted(e)): i for i, e in enumerate(edges.tolist())}
    n = len(mesh.nodes)
    share, where = {}, {}
    for a, b in tagged.tolist():
        length = float(np.linalg.norm(mesh.nodes[b] - mesh.nodes[a]))
        mid = n + key[tuple(sorted((a, b)))]
        for dof, s in ((a, length / 6), (b, length / 6), (mid, 2 * length / 3)):
            share[dof] = share.get(dof, 0.0) + s
        where[a], where[b] = mesh.nodes[a, 1], mesh.nodes[b, 1]
        where[mid] = 0.5 * (mesh.nodes[a, 1] + mesh.nodes[b, 1])
    dofs = sorted(share, key=lambda d: where[d])
    sign = 1.0 if tag == "left" else -1.0
    d_t = scales["t_h"] - scales["t_c"]
    y = np.array([where[d] for d in dofs]) / scales["length"]
    nu = np.array([sign * reaction[d] / share[d] for d in dofs]) * scales["length"] / (scales["k0"] * d_t)
    return y, nu


def nondimensional_fields(result, scales):
    """(coordinates / L, u / (alpha_0 / L), T / T_0, keyed) for V11."""
    return vcases.nondimensional_fields(result, scales)


def band_fluxes(result, r_gas, levels=(0.25, 0.5, 0.75)):
    """V9b: for each level c, (int rho u . grad q_c, int rho |u . grad q_c|) with q_c the P1 function that is 1 at the
    fluid nodes with y <= c H and 0 above, rho = P / (R T) at the quadrature points from the P2 temperature (one
    fluid part)."""
    import galerkin._electrostatics_p2 as p2
    fm = result.fluid_mesh
    grad, area, bary, weights, _points = p2.affine_geometry(fm)
    w = area[:, None] * weights[None, :]
    space = p2.space(fm)
    phi = p2.basis(bary)
    u_q = np.einsum("qi,tic->tqc", phi, np.asarray(result.velocity)[space.cells])
    T_q = np.einsum("qi,ti->tq", phi, fluid_temperature(result)[space.cells])
    rho = result.thermodynamic_pressure[0] / (r_gas * T_q)
    height = float(np.ptp(fm.nodes[:, 1]))
    y0 = float(fm.nodes[:, 1].min())
    out = []
    for c in levels:
        q = (fm.nodes[:, 1] <= y0 + c * height + 1e-12 * height).astype(float)
        g_q = np.einsum("tad,ta->td", grad, q[fm.triangles])
        flux = np.einsum("tq,tqd,td->tq", w * rho, u_q, g_q)
        out.append((float(np.sum(flux)), float(np.sum(np.abs(flux)))))
    return out


def fluid_temperature(result):
    """The temperature at the fluid sub-mesh's P2 dofs (its nodes, then its edges' midpoints)."""
    fm, nodes = result.fluid_mesh, np.asarray(result.fluid_nodes)
    mesh_edges = {tuple(sorted(e)): i for i, e in enumerate(np.asarray(result.edges).tolist())}
    n = len(result.mesh.nodes)
    mids = [n + mesh_edges[tuple(sorted((int(nodes[a]), int(nodes[b]))))] for a, b in
            np.asarray(result.velocity_edges).tolist()]
    return np.asarray(result.temperature)[np.concatenate([nodes, np.array(mids, dtype=int)])]


# -- V3: the manufactured solution with rho u = curl psi ------------------------------------------------------------

MMS_P, MMS_R, MMS_CP, MMS_TREF, MMS_G, MMS_TFILL = 2.0, 0.4, 1.4, 1.5, 1.0, 1.5


def _mms_fields(layer):
    """Exact (u, v, p, T, rho) and the sources (NumPy callables) of V3 in L2: T as the L1 case, rho = P / (R T) with
    P = 2, rho u = curl psi (psi, p as the L1 case), the Sutherland mu (with its -(2/3) mu div u term) and k of the L1
    case; the momentum source rho (u . grad) u - div tau + grad p - (rho - rho_ref) g, rho_ref = P / (R T_ref), and the
    heat source rho c_p u . grad T - div(k grad T) (in the solid layer -div(k grad T))."""
    import sympy as s
    x, y = s.symbols("x y", real=True)
    y0 = 0 if layer is None else layer
    eta = (y - y0) / (1 - y0)
    psi = 0.05 * s.sin(s.pi * x) ** 2 * s.sin(s.pi * eta) ** 2
    T = 1.5 + 0.4 * s.sin(s.pi * x) * s.cos(s.pi * y / 2)
    rho = MMS_P / (MMS_R * T)
    u, v = s.diff(psi, y) / rho, -s.diff(psi, x) / rho
    p = s.cos(s.pi * x) * s.sin(s.pi * y)

    def law(c):
        return c["reference_value"] * (T / c["reference_temperature"]) ** s.Rational(3, 2) \
            * (c["reference_temperature"] + c["sutherland_temperature"]) / (T + c["sutherland_temperature"])
    mu, k = law(vcases.MMS_MU), law(vcases.MMS_K)
    div = s.diff(u, x) + s.diff(v, y)
    txx = mu * (2 * s.diff(u, x) - s.Rational(2, 3) * div)
    tyy = mu * (2 * s.diff(v, y) - s.Rational(2, 3) * div)
    txy = mu * (s.diff(u, y) + s.diff(v, x))
    rho_ref = MMS_P / (MMS_R * MMS_TREF)
    fx = rho * (u * s.diff(u, x) + v * s.diff(u, y)) - s.diff(txx, x) - s.diff(txy, y) + s.diff(p, x)
    fy = rho * (u * s.diff(v, x) + v * s.diff(v, y)) - s.diff(txy, x) - s.diff(tyy, y) + s.diff(p, y) \
        + (rho - rho_ref) * MMS_G
    conduction = -s.diff(k * s.diff(T, x), x) - s.diff(k * s.diff(T, y), y)
    q_f = rho * MMS_CP * (u * s.diff(T, x) + v * s.diff(T, y)) + conduction
    lam = {name: s.lambdify((x, y), e, "numpy") for name, e in
           (("u", u), ("v", v), ("p", p), ("T", T), ("q_f", q_f), ("q_s", conduction), ("inverse_T", 1 / T))}
    grads = {name: s.lambdify((x, y), [s.diff(e, x), s.diff(e, y)], "numpy") for name, e in
             (("u", u), ("v", v), ("T", T))}
    force = s.lambdify((x, y), [fx, fy], "numpy")
    return lam, grads, force


_MMS_CACHE = {}


def mms_fill_pressure(layer, exact):
    """P_fill with P_fill |Omega_f| / (R T_fill) = int P / (R T) dA over the fluid (y > layer): the integral of the
    smooth 1/T by a 64 x 64 Gauss-Legendre tensor rule, converged to rounding."""
    y0 = 0.0 if layer is None else layer
    g, w = np.polynomial.legendre.leggauss(64)
    xs, wx = (g + 1) / 2, w / 2
    ys, wy = y0 + (1 - y0) * (g + 1) / 2, (1 - y0) * w / 2
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    integral = float(np.einsum("i,j,ij->", wx, wy, exact["inverse_T"](X, Y)))
    area = 1.0 - y0
    return MMS_TFILL * MMS_P * integral / area


def mms(n, layer=None, stabilization="none"):
    """Solve V3 (L2) on the unit square at h = 1/n; returns (the L2 errors of u, T and the mean-free p, the H1
    seminorm errors of u and T, the relative error of P), result."""
    from galerkin.property_laws import SutherlandLaw
    if layer not in _MMS_CACHE:
        fields = _mms_fields(layer)
        _MMS_CACHE[layer] = fields + (mms_fill_pressure(layer, fields[0]),)
    exact, grads, force, fill = _MMS_CACHE[layer]
    mesh = cases.square(n, layer)
    walls = cases.WALLS if layer is None else ("left", "right", "top")
    mu = SutherlandLaw(**vcases.MMS_MU, temperature_range=vcases.MMS_RANGE)
    k = SutherlandLaw(**vcases.MMS_K, temperature_range=vcases.MMS_RANGE)

    def body(xq, yq):
        fx, fy = force(xq, yq)
        return np.stack(np.broadcast_arrays(fx, fy), axis=-1).astype(float)

    def source(points):
        xq, yq = points[:, 0], points[:, 1]
        if layer is None:
            return np.broadcast_to(exact["q_f"](xq, yq), xq.shape).astype(float)
        return np.where(yq > layer, exact["q_f"](xq, yq), exact["q_s"](xq, yq)).astype(float)

    result = solve_low_mach_buoyant_flow(
        mesh, fluid_regions="fluid", dynamic_viscosity=mu,
        thermal_conductivity=k if layer is None else {"solid": k, "fluid": k},
        specific_heat_capacity=MMS_CP, specific_gas_constant=MMS_R, reference_temperature=MMS_TREF,
        gravitational_acceleration=(0.0, -MMS_G), fill_absolute_pressure=fill, fill_temperature=MMS_TFILL,
        prescribed_velocity={t: (0.0, 0.0) for t in walls},
        prescribed_temperature={"left": 1.5, "right": 1.5, "top": 1.5}, heat_source_density=source,
        body_force_density=body, stabilization=stabilization)
    errors = _errors(result, exact, grads)
    errors["P"] = abs(result.thermodynamic_pressure[0] / MMS_P - 1)
    return errors, result


def _errors(result, exact, grads):
    import galerkin._electrostatics_p2 as p2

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
    return {"u_L2": eu[0], "u_H1": eu[1], "T_L2": eT[0], "T_H1": eT[1], "p_L2": ep}


# -- two enclosed parts with different fill states (injection p) ---------------------------------------------------

def glazing(nx=24, ny=8, fills=((1.0e5, 300.0), (0.6e5, 300.0)), ra=1e4, stabilization="none"):
    """The double glazing of the parts checks (gap1 | pane | gap2) in SI units around 300 K: air-like gas (R 287,
    c_p 1004.5, mu 1.8e-5, Pr 0.71), the pane k = 1 W/(m K), the walls 320 K (left) and 280 K (right), L = 1 cm scaled
    so that gap 1 holds Ra about ``ra``; each gap sealed at its own (P_fill, T_fill)."""
    mesh0 = cases.glazing_mesh(nx, ny)
    mu, t_ref = 1.8e-5, 300.0
    rho = fills[0][0] / (R_GAS * t_ref)
    k = mu * CP / PR
    length = (ra * mu * k / (rho * rho * CP * G_ABS * (40.0 / t_ref))) ** (1 / 3)
    from galerkin.mesh import Mesh
    mesh = Mesh(mesh0.nodes * length, mesh0.triangles, mesh0.boundary, mesh0.boundary_edges, mesh0.regions,
                list(mesh0.region_names))
    data = dict(fluid_regions=("gap1", "gap2"), dynamic_viscosity=mu, prandtl_number=PR,
                thermal_conductivity={"pane": 1.0}, specific_heat_capacity=CP, specific_gas_constant=R_GAS,
                reference_temperature=t_ref, gravitational_acceleration=(0.0, -G_ABS),
                fill_absolute_pressure={"gap1": fills[0][0], "gap2": fills[1][0]},
                fill_temperature={"gap1": fills[0][1], "gap2": fills[1][1]},
                prescribed_velocity={t: (0.0, 0.0) for t in ("left", "right", "bottom", "top", "top_open")},
                prescribed_temperature={"left": 320.0, "right": 280.0}, stabilization=stabilization)
    return mesh, data
