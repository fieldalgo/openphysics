# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases EP1-EP6 of the porous-electrode validation (docs/packages/galerkin/electrochemistry.md, section Validation).

Not a test module. Each ``epN`` function runs the case's mesh or time ladder and returns the measured numbers. The
references are closed forms derived for this validation (EP1 cosh/sinh, EP2 tan, EP3 the separator in series,
EP6a diffusion in series) or manufactured fields (EP5, EP6b), coded here from the formulas and independent of the
solver's assembly. test_porous_electrode.py checks them against the registered thresholds.

The 1D cases run on one row of square cells: [0, L] x [0, L/nx] with nx cells along x.
"""
import math

import numpy as np

from galerkin.mesh import layered_rectangle_mesh
from galerkin import electrochemistry as E

from electrochemistry_cases import T, F, f, _root, l2_error, h1_error

EP_L = 1e-4  # electrode thickness, m
EP_KAPPA = 1.0  # electrolyte effective conductivity, S/m
EP_I0 = 1.0  # exchange current density, A/m^2
EP_I = 10.0  # applied current density, A/m^2 (EP1, EP3: the linear problem scales with it)
EP1_LEVELS = (16, 32, 64, 128, 256)
EP1_NU = (0.5, 2.0, 10.0)
EP1_RATIO = (0.1, 1.0, 10.0)  # sigma/kappa


def _strip(nx, layers=(EP_L,), names=("electrode",), cells=None):
    """One row of square cells over consecutive x-layers (layer ends given in m)."""
    h = EP_L / nx
    return layered_rectangle_mesh(list(np.cumsum(layers)), h, list(cells or [nx] * len(layers)), 1,
                                  region_names=list(names)), h


def _column(mesh, values, x):
    """The mean of a nodal field over the nodes at abscissa x."""
    sel = np.isclose(mesh.nodes[:, 0], x, rtol=0.0, atol=1e-12 * EP_L)
    return float(np.mean(values[sel]))


# -- EP1: linear kinetics, cosh/sinh -----------------------------------------------------------------------------
def ep1_reference(nu, sigma, kappa=EP_KAPPA, I=EP_I, L=EP_L, i0=EP_I0):
    """a, eta(x) and phi_2(0) for phi_1(L) = 0 (x = 0 the separator side, x = L the collector)."""
    k = i0 * 1.0 * f  # i0 (alpha_a + alpha_c) f with alpha_a = alpha_c = 0.5
    a = nu ** 2 / (k * L * L * (1.0 / sigma + 1.0 / kappa))
    B = I * L / (kappa * nu)
    A = (-I * L / (sigma * nu) - B * math.cosh(nu)) / math.sinh(nu)

    def eta(x):
        return A * np.cosh(nu * x / L) + B * np.sinh(nu * x / L)

    # phi_1(0) = (1/sigma) int_0^L (I - i_2) dx with i_2 = I + int_0^x a k eta
    phi1_0 = -(a * k * L / nu) * (A * L / nu * (math.cosh(nu) - 1.0) + B * (L / nu * math.sinh(nu) - L)) / sigma
    return a, eta, phi1_0 - float(eta(0.0))


def _electrode(a, sigma, kinetics="linear", **extra):
    return E.PorousElectrode(specific_interfacial_area=a, electrical_conductivity=sigma,
                             reaction=E.ElectrodeReaction(exchange_current_density=EP_I0, kinetics=kinetics),
                             **extra)


def _balance(r, h, I, region="electrode", collector="right"):
    """EP4 at one level: |solid current at the collector + I|, |reaction integral + I|, relative to I (per area)."""
    return (abs(r.inward_current_per_depth[collector] / h + I) / I,
            abs(r.faradaic_current_per_depth[region] / h + I) / I)


def ep1(nu, ratio, levels=EP1_LEVELS):
    sigma = ratio * EP_KAPPA
    a, eta, phi2_0 = ep1_reference(nu, sigma)
    out = {"eta": [], "phi2_0": [], "collector": [], "reaction": [], "iterations": []}
    for nx in levels:
        m, h = _strip(nx)
        r = E.solve_secondary_current_distribution(
            m, electrical_conductivity=EP_KAPPA, temperature=T, porous_regions={"electrode": _electrode(a, sigma)},
            prescribed_electrode_potential={"right": 0.0}, inward_current_density={"left": EP_I})
        x = m.nodes[:, 0]
        eh = np.asarray(r.electrode_potential) - np.asarray(r.electric_potential)
        ex = eta(x)
        out["eta"].append(float(np.abs(eh - ex).max() / np.abs(ex).max()))
        out["phi2_0"].append(abs(_column(m, r.electric_potential, 0.0) - phi2_0) / abs(phi2_0))
        c, q = _balance(r, h, EP_I)
        out["collector"].append(c)
        out["reaction"].append(q)
        out["iterations"].append(r.iteration_count)
    return out


# -- EP2: Tafel limit, tan ---------------------------------------------------------------------------------------
EP2_DELTA = (1.0, 10.0)  # alpha_c f I L / kappa
EP2_RATIO = 1e8  # sigma/kappa
EP2_LOAD = 1e5  # I/(a i0 L)
EP2_AC = 0.5


def ep2_reference(delta, kappa=EP_KAPPA, L=EP_L, i0=EP_I0):
    I = delta * kappa / (EP2_AC * f * L)
    a = I / (EP2_LOAD * i0 * L)
    beta = EP2_AC * f / (2.0 * kappa)
    K = _root(lambda K: K * math.tan(beta * K * L) - I, 1e-300, (math.pi / 2) / (beta * L) * (1 - 1e-15))

    def i2(x):
        return K * np.tan(beta * K * (L - x))

    def eta(x):
        return -np.log(beta * (i2(x) ** 2 + K ** 2) / (a * i0)) / (EP2_AC * f)

    return I, a, i2, eta


def ep2(delta, levels=EP1_LEVELS):
    I, a, i2, eta = ep2_reference(delta)
    sigma = EP2_RATIO * EP_KAPPA
    out = {"f_eta": [], "i2": [], "collector": [], "reaction": [], "f_eta_max": [], "iterations": []}
    for nx in levels:
        m, h = _strip(nx)
        r = E.solve_secondary_current_distribution(
            m, electrical_conductivity=EP_KAPPA, temperature=T,
            porous_regions={"electrode": _electrode(a, sigma, kinetics="butler-volmer")},
            prescribed_electrode_potential={"right": 0.0}, inward_current_density={"left": I})
        x = m.nodes[:, 0]
        eh = np.asarray(r.electrode_potential) - np.asarray(r.electric_potential)
        out["f_eta"].append(float(f * np.abs(eh - eta(x)).max()))
        out["f_eta_max"].append(float(f * eh.max()))
        # electrolyte current -kappa dphi_2/dx on each cell column, against i_2 at the column midpoint
        p = np.array([_column(m, r.electric_potential, j * EP_L / nx) for j in range(nx + 1)])
        xm = (np.arange(nx) + 0.5) * EP_L / nx
        out["i2"].append(float(np.abs(-EP_KAPPA * np.diff(p) / (EP_L / nx) - i2(xm)).max() / I))
        c, q = _balance(r, h, I)
        out["collector"].append(c)
        out["reaction"].append(q)
        out["iterations"].append(r.iteration_count)
    return out


# -- EP3: separator and porous electrode in series --------------------------------------------------------------
EP3_NU, EP3_RATIO, EP3_SEPARATOR = 2.0, 1.0, 3.0  # nu, sigma/kappa, kappa_s/kappa; L_s = L


def ep3(levels=EP1_LEVELS):
    sigma, kappa_s, Ls = EP3_RATIO * EP_KAPPA, EP3_SEPARATOR * EP_KAPPA, EP_L
    a, eta, phi2_int = ep1_reference(EP3_NU, sigma)
    phi2_0 = phi2_int + EP_I * Ls / kappa_s
    out = {"eta": [], "phi2_0": [], "phi2_interface": [], "collector": [], "reaction": [], "solid_nodes": []}
    for nx in levels:
        m, h = _strip(nx, layers=(Ls, EP_L), names=("separator", "electrode"))
        r = E.solve_secondary_current_distribution(
            m, electrical_conductivity={"separator": kappa_s, "electrode": EP_KAPPA}, temperature=T,
            porous_regions={"electrode": _electrode(a, sigma)}, prescribed_electrode_potential={"right": 0.0},
            inward_current_density={"left": EP_I})
        x = m.nodes[:, 0]
        on = ~np.isnan(np.asarray(r.electrode_potential))
        eh = np.asarray(r.electrode_potential)[on] - np.asarray(r.electric_potential)[on]
        ex = eta(x[on] - Ls)
        out["eta"].append(float(np.abs(eh - ex).max() / np.abs(ex).max()))
        out["phi2_0"].append(abs(_column(m, r.electric_potential, 0.0) - phi2_0) / abs(phi2_0))
        out["phi2_interface"].append(abs(_column(m, r.electric_potential, Ls) - phi2_int) / abs(phi2_int))
        c, q = _balance(r, h, EP_I)
        out["collector"].append(c)
        out["reaction"].append(q)
        out["solid_nodes"].append(int(on.sum()))
    return out


# -- EP5: 2D manufactured porous electrode, secondary, Butler-Volmer --------------------------------------------
EP5_LEVELS = (8, 16, 32, 64, 128)
EP5_SIGMA, EP5_KAPPA, EP5_A, EP5_I0, EP5_AA, EP5_AC = 2.0, 1.0, 1.0, 0.5, 0.4, 0.6


def _sympy_tools():
    import sympy as sp
    x, y = sp.symbols("x y", real=True)
    lam = lambda e: sp.lambdify((x, y), e, "numpy")

    def vec(e):
        g = lam(e)
        return lambda p: np.broadcast_to(np.asarray(g(p[:, 0], p[:, 1]), dtype=float), (len(p),)).copy()

    def grad(e):
        gx, gy = lam(sp.diff(e, x)), lam(sp.diff(e, y))
        return lambda p: np.stack([np.broadcast_to(gx(p[:, 0], p[:, 1]), (len(p),)),
                                   np.broadcast_to(gy(p[:, 0], p[:, 1]), (len(p),))], axis=1)

    def inward(vx, vy):
        """inward normal component -(v . n) of a vector field, as callback(points, outward normals)."""
        gx, gy = lam(vx), lam(vy)
        return lambda p, n: -(np.broadcast_to(gx(p[:, 0], p[:, 1]), (len(p),)) * n[:, 0]
                              + np.broadcast_to(gy(p[:, 0], p[:, 1]), (len(p),)) * n[:, 1])

    return sp, x, y, vec, grad, inward


def ep5_fields():
    """phi_1 has zero normal derivative on x = 1 and y = 0 (the solid is insulated there)."""
    sp, x, y, vec, grad, inward = _sympy_tools()
    phi1 = sp.Rational(1, 50) * (sp.cos(sp.pi * x) + sp.cos(sp.pi * y) / 2
                                 + 3 * sp.cos(sp.pi * x) * sp.cos(sp.pi * y) / 10)
    phi2 = sp.Rational(1, 25) * sp.sin(13 * x / 10 + sp.Rational(2, 5)) * (1 + y ** 2 / 2)
    eta = phi1 - phi2
    i_n = EP5_I0 * (sp.exp(EP5_AA * f * eta) - sp.exp(-EP5_AC * f * eta))
    lap = lambda e: sp.diff(e, x, 2) + sp.diff(e, y, 2)
    s1 = -EP5_SIGMA * lap(phi1) + EP5_A * i_n  # div i_1 = -a i_n + s_1
    s2 = -EP5_KAPPA * lap(phi2) - EP5_A * i_n  # div i_2 = +a i_n + s_2
    # inward electrolyte current density -(i_2 . n) = kappa grad(phi_2) . n
    g2 = inward(-EP5_KAPPA * sp.diff(phi2, x), -EP5_KAPPA * sp.diff(phi2, y))
    return {"phi1": vec(phi1), "phi2": vec(phi2), "g1": grad(phi1), "g2": grad(phi2), "s1": vec(s1), "s2": vec(s2),
            "inward2": g2}


def midpoint_integral(mesh, g):
    """The integral of a callback(points) with the solver's documented edge-midpoint rule (degree 2)."""
    x = mesh.nodes[mesh.triangles]
    mids = np.stack([(x[:, 0] + x[:, 1]) / 2, (x[:, 1] + x[:, 2]) / 2, (x[:, 2] + x[:, 0]) / 2], axis=1)
    return float((np.asarray(g(mids.reshape(-1, 2))).reshape(-1, 3).sum(1) * mesh.areas() / 3).sum())


def ep5(levels=EP5_LEVELS):
    fl = ep5_fields()
    out = {k: [] for k in ("phi1_L2", "phi2_L2", "phi1_H1", "phi2_H1", "solid_balance", "electrolyte_balance",
                           "iterations")}
    for n in levels:
        m = layered_rectangle_mesh([1.0], 1.0, n, n, region_names=["electrode"])
        pe = E.PorousElectrode(specific_interfacial_area=EP5_A, electrical_conductivity=EP5_SIGMA,
                               reaction=E.ElectrodeReaction(exchange_current_density=EP5_I0,
                                                            anodic_transfer_coefficient=EP5_AA,
                                                            cathodic_transfer_coefficient=EP5_AC))
        r = E.solve_secondary_current_distribution(
            m, electrical_conductivity=EP5_KAPPA, temperature=T, porous_regions={"electrode": pe},
            prescribed_electrode_potential={"left": fl["phi1"], "top": fl["phi1"]},
            prescribed_electric_potential={"bottom": fl["phi2"], "right": fl["phi2"]},
            inward_current_density={"left": fl["inward2"], "top": fl["inward2"]},
            current_source_density={"electrode": fl["s1"], "electrolyte": fl["s2"]})
        for key, uh, ex, gex in (("phi1", r.electrode_potential, fl["phi1"], fl["g1"]),
                                 ("phi2", r.electric_potential, fl["phi2"], fl["g2"])):
            e, nrm = l2_error(m, np.asarray(uh), ex)
            out[key + "_L2"].append(e / nrm)
            e, nrm = h1_error(m, np.asarray(uh), gex)
            out[key + "_H1"].append(e / nrm)
        # EP4: solid inflow = F - S_1, electrolyte inflow = -F - S_2 (F the reaction integral, S the source totals)
        Fr = r.faradaic_current_per_depth["electrode"]
        S1, S2 = midpoint_integral(m, fl["s1"]), midpoint_integral(m, fl["s2"])
        cur = r.inward_current_per_depth
        inflow1 = cur["left"] + cur["top"] - _neumann_total(m, fl["inward2"], ("left", "top"))
        inflow2 = cur["bottom"] + cur["right"] + _neumann_total(m, fl["inward2"], ("left", "top"))
        scale = max(abs(Fr), abs(S1), abs(S2))
        out["solid_balance"].append(abs(inflow1 - (Fr - S1)) / scale)
        out["electrolyte_balance"].append(abs(inflow2 - (-Fr - S2)) / scale)
        out["iterations"].append(r.iteration_count)
    return out


def _neumann_total(mesh, g, tags):
    """The integral of an inward density callback(points, normals) over edge tags, 3-point Gauss per edge (the
    solver's documented rule)."""
    G = np.array([0.5 - math.sqrt(0.15), 0.5, 0.5 + math.sqrt(0.15)])
    W = np.array([5.0, 8.0, 5.0]) / 18.0
    total = 0.0
    for tag in tags:
        e = np.asarray(mesh.boundary_edges[tag]).reshape(-1, 2)
        a, b = mesh.nodes[e[:, 0]], mesh.nodes[e[:, 1]]
        d = b - a
        length = np.hypot(d[:, 0], d[:, 1])
        n = {"left": (-1.0, 0.0), "right": (1.0, 0.0), "bottom": (0.0, -1.0), "top": (0.0, 1.0)}[tag]
        pts = a[:, None, :] + G[None, :, None] * d[:, None, :]
        vals = np.asarray(g(pts.reshape(-1, 2), np.tile(n, (pts.size // 2, 1)))).reshape(-1, 3)
        total += float((length[:, None] * W[None, :] * vals).sum())
    return total


# -- EP6: transport ---------------------------------------------------------------------------------------------
EP6A_FACTORS = (0.1, 0.5)
EP6_D = 1e-9


def ep6a(factor, nx=32):
    """Diffusion through a free layer [0, L] and a porous layer [L, 2L] (supporting-electrolyte mode)."""
    L1 = L2 = EP_L
    ch, cl = 10.0, 2.0
    m, h = _strip(nx, layers=(L1, L2), names=("free", "porous"))
    sp_ = [E.Species(name="O", charge_number=0, diffusion_coefficient=EP6_D)]
    r = E.solve_tertiary_current_distribution(
        m, species=sp_, temperature=T, bulk={}, transport="supporting-electrolyte", electrical_conductivity=1.0,
        prescribed_concentration={"left": {"O": ch}, "right": {"O": cl}}, prescribed_electric_potential={"left": 0.0},
        initial_concentration={"O": ch},
        porous_regions={"porous": E.PorousMedium(porosity=0.4, effective_transport_factor=factor)})
    N = (ch - cl) / (L1 / EP6_D + L2 / (factor * EP6_D))
    flux = r.inward_species_rate_per_depth["left"]["O"] / h
    out_flux = -r.inward_species_rate_per_depth["right"]["O"] / h
    return {"flux": abs(flux - N) / N, "flux_out": abs(out_flux - N) / N, "neutrality": 0.0}


EP6_Z = (2, -1, -1)  # M (reacting), X, Y (eliminated; shares its sign with X)
EP6_DS = (0.7e-9, 2.0e-9, 1.0e-9)
EP6_EPS, EP6_FACTOR = 0.4, 0.25


def ep6_species():
    return [E.Species(name=n, charge_number=z, diffusion_coefficient=D) for n, z, D in zip("MXY", EP6_Z, EP6_DS)]


def _ep6_reaction(cref, i0):
    # M2+ + 2 e- = M(s): anodic dissolution produces M; the cathodic rate is first order in c_M
    return E.ElectrodeReaction(exchange_current_density=i0, electrons=2, stoichiometry={"M": 1.0},
                               cathodic_orders={"M": 1.0}, reference_concentration={"M": cref})


EP6B_LEVELS = (8, 16, 32, 64, 128)
EP6B_A, EP6B_SIGMA, EP6B_I0, EP6B_CREF = 1.0, 1e-3, 2e-4, 1.0


def ep6b_fields():
    sp, x, y, vec, grad, inward = _sympy_tools()
    cM = 1 + sp.Rational(3, 10) * sp.sin(sp.pi * x) * sp.cos(sp.pi * y)
    cX = sp.Rational(3, 2) + sp.Rational(1, 5) * sp.cos(sp.pi * x / 2) * sp.sin(sp.pi * y)
    cY = 2 * cM - cX  # electroneutral: 2 c_M - c_X - c_Y = 0
    phi2 = sp.Rational(1, 2) / f * sp.cos(sp.pi * x) * sp.sin(sp.pi * y)
    phi1 = (sp.Rational(4, 5) * sp.cos(sp.pi * x) + sp.Rational(2, 5) * sp.cos(sp.pi * y)) / f
    eta = phi1 - phi2
    aa = ac = 0.5
    i_n = EP6B_I0 * (sp.exp(aa * f * eta) - cM / EP6B_CREF * sp.exp(-ac * f * eta))
    conc = {"M": cM, "X": cX, "Y": cY}
    src, flux = {}, {}
    for (nm, c), z, D in zip(conc.items(), EP6_Z, EP6_DS):
        Nx = -EP6_FACTOR * D * (sp.diff(c, x) + z * c * f * sp.diff(phi2, x))
        Ny = -EP6_FACTOR * D * (sp.diff(c, y) + z * c * f * sp.diff(phi2, y))
        nu = 1.0 if nm == "M" else 0.0
        # div N = a nu i_n/(n F) + s
        src[nm] = vec(sp.diff(Nx, x) + sp.diff(Ny, y) - EP6B_A * nu * i_n / (2 * F))
        flux[nm] = inward(Nx, Ny)
    lap = sp.diff(phi1, x, 2) + sp.diff(phi1, y, 2)
    s1 = -EP6B_SIGMA * lap + EP6B_A * i_n
    return {"c": {k: vec(v) for k, v in conc.items()}, "gc": {k: grad(v) for k, v in conc.items()},
            "phi1": vec(phi1), "phi2": vec(phi2), "g1": grad(phi1), "g2": grad(phi2), "src": src, "flux": flux,
            "s1": vec(s1)}


def neutrality(result):
    c = result.concentration
    q = sum(z * np.asarray(c[n]) for n, z in zip("MXY", EP6_Z))
    return float(np.abs(q).max() / max(np.abs(np.asarray(c[n])).max() for n in "MXY"))


def ep6b(levels=EP6B_LEVELS):
    fl = ep6b_fields()
    keys = [f"{v}_{k}" for v in ("M", "X", "Y", "phi1", "phi2") for k in ("L2", "H1")]
    out = {k: [] for k in keys + ["neutrality", "iterations"]}
    for n in levels:
        m = layered_rectangle_mesh([1.0], 1.0, n, n, region_names=["electrode"])
        pe = E.PorousElectrode(specific_interfacial_area=EP6B_A, electrical_conductivity=EP6B_SIGMA,
                               reaction=_ep6_reaction(EP6B_CREF, EP6B_I0), porosity=EP6_EPS,
                               effective_transport_factor=EP6_FACTOR)
        bulk = {tag: E.ElectrolyteBulk(concentration=fl["c"], electric_potential=fl["phi2"])
                for tag in ("left", "bottom")}
        r = E.solve_tertiary_current_distribution(
            m, species=ep6_species(), temperature=T, bulk=bulk,
            inward_species_flux={tag: fl["flux"] for tag in ("right", "top")}, species_source_density=fl["src"],
            porous_regions={"electrode": pe}, prescribed_electrode_potential={"left": fl["phi1"], "top": fl["phi1"]},
            current_source_density={"electrode": fl["s1"]})
        fields = [(nm, r.concentration[nm], fl["c"][nm], fl["gc"][nm]) for nm in "MXY"]
        fields += [("phi1", r.electrode_potential, fl["phi1"], fl["g1"]),
                   ("phi2", r.electric_potential, fl["phi2"], fl["g2"])]
        for key, uh, ex, gex in fields:
            e, nrm = l2_error(m, np.asarray(uh), ex)
            out[key + "_L2"].append(e / nrm)
            e, nrm = h1_error(m, np.asarray(uh), gex)
            out[key + "_H1"].append(e / nrm)
        out["neutrality"].append(neutrality(r))
        out["iterations"].append(r.iteration_count)
    return out


EP6C_NX, EP6C_STEPS = 64, 128
EP6C_C = {"M": 10.0, "X": 12.0, "Y": 8.0}  # bulk, electroneutral: 2*10 - 12 - 8 = 0
EP6C_STEP = -0.05  # collector potential after the step, V
EP6C_A, EP6C_SIGMA, EP6C_I0 = 1e5, 10.0, 1.0


def ep6c(nx=EP6C_NX, steps=EP6C_STEPS):
    """1D porous electrode [0, L]: bulk electrolyte at x = 0 (the separator side), collector at x = L stepped from
    the equilibrium potential 0 to EP6C_STEP. Per step and species: |d(int eps c) + dt (net outflow) - dt
    (reaction source)| / int eps c."""
    m, h = _strip(nx)
    t_end = 0.1 * EP_L ** 2 / EP6_D
    times = np.linspace(0.0, t_end, steps + 1)
    pe = E.PorousElectrode(specific_interfacial_area=EP6C_A, electrical_conductivity=EP6C_SIGMA,
                           reaction=_ep6_reaction(EP6C_C["M"], EP6C_I0), porosity=EP6_EPS,
                           effective_transport_factor=EP6_FACTOR)
    r = E.solve_tertiary_current_distribution(
        m, species=ep6_species(), temperature=T,
        bulk={"left": E.ElectrolyteBulk(concentration=EP6C_C, electric_potential=0.0)},
        porous_regions={"electrode": pe}, prescribed_electrode_potential={"right": EP6C_STEP}, time=times)
    w = np.zeros(len(m.nodes))  # int eps c = sum_T eps area/3 sum_k c_k
    np.add.at(w, m.triangles, (EP6_EPS * m.areas() / 3)[:, None] * np.ones((1, 3)))
    worst = {n: 0.0 for n in "MXY"}
    neutral = []
    for k in range(1, len(times)):
        dt = times[k] - times[k - 1]
        a_, b_ = r.states[k - 1], r.states[k]
        Ir = b_.faradaic_current_per_depth["electrode"]
        for n in "MXY":
            content = float(w @ np.asarray(b_.concentration[n]))
            change = content - float(w @ np.asarray(a_.concentration[n]))
            inflow = b_.inward_species_rate_per_depth["left"][n]
            source = (1.0 if n == "M" else 0.0) * Ir / (2 * F)
            worst[n] = max(worst[n], abs(change - dt * inflow - dt * source) / content)
        neutral.append(neutrality(b_))
    cM = np.asarray(r.states[-1].concentration["M"])
    return {"conservation": worst, "neutrality": max(neutral), "depletion": float(1 - cM.min() / EP6C_C["M"]),
            "current": r.states[-1].faradaic_current_per_depth["electrode"] / h}
