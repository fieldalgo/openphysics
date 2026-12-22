# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases EC1-EC9 of the electrochemistry validation (docs/packages/galerkin/electrochemistry_validation.md).

Not a test module. Each ``ecN`` function runs the case's mesh or time ladder and returns the measured numbers; the
references are closed forms, or scalar roots (brentq) of closed-form relations, coded here from the formulas and
independent of the solver's assembly. test_electrochemistry.py checks them against the registered thresholds.
"""
import math

import numpy as np
from scipy.optimize import brentq

from galerkin import Mesh, annulus_mesh, rectangle_mesh
from galerkin import electrochemistry as E

T = 298.15
F = E.FARADAY_CONSTANT
f = F / (E.MOLAR_GAS_CONSTANT * T)
RING_LEVELS = [(8, 64), (16, 128), (32, 256), (64, 512)]


def order(errors):
    """Observed order over the last two levels (each level halves h)."""
    return math.log2(errors[-2] / errors[-1])


def _root(g, lo, hi):
    return brentq(g, lo, hi, xtol=1e-300, rtol=1e-14, maxiter=500)


def _tri_quadrature(mesh):
    """Degree-2 rule on each triangle: points (T, 3, 2) at (2/3, 1/6, 1/6) etc., weights area/3."""
    x = mesh.nodes[mesh.triangles]
    bary = np.array([[2 / 3, 1 / 6, 1 / 6], [1 / 6, 2 / 3, 1 / 6], [1 / 6, 1 / 6, 2 / 3]])
    pts = np.einsum("qk,tkd->tqd", bary, x)
    det = (x[:, 1, 0] - x[:, 0, 0]) * (x[:, 2, 1] - x[:, 0, 1]) - (x[:, 2, 0] - x[:, 0, 0]) * (x[:, 1, 1] - x[:, 0, 1])
    return pts, bary, np.abs(det) / 6.0


def l2_error(mesh, uh, exact):
    """(||u_h - u||_L2, ||u||_L2) with the degree-2 rule."""
    pts, bary, w = _tri_quadrature(mesh)
    uq = np.einsum("qk,tk->tq", bary, uh[mesh.triangles])
    ex = exact(pts.reshape(-1, 2)).reshape(uq.shape)
    return math.sqrt(float((w[:, None] * (uq - ex) ** 2).sum())), math.sqrt(float((w[:, None] * ex ** 2).sum()))


def h1_error(mesh, uh, grad_exact):
    pts, bary, w = _tri_quadrature(mesh)
    x = mesh.nodes[mesh.triangles]
    det = (x[:, 1, 0] - x[:, 0, 0]) * (x[:, 2, 1] - x[:, 0, 1]) - (x[:, 2, 0] - x[:, 0, 0]) * (x[:, 1, 1] - x[:, 0, 1])
    g = np.empty((len(x), 3, 2))
    for k, (a, b) in enumerate(((1, 2), (2, 0), (0, 1))):
        g[:, k, 0] = (x[:, a, 1] - x[:, b, 1]) / det
        g[:, k, 1] = (x[:, b, 0] - x[:, a, 0]) / det
    gh = np.einsum("tk,tkd->td", uh[mesh.triangles], g)
    ge = grad_exact(pts.reshape(-1, 2)).reshape(len(x), 3, 2)
    return (math.sqrt(float((w[:, None] * ((ge - gh[:, None, :]) ** 2).sum(-1)).sum())),
            math.sqrt(float((w[:, None] * (ge ** 2).sum(-1)).sum())))


def charge_sum(result):
    currents = list(result.inward_current_per_depth.values())
    return abs(sum(currents)) / max(abs(c) for c in currents)


# -- EC1: primary distribution between eccentric cylinders ---------------------------------------------------
EC1_D, EC1_A, EC1_V, EC1_KAPPA = 0.3, 0.25, 1.0, 1.0


def eccentric_mesh(n_r, n_theta):
    """annulus_mesh(0.25, 1) with x -> x + 0.3 (1 - |x|)/0.75 e_x: the inner circle becomes |z - 0.3| = 0.25."""
    m = annulus_mesh(EC1_A, 1.0, n_r, n_theta)
    r = np.hypot(m.nodes[:, 0], m.nodes[:, 1])
    nodes = m.nodes.copy()
    nodes[:, 0] += EC1_D * (1.0 - r) / (1.0 - EC1_A)
    return Mesh(nodes, m.triangles, m.boundary, m.boundary_edges)


def ec1_reference():
    d, a = EC1_D, EC1_A
    b = 1 + d * d - a * a
    disc = math.sqrt(b * b - 4 * d * d)
    p = [x for x in ((b - disc) / (2 * d), (b + disc) / (2 * d)) if abs(x - d) < a][0]
    q = 1 / p
    k_out = abs(p)  # |z - p|/|z - q| on |z| = 1
    k_in = abs(complex(d + a) - p) / abs(complex(d + a) - q)
    A = EC1_V / (math.log(k_in) - math.log(k_out))
    B = -A * math.log(k_out)

    def phi(x):
        z = x[:, 0] + 1j * x[:, 1]
        return A * np.log(np.abs(z - p) / np.abs(z - q)) + B

    def density(x):  # |current density| = kappa |grad phi|
        z = x[:, 0] + 1j * x[:, 1]
        return EC1_KAPPA * abs(A) * np.abs(1 / (z - p) - 1 / (z - q))

    return {"I": 2 * math.pi * EC1_KAPPA * abs(A), "phi": phi, "density": density,
            "ratio": float(density(np.array([[d + a, 0.0]]))[0] / density(np.array([[d - a, 0.0]]))[0])}


def ec1(levels=RING_LEVELS):
    ref = ec1_reference()
    out = {"I_err": [], "phi_err": [], "density_err": [], "ratio_err": [], "charge": [], "iterations": []}
    for n_r, n_t in levels:
        m = eccentric_mesh(n_r, n_t)
        r = E.solve_secondary_current_distribution(m, electrical_conductivity=EC1_KAPPA, temperature=T,
                                                   prescribed_electric_potential={"inner": EC1_V, "outer": 0.0})
        out["I_err"].append(abs(r.inward_current_per_depth["inner"] / ref["I"] - 1))
        e, norm = l2_error(m, np.asarray(r.electric_potential), ref["phi"])
        area = math.pi * (1 - EC1_A ** 2)
        out["phi_err"].append(e / (abs(EC1_V) * math.sqrt(area)))
        nodes, jh = r.inward_current_density["inner"]
        ex = ref["density"](m.nodes[nodes])
        # lumped edge measure of the inner nodes
        edges = m.boundary_edges["inner"]
        L = np.hypot(*(m.nodes[edges[:, 1]] - m.nodes[edges[:, 0]]).T)
        meas = np.zeros(len(m.nodes))
        np.add.at(meas, edges[:, 0], L / 2)
        np.add.at(meas, edges[:, 1], L / 2)
        w = meas[nodes]
        out["density_err"].append(math.sqrt(float((w * (np.asarray(jh) - ex) ** 2).sum() / (w * ex ** 2).sum())))
        jh = np.asarray(jh)
        out["ratio_err"].append(abs((jh.max() / jh.min()) / ref["ratio"] - 1))
        out["charge"].append(charge_sum(r))
        out["iterations"].append(r.iteration_count)
    return out


# -- EC2/EC3: secondary distribution on a concentric annulus -------------------------------------------------
RING_A, RING_R, RING_KAPPA = 0.5, 1.0, 1.0


def _ring_i0(wagner, aa, ac):
    return RING_KAPPA / (RING_A * wagner * (aa + ac) * f)


def ec2(wagner, levels=RING_LEVELS):
    aa = ac = 0.5
    i0 = _ring_i0(wagner, aa, ac)
    G = i0 * (aa + ac) * f
    V = 1.0 / f
    A = G * V / (G * math.log(RING_A / RING_R) - RING_KAPPA / RING_A)
    I = -2 * math.pi * RING_KAPPA * A
    errs, charge = [], []
    for n_r, n_t in levels:
        m = annulus_mesh(RING_A, RING_R, n_r, n_t)
        r = E.solve_secondary_current_distribution(
            m, electrical_conductivity=RING_KAPPA, temperature=T, prescribed_electric_potential={"outer": 0.0},
            electrodes={"inner": E.ElectrodeReaction(electrode_potential=V, exchange_current_density=i0,
                                                     kinetics="linear")})
        errs.append(abs(r.inward_current_per_depth["inner"] / I - 1))
        charge.append(charge_sum(r))
    return {"I_err": errs, "charge": charge}


def ec3_reference(fV, i0, aa=0.3, ac=0.7):
    V = fV / f
    lg = math.log(RING_A / RING_R)

    def g(A):
        eta = V - A * lg
        return -RING_KAPPA * A / RING_A - i0 * (math.exp(aa * f * eta) - math.exp(-ac * f * eta))

    # g is decreasing in A; the root lies between the primary (A = V/lg) and zero
    lo, hi = sorted((0.0, V / lg))
    A = _root(g, lo - 1e-30, hi + 1e-30) if fV else 0.0
    return -2 * math.pi * RING_KAPPA * A


EC3_POTENTIALS = (-10.0, -1.0, -0.1, 0.1, 1.0, 10.0)


def ec3(fV, levels=RING_LEVELS):
    aa, ac = 0.3, 0.7
    i0 = _ring_i0(1.0, aa, ac)
    I = ec3_reference(fV, i0, aa, ac)
    errs, charge, its = [], [], []
    for n_r, n_t in levels:
        m = annulus_mesh(RING_A, RING_R, n_r, n_t)
        r = E.solve_secondary_current_distribution(
            m, electrical_conductivity=RING_KAPPA, temperature=T, prescribed_electric_potential={"outer": 0.0},
            electrodes={"inner": E.ElectrodeReaction(electrode_potential=fV / f, exchange_current_density=i0,
                                                     anodic_transfer_coefficient=aa,
                                                     cathodic_transfer_coefficient=ac)})
        errs.append(abs(r.inward_current_per_depth["inner"] / I - 1))
        charge.append(charge_sum(r))
        its.append(r.iteration_count)
    return {"I_err": errs, "charge": charge, "iterations": its}


# -- EC4: Butler-Volmer limits on a 1D strip -----------------------------------------------------------------
STRIP_L = 1e-3
EC4_I0, EC4_AA, EC4_AC = 10.0, 0.3, 0.7


def _bv(eta, i0=EC4_I0, aa=EC4_AA, ac=EC4_AC):
    return i0 * (math.exp(aa * f * eta) - math.exp(-ac * f * eta))


def _strip_secondary(fV, kappa, kinetics="butler-volmer", nx=64):
    m = rectangle_mesh(STRIP_L, STRIP_L / 10, nx, 1)
    r = E.solve_secondary_current_distribution(
        m, electrical_conductivity=kappa, temperature=T, prescribed_electric_potential={"right": 0.0},
        electrodes={"left": E.ElectrodeReaction(electrode_potential=fV / f, exchange_current_density=EC4_I0,
                                                anodic_transfer_coefficient=EC4_AA,
                                                cathodic_transfer_coefficient=EC4_AC, kinetics=kinetics)})
    height = STRIP_L / 10
    phi0 = float(np.mean(np.asarray(r.electric_potential)[m.boundary["left"]]))
    return r.inward_current_per_depth["left"] / height, phi0, r


def ec4():
    kappa = 1.0
    out = {"curve": [], "zero": None, "linear": [], "tafel": {}}
    for fV in np.linspace(-20, 20, 41):
        ih, _, r = _strip_secondary(float(fV), kappa)
        if fV == 0:
            out["zero"] = abs(ih) / EC4_I0
            continue
        V = fV / f
        g = lambda p0: kappa * p0 / STRIP_L - _bv(V - p0)
        p0 = _root(g, -abs(V) - 1, abs(V) + 1)
        out["curve"].append((float(fV), abs(ih / (kappa * p0 / STRIP_L) - 1), r.iteration_count))
    G = EC4_I0 * (EC4_AA + EC4_AC) * f
    for fV in (-1e-3, -1e-4, 1e-4, 1e-3):
        ih, _, _ = _strip_secondary(fV, kappa)
        V = fV / f
        i_lin = kappa / STRIP_L * (G * V / (kappa / STRIP_L + G))
        out["linear"].append((fV, abs(ih / i_lin - 1)))
    big = 1e8 * STRIP_L * EC4_I0 / f  # f kappa / (L i0) = 1e8
    pts = {}
    for fV in (10.0, 14.0, -10.0, -14.0):
        ih, phi0, _ = _strip_secondary(fV, big)
        pts[fV] = (f * (fV / f - phi0), math.log(abs(ih)))
    out["tafel"]["anodic"] = (pts[14.0][1] - pts[10.0][1]) / (pts[14.0][0] - pts[10.0][0])
    out["tafel"]["cathodic"] = -(pts[-14.0][1] - pts[-10.0][1]) / (pts[-14.0][0] - pts[-10.0][0])
    return out


# -- EC5: limiting current in a Nernst diffusion layer --------------------------------------------------------
EC5_DELTA, EC5_CB, EC5_D = 1e-4, 100.0, 1e-9
EC5_NX = (16, 32, 64, 128, 256)
EC5_CATHODIC = tuple([-0.5 * k for k in range(0, 21)] + [-15.0, -20.0, -30.0, -40.0])
EC5_ANODIC = (1.0, 2.0, 3.0, 4.0, 5.0)


def ec5_setup(mode):
    zp, zm = 2, -1
    if mode == "supporting":
        ilim = -zp * F * EC5_D * EC5_CB / EC5_DELTA
        kappa = f * abs(ilim) * EC5_DELTA
        species = [E.Species(name="M", charge_number=zp, diffusion_coefficient=EC5_D)]
        conc = {"M": EC5_CB}
    else:
        ilim = -zp * F * EC5_D * (1 - zp / zm) * EC5_CB / EC5_DELTA
        kappa = None
        species = [E.Species(name="M", charge_number=zp, diffusion_coefficient=EC5_D),
                   E.Species(name="X", charge_number=zm, diffusion_coefficient=2 * EC5_D)]
        conc = {"M": EC5_CB, "X": -zp * EC5_CB / zm}
    return {"zp": zp, "zm": zm, "ilim": ilim, "kappa": kappa, "species": species, "conc": conc,
            "i0": 0.1 * abs(ilim)}


def ec5_reference(mode, fV):
    s = ec5_setup(mode)
    V, i0, cb, zp, zm = fV / f, s["i0"], EC5_CB, s["zp"], s["zm"]
    if mode == "supporting":
        def cs(i):
            return cb + i * EC5_DELTA / (zp * F * EC5_D)

        def phi0(i):
            return i * EC5_DELTA / s["kappa"]
    else:
        def cs(i):
            return cb + i * EC5_DELTA / (zp * F * EC5_D * (1 - zp / zm))

        def phi0(i):
            return math.log(cs(i) / cb) / f

    def g(i):
        eta = V - phi0(i)
        return i - i0 * (math.exp(0.5 * f * eta) - cs(i) / cb * math.exp(-0.5 * f * eta))

    if fV == 0:
        return 0.0, cs, phi0
    ilim = s["ilim"]
    hi = 10 * abs(ilim)
    while g(hi) < 0:
        hi *= 10
    return _root(g, ilim * (1 - 1e-15), hi), cs, phi0


def ec5_run(mode, fV, nx):
    s = ec5_setup(mode)
    m = rectangle_mesh(EC5_DELTA, EC5_DELTA / 10, nx, 1)
    rx = E.ElectrodeReaction(electrode_potential=fV / f, exchange_current_density=s["i0"], electrons=s["zp"],
                             stoichiometry={"M": 1.0}, cathodic_orders={"M": 1.0},
                             reference_concentration={"M": EC5_CB})
    bulk = {"right": E.ElectrolyteBulk(concentration=s["conc"], electric_potential=0.0)}
    kw = {} if mode == "binary" else {"transport": "supporting-electrolyte", "electrical_conductivity": s["kappa"]}
    r = E.solve_tertiary_current_distribution(m, species=s["species"], temperature=T, bulk=bulk,
                                              electrodes={"left": rx}, **kw)
    return m, r, r.inward_current_per_depth["left"] / (EC5_DELTA / 10)


def ec5(mode, nxs=EC5_NX):
    s = ec5_setup(mode)
    out = {"curve": [], "zero": None, "order": None, "limit": None, "c_err": None, "phi_err": None,
           "charge": [], "neutrality": [], "iterations": []}
    finest = nxs[-1]
    for fV in EC5_CATHODIC + EC5_ANODIC:
        m, r, ih = ec5_run(mode, fV, finest)
        out["iterations"].append((fV, r.iteration_count))
        out["charge"].append(charge_sum(r) if fV else 0.0)
        if mode == "binary":
            c = r.concentration
            q = s["zp"] * np.asarray(c["M"]) + s["zm"] * np.asarray(c["X"])
            out["neutrality"].append(float(np.abs(q).max() / max(np.abs(c["M"]).max(), np.abs(c["X"]).max())))
        i_ex, cs, phi0 = ec5_reference(mode, fV)
        if fV == 0:
            out["zero"] = abs(ih) / abs(s["ilim"])
            continue
        out["curve"].append((fV, abs(ih / i_ex - 1)))
        if fV == -40.0:
            out["limit"] = ih / s["ilim"]
        if fV == -2.0:
            x = m.nodes[:, 0]
            c_ex = cs(i_ex) + (EC5_CB - cs(i_ex)) * x / EC5_DELTA
            out["c_err"] = float(np.abs(np.asarray(r.concentration["M"]) - c_ex).max() / EC5_CB)
            if mode == "binary":
                phi_ex = np.log(c_ex / EC5_CB) / f
                out["phi_err"] = float(f * np.abs(np.asarray(r.electric_potential) - phi_ex).max())
    if mode == "binary":
        errs = []
        i_ex, _, _ = ec5_reference(mode, -2.0)
        for nx in nxs:
            _, _, ih = ec5_run(mode, -2.0, nx)
            errs.append(abs(ih / i_ex - 1))
        out["order"] = order(errs)
        out["order_errors"] = errs
    return out


# -- EC6: Cottrell ---------------------------------------------------------------------------------------------
EC6_D, EC6_CB, EC6_Z, EC6_T = 1e-9, 100.0, 2, 1.0
EC6_L = 10 * math.sqrt(EC6_D * EC6_T)
EC6_LEVELS = ((250, 64), (500, 256), (1000, 1024), (2000, 4096))


def cottrell(t):
    return -EC6_Z * F * EC6_CB * math.sqrt(EC6_D / (math.pi * t))


def ec6_run(nx, steps):
    m = rectangle_mesh(EC6_L, EC6_L / 100, nx, 1)
    times = np.linspace(0.0, EC6_T, steps + 1)
    r = E.solve_tertiary_current_distribution(
        m, species=[E.Species(name="O", charge_number=EC6_Z, diffusion_coefficient=EC6_D)], temperature=T,
        transport="supporting-electrolyte", electrical_conductivity=1.0,
        bulk={"right": E.ElectrolyteBulk(concentration={"O": EC6_CB}, electric_potential=0.0)},
        prescribed_concentration={"left": {"O": 0.0}}, initial_concentration={"O": EC6_CB}, time=times)
    height = EC6_L / 100
    current = np.array([np.nan] + [EC6_Z * F * s.inward_species_rate_per_depth["left"]["O"] / height
                                    for s in r.states[1:]])
    return m, r, times, current


def _at_time(times, current, t):
    k = int(np.argmin(np.abs(times - t)))
    assert abs(times[k] - t) <= 1e-12 * EC6_T
    return current[k]


def ec6(levels=EC6_LEVELS, dt_steps=(64, 128, 256, 512)):
    out = {"T": [], "T4": [], "dt": [], "conservation": None}
    for nx, steps in levels:
        m, r, times, cur = ec6_run(nx, steps)
        out["T"].append(abs(_at_time(times, cur, EC6_T) / cottrell(EC6_T) - 1))
        out["T4"].append(abs(_at_time(times, cur, EC6_T / 4) / cottrell(EC6_T / 4) - 1))
        if (nx, steps) == levels[-1]:
            out["conservation"] = species_conservation(m, r, "O")
    for steps in dt_steps:
        _, _, times, cur = ec6_run(levels[-1][0], steps)
        out["dt"].append(abs(_at_time(times, cur, EC6_T) / cottrell(EC6_T) - 1))
    return out


def lumped_area(mesh):
    x = mesh.nodes[mesh.triangles]
    det = (x[:, 1, 0] - x[:, 0, 0]) * (x[:, 2, 1] - x[:, 0, 1]) - (x[:, 2, 0] - x[:, 0, 0]) * (x[:, 1, 1] - x[:, 0, 1])
    m = np.zeros(len(mesh.nodes))
    np.add.at(m, mesh.triangles, np.repeat(np.abs(det)[:, None] / 6.0, 3, axis=1))
    return m


def species_conservation(mesh, result, name):
    """max over steps of |amount change - dt * net inward flux| / amount (EC7a)."""
    w = lumped_area(mesh)  # ∫ c = sum_a c_a ∫ v_a, exact for P1
    worst = 0.0
    for k in range(1, len(result.time)):
        a0 = float(w @ np.asarray(result.states[k - 1].concentration[name]))
        a1 = float(w @ np.asarray(result.states[k].concentration[name]))
        dt = result.time[k] - result.time[k - 1]
        inflow = sum(per[name] for per in result.states[k].inward_species_rate_per_depth.values())
        worst = max(worst, abs(a1 - a0 - dt * inflow) / abs(a0))
    return worst


def ec7_binary_transient(nx=128, steps=256, fV=-5.0):
    s = ec5_setup("binary")
    m = rectangle_mesh(EC5_DELTA, EC5_DELTA / 10, nx, 1)
    rx = E.ElectrodeReaction(electrode_potential=fV / f, exchange_current_density=s["i0"], electrons=s["zp"],
                             stoichiometry={"M": 1.0}, cathodic_orders={"M": 1.0},
                             reference_concentration={"M": EC5_CB})
    times = np.linspace(0.0, 2 * EC5_DELTA ** 2 / EC5_D, steps + 1)
    r = E.solve_tertiary_current_distribution(
        m, species=s["species"], temperature=T, electrodes={"left": rx}, time=times,
        bulk={"right": E.ElectrolyteBulk(concentration=s["conc"], electric_potential=0.0)})
    neutral = 0.0
    for st in r.states:
        q = s["zp"] * np.asarray(st.concentration["M"]) + s["zm"] * np.asarray(st.concentration["X"])
        neutral = max(neutral, float(np.abs(q).max() / np.abs(st.concentration["X"]).max()))
    return {"M": species_conservation(m, r, "M"), "X": species_conservation(m, r, "X"), "neutrality": neutral,
            "charge": max(charge_sum(st) for st in r.states[1:])}


# -- EC8: manufactured binary Nernst-Planck with electroneutrality --------------------------------------------
EC8_LEVELS = (8, 16, 32, 64, 128)
EC8_D, EC8_C0 = 1e-9, 1.0


def ec8_fields():
    import sympy as sp
    x, y = sp.symbols("x y", real=True)
    zp, zm = 2, -1
    Dp, Dm = EC8_D, 2 * EC8_D
    c = EC8_C0 * (1 + sp.Rational(3, 10) * sp.sin(sp.pi * x) * sp.cos(sp.pi * y))
    phi = sp.Rational(1, 2) / f * sp.cos(sp.pi * x) * sp.sin(sp.pi * y)
    cm = -zp * c / zm

    def flux(D, z, cc):
        return [-D * (sp.diff(cc, v) + z * cc * f * sp.diff(phi, v)) for v in (x, y)]

    Np, Nm = flux(Dp, zp, c), flux(Dm, zm, cm)
    sp_src = sp.diff(Np[0], x) + sp.diff(Np[1], y)
    sm_src = sp.diff(Nm[0], x) + sp.diff(Nm[1], y)
    lam = lambda e: sp.lambdify((x, y), e, "numpy")

    def vec(e):
        g = lam(e)
        return lambda p: np.broadcast_to(np.asarray(g(p[:, 0], p[:, 1]), dtype=float), (len(p),)).copy()

    def grad(e):
        gx, gy = lam(sp.diff(e, x)), lam(sp.diff(e, y))
        return lambda p: np.stack([np.broadcast_to(gx(p[:, 0], p[:, 1]), (len(p),)),
                                   np.broadcast_to(gy(p[:, 0], p[:, 1]), (len(p),))], axis=1)

    def inward(Nv):
        nx_, ny_ = lam(Nv[0]), lam(Nv[1])
        return lambda p, n: -(np.asarray(nx_(p[:, 0], p[:, 1])) * n[:, 0] + np.asarray(ny_(p[:, 0], p[:, 1])) * n[:, 1])

    return {"species": [E.Species(name="M", charge_number=zp, diffusion_coefficient=Dp),
                        E.Species(name="X", charge_number=zm, diffusion_coefficient=Dm)], "c": vec(c), "phi": vec(phi),
            "cm": vec(cm), "gc": grad(c), "gphi": grad(phi), "src": {"M": vec(sp_src), "X": vec(sm_src)},
            "flux": {"M": inward(Np), "X": inward(Nm)}}


def ec8(levels=EC8_LEVELS):
    fl = ec8_fields()
    out = {"c_L2": [], "phi_L2": [], "c_H1": [], "phi_H1": [], "neutrality": [], "iterations": []}
    for n in levels:
        m = rectangle_mesh(1.0, 1.0, n, n)
        bulk = {tag: E.ElectrolyteBulk(concentration={"M": fl["c"], "X": fl["cm"]}, electric_potential=fl["phi"])
                for tag in ("left", "right")}
        r = E.solve_tertiary_current_distribution(
            m, species=fl["species"], temperature=T, bulk=bulk,
            inward_species_flux={tag: fl["flux"] for tag in ("top", "bottom")}, species_source_density=fl["src"])
        e, nrm = l2_error(m, np.asarray(r.concentration["M"]), fl["c"])
        out["c_L2"].append(e / nrm)
        e, nrm = l2_error(m, np.asarray(r.electric_potential), fl["phi"])
        out["phi_L2"].append(e / nrm)
        e, nrm = h1_error(m, np.asarray(r.concentration["M"]), fl["gc"])
        out["c_H1"].append(e / nrm)
        e, nrm = h1_error(m, np.asarray(r.electric_potential), fl["gphi"])
        out["phi_H1"].append(e / nrm)
        c = r.concentration
        q = 2 * np.asarray(c["M"]) - np.asarray(c["X"])
        out["neutrality"].append(float(np.abs(q).max() / np.abs(c["X"]).max()))
        out["iterations"].append(r.iteration_count)
    return out


# -- EC9: 2D tertiary demonstration (report) -------------------------------------------------------------------
def partial_cathode_mesh(nx):
    """rectangle_mesh(1e-3, 0.5e-3, nx, nx/2) with the bottom split into 'cathode' (x in [0.25, 0.75] mm) and
    'wall' (the rest)."""
    m = rectangle_mesh(1e-3, 0.5e-3, nx, nx // 2)
    bottom = m.boundary_edges["bottom"]
    mid = m.nodes[bottom].mean(axis=1)[:, 0]
    cat = (mid > 0.25e-3) & (mid < 0.75e-3)
    edges = dict(m.boundary_edges)
    edges["cathode"], edges["wall"] = bottom[cat], bottom[~cat]
    del edges["bottom"]
    bnd = {k: np.unique(v) for k, v in edges.items()}
    return Mesh(m.nodes, m.triangles, bnd, edges)


def ec9(cell_fV=(-2.0, -5.0, -10.0), levels=(32, 64, 128)):
    s = ec5_setup("binary")
    i0 = 0.1 * abs(s["ilim"]) * EC5_DELTA / 0.5e-3
    rows = []
    for fV in cell_fV:
        sols = []
        for nx in levels:
            m = partial_cathode_mesh(nx)
            cat = E.ElectrodeReaction(electrode_potential=fV / f, exchange_current_density=i0, electrons=2,
                                      stoichiometry={"M": 1.0}, cathodic_orders={"M": 1.0},
                                      reference_concentration={"M": EC5_CB})
            an = E.ElectrodeReaction(electrode_potential=0.0, exchange_current_density=i0, electrons=2,
                                     stoichiometry={"M": 1.0}, cathodic_orders={"M": 1.0},
                                     reference_concentration={"M": EC5_CB})
            # the anode (top) also fixes the potential level: its reaction balances the cathode's current
            r = E.solve_tertiary_current_distribution(
                m, species=s["species"], temperature=T, electrodes={"cathode": cat, "top": an},
                bulk={"left": E.ElectrolyteBulk(concentration=s["conc"], electric_potential=None)},
                initial_concentration=s["conc"])
            sols.append((m, r))
        m, r = sols[-1]
        nodes, dens = r.inward_current_density["cathode"]
        rows.append({"fV": fV, "cathode_current": [rr.inward_current_per_depth["cathode"] for _, rr in sols],
                     "iterations": [rr.iteration_count for _, rr in sols],
                     "charge": [charge_sum(rr) for _, rr in sols],
                     "density_x": m.nodes[nodes][:, 0].tolist(), "density": np.asarray(dens).tolist()})
    return rows
