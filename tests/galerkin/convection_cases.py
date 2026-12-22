# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases CV1-CV6 of the electrochemistry convection validation (docs/packages/galerkin/electrochemistry.md, section
Validation).

Not a test module. Each ``cvN`` function runs the case and returns the measured numbers. The references are closed
forms (the 1D through-flow profile, the Leveque mean flux) or a manufactured field (CV2), coded here from the
formulas and independent of the solver's assembly. test_electrochemistry_convection.py checks them against the
registered thresholds (registration and its amendment 1: CV1's profile gate, CV3 at Pe_L = 1e4 with an insulated
wall upstream).

The cell Peclet number is Pe_K = |u_K| h_K/(2 D_min) with h_K the longest edge, as the solver reports it.
"""
import math

import numpy as np

from galerkin import Mesh, rectangle_mesh
from galerkin import electrochemistry as E

from electrochemistry_cases import T, f, l2_error, h1_error
import porous_electrode_cases as P

CV_D = 1e-9  # m^2/s
CV_L = 1e-4  # CV1 length, m
CV_CB = 1.0  # mol/m^3


def _neutral():
    return [E.Species(name="O", charge_number=0, diffusion_coefficient=CV_D)]


def _uniform(u):
    u = np.asarray(u, dtype=float)
    return lambda p: np.tile(u, (len(p), 1))


# -- CV1: 1D through-flow to an electrode at the limiting current ----------------------------------------------
CV1_PE = (1, 10, 50)


def cv1_profile(x, pe, L=CV_L):
    return CV_CB * (1 - np.exp(-pe * x / L)) / (1 - math.exp(-pe))


def cv1_run(pe, nx, time=None, initial=None):
    """u = -U toward x = 0 (c = 0), c = c_b at x = L; one row of square cells."""
    U = pe * CV_D / CV_L
    m = rectangle_mesh(CV_L, CV_L / nx, nx, 1)
    r = E.solve_tertiary_current_distribution(
        m, species=_neutral(), temperature=T, bulk={}, transport="supporting-electrolyte", electrical_conductivity=1.0,
        prescribed_concentration={"left": {"O": 0.0}, "right": {"O": CV_CB}},
        prescribed_electric_potential={"left": 0.0},
        initial_concentration={"O": CV_CB if initial is None else initial}, advection_velocity=_uniform((-U, 0.0)),
        time=time)
    return m, r, U


def cv1(pe):
    n0 = max(8, pe)
    out = {"profile": [], "flux": [], "minimum": [], "maximum": [], "peclet": []}
    for nx in (n0, 2 * n0, 4 * n0, 8 * n0):
        m, r, U = cv1_run(pe, nx)
        c = np.asarray(r.concentration["O"])
        out["profile"].append(float(np.abs(c - cv1_profile(m.nodes[:, 0], pe)).max() / CV_CB))
        N = -r.inward_species_rate_per_depth["left"]["O"] / (CV_L / nx)
        exact = U * CV_CB / (1 - math.exp(-pe))
        out["flux"].append(abs(N - exact) / exact)
        out["minimum"].append(float(c.min() / CV_CB))
        out["maximum"].append(float(c.max() / CV_CB))
        out["peclet"].append(r.maximum_cell_peclet_number)
    return out


# -- CV6 (report): Galerkin oscillation above the supported range ----------------------------------------------
CV6_PE = 200 * math.sqrt(2)  # Pe_K = sqrt(2) Pe/(2 nx): 2, 5, 20 at nx = 100, 40, 10
CV6_NX = (100, 40, 10)


def cv6():
    out = []
    for nx in CV6_NX:
        m, r, _ = cv1_run(CV6_PE, nx)
        c = np.asarray(r.concentration["O"])
        out.append({"nx": nx, "peclet": r.maximum_cell_peclet_number, "min_c": float(c.min() / CV_CB),
                    "max_c": float(c.max() / CV_CB)})
    return out


# -- CV2: 2D manufactured Nernst-Planck, three ions, divergence-free swirl -------------------------------------
CV2_LEVELS = (8, 16, 32, 64, 128)
CV2_U = tuple(2 * min(P.EP6_DS) / (math.sqrt(2) / n) for n in (8, 128))  # max Pe_K = 1 on the coarsest / finest


def cv2_fields(U):
    sp, x, y, vec, grad, inward = P._sympy_tools()
    cM = 1 + sp.Rational(3, 10) * sp.sin(sp.pi * x) * sp.cos(sp.pi * y)
    cX = sp.Rational(3, 2) + sp.Rational(1, 5) * sp.cos(sp.pi * x / 2) * sp.sin(sp.pi * y)
    cY = 2 * cM - cX  # electroneutral: 2 c_M - c_X - c_Y = 0
    phi = sp.Rational(1, 2) / f * sp.cos(sp.pi * x) * sp.sin(sp.pi * y)
    ux = U * sp.sin(sp.pi * x) * sp.cos(sp.pi * y)
    uy = -U * sp.cos(sp.pi * x) * sp.sin(sp.pi * y)  # divergence-free, u . n = 0 on the unit square's sides
    conc = {"M": cM, "X": cX, "Y": cY}
    src, flux = {}, {}
    for (nm, c), z, D in zip(conc.items(), P.EP6_Z, P.EP6_DS):
        Nx = -D * (sp.diff(c, x) + z * c * f * sp.diff(phi, x)) + c * ux
        Ny = -D * (sp.diff(c, y) + z * c * f * sp.diff(phi, y)) + c * uy
        src[nm] = vec(sp.diff(Nx, x) + sp.diff(Ny, y))
        flux[nm] = inward(Nx, Ny)
    gx, gy = sp.lambdify((x, y), ux, "numpy"), sp.lambdify((x, y), uy, "numpy")

    def velocity(p):
        return np.stack([np.broadcast_to(gx(p[:, 0], p[:, 1]), (len(p),)),
                         np.broadcast_to(gy(p[:, 0], p[:, 1]), (len(p),))], axis=1)

    return {"c": {k: vec(v) for k, v in conc.items()}, "gc": {k: grad(v) for k, v in conc.items()},
            "phi": vec(phi), "gphi": grad(phi), "src": src, "flux": flux, "u": velocity}


def cv2(U, levels=CV2_LEVELS):
    fl = cv2_fields(U)
    keys = [f"{v}_{k}" for v in ("M", "X", "Y", "phi") for k in ("L2", "H1")]
    out = {k: [] for k in keys + ["peclet", "divergence", "neutrality"]}
    for n in levels:
        m = rectangle_mesh(1.0, 1.0, n, n)
        bulk = {tag: E.ElectrolyteBulk(concentration=fl["c"], electric_potential=fl["phi"])
                for tag in ("left", "bottom")}
        r = E.solve_tertiary_current_distribution(
            m, species=P.ep6_species(), temperature=T, bulk=bulk,
            inward_species_flux={tag: fl["flux"] for tag in ("right", "top")}, species_source_density=fl["src"],
            advection_velocity=fl["u"])
        fields = [(nm, r.concentration[nm], fl["c"][nm], fl["gc"][nm]) for nm in "MXY"]
        fields.append(("phi", r.electric_potential, fl["phi"], fl["gphi"]))
        for key, uh, ex, gex in fields:
            e, nrm = l2_error(m, np.asarray(uh), ex)
            out[key + "_L2"].append(e / nrm)
            e, nrm = h1_error(m, np.asarray(uh), gex)
            out[key + "_H1"].append(e / nrm)
        out["peclet"].append(r.maximum_cell_peclet_number)
        out["divergence"].append(r.volumetric_flow_rate_per_depth)
        out["neutrality"].append(P.neutrality(r))
    return out


# -- CV3: Leveque boundary layer (amendment 1) -----------------------------------------------------------------
CV3_L = 1e-3  # electrode length, m
CV3_PE = 1e4  # gamma L^2 / D


def _graded(total, d0, g, dmax):
    """Spacings from d0 growing by g, capped at dmax, scaled to sum exactly to total."""
    out, s, d = [], 0.0, d0
    while s < total:
        out.append(d)
        s += d
        d = min(d * g, dmax)
    out = np.array(out)
    return out * total / out.sum()


def leveque_mesh(L, H, layer, d0x, dmaxx, d0y, dmaxy, g=1.1):
    """Structured mesh of [-L/2, L] x [0, H], graded towards y = 0 and towards x = 0 from both sides. Edge tags:
    inlet (x = -L/2), outlet (x = L), top, wall (y = 0, x < 0) and electrode (y = 0, x >= 0)."""
    right = np.concatenate([[0.0], np.cumsum(_graded(L, d0x, g, dmaxx))])
    left = -np.cumsum(_graded(L / 2, d0x, g, dmaxx))[::-1]
    x = np.concatenate([left, right])
    y_layer = np.concatenate([[0.0], np.cumsum(_graded(layer, d0y, g, dmaxy))])
    y = np.concatenate([y_layer, layer + np.cumsum(_graded(H - layer, dmaxy, g, 50 * dmaxy))])
    nx, ny = len(x) - 1, len(y) - 1
    X, Y = np.meshgrid(x, y, indexing="xy")
    nodes = np.column_stack([X.ravel(), Y.ravel()])

    def nid(i, j):
        return j * (nx + 1) + i

    I, J = (a.ravel() for a in np.meshgrid(np.arange(nx), np.arange(ny), indexing="xy"))
    n00, n10, n01, n11 = nid(I, J), nid(I + 1, J), nid(I, J + 1), nid(I + 1, J + 1)
    tris = np.concatenate([np.stack([n00, n10, n11], 1), np.stack([n00, n11, n01], 1)])
    # the top-left cell takes the other diagonal, so that no triangle has all three vertices on the inlet and the
    # top (Taylor-Hood with the velocity prescribed there, CV5)
    k = (ny - 1) * nx
    tris[k] = [n00[k], n10[k], n01[k]]
    tris[nx * ny + k] = [n10[k], n11[k], n01[k]]
    i0 = len(left)  # x[i0] == 0
    cols, rows = np.arange(nx), np.arange(ny)
    edges = {"inlet": np.stack([nid(0, rows), nid(0, rows + 1)], 1),
             "outlet": np.stack([nid(nx, rows), nid(nx, rows + 1)], 1),
             "top": np.stack([nid(cols, ny), nid(cols + 1, ny)], 1),
             "wall": np.stack([nid(cols[:i0], 0), nid(cols[:i0] + 1, 0)], 1),
             "electrode": np.stack([nid(cols[i0:], 0), nid(cols[i0:] + 1, 0)], 1)}
    return Mesh(nodes, tris, {k: np.unique(v) for k, v in edges.items()}, edges)


def layer_peclet(mesh, gamma, ymax):
    """max Pe_K over the triangles that reach y <= ymax, for the shear flow (gamma y, 0)."""
    xt = mesh.nodes[mesh.triangles]
    h = np.max(np.stack([np.hypot(*(xt[:, (k + 1) % 3] - xt[:, k]).T) for k in range(3)], 1), 1)
    sel = xt[:, :, 1].min(1) <= ymax
    return float((gamma * xt[:, :, 1].max(1) * h / (2 * CV_D))[sel].max())


def leveque_setup(pe, level, coarse=False):
    """(mesh, gamma, delta, H): level 0, 1, 2 refine every spacing by sqrt(2); coarse=True is the CV5 mesh, which
    has no Peclet condition."""
    L = CV3_L
    gamma = pe * CV_D / L ** 2
    delta = (CV_D * L / gamma) ** (1 / 3)
    H = 10 * delta
    s = 2 ** (level / 2)
    if coarse:
        m = leveque_mesh(L, H, 3 * delta, 1e-4 * L, 2e-2 * L, 2e-4 * L, 1e-2 * L)
    else:
        m = leveque_mesh(L, H, 3 * delta, 1e-5 * L / s, 1e-3 * L / s, 5e-5 * L / s, 0.95e-3 * L / s)
    return m, gamma, delta, H


def leveque_mean_flux(gamma, L=CV3_L):
    return 1.5 * CV_D * CV_CB * (gamma / (9 * CV_D * L)) ** (1 / 3) / math.gamma(4 / 3)


def _channel_solve(m, velocity, time=None):
    return E.solve_tertiary_current_distribution(
        m, species=_neutral(), temperature=T, bulk={}, transport="supporting-electrolyte", electrical_conductivity=1.0,
        prescribed_concentration={"inlet": {"O": CV_CB}, "top": {"O": CV_CB}, "electrode": {"O": 0.0}},
        prescribed_electric_potential={"inlet": 0.0}, initial_concentration={"O": CV_CB},
        advection_velocity=velocity, outflow_boundaries=("outlet",), time=time)


def cv3(levels=(0, 1, 2)):
    out = {"deviation": [], "layer_peclet": [], "nodes": [], "max_peclet": [], "local": None}
    for lev in levels:
        m, gamma, delta, H = leveque_setup(CV3_PE, lev)
        r = _channel_solve(m, lambda p, g=gamma: np.stack([g * p[:, 1], 0 * p[:, 1]], 1))
        mean = -r.inward_species_rate_per_depth["electrode"]["O"] / CV3_L
        out["deviation"].append(mean / leveque_mean_flux(gamma) - 1)
        out["layer_peclet"].append(layer_peclet(m, gamma, 3 * delta))
        out["nodes"].append(len(m.nodes))
        out["max_peclet"].append(r.maximum_cell_peclet_number)
    # report: local flux D c(x, y_1)/y_1 at the first row against the Leveque x^{-1/3} law, finest level
    c = np.asarray(r.concentration["O"])
    y1 = np.unique(m.nodes[:, 1])[1]
    row = np.isclose(m.nodes[:, 1], y1) & (m.nodes[:, 0] > 0)
    xs = m.nodes[row, 0]
    order_ = np.argsort(xs)
    xs, local = xs[order_], (CV_D * c[row] / y1)[order_]
    lev_local = CV_D * CV_CB * (gamma / (9 * CV_D * xs)) ** (1 / 3) / math.gamma(4 / 3)
    out["local"] = {f"{xf:g}": float(np.interp(xf * CV3_L, xs, local / lev_local)) for xf in (0.01, 0.1, 0.5, 1.0)}
    return out


# -- CV4: conservation with convection --------------------------------------------------------------------------
CV4_STEPS = 128


def _content(mesh):
    w = np.zeros(len(mesh.nodes))
    np.add.at(w, mesh.triangles, (mesh.areas() / 3)[:, None] * np.ones((1, 3)))
    return w


def _conservation(mesh, result, tags):
    w = _content(mesh)
    worst = 0.0
    for k in range(1, len(result.time)):
        dt = result.time[k] - result.time[k - 1]
        a, b = result.states[k - 1], result.states[k]
        amount = float(w @ np.asarray(b.concentration["O"]))
        change = amount - float(w @ np.asarray(a.concentration["O"]))
        inflow = sum(b.inward_species_rate_per_depth[t]["O"] for t in tags)
        worst = max(worst, abs(change - dt * inflow) / amount)
    return worst


def cv4():
    pe, nx = 10, 80
    t_end = 0.5 * CV_L ** 2 / CV_D
    m, r, _ = cv1_run(pe, nx, time=np.linspace(0.0, t_end, CV4_STEPS + 1), initial=CV_CB)
    strip = _conservation(m, r, ("left", "right"))
    m2, gamma, delta, H = leveque_setup(1e3, 0, coarse=True)
    t2 = 0.2 * CV3_L / (gamma * H)
    r2 = _channel_solve(m2, lambda p: np.stack([gamma * p[:, 1], 0 * p[:, 1]], 1),
                        time=np.linspace(0.0, t2, CV4_STEPS + 1))
    channel = _conservation(m2, r2, ("inlet", "top", "electrode", "outlet"))
    outflow = r2.states[-1].inward_species_rate_per_depth["outlet"]["O"]
    return {"strip": strip, "channel": channel, "outflow_rate": outflow}


# -- CV5: velocity from the flow engine -------------------------------------------------------------------------
def cv5():
    """Poiseuille flow between no-slip walls at y = 0 and y = H, wall shear gamma (Pe_L = 1e3): galerkin's steady
    Navier-Stokes (Taylor-Hood) at the P1 nodes against the analytic parabola as a callback."""
    from galerkin.navier_stokes import solve_navier_stokes
    m, gamma, delta, H = leveque_setup(1e3, 0, coarse=True)
    umax = gamma * H / 4

    def parabola(p):
        p = np.asarray(p, dtype=float).reshape(-1, 2)
        return np.stack([4 * umax * p[:, 1] * (H - p[:, 1]) / H ** 2, 0 * p[:, 1]], 1)

    flow = solve_navier_stokes(
        m, mass_density=1000.0, dynamic_viscosity=1e-3,
        prescribed_velocity={"inlet": lambda x, y: np.stack([4 * umax * y * (H - y) / H ** 2, 0 * y], -1),
                             "wall": (0.0, 0.0), "electrode": (0.0, 0.0), "top": (0.0, 0.0)},
        # Poiseuille's own outlet traction sigma n = (-p + 2 mu u_x,x, mu u_x,y) with p = 0 there
        traction={"outlet": lambda x, y: np.stack([0 * y, 1e-3 * 4 * umax * (H - 2 * y) / H ** 2], -1)})
    nodal = np.asarray(flow.velocity)[:len(m.nodes)]
    a = _channel_solve(m, parabola)
    b = _channel_solve(m, nodal)
    ia = a.inward_species_rate_per_depth["electrode"]["O"]
    ib = b.inward_species_rate_per_depth["electrode"]["O"]
    return {"relative_difference": abs(ia - ib) / abs(ia),
            "velocity_difference": float(np.abs(nodal - parabola(m.nodes)).max() / umax), "nodes": len(m.nodes)}
