# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The cases of explicit dynamics with J2 plasticity (criteria P1-b to P7 of docs/packages/galerkin/
explicit_dynamics3d.md) and their references.

``python tests/galerkin/explicit_plasticity_cases.py all OUT.json [p1b p2 p3 p4 ...]`` runs the judged cases and
writes their numbers.
"""
import json
import sys
import time as _time

import numpy as np

from galerkin import _explicit_plasticity as xp
from galerkin import explicit_dynamics3d as ed
from galerkin.finite_strain_plasticity3d import solve_finite_strain_j2_plasticity_3d
from galerkin.mesh3d import box_mesh


def _brent(f, lo, hi, tol=1e-15):
    """Bisection for a monotone f with a sign change on [lo, hi] (no SciPy)."""
    flo = f(lo)
    for _ in range(200):
        mid = 0.5*(lo + hi)
        fm = f(mid)
        if (fm > 0) == (flo > 0):
            lo, flo = mid, fm
        else:
            hi = mid
        if hi - lo <= tol*max(1.0, abs(hi)):
            break
    return 0.5*(lo + hi)


# -- P1-b: uniaxial stress of a homogeneous cube -------------------------------------------------------------------

UNIAXIAL = dict(E=200e3, nu=0.3, rho=1.0, sy=200.0)


def uniaxial_laws():
    sy = UNIAXIAL["sy"]
    return {"linear": xp.LinearHardening(isotropic_hardening_modulus=2000.0),
            "voce": xp.VoceHardening(saturation_stress=80.0, saturation_rate=20.0, isotropic_hardening_modulus=500.0),
            "table": xp.TabularHardening(equivalent_plastic_strain=[0.0, 0.01, 0.1], flow_stress=[sy, 240.0, 280.0])}


def uniaxial_stress(name, strain=0.3, transits=5000.0, damping=0.05, n=2):
    """A unit cube pulled along x to the log strain ``strain`` in ``transits`` dilatational transit times, with
    symmetry planes on x = 0, y = 0, z = 0 and mass damping ``damping`` c/L, started from the homogeneous elastic
    velocity field (the driver was fixed after trial runs with linear hardening: 2.8e-3 at 1000 transits and no
    damping, 5.6e-4 at these settings). The exact reference: tau = sigma_f(ep), ln lambda = tau/E + ep (elastic and
    plastic log strains are coaxial), with tau = lambda * (reaction / reference area)."""
    p = UNIAXIAL
    E, nu, rho, sy = p["E"], p["nu"], p["rho"], p["sy"]
    c = np.sqrt(E*(1 - nu)/((1 + nu)*(1 - 2*nu))/rho)
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    T = transits/c
    speed = (np.exp(strain) - 1)/T
    x1 = np.flatnonzero(np.isclose(mesh.nodes[:, 0], 1.0))
    pd = {}
    for axis in range(3):
        pd.update({(int(k), axis): 0.0 for k in np.flatnonzero(np.isclose(mesh.nodes[:, axis], 0.0))})
    pv = {(int(k), 0): speed for k in x1}
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[:, 0] = speed*mesh.nodes[:, 0]
    v0[:, 1] = -nu*speed*mesh.nodes[:, 1]
    v0[:, 2] = -nu*speed*mesh.nodes[:, 2]
    law = ed.J2Plasticity(yield_stress=sy, hardening=uniaxial_laws()[name])
    start = _time.perf_counter()
    r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=E, poisson_ratio=nu, mass_density=rho,
                                      time=np.linspace(0.0, T, 121), model=law, prescribed_displacement=pd,
                                      prescribed_velocity=pv, initial_velocity=v0,
                                      mass_proportional_damping_coefficient=damping*c)
    seconds = _time.perf_counter() - start
    stretch = 1.0 + r.displacement[:, x1, 0].mean(axis=1)
    tau = stretch*r.reaction_force[:, x1, 0].sum(axis=1)
    flow = xp.FlowStress(law)
    exact = []
    for lam in stretch:
        e = float(np.log(lam))
        if e <= sy/E:
            exact.append(E*e)
        else:
            ep = _brent(lambda x: float(flow.value(np.array(x)))/E + x - e, 0.0, e)
            exact.append(float(flow.value(np.array(ep))))
    exact = np.array(exact)
    after = np.log(stretch) > 3*sy/E
    error = float(np.max(np.abs(tau[after] - exact[after]))/np.max(np.abs(exact)))
    return dict(law=name, steps=r.step_count, seconds=seconds, stress_error=error,
                energy=float(np.max(np.abs(r.energy_balance_error))/abs(r.external_work[-1])),
                plastic_over_work=float(r.plastic_dissipated_energy[-1]/r.external_work[-1]),
                ep_mean_final=float(r.equivalent_plastic_strain[-1].mean()))


# -- P2, P3: the plane-strain thick cylinder ----------------------------------------------------------------------

CYLINDER = dict(a=1.0, b=2.0, E=200e3, nu=0.3, rho=1.0, sy=200.0)


def annulus(nr, nt):
    """A quarter annulus a <= r <= b, 0 <= theta <= pi/2, one layer of thickness (b - a)/nr."""
    a, b = CYLINDER["a"], CYLINDER["b"]
    mesh = box_mesh(1.0, 1.0, (b - a)/nr, nr, nt, 1)
    r = a + (b - a)*mesh.nodes[:, 0]
    th = 0.5*np.pi*mesh.nodes[:, 1]
    mesh.nodes[:, 0], mesh.nodes[:, 1] = r*np.cos(th), r*np.sin(th)
    return mesh, r, th


def _cylinder_supports(mesh, r, th, delta):
    """Plane strain (u_z = 0), symmetry on x = 0 and y = 0, the inner radius displaced radially by delta(t)."""
    a = CYLINDER["a"]
    pd = {(k, 2): 0.0 for k in range(mesh.num_nodes)}
    pd.update({(int(k), 0): 0.0 for k in np.flatnonzero(np.isclose(mesh.nodes[:, 0], 0.0, atol=1e-12))})
    pd.update({(int(k), 1): 0.0 for k in np.flatnonzero(np.isclose(mesh.nodes[:, 1], 0.0, atol=1e-12))})
    inner = np.flatnonzero(np.isclose(r, a))
    for k in inner:
        c, s = np.cos(th[k]), np.sin(th[k])
        pd[(int(k), 0)] = (lambda t, c=c: c*delta(t)) if callable(delta) else c*delta
        pd[(int(k), 1)] = (lambda t, s=s: s*delta(t)) if callable(delta) else s*delta
    return pd, inner


def _inner_pressure(reaction, mesh, inner, th):
    """The inner pressure (Pa) from the radial reactions of the inner nodes, over the inner quarter area."""
    a = CYLINDER["a"]
    h = mesh.nodes[:, 2].max()
    radial = reaction[..., inner, 0]*np.cos(th[inner]) + reaction[..., inner, 1]*np.sin(th[inner])
    return radial.sum(axis=-1)/(a*0.5*np.pi*h)


def first_yield_displacement():
    """The inner displacement at first yield of the elastic plane-strain cylinder (von Mises at r = a)."""
    p = CYLINDER
    E, nu, a, b = p["E"], p["nu"], p["a"], p["b"]
    mu, lam = E/(2*(1 + nu)), E*nu/((1 + nu)*(1 - 2*nu))
    A = 1.0
    B = (lam + mu)*A*b*b/mu
    sr = 2*(lam + mu)*A - 2*mu*B/a**2
    st = 2*(lam + mu)*A + 2*mu*B/a**2
    sz = 2*lam*A
    q = np.sqrt(0.5*((sr - st)**2 + (st - sz)**2 + (sz - sr)**2))
    return p["sy"]/q*(A*a + B/a)


def cylinder_explicit(nr, nodal, hardening=None, delta_max=0.01, transits=640.0, damping=0.2, outputs=41):
    """The explicit quasi-static run of the locking study: the inner displacement ramped linearly over
    ``transits`` transit times of b - a, mass damping damping * pi c / (4 (b - a))."""
    p = CYLINDER
    mesh, r, th = annulus(nr, 2*nr)
    c = np.sqrt(p["E"]*(1 - p["nu"])/((1 + p["nu"])*(1 - 2*p["nu"]))/p["rho"])
    T = transits*(p["b"] - p["a"])/c
    pd, inner = _cylinder_supports(mesh, r, th, lambda t: delta_max*min(t/T, 1.0))
    law = ed.J2Plasticity(yield_stress=p["sy"], hardening=hardening, nodal_volume=nodal)
    start = _time.perf_counter()
    res = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=p["E"], poisson_ratio=p["nu"], mass_density=p["rho"],
                                        time=np.linspace(0.0, T, outputs), model=law, prescribed_displacement=pd,
                                        mass_proportional_damping_coefficient=damping*np.pi*c/(4*(p["b"] - p["a"])))
    seconds = _time.perf_counter() - start
    pressure = _inner_pressure(res.reaction_force, mesh, inner, th)
    delta = delta_max*np.minimum(res.time/T, 1.0)
    return mesh, res, pressure, delta, seconds


def limit_load(nr, nodal):
    """P3: perfect plasticity to an inner strain of 1 %: p/p_L at the end and the pressure field against the fully
    plastic mean stress (2/sqrt 3) sigma_y ln(r/b) + sigma_y/sqrt 3."""
    p = CYLINDER
    mesh, res, pressure, delta, seconds = cylinder_explicit(nr, nodal)
    limit = 2/np.sqrt(3)*p["sy"]*np.log(p["b"]/p["a"])
    centre = mesh.nodes[mesh.tets].mean(axis=1)
    rc = np.hypot(centre[:, 0], centre[:, 1])
    exact = 2/np.sqrt(3)*p["sy"]*np.log(rc/p["b"]) + p["sy"]/np.sqrt(3)
    error = res.pressure[-1] - exact
    half = len(pressure)//2
    return dict(nr=nr, nodal=nodal, tets=mesh.num_tets, steps=res.step_count, seconds=seconds,
                p_over_limit=float(pressure[-1]/limit), p_mid_over_limit=float(pressure[half]/limit),
                pressure_rms_over_sy=float(np.sqrt(np.mean(error**2))/p["sy"]),
                pressure_max_over_sy=float(np.max(np.abs(error))/p["sy"]),
                plastic_fraction=float(np.mean(res.equivalent_plastic_strain[-1] > 0)),
                energy=float(np.max(np.abs(res.energy_balance_error))/abs(res.external_work[-1])),
                plastic_over_work=float(res.plastic_dissipated_energy[-1]/res.external_work[-1]),
                estimate_over_step=float(np.min(res.stable_time_step[1:]/res.time_step[1:])))


def against_implicit(nr=8, hardening_fraction=0.05, factor=4.0, outputs=41):
    """P2: the plain explicit run against solve_finite_strain_j2_plasticity_3d on the same mesh, linear hardening
    H = hardening_fraction E, the inner displacement up to factor times first yield; the inner pressure at every
    recorded displacement from 1.5 times first yield onwards."""
    p = CYLINDER
    H = hardening_fraction*p["E"]
    dy = first_yield_displacement()
    dmax = factor*dy
    mesh, res, pressure, delta, seconds = cylinder_explicit(
        nr, False, xp.LinearHardening(isotropic_hardening_modulus=H), delta_max=dmax, outputs=outputs)
    r = np.hypot(mesh.nodes[:, 0], mesh.nodes[:, 1])
    th = np.arctan2(mesh.nodes[:, 1], mesh.nodes[:, 0])
    pd, inner = _cylinder_supports(mesh, r, th, dmax)
    factors = delta/dmax
    use = factors > 0
    start = _time.perf_counter()
    imp = solve_finite_strain_j2_plasticity_3d(mesh, youngs_modulus=p["E"], poisson_ratio=p["nu"],
                                               yield_stress=p["sy"], isotropic_hardening_modulus=H,
                                               prescribed_displacement=pd, load_factors=list(factors[use]))
    implicit_seconds = _time.perf_counter() - start
    keep = np.isin(np.round(imp.load_factor, 14), np.round(factors[use], 14))
    p_imp = _inner_pressure(imp.reaction_force_history[keep], mesh, inner, th)
    p_exp = pressure[use]
    window = delta[use] >= 1.5*dy
    rel = (p_exp - p_imp)/p_imp
    return dict(nr=nr, tets=mesh.num_tets, first_yield=float(dy), steps=res.step_count, seconds=seconds,
                implicit_seconds=implicit_seconds, compared=int(window.sum()),
                max_rel=float(np.max(np.abs(rel[window]))), rel_end=float(rel[-1]),
                rel_before_window=[float(x) for x in rel[~window]],
                energy=float(np.max(np.abs(res.energy_balance_error))/abs(res.external_work[-1])))


# -- P4: plastic waves in uniaxial strain -------------------------------------------------------------------------

WAVE = dict(L=0.5, w=0.01, E=200e9, nu=0.3, rho=7800.0, sy=300e6, H=2e9, V=20.0)


def two_wave_theory(finite=False):
    """The elastic precursor and the plastic wave of a uniaxial-strain impact at V (rigid wall): small-strain
    jump conditions (registered), or with finite=True the exact Lagrangian two-shock solution for Hencky elasticity
    (tau_x linear in ln lambda, P = tau_x/lambda) to measure the finite-strain correction (amendment 1)."""
    p = WAVE
    E, nu, rho, sy, H, V = p["E"], p["nu"], p["rho"], p["sy"], p["H"], p["V"]
    mu = E/(2*(1 + nu))
    K = E/(3*(1 - 2*nu))
    M = K + 4*mu/3
    Mp = K + 4*mu*H/(3*(3*mu + H))
    eY = sy/(2*mu)
    if not finite:
        c_e, c_p = np.sqrt(M/rho), np.sqrt(Mp/rho)
        s_hel = M*eY
        v_hel = s_hel/(rho*c_e)
        plateau = s_hel + rho*c_p*(V - v_hel)
        return dict(c_e=c_e, c_p=c_p, hel=s_hel, v_hel=v_hel, plateau=plateau)
    # compressive state as a positive stress magnitude; lambda < 1; tau(e) with e = -ln lambda >= 0
    tau = lambda e: M*e if e <= eY else M*eY + Mp*(e - eY)
    P = lambda e: tau(e)*np.exp(e)                 # nominal magnitude: tau/lambda, lambda = exp(-e)
    strain = lambda e: 1 - np.exp(-e)              # 1 - lambda
    U_e = np.sqrt(P(eY)/(rho*strain(eY)))
    v_y = U_e*strain(eY)

    def velocity_after(e):
        U = np.sqrt((P(e) - P(eY))/(rho*(strain(e) - strain(eY))))
        return v_y + U*(strain(e) - strain(eY)), U

    e_f = _brent(lambda e: velocity_after(e)[0] - V, eY*(1 + 1e-9), 0.5)
    U_p = velocity_after(e_f)[1]
    return dict(c_e=U_e, c_p=U_p, hel=P(eY), v_hel=v_y, plateau=P(e_f), strain=strain(e_f))


def plastic_waves(cells, end=60e-6, stations=(0.1, 0.2)):
    """P4: a bar L x w x w with every node's lateral displacements held (uniaxial strain), one cell across, hits a
    frictionless rigid plane at x = 0 at V. Measured, at every step: the contact force and the mean v_x of the
    nodes of each station. The plateau stress is the contact force over w^2, averaged over 15-55 us, after both
    waves have left the face. The speed of each wave comes from the arrival of its middle velocity level at the
    two stations (linear interpolation between steps)."""
    p = WAVE
    mesh = box_mesh(p["L"], p["w"], p["w"], cells, 1, 1)
    mesh.nodes[:, 0] += 1e-9
    pd = {(k, c): 0.0 for k in range(mesh.num_nodes) for c in (1, 2)}
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[:, 0] = -p["V"]
    law = ed.J2Plasticity(yield_stress=p["sy"], hardening=xp.LinearHardening(isotropic_hardening_modulus=p["H"]))
    face = np.flatnonzero(np.isclose(mesh.nodes[:, 0], 1e-9, atol=1e-12))
    station_nodes = [np.flatnonzero(np.isclose(mesh.nodes[:, 0], x + 1e-9, atol=1e-6)) for x in stations]
    # the penalty springs of the face as the engine sets them: k_a = kappa m_a omega_0^2 (kappa = 1)
    body = ed._PlasticBody(mesh, p["E"], p["nu"], p["rho"], law)
    k_face = body.mass[face]*(2.0/body.stable_step(np.zeros((mesh.num_nodes, 3))))**2
    record = []

    def hook(t, u, v):
        while record and record[-1][0] >= t:
            record.pop()
        uu, vv = u.reshape(-1, 3), v.reshape(-1, 3)
        gap = mesh.nodes[face, 0] + uu[face, 0]
        record.append((t, float(np.sum(k_face*np.maximum(-gap, 0.0))),
                       [float(vv[nodes, 0].mean()) for nodes in station_nodes]))

    start = _time.perf_counter()
    r = ed._solve(mesh, youngs_modulus=p["E"], poisson_ratio=p["nu"], mass_density=p["rho"],
                  time=np.linspace(0.0, end, 13), model=law, prescribed_displacement=pd, initial_velocity=v0,
                  contact={"x0": ed.RigidPlane3D([0.0, 0.0, 0.0], [1.0, 0.0, 0.0])}, _hook=hook)
    seconds = _time.perf_counter() - start
    t = np.array([x[0] for x in record])
    force = np.array([x[1] for x in record])
    v = np.array([x[2] for x in record])
    # the force of the hook against the solver's own at the landed outputs (a check of k_face)
    landed = ~r.interpolated & (r.time > 0)
    nearest = np.array([int(np.argmin(np.abs(t - x))) for x in r.time[landed]])
    check = float(np.max(np.abs(force[nearest] - r.contact_force[landed][:, face, 0].sum(axis=1)))/np.max(force))
    stress = force/p["w"]**2
    theory = two_wave_theory()
    window = (t >= 15e-6) & (t <= 55e-6)
    plateau = float(np.mean(stress[window]))
    arrivals = {}
    for which, level in (("elastic", -p["V"] + 0.5*theory["v_hel"]),
                         ("plastic", -p["V"] + theory["v_hel"] + 0.5*(p["V"] - theory["v_hel"]))):
        for i, x in enumerate(stations):
            k = int(np.flatnonzero(v[:, i] >= level)[0])
            arrivals[(which, x)] = float(t[k - 1] + (level - v[k - 1, i])/(v[k, i] - v[k - 1, i])*(t[k] - t[k - 1]))
    dx = stations[1] - stations[0]
    c_e = dx/(arrivals[("elastic", stations[1])] - arrivals[("elastic", stations[0])])
    c_p = dx/(arrivals[("plastic", stations[1])] - arrivals[("plastic", stations[0])])
    finite = two_wave_theory(finite=True)
    K0 = 0.5*p["rho"]*p["L"]*p["w"]**2*p["V"]**2
    return dict(cells=cells, h=p["L"]/cells, steps=r.step_count, seconds=seconds,
                plateau_rel=plateau/theory["plateau"] - 1, c_e_rel=c_e/theory["c_e"] - 1, c_p_rel=c_p/theory["c_p"] - 1,
                plateau_rel_finite=plateau/finite["plateau"] - 1, c_e_rel_finite=c_e/finite["c_e"] - 1,
                c_p_rel_finite=c_p/finite["c_p"] - 1, theory=theory, finite_theory=finite,
                energy=float(np.max(np.abs(r.energy_balance_error))/K0),
                plastic_over_K0=float(r.plastic_dissipated_energy[-1]/K0),
                contact_step_limited=bool(r.contact_step_limited[-1]), force_check=check)


def run_all(selected):
    out = {}
    if "p1b" in selected:
        out["p1b"] = [uniaxial_stress(name) for name in ("linear", "voce", "table")]
    if "p2" in selected:
        out["p2"] = against_implicit()
    if "p3" in selected:
        out["p3"] = [limit_load(nr, nodal) for nodal in (True, False) for nr in (4, 8, 16)]
    if "p4" in selected:
        out["p4"] = [plastic_waves(cells) for cells in (200, 400, 800)]
    return out


if __name__ == "__main__" and len(sys.argv) > 2 and sys.argv[1] == "all":
    data = run_all(sys.argv[3:] or ("p1b", "p2", "p3", "p4"))
    with open(sys.argv[2], "w") as fh:
        json.dump(data, fh, indent=1, default=float)
    print(json.dumps(data, default=float)[:4000])
