# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases of the explicit-dynamics contact criteria (rigid surfaces, penalty, Coulomb friction).

docs/packages/galerkin/explicit_dynamics3d.md gives the criteria (K1 to K13) and their independent references.
``python tests/galerkin/explicit_contact_cases.py all OUT.json [cases]`` runs the judged ladders.
"""
import json
import sys
import time as _time

import numpy as np

import explicit_dynamics_cases as base
from galerkin import explicit_dynamics3d as ed
from galerkin.mesh3d import box_mesh

G = 9.81
E_BLOCK, NU_BLOCK, RHO_BLOCK = 1e7, 0.3, 1000.0
RAMP = 0.05              # s: the smoothstep ramp of gravity (amendment 1, section 7)
LIFT = 1e-9              # m: the initial lift of a block above its plane


def smoothstep(x):
    x = np.clip(x, 0.0, 1.0)
    return x*x*(3.0 - 2.0*x)


def ramp_integral(t, t_r=RAMP):
    """int_0^t s(t'/t_r) dt' for the cubic smoothstep s."""
    x = t/t_r
    return t_r*(x**3 - 0.5*x**4) if x <= 1 else t_r*(0.5 + (x - 1.0))


def ramp_double_integral(t, t_r=RAMP):
    """int_0^t int_0^t' s dt'' dt'."""
    x = t/t_r
    if x <= 1:
        return t_r**2*(x**4/4 - x**5/10)
    return t_r**2*(0.15 + 0.5*(x - 1.0) + 0.5*(x - 1.0)**2)


# -- K1, K3: bar rebound from a rigid wall ----------------------------------------------------------------------

def bar_rebound(n, velocity=1.0, gap=1e-6, end=3.0, spacing=0.005, kappa=1.0, keep=False):
    mesh = base.bar_mesh(n)
    c, rho, L = base.C_BAR, base.RHO_STEEL, base.L_BAR
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[:, 0] = -velocity
    wall = ed.RigidPlane3D([-gap, 0.0, 0.0], [1.0, 0.0, 0.0])
    times = np.arange(0.0, end + 0.5*spacing, spacing)*L/c
    start = _time.perf_counter()
    r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=base.E_STEEL, poisson_ratio=0.0, mass_density=rho,
                                      time=times, initial_velocity=v0, contact={"x0": wall},
                                      contact_penalty_factor=kappa)
    seconds = _time.perf_counter() - start
    area = base.W_BAR**2
    mass = rho*area*L
    force = r.contact_force[:, :, 0].sum(axis=1)
    on = np.flatnonzero(force > 0)
    # contact time: midpoints of the outputs around the first and the last output with a contact force
    t_on = 0.5*(r.time[on[0] - 1] + r.time[on[0]])
    t_off = 0.5*(r.time[on[-1]] + r.time[on[-1] + 1]) if on[-1] + 1 < len(r.time) else np.nan
    duration = t_off - t_on
    window = (r.time >= t_on + 0.2*duration) & (r.time <= t_on + 0.8*duration)
    after = r.time > t_off
    momentum = r.linear_momentum[:, 0]/mass
    x0 = np.flatnonzero(np.isclose(mesh.nodes[:, 0], 0.0))
    penetration = float(max(0.0, -np.min(r.minimum_gap)))
    h = L/n
    out = dict(n=n, steps=r.step_count, seconds=seconds, estimate=float(r.stable_time_step[0]),
               contact_time_rel=float(duration/(2*L/c) - 1),
               stress_over_rhocV=float((force[window]/area).mean()/(rho*c*velocity)),
               rebound_over_V=float(momentum[after].mean()/velocity),
               strain_after=float(r.strain_energy[after].max()/(0.5*mass*velocity**2)),
               energy=float(np.max(np.abs(r.energy_balance_error))/(0.5*mass*velocity**2)),
               penetration=penetration, penetration_over_h=penetration/h,
               penetration_over_strain_h=penetration/(velocity/c*h),
               interpolated=int(np.sum(r.interpolated)))
    if keep:
        # K3: the normal force is compressive and vanishes off contact; nothing after the last contact
        gap_nodes = mesh.nodes[x0, 0] + r.displacement[:, x0, 0] + gap
        fx = r.contact_force[:, x0, 0]
        out["min_normal_force"] = float(fx.min())
        out["force_where_open"] = float(np.max(np.abs(np.where(gap_nodes >= 0, fx, 0.0))))
        out["force_after_release"] = float(np.max(np.abs(r.contact_force[r.time > t_off])))
        out["off_contact_force"] = float(np.max(np.abs(np.delete(r.contact_force, x0, axis=1))))
    return out


# -- K2: Hertz indentation by a moving rigid sphere ------------------------------------------------------------

HERTZ = dict(L=0.1, R=0.1, E=1e6, nu=0.3, rho=1000.0, delta=2.5e-4, lift=1e-7)


def graded_quarter_block(n, power, L=HERTZ["L"]):
    """0 <= x, y <= L, -L <= z <= 0, graded toward the origin by x -> L (x/L)^p in each direction."""
    mesh = box_mesh(L, L, L, n, n, n)
    X = mesh.nodes/L
    mesh.nodes[:, 0] = L*X[:, 0]**power
    mesh.nodes[:, 1] = L*X[:, 1]**power
    mesh.nodes[:, 2] = -L*(1.0 - X[:, 2])**power
    return mesh


def hertz_indentation(level, outputs=201):
    """level 0, 1, 2: h_min = a_max/3, a_max/6, a_max/12 at the contact point."""
    p = HERTZ
    a_max = np.sqrt(p["R"]*p["delta"])
    n = (12, 16, 24)[level]
    target = a_max/(3, 6, 12)[level]
    power = np.log(p["L"]/target)/np.log(n)
    mesh = graded_quarter_block(n, power)
    lam = p["E"]*p["nu"]/((1 + p["nu"])*(1 - 2*p["nu"]))
    mu = p["E"]/(2*(1 + p["nu"]))
    cd = np.sqrt((lam + 2*mu)/p["rho"])
    T = 20*p["L"]/cd
    travel = p["delta"] + p["lift"]
    speed = travel/T
    sphere = ed.RigidSphere3D([0.0, 0.0, p["R"] + p["lift"]], radius=p["R"],
                              displacement=lambda t: np.array([0.0, 0.0, -speed*t]))
    fixed = {}
    for k in np.flatnonzero(np.isclose(mesh.nodes[:, 0], 0.0)):
        fixed[(int(k), 0)] = 0.0
    for k in np.flatnonzero(np.isclose(mesh.nodes[:, 1], 0.0)):
        fixed[(int(k), 1)] = 0.0
    for k in np.flatnonzero(np.isclose(mesh.nodes[:, 2], -p["L"])):
        for c in range(3):
            fixed[(int(k), c)] = 0.0
    times = np.linspace(0.0, T, outputs)
    start = _time.perf_counter()
    r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=p["E"], poisson_ratio=p["nu"], mass_density=p["rho"],
                                      time=times, prescribed_displacement=fixed, contact={"z1": sphere},
                                      mass_proportional_damping_coefficient=0.5/T)
    seconds = _time.perf_counter() - start
    estar = p["E"]/(1 - p["nu"]**2)
    delta = speed*r.time - p["lift"]
    force = -4*r.contact_force[:, :, 2].sum(axis=1)          # the sphere pushes the body down
    hertz = 4/3*estar*np.sqrt(p["R"])*np.maximum(delta, 0.0)**1.5
    out = dict(level=level, n=n, power=float(power), tets=mesh.num_tets, h_min_over_a=float(target/a_max),
               steps=r.step_count, seconds=seconds)
    for name, frac in (("half", 0.5), ("full", 1.0)):
        i = int(np.argmin(np.abs(delta - frac*p["delta"])))
        out[f"force_rel_{name}"] = float(force[i]/hertz[i] - 1)
    # contact radius: the outermost node with a contact force at the end, against sqrt(R delta)
    z1 = np.unique(mesh.tagged_faces["z1"].ravel())
    loaded = z1[np.abs(r.contact_force[-1, z1, 2]) > 0]
    radius = float(np.max(np.hypot(mesh.nodes[loaded, 0], mesh.nodes[loaded, 1]))) if loaded.size else 0.0
    out["contact_radius_over_a"] = radius/np.sqrt(p["R"]*max(delta[-1], 1e-30))
    out["energy_over_work"] = float(np.max(np.abs(r.energy_balance_error))/abs(r.rigid_surface_work[-1]))
    out["work"] = float(r.rigid_surface_work[-1])
    return out


# -- K4, K5, K12: a block on a plane under ramped gravity ----------------------------------------------------------

def block_mesh(angle=0.0):
    mesh = box_mesh(0.1, 0.1, 0.05, 8, 8, 4)
    c, s = np.cos(angle), np.sin(angle)
    rot = np.array([[c, 0.0, s], [0.0, 1.0, 0.0], [-s, 0.0, c]])     # rotation about y by -angle
    mesh.nodes[:] = mesh.nodes @ rot.T
    normal = rot @ np.array([0.0, 0.0, 1.0])
    mesh.nodes[:] += LIFT*normal
    return mesh, normal


def _gravity(t):
    return np.array([0.0, 0.0, -RHO_BLOCK*G*float(smoothstep(t/RAMP))])


def _centre(r, mesh):
    body = base.body_of(mesh, E_BLOCK, NU_BLOCK, RHO_BLOCK)
    m = body.mass
    return (np.einsum("n,snc->sc", m, r.displacement)/m.sum(), r.linear_momentum/m.sum(), m.sum())


def sliding_block(v0=1.0, mu=0.3, end=0.5, spacing=1e-3):
    mesh, normal = block_mesh()
    plane = ed.RigidPlane3D([0.0, 0.0, 0.0], normal, friction_coefficient=mu)
    vel = np.zeros((mesh.num_nodes, 3))
    vel[:, 0] = v0
    times = np.arange(0.0, end + 0.5*spacing, spacing)
    start = _time.perf_counter()
    r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=E_BLOCK, poisson_ratio=NU_BLOCK, mass_density=RHO_BLOCK,
                                      time=times, initial_velocity=vel, contact={"z0": plane},
                                      body_force_density=lambda points, t: _gravity(t))
    seconds = _time.perf_counter() - start
    x, v, m = _centre(r, mesh)
    # exact: v = v0 - mu g int s; the stop after the ramp at t = v0/(mu g) + t_r/2
    t_stop = v0/(mu*G) + RAMP/2
    distance = v0*t_stop - mu*G*ramp_double_integral(t_stop)
    k = int(np.flatnonzero(v[:, 0] <= 1e-3*v0)[0])
    t_meas = r.time[k - 1] + (v[k - 1, 0] - 1e-3*v0)/(v[k - 1, 0] - v[k, 0])*(r.time[k] - r.time[k - 1])
    d_meas = float(np.interp(t_meas, r.time, x[:, 0]))
    kinetic = 0.5*m*v0**2
    after = r.time >= t_meas + 0.01
    # reported (not gated): the mean deceleration over the sliding after the ramp, until v falls to 0.1 v0
    sliding = (r.time >= 2*RAMP) & (v[:, 0] >= 0.1*v0)
    ts = r.time[sliding]
    mean_deceleration = float((v[sliding][0, 0] - v[sliding][-1, 0])/(ts[-1] - ts[0])) if sliding.sum() > 2 else np.nan
    return dict(steps=r.step_count, seconds=seconds, stop_time_rel=float(t_meas/t_stop - 1),
                mean_deceleration_over_mu_g=mean_deceleration/(mu*G),
                distance_rel=float(d_meas/distance - 1),
                dissipation_rel=float(r.frictional_dissipated_energy[-1]/kinetic - 1),
                energy=float(np.max(np.abs(r.energy_balance_error))/kinetic),
                drift=float(np.ptp(x[after, 0])/distance) if after.any() else float("nan"),
                exact_stop=t_stop, exact_distance=float(distance))


def inclined_block(tan_theta, mu=0.3, end=0.5, spacing=1e-3):
    angle = float(np.arctan(tan_theta))
    mesh, normal = block_mesh(angle)
    plane = ed.RigidPlane3D([0.0, 0.0, 0.0], normal, friction_coefficient=mu)
    times = np.arange(0.0, end + 0.5*spacing, spacing)
    start = _time.perf_counter()
    r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=E_BLOCK, poisson_ratio=NU_BLOCK, mass_density=RHO_BLOCK,
                                      time=times, contact={"z0": plane},
                                      body_force_density=lambda points, t: _gravity(t))
    seconds = _time.perf_counter() - start
    x, v, m = _centre(r, mesh)
    down = np.array([np.cos(angle), 0.0, -np.sin(angle)])           # down the slope, in the plane
    s = x @ down
    out = dict(tan_theta=tan_theta, steps=r.step_count, seconds=seconds,
               energy=float(np.max(np.abs(r.energy_balance_error))/max(np.max(np.abs(r.external_work)), 1e-300)))
    if tan_theta < mu:
        out["stick_slide_over_size"] = float(np.max(np.abs(s))/0.1)
    else:
        window = (r.time >= 0.1) & (r.time <= end)
        coef = np.polyfit(r.time[window] - 0.1, s[window], 2)
        exact = G*(np.sin(angle) - mu*np.cos(angle))
        out["acceleration_rel"] = float(2*coef[0]/exact - 1)
    return out


def moving_plane(vp=0.5, mu=0.3, end=None, spacing=1e-3):
    """K12: the block at rest on a plane that moves along x at vp from the end of the gravity ramp."""
    mesh, normal = block_mesh()
    t_stick = RAMP + vp/(mu*G)
    end = end if end is not None else RAMP + 0.4 + 0.05
    plane = ed.RigidPlane3D([0.0, 0.0, 0.0], normal, friction_coefficient=mu,
                            displacement=lambda t: np.array([vp*max(t - RAMP, 0.0), 0.0, 0.0]))
    times = np.arange(0.0, end + 0.5*spacing, spacing)
    start = _time.perf_counter()
    r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=E_BLOCK, poisson_ratio=NU_BLOCK, mass_density=RHO_BLOCK,
                                      time=times, contact={"z0": plane},
                                      body_force_density=lambda points, t: _gravity(t))
    seconds = _time.perf_counter() - start
    x, v, m = _centre(r, mesh)
    kinetic = 0.5*m*vp**2
    k = int(np.flatnonzero(v[:, 0] >= (1 - 1e-3)*vp)[0])
    t_meas = r.time[k - 1] + ((1 - 1e-3)*vp - v[k - 1, 0])/(v[k, 0] - v[k - 1, 0])*(r.time[k] - r.time[k - 1])
    plane_x = vp*np.maximum(r.time - RAMP, 0.0)
    relative = plane_x - x[:, 0]
    slide = float(np.interp(t_meas, r.time, relative))
    after = (r.time >= t_meas + 0.01) & (r.time <= RAMP + 0.4)
    return dict(steps=r.step_count, seconds=seconds, stick_time_rel=float((t_meas - RAMP)/(t_stick - RAMP) - 1),
                slide_rel=float(slide/(vp**2/(2*mu*G)) - 1),
                dissipation_rel=float(r.frictional_dissipated_energy[-1]/kinetic - 1),
                work_rel=float(r.rigid_surface_work[-1]/(2*kinetic) - 1),
                energy=float(np.max(np.abs(r.energy_balance_error))/kinetic),
                velocity_after=float(np.max(np.abs(v[after, 0] - vp))/vp))


# -- K6: a moving plane as a piston ---------------------------------------------------------------------------------

def piston(n=80, tau_ratio=0.5, outputs=181, end_time_ratio=1.8):
    mesh = base.bar_mesh(n)
    c, L = base.C_BAR, base.L_BAR
    tau = tau_ratio*L/c
    f = base.pulse(tau)
    grid = np.linspace(0.0, tau, 4001)
    vel = np.vectorize(f)(grid)
    travel = np.concatenate([[0.0], np.cumsum(0.5*(vel[1:] + vel[:-1])*np.diff(grid))])

    def shift(t):
        return np.array([float(np.interp(t, grid, travel)), 0.0, 0.0])

    plane = ed.RigidPlane3D([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], displacement=shift)
    times = np.linspace(0.0, end_time_ratio*L/c, outputs)
    start = _time.perf_counter()
    r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=base.E_STEEL, poisson_ratio=0.0,
                                      mass_density=base.RHO_STEEL, time=times, contact={"x0": plane})
    seconds = _time.perf_counter() - start
    x = mesh.nodes[:, 0]
    t = r.time[:, None]
    exact = np.vectorize(f)(t - x[None, :]/c) + np.vectorize(f)(t - (2*L - x[None, :])/c)
    vx = r.velocity[:, :, 0]
    ref = _prescribed_work(n)
    return dict(n=n, steps=r.step_count, seconds=seconds,
                rel=float(np.max(np.abs(vx - exact))/np.max(np.abs(exact))), stage1_rel=STAGE1_C1_REL_N80,
                work_rel=float(r.rigid_surface_work[-1]/ref - 1),
                energy=float(np.max(np.abs(r.energy_balance_error))
                             /np.max(r.kinetic_energy + r.strain_energy + r.contact_energy)))


#: the judged stage-1 C1 value at n = 80 (prescribed velocity on x = 0), the reference of K6-a
STAGE1_C1_REL_N80 = 0.031587670853102545


def _prescribed_work(n):
    mesh = base.bar_mesh(n)
    tau = 0.5*base.L_BAR/base.C_BAR
    f = base.pulse(tau)
    x0 = np.flatnonzero(np.isclose(mesh.nodes[:, 0], 0.0))
    pv = {(int(k), 0): f for k in x0}
    pv.update({(int(k), c): 0.0 for k in x0 for c in (1, 2)})
    r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=base.E_STEEL, poisson_ratio=0.0,
                                      mass_density=base.RHO_STEEL, prescribed_velocity=pv,
                                      time=np.linspace(0.0, 1.8*base.L_BAR/base.C_BAR, 181))
    return float(r.external_work[-1])


# -- K7: the stable step with contact springs -------------------------------------------------------------------

def _contact_pencil(body, mesh, held, pairs, kappa, omega0_sq, component=None):
    """(K + C, m) on the free components: C = k I per declared pair (normal and stick springs, the most a pair
    adds), or k on one component only (a frictionless pair on a plane normal to that axis)."""
    import scipy.sparse as sp
    K, m, free = base.linear_pencil(body, held)
    full = np.zeros(3*body.n)
    for node in pairs:
        if component is None:
            full[3*node:3*node + 3] += kappa*body.mass[node]*omega0_sq
        else:
            full[3*node + component] += kappa*body.mass[node]*omega0_sq
    return K + sp.diags(full[free]), m, free, K


def contact_step(name, kappa=1.0, ratios=(0.99, 1.01), steps=5000, ramp_steps=1500, seed=7):
    """K7-a, b on the C5 bar (n = 40) and cube (n = 4) pressed onto a plane at x = 0 by a ramped body force.

    The push is ramped by a smoothstep over ramp_steps, so the contact stays closed; after it, the linear system
    with every contact spring active conserves the scheme's energy
    1/2 v^T M v + 1/2 u^T A u - f^T u - dt^2/8 (A u - f)^T M^-1 (A u - f), A = K + C.
    """
    from scipy.sparse.linalg import eigsh
    import scipy.sparse as sp
    mesh = base.bar_mesh(40) if name == "bar" else box_mesh(1.0, 1.0, 1.0, 4, 4, 4)
    nu = 0.0 if name == "bar" else 0.3
    E, rho = base.E_STEEL, base.RHO_STEEL
    body = base.body_of(mesh, E, nu, rho)
    est0 = body.stable_step(np.zeros((body.n, 3)))
    omega0_sq = (2/est0)**2
    x0 = np.flatnonzero(np.isclose(mesh.nodes[:, 0], 0.0))
    # the far face is held laterally so that the pressed body has no rigid modes
    xl = np.flatnonzero(np.isclose(mesh.nodes[:, 0], mesh.nodes[:, 0].max()))
    held = np.array([3*k + c for k in xl for c in (1, 2)])
    # frictionless pairs on the plane x = 0: only the normal (x) spring acts
    A, m, free, _ = _contact_pencil(body, mesh, held, x0, kappa, omega0_sq, component=0)
    start = np.random.default_rng(20261222).standard_normal(A.shape[0])
    lam = eigsh(A, k=1, M=sp.diags(m), which="LA", return_eigenvectors=False, tol=1e-12, v0=start)[0]
    dt_true = 2/np.sqrt(lam)
    wall = ed.RigidPlane3D([0.0, 0.0, 0.0], [1.0, 0.0, 0.0])
    push = -1e-4*E/mesh.nodes[:, 0].max()                     # N/m^3: a strain of about 1e-4 at the wall
    pd = {(int(k), c): 0.0 for k in xl for c in (1, 2)}
    # the solver's own estimate at the start (with the contact term of its step bound)
    est = float(ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=E, poisson_ratio=nu, mass_density=rho,
                                              time=[0.0, 1e-12], prescribed_displacement=pd, contact={"x0": wall},
                                              contact_penalty_factor=kappa).stable_time_step[0])
    out = dict(name=name, dt_true=float(dt_true), estimate=float(est), ratio=float(est/dt_true), runs={})
    rng = np.random.default_rng(seed)
    v0 = 1e-9*rng.standard_normal((body.n, 3))
    force = np.zeros(3*body.n)
    force[0::3] = push*body.mass/rho
    f = force[free]
    for q in ratios:
        dt = q*dt_true
        ramp = ramp_steps*dt
        times = np.arange(0, steps + 1, 50)*dt
        try:
            r = ed._solve(mesh, youngs_modulus=E, poisson_ratio=nu, mass_density=rho, time=times,
                          initial_velocity=v0, prescribed_displacement=pd,
                          body_force_density=lambda points, t: np.array([push*float(smoothstep(t/ramp)), 0.0, 0.0]),
                          contact={"x0": wall}, contact_penalty_factor=kappa, time_step=dt, check_step=False)
            after = r.time >= ramp
            uf = r.displacement.reshape(len(r.time), -1)[after][:, free]
            vf = r.velocity.reshape(len(r.time), -1)[after][:, free]
            au = (A @ uf.T).T - f
            shadow = (0.5*np.sum(m*vf*vf, axis=1) + 0.5*np.sum(uf*((A @ uf.T).T), axis=1) - uf @ f
                      - dt*dt/8*np.sum(au*au/m, axis=1))
            base_level = np.max(np.abs(shadow))
            out["runs"][q] = dict(stopped=None, shadow_rise=float(np.max(shadow - shadow[0])/base_level),
                                  growth=float(np.max(r.kinetic_energy[after])/max(r.kinetic_energy[after][0],
                                                                                     1e-300)),
                                  open_contact_nodes=int(np.sum(r.contact_force[after][:, x0, 0] <= 0)))
        except (ed.ExplicitDynamicsError, FloatingPointError, ValueError) as exc:
            out["runs"][q] = dict(growth=float("inf"), stopped=str(exc)[:80])
    return out


def corner_bound(coincident=False, kappa=1.0):
    """K7-c: a cube corner node declared against two planes; Weyl's bound against lambda_max(M^-1 (K + C))."""
    from scipy.sparse.linalg import eigsh
    import scipy.sparse as sp
    mesh = box_mesh(1.0, 1.0, 1.0, 3, 3, 3)
    body = base.body_of(mesh, base.E_STEEL, 0.3, base.RHO_STEEL)
    est0 = body.stable_step(np.zeros((body.n, 3)))
    omega0_sq = (2/est0)**2
    x0 = np.flatnonzero(np.isclose(mesh.nodes[:, 0], 0.0))
    z0 = np.flatnonzero(np.isclose(mesh.nodes[:, 2], 0.0))
    pairs = list(x0) + (list(x0) if coincident else list(z0))
    KC, m, free, _ = _contact_pencil(body, mesh, np.array([], dtype=int), pairs, kappa, omega0_sq)
    lam = eigsh(KC, k=1, M=sp.diags(m), which="LA", return_eigenvectors=False, tol=1e-12,
                v0=np.random.default_rng(1).standard_normal(KC.shape[0]))[0]
    if coincident:
        contact = {"x0": [ed.RigidPlane3D([0.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
                          ed.RigidPlane3D([0.0, 0.0, 0.0], [1.0, 0.0, 0.0])]}
    else:
        contact = {"x0": ed.RigidPlane3D([0.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
                   "z0": ed.RigidPlane3D([0.0, 0.0, 0.0], [0.0, 0.0, 1.0])}
    r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=base.E_STEEL, poisson_ratio=0.3,
                                      mass_density=base.RHO_STEEL, time=[0.0, 1e-9], contact=contact,
                                      contact_penalty_factor=kappa)
    bound = (2/r.stable_time_step[0])**2
    return dict(coincident=coincident, lambda_max=float(lam), bound=float(bound), ratio=float(lam/bound))


# -- K13: rollback with a sticking contact --------------------------------------------------------------------------

def rollback_stick(kappa=0.5, strain=0.3, speed=0.05):
    """K13: a cube sticking on a plane (tangential body force below the slip limit), compressed fast from above so
    that the run returns to checked states; the energy balance must hold across the returns (amendment 2)."""
    mesh = box_mesh(1.0, 1.0, 1.0, 3, 3, 3)
    mesh.nodes[:, 2] += LIFT
    E, nu, rho = 1e6, 0.3, 1000.0
    lam_ = E*nu/((1 + nu)*(1 - 2*nu))
    cd = np.sqrt((lam_ + E/(1 + nu))/rho)
    plane = ed.RigidPlane3D([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], friction_coefficient=0.5)
    top = np.flatnonzero(np.isclose(mesh.nodes[:, 2], 1.0 + LIFT))
    pv = {(int(k), 2): -speed*cd for k in top}
    end = strain/(speed*cd)
    # a small penalty factor, so that the element bound (which falls as the cube is compressed) drives the estimate
    r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=E, poisson_ratio=nu, mass_density=rho,
                                      time=np.linspace(0.0, end, 11), prescribed_velocity=pv, contact={"z0": plane},
                                      body_force_density=(0.1*rho*G, 0.0, -rho*G), safety_factor=1.0,
                                      contact_penalty_factor=kappa)
    scale = np.max(np.abs(r.external_work)) + np.max(r.strain_energy)
    return dict(rollbacks=r.rollback_count, steps=r.step_count,
                energy=float(np.max(np.abs(r.energy_balance_error))/scale),
                friction=float(r.frictional_dissipated_energy[-1]), contact_energy=float(r.contact_energy[-1]))


def run_all(selected):
    out = {}
    if "k1" in selected:
        rows = [bar_rebound(n) for n in (40, 80, 160)]
        out["k1"] = rows
    if "k2" in selected:
        out["k2"] = [hertz_indentation(level) for level in (0, 1, 2)]
    if "k3" in selected:
        out["k3"] = bar_rebound(80, keep=True)
    if "k4" in selected:
        out["k4"] = sliding_block()
    if "k5" in selected:
        out["k5"] = [inclined_block(0.2), inclined_block(0.5)]
    if "k6" in selected:
        out["k6"] = piston()
    if "k7" in selected:
        out["k7"] = dict(runs=[contact_step(name) for name in ("bar", "cube")],
                         corner=[corner_bound(False), corner_bound(True)])
    if "k12" in selected:
        out["k12"] = moving_plane()
    if "k13" in selected:
        out["k13"] = rollback_stick()
    return out


if __name__ == "__main__" and len(sys.argv) > 2 and sys.argv[1] == "all":
    data = run_all(sys.argv[3:] or ("k1", "k2", "k3", "k4", "k5", "k6", "k7", "k12", "k13"))
    with open(sys.argv[2], "w") as fh:
        json.dump(data, fh, indent=1, default=float)
    print(json.dumps(data, default=float)[:3000])


# -- the friction instability: linearised steady sliding against the explicit run (post hoc, amendment 2) --------

def _sliding_pencil(cells=(4, 4, 2), mu=0.1, kappa=1.0):
    """M^-1 A of the K4 block sliding along +x with every bottom node in contact: A = K_el + C, C_zz = k_a and
    C_xz = -mu k_a (the Coulomb force mu f_N opposes the sliding and grows with the penetration)."""
    mesh = box_mesh(0.1, 0.1, 0.05, *cells)
    body = base.body_of(mesh, E_BLOCK, NU_BLOCK, RHO_BLOCK)
    K, m, _ = base.linear_pencil(body, np.array([], dtype=int))
    est0 = body.stable_step(np.zeros((body.n, 3)))
    omega0_sq = (2/est0)**2
    A = K.toarray()
    bottom = np.flatnonzero(np.isclose(mesh.nodes[:, 2], 0.0))
    k = kappa*body.mass[bottom]*omega0_sq
    for node, ka in zip(bottom, k):
        A[3*node + 2, 3*node + 2] += ka
        A[3*node + 0, 3*node + 2] += -mu*ka
    return mesh, body, A/m[:, None], est0, omega0_sq, kappa


def sliding_growth(mu, dt, cells=(4, 4, 2), kappa=1.0):
    """Largest growth rates (1/s) of linearised steady sliding: continuous (s^2 = -lambda) and of the velocity-Verlet
    map at the step dt, with the frequency (Hz) of the fastest growing mode of each."""
    _, _, B, _, _, _ = _sliding_pencil(cells, mu, kappa)
    lam = np.linalg.eigvals(B)
    s = np.sqrt(-lam.astype(complex))
    i = int(np.argmax(np.abs(s.real)))
    trace = 2 - dt*dt*lam
    root = np.sqrt(trace*trace - 4 + 0j)
    rho = np.maximum(np.abs((trace + root)/2), np.abs((trace - root)/2))
    j = int(np.argmax(rho))
    discrete_frequency = abs(np.angle((trace[j] + root[j])/2))/(2*np.pi*dt)
    return dict(mu=mu, continuous=float(abs(s[i].real)), continuous_hz=float(abs(s[i].imag)/(2*np.pi)),
                discrete=float(np.log(rho[j])/dt), discrete_hz=float(discrete_frequency))


def measured_swing_growth(mu=0.1, cells=(4, 4, 2), end=0.3, swing_cap=0.1, v0=1.0, swing_floor=None):
    """The explicit run of the K4 block on the same mesh: growth rate of the swing of the total normal force, and of
    the amplitude of the fastest growing mode of the linearised sliding (projection on its left eigenvector)."""
    mesh = box_mesh(0.1, 0.1, 0.05, *cells)
    mesh.nodes[:, 2] += LIFT
    body = base.body_of(mesh, E_BLOCK, NU_BLOCK, RHO_BLOCK)
    est0 = body.stable_step(np.zeros((body.n, 3)))
    bottom = np.flatnonzero(np.isclose(mesh.nodes[:, 2], LIFT))
    k = body.mass[bottom]*(2/est0)**2
    plane = ed.RigidPlane3D([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], friction_coefficient=mu)
    vel = np.zeros((mesh.num_nodes, 3))
    vel[:, 0] = v0
    record = []
    # the fastest growing mode of the first-order system z = (u, v), z' = [[0, I], [-B, 0]] z, and its left vector
    _, _, B, _, _, _ = _sliding_pencil(cells, mu)
    nd = B.shape[0]
    first = np.block([[np.zeros((nd, nd)), np.eye(nd)], [-B, np.zeros((nd, nd))]])
    import scipy.linalg as la
    values, left = la.eig(first, left=True, right=False)
    top = int(np.argmax(values.real))
    wl = left[:, top].conj()
    amplitude = []

    def hook(t, u, v):
        gap = mesh.nodes[bottom, 2] + u.reshape(-1, 3)[bottom, 2]
        record.append((t, float(np.sum(k*np.maximum(-gap, 0.0)))))
        amplitude.append(abs(wl @ np.concatenate([u, v])))

    ed._solve(mesh, youngs_modulus=E_BLOCK, poisson_ratio=NU_BLOCK, mass_density=RHO_BLOCK,
              time=np.linspace(0.0, end, 301), initial_velocity=vel, contact={"z0": plane},
              body_force_density=lambda points, t: _gravity(t), _hook=hook)
    t, fn = np.array(record).T
    weight = body.mass.sum()*G
    dt = float(np.median(np.diff(t)))
    # the swing about the running mean, its envelope in windows of 200 steps, after the ramp
    width = 200
    times, swings = [], []
    for first in range(0, len(t) - width, width):
        part = slice(first, first + width)
        if t[first] < RAMP + 0.01:
            continue
        times.append(t[part].mean())
        swings.append(np.ptp(fn[part])/weight)
    times, swings = np.array(times), np.array(swings)
    low = swing_floor if swing_floor is not None else 1e-9
    use = (swings < swing_cap) & (swings > low)
    rate = float(np.polyfit(times[use], np.log(swings[use]), 1)[0]) if use.sum() >= 4 else float("nan")
    amp = np.array(amplitude)
    # the exponential phase of the mode: from 100 times its level after the ramp until the swing reaches swing_cap
    after = t > RAMP + 0.01
    level = float(np.median(amp[after][:2000]))
    swing_at = np.interp(t, times, swings) if len(times) else np.zeros_like(t)
    phase = after & (amp > 100*level) & (swing_at < swing_cap)
    mode_rate = float(np.polyfit(t[phase], np.log(amp[phase]), 1)[0]) if phase.sum() > 100 else float("nan")
    return dict(mu=mu, dt=dt, rate=rate, mode_rate=mode_rate, mode_steps=int(phase.sum()), fitted_windows=int(use.sum()),
                swing_first=float(swings[0]), swing_last=float(swings[-1]),
                swings=[float(x) for x in swings[::max(1, len(swings)//12)]],
                predicted=sliding_growth(mu, dt, cells), linear_top=complex(values[top]).real)


def critical_friction(dt, cells=(4, 4, 2), low=1e-4, high=0.3, tol=1e-4, floor=1e-2):
    """The smallest mu whose discrete growth rate exceeds floor (1/s; the zero modes of the free sliding block give
    about 4e-4 by rounding at mu = 0), by bisection, with the rates at both ends."""
    ends = [sliding_growth(x, dt, cells)["discrete"] for x in (low, high)]
    if ends[1] <= floor:
        return dict(critical=None, rates=ends)
    if ends[0] > floor:
        return dict(critical=low, rates=ends)
    while high - low > tol:
        mid = 0.5*(low + high)
        if sliding_growth(mid, dt, cells)["discrete"] > floor:
            high = mid
        else:
            low = mid
    return dict(critical=0.5*(low + high), rates=ends)
