# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases of the explicit dynamics criteria (galerkin.explicit_dynamics3d), with their independent references.

docs/packages/galerkin/explicit_dynamics3d.md gives the criteria. ``python tests/galerkin/explicit_dynamics_cases.py
<case> ...`` prints one JSON line per run.
"""
import json
import sys
import time as _time

import numpy as np

from galerkin import explicit_dynamics3d as ed
from galerkin.mesh3d import box_mesh

E_STEEL, RHO_STEEL, L_BAR, W_BAR = 200e9, 7800.0, 1.0, 0.05
C_BAR = np.sqrt(E_STEEL/RHO_STEEL)
V0 = 0.5                 # m/s: peak strain V0/c of about 1e-4 (amendment 1)


# -- C1: the bar wave ---------------------------------------------------------------------------------------------

def bar_mesh(n):
    return box_mesh(L_BAR, W_BAR, W_BAR, n, max(1, n//20), max(1, n//20))


def pulse(tau, power=4, amplitude=V0):
    return lambda t: amplitude*np.sin(np.pi*t/tau)**power if 0.0 <= t <= tau else 0.0


def bar_wave(n, end="free", tau_ratio=0.5, outputs=181, end_time_ratio=1.8, safety=0.9, v0=V0):
    """The C1 run: prescribed axial velocity pulse on x = 0 (lateral components held), free or fixed x = L."""
    mesh = bar_mesh(n)
    tau = tau_ratio*L_BAR/C_BAR
    f = pulse(tau, amplitude=v0)
    x = mesh.nodes[:, 0]
    x0, x1 = np.flatnonzero(np.isclose(x, 0.0)), np.flatnonzero(np.isclose(x, L_BAR))
    pv = {(int(k), 0): f for k in x0}
    pv.update({(int(k), c): 0.0 for k in x0 for c in (1, 2)})
    pd = {(int(k), 0): 0.0 for k in x1} if end == "fixed" else None
    times = np.linspace(0.0, end_time_ratio*L_BAR/C_BAR, outputs)
    start = _time.perf_counter()
    r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=E_STEEL, poisson_ratio=0.0, mass_density=RHO_STEEL,
                                      time=times, prescribed_velocity=pv, prescribed_displacement=pd,
                                      safety_factor=safety)
    seconds = _time.perf_counter() - start
    sign = 1.0 if end == "free" else -1.0
    t = r.time[:, None]
    exact = np.vectorize(f)(t - x[None, :]/C_BAR) + sign*np.vectorize(f)(t - (2*L_BAR - x[None, :])/C_BAR)
    vx = r.velocity[:, :, 0]
    out = dict(n=n, end=end, tau_ratio=tau_ratio, steps=r.step_count, seconds=seconds,
               rel=float(np.max(np.abs(vx - exact))/np.max(np.abs(exact))),
               energy=float(np.max(np.abs(r.energy_balance_error))
                            /np.max(r.kinetic_energy + r.strain_energy + np.abs(r.external_work))),
               momentum=float(np.max(np.abs(r.linear_momentum - r.impulse))/np.max(np.abs(r.linear_momentum))),
               estimate_over_h_c=float(r.stable_time_step[0]/((L_BAR/n)/C_BAR)))
    if end == "free":
        peak = vx[:, x1].max(axis=0)
        out["end_peak_over_2V0"] = float(peak.mean()/(2*v0))
        out["end_spread"] = float((peak.max() - peak.min())/peak.mean())
    else:
        # axial reaction stress at x = L from the reaction forces of the held face
        stress = -r.reaction_force[:, x1, 0].sum(axis=1)/(W_BAR*W_BAR)
        out["end_stress_over_2rhocV0"] = float(np.max(np.abs(stress))/(2*RHO_STEEL*C_BAR*v0))
        mid = np.flatnonzero(np.isclose(x, L_BAR/2))
        curve = vx[:, mid].mean(axis=1)
        i = int(np.argmax(curve))
        y0, y1, y2 = curve[i - 1], curve[i], curve[i + 1]
        shift = 0.5*(y0 - y2)/(y0 - 2*y1 + y2)                 # the parabola's vertex, in output steps
        peak_time = r.time[i] + shift*(r.time[i + 1] - r.time[i])
        out["mid_peak_time_rel"] = float(peak_time/(L_BAR/(2*C_BAR) + tau/2) - 1)
    return out


# -- shared: the linear (small-strain) pencil (K, M_lumped) --------------------------------------------------------

def body_of(mesh, E, nu, rho, model=None):
    return ed._Body(mesh, E, nu, rho, model)


def linear_pencil(body, fixed_dofs):
    """(K, m) on the free components: K assembled from the element tangents at u = 0, m the lumped mass."""
    import scipy.sparse as sp
    T = len(body.tets)
    zero = np.zeros((body.n, 3))
    f = body.deformation(zero, slice(None))
    a = body.stress(f, body.shear, body.lame, tangent=True)[2]
    k = np.einsum("t,taJ,tiJkL,tbL->taibk", body.volumes, body.gradients, a, body.gradients).reshape(T, 12, 12)
    dofs = (3*body.tets[:, :, None] + np.arange(3)).reshape(T, 12)
    K = sp.coo_matrix((k.ravel(), (np.repeat(dofs, 12, axis=1).ravel(), np.tile(dofs, (1, 12)).ravel())),
                      shape=(3*body.n,)*2).tocsr()
    free = np.setdiff1d(np.arange(3*body.n), fixed_dofs)
    return K[free][:, free], np.repeat(body.mass, 3)[free], free


def face_dofs(mesh, axis, value, comps=(0, 1, 2)):
    nodes = np.flatnonzero(np.isclose(mesh.nodes[:, axis], value))
    return nodes, np.array([3*k + c for k in nodes for c in comps])


# -- C2: free axial vibration of the clamped-free bar ---------------------------------------------------------------

def bar_vibration(n, periods=20, per_period=50, amplitude=1.0):
    from scipy.sparse.linalg import eigsh
    mesh = bar_mesh(n)
    body = body_of(mesh, E_STEEL, 0.0, RHO_STEEL)
    x0, held = face_dofs(mesh, 0, 0.0)
    K, m, free = linear_pencil(body, held)
    import scipy.sparse as sp
    exact = [(2*k - 1)*C_BAR/(4*L_BAR) for k in range(1, 6)]
    discrete = []
    for target in exact:
        lam = eigsh(K, k=1, M=sp.diags(m), sigma=(2*np.pi*target)**2, which="LM", return_eigenvectors=False)[0]
        discrete.append(float(np.sqrt(lam)/(2*np.pi)))
    X = mesh.nodes
    v0 = np.zeros_like(X)
    v0[:, 0] = amplitude*np.sin(np.pi*X[:, 0]/(2*L_BAR))
    period = 4*L_BAR/C_BAR
    times = np.linspace(0.0, periods*period, periods*per_period + 1)
    start = _time.perf_counter()
    r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=E_STEEL, poisson_ratio=0.0, mass_density=RHO_STEEL,
                                      time=times, prescribed_displacement={(int(k), c): 0.0 for k in x0 for c in (0, 1, 2)},
                                      initial_velocity=v0)
    seconds = _time.perf_counter() - start
    tip = np.flatnonzero(np.isclose(X[:, 0], L_BAR))
    vt = r.velocity[:, tip, 0].mean(axis=1)
    crossings = []
    for i in range(len(vt) - 1):
        if vt[i] > 0 >= vt[i + 1] or vt[i] < 0 <= vt[i + 1]:
            crossings.append(r.time[i] - vt[i]*(r.time[i + 1] - r.time[i])/(vt[i + 1] - vt[i]))
    crossings = np.array(crossings)
    measured_period = 2*float(np.mean(np.diff(crossings)))
    f = 1/measured_period
    total = r.kinetic_energy + r.strain_energy
    return dict(n=n, steps=r.step_count, seconds=seconds, f_measured=f, f_discrete=discrete[0], f_exact=exact[0],
                vs_discrete=f/discrete[0] - 1, vs_exact=f/exact[0] - 1,
                modes_vs_exact=[d/e - 1 for d, e in zip(discrete, exact)],
                energy=float(np.max(np.abs(r.energy_balance_error))/np.max(total)))



def alternating_outputs(a, b, pairs=150, n=40, seed=1):
    """The C2 bar with output intervals alternating a and b times the automatic step (0.9 of the initial estimate).

    Unequal steps repeated periodically can pump energy into a mode at any step size (parametric resonance of the
    central difference); 1.05 and 2.95 gave steps of 0.525, 0.525, 0.983, 0.983, 0.983 and a growth of 2e6 over
    300 pairs on the landing that split each interval into equal steps (found after the first judged attempt).
    """
    mesh = bar_mesh(n)
    body = body_of(mesh, E_STEEL, 0.0, RHO_STEEL)
    cap = 0.9*body.stable_step(np.zeros((body.n, 3)))
    x0, _ = face_dofs(mesh, 0, 0.0)
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[:, 0] = V0*np.sin(np.pi*mesh.nodes[:, 0]/(2*L_BAR))
    v0 += 1e-6*np.random.default_rng(seed).standard_normal(v0.shape)
    times = np.concatenate([[0.0], np.cumsum(np.tile([a*cap, b*cap], pairs))])
    r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=E_STEEL, poisson_ratio=0.0, mass_density=RHO_STEEL,
                                      time=times, initial_velocity=v0,
                                      prescribed_displacement={(int(k), c): 0.0 for k in x0 for c in (0, 1, 2)})
    total = r.kinetic_energy + r.strain_energy
    return dict(a=a, b=b, steps=r.step_count, growth=float(total.max()/total[0]),
                energy=float(np.abs(r.energy_balance_error).max()/total.max()))


def large_vibration(velocity=9.0, periods=30, per_period=25, n=20):
    """A soft bar (E = 1e6 Pa, nu = 0.3) held at x = 0 in its first axial mode at a large amplitude.

    At 9 m/s the strain reaches about 30 %, so the stable-step estimate rises and falls with the vibration. A step
    that followed it back and forth (the engine before the step was made non-increasing) pumped energy into the
    bar: K + W grew 1.026 times over 30 periods and 1.215 times over 60 (found after the first judged attempt).
    """
    mesh = bar_mesh(n)
    E, rho = 1e6, 1000.0
    x0, _ = face_dofs(mesh, 0, 0.0)
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[:, 0] = velocity*np.sin(np.pi*mesh.nodes[:, 0]/(2*L_BAR))
    period = 4*L_BAR/np.sqrt(E/rho)
    r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=E, poisson_ratio=0.3, mass_density=rho,
                                      time=np.linspace(0.0, periods*period, periods*per_period + 1),
                                      initial_velocity=v0,
                                      prescribed_displacement={(int(k), c): 0.0 for k in x0 for c in (0, 1, 2)})
    total = r.kinetic_energy + r.strain_energy
    return dict(steps=r.step_count, growth=float(total.max()/total[0]),
                energy=float(np.abs(r.energy_balance_error).max()/total[0]), time_step=np.asarray(r.time_step))

# -- C3: manufactured finite-strain motion of the unit cube ---------------------------------------------------------

MU3, NU3, RHO3, E3 = None, 0.3, 1000.0, 1e6
A3, THETA3 = 0.15, 0.3


def _lame(E, nu):
    return E/(2*(1 + nu)), E*nu/((1 + nu)*(1 - 2*nu))


def _omega3():
    mu, _ = _lame(E3, NU3)
    return 0.5*np.sqrt(mu/RHO3)


def _g(X):
    x, y, z = X[..., 0], X[..., 1], X[..., 2]
    p = np.pi
    return np.stack([np.sin(p*y)*np.sin(p*z), 0.5*np.sin(p*x)*np.sin(p*z), 0.25*np.sin(p*x)*np.sin(p*y)], axis=-1)


def _grad_g(X):
    x, y, z = X[..., 0], X[..., 1], X[..., 2]
    p = np.pi
    s, c = np.sin, np.cos
    G = np.zeros(X.shape[:-1] + (3, 3), dtype=np.result_type(X, float))
    G[..., 0, 1], G[..., 0, 2] = p*c(p*y)*s(p*z), p*s(p*y)*c(p*z)
    G[..., 1, 0], G[..., 1, 2] = 0.5*p*c(p*x)*s(p*z), 0.5*p*s(p*x)*c(p*z)
    G[..., 2, 0], G[..., 2, 1] = 0.25*p*c(p*x)*s(p*y), 0.25*p*s(p*x)*c(p*y)
    return G


def _rot(theta):
    c, s = np.cos(theta), np.sin(theta)
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1.0]]), np.array([[-s, -c, 0], [c, -s, 0], [0, 0, 0.0]]), \
        np.array([[-c, s, 0], [-s, -c, 0], [0, 0, 0.0]])


def manufactured(X, t):
    """(u, v, a, F) of x = R(theta(t)) (X + A3 sin(w t) g(X)), theta = THETA3 sin(w t)."""
    w = _omega3()
    s, cs = np.sin(w*t), np.cos(w*t)
    th, thd, thdd = THETA3*s, THETA3*w*cs, -THETA3*w*w*s
    R, R1, R2 = _rot(th)
    g = _g(X)
    y = X + A3*s*g
    yd, ydd = A3*w*cs*g, -A3*w*w*s*g
    x = y @ R.T
    v = (thd*(y @ R1.T)) + yd @ R.T
    a = thdd*(y @ R1.T) + thd*thd*(y @ R2.T) + 2*thd*(yd @ R1.T) + ydd @ R.T
    F = np.einsum("ij,...jk->...ik", R, np.eye(3) + A3*s*_grad_g(X))
    return x - X, v, a, F


def neo_hookean_piola(F, mu, lam):
    """An independent Neo-Hookean P = mu (F - F^-T) + lam ln J F^-T (complex-step safe)."""
    J = np.linalg.det(F)
    Fit = np.swapaxes(np.linalg.inv(F), -1, -2)
    return mu*(F - Fit) + (lam*np.log(J))[..., None, None]*Fit


def _piola_at(X, t):
    mu, lam = _lame(E3, NU3)
    return neo_hookean_piola(manufactured(X, t)[3], mu, lam)


def _div_piola(X, t, h=1e-20):
    out = np.zeros(X.shape)
    for J in range(3):
        Xc = X.astype(complex)
        Xc[..., J] += 1j*h
        out += np.imag(_piola_at(Xc, t)[..., :, J])/h
    return out


def manufactured_run(n, time_step_ratio=None, end_periods=1.25, step=None, keep=False):
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    w = _omega3()
    t_end = end_periods*2*np.pi/w
    X = mesh.nodes
    u0, v0, _, _ = manufactured(X, 0.0)
    boundary = np.flatnonzero(np.any((X < 1e-12) | (X > 1 - 1e-12), axis=1))
    cache = {}

    def values(t):
        if t not in cache:
            if len(cache) > 8:
                cache.clear()
            cache[t] = manufactured(X[boundary], t)[0]
        return cache[t]

    def component(i, c):
        return lambda t: values(t)[i, c]

    prescribed = {(int(k), c): component(i, c) for i, k in enumerate(boundary) for c in range(3)}
    body_force = lambda P, t: RHO3*manufactured(P, t)[2] - _div_piola(P, t)
    kwargs = dict(youngs_modulus=E3, poisson_ratio=NU3, mass_density=RHO3, time=[0.0, t_end],
                  initial_displacement=u0, initial_velocity=v0, body_force_density=body_force,
                  prescribed_displacement=prescribed)
    body = body_of(mesh, E3, NU3, RHO3)
    est = trajectory_estimate(mesh, body)
    dt = step if step is not None else (time_step_ratio*est if time_step_ratio else None)
    start = _time.perf_counter()
    r = ed.solve_explicit_dynamics_3d(mesh, time_step=dt, **kwargs)
    seconds = _time.perf_counter() - start
    exact = manufactured(X, t_end)[0]
    weights = np.zeros(len(X))
    np.add.at(weights, mesh.tets, np.repeat(body.volumes[:, None]/4, 4, axis=1))
    err = np.sqrt(np.sum(weights[:, None]*(r.displacement[-1] - exact)**2)/np.sum(weights[:, None]*exact**2))
    J = np.linalg.det(manufactured(X, t_end)[3])
    total = r.kinetic_energy + r.strain_energy + np.abs(r.external_work)
    if keep:
        return dict(final=r.displacement[-1].copy(), weights=weights, seconds=seconds)
    return dict(n=n, dt=dt, estimate=est, steps=r.step_count, seconds=seconds, l2=float(err),
                displacement=r.displacement[-1].tolist() if n <= 4 else None,
                energy=float(np.max(np.abs(r.energy_balance_error))/np.max(total)), min_exact_J=float(J.min()))


# -- C4: the free spinning cube -----------------------------------------------------------------------------------

def spinning(n=4, revolutions=10, outputs_per_rev=20, E=1e7, nu=0.3, rho=1000.0, size=0.2, model=None):
    mesh = box_mesh(size, size, size, n, n, n)
    X = mesh.nodes - size/2
    mesh.nodes[:] = X
    mu, _ = _lame(E, nu)
    cs = np.sqrt(mu/rho)
    radius = np.sqrt(2)*size/2
    omega = 0.01*cs/radius
    v0 = np.cross(np.array([0.0, 0.0, omega]), X)
    times = np.linspace(0.0, revolutions*2*np.pi/omega, revolutions*outputs_per_rev + 1)
    start = _time.perf_counter()
    r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=E, poisson_ratio=nu, mass_density=rho, time=times,
                                      initial_velocity=v0, model=model)
    seconds = _time.perf_counter() - start
    K0 = r.kinetic_energy[0]
    H = r.angular_momentum
    mass = rho*size**3
    return dict(n=n, steps=r.step_count, seconds=seconds,
                angular=float(np.max(np.linalg.norm(H - H[0], axis=1))/np.linalg.norm(H[0])),
                linear=float(np.max(np.linalg.norm(r.linear_momentum, axis=1))/(mass*omega*radius)),
                strain_over_K0=float(np.max(r.strain_energy)/K0),
                total=float(np.max(np.abs(r.kinetic_energy + r.strain_energy - K0))/K0),
                energy=float(np.max(np.abs(r.energy_balance_error))/K0))


# -- C5: the critical step ----------------------------------------------------------------------------------------

def critical_meshes(seed=20261222):
    out = {}
    bar = bar_mesh(40)
    out["bar"] = (bar, 0.0)
    cube = box_mesh(1.0, 1.0, 1.0, 4, 4, 4)
    out["cube"] = (cube, 0.3)
    pert = box_mesh(1.0, 1.0, 1.0, 4, 4, 4)
    rng = np.random.default_rng(seed)
    inner = np.flatnonzero(np.all((pert.nodes > 1e-9) & (pert.nodes < 1 - 1e-9), axis=1))
    pert.nodes[inner] += 0.2*0.25*rng.uniform(-1, 1, (len(inner), 3))
    out["cube perturbed"] = (pert, 0.3)
    return out


def critical(name, ratios=(0.99, 1.01), steps=5000, alpha_factor=0.0, seed=7):
    from scipy.sparse.linalg import eigsh
    import scipy.sparse as sp
    mesh, nu = critical_meshes()[name]
    E, rho = (E_STEEL, RHO_STEEL)
    body = body_of(mesh, E, nu, rho)
    x0, held = face_dofs(mesh, 0, 0.0)
    K, m, free = linear_pencil(body, held)
    lam = eigsh(K, k=1, M=sp.diags(m), which="LA", return_eigenvectors=False, tol=1e-12)[0]
    dt_true = 2/np.sqrt(lam)
    est = body.stable_step(np.zeros((body.n, 3)))
    omega_bound = 2/est
    rng = np.random.default_rng(seed)
    v0 = 1e-6*rng.standard_normal((body.n, 3))
    v0[x0] = 0.0
    out = dict(name=name, dt_true=float(dt_true), estimate=float(est), ratio=float(est/dt_true), runs={})
    for q in ratios:
        dt = q*dt_true
        times = np.arange(0, steps + 1, 50)*dt
        try:
            r = ed._solve(mesh, youngs_modulus=E, poisson_ratio=nu, mass_density=rho, time=times,
                          prescribed_displacement={(int(k), c): 0.0 for k in x0 for c in (0, 1, 2)},
                          initial_velocity=v0, time_step=dt, check_step=False,
                          mass_proportional_damping_coefficient=alpha_factor*omega_bound or None)
            e = r.kinetic_energy + r.strain_energy
            growth = float(np.max(e)/e[0]) if np.all(np.isfinite(e)) else float("inf")
            # the central-difference scheme's conserved energy of the linear system (no damping):
            # 1/2 v^T M v + 1/2 u^T K u - dt^2/8 (K u)^T M^-1 (K u), on the free components
            uf = r.displacement.reshape(len(r.time), -1)[:, free]
            vf = r.velocity.reshape(len(r.time), -1)[:, free]
            ku = (K @ uf.T).T
            shadow = 0.5*np.sum(m*vf*vf, axis=1) + 0.5*np.sum(uf*ku, axis=1) - dt*dt/8*np.sum(ku*ku/m, axis=1)
            out["runs"][q] = dict(growth=growth, stopped=None,
                                  shadow_change=float(np.max(np.abs(shadow/shadow[0] - 1))),
                                  shadow_rise=float(np.max(shadow/shadow[0] - 1)))
        except ed.ExplicitDynamicsError as exc:
            out["runs"][q] = dict(growth=float("inf"), stopped=str(exc)[:80])
        except (FloatingPointError, ValueError) as exc:
            out["runs"][q] = dict(growth=float("inf"), stopped=str(exc)[:80])
    return out


def tangent_check(model=None, seed=3):
    """C5-d (amended): the elements' omega_e^2 by the estimate's 9 x 9 route against the 12 x 12 tangent from
    central differences of the element forces, at a stretched and sheared state."""
    mesh = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
    body = body_of(mesh, 1e6, 0.3, 1000.0, model)
    X = mesh.nodes
    u = np.stack([0.3*X[:, 0] + 0.2*X[:, 1], 0.1*X[:, 0] - 0.1*X[:, 1] + 0.15*X[:, 2], 0.05*X[:, 2]], axis=1)
    u += 0.02*np.random.default_rng(seed).standard_normal(u.shape)
    bounds = body.element_bounds(u)
    worst = 0.0
    for e in range(len(body.tets)):
        ue = u[body.tets[e]]
        h = 1e-6
        k = np.zeros((12, 12))
        for j in range(12):
            d = np.zeros(12)
            d[j] = h
            k[:, j] = ((body.element_force(ue + d.reshape(4, 3), e) - body.element_force(ue - d.reshape(4, 3), e))
                       .ravel()/(2*h))
        k = 0.5*(k + k.T)
        me = body.density[e]*body.volumes[e]/4
        lam = np.linalg.eigvalsh(k/me)[-1]
        worst = max(worst, abs(bounds[e]/lam - 1))
    return dict(worst=float(worst))


def rollback_case(speed_ratio=0.2, n=3, safety=1.0):
    """A fast compression with safety 1: the estimate falls between re-estimations, so the run must return."""
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    E, nu, rho = 1e6, 0.3, 1000.0
    mu, lam = _lame(E, nu)
    cd = np.sqrt((lam + 2*mu)/rho)
    top, _ = face_dofs(mesh, 2, 1.0)
    bottom, _ = face_dofs(mesh, 2, 0.0)
    speed = speed_ratio*cd
    pv = {(int(k), 2): -speed for k in top}
    pd = {(int(k), c): 0.0 for k in bottom for c in (0, 1, 2)}
    t_end = 0.3/speed
    r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=E, poisson_ratio=nu, mass_density=rho,
                                      time=np.linspace(0, t_end, 4), prescribed_velocity=pv,
                                      prescribed_displacement=pd, safety_factor=safety)
    return dict(rollbacks=r.rollback_count, steps=r.step_count,
                estimate_ratio=float(r.stable_time_step[-1]/r.stable_time_step[0]))


# -- C6: against solve_structural_transient_3d (small strain) ---------------------------------------------------------

def implicit_comparison(n, end=12e-3, outputs=121, traction=1e3):
    from galerkin.structural_transient3d import solve_structural_transient_3d
    mesh = bar_mesh(n)
    nu = 0.3
    x0, held = face_dofs(mesh, 0, 0.0)
    times = np.linspace(0.0, end, outputs)
    load = {"x1": np.array([0.0, traction, 0.0])}
    start = _time.perf_counter()
    r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=E_STEEL, poisson_ratio=nu, mass_density=RHO_STEEL,
                                      time=times, prescribed_displacement={(int(k), c): 0.0 for k in x0 for c in (0, 1, 2)},
                                      traction=load)
    explicit_seconds = _time.perf_counter() - start
    est = float(r.stable_time_step[0])
    steps = int(np.ceil(end/(est/2)))
    fine = np.linspace(0.0, end, steps + 1)
    pick = np.round(np.linspace(0, steps, outputs)).astype(int)
    start = _time.perf_counter()
    s = solve_structural_transient_3d(mesh, youngs_modulus=E_STEEL, poisson_ratio=nu, mass_density=RHO_STEEL,
                                      prescribed_displacement={(int(k), c): 0.0 for k in x0 for c in (0, 1, 2)},
                                      time=fine, traction=load, sample_indices=pick)
    implicit_seconds = _time.perf_counter() - start
    tip = np.flatnonzero(np.isclose(mesh.nodes[:, 0], L_BAR))
    a = r.displacement[:, tip, 1].mean(axis=1)
    b = np.asarray(s.displacement)[:, tip, 1].mean(axis=1)
    return dict(n=n, rel=float(np.max(np.abs(a - b))/np.max(np.abs(b))), peak=float(np.max(np.abs(b))),
                peak_time=float(times[int(np.argmax(np.abs(b)))]), explicit_seconds=explicit_seconds,
                implicit_seconds=implicit_seconds, implicit_steps=steps)


# -- C7-c: the long undamped run --------------------------------------------------------------------------------

def long_run(n=20, periods=200, per_period=8, amplitude=1.0):
    mesh = bar_mesh(n)
    x0, _ = face_dofs(mesh, 0, 0.0)
    X = mesh.nodes
    v0 = np.zeros_like(X)
    v0[:, 0] = amplitude*np.sin(np.pi*X[:, 0]/(2*L_BAR))
    period = 4*L_BAR/C_BAR
    times = np.linspace(0.0, periods*period, periods*per_period + 1)
    start = _time.perf_counter()
    r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=E_STEEL, poisson_ratio=0.0, mass_density=RHO_STEEL,
                                      time=times, prescribed_displacement={(int(k), c): 0.0 for k in x0 for c in (0, 1, 2)},
                                      initial_velocity=v0)
    seconds = _time.perf_counter() - start
    e = r.kinetic_energy + r.strain_energy
    k = max(1, len(e)//20)
    return dict(n=n, periods=periods, steps=r.step_count, seconds=seconds,
                drift=float(abs(e[-k:].mean()/e[:k].mean() - 1)))


# -- C12: an independent assembly (scikit-fem) with a leapfrog written here ---------------------------------------------

def skfem_comparison(n=3, steps=400, speed=2.0):
    """Same mesh and step: the engine against scikit-fem's own P1 assembly of the Neo-Hookean internal force with
    the central-difference loop written below; x0 held, an initial transverse velocity growing along x."""
    import skfem
    from skfem.helpers import grad, ddot
    mesh = box_mesh(1.0, 0.2, 0.2, 5*n, n, n)
    E, nu, rho = 1e6, 0.3, 1000.0
    mu, lam = _lame(E, nu)
    m = skfem.MeshTet(mesh.nodes.T.copy(), mesh.tets.T.copy())
    basis = skfem.Basis(m, skfem.ElementVector(skfem.ElementTetP1()), intorder=1)

    @skfem.LinearForm
    def internal(v, w):
        F = np.array(grad(w["u"]), copy=True)
        for i in range(3):
            F[i, i] += 1
        J = (F[0, 0]*(F[1, 1]*F[2, 2] - F[1, 2]*F[2, 1]) - F[0, 1]*(F[1, 0]*F[2, 2] - F[1, 2]*F[2, 0])
             + F[0, 2]*(F[1, 0]*F[2, 1] - F[1, 1]*F[2, 0]))
        inv = np.zeros_like(F)
        inv[0, 0] = F[1, 1]*F[2, 2] - F[1, 2]*F[2, 1]
        inv[0, 1] = F[0, 2]*F[2, 1] - F[0, 1]*F[2, 2]
        inv[0, 2] = F[0, 1]*F[1, 2] - F[0, 2]*F[1, 1]
        inv[1, 0] = F[1, 2]*F[2, 0] - F[1, 0]*F[2, 2]
        inv[1, 1] = F[0, 0]*F[2, 2] - F[0, 2]*F[2, 0]
        inv[1, 2] = F[0, 2]*F[1, 0] - F[0, 0]*F[1, 2]
        inv[2, 0] = F[1, 0]*F[2, 1] - F[1, 1]*F[2, 0]
        inv[2, 1] = F[0, 1]*F[2, 0] - F[0, 0]*F[2, 1]
        inv[2, 2] = F[0, 0]*F[1, 1] - F[0, 1]*F[1, 0]
        inv = inv/J
        FiT = np.einsum("ij...->ji...", inv)
        P = mu*(F - FiT) + lam*np.log(J)*FiT
        return ddot(P, grad(v))

    @skfem.BilinearForm
    def mass_form(u, v, w):
        return rho*(u[0]*v[0] + u[1]*v[1] + u[2]*v[2])

    lumped = np.asarray(mass_form.assemble(basis).sum(axis=1)).ravel()
    X = mesh.nodes
    v0 = np.zeros_like(X)
    v0[:, 1] = speed*X[:, 0]
    x0 = np.flatnonzero(np.isclose(X[:, 0], 0.0))
    held = basis.get_dofs(lambda x: np.isclose(x[0], 0.0)).all()
    engine_body = body_of(mesh, E, nu, rho)
    dt = 0.9*engine_body.stable_step(np.zeros((engine_body.n, 3)))
    times = np.arange(steps + 1)*dt
    r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=E, poisson_ratio=nu, mass_density=rho,
                                      time=times[::max(1, steps//10)], time_step=dt, initial_velocity=v0,
                                      prescribed_displacement={(int(k), c): 0.0 for k in x0 for c in (0, 1, 2)})
    # the test's own leapfrog on scikit-fem's DOF ordering
    order = basis.nodal_dofs.T                                   # (N, 3) dof index of node k, component c
    u = np.zeros(basis.N)
    v = np.zeros(basis.N)
    v[order] = v0
    v[held] = 0.0

    def force(u):
        return internal.assemble(basis, u=basis.interpolate(u))

    f = force(u)
    rows = []
    for i in range(1, steps + 1):
        vh = v - 0.5*dt*f/lumped
        vh[held] = 0.0
        u = u + dt*vh
        f = force(u)
        v = vh - 0.5*dt*f/lumped
        v[held] = 0.0
        if i % max(1, steps//10) == 0:
            rows.append(u[order].copy())
    ours = r.displacement[1:]
    ref = np.array(rows)
    strain = float(np.max(np.abs(np.diff(ref[-1][:, 1])))) if False else None
    peak = float(np.max(np.abs(ref)))
    return dict(steps=steps, dt=dt, rel=float(np.max(np.abs(ours - ref))/peak), peak_displacement=peak,
                max_shear=float(speed*steps*dt))


# -- MR, Ogden: energy-force consistency and balances ---------------------------------------------------------------

def model_checks():
    from galerkin.hyperelasticity3d import MooneyRivlin, Ogden
    out = {}
    for name, model in (("mooney_rivlin", MooneyRivlin(c01_fraction=0.3)),
                        ("ogden", Ogden(terms=((1.0, 1.3), (0.2, 5.0), (-0.05, -2.0))))):
        mesh = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
        body = body_of(mesh, 1e6, 0.3, 1000.0, model)
        X = mesh.nodes
        u = np.stack([0.25*X[:, 0] + 0.1*X[:, 1], -0.1*X[:, 1] + 0.2*X[:, 2], 0.05*X[:, 0]], axis=1)
        f, _ = body.internal(u)
        h = 1e-6
        worst = 0.0
        for k in range(len(X)):
            for c in range(3):
                up, um = u.copy(), u.copy()
                up[k, c] += h
                um[k, c] -= h
                fd = (body.internal(up)[1] - body.internal(um)[1])/(2*h)
                worst = max(worst, abs(fd - f[k, c]))
        spin = spinning(n=2, revolutions=1, model=model)
        out[name] = dict(force_vs_energy=float(worst/np.max(np.abs(f))), tangent=tangent_check(model)["worst"],
                         spin=spin)
    return out


def orders(values, ratio=2.0):
    v = np.asarray(values, dtype=float)
    return [float(x) for x in np.log(v[:-1]/v[1:])/np.log(ratio)]


def trajectory_estimate(mesh, body, end_periods=1.25, samples=101):
    """The smallest stable-step estimate along the exact C3 motion (the body stiffens as it deforms)."""
    w = _omega3()
    times = np.linspace(0.0, end_periods*2*np.pi/w, samples)
    return float(min(body.stable_step(manufactured(mesh.nodes, t)[0]) for t in times))


def time_ladder(n=8, divisions=(1, 2, 4), reference=16):
    """C3-b: n = 8 at dt0 = 0.8 dt_est, dt0/2, dt0/4 against dt0/16 (self-convergence)."""
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    body = body_of(mesh, E3, NU3, RHO3)
    dt0 = 0.8*trajectory_estimate(mesh, body)
    runs = {d: manufactured_run(n, step=dt0/d, keep=True) for d in divisions + (reference,)}
    ref = runs[reference]["final"]
    weights = runs[reference]["weights"]
    diffs = [float(np.sqrt(np.sum(weights[:, None]*(runs[d]["final"] - ref)**2)/np.sum(weights[:, None]*ref**2)))
             for d in divisions]
    return dict(n=n, dt0=dt0, differences=diffs, orders=orders(diffs),
                seconds=float(sum(r["seconds"] for r in runs.values())))


def run_all(selected):
    out = {}
    if "c1" in selected:
        free = [bar_wave(n, "free") for n in (40, 80, 160)]
        out["c1"] = dict(free=free, orders=orders([f["rel"] for f in free]), fixed=bar_wave(160, "fixed"))
    if "c2" in selected:
        out["c2"] = bar_vibration(80)
    if "c3" in selected:
        space = []
        for n in (4, 8, 16):
            row = manufactured_run(n, time_step_ratio=0.5)
            row.pop("displacement", None)
            space.append(row)
        out["c3"] = dict(space=space, orders=orders([r["l2"] for r in space]), time=time_ladder())
    if "c4" in selected:
        out["c4"] = spinning()
    if "c5" in selected:
        out["c5"] = dict(runs=[critical(name) for name in ("bar", "cube", "cube perturbed")],
                         damped=critical("cube", alpha_factor=0.1), tangent=tangent_check(),
                         rollback=rollback_case())
    if "c6" in selected:
        out["c6"] = [implicit_comparison(n) for n in (40, 80)]
    if "c7c" in selected:
        out["c7c"] = long_run()
    if "c12" in selected:
        out["c12"] = skfem_comparison(3, 400)
    if "c13" in selected:
        out["c13"] = model_checks()
    return out


if __name__ == "__main__" and sys.argv[1] == "all":
    data = run_all(sys.argv[3:] or ("c1", "c2", "c3", "c4", "c5", "c6", "c7c", "c12", "c13"))
    with open(sys.argv[2], "w") as fh:
        json.dump(data, fh, indent=1, default=float)
    print(json.dumps(data, default=float)[:2000])
elif __name__ == "__main__":
    case, *args = sys.argv[1:]
    if case == "c1":
        n, end = int(args[0]), args[1]
        kw = {k: float(v) for k, v in (a.split("=") for a in args[2:])}
        print(json.dumps(bar_wave(n, end, **kw)))
    elif case == "c2":
        print(json.dumps(bar_vibration(int(args[0]), *[int(a) for a in args[1:]])))
    elif case == "c3":
        kw = {k: float(v) for k, v in (a.split("=") for a in args[1:])}
        print(json.dumps(manufactured_run(int(args[0]), **kw)))
    elif case == "c4":
        print(json.dumps(spinning(*[int(a) for a in args])))
    elif case == "c5":
        print(json.dumps(critical(args[0], **{k: float(v) for k, v in (a.split("=") for a in args[1:])})))
    elif case == "c5d":
        print(json.dumps(tangent_check()))
    elif case == "rollback":
        print(json.dumps(rollback_case()))
    elif case == "c6":
        print(json.dumps(implicit_comparison(int(args[0]))))
    elif case == "c7c":
        print(json.dumps(long_run(*[int(a) for a in args])))
    elif case == "c12":
        print(json.dumps(skfem_comparison(*[int(a) for a in args])))
    elif case == "models":
        print(json.dumps(model_checks()))
