# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases of the deformable-contact registration (92b0ee55, amendment 1), shared by its tests and studies.

Each function returns plain numbers; the bounds are asserted by the tests. One OpenBLAS thread is assumed for the
timings reported.
"""

from __future__ import annotations

import time as _time

import numpy as np

from galerkin import explicit_dynamics3d as ed
from galerkin.mesh3d import Mesh3D, box_mesh

E, RHO = 200e9, 7800.0
C = np.sqrt(E/RHO)


def join(*parts):
    """One mesh of several meshes, each a (mesh, offset vector, prefix): every face tag kept as prefix_tag."""
    nodes, tets, tags, offsets = [], [], {}, []
    base = 0
    for mesh, shift, prefix in parts:
        nodes.append(mesh.nodes + np.asarray(shift, dtype=float))
        tets.append(mesh.tets + base)
        for k, v in mesh.tagged_faces.items():
            tags[f"{prefix}_{k}"] = v + base
        offsets.append(base)
        base += mesh.num_nodes
    return Mesh3D(np.concatenate(nodes), np.concatenate(tets), tagged_faces=tags), offsets


def lumped_mass(mesh, rho=RHO):
    return ed._Body(mesh, E, 0.0, rho, None).mass


# -- D1: two identical bars colliding ----------------------------------------------------------------------------

BARS = dict(L=0.1, w=5e-3, gap=1e-5, V=1.0)


def bars(cells, cross=(1, 2), outputs=1301, limit=0.5, order=("a_x1", "b_x0")):
    """D1: two steel bars L x w x w (nu = 0), the first at V toward the second at rest, 0.01 mm apart. The pair is
    the facing end faces; the bars have cross meshes cross[0] and cross[1] cells across. Measured: the contact time
    (the force on bar a above half of A rho c V / 2), the mean interface stress over the middle 80 % of the
    contact, the mass-weighted mean velocities after separation, the energy and momentum."""
    p = BARS
    L, w, V = p["L"], p["w"], p["V"]
    a = box_mesh(L, w, w, cells, cross[0], cross[0])
    b = box_mesh(L, w, w, cells, cross[1], cross[1])
    mesh, (oa, ob) = join((a, (0, 0, 0), "a"), (b, (L + p["gap"], 0, 0), "b"))
    n_a = a.num_nodes
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[:n_a, 0] = V
    end = (p["gap"]/V + 2.6*L/C)
    start = _time.perf_counter()
    r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=E, poisson_ratio=0.0, mass_density=RHO,
                                      time=np.linspace(0.0, end, outputs), initial_velocity=v0,
                                      contact={tuple(order): ed.SurfacePair3D()}, contact_step_limit=limit)
    seconds = _time.perf_counter() - start
    mass = lumped_mass(mesh)
    m_a, m_b = mass[:n_a].sum(), mass[n_a:].sum()
    force = -r.contact_force[:, :n_a, 0].sum(axis=1)               # compressive force on bar a, positive
    f0 = w*w*RHO*C*V/2
    above = np.flatnonzero(force > 0.5*f0)
    t_on, t_off = r.time[above[0]], r.time[above[-1]]
    contact_time = t_off - t_on
    middle = (r.time >= t_on + 0.1*contact_time) & (r.time <= t_off - 0.1*contact_time)
    stress = float(np.mean(force[middle]))/(w*w)
    v_a = float(mass[:n_a] @ r.velocity[-1, :n_a, 0])/m_a
    v_b = float(mass[n_a:] @ r.velocity[-1, n_a:, 0])/m_b
    k0 = 0.5*m_a*V*V
    return dict(cells=cells, cross=list(cross), steps=r.step_count, rollbacks=r.rollback_count, seconds=seconds,
                contact_time_rel=contact_time/(2*L/C) - 1, stress_rel=stress/(RHO*C*V/2) - 1,
                v_a_over_V=v_a/V, v_b_rel=v_b/V - 1, energy=float(np.max(np.abs(r.energy_balance_error))/k0),
                momentum=float(np.max(np.abs(r.linear_momentum[:, 0] - r.linear_momentum[0, 0]))/(m_a*V)),
                max_step_product=float(np.max(r.contact_step_product)),
                displacement=r.displacement, contact_force=r.contact_force)


# -- D3: momentum of two free bodies meeting off-centre -----------------------------------------------------------

def cubes(cells=(3, 4), friction=0.0, end_transits=3.0, outputs=61, mode="pair"):
    """D3: two free elastic cubes (0.1 m, nu = 0.3, soft: E = 1e7) meeting off-centre: the second offset by
    (0, 0.03, 0.02) m, approaching at 2 m/s with a spin of 20 rad/s about z, 0.1 mm apart. No supports, no damping.
    Measured: the largest change of the linear and the angular momentum (about the origin) over the run.
    mode "self" declares self-contact on one tag holding both cubes' six faces (SC2), "self reversed" the same tag
    with cube b's faces first; the result and the cubes' node ranges are returned too, and the springs of the
    formed pairs at the step of the largest normal force."""
    e, nu, rho = 1e7, 0.3, 1000.0
    s = 0.1
    a = box_mesh(s, s, s, cells[0], cells[0], cells[0])
    b = box_mesh(s, s, s, cells[1], cells[1], cells[1])
    mesh, (oa, ob) = join((a, (0, 0, 0), "a"), (b, (s + 1e-4, 0.03, 0.02), "b"))
    n_a = a.num_nodes
    contact = {("a_x1", "b_x0"): ed.SurfacePair3D(friction_coefficient=friction)}
    if mode != "pair":
        faces = {k: v for k, v in mesh.tagged_faces.items()}
        order = ("a", "b") if mode == "self" else ("b", "a")
        skin = np.concatenate([faces[f"{c}_{f}"] for c in order for f in ("x0", "x1", "y0", "y1", "z0", "z1")])
        mesh = Mesh3D(mesh.nodes, mesh.tets, tagged_faces={"skin": skin})
        contact = {("skin", "skin"): ed.SurfacePair3D(friction_coefficient=friction)}
    x = mesh.nodes
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[:n_a, 0] = 1.0
    v0[n_a:, 0] = -1.0
    centre = x[n_a:].mean(axis=0)
    spin = 20.0
    v0[n_a:, 0] += -spin*(x[n_a:, 1] - centre[1])
    v0[n_a:, 1] += spin*(x[n_a:, 0] - centre[0])
    cd = np.sqrt(e*(1 - nu)/((1 + nu)*(1 - 2*nu))/rho)
    end = 1e-4/2.0 + end_transits*s/cd
    # D3-c: the derived residual of the angular momentum with friction, sum over steps of dt sum_pairs |g| |F_t|
    from galerkin import _pair_contact as pcm
    residual, times = [], [0.0]
    orig = pcm.PairContact.step

    springs = [0.0, 0.0]                                   # (largest normal force, the springs' sum there)

    def spy(self, u0, u1, state, *more):
        out = orig(self, u0, u1, state, *more)
        new = out[0]
        formed = new["status"] == pcm.PAIRED
        residual.append(float(np.sum(np.abs(new["gap"][formed])*np.linalg.norm(new["stick"][formed], axis=1))))
        k = new["k"] if "k" in new else self.k
        normal = float(np.sum(-k[formed]*new["gap"][formed]))
        if normal > springs[0]:
            springs[:] = [normal, float(np.sum(k[formed]))]
        return out

    pcm.PairContact.step = spy
    start = _time.perf_counter()
    try:
        r = ed._solve(mesh, youngs_modulus=e, poisson_ratio=nu, mass_density=rho,
                      time=np.linspace(0.0, end, outputs), initial_velocity=v0,
                      contact=contact, _hook=lambda t, u, v: times.append(float(t)))
    finally:
        pcm.PairContact.step = orig
    seconds = _time.perf_counter() - start
    # the first spy call is the check of the initial state; then one per step (a step redone counts twice, which
    # only widens the bound)
    steps = np.abs(np.diff(times))
    bound = float(np.sum(np.array(residual[1:1 + len(steps)])*steps))
    p0 = r.linear_momentum[0]
    l0 = r.angular_momentum[0]
    # the scales: the sum of the nodes' momentum magnitudes, and of their moments' magnitudes, at the start (the
    # totals themselves are near zero: equal and opposite bodies)
    mass = ed._Body(mesh, e, nu, rho, None).mass
    speed = np.linalg.norm(v0, axis=1)
    scale_p = float(mass @ speed)
    scale_l = float(mass @ (np.linalg.norm(x, axis=1)*speed))
    return dict(cells=list(cells), friction=friction, steps=r.step_count, seconds=seconds,
                linear=float(np.max(np.linalg.norm(r.linear_momentum - p0, axis=1)))/scale_p,
                angular=float(np.max(np.linalg.norm(r.angular_momentum - l0, axis=1)))/scale_l,
                angular_change=float(np.max(np.linalg.norm(r.angular_momentum - l0, axis=1))),
                angular_bound=bound,
                contact_energy_max=float(np.max(r.contact_energy)), touched=bool(np.nanmin(r.minimum_gap) < 0),
                energy=float(np.max(np.abs(r.energy_balance_error))/r.kinetic_energy[0]), result=r, n_a=n_a,
                mass=mass, spring_sum=springs[1])


def ball_mesh(n, radius):
    """A ball of the given radius about the origin: an n x n x n box [-1, 1]^3 mapped onto the ball by
    x' = x sqrt(1 - y^2/2 - z^2/2 + y^2 z^2/3) (and cyclically); its six faces are one tag, "surface"."""
    mesh = box_mesh(2.0, 2.0, 2.0, n, n, n)
    s = mesh.nodes - 1.0
    x, y, z = s[:, 0], s[:, 1], s[:, 2]
    nodes = radius*np.stack([x*np.sqrt(1 - y*y/2 - z*z/2 + y*y*z*z/3), y*np.sqrt(1 - z*z/2 - x*x/2 + z*z*x*x/3),
                             z*np.sqrt(1 - x*x/2 - y*y/2 + x*x*y*y/3)], axis=1)
    faces = np.concatenate([mesh.tagged_faces[k] for k in ("x0", "x1", "y0", "y1", "z0", "z1")])
    return Mesh3D(nodes, mesh.tets, tagged_faces={"surface": faces})


def free_balls(n=4, friction=0.0, end_transits=3.0, outputs=61):
    """D3-f (registered 2026-12-23, post hoc): two free balls of radius 0.1 m, n x n x n cells each (coarse, so most
    closest points fall on edges and vertices of the curved tessellation), meeting off-centre as the D3 cubes: the
    second offset by (0, 0.03, 0.02) m, approaching at 2 m/s with a spin of 20 rad/s about z, 0.1 mm apart. Measured
    as D3: the largest change of the linear and angular momentum over the scale of the nodes' momenta, and the
    warnings of the run."""
    import warnings
    e, nu, rho, r0 = 1e7, 0.3, 1000.0, 0.1
    a, b = ball_mesh(n, r0), ball_mesh(n, r0)
    mesh, (oa, ob) = join((a, (0, 0, 0), "a"), (b, (2*r0 + 1e-4, 0.03, 0.02), "b"))
    n_a = a.num_nodes
    x = mesh.nodes
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[:n_a, 0] = 1.0
    v0[n_a:, 0] = -1.0
    centre = x[n_a:].mean(axis=0)
    spin = 20.0
    v0[n_a:, 0] += -spin*(x[n_a:, 1] - centre[1])
    v0[n_a:, 1] += spin*(x[n_a:, 0] - centre[0])
    cd = np.sqrt(e*(1 - nu)/((1 + nu)*(1 - 2*nu))/rho)
    end = 1e-4/2.0 + 0.06/2.0 + end_transits*2*r0/cd
    start = _time.perf_counter()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = ed._solve(mesh, youngs_modulus=e, poisson_ratio=nu, mass_density=rho,
                      time=np.linspace(0.0, end, outputs), initial_velocity=v0,
                      contact={("a_surface", "b_surface"): ed.SurfacePair3D(friction_coefficient=friction)})
    seconds = _time.perf_counter() - start
    p0, l0 = r.linear_momentum[0], r.angular_momentum[0]
    mass = ed._Body(mesh, e, nu, rho, None).mass
    speed = np.linalg.norm(v0, axis=1)
    return dict(cells=n, friction=friction, steps=r.step_count, seconds=seconds,
                linear=float(np.max(np.linalg.norm(r.linear_momentum - p0, axis=1)))/float(mass @ speed),
                angular=float(np.max(np.linalg.norm(r.angular_momentum - l0, axis=1)))/float(
                    mass @ (np.linalg.norm(x, axis=1)*speed)),
                touched=bool(np.nanmin(r.minimum_gap) < 0), peak_force=float(np.max(np.abs(r.contact_force[:, :n_a, 0].sum(axis=1)))),
                energy=float(np.max(np.abs(r.energy_balance_error))/r.kinetic_energy[0]),
                warnings=[(w.category.__name__, str(w.message)) for w in caught])


def table_slide(outputs=321, end=0.85):
    """D16 (amendment 3, held out): a 0.05 m block (4 x 4 x 4 cells) resting on a 0.2 x 0.1 x 0.05 m table (8 x 4 x 2
    cells, its bottom held), under gravity 9.81 m/s^2 ramped in over 5 axial transits of the block, slides
    frictionless at 0.2 m/s toward the table's edge (x = 0.2 m) from 0.1 m before it; pair (block z0, table z1).
    Measured: a, the mean support force over m g while the block's centre of mass is over the table (from 0.05 s
    to 0.6 s); b, the largest pair force at outputs where the footprints overlap by at most one reference length
    of the table's top faces (RELEASE of amendment 3); c, the block's mean vertical acceleration over -g after the
    last pair opens; d, the largest energy balance error over the work of gravity."""
    import warnings
    e, nu, rho, g = 1e7, 0.3, 1000.0, 9.81
    table = box_mesh(0.2, 0.1, 0.05, 8, 4, 2)
    block = box_mesh(0.05, 0.05, 0.05, 4, 4, 4)
    mesh, (ot, ob) = join((table, (0, 0, 0), "t"), (block, (0.05, 0.025, 0.05 + 1e-5), "b"))
    x = mesh.nodes
    held = {(int(k), c): 0.0 for k in np.flatnonzero(np.isclose(x[:, 2], 0.0)) for c in range(3)}
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[ob:, 0] = 0.2
    ramp = 5*0.05/np.sqrt(e/rho)
    gravity = lambda points, t: np.array([0.0, 0.0, -rho*g*min(t/ramp, 1.0)])     # N/m^3
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=e, poisson_ratio=nu, mass_density=rho,
                                          time=np.linspace(0.0, end, outputs), initial_velocity=v0,
                                          prescribed_displacement=held, body_force_density=gravity,
                                          contact={("b_z0", "t_z1"): ed.SurfacePair3D()})
    mass = lumped_mass(mesh, rho)[ob:]
    m = float(mass.sum())
    support = r.contact_force[:, ob:, 2].sum(axis=1)
    com = (mass[None, :, None]*(x[ob:] + r.displacement[:, ob:])).sum(axis=1)/m
    window = (r.time >= 0.05) & (com[:, 0] <= 0.2) & (r.time <= 0.6)
    bottom = np.flatnonzero(np.isclose(x[ob:, 2], x[ob:, 2].min())) + ob
    trailing = (x[bottom, 0] + r.displacement[:, bottom, 0]).min(axis=1)
    reference = 0.025                                  # the table's top faces: shortest edge 0.025 m
    off = (0.2 - trailing) <= 1.0*reference
    touching = np.abs(support) > 0
    last = int(np.flatnonzero(touching)[-1]) if touching.any() else 0
    after = np.arange(last + 2, len(r.time))
    fall = float(np.polyfit(r.time[after], com[after, 2], 2)[0]*2) if after.size > 5 else float("nan")
    work = float(np.max(np.abs(r.external_work)))
    return dict(steps=r.step_count, support_rel=float(np.mean(support[window]))/(m*g) - 1,
                force_when_off=float(np.max(np.abs(support[off]))) if off.any() else 0.0,
                off_from=float(r.time[np.flatnonzero(off)[0]]) if off.any() else None,
                last_force_t=float(r.time[last]), fall_rel=fall/(-g) - 1,
                energy=float(np.max(np.abs(r.energy_balance_error)))/work,
                warnings=[(w.category.__name__, str(w.message)[:120]) for w in caught])


# -- D17: a block tipping off a table's edge (post hoc, after the review of the rim hold) --------------------------

TIP = dict(e=1e7, nu=0.3, rho=1000.0, g=9.81, edge=0.2, top=0.05, times=(0.040, 0.080, 0.120, 0.140))
#: D17a (the review's case) and D17b (held out): block size (m), cells and sliding speed (m/s)
TIP_CASES = {"a": dict(size=(0.05, 0.05, 0.05), cells=(4, 4, 4), speed=0.2),
             "b": dict(size=(0.10, 0.05, 0.05), cells=(8, 4, 4), speed=0.5)}


def rigid_tilt(length, height, speed, times, dt=1e-6, omega_c=1e4):
    """The tilt (deg, nose down) of a rigid length x height block at the given times: planar, its centre over the edge
    at t = 0, flat on the table and sliding at speed, frictionless on the fixed edge (TIP edge, top). The edge
    against the bottom face and the rear bottom corner against the table top by a stiff penalty (omega_c, 5 % of
    critical damping); RK4 at dt."""
    g, edge, top = TIP["g"], TIP["edge"], TIP["top"]
    m, inertia = length*height, length*height*(length**2 + height**2)/12.0     # per unit density and depth
    k = m*omega_c**2
    c = 0.1*np.sqrt(k*m)
    half_l, half_h = length/2, height/2

    def rhs(y):
        x, z, th, vx, vz, w = y
        ex, ez = np.array([np.cos(th), -np.sin(th)]), np.array([np.sin(th), np.cos(th)])    # body axes
        # a point at r from the centre moves at v + w (r_z, -r_x); a force F there has the torque F_x r_z - F_z r_x
        force, torque = np.zeros(2), 0.0
        r = np.array([edge - x, top - z])                                  # the edge, from the centre
        if abs(r @ ex) <= half_l and r @ ez + half_h > 0:                  # the edge inside the block
            speed_n = (np.array([vx, vz]) + w*np.array([r[1], -r[0]])) @ ez
            f = max(k*(r @ ez + half_h) - c*speed_n, 0.0)*ez
            force += f
            torque += f[0]*r[1] - f[1]*r[0]
        r = -half_l*ex - half_h*ez                                         # the rear bottom corner
        if x + r[0] < edge and z + r[1] < top:
            f = max(k*(top - z - r[1]) - c*(vz - w*r[0]), 0.0)
            force[1] += f
            torque -= f*r[0]
        return np.array([vx, vz, w, force[0]/m, force[1]/m - g, torque/inertia])

    y, t, out = np.array([edge, top + half_h - m*g/k, 0.0, speed, 0.0, 0.0]), 0.0, []
    for target in times:
        while t < target - 1e-15:
            h = min(dt, target - t)
            k1 = rhs(y)
            k2 = rhs(y + 0.5*h*k1)
            k3 = rhs(y + 0.5*h*k2)
            k4 = rhs(y + h*k3)
            y, t = y + h/6*(k1 + 2*k2 + 2*k3 + k4), t + h
        out.append(float(np.degrees(y[2])))
    return out


def rigid_fit_tilt(reference, current):
    """The rotation (deg) about y, nose down positive, of the best rigid fit (Kabsch) of current to reference (n, 3)."""
    a, b = reference - reference.mean(axis=0), current - current.mean(axis=0)
    u, _, vt = np.linalg.svd(a.T @ b)
    rot = vt.T @ np.diag([1.0, 1.0, np.sign(np.linalg.det(vt.T @ u.T))]) @ u.T
    return float(np.degrees(np.arctan2(-rot[2, 0], rot[0, 0])))


def tipping(case, cell):
    """D17: TIP_CASES[case] on D16's table (0.2 x 0.1 x 0.05 m at cell size cell, its bottom held), frictionless,
    gravity ramped in over 5 axial transits of the block, from x = 0.05 m. Measured: the tilt at TIP's times after the
    block's centre of mass passes the edge (1 ms outputs, interpolated), against rigid_tilt; gate
    |theta - theta_rigid| <= max(0.1 theta_rigid, 0.5 deg) at every time."""
    import warnings
    p, e, rho, g = TIP_CASES[case], TIP["e"], TIP["rho"], TIP["g"]
    length, width, height = p["size"]
    table = box_mesh(0.2, 0.1, 0.05, *(int(round(s/cell)) for s in (0.2, 0.1, 0.05)))
    block = box_mesh(length, width, height, *p["cells"])
    mesh, (_, ob) = join((table, (0, 0, 0), "t"), (block, (0.05, 0.05 - width/2, TIP["top"] + 1e-5), "b"))
    x = mesh.nodes
    held = {(int(k), c): 0.0 for k in np.flatnonzero(np.isclose(x[:, 2], 0.0)) for c in range(3)}
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[ob:, 0] = p["speed"]
    ramp = 5*max(length, height)/np.sqrt(e/rho)
    gravity = lambda points, t: np.array([0.0, 0.0, -rho*g*min(t/ramp, 1.0)])     # N/m^3
    end = (TIP["edge"] - (0.05 + length/2))/p["speed"] + 0.16
    start = _time.perf_counter()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=e, poisson_ratio=TIP["nu"], mass_density=rho,
                                          time=np.arange(0.0, end + 5e-4, 1e-3), initial_velocity=v0,
                                          prescribed_displacement=held, body_force_density=gravity,
                                          contact={("b_z0", "t_z1"): ed.SurfacePair3D()})
    seconds = _time.perf_counter() - start
    mass = lumped_mass(mesh, rho)[ob:]
    current = x[ob:][None] + r.displacement[:, ob:]
    com = (mass[None, :, None]*current).sum(axis=1)/mass.sum()
    k = int(np.flatnonzero(com[:, 0] >= TIP["edge"])[0])
    crossing = float(np.interp(TIP["edge"], com[k - 1:k + 1, 0], r.time[k - 1:k + 1]))
    angles = np.array([rigid_fit_tilt(x[ob:], c) for c in current])
    theta = [float(np.interp(crossing + dt, r.time, angles)) for dt in TIP["times"]]
    rigid = rigid_tilt(length, height, p["speed"], TIP["times"])
    within = [abs(a - b) <= max(0.1*b, 0.5) for a, b in zip(theta, rigid)]
    return dict(case=case, cell=cell, steps=r.step_count, seconds=seconds, crossing=crossing, theta=theta,
                theta_rigid=rigid, within=within, gate=all(within),
                energy=float(np.max(np.abs(r.energy_balance_error))/np.max(np.abs(r.external_work))),
                warnings=[(w.category.__name__, str(w.message)[:160]) for w in caught])


# -- V1: two offset cubes, the family that sets the energy balance level (review of 2026-12-23) -----------------

def offset_cubes(cells_a, cells_b, outputs=61):
    """Two free 50 mm cubes (E = 1e7, nu = 0.3, rho = 1000), frictionless, 0.01 mm apart, the second shifted by
    25.1 mm in y and 24.9 mm in z (overlap 24.9 x 25.1 mm), the first at +1 m/s toward the second at rest, to three
    axial transits after first touch. Returns the result and the warnings."""
    import warnings
    e, nu, rho, s, gap = 1e7, 0.3, 1000.0, 0.05, 1e-5
    c = np.sqrt(e*(1 - nu)/((1 + nu)*(1 - 2*nu))/rho)
    a, b = box_mesh(s, s, s, cells_a, cells_a, cells_a), box_mesh(s, s, s, cells_b, cells_b, cells_b)
    mesh, (_, ob) = join((a, (0, 0, 0), "a"), (b, (s + gap, 0.0251, 0.0249), "b"))
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[:ob, 0] = 1.0
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=e, poisson_ratio=nu, mass_density=rho,
                                          time=np.linspace(0.0, gap + 3*s/c, outputs), initial_velocity=v0,
                                          contact={("a_x1", "b_x0"): ed.SurfacePair3D()})
    return r, list(caught)


# -- V2: two beams crossing between their nodes (review of 2026-12-23) -------------------------------------------

def crossing_beams(speed=1.0, outputs=31, end=0.03):
    """Two beams 100 x 10 x 10 mm in 20 mm cells crossing at right angles, the upper one 0.1 mm above the lower and
    falling at speed; pair (lower z1, upper z0). No node of either lies over the other's top or bottom face, so
    node-to-face contact sees nothing and the upper beam passes through. Returns the result and the warnings."""
    import warnings
    lower = box_mesh(0.1, 0.01, 0.01, 5, 1, 1)
    upper = box_mesh(0.01, 0.1, 0.01, 1, 5, 1)
    mesh, (_, ob) = join((lower, (0, 0.045, 0), "l"), (upper, (0.045, 0, 0.01 + 1e-4), "u"))
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[ob:, 2] = -speed
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=1e7, poisson_ratio=0.3, mass_density=1000.0,
                                          time=np.linspace(0.0, end, outputs), initial_velocity=v0,
                                          contact={("l_z1", "u_z0"): ed.SurfacePair3D()})
    return r, list(caught)


# -- D4: the contact patch test with unlike meshes ----------------------------------------------------------------

PATCH = dict(e=1e6, nu=0.3, rho=1000.0, p=1e-2)     # p/E = 1e-8: nonlinear and nominal-Cauchy terms below 1e-8


def stacked_blocks(lower, upper, graded=False):
    """Two blocks 1 x 1 x 0.5 stacked and touching, lower x lower x 2 and upper x upper x 2 cells. With
    graded=True the lateral node lines are squeezed toward x = 0 and y = 0 (x -> x^1.5): matching graded meshes."""
    lo = box_mesh(1.0, 1.0, 0.5, lower, lower, 2)
    up = box_mesh(1.0, 1.0, 0.5, upper, upper, 2)
    if graded:
        for m in (lo, up):
            m.nodes[:, 0] = m.nodes[:, 0]**1.5
            m.nodes[:, 1] = m.nodes[:, 1]**1.5
    return join((lo, (0, 0, 0), "lo"), (up, (0, 0, 0.5), "up"))


def patch(lower, upper, graded=False, transits=60.0):
    """D4: uniform pressure p on the top, the bottom on rollers (z held), one bottom corner held in x and y and its
    neighbour along x held in y. Same material in both blocks, frictionless: the exact state is uniaxial,
    P_zz = -p everywhere (p/E = 1e-8, so first Piola and Cauchy agree to 1e-8). The run starts from that exact
    state, the upper block pressed into the lower by the penalty penetration p/(kappa omega_0^2 (m/A)_min) that
    carries p on matching meshes, under the full load and at rest, with mass damping 0.5 omega_1 (the lowest
    axial mode): on matching meshes it is a discrete equilibrium and stays at rest; on unlike meshes the run
    relaxes to its own. Measured at the end: the largest |P_zz/(-p) - 1| over the elements of both blocks, and the
    RMS and largest |pair force| / tributary area / p - 1 over the interface nodes of both tags."""
    q = PATCH
    mesh, (o_lo, o_up) = stacked_blocks(lower, upper, graded)
    x = mesh.nodes
    cd = np.sqrt(q["e"]*(1 - q["nu"])/((1 + q["nu"])*(1 - 2*q["nu"]))/q["rho"])
    transit = 1.0/cd
    end = transits*transit
    eps = q["p"]/q["e"]
    from galerkin import _pair_contact as pcm
    body0 = ed._Body(mesh, q["e"], q["nu"], q["rho"], None)
    omega0_sq = (2.0/body0.stable_step(np.zeros((mesh.num_nodes, 3))))**2
    ratio = min(float(np.min(body0.mass[t.nodes]/pcm.tributary_areas(t, x)[t.nodes]))
                for t in (pcm._Tag(mesh.tagged_faces[name], mesh.num_nodes) for name in ("lo_z1", "up_z0")))
    depth = q["p"]/(omega0_sq*ratio)
    u0 = np.stack([q["nu"]*eps*x[:, 0], q["nu"]*eps*x[:, 1], -eps*x[:, 2]], axis=1)
    u0[o_up:, 2] -= depth
    bottom = np.flatnonzero(np.isclose(x[:, 2], 0.0))
    pd = {(int(k), 2): 0.0 for k in bottom}
    corner = int(bottom[np.argmin(x[bottom, 0] + x[bottom, 1])])
    pd[(corner, 0)] = 0.0
    pd[(corner, 1)] = 0.0
    along = bottom[np.isclose(x[bottom, 1], 0.0) & (x[bottom, 0] > 0)]
    pd[(int(along[np.argmax(x[along, 0])]), 1)] = 0.0
    traction = {"up_z1": lambda pts, t: np.tile([0.0, 0.0, -q["p"]], (len(pts), 1))}
    omega1 = np.pi/2*cd/1.0                      # lowest axial mode of the 1 m column, fixed-free
    start = _time.perf_counter()
    r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=q["e"], poisson_ratio=q["nu"], mass_density=q["rho"],
                                      time=np.linspace(0.0, end, 7), prescribed_displacement=pd, traction=traction,
                                      initial_displacement=u0, mass_proportional_damping_coefficient=0.5*omega1,
                                      contact={("lo_z1", "up_z0"): ed.SurfacePair3D()})
    seconds = _time.perf_counter() - start
    body = ed._Body(mesh, q["e"], q["nu"], q["rho"], None)
    u = r.displacement[-1]
    f = body.deformation(u, slice(None))
    from galerkin.hyperelasticity3d import neo_hookean_stress
    p_stress = neo_hookean_stress(f, body.shear, body.lame)[1]
    stress_err = float(np.max(np.abs(p_stress[:, 2, 2]/(-q["p"]) - 1)))
    errs = []
    for tag in ("lo_z1", "up_z0"):
        t = pcm._Tag(mesh.tagged_faces[tag], mesh.num_nodes)
        area = pcm.tributary_areas(t, x)
        nodes = t.nodes
        trac = np.linalg.norm(r.contact_force[-1][nodes], axis=1)/area[nodes]
        errs.append(trac/q["p"] - 1)
    errs = np.concatenate(errs)
    return dict(lower=lower, upper=upper, graded=graded, steps=r.step_count, seconds=seconds,
                stress=stress_err, traction_rms=float(np.sqrt(np.mean(errs**2))), traction_max=float(np.max(np.abs(errs))),
                kinetic_end=float(r.kinetic_energy[-1]), energy=float(np.max(np.abs(r.energy_balance_error))))


# -- D6: friction between deformable blocks -----------------------------------------------------------------------

BLOCKS = dict(e=1e8, nu=0.3, rho=1000.0, g=100.0, mu=0.3, v0=1.0)


def friction_blocks(cells=(8, 4), outputs=401):
    """D6: an upper block 0.1 x 0.1 x 0.05 (cells[1] cells across) sliding at v0 along x on a lower block
    0.4 x 0.2 x 0.1 (cells[0] across), which rests on a frictionless rigid plane z = 0; both are pressed down by a
    body force rho g (g = 100 m/s^2), mu = 0.3 between the blocks. Rigid-body answer: the relative velocity falls
    at mu N/m_r (N = m_1 g, m_r = m_1 m_2/(m_1 + m_2)) until it sticks at v0 m_r/(mu N); D_f = m_r v0^2 / 2.
    Measured: D_f at the end, the mean deceleration of the mass-weighted relative velocity while it falls from
    0.9 v0 to 0.1 v0 (a least-squares slope), the energy, and the horizontal momentum."""
    q = BLOCKS
    lo = box_mesh(0.4, 0.2, 0.1, cells[0], cells[0]//2, max(1, cells[0]//4))
    up = box_mesh(0.1, 0.1, 0.05, cells[1], cells[1], max(1, cells[1]//2))
    mesh, (o_lo, o_up) = join((lo, (0, 0, 1e-9), "lo"), (up, (0.05, 0.05, 0.1 + 1e-9), "up"))
    n_lo = lo.num_nodes
    mass = lumped_mass(mesh, q["rho"])
    m2, m1 = mass[:n_lo].sum(), mass[n_lo:].sum()
    m_r = m1*m2/(m1 + m2)
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[n_lo:, 0] = q["v0"]
    t_stick = q["v0"]*m_r/(q["mu"]*m1*q["g"])
    end = 1.6*t_stick
    start = _time.perf_counter()
    r = ed.solve_explicit_dynamics_3d(
        mesh, youngs_modulus=q["e"], poisson_ratio=q["nu"], mass_density=q["rho"],
        time=np.linspace(0.0, end, outputs), initial_velocity=v0,
        body_force_density=np.array([0.0, 0.0, -q["rho"]*q["g"]]),
        contact={"lo_z0": ed.RigidPlane3D([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
                 ("lo_z1", "up_z0"): ed.SurfacePair3D(friction_coefficient=q["mu"])})
    seconds = _time.perf_counter() - start
    vx = r.velocity[:, :, 0]
    v_rel = (vx[:, n_lo:] @ mass[n_lo:])/m1 - (vx[:, :n_lo] @ mass[:n_lo])/m2
    window = (v_rel <= 0.9*q["v0"]) & (v_rel >= 0.1*q["v0"]) & (r.time < t_stick*1.2)
    slope = float(np.polyfit(r.time[window], v_rel[window], 1)[0])
    decel_theory = q["mu"]*m1*q["g"]/m_r
    d_f = float(r.frictional_dissipated_energy[-1])
    k0 = 0.5*m1*q["v0"]**2
    # the work of gravity enters the external work; the energy error is against K0
    return dict(cells=list(cells), steps=r.step_count, rollbacks=r.rollback_count, seconds=seconds,
                t_stick=t_stick, dissipation_rel=d_f/(0.5*m_r*q["v0"]**2) - 1,
                deceleration_rel=-slope/decel_theory - 1, window_points=int(window.sum()),
                energy=float(np.max(np.abs(r.energy_balance_error))/k0),
                horizontal_momentum=float(np.max(np.abs(r.linear_momentum[:, 0] - r.linear_momentum[0, 0]))
                                          /(m1*q["v0"])),
                v_rel_end=float(v_rel[-1]/q["v0"]))


# -- D7: the stable step with the pair springs --------------------------------------------------------------------

def step_check_bars(cells=40, at_transits=1.0):
    """D7 on the D1 bars mid-contact (t = gap/V + at_transits L/c): Delta t_true = 2/sqrt(lambda_max(M^-1 K)) of the
    finite-difference tangent of the elastic force plus the formed pairs' springs (k b b^T in each direction), against
    the estimate 2/sqrt((2/Delta t_el)^2 + omega_c^2) (omega_c the Gershgorin bound) and the step the run used under
    the default cap. The frozen map of velocity Verlet at 0.99 and 1.01 Delta t_true, 2000 steps from a random
    start: bounded below, growing above."""
    from galerkin import _pair_contact as pcm
    p = BARS
    L, w, V = p["L"], p["w"], p["V"]
    a = box_mesh(L, w, w, cells, 1, 1)
    b = box_mesh(L, w, w, cells, 2, 2)
    mesh, _ = join((a, (0, 0, 0), "a"), (b, (L + p["gap"], 0, 0), "b"))
    n_a = a.num_nodes
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[:n_a, 0] = V
    stop = p["gap"]/V + at_transits*L/C
    keep = {}
    orig = pcm.PairContact.step

    def spy(self, u0, u1, state, *more):
        out = orig(self, u0, u1, state, *more)
        keep["pairs"], keep["state"] = self, out[0]
        return out

    pcm.PairContact.step = spy
    try:
        r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=E, poisson_ratio=0.0, mass_density=RHO,
                                          time=[0.0, stop], initial_velocity=v0,
                                          contact={("a_x1", "b_x0"): ed.SurfacePair3D()})
    finally:
        pcm.PairContact.step = orig
    pairs, state = keep["pairs"], keep["state"]
    u = r.displacement[-1]
    body = ed._Body(mesh, E, 0.0, RHO, None)
    n = mesh.num_nodes
    base = u.ravel()
    h = 1e-7*max(float(np.max(np.abs(base))), 1e-9)
    columns = []
    for k in range(3*n):
        du = np.zeros(3*n)
        du[k] = h
        plus = body.internal((base + du).reshape(-1, 3))[0].ravel()
        minus = body.internal((base - du).reshape(-1, 3))[0].ravel()
        columns.append((plus - minus)/(2*h))
    K = np.array(columns).T
    K = 0.5*(K + K.T)
    formed = np.flatnonzero(state["status"] == pcm.PAIRED)
    for s in formed:
        idx = np.concatenate([[pairs.node[s]], state["masters"][s]])
        bb = np.concatenate([[1.0], -state["phi"][s]])
        block = pairs.k[s]*np.outer(bb, bb)
        for d in range(3):
            K[np.ix_(3*idx + d, 3*idx + d)] += block
    m = np.repeat(body.mass, 3)
    A = K/np.sqrt(np.outer(m, m))
    lam = float(np.linalg.eigvalsh(A)[-1])
    dt_true = 2/np.sqrt(lam)
    omega_sq = pairs.frequency_sq(state["status"] == pcm.PAIRED, state["masters"], state["phi"])
    dt_el = body.stable_step(u)
    estimate = 2/np.sqrt((2/dt_el)**2 + omega_sq)
    used = float(r.time_step[-1])
    growth = {}
    rng = np.random.default_rng(7)
    for ratio in (0.99, 1.01):
        dt = ratio*dt_true
        x = rng.standard_normal(len(m))
        v = np.zeros(len(m))
        acc = -A @ x
        start = np.linalg.norm(x)
        peak = start
        with np.errstate(over="ignore", invalid="ignore"):
            for _ in range(2000):
                v = v + 0.5*dt*acc
                x = x + dt*v
                acc = -A @ x
                v = v + 0.5*dt*acc
                peak = max(peak, float(np.linalg.norm(x)))
        growth[ratio] = peak/start
    return dict(cells=cells, formed=int(formed.size), estimate_over_true=float(estimate/dt_true),
                used_over_true=used/dt_true, growth_099=growth[0.99], growth_101=growth[1.01])


# -- D7-t: a thin body ---------------------------------------------------------------------------------------------

def thin_plate(speed=2.0, kappa=1.0, end_factor=3.0):
    """D7-t: a plate 0.2 x 0.2 x 0.02, one element thick (4 x 4 x 1 cells), held at its four side faces, and a soft
    block 0.06^3 (2 x 2 x 2) 1 mm above its centre falling at speed. Both plate faces are paired with the block's
    bottom: ("blk_z0", "pl_z1") the near side and ("blk_z0", "pl_z0") the far side. Measured: whether any node of the
    block ends below the plate's top (crossed), whether a pair ever formed with the far face, and whether the run
    stopped by name (ExplicitDynamicsError). Returns the error text when it stops."""
    from galerkin import _pair_contact as pcm
    plate = box_mesh(0.2, 0.2, 0.02, 4, 4, 1)
    block = box_mesh(0.06, 0.06, 0.06, 2, 2, 2)
    mesh, (o_pl, o_blk) = join((plate, (0, 0, 0), "pl"), (block, (0.07, 0.07, 0.021), "blk"))
    n_pl = plate.num_nodes
    x = mesh.nodes
    pd = {}
    for k in range(n_pl):
        if x[k, 0] in (0.0, 0.2) or x[k, 1] in (0.0, 0.2):
            for comp in range(3):
                pd[(k, comp)] = 0.0
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[n_pl:, 2] = -speed
    far_pairs = [0]
    orig = pcm.PairContact.step

    def spy(self, u0, u1, state, *more):
        out = orig(self, u0, u1, state, *more)
        for i, (slave, master) in enumerate(self.passes):
            if "pl_z0" in (slave, master):
                far_pairs[0] += int(np.sum(out[0]["status"][self.slices[i]] == pcm.PAIRED))
        return out

    e, rho = 1e7, 1000.0
    end = 1e-3/speed + end_factor*0.06/np.sqrt(e/rho)
    pcm.PairContact.step = spy
    stopped = None
    r = None
    try:
        r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=e, poisson_ratio=0.3, mass_density=rho,
                                          time=np.linspace(0.0, end, 21), initial_velocity=v0,
                                          prescribed_displacement=pd, contact_penalty_factor=kappa,
                                          contact={("blk_z0", "pl_z1"): ed.SurfacePair3D(),
                                                   ("blk_z0", "pl_z0"): ed.SurfacePair3D()})
    except ed.ExplicitDynamicsError as exc:
        stopped = str(exc)
        r = exc.result
    finally:
        pcm.PairContact.step = orig
    z = (x + r.displacement)[:, n_pl:, 2]
    top = (x + r.displacement)[:, :n_pl, 2].max(axis=1)
    crossed = bool(np.any(z < (x + r.displacement)[:, :n_pl, 2].min(axis=1)[:, None] - 1e-12))
    return dict(speed=speed, kappa=kappa, far_pairs=far_pairs[0], crossed=crossed, stopped=stopped,
                touched=bool(np.nanmin(r.minimum_gap) < 0), bounced=bool(r.velocity[-1, n_pl:, 2].mean() > 0)
                if stopped is None else None, top_drop=float(top[0] - top.min()))


# -- D9-c: a hard static press --------------------------------------------------------------------------------------

def press(lower=4, upper=3, strain=0.05, transits=60.0):
    """D9-c: the stacked blocks of D4 (unlike meshes) pressed by a pressure p = 0.05 E ramped over 10 axial transit
    times and held, with mass damping 0.5 omega_1, the bottom on rollers. Measured: the number of pairs dropped
    while still penetrating (a node that was paired at the step before, inside at this step, and no longer paired),
    and, at the end, the total contact force on the upper block against p A (A = 1)."""
    from galerkin import _pair_contact as pcm
    q = PATCH
    p = strain*q["e"]
    mesh, (o_lo, o_up) = stacked_blocks(lower, upper)
    x = mesh.nodes
    cd = np.sqrt(q["e"]*(1 - q["nu"])/((1 + q["nu"])*(1 - 2*q["nu"]))/q["rho"])
    transit = 1.0/cd
    bottom = np.flatnonzero(np.isclose(x[:, 2], 0.0))
    pd = {(int(k), 2): 0.0 for k in bottom}
    corner = int(bottom[np.argmin(x[bottom, 0] + x[bottom, 1])])
    pd[(corner, 0)] = 0.0
    pd[(corner, 1)] = 0.0
    along = bottom[np.isclose(x[bottom, 1], 0.0) & (x[bottom, 0] > 0)]
    pd[(int(along[np.argmax(x[along, 0])]), 1)] = 0.0
    ramp = 10*transit
    traction = {"up_z1": lambda pts, t: np.tile([0.0, 0.0, -p*min(t/ramp, 1.0)], (len(pts), 1))}
    dropped = [0]
    orig = pcm.PairContact.step

    def spy(self, u0, u1, state, *more):
        out = orig(self, u0, u1, state, *more)
        new = out[0]
        lost = (state["status"] == pcm.PAIRED) & (new["status"] != pcm.PAIRED) & (new["gap"] < 0)
        dropped[0] += int(lost.sum())
        return out

    pcm.PairContact.step = spy
    start = _time.perf_counter()
    try:
        r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=q["e"], poisson_ratio=q["nu"], mass_density=q["rho"],
                                          time=np.linspace(0.0, transits*transit, 7), prescribed_displacement=pd,
                                          traction=traction, mass_proportional_damping_coefficient=0.5*np.pi/2*cd,
                                          contact={("lo_z1", "up_z0"): ed.SurfacePair3D()})
    finally:
        pcm.PairContact.step = orig
    seconds = _time.perf_counter() - start
    force = float(r.contact_force[-1, o_up:, 2].sum())
    return dict(lower=lower, upper=upper, strain=strain, steps=r.step_count, seconds=seconds, dropped=dropped[0],
                force_rel=force/p - 1, min_gap=float(r.minimum_gap[-1]),
                kinetic_over_work=float(r.kinetic_energy[-1]/max(r.external_work[-1], 1e-300)))


# -- D2: Hertz impact of two elastic spheres -------------------------------------------------------------------------

HERTZ = dict(R=1.0, e=1.0, nu=0.3, rho=1.0, speed=1e-3)


def hertz_theory():
    """Equal spheres R, approach speed V (relative): t_c = 2.868 (m^2/(R* E*^2 V))^(1/5) and
    P_max = 1.283 (E*^2 R* m^3 V^6)^(1/5), m = m_1 m_2/(m_1 + m_2), 1/R* = 2/R, 1/E* = 2 (1 - nu^2)/E; the
    constants 2.943 (15/16)^(2/5) and (4/3)(15/16)^(3/5) from the gamma function (registration)."""
    q = HERTZ
    m1 = 4/3*np.pi*q["R"]**3*q["rho"]
    m = m1/2
    r_star = q["R"]/2
    e_star = q["e"]/(2*(1 - q["nu"]**2))
    v = q["speed"]*np.sqrt(q["e"]/q["rho"])
    t_c = 2.868*(m*m/(r_star*e_star**2*v))**0.2
    p_max = 1.283*(e_star**2*r_star*m**3*v**6)**0.2
    a_star = 0.987*(m*v*v*r_star**2/e_star)**0.2
    return dict(t_c=t_c, p_max=p_max, a_star=a_star, v=v, m=m)


def quarter_ball(n, first):
    """A quarter ball x, y >= 0 of radius 1 about the origin, graded toward its bottom pole (0, 0, -1).

    An n x n x 2n box [0, 1]^2 x [-1, 1] graded by powers that fade where they are not needed: laterally toward the
    axis by (x, y) -> (x, y) rho^(q_l - 1), rho = max(x, y), with q_l falling from power at the bottom to 1 at the
    top; in z toward -1 by zeta -> zeta^q_z, with q_z falling from power on the axis to 1 at rho = 1. So the cells
    shrink near the pole only, and no thin layer reaches the edges of the cube-to-ball map. The power sets the
    first lateral cell at the pole to first. Then x' = x sqrt(1 - y^2/2 - z^2/2 + y^2 z^2/3) (and cyclically)."""
    mesh = box_mesh(1.0, 1.0, 2.0, n, n, 2*n)
    s = mesh.nodes.copy()
    power = np.log(first)/np.log(1.0/n)
    zeta = s[:, 2]/2.0                                    # 0 at the bottom, 1 at the top
    rho = np.maximum(s[:, 0], s[:, 1])                    # 0 on the axis, 1 on the outer faces
    q_l = 1.0 + (power - 1.0)*(1.0 - zeta)**2
    q_z = 1.0 + (power - 1.0)*(1.0 - rho)**2
    scale = np.where(rho > 0, rho**(q_l - 1.0), 0.0)
    x, y = s[:, 0]*scale, s[:, 1]*scale
    z = -1.0 + 2.0*zeta**q_z
    mesh.nodes[:, 0] = x*np.sqrt(1 - y*y/2 - z*z/2 + y*y*z*z/3)
    mesh.nodes[:, 1] = y*np.sqrt(1 - z*z/2 - x*x/2 + z*z*x*x/3)
    mesh.nodes[:, 2] = z*np.sqrt(1 - x*x/2 - y*y/2 + x*x*y*y/3)
    return mesh


def _profile(h, uniform_to, total, growth=1.2):
    """Node positions from 0 to total: spacing h up to uniform_to, then growing by `growth` per cell (a last cell
    under half the one before is merged)."""
    pts = [0.0]
    while pts[-1] < uniform_to - 1e-12:
        pts.append(min(pts[-1] + h, uniform_to))
    step = h
    while pts[-1] < total - 1e-12:
        step *= growth
        pts.append(min(pts[-1] + step, total))
    if len(pts) > 3 and total - pts[-2] < 0.5*(pts[-2] - pts[-3]):
        pts.pop(-2)
    return np.array(pts)


def quarter_ball_patch(he, uniform=2.5):
    """D2b (registered 2026-12-23, post hoc): a quarter ball of radius 1 as quarter_ball, with the cells near its
    bottom pole uniform out to `uniform` a* in radius and depth (cell he there) and growing by 1.2 per cell beyond.
    The cube-to-ball map shrinks lateral spacing at the pole by about 1/sqrt(2), which the lateral profile undoes."""
    a = hertz_theory()["a_star"]
    lat = _profile(he*np.sqrt(2.0), uniform*a*np.sqrt(2.0), 1.0)
    dep = _profile(he, uniform*a, 2.0)
    nl, nd = len(lat) - 1, len(dep) - 1
    mesh = box_mesh(1.0, 1.0, 2.0, nl, nl, nd)
    s = mesh.nodes
    ix = np.rint(s[:, 0]*nl).astype(int)
    iy = np.rint(s[:, 1]*nl).astype(int)
    iz = np.rint(s[:, 2]/2.0*nd).astype(int)
    x, y, z = lat[ix], lat[iy], -1.0 + dep[iz]
    mesh.nodes[:, 0] = x*np.sqrt(1 - y*y/2 - z*z/2 + y*y*z*z/3)
    mesh.nodes[:, 1] = y*np.sqrt(1 - z*z/2 - x*x/2 + z*z*x*x/3)
    mesh.nodes[:, 2] = z*np.sqrt(1 - x*x/2 - y*y/2 + x*x*y*y/3)
    return mesh


def hertz(n, a_over_h, outputs=401, patch=None):
    """D2: two equal quarter balls approaching along z at relative speed V, the lower one's top pole against the
    upper one's bottom pole, 1e-4 R apart; symmetry planes x = 0 and y = 0 held. Mesh: quarter_ball graded so that
    the first cell at the pole is a*/a_over_h. Measured: the contact time (first to last output with a positive
    contact force) and 4 x the quarter model's peak force, against Hertz."""
    q = HERTZ
    th = hertz_theory()
    target = th["a_star"]/a_over_h
    if patch is None:
        # the map compresses the cells at the pole: set the grading so that the first lateral spacing there is target
        first = target
        for _ in range(4):
            trial = quarter_ball(n, first)
            bottom = trial.nodes[np.unique(trial.tagged_faces["z0"].ravel())]      # the surface around the pole
            spacing = np.sort(np.linalg.norm(bottom - [0.0, 0.0, -1.0], axis=1))[1]
            first *= target/spacing
        upper = quarter_ball(n, first)
        lower = quarter_ball(n, first)
    else:
        # D2b: the patch mesh, uniform at the cell target out to 2.5 a*
        upper, lower = quarter_ball_patch(target), quarter_ball_patch(target)
        spacing = target
    lower.nodes[:, 2] *= -1.0                           # its graded pole on top
    lower_faces = {k: v[:, ::-1] for k, v in lower.tagged_faces.items()}     # keep outward winding
    lower.tagged_faces.clear()
    lower.tagged_faces.update(lower_faces)
    gap = 1e-4*q["R"]
    mesh, (o_lo, o_up) = join((lower, (0, 0, -q["R"]), "lo"), (upper, (0, 0, q["R"] + gap), "up"))
    surface = {}
    for prefix, base in (("lo", o_lo), ("up", o_up)):
        surface[prefix] = np.concatenate([mesh.tagged_faces.pop(f"{prefix}_{k}") for k in ("x1", "y1", "z0", "z1")])
        mesh.tagged_faces[f"{prefix}_surface"] = surface[prefix]
    mesh = Mesh3D(mesh.nodes, mesh.tets, tagged_faces=mesh.tagged_faces)
    x = mesh.nodes
    pd = {}
    for k in np.flatnonzero(np.isclose(x[:, 0], 0.0)):
        pd[(int(k), 0)] = 0.0
    for k in np.flatnonzero(np.isclose(x[:, 1], 0.0)):
        pd[(int(k), 1)] = 0.0
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[o_up:, 2] = -th["v"]/2
    v0[:o_up, 2] = th["v"]/2
    end = (gap/th["v"]) + 1.3*th["t_c"]
    start = _time.perf_counter()
    r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=q["e"], poisson_ratio=q["nu"], mass_density=q["rho"],
                                      time=np.linspace(0.0, end, outputs), initial_velocity=v0,
                                      prescribed_displacement=pd,
                                      contact={("lo_surface", "up_surface"): ed.SurfacePair3D()})
    seconds = _time.perf_counter() - start
    force = r.contact_force[:, o_up:, 2].sum(axis=1)          # upward on the upper ball
    on = np.flatnonzero(force > 0)
    contact_time = float(r.time[on[-1]] - r.time[on[0]]) if on.size else 0.0
    return dict(n=n, a_over_h=a_over_h, first_spacing=float(spacing), tets=mesh.num_tets, steps=r.step_count,
                rollbacks=r.rollback_count,
                seconds=seconds, contact_time_rel=contact_time/th["t_c"] - 1,
                peak_rel=4*float(force.max())/th["p_max"] - 1,
                energy=float(np.max(np.abs(r.energy_balance_error))/(0.5*th["m"]*th["v"]**2/4)),
                restitution=float((r.velocity[-1, o_up:, 2].mean() - r.velocity[-1, :o_up, 2].mean())/th["v"]))
