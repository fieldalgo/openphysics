# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases of the transient 3D acoustics criteria (galerkin.acoustics3d.solve_acoustic_transient_3d).

Independent references written here: d'Alembert's plane wave in a duct (C1, C2), the cosine-mode series of a
rigid box from Gauss-Legendre projections of a separable Gaussian (C3), the energy identities of the scheme
(C4) and the frequency-domain solver (C5). docs/packages/galerkin/acoustics3d.md gives the criteria and the
judgement values. ``python tests/galerkin/acoustics_transient_cases.py out.json`` runs the judgement ladders.
"""
import json
import sys
import time as _time

import numpy as np

from galerkin import QuadraticMesh3D
from galerkin.acoustics3d import solve_acoustic_pressure_3d, solve_acoustic_transient_3d
from galerkin.mesh3d import box_mesh

RHO, C = 1.2, 343.0
DUCT_LENGTH, DUCT_SIDE = 0.5, 0.025
PULSE, V0 = 5e-4, 1e-3                 # sin^2 drive of duration tau = 0.5 ms and peak 1 mm/s


def drive(t, power=2):
    """The registered drive V0 sin^2(pi t/tau) on [0, tau]; power = 4 is the post hoc smoother pulse."""
    return V0*np.sin(np.pi*t/PULSE)**power if 0.0 <= t <= PULSE else 0.0


def duct_mesh(n, order):
    """box_mesh of the duct, n cells along x and n/20 across each side (at least one)."""
    across = max(1, n//20)
    mesh = box_mesh(DUCT_LENGTH, DUCT_SIDE, DUCT_SIDE, n, across, across)
    return QuadraticMesh3D.from_mesh(mesh) if order == 2 else mesh


def dalembert(x, t, power=2):
    """p(x, t) = -rho c v_n(t - x/c): the plane wave of the drive on x = 0 (outward normal -x)."""
    arg = np.asarray(t)[:, None] - np.asarray(x)[None, :]/C
    return np.where((arg >= 0) & (arg <= PULSE), -RHO*C*V0*np.sin(np.pi*arg/PULSE)**power, 0.0)


def steps(end, dt):
    count = int(round(end/dt))
    return np.arange(count + 1)*(end/count)


def duct_run(n, order, cfl, end=2e-3, power=2):
    mesh = duct_mesh(n, order)
    dt = cfl*(DUCT_LENGTH/n)/C
    t = steps(end, dt)
    result = solve_acoustic_transient_3d(mesh, mass_density=RHO, speed_of_sound=C, time=t,
                                         outward_normal_velocity={'x0': lambda t: drive(t, power)},
                                         specific_acoustic_impedance={'x1': RHO*C})
    return mesh, result


def c1_error(n, order, cfl, power=2):
    mesh, result = duct_run(n, order, cfl, power=power)
    exact = dalembert(mesh.nodes[:, 0], result.time, power)
    return float(np.max(np.abs(result.acoustic_pressure - exact))/np.max(np.abs(exact)))


def c2_residue(n=80):
    """max |p| at 3.5 ms over rho c V0, after the pulse has left through the absorbing end."""
    mesh, result = duct_run(n, 2, 0.25, end=3.5e-3)
    return float(np.max(np.abs(result.acoustic_pressure[-1]))/(RHO*C*V0))


# -- C3: rigid box, cosine-mode series --------------------------------------------------------------------------

BOX = (0.3, 0.2, 0.1)
X0, SIGMA = (0.12, 0.09, 0.05), 0.03


def gaussian(points):
    return np.exp(-np.sum((points - np.asarray(X0))**2, axis=1)/SIGMA**2)


def modal_coefficients(length, centre, cutoff=1e-14, quadrature=400):
    """A_m = int_0^L g(x) cos(m pi x/L) dx / int_0^L cos^2, g(x) = exp(-(x - centre)^2/sigma^2), by
    Gauss-Legendre, kept while |A_m| >= cutoff max |A|."""
    x, w = np.polynomial.legendre.leggauss(quadrature)
    x, w = (x + 1)*length/2, w*length/2
    g = np.exp(-(x - centre)**2/SIGMA**2)
    out = []
    for m in range(400):
        a = np.sum(w*g*np.cos(m*np.pi*x/length))/(length if m == 0 else length/2)
        out.append(a)
    out = np.array(out)
    keep = np.flatnonzero(np.abs(out) >= cutoff*np.max(np.abs(out)))
    return out[:keep[-1] + 1]


MODE_CUTOFF = 1e-9      # modes with |A_m A_n A_l| below this of the largest are left out


def _modes():
    """The kept modes (indices, amplitudes, angular frequencies) and the sum of the |amplitudes| left out,
    a bound on the reference's truncation error at any point and time (the field peaks at 1 Pa)."""
    coef = [modal_coefficients(BOX[d], X0[d]) for d in range(3)]
    amplitude = coef[0][:, None, None]*coef[1][None, :, None]*coef[2][None, None, :]
    keep = np.abs(amplitude) >= MODE_CUTOFF*np.max(np.abs(amplitude))
    index = np.nonzero(keep)
    k = [np.pi*index[d]/BOX[d] for d in range(3)]
    omega = C*np.sqrt(k[0]**2 + k[1]**2 + k[2]**2)
    return index, amplitude[keep], omega, float(np.sum(np.abs(amplitude[~keep])))


def modal_pressure(points, t, modes=None):
    """The exact rigid-box field at the points (P, 3) and time t, summed over the kept modes."""
    (i, j, l), amplitude, omega, _ = _modes() if modes is None else modes
    weight = amplitude*np.cos(omega*t)
    bx = np.cos(points[:, 0, None]*(np.pi*np.arange(i.max() + 1)/BOX[0])[None, :])
    by = np.cos(points[:, 1, None]*(np.pi*np.arange(j.max() + 1)/BOX[1])[None, :])
    bz = np.cos(points[:, 2, None]*(np.pi*np.arange(l.max() + 1)/BOX[2])[None, :])
    out = np.zeros(len(points))
    pair = i*(j.max() + 1) + j
    order = np.argsort(pair, kind='stable')
    bounds = np.flatnonzero(np.diff(pair[order])) + 1
    for group in np.split(order, bounds):
        out += bx[:, i[group[0]]]*by[:, j[group[0]]]*(bz[:, l[group]] @ weight[group])
    return out


def box_mesh_m(m, order=2):
    mesh = box_mesh(*BOX, 3*m, 2*m, m)
    return QuadraticMesh3D.from_mesh(mesh) if order == 2 else mesh


def c3_error(m, times=(5e-4, 1e-3), divide=1):
    mesh = box_mesh_m(m)
    h = BOX[2]/m
    dt = h/(2*C)/divide              # registered: dt = h/(2c); post hoc ladder: divide = 4
    end = max(times)
    count = 2*int(np.ceil(end/(2*dt)))           # even, so that end/2 is a step
    t = np.arange(count + 1)*(end/count)
    nodes = mesh.nodes
    result = solve_acoustic_transient_3d(mesh, mass_density=RHO, speed_of_sound=C, time=t,
                                         initial_acoustic_pressure=gaussian(nodes))
    vertices = np.arange(mesh.linear_mesh.num_nodes)
    modes = _modes()
    errors = []
    for tt in times:
        i = int(np.argmin(np.abs(result.time - tt)))
        if abs(result.time[i] - tt) > 1e-12:
            raise ValueError(f"t = {tt} is not a step of the ladder")
        exact = modal_pressure(nodes[vertices], tt, modes)
        errors.append(float(np.max(np.abs(result.acoustic_pressure[i, vertices] - exact))/np.max(np.abs(exact))))
    return max(errors)


# -- C4: energy -----------------------------------------------------------------------------------------------------

def c4_conservation(m=4, count=1000):
    mesh = box_mesh_m(m)
    dt = (BOX[2]/m)/(2*C)
    result = solve_acoustic_transient_3d(mesh, mass_density=RHO, speed_of_sound=C, time=np.arange(count + 1)*dt,
                                         initial_acoustic_pressure=gaussian(mesh.nodes))
    e = np.asarray(result.acoustic_energy)
    return float(np.max(np.abs(e - e[0]))/e[0])


def c4_balance(n=40):
    """max over the steps after the drive of |E^{n+1} - E^n + dt pbar^T C pbar| / max E."""
    from galerkin._acoustics3d_common import boundary_matrices, space
    mesh, result = duct_run(n, 2, 0.25, end=3e-3)
    linear, quad, _ = space(mesh)
    faces = np.asarray(quad.tagged_faces['x1'])
    c_mat = boundary_matrices(linear, quad, quad.num_nodes, [(faces, 1.0/(RHO*C))])[0].real
    t, p, e = result.time, result.acoustic_pressure, result.acoustic_energy
    dt = t[1] - t[0]
    after = np.flatnonzero(t[:-1] >= PULSE + dt)
    worst = 0.0
    for i in after:
        bar = 0.5*(p[i] + p[i + 1])
        worst = max(worst, abs(e[i + 1] - e[i] + dt*bar @ (c_mat @ bar)))
    return float(worst/np.max(e))


# -- C5: the frequency-domain solver -------------------------------------------------------------------------------

def c5_transfer(dt, record=0.03, frequencies=(500.0, 1000.0, 2000.0, 3000.0), n=40,
                impedance_tags=('x1',), mesh=None, probe_point=(0.25, 0.0, 0.0)):
    """Discrete transfer H_t(omega) = P/V at a probe, against the frequency-domain solve at the trapezoidal
    frequency and at omega. The drive is the registered sin^2 pulse with unit peak."""
    mesh = duct_mesh(n, 2) if mesh is None else mesh
    t = np.arange(int(round(record/dt)) + 1)*dt
    unit = (lambda s: drive(s)/V0)
    z = {tag: RHO*C for tag in impedance_tags}
    result = solve_acoustic_transient_3d(mesh, mass_density=RHO, speed_of_sound=C, time=t,
                                         outward_normal_velocity={'x0': unit}, specific_acoustic_impedance=z)
    probe = int(np.argmin(np.linalg.norm(mesh.nodes - np.asarray(probe_point), axis=1)))
    p = result.acoustic_pressure[:, probe]
    v = np.array([unit(s) for s in t])
    tail = float(np.max(np.abs(result.acoustic_pressure[-1]))/np.max(np.abs(result.acoustic_pressure)))
    rows = []
    for f in frequencies:
        w = 2*np.pi*f
        h = np.sum(p*np.exp(1j*w*t))/np.sum(v*np.exp(1j*w*t))
        w_tilde = (2/dt)*np.tan(w*dt/2)
        solve = lambda freq: solve_acoustic_pressure_3d(mesh, frequency=freq, mass_density=RHO, speed_of_sound=C,
                                                        outward_normal_velocity={'x0': 1.0},
                                                        specific_acoustic_impedance=z).acoustic_pressure[probe]
        at_tilde, at_omega = solve(w_tilde/(2*np.pi)), solve(f)
        rows.append(dict(frequency=f, tilde=float(abs(h - at_tilde)/abs(at_tilde)),
                         omega=float(abs(h - at_omega)/abs(at_omega))))
    return dict(dt=dt, record=record, tail=tail, rows=rows)


WALLS = ('x1', 'y0', 'y1', 'z0', 'z1')   # post hoc C5 setup: Z = rho c on the side walls as well as the end


def step_time(n=80, count=50):
    """Mean wall time of one step of the P2 duct, n = 80, from a run of `count` steps less a run of one."""
    mesh = duct_mesh(n, 2)
    dt = 0.25*(DUCT_LENGTH/n)/C
    def run(k):
        start = _time.perf_counter()
        solve_acoustic_transient_3d(mesh, mass_density=RHO, speed_of_sound=C, time=np.arange(k + 1)*dt,
                                    outward_normal_velocity={'x0': drive}, specific_acoustic_impedance={'x1': RHO*C})
        return _time.perf_counter() - start
    return (run(count) - run(1))/(count - 1)


# -- judgement run ----------------------------------------------------------------------------------------------

def orders(errors):
    e = np.asarray(errors, dtype=float)
    return [float(x) for x in np.log2(e[:-1]/e[1:])]


def run_all(selected=('c1', 'c2', 'c3', 'c4', 'c5', 'c8')):
    out = {}
    def timed(fn, *args):
        start = _time.perf_counter()
        value = fn(*args)
        return value, _time.perf_counter() - start
    if 'c1' in selected:
        p1 = [timed(c1_error, n, 1, 0.5) for n in (40, 80, 160)]
        p2 = [timed(c1_error, n, 2, 0.25) for n in (20, 40, 80)]
        out['c1'] = dict(p1=[e for e, _ in p1], p1_seconds=[s for _, s in p1], p1_orders=orders([e for e, _ in p1]),
                         p2=[e for e, _ in p2], p2_seconds=[s for _, s in p2], p2_orders=orders([e for e, _ in p2]))
        p1 = [c1_error(n, 1, 0.5, 4) for n in (40, 80, 160)]
        p2 = [c1_error(n, 2, 0.25, 4) for n in (20, 40, 80)]
        out['c1_post_hoc_sin4'] = dict(p1=p1, p1_orders=orders(p1), p2=p2, p2_orders=orders(p2))
    if 'c2' in selected:
        value, sec = timed(c2_residue)
        out['c2'] = dict(residue=value, seconds=sec)
    if 'c3' in selected:
        rows = [timed(c3_error, m) for m in (2, 4, 8)]
        out['c3'] = dict(errors=[e for e, _ in rows], seconds=[s for _, s in rows], orders=orders([e for e, _ in rows]))
        rows = [timed(c3_error, m, (5e-4, 1e-3), 4) for m in (2, 4, 8)]
        out['c3_post_hoc_dt_quarter'] = dict(errors=[e for e, _ in rows], seconds=[s for _, s in rows],
                                             orders=orders([e for e, _ in rows]))
    if 'c4' in selected:
        out['c4'] = dict(conservation=c4_conservation(), balance=c4_balance())
    if 'c5' in selected:
        out['c5'] = dict(registered=[c5_transfer(dt, record=0.3) for dt in (4e-6, 2e-6)],
                         walls=[c5_transfer(dt, record=0.3, impedance_tags=WALLS) for dt in (4e-6, 2e-6)])
    if 'c8' in selected:
        out['c8'] = dict(step_seconds=step_time())
    return out


if __name__ == '__main__':
    data = run_all(tuple(sys.argv[2:]) or ('c1', 'c2', 'c3', 'c4', 'c5', 'c8'))
    text = json.dumps(data, indent=1)
    if len(sys.argv) > 1:
        with open(sys.argv[1], 'w') as fh:
            fh.write(text + '\n')
    print(text)
