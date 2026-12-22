# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases and independent references of the 3D transient eddy-current validation (G1-G16).

Used by tests/galerkin/test_transient_eddy_current3d*.py. Copper sigma = 5.8e7 S/m, mu_r = 1.

- slab: conductor |x| < d filling a 2h x 2h cross-section, walls x0, x1, y0, y1 stepped to A = (0, B0 x, 0); the
  Fourier series A_y = B0 x + sum b_n sin(n pi x/d) exp(-lam_n t), b_n = -2 B0 d (-1)^(n+1)/(n pi).
- sphere: radius a in a uniform field stepped to B0 z, the exact exterior field on the box walls;
  m(t) = -2 pi a^3 (B0/mu0) sum 6/(n pi)^2 exp(-lam_n t), P(t) = 12 pi sigma B0^2 a^5/tau^2 sum exp(-2 lam_n t),
  lam_n = (n pi)^2/tau, tau = mu0 sigma a^2 (interior modes j1(n pi r/a) sin(theta); j0(ka) = 0 from matching the
  exterior dipole).
- wire: E2's round wire with a perfect return, voltage step; I(t) = inverse Laplace of 1/(s Z(s)) with the Bessel
  impedance, by the fixed Talbot method (Abate and Valko 2004).
- rl: T1's stranded toroid, voltage step through R; I = (V/R)(1 - exp(-R t/L)), L from inductance_matrix_3d.
- transformer: S2's wire current-driven by a ramp, the stranded toroid open; V2 = M' l dI/dt.
"""
import numpy as np
from galerkin._magnetostatics3d_common import EDGE_HEADS as _J
from galerkin._magnetostatics3d_common import EDGE_TAILS as _I
from galerkin.core.tets import tet_gradients
from galerkin.mesh3d import box_mesh
from scipy.constants import mu_0

SIGMA = 5.8e7
SLAB = {"d": 0.01, "b0": 1.0}
SPHERE = {"a": 0.1, "half": 0.2, "b0": 1e-3}
WIRE = {"a": 0.01, "b": 0.03}


# ------------------------------------------------------------------------------------------------- helpers

def line_integrals(space, edges, field):
    """Line integrals of field(points) (P, 3) along the given edges (6-point Gauss), real."""
    p = space.mesh.nodes
    lo, hi = p[space.edges[edges, 0]], p[space.edges[edges, 1]]
    dofs = np.zeros(len(edges))
    x, wq = np.polynomial.legendre.leggauss(6)
    for ti, wi in zip(0.5 * (x + 1.0), wq):
        dofs += 0.5 * wi * np.einsum("ed,ed->e", np.asarray(field(lo + ti * (hi - lo)), dtype=float), hi - lo)
    return dofs


def orders(errors, ratio=2.0):
    e = np.abs(np.asarray(errors, dtype=float))
    return np.log(e[:-1] / e[1:]) / np.log(ratio)


# ------------------------------------------------------------------------------------------------- slab

def slab_mesh(nx, d=SLAB["d"]):
    h = 2 * d / nx
    mesh = box_mesh(2 * d, 2 * h, 2 * h, nx, 2, 2)
    mesh.nodes[:, 0] -= d
    return mesh, h


def slab_coefficients(d=SLAB["d"], b0=SLAB["b0"], nterms=4000):
    n = np.arange(1, nterms + 1)
    bn = -2 * b0 * d * (-1.0) ** (n + 1) / (n * np.pi)
    lam = (n * np.pi / d) ** 2 / (mu_0 * SIGMA)
    return n, bn, lam


def slab_wall(b0=SLAB["b0"]):
    return lambda p, t: np.stack([0 * p[:, 0], b0 * p[:, 0], 0 * p[:, 0]], axis=1)


def slab_bz(x, t, d=SLAB["d"], b0=SLAB["b0"]):
    n, bn, lam = slab_coefficients(d, b0)
    out = np.full(len(x), float(b0))
    for lo in range(0, len(x), 2000):
        out[lo:lo + 2000] += np.cos(np.outer(x[lo:lo + 2000], n * np.pi / d)) @ (bn * n * np.pi / d * np.exp(-lam * t))
    return out


def slab_ay(x, t, d=SLAB["d"], b0=SLAB["b0"]):
    n, bn, lam = slab_coefficients(d, b0)
    out = b0 * np.asarray(x, dtype=float).copy()
    for lo in range(0, len(x), 2000):
        out[lo:lo + 2000] += np.sin(np.outer(x[lo:lo + 2000], n * np.pi / d)) @ (bn * np.exp(-lam * t))
    return out


def slab_loss(t, h, d=SLAB["d"], b0=SLAB["b0"]):
    _, bn, lam = slab_coefficients(d, b0)
    return SIGMA * (2 * h) ** 2 * d * np.sum((bn * lam) ** 2 * np.exp(-2 * lam * t))


def slab_errors(result, k, h, d=SLAB["d"], b0=SLAB["b0"]):
    """(edge-dof error against the interpolant, L2 error of B / B0, loss relative error) at step k."""
    mesh, space, t = result.mesh, result.space, result.time[k]
    exact = line_integrals(space, np.arange(space.num_edges),
                           lambda p: np.stack([0 * p[:, 0], slab_ay(p[:, 0], t, d, b0), 0 * p[:, 0]], axis=1))
    a = result.vector_potential[k]
    _, vol = tet_gradients(mesh)
    xc = mesh.nodes[mesh.tets].mean(axis=1)[:, 0]
    B = result.magnetic_flux_density[k]
    err_b = np.sqrt(np.sum(vol * ((B[:, 2] - slab_bz(xc, t, d, b0)) ** 2 + B[:, 0] ** 2 + B[:, 1] ** 2))
                    / vol.sum()) / b0
    return (float(np.linalg.norm(a - exact) / np.linalg.norm(exact)), float(err_b),
            float(result.joule_power[k] / slab_loss(t, h, d, b0) - 1))


def slab_mid_bz(result, k, h):
    xc = result.mesh.nodes[result.mesh.tets].mean(axis=1)[:, 0]
    return float(np.mean(result.magnetic_flux_density[k][np.abs(xc) < h, 2]))


# ------------------------------------------------------------------------------------------------- sphere

def sphere_tau(a=SPHERE["a"]):
    return mu_0 * SIGMA * a * a


def sphere_moment(t, a=SPHERE["a"], b0=SPHERE["b0"], nterms=2000):
    n = np.arange(1, nterms + 1)
    return -2 * np.pi * a ** 3 * b0 / mu_0 * np.sum(6 / (n * np.pi) ** 2 * np.exp(-(n * np.pi) ** 2 * t / sphere_tau(a)))


def sphere_initial_moment(a=SPHERE["a"], b0=SPHERE["b0"]):
    return -2 * np.pi * a ** 3 * b0 / mu_0


def sphere_loss(t, a=SPHERE["a"], b0=SPHERE["b0"], nterms=2000):
    n = np.arange(1, nterms + 1)
    tau = sphere_tau(a)
    return 12 * np.pi * SIGMA * b0 ** 2 * a ** 5 / tau ** 2 * np.sum(np.exp(-2 * (n * np.pi) ** 2 * t / tau))


def sphere_wall(a=SPHERE["a"], b0=SPHERE["b0"]):
    """Exact exterior A = (B0/2 + mu0 m(t)/(4 pi r^3)) (-y, x, 0), zero at t = 0 (rest)."""
    def field(p, t):
        r = np.linalg.norm(p, axis=1)
        f = b0 / 2 + mu_0 * sphere_moment(t, a, b0) / (4 * np.pi * r ** 3)
        return np.stack([-p[:, 1] * f, p[:, 0] * f, 0 * f], axis=1)
    return field


def sphere_mesh(inside, a=SPHERE["a"], half=SPHERE["half"]):
    from magnetostatics3d_cases import conducting_sphere_mesh
    return conducting_sphere_mesh(a, half, inside, a / 2)


def moment_z(space, sigma_in, e_dofs, inside):
    """m_z = 1/2 int r x J dV over the tetrahedra ``inside``, J = sigma E from the edge dofs of E (4-point rule)."""
    mesh = space.mesh
    g, vol = tet_gradients(mesh)
    q = np.full((4, 4), 0.1381966011250105)
    np.fill_diagonal(q, 0.5854101966249685)
    W = ((q[None, :, _I, None] * g[inside][:, None, _J, :] - q[None, :, _J, None] * g[inside][:, None, _I, :])
         * space.signs[inside][:, None, :, None])
    E = np.einsum("tqed,te->tqd", W, e_dofs[space.tet_edges[inside]])
    pts = np.einsum("qa,tad->tqd", q, mesh.nodes[mesh.tets[inside]])
    return 0.5 * np.sum(vol[inside, None] / 4 * np.cross(pts, sigma_in * E)[:, :, 2])


# ------------------------------------------------------------------------------------------------- wire

def talbot(F, t, M=32):
    """Fixed Talbot inversion (Abate and Valko, Int. J. Numer. Meth. Eng. 60, 2004) of F(s) at t > 0."""
    r = 2 * M / (5 * t)
    th = np.pi * np.arange(1, M) / M
    s = r * th * (1 / np.tan(th) + 1j)
    sig = th + (th / np.tan(th) - 1) / np.tan(th)
    tot = 0.5 * np.real(F(r + 0j) * np.exp(r * t))
    tot += np.sum(np.real(np.exp(t * s) * F(s) * (1 + 1j * sig)))
    return r / M * tot


def wire_case(skin, a=WIRE["a"], b=WIRE["b"]):
    """(mesh, terminals, layer height): E2's wire mesh with sizes ``skin`` at the surface, a/3 far, one layer."""
    from magnetostatics3d_cases import faces_between, wire_mesh
    mesh = wire_mesh(a, b, skin, skin, a / 3, 1)
    term = (faces_between(mesh, "z0", 0, a), faces_between(mesh, "z1", 0, a))
    return mesh, term, skin


def wire_step_current(t, length, voltage=1.0, M=32, a=WIRE["a"], b=WIRE["b"]):
    from magnetostatics3d_cases import wire_impedance_per_length

    def Z(s):
        return length * wire_impedance_per_length(a, b, SIGMA, s / 1j)
    return voltage * talbot(lambda s: 1 / (s * Z(s)), t, M=M)


def wire_tau(a=WIRE["a"]):
    return mu_0 * SIGMA * a * a


# ------------------------------------------------------------------------------------------------- energy

def energy_residual(result):
    """(int sum V I dt - W(T) - int P dt) / int sum V I dt, trapezoid over the run (rest at index 0)."""
    t = result.time
    supply = np.einsum("sk,sk->s", result.conductor_voltage, result.conductor_current) \
        + np.einsum("sk,sk->s", result.coil_voltage, result.coil_current)
    work = np.trapezoid(supply, t)
    return float((work - result.magnetic_energy[-1] - np.trapezoid(result.joule_power, t)) / work)


def work_residual(result):
    """(source_work(T) - W(T) - int P dt) / source_work(T): the engine's own source work, the loss by the trapezoid."""
    work = result.source_work[-1]
    return float((work - result.magnetic_energy[-1] - np.trapezoid(result.joule_power, result.time)) / work)


def scheme_integral(result, values):
    """psi with c psi_k - w1 psi_{k-1} - w2 psi_{k-2} = values_k (psi_0 = 0), recomputed from the step rule: backward
    Euler for the first ``backward_euler_steps`` steps (all of them under backward Euler), then BDF2."""
    t = result.time
    dt = t[1] - t[0]
    psi = np.zeros_like(np.asarray(values, dtype=float))
    for k in range(1, len(t)):
        if result.time_integration == "backward_euler" or k <= result.backward_euler_steps:
            psi[k] = psi[k - 1] + dt * values[k]
        else:
            psi[k] = (2 * dt * values[k] + 4 * psi[k - 1] - psi[k - 2]) / 3
    return psi
