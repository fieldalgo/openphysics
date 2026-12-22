# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed forms, meshes and ladders of the pre-registered applied-field cases (test support).

Cases and criteria were fixed before the solver code (pre-registration of 2026-12-22; summarized in
docs/packages/galerkin/eddy_current.md and eddy_current_axisymmetric.md). SI, peak phasors.

The closed forms are written in exp(+i omega t) and are those of the *truncated* domain, with the applied field's
potential on a wall at R, so a mesh error and the truncation error are measured separately; R = None is the
unbounded domain. Loss and energy do not depend on the convention.
"""
import numpy as np
from scipy.constants import mu_0
from scipy.special import iv, ivp, spherical_in, spherical_kn

import eddy_current_cases as planar_cases
from galerkin.eddy_current import solve_eddy_current
from galerkin.eddy_current_axisymmetric import solve_axisymmetric_eddy_current
from galerkin.mesh import Mesh

SIGMA = 5.8e7
A = 1e-3
WIRE = {"wire": SIGMA, "air": 0.0}
BODY = {"body": SIGMA, "air": 0.0}


def gamma(omega, mu_r, sigma):
    return np.sqrt(1j * omega * mu_0 * mu_r * sigma)


def cylinder(omega, a, R, *, mu_r=1.0, sigma=0.0, b0=1.0):
    """Solid cylinder radius a in a transverse field b0. A = b0-amplitude g(r) sin(theta); outside g = alpha r + beta/r.
    Returns alpha, beta, P (W/m), W (J/m, inside r < R; None unbounded), W0 (the same without the cylinder)."""
    if omega == 0 or sigma == 0:
        f, df = a, 1.0
    else:
        g = gamma(omega, mu_r, sigma)
        f, df = iv(1, g * a), g * ivp(1, g * a)
    # unknown C, alpha, beta
    wall = [0, 1, 0] if R is None else [0, R, 1 / R]
    m = np.array([[f, -a, -1 / a], [df / mu_r, -1, 1 / a ** 2], wall], dtype=complex)
    c, al, be = np.linalg.solve(m, np.array([0, 0, b0 if R is None else b0 * R], dtype=complex))
    P = -np.pi * omega / mu_0 * np.imag(be * np.conj(al))
    if R is None:
        return dict(alpha=al, beta=be, C=c, P=P)
    W = 0.25 * np.pi * R / mu_0 * np.real(np.conj(b0 * R) * (al - be / R ** 2))
    return dict(alpha=al, beta=be, C=c, P=P, W=W, W0=0.25 * np.pi * R ** 2 * abs(b0) ** 2 / mu_0)


def _i1(z):
    return spherical_in(1, z), spherical_in(1, z, derivative=True)


def _k1(z):
    return spherical_kn(1, z), spherical_kn(1, z, derivative=True)


def sphere(omega, a, R, *, mu_r=1.0, sigma=0.0, b0=1.0, inner=0.0):
    """Sphere (or spherical shell inner < r < a) in an axial field b0; A_phi = g(r) sin(theta), outside
    g = alpha r/2 + beta/r^2. Returns alpha, beta, B at the centre, P (W), W, W0 (J)."""
    curl = lambda r, f, df: f / r + df                                                  # (1/r) d(r f)/dr  # noqa: E731
    if omega == 0 or sigma == 0:
        fs = [lambda r: (r, 1.0), lambda r: (1 / r ** 2, -2 / r ** 3)]
    else:
        g = gamma(omega, mu_r, sigma)
        fs = [lambda r: (_i1(g * r)[0], g * _i1(g * r)[1]), lambda r: (_k1(g * r)[0], g * _k1(g * r)[1])]
    n = 3 if inner == 0 else 5
    m, rhs = np.zeros((n, n), dtype=complex), np.zeros(n, dtype=complex)
    use = fs[:1] if inner == 0 else fs
    ia, ib = n - 2, n - 1
    for j, fn in enumerate(use):
        f, df = fn(a)
        m[0, j], m[1, j] = f, curl(a, f, df) / mu_r
    m[0, ia], m[0, ib] = -a / 2, -1 / a ** 2
    m[1, ia], m[1, ib] = -1, 1 / a ** 3
    m[2, ia], m[2, ib] = (1, 0) if R is None else (R / 2, 1 / R ** 2)
    rhs[2] = b0 if R is None else b0 * R / 2
    if inner:                                                                       # bore: g = bc r/2, unknown 2
        for j, fn in enumerate(use):
            f, df = fn(inner)
            m[3, j], m[4, j] = f, curl(inner, f, df) / mu_r
        m[3, 2], m[4, 2] = -inner / 2, -1
    x = np.linalg.solve(m, rhs)
    al, be = x[ia], x[ib]
    if inner:
        centre = x[2]
    elif omega == 0 or sigma == 0:
        centre = 2 * x[0]
    else:
        centre = 2 * x[0] * g / 3                                                   # i1(z) -> z/3
    P = -2 * np.pi * omega / mu_0 * np.imag(be * np.conj(al))
    if R is None:
        return dict(alpha=al, beta=be, centre=centre, P=P)
    # W = 1/4 Re oint conj(A) H_t dS,  int sin^2 dS = 8 pi R^2/3
    W = 0.25 * 8 * np.pi * R ** 2 / 3 / mu_0 * np.real(np.conj(b0 * R / 2) * (al - be / R ** 3))
    return dict(alpha=al, beta=be, centre=centre, P=P, W=W, W0=0.25 * abs(b0) ** 2 / mu_0 * 4 * np.pi * R ** 3 / 3)


def lamination(omega, d, R, *, mu_r=1.0, sigma, b0=1.0, x0=0.0):
    """Sheet |x - x0| < d/2 in a field b0 along y, walls A = -b0 x at x = +-R, natural (H_x = 0) at the ends; net
    current 0. Per unit height and depth: P (W/m^2), W, W0 (J/m^2); E (V/m) of the sheet; b1, the air's B."""
    g = gamma(omega, mu_r, sigma)
    delta = np.sqrt(2 / (omega * mu_0 * mu_r * sigma))
    b1 = b0 * 2 * R / (2 * R - d + mu_r * 2 / g * np.tanh(g * d / 2))
    amp = b1 * mu_r / (g * np.cosh(g * d / 2))                                       # A - A(x0) = -amp sinh(g(x - x0))
    P = 0.5 * sigma * omega ** 2 * abs(amp) ** 2 * 0.5 * delta * (np.sinh(d / delta) - np.sin(d / delta))
    W = 0.25 / mu_0 * np.real(np.conj(b0) * b1) * 2 * R
    # by symmetry A(x0) is the mean of the wall values, -b0 x0, and the sheet's current density vanishes there
    return dict(P=P, W=W, W0=0.25 * abs(b0) ** 2 / mu_0 * 2 * R, E=-1j * omega * b0 * x0, b1=b1)


def axial_cylinder(omega, a, R, *, mu_r=1.0, sigma, b0=1.0):
    """Infinite cylinder in an axial field; wall A_phi = b0 R/2 at r = R. Per unit length: P (W/m), W, W0 (J/m)."""
    g = gamma(omega, mu_r, sigma)
    inside = 2 * np.pi * a * mu_r * iv(1, g * a) / (g * iv(0, g * a))                 # flux per unit air field
    b1 = b0 * np.pi * R ** 2 / (inside + np.pi * (R ** 2 - a ** 2))
    # P = 1/2 Re(E_phi H* 2 pi a) into the cylinder, E_phi(a) = -i omega A(a), H = b1/mu0
    P = -0.5 * np.real(-1j * omega * inside * b1 * np.conj(b1) / mu_0)
    W = 0.25 / mu_0 * np.real(np.conj(b0) * b1) * np.pi * R ** 2
    return dict(P=P, W=W, W0=0.25 * abs(b0) ** 2 / mu_0 * np.pi * R ** 2, b1=b1)


# -- meshes -------------------------------------------------------------------------------------

def half_disk(radii, band, names, n):
    """(r, z) half disk: rings radii[1:], polar angle in n equal steps from the south to the north pole."""
    th = np.linspace(-np.pi / 2, np.pi / 2, n + 1)
    c, s = np.cos(th), np.sin(th)
    c[0] = c[-1] = 0.0
    nodes = np.concatenate([[[0.0, 0.0]], np.stack([np.outer(radii[1:], c), np.outer(radii[1:], s)], -1).reshape(-1, 2)])
    nid = lambda r, i: 1 + (r - 1) * (n + 1) + i                                      # noqa: E731
    i = np.arange(n)
    fan = np.stack([np.zeros(n, int), nid(1, i), nid(1, i + 1)], 1)
    k = np.arange(1, len(radii) - 1)[:, None]
    n00, n01, n10, n11 = nid(k, i), nid(k, i + 1), nid(k + 1, i), nid(k + 1, i + 1)
    f = ((k + i[None]) % 2).astype(bool)[..., None]
    t1 = np.where(f, np.stack([n00, n01, n10], -1), np.stack([n00, n01, n11], -1))
    t2 = np.where(f, np.stack([n01, n11, n10], -1), np.stack([n00, n11, n10], -1))
    tri = np.concatenate([fan, np.stack([t1, t2], 2).reshape(-1, 3)])
    reg = np.concatenate([np.full(n, band[0]), np.repeat(band[1:], 2 * n)])
    top = nid(len(radii) - 1, np.arange(n + 1))
    return Mesh(nodes, tri, {"outer": top}, {"outer": np.stack([top[:-1], top[1:]], 1)}, reg, names)


def _radii(a, R, delta, level):
    g = planar_cases._graded
    r = np.unique(np.concatenate([[0.0], a - np.cumsum(g(a, delta / 2))[:-1], [a],
                                  a + np.cumsum(g(R - a, delta / 2))]))
    r[-1] = R
    return planar_cases._bisect(r, level)


def sphere_mesh(a, R, delta, level, n0=16):
    r = _radii(a, R, delta, level)
    return half_disk(r, (0.5 * (r[1:] + r[:-1]) > a).astype(int), ["body", "air"], n0 * 2 ** level)


def shell_mesh(inner, a, R, delta, level, n0=16):
    g = planar_cases._graded
    h = (a - inner) / 2
    thin = min(delta / 2, h / 2)
    r = [[0, inner, a, R], inner - np.cumsum(g(inner, min(delta / 2, inner / 8)))[:-1],
         inner + np.cumsum(g(h, thin)), a - np.cumsum(g(h, thin)), a + np.cumsum(g(R - a, min(delta / 2, a / 8)))]
    r = planar_cases._bisect(np.unique(np.round(np.concatenate(r), 15)), level)
    mid = 0.5 * (r[1:] + r[:-1])
    return half_disk(r, ((mid < inner) | (mid > a)).astype(int), ["body", "air"], n0 * 2 ** level)


def lamination_mesh(d, R, x0, delta, level, height):
    xs = planar_cases._graded_line(np.array([x0 - R, x0 - d / 2, x0 + d / 2, x0 + R]), delta, level, largest=d / 4)
    ys = np.linspace(0.0, height, 2 * 2 ** level + 1)
    nodes, triangles, regions = planar_cases.tensor_mesh(xs, ys, lambda x, y: (np.abs(x - x0) > d / 2).astype(int))
    sides = np.flatnonzero((nodes[:, 0] == xs[0]) | (nodes[:, 0] == xs[-1]))
    return Mesh(nodes, triangles, {"outer": sides}, None, regions, ["wire", "air"])


def axial_mesh(a, R, delta, level, height):
    rs = planar_cases._graded_line(np.array([0.0, a, R]), delta, level, largest=a / 4)
    zs = np.linspace(0.0, height, 2 * 2 ** level + 1)
    nodes, triangles, regions = planar_cases.tensor_mesh(rs, zs, lambda r, z: (r > a).astype(int))
    return Mesh(nodes, triangles, {"outer": np.flatnonzero(nodes[:, 0] == rs[-1])}, None, regions, ["body", "air"])


def curved_wire_mesh(a, R, delta, level):
    """The wire mesh with its interface edges tagged 'arc', and the curved_edges of both circles."""
    m = planar_cases.wire_mesh(a, R, delta, level)
    r, t = np.hypot(*m.nodes.T), m.triangles
    edges = np.unique(np.sort(np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1), axis=0)
    arc = edges[np.all(np.isclose(r[edges], a, rtol=1e-12, atol=0), axis=1)]
    mesh = Mesh(m.nodes, t, m.boundary, {**m.boundary_edges, "arc": arc}, m.regions, m.region_names)
    return mesh, {"arc": ((0.0, 0.0), a), "outer": ((0.0, 0.0), R)}


def offset_bars_mesh(centres=((-0.75e-3, 0.0), (0.75e-3, 0.7e-3)), delta=0.1e-3, level=0):
    """Two 1.0 x 0.2 mm bars ('strip0', 'strip1') in the 10 mm box ('box'); the default pair has no mirror plane."""
    hw, hh, hb = 0.5e-3, 0.1e-3, 5e-3
    line = lambda breaks: planar_cases._graded_line(np.array(sorted(set(breaks))), delta, level,  # noqa: E731
                                                    largest=0.5e-3)
    xs = line([-hb, hb, *(x + s * hw for x, _ in centres for s in (-1, 1))])
    ys = line([-hb, hb, *(y + s * hh for _, y in centres for s in (-1, 1))])

    def region_of(x, y):
        out = np.full(x.shape, 2)
        for i, (cx, cy) in enumerate(centres):
            out[(np.abs(x - cx) < hw) & (np.abs(y - cy) < hh)] = i
        return out

    nodes, triangles, regions = planar_cases.tensor_mesh(xs, ys, region_of)
    box = np.flatnonzero(np.isclose(np.abs(nodes), hb, rtol=0, atol=1e-15).any(axis=1))
    return Mesh(nodes, triangles, {"box": box}, None, regions, ["strip0", "strip1", "air"])


# -- ladders: each returns (loss, energy, closed form) per level, through the public functions ---------------------

def omega_of(ratio, mu_r=1.0):
    """Angular frequency at which delta / a = ratio; ratio 0 means 0 Hz."""
    return 2 / (mu_0 * mu_r * SIGMA * (ratio * A) ** 2) if ratio else 0.0


CASES = {"cylinder": "planar", "lamination": "planar", "sphere": "axisymmetric", "shell": "axisymmetric",
         "axial": "axisymmetric"}


def run(case, mu_r, ratio, level, R=4 * A):
    """(result, scale, closed form): the public result at one level; loss and energy are divided by ``scale``."""
    omega, delta = omega_of(ratio, mu_r), (ratio or 1.0) * A
    f, h = omega / (2 * np.pi), 0.5e-3
    if case in ("cylinder", "lamination"):
        if case == "cylinder":
            mesh, exact, scale = planar_cases.wire_mesh(A, R, delta, level), cylinder(omega, A, R, mu_r=mu_r,
                                                                                      sigma=SIGMA), 1.0
        else:
            mesh = lamination_mesh(A, 3 * A, 0.7 * A, delta, level, h)
            exact, scale = lamination(omega, A, 3 * A, mu_r=mu_r, sigma=SIGMA, x0=0.7 * A), h
        result = solve_eddy_current(mesh, frequency=f, electrical_conductivity=WIRE, conductors={"wire": "wire"},
                                    current={}, relative_permeability={"wire": mu_r, "air": 1.0},
                                    prescribed_magnetic_vector_potential={"outer": 0.0},
                                    applied_magnetic_flux_density=(0.0, 1.0))
        return result, scale, exact
    if case == "axial":
        mesh, scale = axial_mesh(A, 3 * A, delta, level, h), h
        exact = axial_cylinder(omega, A, 3 * A, mu_r=mu_r, sigma=SIGMA)
    else:
        inner = 0.8 * A if case == "shell" else 0.0
        mesh = shell_mesh(inner, A, R, delta, level) if inner else sphere_mesh(A, R, delta, level)
        exact, scale = sphere(omega, A, R, mu_r=mu_r, sigma=SIGMA, inner=inner), 1.0
    result = solve_axisymmetric_eddy_current(mesh, frequency=f, electrical_conductivity=BODY, coils={}, current={},
                                             relative_permeability={"body": mu_r, "air": 1.0},
                                             prescribed_magnetic_vector_potential={"outer": 0.0},
                                             applied_magnetic_flux_density=(0.0, 1.0))
    return result, scale, exact


def loss_and_energy(result):
    if hasattr(result, "joule_power"):
        return result.joule_power, result.magnetic_energy
    return result.joule_power_per_depth, result.magnetic_energy_per_depth


def vacuum_energy(mesh, axisymmetric):
    """1/4 int |B|^2/mu0 of the 1 T applied field over the mesh itself (the polygon, not the circle)."""
    p = mesh.nodes[mesh.triangles]
    d1, d2 = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
    area = 0.5 * np.abs(d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0])
    return 0.25 / mu_0 * np.sum(area * (2 * np.pi * p[:, :, 0].mean(axis=1) if axisymmetric else 1.0))


def ladder(case, mu_r, ratio, levels=(2, 3)):
    """{'loss' | 'energy change': (relative errors per level, last order, Richardson error)}."""
    loss, change = [], []
    for level in levels:
        result, scale, exact = run(case, mu_r, ratio, level)
        p, w = loss_and_energy(result)
        loss.append(p / scale)
        change.append((w - vacuum_energy(result.mesh, CASES[case] == "axisymmetric")) / scale)
    out = {}
    for name, values, reference in (("loss", loss, exact["P"]), ("energy change", change, exact["W"] - exact["W0"])):
        if name == "loss" and not ratio:
            continue
        error = np.array(values) / reference - 1
        out[name] = (error, planar_cases.observed_order(error)[-1],
                     planar_cases.richardson(np.array(values)) / reference - 1)
    return out
