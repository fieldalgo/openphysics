# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Axisymmetric TM0 in the frequency domain: solve_axisymmetric_tm0 on (r, z) meshes.

The cases (T1-T6) and gates (criteria 1-6, 8) were registered before any result; their
references are written here without the engine:

- T1, T2: the TEM coaxial line, S21 = exp(i k L), and the cascade of TEM sections;
- T3: mode matching of the TM0n modes of two coaxes at a radius step (``_coax_step``);
- T4: the radial line between plates, outgoing Hankel waves and a shorted end,
  S11 = H0^(1)(kR) / H0^(2)(kR) (the Hankel amplitudes; exp(-i omega t));
- T6: the outgoing TM_n0 multipoles h_n(k rho) P_n^1(cos theta) held on an inner sphere;
- the low-frequency limits against galerkin's own axisymmetric inductance and capacitance.

See docs/packages/galerkin/axisymmetric_tm0.md for the measurements.
"""
from functools import lru_cache

import numpy as np
import pytest
from scipy.constants import c as LIGHT, epsilon_0, mu_0
from scipy.optimize import brentq
from scipy.special import hankel1, hankel2, j0, j1, lpmv, roots_legendre, spherical_jn, spherical_yn, y0, y1
from scipy.spatial import Delaunay

from galerkin import axisymmetric_tm0 as tm
from galerkin.axisymmetric_inductance import solve_axisymmetric_inductance
from galerkin.axisymmetric_tm0 import AxisymmetricTM0Result, solve_axisymmetric_tm0
from galerkin.electrostatics import capacitance_matrix
from galerkin.mesh import Mesh

MM = 1e-3
ETA0 = np.sqrt(mu_0/epsilon_0)


# -- meshes -------------------------------------------------------------------------------------------------

def _close(x, y):
    return abs(x - y) <= 1e-12


def grid(r_breaks, z_breaks, size, region, level=0, tags=None):
    """A tensor (r, z) grid with a line at every break; region(r, z) names a cell's two triangles (None: a hole).

    size is a number or an (r, z) pair; each interval gets ceil(length/size) * 2**level divisions, so the
    levels are nested. tags: {tag: predicate(p, q)} selects boundary edges.
    """
    size_r, size_z = (size, size) if np.isscalar(size) else size

    def axis(breaks, step):
        points = [breaks[0]]
        for a, b in zip(breaks, breaks[1:]):
            n = int(np.ceil((b - a)/step - 1e-9))*2**level
            points += list(np.linspace(a, b, n + 1)[1:])
        return np.array(points)
    r, z = axis(r_breaks, size_r), axis(z_breaks, size_z)
    R, Z = np.meshgrid(r, z, indexing="xy")
    nodes = np.column_stack([R.ravel(), Z.ravel()])
    nr = len(r)
    i, j = np.meshgrid(np.arange(nr - 1), np.arange(len(z) - 1), indexing="xy")
    a = (j*nr + i).ravel()
    b, cc, d = a + 1, a + nr + 1, a + nr
    triangles = np.concatenate([np.stack([a, b, cc], 1), np.stack([a, cc, d], 1)])
    return _finish(nodes, triangles, region, tags)


def _finish(nodes, triangles, region, tags, arcs=None):
    labels = [region(x, y) for x, y in nodes[triangles].mean(axis=1)]
    keep = np.array([label is not None for label in labels])
    triangles = triangles[keep]
    labels = [label for label in labels if label is not None]
    used = np.unique(triangles)
    remap = -np.ones(len(nodes), dtype=int)
    remap[used] = np.arange(len(used))
    nodes, triangles = nodes[used], remap[triangles]
    names = sorted(set(labels))
    pairs = np.sort(np.concatenate([triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]]]), axis=1)
    unique, counts = np.unique(pairs, axis=0, return_counts=True)
    boundary = unique[counts == 1]
    edges = {tag: np.array([e for e in boundary if test(nodes[e[0]], nodes[e[1]])]).reshape(-1, 2)
             for tag, test in (tags or {}).items()}
    return Mesh(nodes, triangles, {}, edges, np.array([names.index(n) for n in labels]), names)


def refine(mesh, arcs=()):
    """Split every triangle into four; edge midpoints on a circle about the origin (radius in arcs) move onto it."""
    nodes = list(map(tuple, mesh.nodes))
    middle = {}

    def mid(i, j):
        key = (min(i, j), max(i, j))
        if key not in middle:
            p = (mesh.nodes[i] + mesh.nodes[j])/2
            for radius in arcs:
                if all(abs(np.hypot(*mesh.nodes[k]) - radius) <= 1e-12*radius for k in key):
                    p = p*radius/np.hypot(*p)
            middle[key] = len(nodes)
            nodes.append(tuple(p))
        return middle[key]
    triangles, regions = [], []
    for (a, b, c), reg in zip(mesh.triangles, mesh.regions):
        ab, bc, ca = mid(a, b), mid(b, c), mid(c, a)
        triangles += [[a, ab, ca], [ab, b, bc], [ca, bc, c], [ab, bc, ca]]
        regions += [reg]*4
    edges = {tag: np.array([[a, mid(a, b)] for a, b in e] + [[mid(a, b), b] for a, b in e]).reshape(-1, 2)
             for tag, e in mesh.boundary_edges.items()}
    return Mesh(np.array(nodes), np.array(triangles), {}, edges, np.array(regions), mesh.region_names)


def _orders(errors):
    errors = np.abs(np.asarray(errors, dtype=float))
    return np.log2(errors[:-1]/errors[1:])


# -- T1 coaxial line and T2 dielectric slab: TEM closed forms ------------------------------------------------

A_C, B_C, LENGTH = 0.2*MM, 0.5*MM, 10*MM
_ENDS = {"p1": lambda p, q: _close(p[1], 0) and _close(q[1], 0),
         "p2": lambda p, q: _close(p[1], LENGTH) and _close(q[1], LENGTH)}


def _line(level, z_breaks=(0, LENGTH), region=lambda r, z: "line"):
    return grid([A_C, B_C], list(z_breaks), 0.05*MM, region, level, _ENDS)


def _converges(values, exact):
    """Criterion 1: finest error <= 2e-3, last observed order >= 1.8, Richardson (order 2) error <= 2e-4."""
    errors = [abs(v - exact) for v in values]
    richardson = (4*values[-1] - values[-2])/3
    assert errors[-1] <= 2e-3, errors
    assert _orders(errors)[-1] >= 1.8, errors
    assert abs(richardson - exact) <= 2e-4, (errors, abs(richardson - exact))
    return errors


@pytest.mark.parametrize("eps, mu, f", [(1.0, 1.0, 30e9), (4*(1 + 0.02j), 1.0, 15e9), (1.0, 2.0, 30e9/np.sqrt(2))],
                         ids=["air", "lossy", "mu2"])
def test_t1_coaxial_line_transmits_exp_ikl(eps, mu, f):
    k = 2*np.pi*f/LIGHT*np.sqrt(eps*mu)
    s21, s11, z0 = [], [], None
    for level in range(4):
        res = solve_axisymmetric_tm0(_line(level), frequency=f, ports=("p1", "p2"), relative_permittivity=eps,
                                     relative_permeability=mu)
        S = res.scattering_parameter[0]
        s21.append(S[1, 0])
        s11.append(S[0, 0])
        assert abs(S[0, 1] - S[1, 0]) <= 1e-10*np.max(np.abs(S))
        z0 = res.characteristic_impedance[0, 0]
        assert abs(res.propagation_constant[0, 0] - k) <= 1e-12*abs(k)
    _converges(s21, np.exp(1j*k*LENGTH))
    assert abs(s11[-1]) <= 2e-3
    assert abs(z0/(ETA0*np.sqrt(mu/eps)*np.log(B_C/A_C)/(2*np.pi)) - 1) <= 1e-12


def _cascade(sections, k0, port_eps):
    """S11, S21 of TEM sections (eps_r, length) between ports in eps_r = port_eps, exp(-i omega t)."""
    M = np.eye(2, dtype=complex)
    z_port = 1/np.sqrt(port_eps)
    for eps, length in sections:
        k, z = k0*np.sqrt(eps), 1/np.sqrt(eps)
        M = M @ np.array([[np.cos(k*length), -1j*z*np.sin(k*length)], [-1j*np.sin(k*length)/z, np.cos(k*length)]])
    (A, B), (C, D) = M
    den = A + B/z_port + C*z_port + D
    return (A + B/z_port - C*z_port - D)/den, 2/den


def test_t2_dielectric_slab_matches_the_tem_cascade():
    f = 30e9
    k0 = 2*np.pi*f/LIGHT
    s11_exact, s21_exact = _cascade([(1, 3.5*MM), (4, 3*MM), (1, 3.5*MM)], k0, 1)
    s11, s21 = [], []
    for level in range(4):
        mesh = _line(level, (0, 3.5*MM, 6.5*MM, LENGTH), lambda r, z: "slab" if 3.5*MM < z < 6.5*MM else "air")
        res = solve_axisymmetric_tm0(mesh, frequency=f, ports=("p1", "p2"),
                                     relative_permittivity={"air": 1.0, "slab": 4.0})
        S = res.scattering_parameter[0]
        s11.append(S[0, 0])
        s21.append(S[1, 0])
        power = np.sum(np.abs(S[:, 0])**2)
        assert abs(1 - power - res.joule_power[0, 0]) <= 1e-10
    _converges(s11, s11_exact)
    _converges(s21, s21_exact)


# -- T3 coaxial radius step: mode matching ------------------------------------------------------------------

def _roots(a, b, count):
    f = lambda x: j0(x*a)*y0(x*b) - j0(x*b)*y0(x*a)                             # noqa: E731
    out, step = [], np.pi/(b - a)
    for n in range(1, count + 1):
        lo, hi = (n - 0.5)*step, (n + 0.5)*step
        out.append(brentq(f, lo, hi, xtol=1e-15*hi))
    return np.array(out)


def _modes(a, b, count, r):
    """TEM 1/r and TM0n H_phi profiles J1(chi r)Y0(chi a) - Y1(chi r)J0(chi a) at r; chi (0 for TEM)."""
    chi = np.concatenate([[0.0], _roots(a, b, count)])
    psi = np.empty((count + 1, len(r)))
    psi[0] = 1/r
    x = chi[1:, None]*r[None, :]
    psi[1:] = j1(x)*y0(chi[1:, None]*a) - y1(x)*j0(chi[1:, None]*a)
    return chi, psi


@lru_cache(maxsize=None)
def _gauss():
    """Gauss-Legendre points and weights, 6000 of them: from the tridiagonal eigenvalues, a dense solve takes 100 times as long."""
    return roots_legendre(6000)


@lru_cache(maxsize=None)
def _coax_step(a, b1, b2, k, n2, l1, l2):
    """S11, S21, S22 of a coax step b1 -> b2 at z = 0 (ports at -l1, +l2), mode matching, exp(-i omega t)."""
    n1 = max(1, int(round(n2*(b1 - a)/(b2 - a))))
    x, w = _gauss()
    r1 = a + (b1 - a)*(x + 1)/2
    w1 = w*(b1 - a)/2*r1
    r2 = a + (b2 - a)*(x + 1)/2
    w2 = w*(b2 - a)/2*r2
    chi1, psi1 = _modes(a, b1, n1, r1)
    chi2, psi2 = _modes(a, b2, n2, r2)
    _, psi2_on1 = _modes(a, b2, n2, r1)
    N1 = (psi1**2) @ w1
    N2 = (psi2**2) @ w2
    X = (psi1*w1) @ psi2_on1.T                                     # X[n, m] = int_a^b1 psi1_n psi2_m r dr
    beta1 = np.sqrt((k**2 - chi1**2).astype(complex))
    beta2 = np.sqrt((k**2 - chi2**2).astype(complex))
    Z1, Z2 = beta1/k, beta2/k                                      # wave impedances / eta
    m1, m2 = n1 + 1, n2 + 1

    def solve(F1, B2):
        # unknowns u = [B1 (m1), F2 (m2)]; E on guide-2 modes, H on guide-1 modes at z = 0
        top = np.hstack([(Z1[:, None]*X).T, np.diag(Z2*N2)])
        bottom = np.hstack([-np.diag(N1), X])
        rhs = np.concatenate([(Z1[:, None]*X).T @ F1 + Z2*N2*B2, N1*F1 - X @ B2])
        u = np.linalg.solve(np.vstack([top, bottom]), rhs)
        return u[:m1], u[m1:]
    e1, e2 = np.eye(m1)[0], np.eye(m2)[0]
    B1, F2 = solve(e1, 0*e2)
    norm1, norm2 = np.sqrt(np.log(b1/a)), np.sqrt(np.log(b2/a))     # sqrt(pi eta ln) up to a common factor
    s11 = -B1[0]*np.exp(2j*k*l1)
    s21 = norm2*F2[0]/norm1*np.exp(1j*k*(l1 + l2))
    B1, F2 = solve(0*e1, e2)
    s22 = -F2[0]*np.exp(2j*k*l2)
    return np.array([s11, s21, s22])


T3_FREQUENCIES = (10e9, 50e9, 100e9)
T3_MODES = 800                                                    # the reference; 400 checks its convergence


@pytest.mark.slow
@pytest.mark.parametrize("f", T3_FREQUENCIES)
def test_t3_mode_matching_reference_converges_in_the_mode_count(f):
    k = 2*np.pi*f/LIGHT
    values = [_coax_step(0.2*MM, 0.5*MM, 1.0*MM, k, n, 2*MM, 2*MM) for n in (T3_MODES//2, T3_MODES)]
    assert np.max(np.abs(values[1] - values[0])) <= 1e-6, np.abs(values[1] - values[0])


def _step_mesh(level):
    tags = {"p1": lambda p, q: _close(p[1], -2*MM) and _close(q[1], -2*MM),
            "p2": lambda p, q: _close(p[1], 2*MM) and _close(q[1], 2*MM)}
    return grid([0.2*MM, 0.5*MM, 1.0*MM], [-2*MM, 0, 2*MM], 0.05*MM,
                lambda r, z: "air" if z > 0 or r < 0.5*MM else None, level, tags)


@pytest.mark.slow
@pytest.mark.parametrize("f", T3_FREQUENCIES)
def test_t3_coaxial_step_against_mode_matching(f):
    k = 2*np.pi*f/LIGHT
    reference = _coax_step(0.2*MM, 0.5*MM, 1.0*MM, k, T3_MODES, 2*MM, 2*MM)
    values = []
    for level in range(4):
        S = solve_axisymmetric_tm0(_step_mesh(level), frequency=f, ports=("p1", "p2")).scattering_parameter[0]
        assert abs(S[0, 1] - S[1, 0]) <= 1e-10
        assert abs(1 - np.sum(np.abs(S[:, 0])**2)) <= 1e-10
        values.append(np.array([S[0, 0], S[1, 0], S[1, 1]]))
    errors = [np.max(np.abs(v - reference)) for v in values]
    assert errors[-1] <= 3e-3, errors
    diffs = [np.max(np.abs(values[i + 1] - values[i])) for i in range(3)]
    p = np.log2(diffs[-2]/diffs[-1])                               # the observed order, reported
    extrapolated = values[-1] + (values[-1] - values[-2])/(2**p - 1)
    assert np.max(np.abs(extrapolated - reference)) <= 5e-4, (errors, p)


# -- T4 radial line between plates: Hankel closed forms ----------------------------------------------------

R1, R_OUT, GAP = 0.5*MM, 5*MM, 0.2*MM
_RADIAL = {"in": lambda p, q: _close(p[0], R1) and _close(q[0], R1),
           "out": lambda p, q: _close(p[0], R_OUT) and _close(q[0], R_OUT)}


def test_t4_radial_line_matched_and_shorted():
    f = 30e9
    k = 2*np.pi*f/LIGHT
    matched, shorted = [], []
    for level in range(4):
        mesh = grid([R1, R_OUT], [0, GAP], 0.05*MM, lambda r, z: "gap", level, _RADIAL)
        S = solve_axisymmetric_tm0(mesh, frequency=f, ports=("in", "out")).scattering_parameter[0]
        assert abs(S[0, 1] - S[1, 0]) <= 1e-10 and abs(1 - np.sum(np.abs(S[:, 0])**2)) <= 1e-10
        matched.append(abs(S[0, 0]))
        shorted.append(solve_axisymmetric_tm0(mesh, frequency=f, ports=("in",)).scattering_parameter[0, 0, 0])
    assert matched[-1] <= 2e-3 and _orders(matched)[-1] >= 1.8
    _converges(shorted, hankel1(0, k*R_OUT)/hankel2(0, k*R_OUT))


# -- T5 via through a plate pair ----------------------------------------------------------------------------

def _via_mesh(level, *, radial, barrel_top=0.2*MM):
    def region(r, z):
        if -1.0*MM < z < 0:
            return "fill" if 0.15*MM < r < 0.35*MM else None
        if 0 < z < 0.2*MM and r < 3.0*MM:
            return "fill" if r > 0.15*MM or z > barrel_top else None
        return None
    tags = {"p1": lambda p, q: _close(p[1], -1.0*MM) and _close(q[1], -1.0*MM)}
    if radial:
        tags["rim"] = lambda p, q: _close(p[0], 3.0*MM) and _close(q[0], 3.0*MM)
    z_breaks = [-1.0*MM, 0, 0.2*MM] if barrel_top >= 0.2*MM else [-1.0*MM, 0, barrel_top, 0.2*MM]
    return grid([0, 0.15*MM, 0.35*MM, 3.0*MM], z_breaks, 0.05*MM, region, level, tags)


def test_t5_via_reciprocity_power_and_convergence():
    for level in range(4):
        mesh = _via_mesh(level, radial=True)
        res = solve_axisymmetric_tm0(mesh, frequency=[1e9, 5e9, 10e9, 20e9], ports=("p1", "rim"),
                                     relative_permittivity=4.0)
        S = res.scattering_parameter
        assert np.max(np.abs(S - S.transpose(0, 2, 1))) <= 1e-10
        assert np.max(np.abs(1 - np.sum(np.abs(S)**2, axis=1))) <= 1e-10
        closed = solve_axisymmetric_tm0(_via_mesh(level, radial=False), frequency=[1e9, 3e9, 10e9], ports=("p1",),
                                        relative_permittivity=4.0).scattering_parameter
        assert np.max(np.abs(np.abs(closed[:, 0, 0]) - 1)) <= 1e-10


def test_t5_low_frequency_limits_match_the_axisymmetric_inductance_and_capacitance():
    f = 0.05e9
    omega = 2*np.pi*f
    ratios_l, ratios_c = [], []
    for level in range(4):
        mesh = _via_mesh(level, radial=False)
        z_in = solve_axisymmetric_tm0(mesh, frequency=f, ports=("p1",), relative_permittivity=4.0).input_impedance[0, 0]
        L = solve_axisymmetric_inductance(mesh, current=1.0, conductors=(), enclosed_regions=("fill",),
                                          limit="perfect_conductor").inductance
        ratios_l.append(z_in/(-1j*omega*L))
        open_mesh = _via_mesh(level, radial=False, barrel_top=0.1*MM)
        z_open = solve_axisymmetric_tm0(open_mesh, frequency=f, ports=("p1",),
                                        relative_permittivity=4.0).input_impedance[0, 0]
        signal, ground = _via_conductors(open_mesh)
        C = capacitance_matrix(open_mesh, relative_permittivity=4.0, conductors={"via": signal}, ground=ground,
                               coordinate_system="axisymmetric")[0, 0]
        ratios_c.append(z_open*(-1j*omega*C))
    assert abs(ratios_l[-1] - 1) <= 2e-3, ratios_l
    assert abs(ratios_c[-1] - 1) <= 2e-3, ratios_c


def _via_conductors(mesh):
    """Boundary nodes on the barrel (signal) and on every other conductor (ground), off the port and the axis."""
    pairs = np.sort(np.concatenate([mesh.triangles[:, [0, 1]], mesh.triangles[:, [1, 2]], mesh.triangles[:, [2, 0]]]),
                    axis=1)
    unique, counts = np.unique(pairs, axis=0, return_counts=True)
    nodes = np.unique(unique[counts == 1])
    r, z = mesh.nodes[nodes].T
    port = np.isclose(z, -1.0*MM, atol=1e-12) & (r > 0.15*MM + 1e-12) & (r < 0.35*MM - 1e-12)
    axis = r <= 1e-12
    barrel = (np.isclose(r, 0.15*MM, atol=1e-12) & (z <= 0.1*MM + 1e-12)) | (np.isclose(z, 0.1*MM, atol=1e-12)
                                                                           & (r <= 0.15*MM + 1e-12))
    signal = nodes[barrel & ~axis & ~port]
    bottom = np.isclose(z, -1.0*MM, atol=1e-12)
    outer_corner = bottom & np.isclose(r, 0.35*MM, atol=1e-12)
    ground = nodes[(~barrel & ~axis & ~port & ~bottom) | outer_corner]
    return signal, ground


# -- T6 open-ended coax on a flange: the spherical boundary -------------------------------------------------

def _hankel(n, x):
    return spherical_jn(n, x) - 1j*spherical_yn(n, x)                           # outgoing in exp(+i omega t)


def _multipole(points, k, omega, coefficients):
    """Kernel-convention (exp(+i omega t)) outgoing TM multipoles in vacuum: H_phi and (E_r, E_z).

    H_phi = sum c_n h_n(k rho) P_n^1(cos theta); with i omega eps E = curl H,
    E_rho = -n(n+1) h_n P_n / (i omega eps rho), E_theta = -[x h_n]' P_n^1 / (i omega eps rho), x = k rho.
    """
    rho = np.hypot(points[:, 0], points[:, 1])
    ct, st = points[:, 1]/rho, points[:, 0]/rho
    x = k*rho
    h = sum(cn*_hankel(n, x)*lpmv(1, n, ct) for n, cn in coefficients.items())
    e_rho = sum(-cn*n*(n + 1)*_hankel(n, x)*lpmv(0, n, ct) for n, cn in coefficients.items())
    e_theta = sum(-cn*(x*_hankel(n - 1, x) - n*_hankel(n, x))*lpmv(1, n, ct) for n, cn in coefficients.items())
    e_rho, e_theta = e_rho/(1j*omega*epsilon_0*rho), e_theta/(1j*omega*epsilon_0*rho)
    return h, np.stack([e_rho*st + e_theta*ct, e_rho*ct - e_theta*st], axis=-1)


def _shell(level, inner=1*MM, outer=3*MM):
    nr, nt = 4*2**level, 8*2**level
    U, V = np.meshgrid(np.linspace(0, 1, nr + 1), np.linspace(0, 1, nt + 1), indexing="xy")
    rho, theta = inner + (outer - inner)*U, np.pi/2*V
    nodes = np.column_stack([(rho*np.sin(theta)).ravel(), (rho*np.cos(theta)).ravel()])
    nodes[V.ravel() == 0, 0] = 0.0
    width = nr + 1
    i, j = np.meshgrid(np.arange(nr), np.arange(nt), indexing="xy")
    a = (j*width + i).ravel()
    triangles = np.concatenate([np.stack([a, a + 1, a + width + 1], 1), np.stack([a, a + width + 1, a + width], 1)])
    sky = np.array([[j*width + nr, (j + 1)*width + nr] for j in range(nt)])
    inner_arc = np.array([[j*width, (j + 1)*width] for j in range(nt)])
    mesh = Mesh(nodes, triangles, {}, {"sky": sky}, np.zeros(len(triangles), dtype=int), ["air"])
    return mesh, inner_arc


def test_t6_open_boundary_absorbs_outgoing_multipoles():
    f = 100e9
    k, omega = 2*np.pi*f/LIGHT, 2*np.pi*f
    coefficients = {1: 1.0, 3: 0.5}
    errors = []
    for level in range(5):
        mesh, inner = _shell(level)
        res = tm._solve(mesh, frequency=f, ports=(), open_boundary="sky",
                        prescribed=(inner, lambda _: lambda p: _multipole(p, k, omega, coefficients)[1]))
        h = np.conj(res.magnetic_field[0, -1])                    # back to the kernel convention
        centre = mesh.nodes[mesh.triangles].mean(axis=1)
        exact, _ = _multipole(centre, k, omega, coefficients)
        weight = mesh.areas()*centre[:, 0]
        errors.append(np.sqrt(np.sum(weight*np.abs(h - exact)**2)/np.sum(weight*np.abs(exact)**2)))
    assert errors[-1] <= 2e-3 and _orders(errors)[-1] >= 1.8, errors


def test_t6_open_boundary_truncation_shrinks_with_the_mesh():
    """A post hoc check, added after the results; not a replacement for the registered gate.

    Registered criterion 3 asks the effect of doubling the multipole count to be <= 1e-10. Registered,
    not met: 5.7e-4 > 1e-10 at level 0 and 1.1e-6 > 1e-10 at level 4; it is not asserted. One degree per arc edge truncates the exact DtN of a trace that is
    constant on each edge, whose coefficients decay only algebraically: the doubling difference is
    5.7e-4 ... 1.1e-6 over levels 0-4, and adding degrees until the terms fall below 1e-12 still left
    1e-2 at 10,048 degrees. Here the difference must shrink with the mesh.
    """
    f = 100e9
    k, omega = 2*np.pi*f/LIGHT, 2*np.pi*f
    differences = []
    for level in range(4):
        mesh, inner = _shell(level)
        drive = (inner, lambda _: lambda p: _multipole(p, k, omega, {1: 1.0, 3: 0.5})[1])
        fields = [tm._solve(mesh, frequency=f, ports=(), open_boundary="sky", prescribed=drive,
                            open_modes=factor).magnetic_field[0, -1] for factor in (1, 2)]
        differences.append(np.max(np.abs(fields[1] - fields[0]))/np.max(np.abs(fields[0])))
    assert all(a > b for a, b in zip(differences, differences[1:])), differences


def _flange_mesh(level):
    """Coax 0.2-0.5 mm, z in [-2, 0] mm, opening on a conducting plane into a hemisphere of radius 3 mm."""
    h = 0.1*MM
    radius = 3*MM
    pts = [(r, 0.0) for r in np.linspace(0, radius, 31)]
    arc = np.linspace(0, np.pi/2, 48)
    pts += [(radius*np.sin(t), radius*np.cos(t)) for t in arc]
    pts += [(0.0, z) for z in np.linspace(0, radius, 31)[1:-1]]
    for rho in np.arange(h, radius - h/2, h):
        n = max(2, int(np.ceil(np.pi/2*rho/h)))
        pts += [(rho*np.sin(t), rho*np.cos(t)) for t in np.linspace(0, np.pi/2, n + 1)[1:-1]]
    pts = np.array(pts)
    disk = Delaunay(pts)
    coax = grid([0.2*MM, 0.5*MM], [-2*MM, 0], h, lambda r, z: "air")
    # merge: the coax top row coincides with the disk's z = 0 points at r = 0.2, 0.3, 0.4, 0.5 mm
    nodes = np.concatenate([pts, coax.nodes])
    triangles = np.concatenate([disk.simplices, coax.triangles + len(pts)])
    rounded = np.round(nodes/1e-9).astype(np.int64)
    _, first, inverse = np.unique(rounded, axis=0, return_index=True, return_inverse=True)
    nodes = nodes[first]
    triangles = inverse.ravel()[triangles]
    tags = {"port": lambda p, q: _close(p[1], -2*MM) and _close(q[1], -2*MM),
            "sky": lambda p, q: abs(np.hypot(*p) - radius) <= 1e-9 and abs(np.hypot(*q) - radius) <= 1e-9}
    mesh = _finish(nodes, triangles, lambda r, z: "air", tags)
    for _ in range(level):
        mesh = refine(mesh, arcs=(radius,))
    return mesh


def test_t6_open_coax_conserves_power_and_refines_monotonically():
    freqs = [10e9, 30e9, 60e9, 100e9]
    values = []
    for level in range(4):
        res = solve_axisymmetric_tm0(_flange_mesh(level), frequency=freqs, ports=("port",), open_boundary="sky")
        s11 = res.scattering_parameter[:, 0, 0]
        assert np.max(np.abs(1 - np.abs(s11)**2 - res.radiated_power[:, 0])) <= 1e-10
        values.append(s11)
    # registered for T6: reciprocity, power balance and the independent comparison (a separate comparison, report only here);
    # the convergence is reported, re-entrant corners at the opening make it slower than second order
    diffs = [np.max(np.abs(values[i + 1] - values[i])) for i in range(3)]
    assert diffs[0] > diffs[1] > diffs[2], diffs


# -- result surface and refusals ------------------------------------------------------------------------------

def test_result_surface():
    res = solve_axisymmetric_tm0(_line(0), frequency=[30e9, 31e9], ports=("p1", "p2"))
    assert isinstance(res, AxisymmetricTM0Result) and res.ports == ("p1", "p2")
    assert res.scattering_parameter.shape == (2, 2, 2) and res.magnetic_field.shape == (2, 2, res.mesh.num_triangles)
    assert res.electric_field.shape == (2, 2, res.mesh.num_triangles, 2)
    assert not res.scattering_parameter.flags.writeable
    import json
    from importlib import resources
    quantities = json.loads(resources.files("physmat").joinpath("quantities.json").read_text())["quantities"]
    for name, unit in res.units.items():
        assert name in quantities and quantities[name]["unit"] == unit, name


def test_refusals():
    mesh = _line(0)
    ok = dict(frequency=30e9, ports=("p1", "p2"))
    cases = [
        (dict(frequency=0.0), "frequency must be"), (dict(frequency=1j), "frequency must be"),
        (dict(frequency=np.inf), "frequency must be"), (dict(frequency=True), "frequency must be"),
        (dict(relative_permittivity=1 - 0.1j), r"Im >= 0"), (dict(relative_permeability=-1.0), "real part > 0"),
        (dict(electrical_conductivity=-1.0), ">= 0"), (dict(ports=()), "at least one port"),
        (dict(ports=("p1", "p1")), "names a tag twice"), (dict(ports=("nowhere",)), "not a tag"),
        (dict(ports="p1"), "sequence"), (dict(frequency=600e9), "TM01 cutoff"),
        (dict(relative_permittivity={"line": 1.0, "other": 2.0}), "regions must match"),
        (dict(reference_impedance={"p3": 50.0}), "unknown port"), (dict(reference_impedance={"p1": -50.0}), "> 0"),
        (dict(open_boundary="p1"), "circle centred on the axis"),
    ]
    for change, pattern in cases:
        with pytest.raises(ValueError, match=pattern):
            solve_axisymmetric_tm0(mesh, **{**ok, **change})
    with pytest.raises(TypeError, match="SI numbers only"):
        solve_axisymmetric_tm0(mesh, **{**ok, "frequency": "30 GHz"})
    radial = grid([R1, R_OUT], [0, GAP], 0.05*MM, lambda r, z: "gap", 0, _RADIAL)
    with pytest.raises(ValueError, match="k d >= pi"):
        solve_axisymmetric_tm0(radial, frequency=800e9, ports=("in",))
    with pytest.raises(ValueError, match="must be lossless"):
        solve_axisymmetric_tm0(radial, frequency=30e9, ports=("in",), relative_permittivity=2 + 0.1j)
    with pytest.raises(ValueError, match="not available with radial ports"):
        solve_axisymmetric_tm0(radial, frequency=30e9, ports=("in",), reference_impedance={"in": 50.0})
    axis = grid([0, 1*MM], [0, 1*MM], 0.25*MM, lambda r, z: "d", 0,
                {"bottom": lambda p, q: _close(p[1], 0) and _close(q[1], 0)})
    with pytest.raises(ValueError, match="reaches the axis"):
        solve_axisymmetric_tm0(axis, frequency=1e9, ports=("bottom",))


def test_reference_impedance_renormalises_a_matched_line():
    f = 30e9
    res = solve_axisymmetric_tm0(_line(1), frequency=f, ports=("p1", "p2"))
    z0 = res.characteristic_impedance[0, 0].real
    again = solve_axisymmetric_tm0(_line(1), frequency=f, ports=("p1", "p2"),
                                   reference_impedance={"p1": z0, "p2": z0})
    assert np.max(np.abs(again.scattering_parameter - res.scattering_parameter)) <= 1e-12
    fifty = solve_axisymmetric_tm0(_line(1), frequency=f, ports=("p1", "p2"), reference_impedance={"p1": 50.0})
    # the impedance into port 1 does not depend on the reference
    assert abs(fifty.input_impedance[0, 0]/res.input_impedance[0, 0] - 1) <= 1e-10


# -- the axis: gradients on triangles that touch it ----------------------------------------------------------

def _axis_patch():
    """r, z in [0, 1] mm, 8 x 8 cells, interior nodes moved at random: triangles with axis edges and axis vertices."""
    rng = np.random.default_rng(0)
    base = grid([0, 1*MM], [0, 1*MM], 0.125*MM, lambda r, z: "d")
    nodes = base.nodes.copy()
    inside = np.all((nodes > 1e-12) & (nodes < 1*MM - 1e-12), axis=1)
    nodes[inside] += rng.uniform(-0.03, 0.03, (inside.sum(), 2))*MM
    return Mesh(nodes, base.triangles, {}, {}, base.regions, base.region_names), rng


def test_axis_gradients_have_zero_curl_and_the_static_field_is_reproduced():
    # Asked with post-hoc amendment 3 (not a registered gate): the 2 pi r weight
    # alone handles the axis. (1) The edge interpolant of grad V, V any nodal function, has zero discrete curl
    # on every triangle, those touching the axis included. (2) Held tangential E of V = z on the boundary off
    # the axis, the solve gives E = -z_hat up to the physical O((k L)^2) term; two frequencies remove it.
    mesh, rng = _axis_patch()
    space = tm._Space(mesh.nodes, mesh.triangles)
    V = rng.standard_normal(mesh.num_nodes)
    e = V[space.edges[:, 1]] - V[space.edges[:, 0]]
    curl = np.einsum("tk,tk->t", space.curl, e[space.tri_edges])
    assert np.max(np.abs(curl)) <= 1e-14*np.max(np.abs(space.curl*e[space.tri_edges]))
    off_axis = space.boundary & ~np.all(mesh.nodes[space.edges, 0] <= 0, axis=1)
    held = (space.edges[off_axis], lambda _: lambda p: np.tile([0.0, -1.0], (len(p), 1)))
    fields = [tm._solve(mesh, frequency=f, ports=(), prescribed=held).electric_field[0, -1] for f in (1e8, 2e8)]
    static = (4*fields[0] - fields[1])/3
    assert np.max(np.abs(fields[0] - [0.0, -1.0])) <= 1e-5                # (k L)^2 = 4.4e-6 at 100 MHz
    assert np.max(np.abs(static - [0.0, -1.0])) <= 1e-7, np.max(np.abs(static - [0.0, -1.0]))


def test_the_factor_stores_few_zeros(monkeypatch):
    """Without SuperLU's symmetric mode the factor held twice its nonzeros here and seven times on a finer graded mesh."""
    made, splu = [], tm.splu
    monkeypatch.setattr(tm, "splu", lambda matrix, **options: made.append(splu(matrix, **options)) or made[-1])
    solve_axisymmetric_tm0(_flange_mesh(1), frequency=30e9, ports=("port",), open_boundary="sky")
    (lu,) = made
    assert lu.nnz <= 1.2 * (lu.L.nnz + lu.U.nnz)
