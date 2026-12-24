# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Meshes and reference values of the pre-registered axisymmetric eddy-current cases (test support).

Cases and criteria were fixed before the solver's results (pre-registration of 2026-12-07;
summarized in docs/packages/galerkin/eddy_current_axisymmetric.md).
Coordinates (r, z) in metres. Each ``level`` halves every mesh size. The judging reference values
are refsol.eddy_current_axisymmetric's (an independent derivation), returned here in
exp(+i omega t) (R + i omega L); the public solver values are their complex conjugates. This
file's own derivations (``derived_*``) agree with refsol to 2.6e-15 and are kept as a cross-check.

X-E1, an infinite cylinder (radius a, mu_c, sigma) in the uniform axial field of a long
solenoid: the winding b < r < c of height h carries N turns, H = H0 = N I / h for a < r < b,
H = H0 (c - r)/(c - b) in the winding and 0 outside; in the cylinder H_z = H0 J0(kr)/J0(ka),
k^2 = -i omega mu_c sigma. With the flux Phi(r) inside radius r, A_phi = Phi / (2 pi r), and the
coil voltage V = i omega (N/S) int A 2 pi r dS = i omega N/(c - b) int_b^c Phi dr, so

    Z = i omega N^2 / (h (c - b)) [(c - b)(Phi_a + mu0 pi (b^2 - a^2))
                                    + 2 pi mu0 / (c - b) int_b^c G(r) dr],
    Phi_a = 2 pi a mu_c J1(ka) / (k J0(ka)),   G(r) = c (r^2 - b^2)/2 - (r^3 - b^3)/3.

``cylinder_potential`` gives the A_phi(r) behind it, which tests check against the governing
equation and interface conditions by finite differences.
"""
import functools

import numpy as np
from scipy.constants import mu_0
from scipy.special import jve

from refsol import eddy_current_axisymmetric as reference

from eddy_current_cases import _graded_line, tensor_mesh
from galerkin.mesh import Mesh

SIGMA = 5.8e7
CYLINDER = dict(a=1e-3, b=2e-3, c=2.2e-3, outer=3e-3, h=0.5e-3, turns=1.0)


def frequency_for(delta, *, mu_r=1.0, sigma=SIGMA):
    return 1.0 / (np.pi * mu_0 * mu_r * sigma * delta ** 2)


# -- X-E1 --------------------------------------------------------------------------------------

def cylinder_mesh(delta, level, *, a=1e-3, b=2e-3, c=2.2e-3, outer=3e-3, h=0.5e-3, nz0=2):
    """Regions 'cylinder' (r < a), 'gap' (a..b), 'coil' (b..c), 'outside' (c..outer); z in [0, h]."""
    rs = _graded_line(np.array([0.0, a, b, c, outer]), delta, level, largest=a / 4)
    zs = np.linspace(0.0, h, nz0 * 2 ** level + 1)
    nodes, triangles, regions = tensor_mesh(rs, zs, lambda r, z: np.digitize(r, [a, b, c]))
    return Mesh(nodes, triangles, {}, None, regions, ["cylinder", "gap", "coil", "outside"])


def _k(f, mu_r, sigma):
    return np.sqrt(-1j * 2 * np.pi * f * mu_0 * mu_r * sigma)


def derived_cylinder_impedance(f, *, mu_r=1.0, sigma=SIGMA, a=1e-3, b=2e-3, c=2.2e-3, h=0.5e-3, turns=1.0, **_):
    """X-E1 coil impedance (Ohm, exp(+i omega t)) of the winding b..c of height h around the cylinder."""
    omega = 2 * np.pi * f
    mu_c = mu_0 * mu_r
    if f == 0:
        phi_a = mu_c * np.pi * a ** 2
    else:
        k = _k(f, mu_r, sigma)
        phi_a = 2 * np.pi * a * mu_c * jve(1, k * a) / (k * jve(0, k * a))
    g = c / 2 * ((c ** 3 - b ** 3) / 3 - b ** 2 * (c - b)) - ((c ** 4 - b ** 4) / 4 - b ** 3 * (c - b)) / 3
    flux = (c - b) * (phi_a + mu_0 * np.pi * (b ** 2 - a ** 2)) + 2 * np.pi * mu_0 / (c - b) * g
    linkage = turns ** 2 / (h * (c - b)) * flux
    return 1j * omega * linkage, linkage


def cylinder_potential(r, f, *, mu_r=1.0, sigma=SIGMA, a=1e-3, b=2e-3, c=2.2e-3, h=0.5e-3, turns=1.0,
                       current=1.0, **_):
    """A_phi(r) of X-E1 (exp(+i omega t)), Wb/m, for the coil current ``current``."""
    r = np.asarray(r, dtype=float)
    h0 = turns * current / h
    mu_c = mu_0 * mu_r
    k = _k(f, mu_r, sigma)
    ratio = lambda x: jve(1, k * x) / jve(0, k * a) * np.exp(np.abs(np.imag(k * x)) - np.abs(np.imag(k * a)))  # noqa: E731
    phi_a = 2 * np.pi * a * mu_c * h0 * jve(1, k * a) / (k * jve(0, k * a))
    inside = mu_c * h0 * ratio(np.minimum(r, a)) / k                     # A = mu_c H0 J1(kr)/(k J0(ka))
    gap = (phi_a + mu_0 * h0 * np.pi * (np.clip(r, a, b) ** 2 - a ** 2))
    rr = np.clip(r, b, c)
    winding = gap + 2 * np.pi * mu_0 * h0 / (c - b) * (c * (rr ** 2 - b ** 2) / 2 - (rr ** 3 - b ** 3) / 3)
    flux = np.where(r <= a, 2 * np.pi * r * inside, np.where(r <= b, gap, winding))
    return flux / (2 * np.pi * np.where(r > 0, r, 1.0)) * (r > 0)


# -- X-E3 --------------------------------------------------------------------------------------

def square_mesh(level, n0=8):
    """The unit square (r, z) in [0, 1]^2, uniform, region 'body'; boundary nodes off the axis 'wall'."""
    xs = np.linspace(0.0, 1.0, n0 * 2 ** level + 1)
    nodes, triangles, regions = tensor_mesh(xs, xs, lambda r, z: np.zeros(r.shape, dtype=int))
    wall = np.flatnonzero((nodes[:, 0] == 1.0) | (nodes[:, 1] == 0.0) | (nodes[:, 1] == 1.0))
    return Mesh(nodes, triangles, {"wall": wall}, None, regions, ["body"])


def manufactured_source(omega, sigma=1.0):
    """J (public exp(-i omega t)) for A = r(1 - r) sin(pi z): nu (3 + pi^2 r (1 - r)) sin(pi z) - i omega sigma A.

    In the kernel (exp(+i omega t)) the operator is -nu (A_rr + A_r/r - A/r^2 + A_zz) + i omega sigma A,
    and -nu (A_rr + A_r/r - A/r^2 + A_zz) = nu (3 + pi^2 r (1 - r)) sin(pi z); the public source is
    its conjugate."""
    nu = 1.0 / mu_0

    def source(r, z):
        s = np.sin(np.pi * z)
        return nu * (3 + np.pi ** 2 * r * (1 - r)) * s - 1j * omega * sigma * r * (1 - r) * s
    return source


def manufactured_exact(r, z):
    return r * (1 - r) * np.sin(np.pi * z)


def manufactured_energy():
    """1/4 int nu |curl A|^2 2 pi r dr dz with B_r = -dA/dz, B_z = dA/dr + A/r = (2 - 3r) sin(pi z)."""
    nu = 1.0 / mu_0
    # int_0^1 sin^2 = int_0^1 cos^2 = 1/2
    radial = 0.5 * (np.pi ** 2 * (1 / 4 - 2 / 5 + 1 / 6)) + 0.5 * (2 - 4 + 9 / 4)
    # int r (r(1-r))^2 pi^2 dr = pi^2 (1/4 - 2/5 + 1/6); int r (2 - 3r)^2 dr = 2 - 4 + 9/4
    return 0.25 * nu * 2 * np.pi * radial


def observed_order(errors):
    e = np.abs(np.asarray(errors, dtype=float))
    return np.log2(e[:-1] / e[1:])


def richardson(values, order=2.0):
    v = np.asarray(values)
    return v[-1] + (v[-1] - v[-2]) / (2 ** order - 1)


# -- X-E2: coil over a plate -------------------------------------------------------------------
#
# Source grade: secondary transcription. Dodd and Deeds (1968; ORNL-TM-1987, Eqn 115) were not
# read; their coil-over-two-layers impedance is taken as transcribed in LLNL-TR-830542
# (Lehman et al., 2021, OSTI 1838597), Eqs. (1), (6), (8), e^{j omega t}, one permeability mu in
# every layer. It is used as a criterion only where it agrees, to 1e-10, with the reflection
# coefficient derived independently here (``plate_reflection``: continuity of A and dA/dz at
# the plate faces, solved as a linear system for each alpha).

COIL = dict(r1=2e-3, r2=4e-3, l1=0.5e-3, l2=2.5e-3, turns=100)
PLATE_SIGMA = 3.5e7
_GAUSS20 = np.polynomial.legendre.leggauss(20)


def _bessel_moment(alpha, r1, r2):
    """I(r2, r1, alpha) = int_{alpha r1}^{alpha r2} x J1(x) dx, by 20 Gauss points on every piece of length up to 2."""
    return np.array([_bessel_moment_at(float(a), r1, r2) for a in np.atleast_1d(alpha)])


@functools.lru_cache(maxsize=200_000)          # the real and the imaginary part, and both reflections, ask for the same alpha
def _bessel_moment_at(alpha, r1, r2):
    from scipy.special import j1
    x, w = _GAUSS20
    ends = np.linspace(alpha * r1, alpha * r2, int(np.ceil(alpha * (r2 - r1) / 2)) + 1)
    half = np.diff(ends)[:, None] / 2
    points = ends[:-1, None] + half * (x + 1)
    return float(np.sum(half * w * points * j1(points)))


def plate_reflection(alpha, omega, *, sigma, thickness):
    """Gamma(alpha) of a nonmagnetic plate -thickness < z < 0 (thickness None: half-space) in air:
    A = e^{alpha z} + Gamma e^{-alpha z} above, solved from continuity of A and dA/dz (exp(+i omega t))."""
    out = []
    for a in np.atleast_1d(alpha):
        a1 = np.sqrt(a ** 2 + 1j * omega * mu_0 * sigma)
        if thickness is None:            # unknowns Gamma, B (A = B e^{a1 z} below)
            m = np.array([[1, -1], [-a, -a1]], dtype=complex)
            rhs = np.array([-1, -a], dtype=complex)
            out.append(np.linalg.solve(m, rhs)[0])
            continue
        c = thickness
        # unknowns Gamma, B, C, D: A = B e^{a1 z} + C e^{-a1 z} in the plate, D e^{a z} below
        # (each scaled so no exponential overflows: B' = B, C' = C e^{a1 c}, D' = D e^{-a c})
        e = np.exp(-a1 * c)
        m = np.array([[1, -1, -e, 0],
                      [-a, -a1, a1 * e, 0],
                      [0, e, 1, -1],
                      [0, a1 * e, -a1, -a]], dtype=complex)
        rhs = np.array([-1, -a, 0, 0], dtype=complex)
        out.append(np.linalg.solve(m, rhs)[0])
    return np.array(out)


def llnl_reflection(alpha, omega, *, sigma, thickness):
    """The reflection ratio of LLNL-TR-830542 Eq. (1) (thickness c, air below: alpha_2 = alpha) and
    Eq. (6) (half-space): ((a + a1)(a1 - a2) + (a - a1)(a2 + a1) e^{2 a1 c}) /
    ((a - a1)(a1 - a2) + (a + a1)(a2 + a1) e^{2 a1 c}); (a - a1)/(a + a1)."""
    a = np.atleast_1d(np.asarray(alpha, dtype=float))
    a1 = np.sqrt(a ** 2 + 1j * omega * mu_0 * sigma)
    if thickness is None:
        return (a - a1) / (a + a1)
    a2 = a
    # divided through by e^{2 a1 c} to stay finite
    g = np.exp(-2 * a1 * thickness)
    return ((a + a1) * (a1 - a2) * g + (a - a1) * (a2 + a1)) / ((a - a1) * (a1 - a2) * g + (a + a1) * (a2 + a1))


def derived_plate_impedance_change(f, *, sigma=PLATE_SIGMA, thickness, reflection=plate_reflection,
                           r1=2e-3, r2=4e-3, l1=0.5e-3, l2=2.5e-3, turns=100):
    """Delta Z (Ohm, exp(+i omega t)) of the plate: j omega pi mu0 N^2 / ((l2-l1)^2 (r2-r1)^2)
    int I^2 / alpha^6 (e^{-alpha l1} - e^{-alpha l2})^2 Gamma(alpha) d alpha (LLNL Eq. (1) without its
    air part, whose reflection bracket e^{-2 a l2} + e^{-2 a l1} - 2 e^{-a (l2 + l1)} is this square)."""
    from scipy.integrate import quad
    omega = 2 * np.pi * f

    def integrand(a, part):
        value = (_bessel_moment(a, r1, r2)[0] ** 2 / a ** 6 * (np.exp(-a * l1) - np.exp(-a * l2)) ** 2
                 * reflection(a, omega, sigma=sigma, thickness=thickness)[0])
        return value.real if part == 0 else value.imag

    top = 80.0 / l1                           # e^{-2 alpha l1} < 1e-69 beyond
    edges = np.concatenate([[0.0], np.geomspace(1.0 / r2, top, 40)])
    total = 0j
    for lo, hi in zip(edges[:-1], edges[1:]):
        re = quad(integrand, lo, hi, args=(0,), epsabs=0, epsrel=1e-12, limit=200)[0]
        im = quad(integrand, lo, hi, args=(1,), epsabs=0, epsrel=1e-12, limit=200)[0]
        total += re + 1j * im
    return 1j * omega * np.pi * mu_0 * turns ** 2 / ((l2 - l1) ** 2 * (r2 - r1) ** 2) * total


def plate_mesh(delta, level, *, thickness=1e-3, box=40e-3, r1=2e-3, r2=4e-3, l1=0.5e-3, l2=2.5e-3, **_):
    """X-E2: regions 'coil' (r1..r2, l1..l2), 'plate' (-thickness..0; None: down to the box) and 'air',
    in the box r < box, |z| < box whose far sides are boundary 'box' (A = 0)."""
    bottom = -box
    zb = [bottom, 0.0, l1, l2, box] + ([] if thickness is None else [-thickness])
    rs = _graded_line(np.array([0.0, r1, r2, box]), delta, level, largest=box / 8)
    zs = _graded_line(np.array(sorted(zb)), delta, level, largest=box / 8)

    def region_of(r, z):
        out = np.full(r.shape, 2)
        out[(r > r1) & (r < r2) & (z > l1) & (z < l2)] = 0
        low = bottom if thickness is None else -thickness
        out[(z < 0) & (z > low)] = 1
        return out

    nodes, triangles, regions = tensor_mesh(rs, zs, region_of)
    far = np.flatnonzero(np.isclose(nodes[:, 0], box, rtol=0, atol=1e-15)
                         | np.isclose(np.abs(nodes[:, 1]), box, rtol=0, atol=1e-15))
    return Mesh(nodes, triangles, {"box": far}, None, regions, ["coil", "plate", "air"])


# -- judging references: refsol.eddy_current_axisymmetric ---------------------------------------

def cylinder_impedance(f, *, mu_r=1.0, sigma=SIGMA, a=1e-3, b=2e-3, c=2.2e-3, h=0.5e-3, turns=1.0, **_):
    """X-E1 coil impedance (Ohm, exp(+i omega t)) and, for reference, the 0 Hz-style linkage slot (None)."""
    z = reference.coil_on_cylinder_impedance(position=(a, b, c), length=h, electrical_conductivity=sigma,
                                             frequency=f, relative_permeability=mu_r)
    return turns ** 2 * np.conj(z.impedance), None


def plate_impedance_change(f, *, sigma=PLATE_SIGMA, thickness, mu_r=1.0, r1=2e-3, r2=4e-3, l1=0.5e-3, l2=2.5e-3,
                           turns=100, reflection=None):
    """X-E2 Delta Z (Ohm, exp(+i omega t)) of the plate from refsol; ``reflection`` selects this file's
    derivation instead (``plate_reflection`` or ``llnl_reflection``)."""
    if reflection is not None:
        return derived_plate_impedance_change(f, sigma=sigma, thickness=thickness, reflection=reflection,
                                              r1=r1, r2=r2, l1=l1, l2=l2, turns=turns)
    if thickness is None:
        layers = dict(thickness=[], electrical_conductivity=[sigma], relative_permeability=mu_r)
    else:
        layers = dict(thickness=[thickness], electrical_conductivity=[sigma, 0.0], relative_permeability=[mu_r, 1.0])
    z = reference.coil_above_plate_impedance(position=(r1, r2), length=(l1, l2), frequency=f, **layers)
    return turns ** 2 * np.conj(z.impedance_change)
