# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Reference values and norms of the pre-registered induction-heating cases (test support).

The cases and criteria were fixed before the results (pre-registration of 2026-12-16 in the
project's private research notes; summarized in docs/packages/galerkin/induction_heating.md).
Geometry X-E1 of eddy_current_axisymmetric_cases: a cylinder of radius a (sigma, mu_c = mu0 mu_r)
inside a long solenoid (winding b..c, N turns per height h), (r, z) in metres, z in [0, h].

Loss density. In exp(-i omega t), k^2 = i omega mu_c sigma, H_z = H0 J0(kr)/J0(ka), H0 = N I/h,
so J_phi = -dH_z/dr = H0 k J1(kr)/J0(ka) and p(r) = |J_phi|^2 / (2 sigma). J_phi comes from
refsol.coil_on_cylinder_fields (an independent derivation); ``loss_density_formula`` writes p
again from the Bessel expression and the tests compare the two.

Loss per unit length inside radius s (closed form). With J1(conj z) = conj J1(z), the Lommel
integral int_0^s t J1(at) J1(bt) dt = s [b J1(as) J1'(bs) - a J1'(as) J1(bs)] / (a^2 - b^2) at
a = k, b = conj k (a^2 - b^2 = 2 i omega mu_c sigma) gives

    I(s) = int_0^s t |J1(kt)|^2 dt = -s Im(k J1'(ks) conj J1(ks)) / (omega mu_c sigma),
    W(s) = int_0^s p 2 pi t dt = pi |H0|^2 |k|^2 I(s) / (sigma |J0(ka)|^2).

Steady radial temperature. r k_th T' = -W(r)/(2 pi), T(R_o) = T_D, k_th = k_c (r < a), k_o (r > a):

    T(r) = T_D + W(a)/(2 pi k_o) ln(R_o/max(r, a)) + [r < a] int_r^a W(s)/(2 pi k_c s) ds.

The last integral is evaluated by scipy.integrate.quad (epsrel 1e-13) at 64 Chebyshev points of
[0, a] and interpolated there by a Chebyshev series (the integrand is analytic); the tests check
the interpolant against direct quad.
"""
import numpy as np
from scipy.constants import mu_0
from scipy.integrate import quad
from scipy.special import jve

from refsol import eddy_current_axisymmetric as reference

import eddy_current_axisymmetric_cases as cases
from galerkin.mesh import Mesh

CYL = cases.CYLINDER
CASES = ((1.0, 0.3), (1.0, 1.0), (100.0, 0.3))           # (mu_r, delta / a)
LEVELS = range(5)
CURRENT = 10.0                                            # A, public phasor
K_CYLINDER, K_OUTSIDE, T_WALL = 50.0, 0.5, 300.0          # W/(m K), W/(m K), K
AIR = {"gap": 0.0, "coil": 0.0, "outside": 0.0}

# 7-point degree-5 rule on the reference triangle (barycentric, weights sum to 1)
BARY = np.array([[1 / 3, 1 / 3, 1 / 3], [0.0597158717, 0.4701420641, 0.4701420641],
                 [0.4701420641, 0.0597158717, 0.4701420641], [0.4701420641, 0.4701420641, 0.0597158717],
                 [0.7974269853, 0.1012865073, 0.1012865073], [0.1012865073, 0.7974269853, 0.1012865073],
                 [0.1012865073, 0.1012865073, 0.7974269853]])
WEIGHTS = np.array([0.225, *[0.1323941527] * 3, *[0.1259391805] * 3])


def frequency(mu_r, ratio):
    return cases.frequency_for(ratio * CYL["a"], mu_r=mu_r)


def eddy_arguments(mu_r):
    return dict(electrical_conductivity={"cylinder": cases.SIGMA, **AIR},
                relative_permeability={"cylinder": mu_r, "gap": 1.0, "coil": 1.0, "outside": 1.0},
                coils={"coil": ("coil", CYL["turns"])})


def thermal_conductivity():
    return {"cylinder": K_CYLINDER, "gap": K_OUTSIDE, "coil": K_OUTSIDE, "outside": K_OUTSIDE}


def mesh(mu_r, ratio, level):
    """cases.cylinder_mesh with the outer boundary r = R_o ('wall') and the top z = h ('top') tagged."""
    base = cases.cylinder_mesh(ratio * CYL["a"], level)
    nodes, tri = base.nodes, base.triangles
    edges = np.sort(np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1)
    unique, count = np.unique(edges, axis=0, return_counts=True)
    exterior = unique[count == 1]
    wall = exterior[np.all(np.isclose(nodes[exterior, 0], CYL["outer"], rtol=0, atol=1e-15), axis=1)]
    top = exterior[np.all(np.isclose(nodes[exterior, 1], CYL["h"], rtol=0, atol=1e-15), axis=1)]
    return Mesh(nodes, tri, {"wall": np.unique(wall), "top": np.unique(top)}, {"wall": wall, "top": top},
                base.regions, list(base.region_names))


def wall_temperature(m):
    return {int(i): T_WALL for i in m.boundary["wall"]}


def element_volume(m):
    return 2 * np.pi * m.areas() * m.nodes[m.triangles, 0].mean(axis=1)


# -- the closed forms --------------------------------------------------------------------------

def _constants(mu_r, ratio):
    f = frequency(mu_r, ratio)
    omega, mu_c, sigma = 2 * np.pi * f, mu_0 * mu_r, cases.SIGMA
    k = np.sqrt(1j * omega * mu_c * sigma)
    h0 = CYL["turns"] * CURRENT / CYL["h"]
    return f, omega, mu_c, sigma, k, h0


def loss_density(r, mu_r, ratio):
    """p(r) in W/m^3 from refsol's J_phi (0 outside the cylinder)."""
    f, *_ = _constants(mu_r, ratio)
    r = np.asarray(r, dtype=float)
    points = np.column_stack([np.minimum(r.ravel(), CYL["a"]), np.zeros(r.size)])
    j = reference.coil_on_cylinder_fields(points, position=(CYL["a"], CYL["b"], CYL["c"]), length=CYL["h"],
                                          electrical_conductivity=cases.SIGMA, frequency=f, current=CURRENT,
                                          relative_permeability=mu_r).current_density
    return np.where(r.ravel() <= CYL["a"], abs(j) ** 2 / (2 * cases.SIGMA), 0.0).reshape(r.shape)


def _scaled(order, z, za):
    """J_order(z) / J0(za) without overflow (jve scales by exp(-|Im|))."""
    return jve(order, z) / jve(0, za) * np.exp(np.abs(np.imag(z)) - np.abs(np.imag(za)))


def loss_density_formula(r, mu_r, ratio):
    """p(r) = |H0|^2 |k|^2 |J1(kr)|^2 / (2 sigma |J0(ka)|^2), written here independently of refsol."""
    _, _, _, sigma, k, h0 = _constants(mu_r, ratio)
    r = np.asarray(r, dtype=float)
    return abs(h0) ** 2 * abs(k) ** 2 * abs(_scaled(1, k * r, k * CYL["a"])) ** 2 / (2 * sigma)


def loss_inside(s, mu_r, ratio):
    """W(s) in W/m: the loss per unit length inside radius s <= a (the Lommel closed form)."""
    _, omega, mu_c, sigma, k, h0 = _constants(mu_r, ratio)
    s = np.asarray(s, dtype=float)
    ka = k * CYL["a"]
    j1 = _scaled(1, k * s, ka)
    with np.errstate(invalid="ignore", divide="ignore"):
        d1 = _scaled(0, k * s, ka) - np.where(s > 0, j1 / (k * np.where(s > 0, s, 1.0)), 0.0)
    integral = -s * np.imag(k * d1 * np.conj(j1)) / (omega * mu_c * sigma)       # I(s) / |J0(ka)|^2
    return np.pi * abs(h0) ** 2 * abs(k) ** 2 * integral / sigma


def loss_per_length_from_impedance(mu_r, ratio):
    """1/2 Re(Z_1) |I|^2 / h: the cylinder's loss per unit length from refsol's coil impedance."""
    f, *_ = _constants(mu_r, ratio)
    z = reference.coil_on_cylinder_impedance(position=(CYL["a"], CYL["b"], CYL["c"]), length=CYL["h"],
                                             electrical_conductivity=cases.SIGMA, frequency=f,
                                             relative_permeability=mu_r)
    return 0.5 * z.resistance * CYL["turns"] ** 2 * abs(CURRENT) ** 2 / CYL["h"]


def inner_rise_direct(r, mu_r, ratio):
    """int_r^a W(s)/(2 pi k_c s) ds by adaptive quadrature."""
    a = CYL["a"]
    value, _ = quad(lambda s: float(loss_inside(s, mu_r, ratio)) / (2 * np.pi * K_CYLINDER * s) if s > 0 else 0.0,
                    r, a, epsabs=0.0, epsrel=1e-13, limit=200)
    return value


class Temperature:
    """T(r) in K of the radial closed form, the inner integral as a Chebyshev interpolant of quad values."""

    def __init__(self, mu_r, ratio, degree=64):
        a = CYL["a"]
        self.mu_r, self.ratio = mu_r, ratio
        x = np.cos(np.pi * (np.arange(degree) + 0.5) / degree)          # Chebyshev points of the first kind
        values = [inner_rise_direct(a * (xi + 1) / 2, mu_r, ratio) for xi in x]
        self.series = np.polynomial.chebyshev.Chebyshev.fit(x, values, degree - 1, domain=[-1, 1])
        self.outer_rate = float(loss_inside(a, mu_r, ratio))           # W(a), W/m

    def inner(self, r):
        a = CYL["a"]
        return self.series(2 * np.clip(r, 0, a) / a - 1)

    def __call__(self, r):
        a, ro = CYL["a"], CYL["outer"]
        r = np.asarray(r, dtype=float)
        log = self.outer_rate / (2 * np.pi * K_OUTSIDE) * np.log(ro / np.maximum(r, a))
        return T_WALL + log + np.where(r < a, self.inner(r), 0.0)


# -- norms --------------------------------------------------------------------------------------

def quadrature_points(m, ids, bary=BARY):
    return np.einsum("qa,tad->tqd", bary, m.nodes[m.triangles[ids]])


def _subdivided_rule(pieces=4):
    """BARY/WEIGHTS on each of pieces^2 subtriangles, as barycentric points and weights."""
    points, weights = [], []
    for i in range(pieces):
        for j in range(pieces - i):
            corners = [[(i, j), (i + 1, j), (i, j + 1)]]
            if i + j < pieces - 1:
                corners.append([(i + 1, j), (i + 1, j + 1), (i, j + 1)])
            for tri in corners:
                v = np.array(tri, dtype=float) / pieces                      # (3, 2) in (l1, l2)
                lam12 = BARY @ v                                             # sub-rule points (l1, l2)
                points.append(np.column_stack([1 - lam12.sum(axis=1), lam12]))
                weights.append(WEIGHTS / pieces ** 2)
    return np.concatenate(points), np.concatenate(weights)


def element_mean_exact(m, ids, mu_r, ratio):
    """p_bar_e = int_e p 2 pi r dS / int_e 2 pi r dS on the elements ids (4 x 4 subtriangles, 7 points each)."""
    bary, weights = _subdivided_rule()
    points = quadrature_points(m, ids, bary)
    r = points[..., 0]
    p = loss_density(r, mu_r, ratio)
    return (p * r * weights).sum(axis=1) / (r * weights).sum(axis=1)


def loss_errors(m, q, mu_r, ratio):
    """(e_mean, e_L2) of the registration over the cylinder."""
    ids = np.flatnonzero(np.asarray(m.regions) == 0)
    volume = element_volume(m)[ids]
    pbar = element_mean_exact(m, ids, mu_r, ratio)
    e_mean = np.sqrt(np.sum(volume * (q[ids] - pbar) ** 2) / np.sum(volume * pbar ** 2))
    points = quadrature_points(m, ids)
    r = points[..., 0]
    p = loss_density(r, mu_r, ratio)
    w = 2 * np.pi * r * WEIGHTS * m.areas()[ids][:, None]
    e_l2 = np.sqrt(np.sum(w * (q[ids][:, None] - p) ** 2) / np.sum(w * p ** 2))
    return float(e_mean), float(e_l2)


def temperature_errors(m, temperature, exact):
    """(whole-domain L2 relative, cylinder L2 relative to T(0) - T(a), nodal max relative to T(0) - T_D)."""
    a = CYL["a"]
    t = m.triangles
    th = np.einsum("qa,ta->tq", BARY, temperature[t])
    r = np.einsum("qa,ta->tq", BARY, m.nodes[t, 0])
    w = 2 * np.pi * r * WEIGHTS * m.areas()[:, None]
    te = exact(r)
    whole = np.sqrt(np.sum(w * (th - te) ** 2) / np.sum(w * (te - T_WALL) ** 2))
    cyl = np.asarray(m.regions) == 0
    span = float(exact(np.array(0.0)) - exact(np.array(a)))
    cylinder = np.sqrt(np.sum(w[cyl] * (th[cyl] - te[cyl]) ** 2) / np.sum(w[cyl])) / span
    nodal = np.max(abs(temperature - exact(m.nodes[:, 0]))) / float(exact(np.array(0.0)) - T_WALL)
    return float(whole), float(cylinder), float(nodal)


def observed_order(errors):
    e = np.asarray(errors, dtype=float)
    return np.log2(e[:-1] / e[1:])
