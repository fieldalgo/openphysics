# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Meshes, references and norms of the pre-registered 3D induction-heating cases (test support).

The cases and criteria were fixed before any code (pre-registration of 2026-12-19 in the project's private
research notes; summarized in docs/packages/galerkin/induction_heating_3d.md).

Meshes (``ring_slab``): a centre node and rings of n_theta = 48 * 2**level nodes at the radii of
``eddy_current_axisymmetric_cases._graded_line`` (the radial grid of the axisymmetric X-E1 meshes), one layer
of height equal to the smallest radial spacing, each prism split into three tetrahedra by the vertex-order rule
(lower-index bottom vertex to higher-index top vertex on every side quad: conforming by construction), exterior
faces wound outward. No mesher
runs, so the mesh is the same on every platform. Faces z0, z1 and side (the outer cylinder).

X-E1 3D: the axisymmetric X-E1 cylinder (a = 1 mm, sigma = 5.8e7 S/m) inside a stranded winding b..c (turn
density n = 2000 /m, so H0 = n I), outer radius 3 mm, all faces natural. Its closed forms are those of
``induction_heating_cases`` (loss density, Lommel loss per length, radial temperature).

W 3D: a wire a = 1 mm (sigma = 5.8e7 S/m) in a return cylinder b = 3 mm, driven between its z0 and z1 faces on
flux walls z0, z1 and side. In exp(-i omega t), k^2 = i omega mu0 sigma, J_z(r) = I k J0(kr) / (2 pi a J1(ka)) and
p = |J_z|^2 / (2 sigma). With J0(conj z) = conj J0(z) the Lommel integral at alpha = k, beta = conj k gives

    I0(s) = int_0^s t |J0(kt)|^2 dt = s Im(k J1(ks) conj J0(ks)) / (omega mu0 sigma)     (s^2 / 2 for small s)

and W(s) = int_0^s p 2 pi t dt = |I|^2 |k|^2 I0(s) / (4 pi a^2 sigma |J1(ka)|^2).

C (sigma(T)): X-E1 3D at mu_r = 1 with sigma(T) = sigma0 / (1 + alpha (T - 300 K)). Reference: the radial problem
-(1/r)(r H'/sigma)' = i omega mu0 H on [0, a], H(a) = n I, regular at 0; p = |H'|^2 / (2 sigma); the heat as in
X-E1; sigma(T(r)) pointwise, solved by Chebyshev collocation on [-a, a] (an odd number of Gauss-Lobatto points,
so r = 0 is not a node) and a fixed point on T. NumPy and SciPy only.
"""
import numpy as np
from scipy.constants import mu_0
from scipy.special import jve, roots_jacobi

import eddy_current_axisymmetric_cases as axisymmetric
import induction_heating_cases as xe1
from galerkin.eddy_current3d import Conductor, StrandedCoil, region_conductivity
from galerkin.magnetostatics3d import curl_current_density
from galerkin.mesh3d import Mesh3D

SIGMA = 5.8e7
CYL = xe1.CYL                                        # a, b, c, outer (m)
TURN_DENSITY = 2000.0                                # n = turns / h of X-E1 (1 turn per 0.5 mm)
CURRENT = xe1.CURRENT                                # 10 A
XE1_CASES = xe1.CASES                                # (mu_r, delta / a)
LEVELS = range(4)
THETA0 = 48
K_CORE, K_OUTSIDE, T_WALL = xe1.K_CYLINDER, xe1.K_OUTSIDE, xe1.T_WALL
WIRE = dict(a=1e-3, b=3e-3, ratio=2.0)               # a / delta = 2
SIGMA_T = dict(alpha=3.9e-3, ratio=0.3, current=30.0)


# -- meshes -------------------------------------------------------------------------------------------------

def ring_slab(radii, breaks, names, n_theta, height):
    """Mesh3D of rings at ``radii`` (radii[0] = 0 is the centre), regions by centroid radius below ``breaks``."""
    rs = np.asarray(radii, dtype=float)
    theta = 2 * np.pi * np.arange(n_theta) / n_theta
    xy = np.concatenate([np.zeros((1, 2))] + [np.column_stack([r * np.cos(theta), r * np.sin(theta)]) for r in rs[1:]])
    n2 = len(xy)
    it = np.arange(n_theta)
    itp = (it + 1) % n_theta

    def nid(ring, i):
        return 1 + (ring - 1) * n_theta + i

    tris = [np.stack([np.zeros(n_theta, dtype=int), nid(1, it), nid(1, itp)], axis=1)]
    for k in range(1, len(rs) - 1):
        p, q, s, t = nid(k, it), nid(k, itp), nid(k + 1, itp), nid(k + 1, it)
        tris += [np.stack([p, q, s], axis=1), np.stack([p, s, t], axis=1)]
    tri = np.sort(np.concatenate(tris), axis=1)
    nodes = np.concatenate([np.column_stack([xy, np.zeros(n2)]), np.column_stack([xy, np.full(n2, height)])])
    i, j, k = tri.T
    tets = np.concatenate([np.stack([i, j, k, k + n2], axis=1), np.stack([i, j, j + n2, k + n2], axis=1),
                           np.stack([i, i + n2, j + n2, k + n2], axis=1)])
    centre = nodes[tets].mean(axis=1)
    regions = np.searchsorted(np.asarray(breaks[:-1]), np.hypot(centre[:, 0], centre[:, 1]))
    local = ((0, 1, 2, 3), (0, 1, 3, 2), (0, 2, 3, 1), (1, 2, 3, 0))          # three face vertices, then the opposite
    faces = np.concatenate([tets[:, list(f[:3])] for f in local])
    opposite = np.concatenate([tets[:, f[3]] for f in local])
    _, inverse, count = np.unique(np.sort(faces, axis=1), axis=0, return_inverse=True, return_counts=True)
    outer = count[inverse.ravel()] == 1
    exterior, inside = faces[outer], opposite[outer]
    a, b, c = (nodes[exterior[:, k]] for k in range(3))
    inward = np.einsum("fd,fd->f", np.cross(b - a, c - a), nodes[inside] - a) > 0
    exterior[inward] = exterior[inward][:, [0, 2, 1]]                      # wound outward (Mesh3D.check)
    zc = nodes[exterior][:, :, 2].mean(axis=1)
    eps = 1e-9 * height
    tags = {"z0": exterior[zc < eps], "z1": exterior[zc > height - eps],
            "side": exterior[(zc >= eps) & (zc <= height - eps)]}
    return Mesh3D(nodes, tets, regions=regions, region_names=list(names), tagged_faces=tags)


def radial_grid(breaks, delta, level):
    return axisymmetric._graded_line(np.array([0.0, *breaks]), delta, level, largest=breaks[0] / 4)


def xe1_mesh(ratio, level):
    """(mesh, radial grid, height) of X-E1 3D at delta / a = ratio."""
    breaks = (CYL["a"], CYL["b"], CYL["c"], CYL["outer"])
    rs = radial_grid(breaks, ratio * CYL["a"], level)
    height = float(np.diff(rs).min())
    mesh = ring_slab(rs, breaks, ("cylinder", "gap", "coil", "outside"), THETA0 * 2 ** level, height)
    return mesh, rs, height


def wire_mesh(level):
    a, b = WIRE["a"], WIRE["b"]
    rs = radial_grid((a, b), a / WIRE["ratio"], level)
    height = float(np.diff(rs).min())
    return ring_slab(rs, (a, b), ("wire", "air"), THETA0 * 2 ** level, height), rs, height


def side_temperature(mesh, value=T_WALL):
    return {int(i): value for i in np.unique(mesh.tagged_faces["side"])}


def winding_field(p, n=TURN_DENSITY, b=CYL["b"], c=CYL["c"]):
    """T = z_hat tau(r) per ampere: n inside b, n (c - r)/(c - b) across the winding, 0 beyond."""
    r = np.hypot(p[:, 0], p[:, 1])
    tau = n * np.clip((c - r) / (c - b), 0.0, 1.0)
    return np.stack([0.0 * tau, 0.0 * tau, tau], axis=1)


def xe1_frequency(mu_r, ratio):
    return xe1.frequency(mu_r, ratio)


def xe1_conductivity(mesh, sigma=SIGMA):
    return region_conductivity(mesh, {"cylinder": sigma})


def xe1_eddy(mesh, mu_r, ratio, sigma=None):
    """Keyword arguments of solve_eddy_current_3d for X-E1 3D (one stranded coil, no walls)."""
    regions = np.asarray(mesh.regions)
    mur = np.where(regions == 0, mu_r, 1.0)
    w = curl_current_density(mesh, winding_field)
    return dict(angular_frequency=2 * np.pi * xe1_frequency(mu_r, ratio),
                electrical_conductivity=xe1_conductivity(mesh) if sigma is None else sigma,
                relative_permeability=mur, stranded_coils=(StrandedCoil(w, 0.0),))


def xe1_thermal(mesh):
    return dict(thermal_conductivity={"cylinder": K_CORE, "gap": K_OUTSIDE, "coil": K_OUTSIDE, "outside": K_OUTSIDE},
                prescribed_temperature=side_temperature(mesh))


def wire_eddy(mesh):
    a = WIRE["a"]
    delta = a / WIRE["ratio"]
    omega = 2 / (mu_0 * SIGMA * delta ** 2)

    def wire_faces(tag):
        f = mesh.tagged_faces[tag]
        r = np.hypot(*mesh.nodes[f].mean(axis=1)[:, :2].T)
        return f[r < a]

    return dict(angular_frequency=omega, electrical_conductivity=region_conductivity(mesh, {"wire": SIGMA}),
                flux_walls=["z0", "z1", "side"], conductors=[Conductor("wire", (wire_faces("z0"), wire_faces("z1")))])


def wire_thermal(mesh):
    return dict(thermal_conductivity={"wire": K_CORE, "air": K_OUTSIDE}, prescribed_temperature=side_temperature(mesh))


# -- closed forms -------------------------------------------------------------------------------------------

def _scaled(order, z, zref, ref_order):
    """J_order(z) / J_ref_order(zref) without overflow."""
    return jve(order, z) / jve(ref_order, zref) * np.exp(np.abs(np.imag(z)) - np.abs(np.imag(zref)))


def _wire_k():
    a = WIRE["a"]
    delta = a / WIRE["ratio"]
    omega = 2 / (mu_0 * SIGMA * delta ** 2)
    return omega, np.sqrt(1j * omega * mu_0 * SIGMA)


def wire_loss_density(r, current=CURRENT):
    """p(r) = |I k J0(kr) / (2 pi a J1(ka))|^2 / (2 sigma), W/m^3 (0 outside the wire)."""
    a = WIRE["a"]
    _, k = _wire_k()
    r = np.asarray(r, dtype=float)
    j = abs(current) * abs(k) * abs(_scaled(0, k * np.minimum(r, a), k * a, 1)) / (2 * np.pi * a)
    return np.where(r <= a, j ** 2 / (2 * SIGMA), 0.0)


def wire_loss_inside(s, current=CURRENT):
    """W(s) in W/m, the Lommel closed form."""
    a = WIRE["a"]
    omega, k = _wire_k()
    s = np.asarray(s, dtype=float)
    ratio = s * np.imag(k * _scaled(1, k * s, k * a, 1) * np.conj(_scaled(0, k * s, k * a, 1))) / (omega * mu_0 * SIGMA)
    return abs(current) ** 2 * abs(k) ** 2 * ratio / (4 * np.pi * a ** 2 * SIGMA)


def wire_loss_from_impedance(current=CURRENT):
    """1/2 Re(Z_int) |I|^2 with Z_int = k J0(ka) / (2 pi a sigma J1(ka)): the loss per length by another route."""
    a = WIRE["a"]
    _, k = _wire_k()
    z = k * _scaled(0, k * a, k * a, 1) / (2 * np.pi * a * SIGMA)
    return 0.5 * z.real * abs(current) ** 2


class RadialTemperature:
    """T(r) = T_D + W(a)/(2 pi k_o) ln(R_o / max(r, a)) + [r < a] int_r^a W(s)/(2 pi k_c s) ds, the inner integral by
    quad (epsrel 1e-13) at 64 Chebyshev points and a Chebyshev interpolant (as induction_heating_cases)."""

    def __init__(self, loss_inside, a, outer, k_core=K_CORE, k_out=K_OUTSIDE, wall=T_WALL, degree=64):
        from scipy.integrate import quad
        self.a, self.outer, self.k_out, self.wall = a, outer, k_out, wall
        self.loss_inside = loss_inside
        x = np.cos(np.pi * (np.arange(degree) + 0.5) / degree)

        def inner(r):
            value, _ = quad(lambda s: float(loss_inside(s)) / (2 * np.pi * k_core * s) if s > 0 else 0.0, r, a,
                            epsabs=0.0, epsrel=1e-13, limit=200)
            return value
        self.inner_direct = inner
        self.series = np.polynomial.chebyshev.Chebyshev.fit(x, [inner(a * (xi + 1) / 2) for xi in x], degree - 1,
                                                            domain=[-1, 1])
        self.outer_rate = float(loss_inside(a))

    def inner(self, r):
        return self.series(2 * np.clip(r, 0, self.a) / self.a - 1)

    def __call__(self, r):
        r = np.asarray(r, dtype=float)
        log = self.outer_rate / (2 * np.pi * self.k_out) * np.log(self.outer / np.maximum(r, self.a))
        return self.wall + log + np.where(r < self.a, self.inner(r), 0.0)


def xe1_temperature(mu_r, ratio):
    return xe1.Temperature(mu_r, ratio)


def wire_temperature():
    return RadialTemperature(wire_loss_inside, WIRE["a"], WIRE["b"])


# -- the 1D sigma(T) reference ------------------------------------------------------------------------------

def _chebyshev(n):
    """Gauss-Lobatto points x_j = cos(pi j / n) and the differentiation matrix (Trefethen, cheb)."""
    x = np.cos(np.pi * np.arange(n + 1) / n)
    c = np.hstack([2.0, np.ones(n - 1), 2.0]) * (-1.0) ** np.arange(n + 1)
    X = np.tile(x, (n + 1, 1)).T
    dX = X - X.T
    D = np.outer(c, 1.0 / c) / (dX + np.eye(n + 1))
    return x, D - np.diag(D.sum(axis=1))


class SigmaTReference:
    """The radial sigma(T) problem of case C by Chebyshev collocation (n odd) and a fixed point on T."""

    def __init__(self, law, *, current, ratio=SIGMA_T["ratio"], n=81, tolerance=1e-12, limit=2000, relaxation=0.5):
        if n % 2 == 0:
            raise ValueError("n must be odd (no node at r = 0)")
        a, outer = CYL["a"], CYL["outer"]
        omega = 2 * np.pi * xe1_frequency(1.0, ratio)
        x, D = _chebyshev(n)
        r = a * x
        Dr = D / a
        h0 = TURN_DENSITY * current
        T = np.full(n + 1, T_WALL)
        boundary = [0, n]
        for _ in range(limit):
            u = 1.0 / law(T)                                     # 1 / sigma at |r|
            A = u[:, None] * (Dr @ Dr) + ((u / r)[:, None] + (Dr @ u)[:, None]) * Dr + 1j * omega * mu_0 * np.eye(n + 1)
            rhs = np.zeros(n + 1, dtype=complex)
            A[boundary] = 0.0
            A[boundary, boundary] = 1.0
            rhs[boundary] = h0
            H = np.linalg.solve(A, rhs)
            J = -(Dr @ H)
            p = 0.5 * u * (J.real ** 2 + J.imag ** 2)
            coef = np.polynomial.chebyshev.chebfit(x, 2 * np.pi * r * p * a, n)          # g(x) dx = 2 pi t p dt
            W_coef = np.polynomial.chebyshev.chebint(coef, lbnd=0.0)
            W = np.polynomial.chebyshev.chebval(x, W_coef)                               # W(|r|): even
            Wa = float(np.polynomial.chebyshev.chebval(1.0, W_coef))
            h_coef = np.polynomial.chebyshev.chebfit(x, W / (2 * np.pi * K_CORE * x), n)  # W(s)/(2 pi k_c s) ds/dx a/a
            F = np.polynomial.chebyshev.chebint(h_coef, lbnd=1.0)                          # int_1^x
            Ta = T_WALL + Wa / (2 * np.pi * K_OUTSIDE) * np.log(outer / a)
            T_new = Ta - np.polynomial.chebyshev.chebval(np.abs(x), F)
            change = np.max(abs(T_new - T))
            if change <= tolerance * np.max(abs(T_new)):
                T = T_new
                break
            T = T + relaxation * (T_new - T)
        else:
            raise RuntimeError("the 1D sigma(T) reference did not converge")
        self.x, self.r, self.W_coef, self.F, self.Ta, self.Wa = x, r, W_coef, F, Ta, Wa
        self.T_nodes, self.p_nodes = T, p
        self.p_coef = np.polynomial.chebyshev.chebfit(x, p, n)
        self.outer, self.a = outer, a

    def loss_inside(self, s):
        return np.polynomial.chebyshev.chebval(np.asarray(s) / self.a, self.W_coef)

    def loss_density(self, r):
        r = np.asarray(r, dtype=float)
        return np.where(r <= self.a, np.polynomial.chebyshev.chebval(np.minimum(r, self.a) / self.a, self.p_coef), 0.0)

    def __call__(self, r):
        r = np.asarray(r, dtype=float)
        inside = self.Ta - np.polynomial.chebyshev.chebval(np.clip(r, 0, self.a) / self.a, self.F)
        outside = T_WALL + self.Wa / (2 * np.pi * K_OUTSIDE) * np.log(self.outer / np.maximum(r, self.a))
        return np.where(r < self.a, inside, outside)


def sigma_law(alpha=SIGMA_T["alpha"], sigma0=SIGMA):
    return lambda T: sigma0 / (1 + alpha * (np.asarray(T) - T_WALL))


# -- quadrature and norms -----------------------------------------------------------------------------------

def _collapsed_rule(n=3):
    """Barycentric points (P, 4) and weights (sum 1) on the unit tetrahedron, exact to degree 2n - 1."""
    xa, wa = roots_jacobi(n, 2.0, 0.0)
    xb, wb = roots_jacobi(n, 1.0, 0.0)
    xc, wc = roots_jacobi(n, 0.0, 0.0)
    a, b, c = (np.meshgrid(xa, xb, xc, indexing="ij"))
    w = np.einsum("i,j,k->ijk", wa, wb, wc).ravel()
    a, b, c = a.ravel(), b.ravel(), c.ravel()
    # Duffy: (a, b, c) in [-1, 1]^3 -> unit tetrahedron coordinates
    z = (1 + a) / 2
    y = (1 + b) / 2 * (1 - z)
    x = (1 + c) / 2 * (1 - z - y)
    lam = np.column_stack([1 - x - y - z, x, y, z])
    return lam, w / w.sum()


_CORNERS = np.eye(4)
_MID = {(i, j): (_CORNERS[i] + _CORNERS[j]) / 2 for i in range(4) for j in range(i + 1, 4)}


def _red(tet):
    """Eight subtetrahedra (barycentric (4, 4) each) of the tetrahedron with barycentric vertices ``tet``."""
    v = list(tet)
    m = {k: (v[k[0]] + v[k[1]]) / 2 for k in _MID}
    corner = [[v[0], m[0, 1], m[0, 2], m[0, 3]], [m[0, 1], v[1], m[1, 2], m[1, 3]],
              [m[0, 2], m[1, 2], v[2], m[2, 3]], [m[0, 3], m[1, 3], m[2, 3], v[3]]]
    octa = [[m[0, 1], m[2, 3], m[0, 2], m[0, 3]], [m[0, 1], m[2, 3], m[0, 3], m[1, 3]],
            [m[0, 1], m[2, 3], m[1, 3], m[1, 2]], [m[0, 1], m[2, 3], m[1, 2], m[0, 2]]]
    return [np.array(t) for t in corner + octa]


def subdivided_rule(levels=2, n=3):
    """The collapsed rule on each of 8**levels subtetrahedra: barycentric points (P, 4) and weights (sum 1)."""
    tets = [np.eye(4)]
    for _ in range(levels):
        tets = [s for t in tets for s in _red(t)]
    lam, w = _collapsed_rule(n)
    points, weights = [], []
    for t in tets:
        volume = abs(np.linalg.det((t[1:] - t[0])[:, 1:]))          # relative to the parent (affine coordinates)
        points.append(lam @ t)
        weights.append(w * volume)
    weights = np.concatenate(weights)
    return np.concatenate(points), weights / weights.sum()


def element_radii(mesh, ids, rule, chunk=4096):
    """Yield (ids chunk, radii (C, P)) of the rule points."""
    lam, _ = rule
    for start in range(0, len(ids), chunk):
        part = ids[start:start + chunk]
        xyz = np.einsum("pa,tad->tpd", lam, mesh.nodes[mesh.tets[part]])
        yield part, np.hypot(xyz[..., 0], xyz[..., 1])


def loss_errors(mesh, q, volumes, density, conductor=0, rule=None):
    """(e_mean, e_L2) over the conductor region, with the element means of ``density`` by ``rule``."""
    rule = rule or subdivided_rule()
    _, w = rule
    ids = np.flatnonzero(np.asarray(mesh.regions) == conductor)
    num_m = den_m = num_l = den_l = 0.0
    for part, r in element_radii(mesh, ids, rule):
        p = density(r)
        mean = p @ w
        v = volumes[part]
        num_m += np.sum(v * (q[part] - mean) ** 2)
        den_m += np.sum(v * mean ** 2)
        num_l += np.sum(v * (((q[part][:, None] - p) ** 2) @ w))
        den_l += np.sum(v * ((p ** 2) @ w))
    return float(np.sqrt(num_m / den_m)), float(np.sqrt(num_l / den_l))


def element_means(mesh, ids, density, rule):
    out = np.empty(len(ids))
    pos = 0
    _, w = rule
    for part, r in element_radii(mesh, ids, rule):
        out[pos:pos + len(part)] = density(r) @ w
        pos += len(part)
    return out


def temperature_errors(mesh, temperature, volumes, exact, conductor=0):
    """(whole L2 / ||T - T_D||, conductor L2 / (|cond|^1/2 (T(0) - T_D)), the same over (T(0) - T(a)),
    nodal max / (T(0) - T_D)), by the degree-5 collapsed rule on every tetrahedron."""
    lam, w = _collapsed_rule(3)
    tets = mesh.tets
    th = np.einsum("pa,ta->tp", lam, temperature[tets])
    xyz = np.einsum("pa,tad->tpd", lam, mesh.nodes[tets])
    te = exact(np.hypot(xyz[..., 0], xyz[..., 1]))
    err2 = ((th - te) ** 2) @ w * volumes
    whole = np.sqrt(err2.sum() / ((((te - T_WALL) ** 2) @ w) * volumes).sum())
    cond = np.asarray(mesh.regions) == conductor
    t0 = float(exact(np.array(0.0)))
    ta = float(exact(np.array(exact.a if hasattr(exact, "a") else CYL["a"])))
    rms = np.sqrt(err2[cond].sum() / volumes[cond].sum())
    nodal = np.max(abs(temperature - exact(np.hypot(mesh.nodes[:, 0], mesh.nodes[:, 1]))))
    return float(whole), float(rms / (t0 - T_WALL)), float(rms / (t0 - ta)), float(nodal / (t0 - T_WALL))


def ring_means(mesh, values, rs):
    """Mean of nodal ``values`` on every ring radius of ``rs`` (the centre included)."""
    r = np.hypot(mesh.nodes[:, 0], mesh.nodes[:, 1])
    index = np.argmin(abs(r[:, None] - np.asarray(rs)[None, :]), axis=1)
    return np.bincount(index, weights=values, minlength=len(rs)) / np.bincount(index, minlength=len(rs))


def observed_order(errors):
    e = np.asarray(errors, dtype=float)
    return np.log2(e[:-1] / e[1:])
