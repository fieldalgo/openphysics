# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases and independent references for galerkin.viscoelastic_flow2d (test support).

The cases and criteria were fixed before the solver's results (pre-registration of 2026-12-23 and its amendment 1,
in the project's private research notes; summarized in docs/packages/galerkin/viscoelastic_flow2d.md).

The steady-shear and planar-extension solutions are written here again from their formulas, independently of
galerkin.viscoelastic_flow2d:

- Plane Poiseuille flow (y from the lower wall, H = 1 m, half-width h = H/2, xi = h - y): the total shear stress is
  G xi exactly whatever the model (G = -dp/dx), and the polymer stress depends only on the local shear rate. For
  Oldroyd-B the velocity is Newtonian with eta_0 = eta_s + eta_p and c = [[1 + 2 W^2, W], [W, 1]], W = lambda gamma.
  For Giesekus the steady-shear conformation is the closed form below (registration survey 3.1), checked in the
  tests against a direct algebraic solve of the steady equations; the shear rate is the root (scipy.optimize.brentq)
  of eta_s gamma + tau_p,xy(gamma) = G xi, and the velocity and flow rate follow by integration by parts in gamma
  with scipy.integrate.quad: u(xi) = (tau_w gamma_w - tau gamma - int_gamma^gamma_w t(g) dg) / G and
  Q = (gamma_w tau_w^2 - int_0^gamma_w t(g)^2 dg) / G^2, t(g) the total shear stress at the rate g.
- Homogeneous planar extension u = (e x, -e y): the constant conformation solves
  -2 lambda e a + (a - 1) + alpha (a - 1)^2 = 0 (and with e -> -e for c_yy); alpha = 0 is Oldroyd-B,
  c_xx = 1 / (1 - 2 lambda e), c_yy = 1 / (1 + 2 lambda e).
"""
import math

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from galerkin.mesh import Mesh
from stokes_cases import box_mesh, p2_points

H = 1.0                         # channel height (m)
HALF = H / 2
LENGTH = H / 2                  # strip length (m): 2 cells along x


# -- steady shear ---------------------------------------------------------------------------------------------------

def oldroyd_b_shear(W):
    """(c_xx, c_xy, c_yy) of steady shear at W = lambda gamma (signed)."""
    W = np.asarray(W, dtype=float)
    return 1.0 + 2.0 * W * W, W, np.ones_like(W)


def giesekus_shear(W, alpha):
    """(c_xx, c_xy, c_yy) of steady Giesekus shear at W = lambda gamma (signed): with
    chi^2 = (sqrt(1 + 16 alpha (1 - alpha) W^2) - 1) / (8 alpha (1 - alpha) W^2), f = (1 - chi) / (1 + (1 - 2 alpha) chi),
    tau_xy / (eta_p gamma) = (1 - f)^2 / (1 + (1 - 2 alpha) f), N1 / (eta_p gamma) = 2 f (1 - alpha f) /
    (alpha W (1 - f)), N2 / (eta_p gamma) = -f / W; c = I + (lambda / eta_p) tau_p. Written as given (the W -> 0
    cancellation of chi is avoided by the identity sqrt(1 + x) - 1 = x / (sqrt(1 + x) + 1))."""
    W = np.asarray(W, dtype=float)
    a = abs(W)
    x = 16 * alpha * (1 - alpha) * a * a
    chi2 = 2.0 / (np.sqrt(1 + x) + 1)
    chi = np.sqrt(chi2)
    f = (1 - chi) / (1 + (1 - 2 * alpha) * chi)
    with np.errstate(invalid="ignore", divide="ignore"):
        n1 = np.where(a > 0, 2 * f * (1 - alpha * f) / (alpha * np.where(a > 0, a, 1) * (1 - f)), 0.0) * a
    cxy = np.sign(W) * a * (1 - f) ** 2 / (1 + (1 - 2 * alpha) * f)
    cyy = 1 - f
    return cyy + n1, cxy, cyy


def giesekus_shear_direct(W, alpha):
    """(c_xx, c_xy, c_yy) by Newton's method on the steady algebraic equations of simple shear, L = [[0, g], [0, 0]],
    -lambda (L c + c L^T) + (c - I) + alpha (c - I)^2 = 0 (lambda g = W), from the Oldroyd-B solution."""
    L = np.array([[0.0, W], [0.0, 0.0]])

    def F(v):
        c = np.array([[v[0], v[1]], [v[1], v[2]]])
        d = c - np.eye(2)
        R = -(L @ c + c @ L.T) + d + alpha * d @ d
        return np.array([R[0, 0], R[0, 1], R[1, 1]])

    v = np.array(oldroyd_b_shear(W), dtype=float)
    for _ in range(60):
        J = np.empty((3, 3))
        for k in range(3):
            e = np.zeros(3)
            e[k] = 1e-7
            J[:, k] = (F(v + e) - F(v - e)) / 2e-7
        step = np.linalg.solve(J, -F(v))
        v = v + step
        if np.max(np.abs(step)) <= 1e-16 * np.max(np.abs(v)):
            break
    return tuple(v)


class Channel:
    """Plane Poiseuille flow of a model at the wall Weissenberg number Wi = lambda gamma_w (lambda = 1 s unless
    given), eta_s = beta, eta_p = 1 - beta (eta_0 = 1 Pa s); alpha = 0 is Oldroyd-B."""

    def __init__(self, Wi, beta=0.59, alpha=0.0, lam=1.0, half=HALF):
        self.Wi, self.beta, self.alpha, self.lam = float(Wi), float(beta), float(alpha), float(lam)
        self.half = float(half)                 # half-width h (m); y from the lower wall
        self.eta_s, self.eta_p = beta, 1.0 - beta
        self.gamma_w = Wi / lam
        self.tau_w = self.stress(self.gamma_w)
        self.G = self.tau_w / self.half

    def conformation_of_rate(self, gamma):
        W = self.lam * np.asarray(gamma, dtype=float)
        return oldroyd_b_shear(W) if self.alpha == 0 else giesekus_shear(W, self.alpha)

    def stress(self, gamma):
        """The total shear stress t(gamma) = eta_s gamma + (eta_p / lambda) c_xy."""
        return self.eta_s * gamma + self.eta_p / self.lam * self.conformation_of_rate(gamma)[1]

    def rate(self, y):
        """gamma = du/dy at the heights y (signed: positive below the centre line)."""
        y = np.atleast_1d(np.asarray(y, dtype=float))
        xi = self.half - y
        if self.alpha == 0:
            return self.G * xi / (self.eta_s + self.eta_p)
        out = np.empty_like(xi)
        stress = self.scalar_stress
        for k, s in enumerate(xi.ravel()):
            tau = self.G * abs(s)
            g = 0.0 if tau == 0 else brentq(lambda g: stress(g) - tau, 0.0, self.gamma_w * (1 + 1e-12),
                                            xtol=1e-300, rtol=4 * np.finfo(float).eps, maxiter=500)
            out.flat[k] = np.sign(s) * g
        return out

    def scalar_stress(self, gamma):
        """stress() for one rate gamma >= 0 in plain floats (the same closed form, for the root search)."""
        a, alpha = self.lam * gamma, self.alpha
        x = 16 * alpha * (1 - alpha) * a * a
        chi = math.sqrt(2.0 / (math.sqrt(1 + x) + 1))
        f = (1 - chi) / (1 + (1 - 2 * alpha) * chi)
        return self.eta_s * gamma + self.eta_p / self.lam * a * (1 - f) ** 2 / (1 + (1 - 2 * alpha) * f)

    def velocity(self, y):
        """u_x at the heights y."""
        y = np.atleast_1d(np.asarray(y, dtype=float))
        xi = np.abs(self.half - y)
        if self.alpha == 0:
            return self.G / (2 * (self.eta_s + self.eta_p)) * (self.half ** 2 - xi ** 2)
        gamma = np.abs(self.rate(y))
        out = np.empty_like(xi)
        for k, (s, g) in enumerate(zip(xi.ravel(), gamma.ravel())):
            integral = quad(self.scalar_stress, g, self.gamma_w, epsabs=0, epsrel=1e-13, limit=400)[0]
            out.flat[k] = (self.tau_w * self.gamma_w - self.G * s * g - integral) / self.G
        return np.where(xi >= self.half, 0.0, out)                        # no slip exactly on the walls

    def flow_rate(self):
        if self.alpha == 0:
            return self.G * (2 * self.half) ** 3 / (12 * (self.eta_s + self.eta_p))
        integral = quad(lambda q: self.scalar_stress(q) ** 2, 0.0, self.gamma_w, epsabs=0, epsrel=1e-13, limit=400)[0]
        return (self.gamma_w * self.tau_w ** 2 - integral) / self.G ** 2

    def normal_stresses(self, y):
        """(N1, N2) = (tau_xx - tau_yy, tau_yy) at the heights y (Pa)."""
        cxx, _cxy, cyy = self.conformation_of_rate(self.rate(y))
        k = self.eta_p / self.lam
        return k * (cxx - cyy), k * (cyy - 1.0)

    def log_conformation(self, y):
        """Psi (K, 2, 2) at the heights y, by the eigen-decomposition of c."""
        cxx, cxy, cyy = self.conformation_of_rate(self.rate(y))
        c = np.stack([np.stack([cxx, cxy], -1), np.stack([cxy, cyy], -1)], -2)
        w, V = np.linalg.eigh(c)
        return V @ (np.log(w)[..., None] * np.swapaxes(V, -1, -2))

    def conditions(self):
        """(prescribed_velocity, traction): the exact velocity at x = 0, no slip on the walls and the exact traction
        sigma n = (G L + N1(y), tau_xy(y)) at x = L (p = -G x + tau_yy, sigma_xx = G x + N1)."""
        inlet = lambda x, y: np.stack([self.velocity(y).reshape(np.shape(y)), 0 * x], -1)          # noqa: E731

        def outlet(x, y):
            shape = np.shape(y)
            n1, _n2 = self.normal_stresses(np.ravel(y))
            return np.stack([self.G * LENGTH + n1.reshape(shape), -self.G * (np.asarray(y) - HALF)], -1)

        return {"left": inlet, "bottom": (0.0, 0.0), "top": (0.0, 0.0)}, {"right": outlet}

    def interpolation_error(self, mesh):
        """e_I: the largest relative P1-interpolation error of the exact Psi on the strip ``mesh``, the max over the
        three components (xx, xy, yy) of max |I_h Psi - Psi| / max |Psi| at the 36 quadrature points of every
        triangle (amendment 2). Psi depends on y only and the vertices lie on the lines y = k / ny, so I_h Psi is
        the linear interpolant in y between the vertex heights."""
        from galerkin.core.quadrature import triangle_product_rule
        bary, _weights = triangle_product_rule()
        y = np.einsum("qa,ta->tq", bary, mesh.nodes[mesh.triangles][..., 1]).ravel()
        heights = np.unique(mesh.nodes[:, 1])
        P, Pq = self.log_conformation(heights), self.log_conformation(y)
        out = 0.0
        for a, b in ((0, 0), (0, 1), (1, 1)):
            exact = Pq[:, a, b]
            top = float(np.max(np.abs(exact)))
            if top == 0.0:
                continue
            out = max(out, float(np.max(np.abs(np.interp(y, heights, P[:, a, b]) - exact))) / top)
        return out


def channel_mesh(ny):
    """[0, H/2] x [0, H], 2 cells along x and ny across (the strip of non_newtonian G3)."""
    return box_mesh(LENGTH, H, 2, ny)


def profile_errors(mesh, result, case):
    """(velocity max error / max velocity over every P2 dof, the nodal (N1, N2) max errors / their max)."""
    pts = p2_points(mesh, result.edges)
    u_ref = case.velocity(pts[:, 1])
    velocity = float(np.max(np.abs(result.velocity[:, 0] - u_ref)) / np.max(np.abs(u_ref)))
    velocity = max(velocity, float(np.max(np.abs(result.velocity[:, 1])) / np.max(np.abs(u_ref))))
    n1, n2 = case.normal_stresses(mesh.nodes[:, 1])
    tau = np.asarray(result.polymer_stress)
    e1 = float(np.max(np.abs(tau[:, 0, 0] - tau[:, 1, 1] - n1)) / np.max(np.abs(n1)))
    e2 = float(np.max(np.abs(tau[:, 1, 1] - n2)) / np.max(np.abs(n2))) if np.max(np.abs(n2)) > 0 else 0.0
    return velocity, e1, e2


# -- planar extension -----------------------------------------------------------------------------------------------

def extension_conformation(lam_e, alpha):
    """(c_xx, c_yy) of steady planar extension at lambda e (alpha = 0: Oldroyd-B)."""
    if alpha == 0:
        return 1.0 / (1.0 - 2.0 * lam_e), 1.0 / (1.0 + 2.0 * lam_e)
    out = []
    for s in (lam_e, -lam_e):                     # alpha d^2 + (1 - 2 s) d - 2 s = 0, d = c - 1, the root near 0
        b, c = 1.0 - 2.0 * s, -2.0 * s
        disc = np.sqrt(b * b - 4 * alpha * c)
        d = 2 * (-c) / (b + disc)                 # = (-b + disc) / (2 alpha), without cancellation
        out.append(1.0 + d)
    return tuple(out)


def patch_mesh(n=4):
    """The unit square [-1/2, 1/2]^2 with n x n alternating-diagonal cells."""
    mesh = box_mesh(1.0, 1.0, n, n)
    return Mesh(mesh.nodes - 0.5, mesh.triangles, mesh.boundary, mesh.boundary_edges, mesh.regions, mesh.region_names)


def patch_conditions(rate):
    """u = (e x, -e y) on the whole boundary; inflow on 'top' and 'bottom'."""
    u = lambda x, y: np.stack([rate * x, -rate * y], -1)            # noqa: E731
    return {t: u for t in ("left", "right", "bottom", "top")}


# -- the confined cylinder (registration section 3) -------------------------------------------------------------------

CYLINDER_RADIUS, CHANNEL_HALF_WIDTH = 1.0, 2.0          # R = 1 m, h = 2 m (R / h = 1/2)
CHANNEL_ENDS = (-15.0, 15.0)                            # length 30 R, cylinder centred at the origin
# level: (size at the cylinder, far size, circle segments); fixed before any cylinder solve
CYLINDER_LEVELS = {"C1": (0.08, 0.5, 80), "C2": (0.03, 0.25, 200), "C3": (0.02, 0.15, 300)}


def cylinder_arrays(level):
    """(nodes, triangles) of the cylinder mesh C1, C2 or C3 by meshine: the channel [-15, 15] x [-2, 2] minus the
    unit disk, sizes graded toward the cylinder (h_c + 0.3 d) and the rear centre line (1.5 h_c + 0.3 |y| + 0.02 x
    for x > 0), capped by the far size; then every triangle whose three vertices carry prescribed velocity (inlet,
    walls, cylinder) split at its centroid."""
    from meshine import Circle, Domain, box_sides, generate, rectangle
    h_c, h_far, segments = CYLINDER_LEVELS[level]
    x0, x1 = CHANNEL_ENDS
    hw, R = CHANNEL_HALF_WIDTH, CYLINDER_RADIUS
    d = Domain(size=h_far)
    d.add_region("fluid", rectangle(x0, -hw, x1, hw), holes=[Circle((0.0, 0.0), R, n=segments)], size=h_far)

    def size(x, y):
        s = np.minimum(h_far, h_c + 0.3 * np.maximum(np.hypot(x, y) - R, 0.0))
        return np.minimum(s, np.where(x > 0, 1.5 * h_c + 0.3 * np.abs(y) + 0.02 * x, h_far))

    sides = box_sides(x0, x1, -hw, hw)
    m = generate(d, lambda mid: "cylinder" if np.hypot(mid[0], mid[1]) < 1.5 * R else sides(mid), size_fn=size,
                 min_angle=28)
    nodes, tri = np.asarray(m.nodes, float), np.asarray(m.triangles, np.int64)
    x, y = nodes[:, 0], nodes[:, 1]
    held = np.isclose(x, x0) | np.isclose(y, -hw) | np.isclose(y, hw) | (np.hypot(x, y) < R + 1e-9)
    out, extra = [], []
    for a, b, c in tri.tolist():
        if held[a] and held[b] and held[c]:
            k = len(nodes) + len(extra)
            extra.append(nodes[[a, b, c]].mean(axis=0))
            out += [(a, b, k), (b, c, k), (c, a, k)]
        else:
            out.append((a, b, c))
    if extra:
        nodes = np.concatenate([nodes, np.array(extra)])
    return nodes, np.array(out, dtype=np.int64)


def array_sha(nodes, triangles):
    """SHA-256 of the (N, 2) little-endian float64 nodes then the (T, 3) little-endian int64 triangles."""
    import hashlib
    h = hashlib.sha256()
    h.update(np.ascontiguousarray(nodes, "<f8").tobytes())
    h.update(np.ascontiguousarray(triangles, "<i8").tobytes())
    return h.hexdigest()


def tagged_mesh(nodes, triangles):
    """The cylinder mesh with boundary edge tags 'inlet', 'outlet', 'bottom', 'top', 'cylinder'."""
    x0, x1 = CHANNEL_ENDS
    t = triangles
    local = np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]])
    _u, inverse, counts = np.unique(np.sort(local, axis=1), axis=0, return_inverse=True, return_counts=True)
    tags = {}
    for a, b in local[counts[inverse.ravel()] == 1].tolist():
        m = 0.5 * (nodes[a] + nodes[b])
        if np.hypot(m[0], m[1]) < 1.5 * CYLINDER_RADIUS:
            name = "cylinder"
        elif np.isclose(m[0], x0):
            name = "inlet"
        elif np.isclose(m[0], x1):
            name = "outlet"
        else:
            name = "bottom" if m[1] < 0 else "top"
        tags.setdefault(name, []).append((a, b))
    edges = {k: np.array(v, dtype=int) for k, v in tags.items()}
    return Mesh(nodes, triangles, {k: np.unique(v) for k, v in edges.items()}, edges,
                np.zeros(len(t), dtype=int), ["fluid"])


def cylinder_conditions(model, eta_s, mean_velocity=1.0):
    """(prescribed_velocity, inflow_conformation): the parabolic inlet with the mean velocity U, no slip on the walls
    and the cylinder, the exact fully developed channel conformation at the inlet; the outlet is traction-free."""
    import galerkin.viscoelastic_flow2d as ve
    hw = CHANNEL_HALF_WIDTH
    if isinstance(model, ve.Giesekus):
        # the fully developed Giesekus profile with the mean velocity U: the wall Weissenberg number by brentq
        beta, lam, alpha = eta_s / (eta_s + model.polymer_viscosity), model.relaxation_time, model.mobility_factor
        assert abs(eta_s + model.polymer_viscosity - 1.0) <= 1e-12, "the cases use eta_0 = 1 Pa s"
        mean = lambda wi: Channel(wi, beta, alpha, lam, half=hw).flow_rate() / (2 * hw) - mean_velocity   # noqa: E731
        hi = 1.0
        while mean(hi) < 0:
            hi *= 2.0
        case = Channel(brentq(mean, 1e-12, hi, xtol=1e-15, rtol=4 * np.finfo(float).eps), beta, alpha, lam, half=hw)
        inlet = lambda x, y: np.stack([case.velocity(np.asarray(y) + hw).reshape(np.shape(y)), 0 * x], -1)  # noqa: E731
    else:
        inlet = lambda x, y: np.stack([1.5 * mean_velocity * (1 - (y / hw) ** 2), 0 * x], -1)     # noqa: E731
    c = ve.channel_inflow_conformation(model, solvent_viscosity=eta_s, width=2 * hw, mean_velocity=mean_velocity,
                                       wall_coordinate=-hw)
    walls = {"inlet": inlet, "bottom": (0.0, 0.0), "top": (0.0, 0.0), "cylinder": (0.0, 0.0)}
    return walls, {"inlet": c}


# -- the planar 4:1 contraction (registration V8) ---------------------------------------------------------------------

CONTRACTION = (0.004, 0.3, 0.08)     # (size at the re-entrant corner, far size, growth); fixed before any V8 solve


def contraction_arrays(scale=1.0, size_factor=1.0):
    """(nodes, triangles) of the half 4:1 contraction: upstream channel [-40 s, 0] x [0, 4], downstream [0, 50 s]
    x [0, 1] (L = 1 the downstream half-width, s = scale; 1.5 for the length check), the symmetry plane y = 0; sizes
    graded to the re-entrant corner (0, 1) (h0 + g r), the salient corner (0, 4) (0.04 + 0.06 r) and the downstream
    channel (0.05 + 0.01 x), capped by the far size; every triangle with three held vertices split at its centroid.
    ``size_factor`` multiplies every size (2 for the coarser mesh of the resolution registration's H2)."""
    from meshine import Domain, generate
    h0, h_far, g = CONTRACTION
    h0, h_far, g = h0 * size_factor, h_far * size_factor, g * size_factor
    xin, xout = -40.0 * scale, 50.0 * scale
    d = Domain(size=h_far)
    d.add_region("fluid", [(xin, 0.0), (xout, 0.0), (xout, 1.0), (0.0, 1.0), (0.0, 4.0), (xin, 4.0)], size=h_far)

    def size(x, y):
        s = np.minimum(h_far, h0 + g * np.hypot(x, y - 1.0))
        s = np.minimum(s, size_factor * (0.04 + 0.06 * np.hypot(x, y - 4.0)))
        return np.minimum(s, np.where(x > 0, size_factor * (0.05 + 0.01 * x), h_far))

    m = generate(d, lambda mid: "boundary", size_fn=size, min_angle=28)
    nodes, tri = np.asarray(m.nodes, float), np.asarray(m.triangles, np.int64)
    x, y = nodes[:, 0], nodes[:, 1]
    held = (np.isclose(x, xin) | np.isclose(y, 4.0) | (np.isclose(x, 0.0) & (y >= 1.0 - 1e-12))
            | (np.isclose(y, 1.0) & (x >= -1e-12)))
    out, extra = [], []
    for a, b, c in tri.tolist():
        if held[a] and held[b] and held[c]:
            k = len(nodes) + len(extra)
            extra.append(nodes[[a, b, c]].mean(axis=0))
            out += [(a, b, k), (b, c, k), (c, a, k)]
        else:
            out.append((a, b, c))
    if extra:
        nodes = np.concatenate([nodes, np.array(extra)])
    return nodes, np.array(out, dtype=np.int64)


def contraction_mesh(nodes, triangles):
    """Tags 'inlet' (x = x_min), 'outlet' (x = x_max), 'symmetry' (y = 0), 'upstream_wall' (y = 4), 'step' (x = 0,
    1 <= y <= 4) and 'downstream_wall' (y = 1, x > 0)."""
    xin, xout = float(nodes[:, 0].min()), float(nodes[:, 0].max())
    t = triangles
    local = np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]])
    _u, inverse, counts = np.unique(np.sort(local, axis=1), axis=0, return_inverse=True, return_counts=True)
    tags = {}
    for a, b in local[counts[inverse.ravel()] == 1].tolist():
        m = 0.5 * (nodes[a] + nodes[b])
        if np.isclose(m[0], xin):
            name = "inlet"
        elif np.isclose(m[0], xout):
            name = "outlet"
        elif np.isclose(m[1], 0.0):
            name = "symmetry"
        elif np.isclose(m[1], 4.0):
            name = "upstream_wall"
        elif np.isclose(m[0], 0.0):
            name = "step"
        else:
            name = "downstream_wall"
        tags.setdefault(name, []).append((a, b))
    edges = {k: np.array(v, dtype=int) for k, v in tags.items()}
    return Mesh(nodes, triangles, {k: np.unique(v) for k, v in edges.items()}, edges,
                np.zeros(len(t), dtype=int), ["fluid"])


def contraction_conditions(model, eta_s):
    """The fully developed Oldroyd-B inlet of the upstream channel (half-width 4, mean velocity 1/4 so the downstream
    mean velocity is 1), no slip on the walls."""
    import galerkin.viscoelastic_flow2d as ve
    inlet = lambda x, y: np.stack([1.5 * 0.25 * (1 - (y / 4.0) ** 2), 0 * x], -1)          # noqa: E731
    c = ve.channel_inflow_conformation(model, solvent_viscosity=eta_s, width=8.0, mean_velocity=0.25,
                                       wall_coordinate=-4.0)
    walls = {"inlet": inlet, "upstream_wall": (0.0, 0.0), "step": (0.0, 0.0), "downstream_wall": (0.0, 0.0)}
    return walls, {"inlet": c}


def vortex_length(mesh, shear, tag, axis, corner):
    """The distance from ``corner`` (along coordinate ``axis``) to the reattachment of the corner vortex: the zero
    of the wall shear stress farthest from the corner (scanning from the far end toward the corner, the first sign
    change; the Moffatt eddies nearer the corner change the sign again), by linear interpolation between edge
    midpoints; None when it does not change sign."""
    edges = np.asarray(mesh.boundary_edges[tag])
    mid = 0.5 * (mesh.nodes[edges[:, 0], axis] + mesh.nodes[edges[:, 1], axis])
    order = np.argsort(-np.abs(mid - corner))
    s, d = np.asarray(shear)[order], np.abs(mid[order] - corner)
    for k in range(len(s) - 1):
        if s[k + 1] == 0 or s[k] * s[k + 1] < 0:
            return float(d[k] + (d[k + 1] - d[k]) * s[k] / (s[k] - s[k + 1]))
    return None
