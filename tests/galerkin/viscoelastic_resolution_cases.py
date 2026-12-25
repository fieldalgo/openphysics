# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases and references for the resolution warning of galerkin.viscoelastic_flow2d (test support).

The cases, the classes and the threshold rule were fixed before any indicator value was computed (pre-registration
of 2026-12-24, v2.1, in the project's private research notes; summarized in docs/packages/galerkin/viscoelastic_flow2d.md,
section Resolution). Choices the registration left open, fixed here before the first run:

- Turning cylinders: the inner cylinder (radius r_i = 1 m) turns at Omega = 1 rad/s, the outer one (r_o) is held;
  beta = eta_s / eta_0 = 0.5, eta_0 = 1 Pa s. Wi = lambda gamma_N with gamma_N = 2 r_o^2 Omega / (r_o^2 - r_i^2), the
  Newtonian shear rate at the inner wall (for Oldroyd-B the largest shear rate of the flow).
- Annulus meshes "nr x nt": nr cells across the gap and nt around, the vertices on circles, each cell split into two
  triangles along the same diagonal ("right"), or along alternating diagonals ("alternating").

Couette flow is viscometric, so the polymer stress depends only on the local shear rate gamma = r d(u_theta / r)/dr,
with the flow direction e_theta and the gradient direction e_r: c = [[c_ff, c_fg], [c_fg, c_gg]] of steady shear at
W = lambda gamma (viscoelastic_flow2d_cases.oldroyd_b_shear, giesekus_shear). For Oldroyd-B the velocity is the
Newtonian one, u_theta = a r + b / r. For Giesekus the shear stress is S / r^2 (torque balance); gamma(r) is the root
(scipy.optimize.brentq) of eta_s gamma + (eta_p / lambda) c_fg(lambda gamma) = S / r^2, and S is the root of
int_{r_i}^{r_o} gamma / r dr = -Omega (scipy.integrate.quad), u_theta(r) = r int_r^{r_o} -gamma / s ds.
"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

import viscoelastic_flow2d_cases as vc
from galerkin.mesh import Mesh

MUST_WARN, MUST_STAY_SILENT = 0.10, 0.02          # e_tau classes (registration section 3)
BETA = 0.5
OMEGA = 1.0
CORNER, CORNER_RADIUS = (0.0, 1.0), 0.25          # the re-entrant corner of the 4:1 contraction and the disc left out


def spectral_norm(m):
    m = np.asarray(m, dtype=float)
    a, b, c = m[..., 0, 0], 0.5 * (m[..., 0, 1] + m[..., 1, 0]), m[..., 1, 1]
    return np.abs(0.5 * (a + c)) + np.hypot(0.5 * (a - c), b)


def e_tau(tau, reference, keep=None):
    """max over the kept nodes |tau - tau_ref| / max over the kept nodes |tau_ref| (spectral norm)."""
    keep = np.ones(len(tau), dtype=bool) if keep is None else keep
    return float(np.max(spectral_norm(tau[keep] - reference[keep])) / np.max(spectral_norm(reference[keep])))


def n1_error(tau, reference, keep=None):
    keep = np.ones(len(tau), dtype=bool) if keep is None else keep
    n1, r1 = tau[keep, 0, 0] - tau[keep, 1, 1], reference[keep, 0, 0] - reference[keep, 1, 1]
    return float(np.max(np.abs(n1 - r1)) / np.max(np.abs(r1)))


def outside_corner(nodes):
    return np.hypot(nodes[:, 0] - CORNER[0], nodes[:, 1] - CORNER[1]) > CORNER_RADIUS


# -- annulus --------------------------------------------------------------------------------------------------------

def annulus_mesh(nr, nt, r_out, r_in=1.0, diagonals="right"):
    """Tags 'inner' and 'outer'."""
    r = np.linspace(r_in, r_out, nr + 1)
    t = 2 * np.pi * np.arange(nt) / nt
    R, T = np.meshgrid(r, t, indexing="ij")
    nodes = np.stack([(R * np.cos(T)).ravel(), (R * np.sin(T)).ravel()], axis=1)
    i, j = np.meshgrid(np.arange(nr), np.arange(nt), indexing="ij")
    n00 = (i * nt + j).ravel()
    n01 = (i * nt + (j + 1) % nt).ravel()
    n10, n11 = n00 + nt, n01 + nt
    if diagonals == "right":
        flip = np.zeros(len(n00), dtype=bool)
    elif diagonals == "alternating":
        flip = ((i + j) % 2).ravel().astype(bool)
    else:
        raise ValueError(diagonals)
    t1 = np.where(flip[:, None], np.stack([n00, n10, n01], 1), np.stack([n00, n10, n11], 1))
    t2 = np.where(flip[:, None], np.stack([n10, n11, n01], 1), np.stack([n00, n11, n01], 1))
    triangles = np.concatenate([t1, t2])
    inner = np.stack([np.arange(nt), (np.arange(nt) + 1) % nt], 1)
    outer = inner + nr * nt
    edges = {"inner": inner, "outer": outer[:, ::-1]}
    return Mesh(nodes, triangles, {k: np.unique(v) for k, v in edges.items()}, edges,
                np.zeros(len(triangles), dtype=int), ["fluid"])


class Couette:
    """Steady flow between the cylinders r_i = 1 and r_o, the inner one turning at OMEGA (see the module docstring)."""

    def __init__(self, Wi, r_out, alpha=0.0, beta=BETA, r_in=1.0):
        self.Wi, self.r_in, self.r_out, self.alpha = float(Wi), float(r_in), float(r_out), float(alpha)
        self.eta_s, self.eta_p = beta, 1.0 - beta
        self.gamma_N = 2 * r_out ** 2 * OMEGA / (r_out ** 2 - r_in ** 2)
        self.lam = self.Wi / self.gamma_N
        if self.alpha > 0:
            self.S = brentq(lambda S: self._spin(S) + OMEGA, -50 * self._newtonian_S(), 0.0, xtol=1e-15,
                            rtol=4 * np.finfo(float).eps, maxiter=500)

    def _newtonian_S(self):
        return 2 * (self.eta_s + self.eta_p) * OMEGA * self.r_in ** 2 * self.r_out ** 2 / (self.r_out ** 2 -
                                                                                         self.r_in ** 2)

    def _shear(self, W):
        return vc.oldroyd_b_shear(W) if self.alpha == 0 else vc.giesekus_shear(W, self.alpha)

    def _total(self, g):
        return self.eta_s * g + self.eta_p / self.lam * float(self._shear(self.lam * g)[1])

    def _rate_of_stress(self, s):
        if s == 0:
            return 0.0
        top = abs(s) / self.eta_s
        g = brentq(lambda g: self._total(g) - abs(s), 0.0, top, xtol=1e-300, rtol=4 * np.finfo(float).eps,
                   maxiter=500)
        return np.sign(s) * g

    def _spin(self, S):
        return quad(lambda r: self._rate_of_stress(S / r ** 2) / r, self.r_in, self.r_out, epsabs=0, epsrel=1e-13,
                    limit=200)[0]

    def rate(self, r):
        """gamma(r) = r d(u_theta / r)/dr (negative: the angular speed falls outward)."""
        r = np.asarray(r, dtype=float)
        if self.alpha == 0:
            b = OMEGA * self.r_in ** 2 * self.r_out ** 2 / (self.r_out ** 2 - self.r_in ** 2)
            return -2 * b / r ** 2
        return np.vectorize(lambda s: self._rate_of_stress(self.S / s ** 2))(r)

    def polymer_stress(self, nodes):
        """(N, 2, 2) tau_p at the points ``nodes`` (Cartesian)."""
        x, y = np.asarray(nodes, dtype=float).T
        r = np.hypot(x, y)
        cff, cfg, cgg = self._shear(self.lam * self.rate(r))
        k = self.eta_p / self.lam
        local = k * np.stack([np.stack([cff - 1, cfg], -1), np.stack([cfg, cgg - 1], -1)], -2)
        e_t = np.stack([-y / r, x / r], -1)
        e_r = np.stack([x / r, y / r], -1)
        Q = np.stack([e_t, e_r], -1)                                    # columns: flow, gradient
        return Q @ local @ np.swapaxes(Q, -1, -2)

    def model(self):
        import galerkin.viscoelastic_flow2d as ve
        if self.alpha == 0:
            return ve.OldroydB(polymer_viscosity=self.eta_p, relaxation_time=self.lam)
        return ve.Giesekus(polymer_viscosity=self.eta_p, relaxation_time=self.lam, mobility_factor=self.alpha)

    def conditions(self):
        return {"inner": lambda x, y: OMEGA * np.stack([-np.asarray(y), np.asarray(x)], -1), "outer": (0.0, 0.0)}


# -- moving a P1 field between meshes --------------------------------------------------------------------------------

def transfer(nodes, triangles, field, points, candidates=16):
    """The P1 interpolant of ``field`` (N, ...) on (nodes, triangles) at ``points`` (M, 2): in the triangle that
    contains the point, or for points just outside (a curved boundary drawn with other chords) in the candidate with
    the largest smallest barycentric coordinate, extrapolated linearly."""
    from scipy.spatial import cKDTree
    p = nodes[triangles]
    centre = p.mean(axis=1)
    _d, near = cKDTree(centre).query(points, k=candidates)
    a, b, c = p[near, 0], p[near, 1], p[near, 2]                       # (M, K, 2)
    v0, v1, v2 = b - a, c - a, points[:, None, :] - a
    det = v0[..., 0] * v1[..., 1] - v0[..., 1] * v1[..., 0]
    l1 = (v2[..., 0] * v1[..., 1] - v2[..., 1] * v1[..., 0]) / det
    l2 = (v0[..., 0] * v2[..., 1] - v0[..., 1] * v2[..., 0]) / det
    bary = np.stack([1 - l1 - l2, l1, l2], -1)
    best = np.argmax(bary.min(axis=-1), axis=1)
    rows = np.arange(len(points))
    tri = triangles[near[rows, best]]
    weights = bary[rows, best]
    field = np.asarray(field, dtype=float)
    return np.einsum("ma,ma...->m...", weights, field[tri])


# -- the runs --------------------------------------------------------------------------------------------------------

def solve(mesh, model, eta_s, walls, traction=None, inflow=None, symmetry=(), initial=None):
    """(result, held inflow vertices, ViscoelasticResolutionWarnings raised) of one solve."""
    import warnings
    import galerkin.viscoelastic_flow2d as ve
    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always")
        system, record, x, history, converged = ve._solve(
            mesh, model=model, solvent_viscosity=eta_s, mass_density=0.0, prescribed_velocity=walls,
            traction=traction, inflow_conformation=inflow, initial_state=initial, symmetry=symmetry)
        result = ve._result(system, record, x, history, converged, list(walls))
    found = [w for w in seen if issubclass(w.category, ve.ViscoelasticResolutionWarning)]
    return result, system.inflow_vertices, found


def channel_run(Wi, ny, alpha=0.0):
    """K1: (mesh, result, warnings, exact tau_p at the nodes)."""
    import galerkin.viscoelastic_flow2d as ve
    case = vc.Channel(Wi, beta=BETA, alpha=alpha)
    mesh = vc.channel_mesh(ny)
    walls, traction = case.conditions()
    model = (ve.OldroydB(polymer_viscosity=case.eta_p, relaxation_time=case.lam) if alpha == 0 else
             ve.Giesekus(polymer_viscosity=case.eta_p, relaxation_time=case.lam, mobility_factor=alpha))
    inflow = ve.channel_inflow_conformation(model, solvent_viscosity=case.eta_s, width=vc.H,
                                            mean_velocity=case.flow_rate() / vc.H)
    result, _held, found = solve(mesh, model, case.eta_s, walls, traction, {"left": inflow})
    cxx, cxy, cyy = case.conformation_of_rate(case.rate(mesh.nodes[:, 1]))
    k = case.eta_p / case.lam
    return mesh, result, found, k * np.stack([np.stack([cxx - 1, cxy], -1), np.stack([cxy, cyy - 1], -1)], -2)


def couette_run(Wi, r_out, n, diagonals="right", alpha=0.0):
    """K2, H1: (mesh, result, warnings, exact tau_p at the nodes) on the annulus n x 8n."""
    case = Couette(Wi, r_out, alpha=alpha)
    mesh = annulus_mesh(n, 8 * n, r_out, diagonals=diagonals)
    result, _held, found = solve(mesh, case.model(), case.eta_s, case.conditions())
    return mesh, result, found, case.polymer_stress(mesh.nodes)


def classify(error):
    return "must warn" if error >= MUST_WARN else ("silent" if error <= MUST_STAY_SILENT else "between")


def check(key, mesh, result, found, reference, record_property, pinned, keep=None):
    """One registered run: e_tau, N1 error and the largest indicator within 2 % of the first run (pinned), the same
    class, and the warning exactly when the largest B_w reaches the threshold."""
    import galerkin.viscoelastic_flow2d as ve
    import galerkin._viscoelastic_resolution as vr
    tau = np.asarray(result.polymer_stress)
    error, n1 = e_tau(tau, reference, keep), n1_error(tau, reference, keep)
    indicator = np.asarray(result.resolution_indicator)
    largest = float(np.max(indicator if keep is None else np.where(keep, indicator, 0.0)))
    if keep is not None:          # the corner rule: w from the largest |tau_p| outside the disc
        size = vr.spectral_norm(tau)
        largest = float(np.max(np.where(keep, indicator * np.max(size) / np.max(size[keep]), 0.0)))
    for name, value in (("e_tau", error), ("n1_error", n1), ("largest_B_w", largest), ("warned", bool(found))):
        record_property(name, value)
    print(key, "e_tau", error, "N1", n1, "largest B_w", largest, "warned", bool(found), flush=True)
    p_error, p_n1, p_largest, _p_a = pinned[key]
    assert abs(error - p_error) <= 0.02 * p_error and abs(n1 - p_n1) <= 0.02 * p_n1, (error, n1)
    assert abs(largest - p_largest) <= 0.02 * p_largest, largest
    assert classify(error) == classify(p_error)
    if keep is None:
        assert bool(found) == (largest >= ve.RESOLUTION_THRESHOLD), (largest, found)
    return error, largest


def threshold_rule(table, name=2):
    """(s, q, t, silent runs that warn, silent runs) of the registered rule on ``table`` (pinned values)."""
    import math
    warn = [v[name] for v in table.values() if v[0] >= MUST_WARN]
    silent = [v[name] for v in table.values() if v[0] <= MUST_STAY_SILENT]
    s, q = min(warn), max(silent)
    t = math.sqrt(s * q) if s > q else s
    e = math.floor(math.log10(t)) - 1
    t = math.floor(round(t / 10 ** e, 9)) * 10 ** e
    return s, q, t, sum(v >= t for v in silent), len(silent)
CALIBRATION = {  # (set, model, alpha, Wi, mesh): (e_tau, N1 error, largest B_w, largest A_w); first run 2026-12-24
    ('K1', 'oldroyd_b', 0.0, 0.5, 'ny 4'): (0.0207, 0.04341, 0.1015, 0.3358),
    ('K1', 'oldroyd_b', 0.0, 0.5, 'ny 8'): (0.005322, 0.01141, 0.06145, 0.1701),
    ('K1', 'oldroyd_b', 0.0, 0.5, 'ny 16'): (0.00133, 0.002865, 0.03254, 0.08546),
    ('K1', 'oldroyd_b', 0.0, 0.5, 'ny 32'): (0.0003323, 0.0007171, 0.01683, 0.04282),
    ('K1', 'oldroyd_b', 0.0, 2.0, 'ny 4'): (0.09294, 0.09405, 0.3611, 1.26),
    ('K1', 'oldroyd_b', 0.0, 2.0, 'ny 8'): (0.0152, 0.01522, 0.184, 0.5251),
    ('K1', 'oldroyd_b', 0.0, 2.0, 'ny 16'): (0.003091, 0.003139, 0.09544, 0.2457),
    ('K1', 'oldroyd_b', 0.0, 2.0, 'ny 32'): (0.0007167, 0.0007075, 0.05121, 0.1195),
    ('K1', 'oldroyd_b', 0.0, 4.0, 'ny 4'): (0.1252, 0.1254, 0.4882, 1.543),
    ('K1', 'oldroyd_b', 0.0, 4.0, 'ny 8'): (0.01892, 0.01824, 0.2721, 0.5914),
    ('K1', 'oldroyd_b', 0.0, 4.0, 'ny 16'): (0.003462, 0.003441, 0.132, 0.2708),
    ('K1', 'oldroyd_b', 0.0, 4.0, 'ny 32'): (0.001047, 0.001045, 0.07072, 0.1307),
    ('K1', 'oldroyd_b', 0.0, 8.0, 'ny 4'): (0.1054, 0.1035, 0.7867, 1.526),
    ('K1', 'oldroyd_b', 0.0, 8.0, 'ny 8'): (0.02185, 0.0205, 0.3555, 0.6031),
    ('K1', 'oldroyd_b', 0.0, 8.0, 'ny 16'): (0.003992, 0.003859, 0.1448, 0.2744),
    ('K1', 'oldroyd_b', 0.0, 8.0, 'ny 32'): (0.00107, 0.001049, 0.08617, 0.1313),
    ('K1', 'giesekus', 0.3, 2.0, 'ny 4'): (0.07217, 0.06949, 0.4116, 0.6333),
    ('K1', 'giesekus', 0.3, 2.0, 'ny 16'): (0.002485, 0.003236, 0.08431, 0.1179),
    ('K1', 'giesekus', 0.3, 8.0, 'ny 4'): (0.05185, 0.05167, 1.319, 0.9402),
    ('K1', 'giesekus', 0.3, 8.0, 'ny 16'): (0.002437, 0.003295, 0.2882, 0.1532),
    ('K2', 'oldroyd_b', 0.0, 0.27, '6 x 48 right'): (0.02435, 0.02158, 0.08462, 0.1143),
    ('K2', 'oldroyd_b', 0.0, 0.27, '12 x 96 right'): (0.007213, 0.006408, 0.03089, 0.065),
    ('K2', 'oldroyd_b', 0.0, 2.7, '6 x 48 right'): (0.1391, 0.1384, 0.4293, 0.718),
    ('K2', 'oldroyd_b', 0.0, 2.7, '12 x 96 right'): (0.04173, 0.04187, 0.15, 0.4168),
    ('K2', 'oldroyd_b', 0.0, 8.0, '6 x 48 right'): (0.335, 0.3372, 0.8257, 0.9019),
    ('K2', 'oldroyd_b', 0.0, 8.0, '12 x 96 right'): (0.1196, 0.1198, 0.2708, 0.4925),
    ('K3', 'oldroyd_b', 0.0, 0.3, 'C1'): (0.1887, 0.1739, 0.4606, 1.315),
    ('K3', 'oldroyd_b', 0.0, 0.3, 'C2'): (0.07893, 0.07738, 0.2886, 0.9951),
    ('K3', 'oldroyd_b', 0.0, 0.6, 'C1'): (0.3272, 0.2919, 0.5757, 1.306),
    ('K3', 'oldroyd_b', 0.0, 0.6, 'C2'): (0.1154, 0.1158, 0.3576, 1.076),
}
HELD_OUT = {  # the same for H1 and H2, judged with the fixed t
    ('H1', 'oldroyd_b', 0.0, 1.5, '6 x 48 right'): (0.2169, 0.2075, 0.6651, 0.7552),
    ('H1', 'oldroyd_b', 0.0, 1.5, '6 x 48 alternating'): (0.2155, 0.2016, 0.7617, 0.7736),
    ('H1', 'oldroyd_b', 0.0, 1.5, '12 x 96 right'): (0.07352, 0.07161, 0.2227, 0.493),
    ('H1', 'oldroyd_b', 0.0, 1.5, '12 x 96 alternating'): (0.07447, 0.07026, 0.2467, 0.4986),
    ('H1', 'oldroyd_b', 0.0, 5.0, '6 x 48 right'): (0.5026, 0.4973, 1.09, 0.8527),
    ('H1', 'oldroyd_b', 0.0, 5.0, '6 x 48 alternating'): (0.4938, 0.4875, 1.035, 0.9007),
    ('H1', 'oldroyd_b', 0.0, 5.0, '12 x 96 right'): (0.208, 0.2071, 0.4144, 0.5416),
    ('H1', 'oldroyd_b', 0.0, 5.0, '12 x 96 alternating'): (0.2094, 0.2082, 0.3998, 0.571),
    ('H1', 'giesekus', 0.5, 5.0, '12 x 96 right'): (0.04168, 0.0394, 0.3117, 0.2985),
    ('H1', 'giesekus', 0.5, 5.0, '12 x 96 alternating'): (0.04718, 0.04196, 0.3035, 0.3035),
}


def cylinder_runs(Wi, record_property):
    """K3 at one Wi: C1 and C2 against C3, each solved from the solver's start. Also G3: the indicator costs at most
    1 % of the C3 solve."""
    import time
    import galerkin._viscoelastic_resolution as vr
    import galerkin.viscoelastic_flow2d as ve
    import test_viscoelastic_flow2d_cylinder as cyl
    out = {}
    for level in ("C3", "C1", "C2"):
        mesh = cyl.cylinder_mesh(level)
        model = ve.OldroydB(polymer_viscosity=cyl.ETA_P, relaxation_time=Wi)
        walls, inflow = vc.cylinder_conditions(model, cyl.ETA_S)
        start = time.perf_counter()
        result, held, found = solve(mesh, model, cyl.ETA_S, walls, None, inflow)
        out[level] = (mesh, result, held, found, time.perf_counter() - start)
    mesh, result, held, _found, seconds = out["C3"]
    start = time.perf_counter()
    vr.indicators(mesh.nodes, mesh.triangles, result.log_conformation, result.polymer_stress, excluded=held,
                  names=("B_w",))
    cost = time.perf_counter() - start
    record_property("indicator_share_of_c3_solve", cost / seconds)
    print("G3: indicator", cost, "s, C3 solve", seconds, "s", flush=True)
    assert cost <= 0.01 * seconds
    reference = np.asarray(result.polymer_stress)
    for level in ("C1", "C2"):
        m, r, _held, found, _seconds = out[level]
        ref = transfer(mesh.nodes, mesh.triangles, reference, m.nodes)
        check(("K3", "oldroyd_b", 0.0, Wi, level), m, r, found, ref, record_property, CALIBRATION)
