# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Surface radiation in a closed 2D cavity with one convex obstacle, and between two open convex bodies.

O1 closure, reciprocity and the obstacle's faces not seeing each other (concentric and eccentric
regular polygons). O3 (the shadowed pairs against an independent direct double integral) is
test_thermal_enclosure_obstacle_direct.py. O4 conduction in a heated cylinder radiating across a gap to a cooled annulus against the
closed form. O5 conservation, balance, Newton order and emissivity 0. The 16-point rule of the
visible-interval integral against 32 points. Refusals. O2 (Howell closed forms through the view-factor
reference module) is pending until that module lands; O6 (scikit-fem) is test_crosscheck_skfem_thermal_enclosure_obstacle.py.
"""

import numpy as np
import pytest
from scipy.constants import Stefan_Boltzmann as SIGMA
from scipy.integrate import quad
from scipy.optimize import brentq

from galerkin import _view_factors_2d as vf2d
from galerkin.mesh import Mesh, annulus_mesh, disk_mesh
from galerkin.thermal import solve_steady_heat
from test_thermal_enclosure_radiation import two_blocks

CYL = dict(r1=0.03, r2=0.05, r3=0.08, k1=5.0, k2=2.0, Q=2e5, T_out=300.0, eps1=0.6, eps2=0.8)


def cylinders(n_theta, n_r, shift=0.0, r1=CYL["r1"], r2=CYL["r2"], r3=CYL["r3"]):
    """A disk (radius r1, centre moved by ``shift`` along x) inside an annulus r2..r3: two components.

    Tags: 'disk' (the disk's outline, the obstacle), 'ring_in' (the cavity wall), 'ring_out'."""
    d, a = disk_mesh([r1], [n_r], n_theta), annulus_mesh(r2, r3, n_r, n_theta)
    nodes = d.nodes.copy()
    nodes[:, 0] += shift
    off = d.num_nodes
    mesh = Mesh(np.vstack([nodes, a.nodes]), np.vstack([d.triangles, a.triangles + off]), boundary={},
                regions=np.r_[np.zeros(len(d.triangles), int), np.ones(len(a.triangles), int)],
                region_names=["disk", "ring"])
    mesh.boundary_edges = {"disk": np.asarray(d.boundary_edges["outer"]),
                           "ring_in": np.asarray(a.boundary_edges["inner"]) + off,
                           "ring_out": np.asarray(a.boundary_edges["outer"]) + off}
    return mesh, off


def solve_cylinders(mesh, eps1=CYL["eps1"], eps2=CYL["eps2"], Q=CYL["Q"], **extra):
    out = {int(i): CYL["T_out"] for i in np.unique(mesh.boundary_edges["ring_out"])}
    return solve_steady_heat(mesh, thermal_conductivity={"disk": CYL["k1"], "ring": CYL["k2"]},
                             prescribed_temperature=out, heat_source_density={"disk": Q, "ring": 0.0},
                             enclosure_radiation={"surfaces": {"disk": eps1, "ring_in": eps2},
                                                  "ambient_temperature": None}, **extra)


def _geometry(mesh, res):
    e = np.asarray(res.enclosure_edges)
    a, b = mesh.nodes[e[:, 0]], mesh.nodes[e[:, 1]]
    normal = np.c_[-(b - a)[:, 1], (b - a)[:, 0]]
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    obstacle = np.isin(e[:, 0], np.unique(mesh.boundary_edges["disk"]))
    return a, b, normal, np.linalg.norm(b - a, axis=1), obstacle


# --- O1: closure, reciprocity, obstacle faces --------------------------------------------------------

@pytest.mark.parametrize("n", [16, 64, 256])
@pytest.mark.parametrize("eccentric", [False, True])
def test_o1_closure_reciprocity_and_obstacle_faces(n, eccentric):
    shift = 0.3 * (CYL["r2"] - CYL["r1"]) if eccentric else 0.0
    mesh, _ = cylinders(n, 1, shift)
    res = solve_cylinders(mesh)
    F = np.asarray(res.view_factor)
    _a, _b, _n, L, obstacle = _geometry(mesh, res)
    assert np.max(np.abs(F.sum(axis=1) - 1)) <= 1e-12
    LF = L[:, None] * F
    assert np.max(np.abs(LF - LF.T)) / L.max() <= 1e-12
    assert np.all(F[np.ix_(obstacle, obstacle)] == 0.0)
    if not eccentric:                                # every obstacle patch sees only the wall: F21 = P1/P2
        P1, P2 = L[obstacle].sum(), L[~obstacle].sum()
        assert abs(F[np.ix_(~obstacle, obstacle)].sum(axis=1).mean() - P1 / P2) <= 1e-12


# --- O3: an independent direct double integral with a visibility indicator --------------------------

def _blocked(x, y, V):
    """Whether the open segments x-y (y: (k, 2)) pass through the interior of convex polygon V (CCW).

    Liang-Barsky clipping of each segment against the polygon's half-planes."""
    y = np.atleast_2d(y)
    d = y - x
    lo, hi = np.zeros(len(y)), np.ones(len(y))
    for k in range(len(V)):
        p, q = V[k], V[(k + 1) % len(V)]
        inward = np.array([-(q - p)[1], (q - p)[0]])
        num, den = np.dot(x - p, inward), d @ inward
        with np.errstate(divide="ignore", invalid="ignore"):
            t = -num / den
        lo = np.where(den > 0, np.maximum(lo, t), lo)
        hi = np.where(den < 0, np.minimum(hi, t), hi)
        if num <= 0:
            hi = np.where(den == 0, -1.0, hi)                     # parallel and outside this side
    return hi - lo > 1e-12


class Reference:
    """L_i F_ij by quadrature of cos_i cos_j / (2 r) over the mutually visible part of i x j."""

    SAMPLES = 129

    def __init__(self, a, b, normal, V, epsabs, on_obstacle=()):
        self.a, self.b, self.n, self.V, self.epsabs = a, b, normal, V, epsabs
        self.on_obstacle = set(on_obstacle)          # patches on V: a convex body never blocks its own sides,
                                                     # and a ray from its boundary only grazes it (round-off)

    def visible(self, i, j, x, s):
        s = np.atleast_1d(s)
        y = self.a[j] + s[:, None] * (self.b[j] - self.a[j])
        v = ((y - x) @ self.n[i] > 0) & ((x - y) @ self.n[j] > 0)
        if self.V is not None and not ({i, j} & self.on_obstacle):
            v &= ~_blocked(x, y, self.V)
        return v

    def transitions(self, i, j, x):
        s = np.linspace(0, 1, self.SAMPLES)
        v = self.visible(i, j, x, s)
        cuts = []
        for k in np.flatnonzero(v[:-1] != v[1:]):
            lo, hi = s[k], s[k + 1]
            while hi - lo > 1e-15:
                mid = 0.5 * (lo + hi)
                if self.visible(i, j, x, mid)[0] == v[k]:
                    lo = mid
                else:
                    hi = mid
            cuts.append(0.5 * (lo + hi))
        return np.r_[0.0, cuts, 1.0], bool(v[0])

    def inner(self, i, j, x):
        knots, first = self.transitions(i, j, x)
        Lj, total = np.linalg.norm(self.b[j] - self.a[j]), 0.0

        def kernel(s):
            d = self.a[j] + s * (self.b[j] - self.a[j]) - x
            r = np.linalg.norm(d)
            return np.dot(d, self.n[i]) * -np.dot(d, self.n[j]) / (2 * r ** 3) * Lj
        for k in range(len(knots) - 1):
            if (k % 2 == 0) == first:
                total += quad(kernel, knots[k], knots[k + 1], epsabs=self.epsabs, epsrel=0, limit=200)[0]
        return total

    def signature(self, i, j, x):
        knots, first = self.transitions(i, j, x)
        return len(knots), first

    def pair(self, i, j):
        Li = np.linalg.norm(self.b[i] - self.a[i])
        point = lambda t: self.a[i] + t * (self.b[i] - self.a[i])
        t = np.linspace(0, 1, 513)
        sig = [self.signature(i, j, point(u)) for u in t]
        knots = [0.0]
        for k in range(len(t) - 1):
            if sig[k] != sig[k + 1]:
                lo, hi = t[k], t[k + 1]
                while hi - lo > 1e-15:
                    mid = 0.5 * (lo + hi)
                    if self.signature(i, j, point(mid)) == sig[k]:
                        lo = mid
                    else:
                        hi = mid
                knots.append(0.5 * (lo + hi))
        knots.append(1.0)
        return sum(quad(lambda u: self.inner(i, j, point(u)), knots[k], knots[k + 1], epsabs=self.epsabs,
                        epsrel=0, limit=200)[0] for k in range(len(knots) - 1)) * Li


def _shadow_pairs(a, b, normal, V, F_clear):
    """Wall pairs that face each other and whose hull meets the obstacle (shadowed or partly visible)."""
    n, pairs = len(a), []
    for i in range(n):
        for j in range(n):
            if i != j and F_clear[i, j] > 0:
                hit = vf2d._hull_hits(a[i:i + 1], b[i:i + 1], a[j:j + 1], b[j:j + 1], V, 0.0)[0]
                if hit:
                    pairs.append((i, j))
    return pairs


def o3_case():
    """A 28-gon wall around an eccentric 6-gon obstacle: 276 wall pairs shadowed or partly visible."""
    theta = np.linspace(0, 2 * np.pi, 29)[:-1]
    W = np.c_[0.05 * np.cos(theta), 0.05 * np.sin(theta)]
    phi = np.linspace(0, 2 * np.pi, 7)[:-1] + 0.2
    V = np.c_[0.012 + 0.018 * np.cos(phi), -0.004 + 0.018 * np.sin(phi)]
    a = np.vstack([W, V[::-1]])
    b = np.vstack([np.roll(W, -1, axis=0), np.roll(V[::-1], -1, axis=0)])
    normal = np.c_[-(b - a)[:, 1], (b - a)[:, 0]]
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    body = np.r_[-np.ones(28, int), np.zeros(6, int)]
    return a, b, normal, body, V


def test_method_16_against_32_points():
    for shift in (0.0, 0.3 * (CYL["r2"] - CYL["r1"])):
        mesh, _ = cylinders(64, 1, shift)
        res = solve_cylinders(mesh)
        a, b, normal, _L, obstacle = _geometry(mesh, res)
        body = np.where(obstacle, 0, -1)
        V = np.unique(np.vstack([a[obstacle]]), axis=0)
        V = V[np.argsort(np.arctan2(*(V - V.mean(axis=0)).T[::-1]))]
        F16 = vf2d.view_factors(a, b, normal, body, (V, 0), points=16)
        F32 = vf2d.view_factors(a, b, normal, body, (V, 0), points=32)
        assert np.max(np.abs(F16 - F32)) <= 1e-13


@pytest.mark.parametrize("gap", [1e-3, 1e-6, 1e-9, 1e-12])
def test_obstacle_vertex_close_to_the_wall(gap):
    """Added after the results (사후): a square obstacle whose corner comes within ``gap`` of a flat side
    of a square wall. Closure, reciprocity and 16 against 32 points hold however close it comes."""
    c = np.cos(np.pi / 4)
    W = np.array([[0.05, 0], [0, 0.05], [-0.05, 0], [0, -0.05]]) @ np.array([[c, c], [-c, c]])
    V = np.array([[0.02, 0], [0, 0.02], [-0.02, 0], [0, -0.02]]) + [0.05 * c - 0.02 - gap, 0]
    a = np.vstack([W, V[::-1]])
    b = np.vstack([np.roll(W, -1, axis=0), np.roll(V[::-1], -1, axis=0)])
    normal = np.c_[-(b - a)[:, 1], (b - a)[:, 0]]
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    body = np.r_[-np.ones(4, int), np.zeros(4, int)]
    F16 = vf2d.view_factors(a, b, normal, body, (V, 0), points=16)
    F32 = vf2d.view_factors(a, b, normal, body, (V, 0), points=32)
    L = np.linalg.norm(b - a, axis=1)
    assert np.max(np.abs(F16.sum(axis=1) - 1)) <= 1e-12
    assert np.max(np.abs(L[:, None] * F16 - (L[:, None] * F16).T)) / L.max() <= 1e-12
    assert np.max(np.abs(F16 - F32)) <= 1e-13


# --- O4: concentric cylinders, conduction coupled through the gap ------------------------------------

def cylinders_exact():
    c = CYL
    T2 = c["T_out"] + c["Q"] * np.pi * c["r1"] ** 2 * np.log(c["r3"] / c["r2"]) / (2 * np.pi * c["k2"])
    resistance = 1 / c["eps1"] + (c["r1"] / c["r2"]) * (1 / c["eps2"] - 1)
    T1 = brentq(lambda T: c["Q"] * np.pi * c["r1"] ** 2
                - 2 * np.pi * c["r1"] * SIGMA * (T ** 4 - T2 ** 4) / resistance, T2, 5000, xtol=1e-13, rtol=1e-15)
    return dict(centre=T1 + c["Q"] * c["r1"] ** 2 / (4 * c["k1"]), T1=T1, T2=T2, heat=c["Q"] * np.pi * c["r1"] ** 2)


def _o4(n_theta):
    mesh, off = cylinders(n_theta, n_theta // 8)
    res = solve_cylinders(mesh)
    T = res.temperature
    rise = cylinders_exact()["centre"] - CYL["T_out"]
    centre = np.argmin(np.linalg.norm(mesh.nodes[:off], axis=1))
    exact = cylinders_exact()
    return np.array([(T[centre] - exact["centre"]) / rise,
                     (T[np.unique(mesh.boundary_edges["disk"])].mean() - exact["T1"]) / rise,
                     (T[np.unique(mesh.boundary_edges["ring_in"])].mean() - exact["T2"]) / rise,
                     (np.sum(res.outward_radiative_heat_rate_per_depth[:off]) - exact["heat"]) / exact["heat"]])


def test_o4_concentric_cylinders_against_the_closed_form():
    sizes = (16, 32, 64, 128)
    errors = np.array([_o4(n) for n in sizes])           # rows: meshes; columns: centre, r1, r2, gap heat
    assert np.all(np.abs(errors[-1]) <= 2e-3)
    order = np.log2(np.abs(errors[-2] / errors[-1]))
    assert np.all(order >= 1.8)
    richardson = (4 * errors[-1] - errors[-2]) / 3
    assert np.all(np.abs(richardson) <= 2e-4)


# --- O5: conservation, balance, Newton, emissivity 0 -------------------------------------------------

def test_o5_conservation_balance_and_newton():
    for shift in (0.0, 0.3 * (CYL["r2"] - CYL["r1"])):
        mesh, off = cylinders(32, 4, shift)
        res = solve_cylinders(mesh)
        q = np.asarray(res.outward_radiative_heat_rate_per_depth)
        heat = CYL["Q"] * mesh_area(mesh, 0)
        assert abs(q.sum()) <= 1e-12 * heat                       # sum of net exchanges in the cavity
        assert abs(q[:off].sum() - heat) <= 1e-10 * heat           # the disk radiates what it generates
        r = np.asarray(res.newton_residuals)
        r = r[r > 1e-14][-3:]                                       # the last three above round-off
        assert np.log(r[2] / r[1]) / np.log(r[1] / r[0]) >= 1.8    # quadratic: the tangent is exact


def mesh_area(mesh, region):
    tri = mesh.triangles[np.asarray(mesh.regions) == region]
    p = mesh.nodes
    u, v = p[tri[:, 1]] - p[tri[:, 0]], p[tri[:, 2]] - p[tri[:, 0]]
    return 0.5 * np.sum(np.abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0]))


def test_o5_zero_emissivity_is_the_solve_without_the_enclosure():
    mesh, off = cylinders(16, 2)
    held = {int(i): CYL["T_out"] for i in np.unique(mesh.boundary_edges["ring_out"])}
    held[0] = 500.0                                                # the disk centre, so the disk is anchored
    kwargs = dict(thermal_conductivity={"disk": CYL["k1"], "ring": CYL["k2"]}, prescribed_temperature=held,
                  heat_source_density={"disk": CYL["Q"], "ring": 0.0})
    plain = solve_steady_heat(mesh, **kwargs)
    zero = solve_steady_heat(mesh, enclosure_radiation={"surfaces": {"disk": 0.0, "ring_in": 0.0},
                                                        "ambient_temperature": None}, **kwargs)
    assert np.array_equal(plain.temperature, zero.temperature)


# --- refusals ----------------------------------------------------------------------------------------

def _closed(mesh, surfaces):
    return solve_steady_heat(mesh, thermal_conductivity=1.0,
                             prescribed_temperature={i: 400.0 for i in range(mesh.num_nodes)},
                             enclosure_radiation={"surfaces": surfaces, "ambient_temperature": None})


def _open(mesh, surfaces):
    return solve_steady_heat(mesh, thermal_conductivity=1.0,
                             prescribed_temperature={i: 400.0 for i in range(mesh.num_nodes)},
                             enclosure_radiation={"surfaces": surfaces, "ambient_temperature": 300.0})


def _join(*meshes_with_shift):
    nodes, tris, tags, off = [], [], {}, 0
    for k, (m, shift) in enumerate(meshes_with_shift):
        nodes.append(m.nodes + shift)
        tris.append(m.triangles + off)
        for tag, e in m.boundary_edges.items():
            tags[f"{tag}{k}"] = np.asarray(e) + off
        off += m.num_nodes
    mesh = Mesh(np.vstack(nodes), np.vstack(tris), boundary={})
    mesh.boundary_edges = tags
    return mesh


def test_obstacle_refusals():
    ring = annulus_mesh(0.05, 0.08, 1, 32)
    small = disk_mesh([0.01], [1], 16)
    two = _join((ring, 0.0), (small, np.array([0.02, 0.0])), (small, np.array([-0.02, 0.0])))
    with pytest.raises(ValueError, match="at most one obstacle"):
        _closed(two, {"inner0": 0.5, "outer1": 0.5, "outer2": 0.5})
    # an obstacle crossing or touching the wall is refused by the mesh checks before the enclosure's own
    # "strictly inside" check (overlapping interiors, or a node inside an edge)
    square = annulus_mesh(0.05, 0.08, 1, 4)
    c, s = np.cos(np.pi / 4), np.sin(np.pi / 4)
    square.nodes = square.nodes @ np.array([[c, s], [-s, c]])     # a flat wall side at x = 0.05 cos 45
    touching = _join((square, 0.0), (disk_mesh([0.02], [1], 4), np.array([0.05 * c - 0.02 - 1e-14, 0.0])))
    with pytest.raises(ValueError, match="node inside an edge|strictly inside the wall"):
        _closed(touching, {"inner0": 0.5, "outer1": 0.5})
    three = _join((small, 0.0), (small, np.array([0.03, 0.0])), (small, np.array([0.0, 0.03])))
    with pytest.raises(ValueError, match="exactly two convex bodies"):
        _open(three, {"outer0": 0.5, "outer1": 0.5, "outer2": 0.5})
    overlapping = _join((small, 0.0), (small, np.array([0.015, 0.0])))
    with pytest.raises(ValueError, match="overlapping interiors|must not touch or overlap"):
        _open(overlapping, {"outer0": 0.5, "outer1": 0.5})
    mesh, off = two_blocks(0.08, 0.01, 0.01, 8, 2)
    mixed = _join((small, np.array([0.0, 0.05])), (mesh, 0.0))
    with pytest.raises(ValueError, match="see each other only partly|obstructs|closed outlines"):
        _open(mixed, {"outer0": 0.5, "face11": 0.5, "face21": 0.5})
    bent = disk_mesh([0.02], [1], 16)
    inner = np.unique(bent.boundary_edges["outer"])[::2]
    bent.nodes[inner] *= 0.5                                       # a star: not convex
    hole = _join((ring, 0.0), (bent, 0.0))
    with pytest.raises(ValueError, match="convex polygon"):
        _closed(hole, {"inner0": 0.5, "outer1": 0.5})


# --- open pair of convex bodies ------------------------------------------------------------------------

def test_open_pair_of_bodies_reciprocity_and_independent_view_factors():
    small = disk_mesh([0.01], [1], 12)
    mesh = _join((small, 0.0), (small, np.array([0.03, 0.005])))
    res = _open(mesh, {"outer0": 0.6, "outer1": 0.8})
    F = np.asarray(res.view_factor)
    e = np.asarray(res.enclosure_edges)
    a, b = mesh.nodes[e[:, 0]], mesh.nodes[e[:, 1]]
    normal = np.c_[-(b - a)[:, 1], (b - a)[:, 0]]
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    L = np.linalg.norm(b - a, axis=1)
    LF = L[:, None] * F
    assert np.max(np.abs(LF - LF.T)) / L.max() <= 1e-12
    assert np.all(F.sum(axis=1) < 1)
    ref = Reference(a, b, normal, None, 1e-14)
    worst = max(abs(F[i, j] - ref.pair(i, j) / L[i]) for i in range(len(a)) for j in range(len(a))
                if F[i, j] > 0 or ref.visible(i, j, 0.5 * (a[i] + b[i]), 0.5))
    assert worst <= 1e-9
