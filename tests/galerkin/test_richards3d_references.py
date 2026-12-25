# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Gate REF of the 3D Richards registration: the test's own 3D references (richards3d_references.py) checked by
independent routes, without the engine. The Tracy-type series and Philip's point source against the residuals of
their equations (Richardson-extrapolated central differences), their boundary data, the x-only Tracy case against
the 2D suite's Tracy2D, and the closed-form rates against quadrature. Injection I9 (the xy mode's decay rate
without (2 pi/b)^2) is kept here as a variant that REF must reject.
"""
import math

import numpy as np

import richards3d_references as r3
import richards_references as rr

TRACY = r3.tracy_case()
TRACY_X = r3.tracy_case(r3.MODES_X)
PHILIP = r3.PhilipPointSource()


class TracyWithoutKappaY(r3.Tracy3D):
    """NOT A REFERENCE (injection I9): the xy mode's decay rate without (2 pi/b)^2."""

    def hbar(self, x, y, z, t=None, terms=400):
        al, L, c = self.alpha, self.height, self.c
        x, y, z = np.broadcast_arrays(np.asarray(x, float), np.asarray(y, float), np.asarray(z, float))
        out = np.zeros(x.shape)
        k = np.arange(1, terms + 1)
        lam = k * math.pi / L
        for w, px, py in self.modes:
            kap = self.kappa2(px, py)
            beta = math.sqrt(al ** 2 / 4 + kap)
            g = np.exp(al * (L - z) / 2) * np.sinh(beta * z) / math.sinh(beta * L)
            if t is not None:
                decay = (2 * math.pi / self.width) ** 2 if (px and py) else kap
                gam = (lam ** 2 + al ** 2 / 4 + decay) / c
                g = g + (2 / (L * c)) * np.exp(al * (L - z) / 2) * (
                    np.sin(np.multiply.outer(z, lam)) @ ((-1.0) ** k * lam * np.exp(-gam * t) / gam))
            out += w * self.h0 * self._transverse(x, y, px, py) * g
        return out


def interior_points(seed=3, count=40, low=0.5, high=9.5):
    return np.random.default_rng(seed).uniform(low, high, size=(3, count))


def tracy_residuals(case):
    pts = interior_points()
    out = {"steady": case.residual(*pts)}
    for frac in (0.05, 0.2, 1.0):
        out[frac] = case.residual(*pts, t=frac * case.slowest_decay_time)
    return out


def test_ref_tracy_3d_satisfies_its_equation(record_property):
    res = tracy_residuals(TRACY)
    record_property("ref_tracy_residuals", res)
    print("REF Tracy residuals", res)
    assert max(res.values()) <= 1e-8
    assert abs(TRACY.slowest_decay_time - 93054.39281739635) <= 1e-6


def test_ref_i9_injection_is_rejected(record_property):
    """I9 must fail REF by >= 1e6 (the probe: residual 0.11 at 0.2 tau)."""
    bad = TracyWithoutKappaY()
    res = bad.residual(*interior_points(), t=0.2 * bad.slowest_decay_time)
    record_property("ref_i9_residual", res)
    print(f"I9: REF residual {res:.3e}, {res / 1e-8:.1e} x the bound")
    assert res / 1e-8 >= 1e6


def test_ref_tracy_boundary_values(record_property):
    g = np.linspace(0.0, 10.0, 41)
    X, Y = np.meshgrid(g, g, indexing="ij")
    worst = 0.0
    for t in (None, 0.2 * TRACY.slowest_decay_time, TRACY.slowest_decay_time):
        top = np.abs(TRACY.hbar(X, Y, np.full_like(X, 10.0), t) - TRACY.h0 * TRACY.datum(X, Y)).max()
        bottom = np.abs(TRACY.hbar(X, Y, np.zeros_like(X), t)).max()
        Z = np.meshgrid(g, g, indexing="ij")[1]
        d = 1e-6
        side_x = np.abs(TRACY.hbar(d, X, Z, t) - TRACY.hbar(-d, X, Z, t)).max() / (2 * d)
        side_y = np.abs(TRACY.hbar(X, d, Z, t) - TRACY.hbar(X, -d, Z, t)).max() / (2 * d)
        worst = max(worst, top, bottom)
        assert side_x <= 1e-8 and side_y <= 1e-8
    head = np.abs(TRACY.top_head(X, Y) - TRACY.pressure_head(X, Y, np.full_like(X, 10.0))).max()
    record_property("ref_tracy_boundary", {"hbar": worst, "top_head": head})
    assert worst <= 1e-14 and head <= 1e-14
    assert abs(TRACY.pressure_head(5.0, 5.0, 5.0) - (-1.1709023092)) <= 5e-11
    assert abs(TRACY.pressure_head(5.0, 5.0, 5.0, 0.2 * TRACY.slowest_decay_time) - (-1.9884480944)) <= 5e-11


def test_ref_x_only_tracy_equals_the_2d_reference(record_property):
    two = rr.tracy_case(-2.0)
    x, y, z = interior_points()
    gap = 0.0
    for t in (None, 0.2 * two.slowest_decay_time, two.slowest_decay_time):
        gap = max(gap, float(np.max(np.abs(TRACY_X.hbar(x, y, z, t) - two.hbar(x, z, t)))))
    record_property("ref_x_only_gap", gap)
    assert gap <= 1e-14


def test_ref_tracy_steady_rates(record_property):
    """The closed-form top inflow against a 2D trapezoid integral of the exact normal flux (n = 400 per side)."""
    n, d = 400, 1e-5
    g = np.linspace(0.0, 10.0, n + 1)
    X, Y = np.meshgrid(g, g, indexing="ij")
    w = np.ones(n + 1)
    w[0] = w[-1] = 0.5
    W = np.outer(w, w) * (10.0 / n) ** 2
    L = 10.0
    dh = (TRACY.hbar(X, Y, np.full_like(X, L + d)) - TRACY.hbar(X, Y, np.full_like(X, L - d))) / (2 * d)
    q = (TRACY.saturated_conductivity / TRACY.alpha) * dh + TRACY.saturated_conductivity * (
        TRACY.hbar(X, Y, np.full_like(X, L)) + math.exp(TRACY.alpha * TRACY.reference_head))
    gap = abs(float(np.sum(W * q)) / TRACY.steady_top_inflow() - 1)
    record_property("ref_tracy_inflow", {"closed_form": TRACY.steady_top_inflow(), "relative": gap})
    assert abs(TRACY.steady_top_inflow() - 5.269816028111e-4) <= 5e-16 and gap <= 1e-8


def test_ref_philip_point_source(record_property):
    pts = np.random.default_rng(5).uniform(0.02, 0.98, size=(3, 200))
    res = PHILIP.residual(*pts)
    # the flux through a sphere around the source is Q
    R = 0.05
    ct, wt = np.polynomial.legendre.leggauss(80)
    ph = np.linspace(0, 2 * np.pi, 160, endpoint=False)
    CT, PH = np.meshgrid(ct, ph, indexing="ij")
    ST = np.sqrt(1 - CT ** 2)
    nx, ny, nz = ST * np.cos(PH), ST * np.sin(PH), CT
    s = PHILIP.source
    qx, qy, qz = PHILIP.flux(s[0] + R * nx, s[1] + R * ny, s[2] + R * nz)
    out = np.sum((qx * nx + qy * ny + qz * nz) * wt[:, None]) * (2 * np.pi / 160) * R ** 2
    # the analytical gradient against central differences
    x, y, z = pts
    d = 1e-6
    fd = -(PHILIP.potential(x, y, z + d) - PHILIP.potential(x, y, z - d)) / (2 * d) - PHILIP.alpha * PHILIP.potential(x, y, z)
    flux_gap = float(np.max(np.abs(PHILIP.flux(x, y, z)[2] - fd)) / np.max(np.abs(fd)))
    inflow = PHILIP.top_inflow()
    record_property("ref_philip", {"residual": res, "sphere_flux_relative": out / PHILIP.strength - 1,
                                   "flux_vs_differences": flux_gap, "top_inflow": inflow})
    print("REF Philip", res, out / PHILIP.strength - 1, flux_gap, inflow)
    assert res <= 1e-8 and abs(out / PHILIP.strength - 1) <= 1e-9 and flux_gap <= 1e-8
    assert abs(inflow / 5.5191135772e-6 - 1) <= 1e-10
    assert abs(PHILIP.pressure_head(0.5, 0.5, 1.0) - math.log(0.5) / PHILIP.alpha) <= 1e-14


def test_ref_grid_l2_and_kirchhoff_identity_on_known_fields():
    from galerkin.mesh3d import box_mesh
    m = box_mesh(2.0, 1.0, 1.2, 4, 2, 3)
    assert abs(r3.grid_l2(m.nodes, np.full(m.num_nodes, 3.0), (4, 2, 3), (2.0, 1.0, 1.2)) - 3.0) <= 1e-15
    # a linear Phi in x: (1/L)[Phi(0) - Phi(L)] times the face area, exact for the trapezoid rule
    h = -0.1 - 0.2 * m.nodes[:, 0]
    alpha, ks = 5.0, 1e-5
    q = r3.kirchhoff_discharge_3d(m.nodes, h, (4, 2, 3), (2.0, 1.0, 1.2), alpha, ks)
    exact = (r3.gardner_kirchhoff(-0.1, alpha, ks) - r3.gardner_kirchhoff(-0.5, alpha, ks)) / 2.0 * 1.2
    assert abs(q / exact - 1) <= 1e-13
