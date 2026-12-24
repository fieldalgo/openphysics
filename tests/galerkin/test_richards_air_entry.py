# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.richards: the air-entry form of the van Genuchten-Mualem law (``air_entry_head``), the gates of its
pre-registration (Vogel, van Genuchten and Cislerova 2001; Ippisch, Vogel and Bastian 2006; both read only through
the papers that restate them). Iteration counts are reported, never asserted.

- AE1 to AE5: the law against a 50-digit evaluation of its published form, the derivatives, continuity and a bounded
  slope at h_s, and the limit h_s -> 0-.
- AE6: the default is unchanged (absent, None, 0.0 and -0.0 give the same bits).
- AE7, AE8, AE9: the review's clay infiltration completes with h_s = -2 cm, and converges with the mesh.
- AE11, AE12: rotation and determinism. AE15 to AE17: refusals, the hint and the saturated start.
"""
import warnings

import mpmath
import numpy as np
import pytest

from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.richards import (AIR_ENTRY_HINT_EXPONENT, ExponentialGardner, RichardsConvergenceError,
                               VanGenuchtenMualem, solve_richards)

DAY = 86400.0
CLAY = dict(residual_water_content=0.068, saturated_water_content=0.38, van_genuchten_alpha=0.8,
            van_genuchten_exponent=1.09, saturated_hydraulic_conductivity=0.048 / DAY, pore_connectivity=0.5)
CELIA = dict(residual_water_content=0.102, saturated_water_content=0.368, van_genuchten_alpha=3.35,
             van_genuchten_exponent=2.0, saturated_hydraulic_conductivity=9.22e-5, pore_connectivity=0.5)
HS = -0.02
HEADS = [-0.0199, -0.02, float(np.nextafter(-0.02, -np.inf)), -0.0201, -0.05, -0.1, -0.5, -1.0, -3.0, -10.0, -100.0]


def report(record_property, name, value):
    record_property(name, value)
    print(name, value)


def reference(p, hs, h):
    """(theta, K) of the published form at 50 digits, evaluated through Se as printed."""
    mpmath.mp.dps = 50
    n, a = mpmath.mpf(p["van_genuchten_exponent"]), mpmath.mpf(p["van_genuchten_alpha"])
    m = 1 - 1 / n
    tr, ts = mpmath.mpf(p["residual_water_content"]), mpmath.mpf(p["saturated_water_content"])
    ks, ell = mpmath.mpf(p["saturated_hydraulic_conductivity"]), mpmath.mpf(p["pore_connectivity"])
    h, hs = mpmath.mpf(h), mpmath.mpf(hs)
    if h >= hs:
        return float(ts), float(ks)
    gamma = (1 + (a * abs(h)) ** n) ** (-m)
    sc = (1 + (a * abs(hs)) ** n) ** (-m)
    se = gamma / sc
    numerator = 1 - (1 - (se * sc) ** (1 / m)) ** m
    denominator = 1 - (1 - sc ** (1 / m)) ** m
    return float(tr + (ts - tr) * se), float(ks * se ** ell * (numerator / denominator) ** 2)


def soil(p, hs=HS):
    return VanGenuchtenMualem(**p, air_entry_head=hs)


@pytest.mark.parametrize("p, hs", [(CLAY, HS), (CELIA, HS), (CELIA, -0.001)], ids=["clay", "celia", "celia-1mm"])
def test_ae1_the_law_against_its_published_form(p, hs):
    s = soil(p, hs)
    h = np.array(HEADS)
    theta, k = s.water_content(pressure_head=h), s.conductivity(pressure_head=h)
    cap = s.capacity(pressure_head=h)
    for i, x in enumerate(HEADS):
        t_ref, k_ref = reference(p, hs, x)
        if x >= hs:
            assert theta[i] == p["saturated_water_content"] and k[i] == p["saturated_hydraulic_conductivity"]
            assert cap[i] == 0.0
        else:
            assert abs(theta[i] / t_ref - 1) <= 1e-12, (x, theta[i], t_ref)
            assert abs(k[i] / k_ref - 1) <= 1e-12, (x, k[i], k_ref)


def test_ae2_derivatives_against_central_differences():
    from galerkin.richards import _k_and_derivative
    s = soil(CLAY)
    for x in (-0.0202, -0.05, -0.3, -1.0, -10.0):
        d = 1e-6 * abs(x)
        c = float(s.capacity(pressure_head=np.array([x]))[0])
        fd = float((s.water_content(pressure_head=np.array([x + d])) - s.water_content(pressure_head=np.array([x - d])))[0] / (2 * d))
        assert abs(c / fd - 1) <= 1e-7, (x, c, fd)
        dk = float(_k_and_derivative(s, np.array([x]))[1][0])
        fk = float((s.conductivity(pressure_head=np.array([x + d])) - s.conductivity(pressure_head=np.array([x - d])))[0] / (2 * d))
        assert abs(dk / fk - 1) <= 1e-7, (x, dk, fk)


@pytest.mark.parametrize("p", [CLAY, CELIA], ids=["clay", "celia"])
def test_ae3_continuity_at_the_air_entry_head(p):
    s = soil(p)
    below = np.array([np.nextafter(HS, -np.inf)])
    assert abs(float(s.conductivity(pressure_head=below)[0]) - p["saturated_hydraulic_conductivity"]) <= \
        1e-14 * p["saturated_hydraulic_conductivity"]
    assert abs(float(s.water_content(pressure_head=below)[0]) - p["saturated_water_content"]) <= \
        1e-14 * p["saturated_water_content"]


def test_ae4_the_slope_is_bounded_below_the_air_entry_head(record_property):
    from galerkin.richards import _k_and_derivative
    s = soil(CLAY)
    gaps = np.logspace(-12, 3, 2000)
    dk = _k_and_derivative(s, HS - gaps)[1]
    left = float(_k_and_derivative(s, np.array([np.nextafter(HS, -np.inf)]))[1][0])
    report(record_property, "ae4_left_limit_ks_per_m", left / CLAY["saturated_hydraulic_conductivity"])
    assert np.all(np.isfinite(dk)) and float(np.max(dk)) <= (1 + 1e-9) * left
    assert abs(left / CLAY["saturated_hydraulic_conductivity"] / 19.7107244 - 1) <= 1e-7


#: registered, not met (2026-12-23): for the Celia soil at h_s = -1e-6 m and smaller, K_air / K - 1 (an excess of
#: 6.7e-6 and less) carries the rounding of the two doubles, about eps / excess relative: 2.2e-11 and more against
#: 1e-12. The bound was not attainable in double precision for such small excesses
AE5_NOT_MET = {("celia", 6), ("celia", 8), ("celia", 10), ("celia", 12)}


@pytest.mark.parametrize("p", [CLAY, CELIA], ids=["clay", "celia"])
def test_ae5_the_limit_of_a_vanishing_air_entry_head(p, record_property):
    label = "clay" if p is CLAY else "celia"
    missed = set()
    plain = VanGenuchtenMualem(**p)
    excess = []
    h = np.array([-0.1, -1.0, -10.0])
    for e in range(2, 13, 2):
        hs = -10.0 ** -e
        ratio = soil(p, hs).conductivity(pressure_head=h) / plain.conductivity(pressure_head=h)
        mpmath.mp.dps = 50
        n, a, ell = (mpmath.mpf(p[k]) for k in ("van_genuchten_exponent", "van_genuchten_alpha", "pore_connectivity"))
        m = 1 - 1 / n
        sc = (1 + (a * mpmath.mpf(10) ** -e) ** n) ** (-m)
        d = 1 - (1 - sc ** (1 / m)) ** m
        expected = float(sc ** (-ell) / d ** 2 - 1)
        relative = float(np.max(np.abs((ratio - 1) / expected - 1)))
        report(record_property, f"ae5_{label}_{e}", relative)
        if relative > 1e-12:
            missed.add((label, e))
        excess.append(expected)
    assert missed == {c for c in AE5_NOT_MET if c[0] == label}, missed
    report(record_property, "ae5_excess", excess)
    assert all(a > b for a, b in zip(excess, excess[1:]))


def test_ae6_the_default_is_unchanged():
    from galerkin.richards import _k_and_derivative
    h = np.array(HEADS)
    base = VanGenuchtenMualem(**CLAY)
    for hs in (None, 0.0, -0.0):
        other = VanGenuchtenMualem(**CLAY, air_entry_head=hs)
        assert other.air_entry_head is None and repr(other) == repr(base)
        for f in ("water_content", "conductivity", "capacity"):
            assert getattr(other, f)(pressure_head=h).tobytes() == getattr(base, f)(pressure_head=h).tobytes()
        assert _k_and_derivative(other, h)[1].tobytes() == _k_and_derivative(base, h)[1].tobytes()


def clay_column(cells, steps, hs=HS, solver=None, length=2.0, angle=0.0):
    mesh = rectangle_mesh(length / cells, length, 1, cells)
    g = (0.0, -1.0)
    if angle:
        c, s_ = np.cos(angle), np.sin(angle)
        nodes = mesh.nodes @ np.array([[c, s_], [-s_, c]])
        mesh = Mesh(nodes, mesh.triangles, mesh.boundary, mesh.boundary_edges)
        g = (s_, -c)
    options = {} if solver is None else {"nonlinear_solver": solver}
    return mesh, solve_richards(mesh, soil=soil(CLAY, hs), gravity_direction=g,
                                time=np.linspace(0.0, 12 * 3600.0, steps + 1), initial_pressure_head=-3.0,
                                prescribed_pressure_head={"top": 0.0}, free_drainage=("bottom",), **options)


@pytest.mark.parametrize("cells, steps", [(20, 20), (40, 20), (40, 200)])
def test_ae7_the_review_clay_completes_with_an_air_entry_head(cells, steps, record_property):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        mesh, r = clay_column(cells, steps)
    mm = 1e3 * r.cumulative_inflow_per_depth["top"][-1] / (2.0 / cells)
    report(record_property, f"ae7_{cells}_{steps}", {"infiltration_mm": mm, "iterations": int(r.iterations.sum()),
                                                      "substeps": int(r.substeps.sum())})
    assert float(np.max(np.abs(r.mass_balance_residual))) <= 1e-9


def test_ae7_ae8_the_mesh_series_and_its_convergence(record_property):
    amounts = {}
    for cells in (5, 10, 20, 40, 80, 160, 320, 640):
        _mesh, r = clay_column(cells, 480)
        assert float(np.max(np.abs(r.mass_balance_residual))) <= 1e-9, cells
        amounts[cells] = 1e3 * r.cumulative_inflow_per_depth["top"][-1] / (2.0 / cells)
    report(record_property, "ae8_infiltration_mm", amounts)
    diffs = [abs(amounts[n] - amounts[2 * n]) for n in (40, 80, 160, 320)]
    order = float(np.log2(abs(amounts[160] - amounts[320]) / abs(amounts[320] - amounts[640])))
    report(record_property, "ae8_order", order)
    assert all(a > b for a, b in zip(diffs, diffs[1:])), diffs
    assert abs(amounts[320] - amounts[640]) <= 0.01 * amounts[640]


def test_ae9_picard_and_other_air_entry_heads_are_reported(record_property):
    for label, options in (("picard", dict(solver="picard")), ("hs_-0.01", dict(hs=-0.01)),
                           ("hs_-0.04", dict(hs=-0.04))):
        try:
            _mesh, r = clay_column(40, 480, **options)
            report(record_property, f"ae9_{label}", {"m1": float(np.max(np.abs(r.mass_balance_residual))),
                                                      "infiltration_mm": 1e3 * r.cumulative_inflow_per_depth["top"][-1]
                                                      / 0.05})
        except RichardsConvergenceError as exc:
            report(record_property, f"ae9_{label}", "refused: " + str(exc)[-120:])


def test_ae11_rotation():
    mesh, r = clay_column(40, 480 // 8)
    _m2, rr = clay_column(40, 480 // 8, angle=np.radians(30.0))
    span = float(np.ptp(r.pressure_head))
    assert float(np.max(np.abs(r.pressure_head - rr.pressure_head))) <= 1e-9 * span
    for tag in r.outward_flow_rate_per_depth:
        a, b = np.asarray(r.outward_flow_rate_per_depth[tag]), np.asarray(rr.outward_flow_rate_per_depth[tag])
        assert float(np.max(np.abs(a - b))) <= 1e-9 * max(float(np.max(np.abs(a))), 1e-300)


def test_ae12_determinism():
    a, b = clay_column(40, 60)[1], clay_column(40, 60)[1]
    assert a.pressure_head.tobytes() == b.pressure_head.tobytes()
    assert a.cumulative_inflow_per_depth["top"].tobytes() == b.cumulative_inflow_per_depth["top"].tobytes()


def test_ae15_refusals():
    with pytest.raises(ValueError, match="air_entry_head must be <= 0"):
        VanGenuchtenMualem(**CLAY, air_entry_head=0.01)
    with pytest.raises(ValueError, match="different soil model"):
        VanGenuchtenMualem(**CLAY, air_entry_head=-0.2)
    for bad in (float("nan"), float("inf"), -float("inf")):
        with pytest.raises(ValueError, match="air_entry_head"):
            VanGenuchtenMualem(**CLAY, air_entry_head=bad)
    with pytest.raises(TypeError):
        VanGenuchtenMualem(**CLAY, air_entry_head="-2 cm")
    with pytest.raises(TypeError):
        ExponentialGardner(residual_water_content=0.05, saturated_water_content=0.4, gardner_alpha=1.0,
                           saturated_hydraulic_conductivity=1e-5, air_entry_head=-0.02)


def test_ae16_the_hint_names_the_air_entry_head():
    # None and 0.0 make the same soil (AE6), so one refusal covers both. The review's clay at 40 cells and 200 steps
    # completes since the near-saturation map of Newton's step (post hoc), so the refusal is forced: one iteration
    with pytest.raises(RichardsConvergenceError) as info:
        solve_richards(rectangle_mesh(0.05, 2.0, 1, 40), soil=soil(CLAY, None), gravity_direction=(0.0, -1.0),
                       time=np.linspace(0.0, 12 * 3600.0, 201), initial_pressure_head=-3.0,
                       prescribed_pressure_head={"top": 0.0}, free_drainage=("bottom",), iteration_limit=1,
                       step_halvings=0)
    assert "air_entry_head" in str(info.value) and "-0.02 m" in str(info.value)
    loam = dict(residual_water_content=0.078, saturated_water_content=0.43, van_genuchten_alpha=3.6,
                van_genuchten_exponent=1.56, saturated_hydraulic_conductivity=0.2496 / DAY, pore_connectivity=0.5)
    for n in (1.56, AIR_ENTRY_HINT_EXPONENT):
        p = dict(loam, van_genuchten_exponent=n)
        with pytest.raises(RichardsConvergenceError) as info:
            solve_richards(rectangle_mesh(0.1, 2.0, 1, 20), soil=VanGenuchtenMualem(**p), gravity_direction=(0, -1),
                           time=np.linspace(0, 43200, 21), initial_pressure_head=-3.0,
                           prescribed_pressure_head={"top": 0.0}, free_drainage=("bottom",), nonlinear_solver="picard",
                           iteration_limit=1, step_halvings=0)
        assert "air_entry_head" not in str(info.value), n


def test_ae17_the_saturated_start_follows_the_air_entry_head():
    mesh = rectangle_mesh(0.1, 1.0, 1, 10)
    kw = dict(gravity_direction=(0, -1), time=[0.0, 60.0], initial_pressure_head=-0.01)
    with pytest.raises(ValueError, match="starts saturated"):
        solve_richards(mesh, soil=soil(CLAY), **kw)
    solve_richards(mesh, soil=VanGenuchtenMualem(**CLAY), **kw)
