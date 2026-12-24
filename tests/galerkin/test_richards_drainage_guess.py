# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.richards: the steady default guess where only free drainage sets the level (registered before the code:
the lab study openphysics-galerkin-richards2d, free-drainage-guess.md, with its amendment 1 from the review).

- G1: columns of five Carsel-Parrish soils under an inward flux over free drainage converge from the default guess to
  the uniform unit-gradient head h* (K(h*) = q), computed here by the test's own inversion of the soil law, to 1e-10 m.
- G2: the four near-saturated columns (n < 2 at 0.9 Ks) were refused, naming air_entry_head and solve_richards; since
  the near-saturation map of Newton's step (post hoc) the silt loam, clay loam and clay columns reach h* to 1e-10 m,
  as in G1, and the loam one is still refused (its head updates grow to 1e3 m: not the stall the map removes); G2b: solve_richards from -1 m, as the refusal advises, reaches h* of the loam case.
- G3-G5, G10, G11: tilted gravity, layered columns, an atmospheric rain, rain on part of the top and a clay loam block
  converge from the default guess to within 1e-9 m of the run from an explicit -1 m guess.
- G6, G7, G7b: with a seepage face, without net inflow or without a projected drained length (D = 0) the default is the
  old one, bit for bit (the run equals the run from the old guess 0, passed explicitly).
- G12: more inflow than every soil's Ks carries, and no other outlet, is refused before Newton.
Iteration counts are reported, not asserted.
"""
import math

import numpy as np
import pytest

from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.richards import (AtmosphericBoundary, RichardsConvergenceError, VanGenuchtenMualem, solve_richards,
                               solve_steady_richards)

DOWN = (0.0, -1.0)
#: Carsel and Parrish (1988): theta_r, theta_s, alpha (1/m), n, Ks (m/s)
SOILS = {"sand": (0.045, 0.43, 14.5, 2.68, 8.25e-5), "loam": (0.078, 0.43, 3.6, 1.56, 2.89e-6),
         "siltloam": (0.067, 0.45, 2.0, 1.41, 1.25e-6), "clayloam": (0.095, 0.41, 1.9, 1.31, 7.22e-7),
         "clay": (0.068, 0.38, 0.8, 1.09, 5.56e-7)}


def soil(name, air_entry_head=None):
    tr, ts, a, n, ks = SOILS[name]
    return VanGenuchtenMualem(residual_water_content=tr, saturated_water_content=ts, van_genuchten_alpha=a,
                              van_genuchten_exponent=n, saturated_hydraulic_conductivity=ks,
                              air_entry_head=air_entry_head)


def mualem_k(name, h):
    """K(h < 0) of the van Genuchten-Mualem law written out here (l = 0.5), independent of the engine."""
    _tr, _ts, a, n, ks = SOILS[name]
    m = 1.0 - 1.0 / n
    se = (1.0 + (a * -h) ** n) ** -m
    return ks * math.sqrt(se) * (1.0 - (1.0 - se ** (1.0 / m)) ** m) ** 2


def unit_gradient_head(name, q):
    """h* with K(h*) = q, by bisection on h in [-1e4, 0)."""
    lo, hi = -1e4, -1e-15
    for _ in range(300):
        mid = 0.5 * (lo + hi)
        if mualem_k(name, mid) > q:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def column(cells=20):
    return rectangle_mesh(0.05, 1.0, 1, cells)


def report(record_property, name, value):
    record_property(name, value)
    print(name, value)


def steady(mesh, soil_, **kw):
    kw.setdefault("gravity_direction", DOWN)
    return solve_steady_richards(mesh, soil=soil_, **kw)


G1 = [(k, f) for k in SOILS for f in (0.001, 0.01, 0.1, 0.5)] + [("sand", 0.9)]


@pytest.mark.parametrize("name,fraction", G1)
def test_g1_columns_converge_from_the_default_guess(name, fraction, record_property):
    q = fraction * SOILS[name][4]
    r = steady(column(), soil(name), inward_volumetric_flux={"top": q}, free_drainage=("bottom",))
    error = float(np.max(np.abs(np.asarray(r.pressure_head) - unit_gradient_head(name, q))))
    report(record_property, f"g1[{name},{fraction}]", {"max_error_m": error, "iterations": int(r.iterations)})
    assert error <= 1e-10


@pytest.mark.parametrize("name", ["loam"])
def test_g2_near_saturation_is_refused_with_what_to_do(name):
    with pytest.raises(RichardsConvergenceError) as info:
        steady(column(), soil(name), inward_volumetric_flux={"top": 0.9 * SOILS[name][4]}, free_drainage=("bottom",))
    text = str(info.value)
    assert "within 0.05 m of saturation" in text and "air_entry_head" in text and "solve_richards" in text, text


@pytest.mark.parametrize("name", ["siltloam", "clayloam", "clay"])
def test_g2_the_steepest_soils_now_reach_the_unit_gradient_head(name, record_property):
    q = 0.9 * SOILS[name][4]
    r = steady(column(), soil(name), inward_volumetric_flux={"top": q}, free_drainage=("bottom",))
    error = float(np.max(np.abs(np.asarray(r.pressure_head) - unit_gradient_head(name, q))))
    report(record_property, f"g2[{name}]", {"max_error_m": error, "iterations": int(r.iterations)})
    assert error <= 1e-10


def test_g2b_the_transient_route_reaches_the_steady_state(record_property):
    q = 0.9 * SOILS["loam"][4]
    time = np.concatenate([[0.0], np.geomspace(60.0, 3e8, 120)])
    r = solve_richards(column(), soil=soil("loam"), gravity_direction=DOWN, time=time, initial_pressure_head=-1.0,
                       inward_volumetric_flux={"top": q}, free_drainage=("bottom",))
    error = float(np.max(np.abs(np.asarray(r.pressure_head)[-1] - unit_gradient_head("loam", q))))
    report(record_property, "g2b", {"max_error_m": error})
    assert error <= 1e-9


def against_minus_one(record_property, label, mesh, soil_, **kw):
    """The default run against the run from -1 m: max |dh| <= 1e-9 m, balance <= 1e-12."""
    default = steady(mesh, soil_, **kw)
    given = steady(mesh, soil_, initial_pressure_head=-1.0, **kw)
    dh = float(np.max(np.abs(np.asarray(default.pressure_head) - np.asarray(given.pressure_head))))
    report(record_property, label, {"max_dh_m": dh, "balance": float(default.balance_residual),
                                    "iterations": int(default.iterations), "iterations_from_minus_1": int(given.iterations)})
    assert dh <= 1e-9 and abs(default.balance_residual) <= 1e-12
    return default


@pytest.mark.parametrize("name", ["loam", "clayloam", "sand"])
def test_g3_tilted_gravity(name, record_property):
    th = math.radians(20.0)
    against_minus_one(record_property, f"g3[{name}]", rectangle_mesh(1.0, 1.0, 10, 10), soil(name),
                      gravity_direction=(math.sin(th), -math.cos(th)),
                      inward_volumetric_flux={"top": 0.1 * SOILS[name][4]}, free_drainage=("bottom",))


def regions(mesh, lower):
    """``mesh`` with regions 'upper' and 'lower' (where ``lower(centroids)``)."""
    c = mesh.nodes[mesh.triangles].mean(axis=1)
    return Mesh(mesh.nodes, mesh.triangles, mesh.boundary, mesh.boundary_edges,
                regions=np.where(lower(c), 1, 0), region_names=["upper", "lower"])


@pytest.mark.parametrize("upper,lower", [("loam", "sand"), ("sand", "loam"), ("clayloam", "loam")])
def test_g4_layered_columns(upper, lower, record_property):
    mesh = regions(column(40), lambda c: c[:, 1] < 0.5)
    q = 0.05 * min(SOILS[upper][4], SOILS[lower][4])
    against_minus_one(record_property, f"g4[{upper}/{lower}]", mesh, {"upper": soil(upper), "lower": soil(lower)},
                      inward_volumetric_flux={"top": q}, free_drainage=("bottom",))


@pytest.mark.parametrize("name", ["loam", "sand"])
def test_g5_atmospheric_rain_over_free_drainage(name, record_property):
    q = 0.1 * SOILS[name][4]
    against_minus_one(record_property, f"g5[{name}]", column(), soil(name), free_drainage=("bottom",),
                      atmospheric_boundary={"top": AtmosphericBoundary(potential_inward_volumetric_flux=q)})


def same(a, b):
    assert np.array_equal(np.asarray(a.pressure_head), np.asarray(b.pressure_head)) and a.iterations == b.iterations


@pytest.mark.parametrize("name", ["loam", "sand"])
def test_g6_a_seepage_face_keeps_the_old_default(name):
    kw = dict(inward_volumetric_flux={"top": 0.2 * SOILS[name][4]}, free_drainage=("bottom",), seepage_face=("right",))
    mesh = rectangle_mesh(2.0, 1.0, 20, 10)
    same(steady(mesh, soil(name), **kw), steady(mesh, soil(name), initial_pressure_head=0.0, **kw))


def refusal(mesh, soil_, **kw):
    with pytest.raises(RichardsConvergenceError) as info:
        steady(mesh, soil_, **kw)
    return str(info.value)


@pytest.mark.parametrize("flux", [None, "outward"])
def test_g7_no_net_inflow_keeps_the_old_default(flux):
    """Q = 0 (no flux) and Q < 0 (an outward flux on top larger than an inward one on a side): as from 0."""
    kw = dict(free_drainage=("bottom",))
    if flux == "outward":
        kw["inward_volumetric_flux"] = {"top": -2e-7, "left": 1e-7}
    mesh = rectangle_mesh(0.5, 1.0, 5, 10)
    assert refusal(mesh, soil("loam"), **kw) == refusal(mesh, soil("loam"), initial_pressure_head=0.0, **kw)


def test_g7b_no_projected_drained_length_keeps_the_old_default():
    """Free drainage only on the side faces (parallel to gravity): D = 0, the rule does not apply."""
    kw = dict(inward_volumetric_flux={"top": 1e-7}, free_drainage=("left", "right"))
    mesh = column()
    a = b = None
    try:
        a = steady(mesh, soil("loam"), **kw)
    except RichardsConvergenceError as e:
        a = str(e)
    try:
        b = steady(mesh, soil("loam"), initial_pressure_head=0.0, **kw)
    except RichardsConvergenceError as e:
        b = str(e)
    if isinstance(a, str) or isinstance(b, str):
        assert a == b
    else:
        same(a, b)


def split_top(mesh, width):
    """``mesh`` with its top edges split into 'rain' (x < width) and 'dry'."""
    edges = mesh.boundary_edges["top"]
    xm = mesh.nodes[edges].mean(axis=1)[:, 0]
    tags = {k: v for k, v in mesh.boundary_edges.items() if k != "top"}
    tags["rain"], tags["dry"] = edges[xm < width], edges[xm >= width]
    nodes = {k: np.unique(v) for k, v in tags.items()}
    return Mesh(mesh.nodes, mesh.triangles, nodes, tags)


@pytest.mark.parametrize("name,fraction", [("loam", 0.1), ("loam", 0.5), ("sand", 0.1), ("sand", 0.5)])
def test_g10_rain_on_part_of_the_top(name, fraction, record_property):
    mesh = split_top(rectangle_mesh(1.0, 1.0, 10, 10), 0.2)
    against_minus_one(record_property, f"g10[{name},{fraction}]", mesh, soil(name),
                      inward_volumetric_flux={"rain": fraction * SOILS[name][4]}, free_drainage=("bottom",))


def test_g11_a_layer_below_the_mean_flux_is_not_started_saturated(record_property):
    mesh = regions(rectangle_mesh(1.0, 1.0, 10, 10), lambda c: (c[:, 0] < 0.5) & (c[:, 1] < 0.5))
    soils = {"upper": soil("loam"), "lower": soil("clayloam")}
    assert 1e-6 > SOILS["clayloam"][4]
    against_minus_one(record_property, "g11", mesh, soils, inward_volumetric_flux={"top": 1e-6},
                      free_drainage=("bottom",))


def test_g12_more_inflow_than_any_soil_carries_is_refused_before_newton():
    text = refusal(column(), soil("loam"), inward_volumetric_flux={"top": 2 * SOILS["loam"][4]},
                   free_drainage=("bottom",))
    assert "more water enters" in text and "continuation step" not in text, text


# -- the code review's two notes (post hoc) ------------------------------------------------------------------------

E2_CASES = [("clayloam", 4, 30, 6), ("clayloam", 4, 30, 8), ("clay", 6, 40, 5), ("clay", 4, 20, 10),
            ("loam", 4, 20, 0.95)]


@pytest.mark.parametrize("name,nx,ny,factor", E2_CASES)
def test_g13_no_rain_case_the_old_default_solved_is_lost(name, nx, ny, factor, record_property):
    """Review E2: atmospheric rain over free drainage, where the unit-gradient start can fail and h = 0 solves; the
    default tries h = 0 once before refusing. Whatever the old start (h = 0, passed explicitly) solves, the default
    solves too (the first four are the review's lost cases)."""
    mesh = rectangle_mesh(1.0, 1.0, nx, ny)
    kw = dict(free_drainage=("bottom",), atmospheric_boundary={
        "top": AtmosphericBoundary(potential_inward_volumetric_flux=factor * SOILS[name][4])})
    try:
        old = steady(mesh, soil(name), initial_pressure_head=0.0, **kw)
    except RichardsConvergenceError:
        old = None
    try:
        new = steady(mesh, soil(name), **kw)
    except RichardsConvergenceError as e:
        assert old is None, (name, factor, str(e))
        assert "the starts tried were the unit-gradient state and h = 0" in str(e)
        record_property(f"g13[{name},{factor}]", "refused from both starts, as the old default")
        return
    record_property(f"g13[{name},{factor}]", {"iterations": int(new.iterations)})
    if old is not None:
        assert np.max(np.abs(np.asarray(new.pressure_head) - np.asarray(old.pressure_head))) <= 1e-9


def test_g13_the_review_cases_solve():
    for name, nx, ny, factor in E2_CASES[:4]:
        steady(rectangle_mesh(1.0, 1.0, nx, ny), soil(name), free_drainage=("bottom",), atmospheric_boundary={
            "top": AtmosphericBoundary(potential_inward_volumetric_flux=factor * SOILS[name][4])})


def test_g14_a_drain_whose_soil_cannot_carry_the_inflow_has_no_steady_state():
    """Review E1: 0.5 m sand over 0.5 m clay loam, free drainage under the clay loam, inflow twice its Ks: the drain
    takes at most the clay loam's Ks, so no steady state exists; refused before Newton, without advice that cannot
    help."""
    mesh = regions(column(40), lambda c: c[:, 1] < 0.5)
    text = refusal(mesh, {"upper": soil("sand"), "lower": soil("clayloam")},
                   inward_volumetric_flux={"top": 2 * SOILS["clayloam"][4]}, free_drainage=("bottom",))
    assert "no steady state exists" in text and "continuation step" not in text, text
    assert "give the soil an air_entry_head" not in text and "run solve_richards" not in text, text
