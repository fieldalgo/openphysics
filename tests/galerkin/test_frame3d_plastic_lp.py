# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.frame3d.solve_frame_plastic_3d against independent checks built from the geometry alone
(frame3d_plastic_cases): the static theorem's LP (P3), the kinematic work of the mechanism with its signs (P4), the
yield condition at collapse (P5), virtual work at collapse (P11), an unloading case (P7) and the deliberate fault of
the sign check (docs/packages/galerkin/frame3d.md, "Plastic hinges")."""
import json
import warnings
from pathlib import Path

import numpy as np
import pytest

import frame3d_plastic_cases as fc
import galerkin.frame3d as f3
from galerkin.frame3d import (FramePlasticError, FramePlasticInteractionWarning, FramePlasticSpanWarning, i_section,
                              rectangle_section, solve_frame_3d, solve_frame_plastic_3d)

I_SEC = i_section(height=0.3, flange_width=0.15, flange_thickness=0.012, web_thickness=0.008, poisson_ratio=0.3)
RECT = rectangle_section(width=0.2, height=0.4, poisson_ratio=0.3)

FRAMES = {"two-bay portal": lambda: fc.two_bay_portal(I_SEC), "grid 3 x 3": lambda: fc.grid(RECT),
          "grid 4 x 3": lambda: fc.grid(RECT, nx=4, ny=3, spacing=(3.0, 4.5)),
          "space frame": lambda: fc.space_frame(I_SEC), "pitched portal": lambda: fc.pitched_portal(I_SEC)}


def solve(nodes, members, held, force, plastic):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = solve_frame_plastic_3d(nodes, members, held=held, force=force, plastic_moment=plastic)
    others = [w for w in caught if not issubclass(w.category, FramePlasticInteractionWarning)]
    assert not others, [str(w.message) for w in others]           # P8: nodal loads only, no span warning
    return r


@pytest.fixture(scope="module", params=sorted(FRAMES))
def case(request):
    nodes, members, held, force, plastic = FRAMES[request.param]()
    return nodes, members, held, force, plastic, solve(nodes, members, held, force, plastic)


def test_p3_collapse_load_equals_the_lp(case):
    nodes, members, held, force, plastic, r = case
    lam, _, _ = fc.lp_collapse(nodes, members, held, force, plastic)
    assert abs(r.load_factor - lam) <= 1e-8 * lam


def test_p4_mechanism_work_with_signs(case):
    _, _, _, force, plastic, r = case
    work, internal, worst = fc.kinematic(r, force, plastic)
    assert work > 0 and abs(work - internal) <= 1e-8 * internal
    assert worst >= -1e-12


def test_p5_yield_condition_at_collapse(case):
    _, members, _, _, plastic, r = case
    over, at, worst = fc.yield_check(r, plastic, members)
    assert over <= 1e-9 and at <= 1e-9 and worst >= -1e-12


def test_p11_virtual_work_at_collapse(case):
    nodes, members, held, force, _, r = case
    rng = np.random.default_rng(20261227)
    for virtual in [(force, {})] + [fc.random_virtual(rng, nodes, members, held) for _ in range(3)]:
        gap, _, _ = fc.virtual_work(r, nodes, members, held, virtual, solve_frame_3d)
        assert gap <= 1e-8


DEVELOPMENT = Path(__file__).with_name("data") / "frame3d_plastic_development_frames.json"


def development(name):
    data = json.loads(DEVELOPMENT.read_text())[name]
    return fc.frame_from_data(data["frame"])


def test_p7_an_unloading_case_meets_the_lp():
    """The first frame of the development search (seed 20261226) whose run unloads a hinge and still meets the LP."""
    nodes, members, held, force, plastic = development("unloading")
    r = solve(nodes, members, held, force, plastic)
    assert any(e.kind == "unloading" for e in r.events)
    lam, _, _ = fc.lp_collapse(nodes, members, held, force, plastic)
    assert abs(r.load_factor - lam) <= 1e-8 * lam
    work, internal, worst = fc.kinematic(r, force, plastic)
    assert abs(work - internal) <= 1e-8 * internal and worst >= -1e-12


def test_the_sign_check_is_needed(monkeypatch):
    """The deliberate fault: with the sign check before collapse left out, the first development frame whose result
    then misses the LP's misses it (by 0.14 %); with it, the run meets the LP."""
    nodes, members, held, force, plastic = development("fault")
    lam, _, _ = fc.lp_collapse(nodes, members, held, force, plastic)
    r = solve(nodes, members, held, force, plastic)
    assert abs(r.load_factor - lam) <= 1e-8 * lam
    monkeypatch.setattr(f3, "_PLASTIC_SIGN_CHECK", False)
    faulty = solve(nodes, members, held, force, plastic)
    assert faulty.load_factor < lam * (1 - 1e-8)           # P3's gate sees it: a mechanism called too early


def test_a_nearly_singular_structure_is_not_called_a_mechanism():
    """A development space frame whose released structure was nearly, not exactly, singular: its null vector was
    taken for the mechanism and the collapse load came out 1.4e-4 below the LP's, its kinematic load not equal to λ
    (P4 1.8e-4). The mode's kinematic check sends such a step to a regular solve."""
    nodes, members, held, force, plastic = development("near_singular")
    r = solve(nodes, members, held, force, plastic)
    lam, _, _ = fc.lp_collapse(nodes, members, held, force, plastic)
    assert abs(r.load_factor - lam) <= 1e-8 * lam
    work, internal, worst = fc.kinematic(r, force, plastic)
    assert abs(work - internal) <= 1e-8 * internal and worst >= -1e-12
    assert not any("not an exact mechanism" in w for w in r.warnings)


REVIEW = Path(__file__).with_name("data") / "frame3d_plastic_review_frames.json"
#: the λ of a second, independent LP for the frames of REVIEW
REVIEW_LP = {"1003/8": 671.7969899858181, "1004/14": 10.986255333423792, "1014/33": 15.952619303237432,
             "1011/51": 11.640052530159062}


@pytest.mark.parametrize("name", sorted(REVIEW_LP))
def test_review_frames_meet_the_lp(name):
    """Random space frames on which the kinematic check's first limits failed: 1003/8 and 1014/33 ended far too
    low, their mode's gap below λ just over 1e-8 (−1.15e-8, −1.12e-8); 1004/14 (line loads) and 1011/51 cycled to
    max_events on large products, which a limit on the cycle rule's product had stopped keeping."""
    nodes, members, kw, lp_force = fc.review_frame(json.loads(REVIEW.read_text())[name])
    lam, _, _ = fc.lp_collapse(nodes, members, kw["held"], lp_force, kw["plastic_moment"])
    assert abs(lam - REVIEW_LP[name]) <= 1e-9 * lam                 # the two LPs agree
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = solve_frame_plastic_3d(nodes, members, **kw)
    assert not [w for w in caught if issubclass(w.category, RuntimeWarning)], [str(w.message) for w in caught]
    assert r.stop_reason == "mechanism"
    assert abs(r.load_factor - lam) <= 1e-8 * lam
    if "line_force_density" not in kw:
        work, internal, worst = fc.kinematic(r, kw["force"], kw["plastic_moment"])
        assert abs(work - internal) <= 1e-8 * internal and worst >= -1e-12


def test_a_cycle_on_a_large_product_is_kept():
    """A development space frame (dev space 526 of seed 20261229) whose run cycled at one λ on an unloading with a
    large product: the cycle rule keeps that hinge whatever its product, and the run meets the LP."""
    nodes, members, held, force, plastic = development("cycle")
    r = solve(nodes, members, held, force, plastic)
    lam, _, _ = fc.lp_collapse(nodes, members, held, force, plastic)
    assert r.stop_reason == "mechanism" and abs(r.load_factor - lam) <= 1e-8 * lam
    assert not any("kept active" in w for w in r.warnings)


REVIEW_2 = Path(__file__).with_name("data") / "frame3d_plastic_review_frames_2.json"
#: the λ of the second, independent LP where it was given
REVIEW_2_LP = {"1046/75": 8.38775357395749, "1014/58": 10.687104017483255}


def review_2(name):
    nodes, members, kw, lp_force = fc.review_frame(json.loads(REVIEW_2.read_text())[name])
    lam, _, _ = fc.lp_collapse(nodes, members, kw["held"], lp_force, kw["plastic_moment"])
    if name in REVIEW_2_LP:
        assert abs(lam - REVIEW_2_LP[name]) <= 1e-9 * lam              # the two LPs agree
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = solve_frame_plastic_3d(nodes, members, **kw)
    return r, lam, [str(w.message) for w in caught if issubclass(w.category, RuntimeWarning)]


@pytest.mark.parametrize("name", ["1032/39", "1032/82", "1042/96", "1044/78"])
def test_a_near_mechanism_that_bends_a_member_is_rejected(name):
    """Random space frames whose accepted mode passed every other check but bent its members a little (q = max|end
    force| / (max EA/L x max|φ|) about 1e-9, against 1e-16 to 4e-14 for a true mechanism): their collapse load came
    out 2.3e-6 to 4.9e-5 low without a warning. Rejected at q > 1e-12, they meet the LP within the method's window
    (1e-7 below, 1e-6 above)."""
    r, lam, runtime = review_2(name)
    assert r.stop_reason == "mechanism" and not runtime, runtime
    assert lam * (1 - 1e-7) <= r.load_factor <= lam * (1 + 1e-6)


@pytest.mark.parametrize("name", ["1046/75", "1014/58"])
def test_a_regular_step_that_leaves_equilibrium_is_undone(name):
    """After a rejected mode, one regular step through the nearly singular structure left equilibrium (residual
    2.8e-2 and 2.2e-3 of the loads; 1046/75 then cycled to max_events at a load factor 8.6 % above the LP). The step
    is undone and the run ends there as "inexact_mechanism", its warning giving the state's residual. With more than
    one BLAS thread 1014/58 takes another rounding path and stops at max_events instead (λ 10.687111, residual 4.7e-7
    of the loads); that ending is honest too, so either is accepted: no λ from a state out of equilibrium is offered
    as a load carried."""
    try:
        r, lam, runtime = review_2(name)
    except FramePlasticError as exc:
        message = str(exc)
        assert name == "1014/58" and exc.partial.stop_reason == "max_events", message
        assert "equilibrium residual" in message and "is not a load the frame was shown to carry" in message
        return
    assert r.stop_reason == "inexact_mechanism"
    assert abs(r.load_factor - lam) <= 1e-6 * lam
    assert any("was undone" in w and "residual" in w for w in runtime), runtime
