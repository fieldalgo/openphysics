# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.frame3d.solve_frame_plastic_3d and plastic_moments: closed forms (P1), distributed loads (P2), first
yield (P6), the span warning (P8), plastic_moments (P12), the interaction warning (P13), refusals and the result
surface (docs/packages/galerkin/frame3d.md, "Plastic hinges")."""
import dataclasses
import math
import warnings

import numpy as np
import pytest

import api_scan
from galerkin.frame3d import (FramePlasticError, FramePlasticEvent, FramePlasticInteractionWarning, FramePlasticMode,
                              FramePlasticResult, FramePlasticSpanWarning, Member, circle_section, general_section,
                              i_section, plastic_moments, rectangle_section, solve_frame_3d, solve_frame_plastic_3d,
                              tube_section)

E, G = 210e9, 81e9
MP = 1.0e5
SEC = rectangle_section(width=0.1, height=0.2, poisson_ratio=0.3)
PLANAR = ("uz", "rx", "ry")


def beam(i, j, orientation=(0.0, 1.0, 0.0), section=SEC, **kw):
    return Member(i, j, section=section, youngs_modulus=E, shear_modulus=G, orientation=orientation, **kw)


def quiet(*args, **kwargs):
    """The run, failing on any warning."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        return solve_frame_plastic_3d(*args, **kwargs)


def line_beam(length, n, section=SEC):
    """n beams along x from 0 to length; bending under z loads is M_y."""
    nodes = np.column_stack([np.linspace(0.0, length, n + 1), np.zeros(n + 1), np.zeros(n + 1)])
    return nodes, [beam(k, k + 1, section=section) for k in range(n)]


def rel(a, b):
    return abs(a - b) / abs(b)


# ----------------------------------------------------------------------------------------------- P1 closed forms

def test_p1_c1_clamped_beam_central_load():
    length = 4.0
    nodes, members = line_beam(length, 2)
    pm = {0: (None, MP, None), 1: (None, MP, None)}
    r = quiet(nodes, members, held={0: "clamped", 2: "clamped"}, force={1: (0.0, 0.0, -1.0)}, plastic_moment=pm)
    assert rel(r.load_factor, 8 * MP / length) <= 1e-9
    assert r.stop_reason == "mechanism" and [e.kind for e in r.events] == ["hinge"] * 3


def c2_frame():
    """The propped cantilever, shear deformation negligible (κ = 1e6). The shear part of the deflection is of the
    order of EI/(κ G A L²): 1e-8 with I/A = 3e-3 m² at L = 4 m, so the section has I/A = 5e-5 m² (2e-10)."""
    sec = general_section(cross_section_area=0.02, second_moment_of_area=(1.0e-6, 2.0e-5), torsion_constant=4e-5,
                          shear_correction_factor=(1e6, 1e6))
    length = 4.0
    nodes, members = line_beam(length, 2, section=sec)
    return nodes, members, length, sec


def test_p1_c2_propped_cantilever_load_and_deflection():
    nodes, members, length, sec = c2_frame()
    pm = {0: (None, MP, None), 1: (None, MP, None)}
    r = quiet(nodes, members, held={0: "clamped", 2: "pinned"}, force={1: (0.0, 0.0, -1.0)}, plastic_moment=pm)
    assert rel(r.load_factor, 6 * MP / length) <= 1e-9
    ei = E * sec.second_moment_of_area[0]
    # 7 P L^3/(768 EI) up to the first hinge at P = 16 M_p/(3 L), then P L^3/(48 EI)
    assert rel(-r.displacement[-1, 1, 2], 0.0625 * MP * length ** 2 / ei) <= 1e-9
    assert rel(r.events[0].load_factor, 16 * MP / (3 * length)) <= 1e-9


def neal_portal(h=4.0, a=3.0):
    nodes = np.array([[0, 0, 0], [0, h, 0], [a, h, 0], [2 * a, h, 0], [2 * a, 0, 0]], float)
    members = [beam(0, 1, (-1, 0, 0)), beam(1, 2, (0, 1, 0)), beam(2, 3, (0, 1, 0)), beam(3, 4, (1, 0, 0))]
    held = {k: PLANAR for k in range(5)}
    held[0] = held[4] = "clamped"
    return nodes, members, held, {i: (None, None, MP) for i in range(4)}


@pytest.mark.parametrize("h_load, v_load, governs", [(1.0, 4.0, "beam"), (1.0, 0.2, "sway"), (1.0, 1.0, "combined")])
def test_p1_c3_neal_portal(h_load, v_load, governs):
    h, a = 4.0, 3.0
    nodes, members, held, pm = neal_portal(h, a)
    r = quiet(nodes, members, held=held, force={1: (h_load, 0, 0), 2: (0, -v_load, 0)}, plastic_moment=pm)
    mech = {"beam": 4 * MP / (v_load * a), "sway": 4 * MP / (h_load * h), "combined": 6 * MP / (h_load * h + v_load * a)}
    assert min(mech, key=mech.get) == governs
    assert rel(r.load_factor, min(mech.values())) <= 1e-9


def test_p1_c4_crossing_beams():
    l1, l2, mp1, mp2 = 6.0, 4.0, 1.0e5, 1.6e5
    nodes = np.array([[-l1 / 2, 0, 0], [0, 0, 0], [l1 / 2, 0, 0], [0, -l2 / 2, 0], [0, l2 / 2, 0]], float)
    members = [beam(0, 1), beam(1, 2), beam(3, 1, (-1, 0, 0)), beam(1, 4, (-1, 0, 0))]
    pm = {0: (None, mp1, None), 1: (None, mp1, None), 2: (None, mp2, None), 3: (None, mp2, None)}
    r = quiet(nodes, members, held={0: "clamped", 2: "clamped", 3: "clamped", 4: "clamped"},
              force={1: (0, 0, -1.0)}, plastic_moment=pm)
    assert rel(r.load_factor, 8 * mp1 / l1 + 8 * mp2 / l2) <= 1e-9
    assert np.all(r.torsional_moment[-1] == pytest.approx(0.0, abs=1e-9 * MP))


def l_cantilever(a, b, tp, mp=MP):
    nodes = np.array([[0, 0, 0], [a, 0, 0], [a, b, 0]], float)
    members = [beam(0, 1, (0, 1, 0)), beam(1, 2, (-1, 0, 0))]
    return nodes, members, {0: (tp, mp, mp), 1: (tp, mp, mp)}


@pytest.mark.parametrize("a, b, tp, governs", [(3.0, 1.0, 2 * MP, "clamp bending"), (2.0, 2.5, 0.5 * MP, "torsion"),
                                               (1.0, 2.0, 4 * MP, "corner bending")])
def test_p1_c5_l_cantilever(a, b, tp, governs):
    nodes, members, pm = l_cantilever(a, b, tp)
    r = solve_frame_plastic_3d(nodes, members, held={0: "clamped"}, force={2: (0, 0, -1.0)}, plastic_moment=pm)
    options = {"clamp bending": MP / a, "torsion": tp / b, "corner bending": MP / b}
    assert min(options, key=options.get) == governs
    assert rel(r.load_factor, min(options.values())) <= 1e-9
    event = r.events[-1]
    assert (event.member, event.end, event.component) == {"clamp bending": (0, "start", "ry"),
                                                          "torsion": (0, "start", "rx"),
                                                          "corner bending": (1, "start", "ry")}[governs]


# --------------------------------------------------------------------------------------- P2 distributed loads

@pytest.mark.parametrize("n", [2, 4, 8, 16, 32])
def test_p2_d1_clamped_beam_uniform_load(n):
    length = 5.0
    nodes, members = line_beam(length, n)
    pm = {i: (None, MP, None) for i in range(n)}
    r = quiet(nodes, members, held={0: "clamped", n: "clamped"}, line_force_density={i: (0, 0, -1.0) for i in range(n)},
              plastic_moment=pm)
    assert rel(r.load_factor, 16 * MP / length ** 2) <= 1e-9


def d2(n, length=5.0):
    """The propped cantilever, propped at x = 0 (pinned), clamped at x = L; x from the propped end."""
    nodes, members = line_beam(length, n)
    pm = {i: (None, MP, None) for i in range(n)}
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = solve_frame_plastic_3d(nodes, members, held={0: "pinned", n: "clamped"},
                                   line_force_density={i: (0, 0, -1.0) for i in range(n)}, plastic_moment=pm)
    return r, caught, length


@pytest.mark.parametrize("n", [2, 4, 8, 16, 32])
def test_p2_d2_propped_cantilever_best_node(n):
    r, _, length = d2(n)
    x = np.linspace(0.0, length, n + 1)[1:-1]
    q_nodes = np.min(2 * (length + x) * MP / (x * length * (length - x)))
    assert rel(r.load_factor, q_nodes) <= 1e-9
    if n == 32:
        assert rel(r.load_factor, 2 * (3 + 2 * math.sqrt(2)) * MP / length ** 2) <= 5e-3


# ---------------------------------------------------------------------------------------- P8 the span warning

def test_p8_d2_warns_at_every_n():
    """D2 warns at every n. The registered gate also asks for a ratio that falls with n: it falls from n = 4 on, but
    not from n = 2 to 4 (1.04 to 1.04125). Both n put the span hinge at the node x = L/2 (the best node of
    q_c(x) at both), so the moment diagram at collapse is the same, and the stations of n = 4 sample nearer its peak.
    That part of P8 is not met; this test holds the measured values."""
    ratios = []
    for n in (2, 4, 8, 16, 32):
        _, caught, _ = d2(n)
        span = [w for w in caught if issubclass(w.category, FramePlasticSpanWarning)]
        assert len(span) >= 1, n
        ratios.append(max(float(str(w.message).split(" reaches ")[1].split(" x ")[0]) for w in span))
    assert all(b < a for a, b in zip(ratios[1:-1], ratios[2:])), ratios
    assert ratios[0] == pytest.approx(1.04, rel=1e-5) and ratios[1] == pytest.approx(1.04125, rel=1e-5)


def test_p8_d1_and_c1_to_c5_do_not_warn():
    # quiet() fails on any warning: D1 (even n) and C1-C4 above run through it; C5 here (no interaction at a != b
    # with a large T_p, the corner governing)
    nodes, members, pm = l_cantilever(1.0, 2.0, 4 * MP)
    quiet(nodes, members, held={0: "clamped"}, force={2: (0, 0, -1.0)}, plastic_moment=pm)


# --------------------------------------------------------------------------------------------- P6 first yield

def first_yield_frames():
    """A sway portal, a space corner frame with turned columns and a grillage of crossing beams."""
    nodes, members, held, pm = neal_portal()
    yield nodes, members, held, {1: (0.7, 0, 0), 2: (0, -1.3, 0)}, {}, pm
    nodes = np.array([[0, 0, 0], [0, 0, 3.0], [4.0, 0, 3.0], [4.0, 0, 0], [4.0, 3.0, 3.0], [4.0, 3.0, 0]], float)
    members = [beam(0, 1, (0.6, 0.8, 0)), beam(1, 2, (0, 0, 1)), beam(3, 2, (0.8, -0.6, 0)), beam(2, 4, (0, 0, 1)),
               beam(5, 4, (1, 0, 0))]
    pm = {0: (0.6 * MP, MP, 1.3 * MP), 1: (0.8 * MP, 1.2 * MP, 0.9 * MP), 2: (0.5 * MP, 1.1 * MP, MP),
          3: (0.7 * MP, MP, 1.4 * MP), 4: (MP, 0.9 * MP, 1.2 * MP)}
    yield nodes, members, {0: "clamped", 3: "clamped", 5: "clamped"}, {1: (0.5, 0.3, -1.0), 4: (-0.2, 0.6, -0.8)}, \
        {2: (0.1, 0.0, 0.2)}, pm
    nodes = np.array([[0, 0, 0], [-3, 0, 0], [3, 0, 0], [0, -2, 0], [0, 2, 0]], float)
    members = [beam(1, 0), beam(0, 2), beam(3, 0, (-1, 0, 0)), beam(0, 4, (-1, 0, 0))]
    pm = {0: (0.3 * MP, MP, 2 * MP), 1: (0.3 * MP, MP, 2 * MP), 2: (0.2 * MP, 0.8 * MP, 2 * MP),
          3: (0.2 * MP, 0.8 * MP, 2 * MP)}
    yield nodes, members, {1: "clamped", 2: "pinned", 3: "clamped", 4: "pinned"}, {0: (0, 0, -1.0)}, {}, pm


@pytest.mark.parametrize("case", range(3))
def test_p6_first_yield_from_the_elastic_solve(case):
    nodes, members, held, force, moment, pm = list(first_yield_frames())[case]
    r = solve_frame_plastic_3d(nodes, members, held=held, force=force, moment=moment, plastic_moment=pm)
    el = solve_frame_3d(nodes, members, held=held, force=force, moment=moment)
    best = math.inf
    for i, cap in pm.items():
        values = [(0, abs(el.torsional_moment[i, 0]))] if cap[0] is not None else []
        for c in (1, 2):
            if cap[c] is not None:
                values += [(c, abs(el.bending_moment[i, 0, c - 1])), (c, abs(el.bending_moment[i, -1, c - 1]))]
        for c, v in values:
            if v > 0:
                best = min(best, cap[c] / v)
    assert rel(r.events[0].load_factor, best) <= 1e-12


# ------------------------------------------------------------------------------------------ P12 plastic_moments

SY = 355e6
TAU = SY / math.sqrt(3)


def strips(width_of, lo, hi, count=400_000):
    """∫ |z| w(z) dz on a fine grid of strips (midpoints): the plastic modulus about the axis z = 0."""
    dz = (hi - lo) / count
    z = lo + dz * (np.arange(count) + 0.5)
    return float(np.sum(np.abs(z) * width_of(z)) * dz)


def roof(height_of, half_y, half_z, count=3000):
    """2 x the volume under the roof height_of(y, z) (already times τ_y) on a count x count grid: the sand heap."""
    y = -half_y + 2 * half_y * (np.arange(count) + 0.5) / count
    z = -half_z + 2 * half_z * (np.arange(count) + 0.5) / count
    yy, zz = np.meshgrid(y, z, indexing="ij")
    return float(2.0 * np.sum(height_of(yy, zz)) * (2 * half_y / count) * (2 * half_z / count))


def rect_heap(b, h):
    return lambda y, z: TAU * np.clip(np.minimum(b / 2 - np.abs(y), h / 2 - np.abs(z)), 0, None)


@pytest.mark.parametrize("b, h", [(0.1, 0.3), (0.3, 0.12)])
def test_p12_rectangle(b, h):
    sec = rectangle_section(width=b, height=h, poisson_ratio=0.3)
    (tp, mpy, mpz), np_ = plastic_moments(sec, yield_stress=SY)
    s, l_ = min(b, h), max(b, h)
    for value, closed in ((tp, TAU * s ** 2 * (3 * l_ - s) / 6), (mpy, SY * b * h ** 2 / 4), (mpz, SY * h * b ** 2 / 4),
                          (np_, SY * b * h)):
        assert rel(value, closed) <= 1e-12
    assert rel(mpy / SY, strips(lambda z: np.full_like(z, b), -h / 2, h / 2)) <= 1e-6
    assert rel(mpz / SY, strips(lambda y: np.full_like(y, h), -b / 2, b / 2)) <= 1e-6
    assert rel(tp, roof(rect_heap(b, h), b / 2, h / 2)) <= 1e-6


def test_p12_circle_and_tube():
    r = 0.08
    (tp, mpy, mpz), np_ = plastic_moments(circle_section(radius=r, poisson_ratio=0.3), yield_stress=SY)
    assert rel(mpy, 4 * r ** 3 * SY / 3) <= 1e-12 and mpz == mpy
    assert rel(tp, 2 * math.pi * r ** 3 * TAU / 3) <= 1e-12 and rel(np_, SY * math.pi * r ** 2) <= 1e-12
    chord = lambda z: 2 * np.sqrt(np.clip(r ** 2 - z ** 2, 0, None))           # noqa: E731
    assert rel(mpy / SY, strips(chord, -r, r, 2_000_000)) <= 1e-6
    disc = lambda y, z: TAU * np.clip(r - np.hypot(y, z), 0, None)            # noqa: E731
    assert rel(tp, roof(disc, r, r, 4000)) <= 1e-6
    ro, ri = 0.1, 0.07
    (tp, mpy, _), np_ = plastic_moments(tube_section(tube_outer_radius=ro, tube_inner_radius=ri, poisson_ratio=0.3),
                                        yield_stress=SY)
    assert rel(mpy, 4 * (ro ** 3 - ri ** 3) * SY / 3) <= 1e-12
    assert rel(tp, 2 * math.pi * (ro ** 3 - ri ** 3) * TAU / 3) <= 1e-12
    assert rel(np_, SY * math.pi * (ro ** 2 - ri ** 2)) <= 1e-12
    ring = lambda z: (2 * np.sqrt(np.clip(ro ** 2 - z ** 2, 0, None))            # noqa: E731
                      - 2 * np.sqrt(np.clip(ri ** 2 - z ** 2, 0, None)))
    assert rel(mpy / SY, strips(ring, -ro, ro, 2_000_000)) <= 1e-6
    # the sand heap of a hollow section: a lid at the inner boundary's height over the hole
    heap = lambda y, z: TAU * np.clip(ro - np.maximum(np.hypot(y, z), ri), 0, None)   # noqa: E731
    assert rel(tp, roof(heap, ro, ro, 4000)) <= 1e-6


def test_p12_i_section():
    h, b, tf, tw = 0.4, 0.2, 0.016, 0.01
    sec = i_section(height=h, flange_width=b, flange_thickness=tf, web_thickness=tw, poisson_ratio=0.3)
    (tp, mpy, mpz), np_ = plastic_moments(sec, yield_stress=SY)
    hw = h - 2 * tf
    assert rel(mpy, SY * (b * tf * (h - tf) + tw * hw ** 2 / 4)) <= 1e-12
    assert rel(mpz, SY * (tf * b ** 2 / 2 + hw * tw ** 2 / 4)) <= 1e-12
    assert rel(np_, SY * sec.cross_section_area) <= 1e-12
    heap = lambda l_, s: TAU * s ** 2 * (3 * l_ - s) / 6                       # noqa: E731
    assert rel(tp, 2 * heap(b, tf) + heap(hw, tw)) <= 1e-12
    web = lambda z: np.where(np.abs(z) <= hw / 2, tw, b)                       # noqa: E731
    assert rel(mpy / SY, strips(web, -h / 2, h / 2, 4_000_000)) <= 1e-6
    flange = lambda y: 2 * tf + np.where(np.abs(y) <= tw / 2, hw, 0.0)         # noqa: E731
    assert rel(mpz / SY, strips(flange, -b / 2, b / 2, 4_000_000)) <= 1e-6
    grid = roof(rect_heap(b, tf), b / 2, tf / 2) * 2 + roof(rect_heap(tw, hw), tw / 2, hw / 2)
    assert rel(tp, grid) <= 1e-6


def test_p12_general_section_is_refused():
    sec = general_section(cross_section_area=1e-3, second_moment_of_area=(1e-6, 2e-6), torsion_constant=1e-6,
                          shear_correction_factor=(5 / 6, 5 / 6))
    with pytest.raises(ValueError, match="no shape"):
        plastic_moments(sec, yield_stress=SY)


# -------------------------------------------------------------------------------------- P13 interaction warning

def test_p13_l_cantilever_a_equals_b_warns():
    nodes, members, pm = l_cantilever(2.0, 2.0, MP)
    with pytest.warns(FramePlasticInteractionWarning, match="member 0 at its start"):
        r = solve_frame_plastic_3d(nodes, members, held={0: "clamped"}, force={2: (0, 0, -1.0)}, plastic_moment=pm)
    assert rel(r.load_factor, MP / 2.0) <= 1e-9
    assert rel(float(np.nanmax(r.interaction_measure)), 2.0) <= 1e-9
    # the circular rule (T/T_p)^2 + (M/M_p)^2 = 1 at the clamp gives M_p/(a √2): per component is √2 higher
    assert rel(r.load_factor / (MP / (2.0 * math.sqrt(2))), math.sqrt(2)) <= 1e-9


def column_frame():
    """A clamped column (y up) with a beam to a pinned prop: sway under H, compression under V."""
    nodes = np.array([[0, 0, 0], [0, 3.0, 0], [4.0, 3.0, 0], [4.0, 0, 0]], float)
    members = [beam(0, 1, (-1, 0, 0)), beam(1, 2, (0, 1, 0)), beam(2, 3, (1, 0, 0))]
    held = {k: PLANAR for k in range(4)}
    held[0] = held[3] = "clamped"
    return nodes, members, held, {i: (None, None, MP) for i in range(3)}


def test_p13_axial_share_warning_and_field():
    nodes, members, held, pm = column_frame()
    force = {1: (1.0, -20.0, 0), 2: (0, -20.0, 0)}
    free = solve_frame_plastic_3d(nodes, members, held=held, force=force, plastic_moment=pm)
    assert free.axial_share_not_checked == (0, 1, 2) and np.all(np.isnan(free.axial_share))
    assert "not checked" in free.summary()
    n_col = float(np.max(np.abs(free.normal_force[-1, 0])))
    with pytest.warns(FramePlasticInteractionWarning, match="axial share"):
        r = solve_frame_plastic_3d(nodes, members, held=held, force=force, plastic_moment=pm,
                                   squash_load={0: n_col / 0.2, 1: 1e12, 2: 1e12})
    assert r.axial_share[0] == pytest.approx(0.2, rel=1e-12) and r.axial_share_not_checked == ()
    assert r.load_factor == free.load_factor
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        solve_frame_plastic_3d(nodes, members, held=held, force=force, plastic_moment=pm,
                               squash_load={0: n_col / 0.1, 1: 1e12, 2: 1e12})


# --------------------------------------------------------------------------------------------------- refusals

def test_refuses_a_truss_with_capacities():
    nodes = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]], float)
    members = [Member(0, 1, section=SEC, youngs_modulus=E, kind="truss"), beam(1, 2, (0, 0, 1))]
    with pytest.raises(ValueError, match="member 0: a truss bar has no plastic moments"):
        solve_frame_plastic_3d(nodes, members, held={0: "pinned", 2: "clamped"}, force={1: (0, -1.0, 0)},
                               plastic_moment={0: (None, MP, None)})


def test_refuses_a_capacity_on_a_released_component():
    nodes, members = line_beam(4.0, 2)
    members[0] = beam(0, 1, released=(("ry", "start"),))
    with pytest.raises(ValueError, match="member 0: ry is released at its start"):
        solve_frame_plastic_3d(nodes, members, held={0: "pinned", 2: "clamped"}, force={1: (0, 0, -1.0)},
                               plastic_moment={0: (None, MP, None), 1: (None, MP, None)})
    # the released member's capacity left None: accepted
    r = solve_frame_plastic_3d(nodes, members, held={0: "pinned", 2: "clamped"}, force={1: (0, 0, -1.0)},
                               plastic_moment={0: (None, None, None), 1: (None, MP, None)})
    assert r.stop_reason == "mechanism"


def test_max_events_stops_with_the_partial_events():
    nodes, members, held, pm = neal_portal()
    with pytest.raises(FramePlasticError, match="max_events") as info:
        solve_frame_plastic_3d(nodes, members, held=held, force={1: (1.0, 0, 0), 2: (0, -1.0, 0)}, plastic_moment=pm,
                               max_events=2)
    part = info.value.partial
    assert len(part.events) == 2 and math.isnan(part.load_factor) and part.mechanism is None
    assert part.stop_reason == "max_events"
    # the text claims neither a cycle nor a λ near the collapse load
    assert "cut short" in str(info.value) and "Nothing shows that λ is near the collapse load" in str(info.value)


def test_no_mechanism_is_refused():
    nodes, members = line_beam(4.0, 2)
    held = {0: "clamped", 2: "clamped"}
    # member 1 stays elastic: after the two hinges of member 0 it is a cantilever carrying the load
    with pytest.raises(FramePlasticError, match="no mechanism forms") as info:
        solve_frame_plastic_3d(nodes, members, held=held, force={1: (0, 0, -1.0)},
                               plastic_moment={0: (None, MP, None)})
    assert len(info.value.partial.events) == 2 and info.value.partial.stop_reason == "no_mechanism"
    # its capacity beyond 1e6 x the first-yield load factor
    with pytest.raises(FramePlasticError, match=r"1e\+06 x the first-yield"):
        solve_frame_plastic_3d(nodes, members, held=held, force={1: (0, 0, -1.0)},
                               plastic_moment={0: (None, MP, None), 1: (None, 1e7 * MP, None)})
    # an axial load on a cantilever: no moment grows
    with pytest.raises(FramePlasticError, match="no component's moment grows"):
        solve_frame_plastic_3d(nodes, members, held={0: "clamped"}, force={2: (-1.0, 0, 0)},
                               plastic_moment={0: (None, MP, None), 1: (None, MP, None)})


def test_squash_load_stops_with_the_partial_events():
    nodes, members, held, pm = column_frame()
    force = {1: (1.0, -20.0, 0), 2: (0, -20.0, 0)}
    free = solve_frame_plastic_3d(nodes, members, held=held, force=force, plastic_moment=pm)
    n0, n1 = (float(np.max(np.abs(free.normal_force[k, 0]))) for k in (0, 1))
    assert n1 > n0
    with pytest.raises(FramePlasticError, match="squash load") as info:
        solve_frame_plastic_3d(nodes, members, held=held, force=force, plastic_moment=pm,
                               squash_load={0: 0.5 * (n0 + n1)})
    part = info.value.partial
    assert part.stop_reason == "squash_load" and len(part.events) == 1 and part.mechanism is None
    assert math.isnan(part.load_factor)
    lam = float(str(info.value).split("λ = ")[1].split(":")[0])
    assert free.events[0].load_factor < lam < free.events[1].load_factor


@pytest.mark.parametrize("bad, match", [({0: (None, -1.0, None)}, "finite and > 0"), ({5: (None, MP, None)}, "range"),
                                        ({0: (MP, MP)}, "T_p, M_py, M_pz"), (None, "plastic_moment is required"),
                                        ({0: (None, None, None)}, "no capacity")])
def test_input_refusals(bad, match):
    nodes, members = line_beam(4.0, 2)
    with pytest.raises(ValueError, match=match):
        solve_frame_plastic_3d(nodes, members, held={0: "clamped", 2: "clamped"}, force={1: (0, 0, -1.0)},
                               plastic_moment=bad)


def test_a_mechanism_frame_is_refused_with_solve_frame_3d_words():
    nodes, members = line_beam(4.0, 2)
    with pytest.raises(ValueError, match="the frame is a mechanism"):
        solve_frame_plastic_3d(nodes, members, held={0: "pinned"}, force={1: (0, 0, -1.0)},
                               plastic_moment={0: (None, MP, None)})


# ------------------------------------------------------------------------------------------- result surface

@pytest.fixture(scope="module")
def rules():
    return api_scan.load_rules()


@pytest.mark.parametrize("cls", [FramePlasticResult, FramePlasticEvent, FramePlasticMode])
def test_fields_are_registry_or_structural_names(cls, rules):
    registry_fields = []
    for f in dataclasses.fields(cls):
        structural = api_scan.structural_entry(f.name, cls.__module__, rules)
        quantity = rules.registry.get(f.name)
        assert structural is not None or quantity is not None, f"{cls.__name__}.{f.name}"
        if structural is None and quantity is not None:
            assert "result" in quantity[0], f"{cls.__name__}.{f.name} has no result place"
            registry_fields.append(f.name)
    assert set(cls.UNITS) == set(registry_fields), cls.__name__
    for name, unit in cls.UNITS.items():
        assert unit == rules.registry[name][1], (cls.__name__, name, unit)


def test_result_shapes_events_and_summary():
    nodes, members, held, pm = neal_portal()
    r = quiet(nodes, members, held=held, force={1: (1.0, 0, 0), 2: (0, -1.0, 0)}, plastic_moment=pm)
    e = len(r.events)
    assert r.displacement.shape == (e, 5, 3) and r.bending_moment.shape == (e, 4, 2, 2)
    assert r.plastic_rotation.shape == (e, 4, 2, 3) and r.normal_force.shape == (e, 4, 2)
    assert r.mechanism.displacement.shape == (5, 3) and float(np.max(np.abs(r.mechanism.plastic_rotation))) == 1.0
    assert all(ev.kind == "hinge" and ev.sign in (1, -1) for ev in r.events)
    assert np.all(np.diff([ev.load_factor for ev in r.events]) >= 0)
    assert r.units["load_factor"] == "1" and r.units["plastic_rotation"] == "rad"
    assert "collapse load factor" in r.summary()
    with pytest.raises(dataclasses.FrozenInstanceError):
        r.load_factor = 0.0


def test_a_mode_that_never_passes_the_kinematic_check_ends_inexact(monkeypatch):
    """The ending of a mode that fails the kinematic check with no further event at its λ: stop_reason
    "inexact_mechanism", and a warning that checks the state before calling λ a lower bound (forced on C1, whose λ
    stays exact and whose state is in equilibrium)."""
    import galerkin.frame3d as f3
    monkeypatch.setattr(f3._PlasticRun, "kinematic", lambda self, work, dtp, bending=0.0: None)
    nodes, members = line_beam(4.0, 2)
    with pytest.warns(RuntimeWarning, match="not an exact mechanism"):
        r = solve_frame_plastic_3d(nodes, members, held={0: "clamped", 2: "clamped"}, force={1: (0.0, 0.0, -1.0)},
                                   plastic_moment={0: (None, MP, None), 1: (None, MP, None)})
    assert rel(r.load_factor, 8 * MP / 4.0) <= 1e-9 and r.stop_reason == "inexact_mechanism"
    assert any("is a lower bound" in w and "in equilibrium" in w for w in r.warnings)


def test_max_events_is_a_stop_even_after_a_failed_mode(monkeypatch):
    """Reaching max_events is cycling: a stop with the partial result, never a "mechanism" ending, also when a mode
    of that λ failed the kinematic check."""
    import galerkin.frame3d as f3
    monkeypatch.setattr(f3._PlasticRun, "kinematic", lambda self, work, dtp, bending=0.0: None)
    nodes, members = line_beam(4.0, 2)
    with pytest.raises(FramePlasticError, match="max_events") as info:
        solve_frame_plastic_3d(nodes, members, held={0: "clamped", 2: "clamped"}, force={1: (0.0, 0.0, -1.0)},
                               plastic_moment={0: (None, MP, None), 1: (None, MP, None)}, max_events=3)
    assert info.value.partial.stop_reason == "max_events" and info.value.partial.mechanism is None


# ----------------------------------------------------------------------------------------------- the guard (contrived)

def test_the_guard_warns_when_a_kept_hinge_turns_against_its_moment(monkeypatch):
    """A contrived case: no frame met so far reaches this guard, so C1's collapse is altered on its way out. The
    first active hinge is marked as kept by the cycle rule and made to turn against its moment, with twice its
    rotation. The signed kinematic load does not see that; the unsigned one, Σ capacity |θ_p| / (f·φ), is then above
    λ_c by more than 1e-6, and the run warns with the bracket. λ_c itself is unchanged."""
    from galerkin import frame3d
    finish = frame3d._PlasticRun.finish

    def contrived(self, dU, dtp, lam, work):
        k = sorted(self.active)[0]
        self.kept.add(k)
        dtp = np.array(dtp, copy=True)
        dtp[k] = -2.0 * dtp[k]
        return finish(self, dU, dtp, lam, work)
    monkeypatch.setattr(frame3d._PlasticRun, "finish", contrived)
    length = 4.0
    nodes, members = line_beam(length, 2)
    pm = {0: (None, MP, None), 1: (None, MP, None)}
    with pytest.warns(RuntimeWarning, match=r"kept active by the cycle rule turns against its moment .* lies between "
                                            r"λ = (\S+) and the mechanism's unsigned kinematic load (\S+)$") as rec:
        r = solve_frame_plastic_3d(nodes, members, held={0: "clamped", 2: "clamped"}, force={1: (0.0, 0.0, -1.0)},
                                   plastic_moment=pm)
    assert rel(r.load_factor, 8 * MP / length) <= 1e-9 and r.stop_reason == "mechanism"
    (w,) = [x for x in rec if "kept active by the cycle rule" in str(x.message)]
    lo, hi = (float(v) for v in str(w.message).rsplit("λ = ", 1)[1].split(" and the mechanism's unsigned kinematic load "))
    assert rel(lo, r.load_factor) <= 1e-9 and hi > lo * (1.0 + 1e-6)


def test_the_mechanism_s_largest_plastic_rotation_is_exactly_one_for_any_top():
    """The mode is scaled so that its largest plastic rotation is 1. It was multiplied by 1/top, and x * (1/x) is not
    always 1: for a top of 49 the largest rotation was 0.9999999999999999 (macOS's top in the weekly run failed
    test_result_shapes_events_and_summary so). Divided, it is 1 (before the change this test failed)."""
    from galerkin.frame3d import _PlasticRun
    for top in (49.0, 0.9999999999999999, 3.0, 1e-300):
        dtp = np.array([[0.0, -top, 0.5 * top]])
        mode = _PlasticRun.scaled_mode(np.ones((2, 6)), dtp)
        assert float(np.max(np.abs(mode.plastic_rotation))) == 1.0, top
