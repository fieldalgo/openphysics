# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Frame buckling with released member ends (criteria registered before the fix, 2026-12-23).

A pin's axis turns with its node, so the moment that passes a hinge about the other axes works on θ×Φ/2; without that
term the load factors below were up to 2.05 times too high. H1 values of an independent geometrically exact beam
(written without galerkin; Richardson from two meshes); H2 the hinge replaced by a member 1 mm long that is soft about
the released axis only; H3 a sleeve, against the independent beam with such a member; H4 reversal, numbering, rotation
and the side of the hinge; H5 the term against second differences of the work with exact rotations; H7 injected faults;
T1 a load above the axis on a rigid arm against a Ritz solution. H6 (a frame without releases keeps every bit) was
measured when the term was added.
"""
import math

import numpy as np
import pytest
from galerkin import frame3d as fr
from galerkin.frame3d import Member, general_section, i_section, solve_frame_buckling_3d
from scipy.linalg import eig
from scipy.spatial.transform import Rotation

E, G, B, H = 2e11, 8e10, 0.01, 0.1
A, STRONG, WEAK, J = B*H, B*H**3/12, H*B**3/12, H*B**3/3*(1 - 0.63*B/H)
AXES = ("rx", "ry", "rz")


def section(area=A, strong=STRONG, weak=WEAK, twist=J, shear=1e4):
    return general_section(cross_section_area=area, second_moment_of_area=(strong, weak), torsion_constant=twist,
                           shear_correction_factor=(shear, shear))


def member(a, b, side=(0, 1.0, 0), released=(), section=section()):
    return Member(a, b, section=section, youngs_modulus=E, shear_modulus=G, orientation=tuple(side), released=released)


def lowest(nodes, members, held, force):
    return float(solve_frame_buckling_3d(nodes, members, held=held, force=force).load_factor[0])


def soft(component):
    """A stiff section soft in one component: 1 mm of it is a spring of 1e-4 E I per metre, too soft to act as anything
    but a hinge and still too stiff to buckle by itself. The one soft in twist has a small Ip/A for the same reason."""
    if component == "rx":
        return section(area=A*1e4, twist=J*1e-7)
    strong, weak = (STRONG*1e-7, STRONG*1e2) if component == "ry" else (STRONG*1e2, WEAK*1e-7)
    return section(A*1e2, strong, weak, J*1e4)


def polyline(corners, hinge, parts, component, replaced=False):
    """Corners joined by ``parts`` members each; the start of leg ``hinge`` is released in ``component``, or joined by a
    soft member 1 mm long. Returns (nodes, members, node index of every corner)."""
    nodes, members, at = [np.array(corners[0], float)], [], [0]
    for leg, (a, b) in enumerate(zip(corners[:-1], corners[1:])):
        a, b = np.array(a, float), np.array(b, float)
        if leg == hinge and replaced:
            a = a + (b - a)*1e-3/np.linalg.norm(b - a)
            nodes.append(a)
            members.append(member(len(nodes) - 2, len(nodes) - 1, section=soft(component)))
        for k in range(1, parts + 1):
            nodes.append(a + (b - a)*k/parts)
            released = ((component, "start"),) if leg == hinge and k == 1 and not replaced else ()
            members.append(member(len(nodes) - 2, len(nodes) - 1, released=released))
        at.append(len(nodes) - 1)
    return np.array(nodes), members, at


BEAM = [(0, 0, 0), (2, 0, 0), (4, 0, 0)]
PORTAL = [(0, 0, 0), (0, 0, 2), (1.5, 0, 2), (3, 0, 2), (3, 0, 0)]
SWAY = {2: (0, 0, -1.0), 1: (0.3, 0, 0)}
#: corners, released leg, component, support of the last corner, {corner: force}, factor of the independent beam
CASES = {
    "clamped, rz at 2 m": (BEAM, 1, "rz", "clamped", {1: (0, 0, -1.0)}, 2273.64),
    "fork, rx at 1 m": ([(0, 0, 0), (1, 0, 0), (4, 0, 0)], 1, "rx", ("uy", "rx"), {2: (0, 0, -1.0)}, 582.35),
    "uy held, rz at 3 m": ([(0, 0, 0), (3, 0, 0), (4, 0, 0)], 1, "rz", ("uy",), {2: (0, 0, -1.0)}, 334.73),
    "portal, rz at a corner": (PORTAL, 1, "rz", "clamped", SWAY, 1366.77),
    "portal, rx at mid-span": (PORTAL, 2, "rx", "clamped", SWAY, 1508.95),
}


def factor(case, parts, replaced=False, component=None):
    corners, leg, comp, end, force, _ = CASES[case]
    nodes, members, at = polyline(corners, leg, parts, component or comp, replaced)
    return float(solve_frame_buckling_3d(nodes, members, held={0: "clamped", at[-1]: end},
                                         force={at[k]: v for k, v in force.items()}).load_factor[0])


def extrapolated(case, coarse=16, **kwargs):
    a, b = (factor(case, n, **kwargs) for n in (coarse, 2*coarse))
    return b + (b - a)/3


@pytest.mark.parametrize("case", CASES)
def test_h1_the_independent_beam(case, record_property):
    error = extrapolated(case)/CASES[case][-1] - 1
    record_property("h1", {"case": case, "error": error})
    assert abs(error) <= 1e-3, error


@pytest.mark.parametrize("case", CASES)
def test_h2_a_short_soft_member_in_place_of_the_hinge(case, record_property):
    error = factor(case, 16)/factor(case, 16, replaced=True) - 1
    record_property("h2", {"case": case, "error": error})
    assert abs(error) <= 2e-3, error


#: an angle frame clamped at both ends, its weak axis in its plane, a sleeve (ux released) at the second corner, forces;
#: factors of the independent beam, the sleeve 1 mm of a member 1e-12 times as stiff along its axis
SLEEVES = [([(0, 0, 0), (1, 0, 0), (2, 0, 0), (2, 0, -1.5)], {1: (0, 0, -1.0)}, 7436.5),
           ([(0, 0, 0), (1, 0, 0), (2, 0, 0), (2, 0, -1.5)], {2: (1.0, 0, 0)}, 6337.5),
           ([(0, 0, 0), (0, 0, 1), (0, 0, 2), (2, 0, 2)], {2: (0, 0, -1.0)}, 18038.0)]


def sleeve(corners, force, parts):
    nodes, members, at = polyline(corners, 1, parts, "ux")
    flat = section(strong=WEAK, weak=STRONG)
    members = [member(m.start, m.end, m.orientation, m.released, flat) for m in members]
    return lowest(nodes, members, {0: "clamped", at[-1]: "clamped"}, {at[k]: v for k, v in force.items()})


@pytest.mark.parametrize("corners, force, reference", SLEEVES)
def test_h3_a_sliding_end_turns_with_its_node(corners, force, reference, monkeypatch, record_property):
    a, b = (sleeve(corners, force, n) for n in (16, 32))
    error = (b + (b - a)/3)/reference - 1
    monkeypatch.setitem(fr.INJECT, "release", 0.0)
    without = sleeve(corners, force, 32)/reference - 1
    record_property("h3", {"error": error, "without the term": without})
    assert abs(error) <= 2e-3 and without > 0.5


def random_frame(rng):
    """A bent chain of 5 nodes with a branch; one to three axes released where exactly two members meet."""
    nodes = np.cumsum(np.vstack([np.zeros(3), rng.uniform(0.5, 1.2, (4, 3))*rng.choice([-1, 1], (4, 3))]), axis=0)
    nodes = np.vstack([nodes, nodes[2] + rng.uniform(0.4, 1.0, 3)])
    ends = [(0, 1), (1, 2), (2, 3), (3, 4), (2, 5)]
    sides = rng.standard_normal((5, 3))
    axes = tuple(rng.choice(AXES, rng.integers(1, 4), replace=False))
    held = {0: "clamped", 4: ("ux", "uy", "uz"), 5: "clamped"}
    return nodes, ends, sides, axes, held, {1: rng.standard_normal(3), 3: rng.standard_normal(3)}


def test_h4_numbering_direction_rotation_and_the_side_of_the_hinge(record_property):
    rng, worst = np.random.default_rng(4), {}
    for _ in range(20):
        nodes, ends, sides, axes, held, force = random_frame(rng)
        released, start = (tuple((a, end) for a in axes) for end in ("end", "start"))
        # the hinge of member 0 at node 1, where member 1 starts; its axes are those of member 0
        members = [member(*e, s, released if k == 0 else ()) for k, (e, s) in enumerate(zip(ends, sides))]
        base = lowest(nodes, members, held, force)
        back = [member(b, a, s, start if k == 0 else ())
                for k, ((a, b), s) in enumerate(zip(ends, sides))]
        found = {"reversed": lowest(nodes, back, held, force)}
        order = rng.permutation(len(nodes))
        place = np.argsort(order)
        found["renumbered"] = lowest(nodes[order], [member(place[m.start], place[m.end], m.orientation, m.released)
                                                    for m in members],
                                     {int(place[a]): h for a, h in held.items()},
                                     {int(place[a]): f for a, f in force.items()})
        r = Rotation.random(random_state=int(rng.integers(1 << 30))).as_matrix()
        clamps = {0: "clamped", 4: ("ux", "uy", "uz"), 5: "clamped"}
        found["turned"] = lowest(nodes @ r.T, [member(m.start, m.end, r @ np.array(m.orientation), m.released)
                                               for m in members], clamps, {a: r @ f for a, f in force.items()})
        # a straight joint, so that the hinge can move to the other member with the same axes
        line = nodes.copy()
        line[2] = line[1] + (line[1] - line[0])*0.8
        side = tuple(sides[0])
        one = [member(0, 1, side, released), member(1, 2, side)] + [member(*e, s) for e, s in zip(ends[2:], sides[2:])]
        two = [member(0, 1, side), member(1, 2, side, start)] + one[2:]
        straight = lowest(line, one, held, force)
        for name, value in found.items():
            worst[name] = max(worst.get(name, 0.0), abs(value/base - 1))
        worst["other side"] = max(worst.get("other side", 0.0), abs(lowest(line, two, held, force)/straight - 1))
    record_property("h4", worst)
    assert max(worst.values()) <= 1e-8, worst


def test_h5_the_term_is_the_second_variation_with_exact_rotations(record_property):
    rng, worst = np.random.default_rng(5), 0.0
    for _ in range(20):
        comps = tuple(rng.choice(("ux",) + AXES, rng.integers(1, 5), replace=False))
        end = rng.integers(2)
        model = fr._Model(rng.standard_normal((2, 3)), [
            member(0, 1, rng.standard_normal(3), tuple((c, fr._ENDS[end]) for c in comps))])
        ends = rng.standard_normal(12)
        for c in comps:
            ends[6*end + fr.COMPONENTS.index(c)] = 0.0                          # a released end carries none
        frame, dof = model.frames[0], model.dof[end]
        private = {c: model.size - len(comps) + k for k, (_, c, _) in enumerate(model.private)}

        def work(q):
            turn = Rotation.from_rotvec(frame @ q[dof[3:]])
            pin = np.array([q[private[c]] - frame[k] @ q[dof[3:]] if c in private else 0.0 for k, c in enumerate(AXES)])
            place = frame @ q[dof[:3]]
            if "ux" in private:
                place = place + (q[private["ux"]] - place[0])*turn.as_matrix()[:, 0]
            both = (turn*Rotation.from_rotvec(pin)).as_rotvec()
            return ends[6*end:6*end + 3] @ place + ends[6*end + 3:6*end + 6] @ both
        q, step = rng.standard_normal(model.size), 1e-3
        exact = (-work(2*step*q) + 16*work(step*q) + 16*work(-step*q) - work(-2*step*q))/(12*step**2)
        found = float(q @ (fr._release_terms(model, [ends]) @ q))
        worst = max(worst, abs(found - exact)/max(abs(found), 1.0))
    record_property("h5", worst)
    assert worst <= 1e-6


@pytest.mark.parametrize("value", [0.0, -1.0])
def test_h7_without_the_term_or_with_its_sign_turned(value, monkeypatch, record_property):
    monkeypatch.setitem(fr.INJECT, "release", value)
    errors = [extrapolated(case)/CASES[case][-1] - 1 for case in list(CASES)[:3]]
    record_property("h7", {"value": value, "errors": errors})
    assert min(errors) > 10*1e-3


def ritz_load_above_the_axis(length, weak, twist, height, warping=0.0, terms=40):
    """Mid-span force on simple supports with forks, ``height`` above the axis, twist a sine series: the smallest P of
    [GJ ∫φ'² + E Iw ∫φ''² - P e φ(L/2)² - P² ∫ (x/2)² φ²/EI] = 0 (Timoshenko and Gere)."""
    x = (np.arange(4000) + 0.5)*length/4000
    n = np.arange(1, 2*terms, 2)*np.pi/length
    shape = np.sin(np.outer(n, x))
    bend = np.minimum(x, length - x)/2
    k = np.diag((twist*n**2 + warping*n**4)*length/2)
    middle = np.sin(n*length/2)
    first, second = height*np.outer(middle, middle), (shape*bend**2) @ shape.T*length/4000/weak
    zero, one = np.zeros_like(k), np.eye(terms)
    values = eig(np.block([[zero, one], [k, -first]]), np.block([[one, zero], [zero, second]]), right=False)
    values = values[np.isfinite(values) & (abs(values.imag) < 1e-6*abs(values))].real
    return values[values > 0].min()


@pytest.mark.parametrize("length", [6.0, 12.0])
def test_t1_a_load_on_the_top_flange_by_a_rigid_arm(length, record_property):
    s = i_section(height=0.3, flange_width=0.15, flange_thickness=0.0107, web_thickness=0.0071, poisson_ratio=0.25)
    parts, modulus, shear = 32, 2e11, 8e10
    nodes = np.vstack([np.outer(np.linspace(0, length, parts + 1), (1.0, 0, 0)), [length/2, 0, 0.15]])
    # shear is made stiff, as the reference has none
    stiff = general_section(cross_section_area=s.cross_section_area, second_moment_of_area=s.second_moment_of_area,
                            torsion_constant=s.torsion_constant, shear_correction_factor=(1e4, 1e4))
    arm = general_section(cross_section_area=1.0, second_moment_of_area=(1.0, 1.0), torsion_constant=1.0,
                          shear_correction_factor=(1.0, 1.0))
    beam = [Member(k, k + 1, section=stiff, youngs_modulus=modulus, shear_modulus=shear, orientation=(0, 1.0, 0))
            for k in range(parts)]
    members = beam + [Member(parts//2, parts + 1, section=arm, youngs_modulus=modulus, shear_modulus=shear,
                             orientation=(0, 1.0, 0))]
    held = {0: ("ux", "uy", "uz", "rx"), parts: ("uy", "uz", "rx")}
    weak, twist = modulus*s.second_moment_of_area[1], shear*s.torsion_constant
    top, axis = (lowest(nodes, members, held, {at: (0, 0, -1.0)}) for at in (parts + 1, parts//2))
    reference = [ritz_load_above_the_axis(length, weak, twist, e) for e in (0.15, 0.0)]
    record_property("t1", {"length": length, "errors": [top/reference[0] - 1, axis/reference[1] - 1],
                           "axis over top": axis/top - 1})
    assert math.isclose(top, reference[0], rel_tol=1e-2) and math.isclose(axis, reference[1], rel_tol=1e-2)
    # the documentation's number: the load modelled on the axis against one on the flange of a beam with warping stiffness
    real = ritz_load_above_the_axis(length, weak, twist, 0.15, warping=weak*(0.3 - 0.0107)**2/4)
    assert 0.11 < axis/real - 1 < 0.16
