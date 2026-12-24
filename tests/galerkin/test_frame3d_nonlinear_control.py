# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.frame3d.solve_frame_3d_nonlinear: outcomes of the path control that must not be silent.

- A mechanism is refused before the path starts, with ``solve_frame_3d``'s mechanism test and words, and a converged
  state whose tangent that test calls singular stops the path with the typed error.
- A load-controlled step that jumps (snap-through past a limit point) warns or raises, also when its displacement
  increment does not stand out against the previous step's; ordinary paths stay free of warnings.
"""
import math
import warnings

import numpy as np
import pytest

import frame3d_nonlinear_cases as cases
from galerkin.frame3d import (FrameNonlinearError, Member, rectangle_section, solve_frame_3d,
                              solve_frame_3d_nonlinear)

E, NU = 210e9, 0.3
G = E / (2 * (1 + NU))
MECHANISM = "the frame is a mechanism or not supported enough"


# ------------------------------------------------------------------------------------------- mechanisms

def pinned_inclined_beam():
    """A 4 m beam along (0.8, 0, 0.6), both ends pinned (free to twist), 5 kN at midspan."""
    axis = np.array([0.8, 0.0, 0.6])
    nodes = np.array([0.0 * axis, 2.0 * axis, 4.0 * axis])
    sec = rectangle_section(width=0.1, height=0.2, poisson_ratio=NU)
    members = [Member(i, i + 1, section=sec, youngs_modulus=E, shear_modulus=G, orientation=(0, 1, 0))
               for i in range(2)]
    return nodes, members, {0: "pinned", 2: "pinned"}, {1: (0.0, -5e3, 0.0)}


def test_a_beam_free_to_twist_is_refused_with_the_linear_words():
    nodes, members, held, force = pinned_inclined_beam()
    with pytest.raises(ValueError, match=MECHANISM) as linear:
        solve_frame_3d(nodes, members, held=held, force=force)
    with pytest.raises(FrameNonlinearError, match=MECHANISM) as info:
        solve_frame_3d_nonlinear(nodes, members, held=held, force=force, load_factors=[0.5, 1.0])
    assert "1 free motion(s)" in str(linear.value) and "1 free motion(s)" in str(info.value)
    assert info.value.path.load_factor.tolist() == [0.0]
    with pytest.raises(FrameNonlinearError, match=MECHANISM):
        solve_frame_3d_nonlinear(nodes, members, held=held, force=force, control="arc_length")


@pytest.mark.parametrize("inclination", np.linspace(0.0, math.pi, 7))
def test_an_unsupported_frame_under_balanced_loads_is_refused(inclination):
    """An unsupported L-shaped frame in a plane inclined about x, pulled by balanced forces at its two ends."""
    c, s = math.cos(inclination), math.sin(inclination)
    turn = np.array([[1.0, 0.0, 0.0], [0.0, c, -s], [0.0, s, c]])
    nodes = np.array([[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.0, 1.5, 0.0]]) @ turn.T
    sec = rectangle_section(width=0.1, height=0.2, poisson_ratio=NU)
    members = [Member(0, 1, section=sec, youngs_modulus=E, shear_modulus=G, orientation=tuple(turn[:, 2])),
               Member(1, 2, section=sec, youngs_modulus=E, shear_modulus=G, orientation=tuple(turn[:, 2]))]
    pull = (nodes[2] - nodes[0]) / np.linalg.norm(nodes[2] - nodes[0]) * 1e4
    force = {0: tuple(-pull), 2: tuple(pull)}
    with pytest.raises(ValueError, match=MECHANISM):
        solve_frame_3d(nodes, members, force=force)
    for control, options in (("load", dict(load_factors=[1.0, 2.0])), ("arc_length", {})):
        with pytest.raises(FrameNonlinearError, match=MECHANISM + r": 6 free motion\(s\)"):
            solve_frame_3d_nonlinear(nodes, members, force=force, control=control, **options)


def _column_count(load_factor):
    """A clamped column of 4 elements under an axial tip load: (outcome, message) at one load factor."""
    sec = rectangle_section(width=0.05, height=0.08, poisson_ratio=NU)
    nodes = np.c_[np.linspace(0.0, 3.0, 5), np.zeros((5, 2))]
    members = [Member(i, i + 1, section=sec, youngs_modulus=E, shear_modulus=G, orientation=(0, 1, 0))
               for i in range(4)]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        try:
            r = solve_frame_3d_nonlinear(nodes, members, held={0: "clamped"}, force={4: (-1.0, 0.0, 0.0)},
                                         load_factors=[load_factor])
        except FrameNonlinearError as exc:
            return "raised", exc
    return int(r.negative_eigenvalue_count[-1]), None


def test_a_converged_state_with_a_singular_tangent_stops_the_path():
    """Bisection on the load factor to the column's first buckling load, by the negative-eigenvalue count. As the
    load closes on it, a state is reached whose tangent the mechanism test calls singular: the path stops there
    with the typed error, which carries that converged state, instead of continuing from a singular stiffness."""
    lo, hi = 1.0, 1e5
    assert _column_count(lo)[0] == 0 and _column_count(hi)[0] >= 1
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        outcome, exc = _column_count(mid)
        if outcome == "raised":
            break
        lo, hi = (mid, hi) if outcome == 0 else (lo, mid)
    else:
        pytest.fail(f"no state was called singular; the bracket closed at {lo!r}, {hi!r}")
    assert "singular by the linear solver's mechanism test" in str(exc) and MECHANISM in str(exc)
    assert exc.path.load_factor.tolist() == [0.0, mid]


# ------------------------------------------------------------------------------------------- jumps under load control

TRUSS_P_MAX = cases.TRUSS_LIMITS[0][0]
#: the 7-element toggle's snap load (G13)
TOGGLE_P_MAX = 33.93789


def load_controlled(model, factors):
    """("raised", message) or ("warned" | "silent", the jump warnings, result) of a load-controlled run."""
    nodes, members, held, loads = model[:4]
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", RuntimeWarning)
        try:
            r = solve_frame_3d_nonlinear(nodes, members, held=held, load_factors=factors, **loads)
        except FrameNonlinearError as exc:
            return "raised", str(exc), exc.path
    jumps = tuple(w for w in r.warnings if "another branch" in w)     # the increment ratio's or the jump check's
    assert {str(w.message) for w in caught} >= set(r.warnings)
    return ("warned" if jumps else "silent"), jumps, r


def test_the_truss_loaded_to_three_limit_loads_in_one_step_warns():
    outcome, jumps, r = load_controlled(cases.two_bar_truss(), [3.0 * TRUSS_P_MAX])
    assert outcome == "warned", jumps
    assert r.displacement[-1, 2, 1] < -0.2                  # it converged on the inverted branch, uy -0.236


@pytest.mark.parametrize("steps", [10, 40])
def test_the_toggle_loaded_past_its_snap_load_in_equal_steps_warns(steps):
    model = cases.toggle(7, 0.02985)
    outcome, jumps, r = load_controlled(model, np.linspace(1.1 * TOGGLE_P_MAX / steps, 1.1 * TOGGLE_P_MAX, steps))
    assert outcome == "warned", jumps
    apex, rise = model[4], model[5]
    assert r.displacement[-1, apex, 1] < -rise              # snapped through, uy -0.512
    first = min(int(np.argmin(np.abs(r.load_factor - float(w.split()[2].rstrip(":"))))) for w in jumps)
    assert r.load_factor[first - 1] < TOGGLE_P_MAX < r.load_factor[first]   # the step that holds the snap


@pytest.mark.parametrize("start, end", [(0.5, 1.2), (0.99, 1.01), (0.9999, 1.0001)])
def test_the_truss_stepped_across_its_limit_from_below_warns_or_raises(start, end):
    outcome, jumps, _ = load_controlled(cases.two_bar_truss(), [start * TRUSS_P_MAX, end * TRUSS_P_MAX])
    assert outcome in ("warned", "raised"), jumps


@pytest.mark.parametrize("start, end", [(0.99, 1.01), (0.95, 1.5), (0.95, 3.0)])
def test_the_toggle_stepped_across_its_snap_from_below_warns_or_raises(start, end):
    outcome, jumps, _ = load_controlled(cases.toggle(7, 0.02985), [0.5 * TOGGLE_P_MAX, start * TOGGLE_P_MAX,
                                                                    end * TOGGLE_P_MAX])
    assert outcome in ("warned", "raised"), jumps


@pytest.mark.parametrize("name, model, factors", [
    ("the toggle below 0.9 P_max", cases.toggle(7, 0.02985), np.linspace(0.09, 0.9, 10) * TOGGLE_P_MAX),
    ("the shallower toggle, stiffening", cases.toggle(7, 0.0247), np.linspace(4.0, 40.0, 10)),
    ("the truss to 0.99 P_max in one step", cases.two_bar_truss(), [0.99 * TRUSS_P_MAX]),
    ("the 45 degree bend in one step", cases.bend(8), [600.0]),
    ("Lee's frame below its limit", cases.lee_frame(10), np.linspace(0.18, 1.8, 10)),
])
def test_smooth_load_controlled_paths_do_not_warn(name, model, factors):
    outcome, jumps, r = load_controlled(model, factors)
    assert outcome == "silent" and r.warnings == (), r.warnings


# ------------------------------------------------------------------------------------------- the arc-length default

@pytest.mark.parametrize("per_member", [2, 7])
def test_the_default_arc_length_does_not_depend_on_the_size_of_the_load(per_member):
    """The toggle under q × c, c = 100, 1000 and 1e4, with the default start and step bounds: the same path in λ c.

    The arc-length constraint has no load term, so with a start and bounds that do not depend on c every step is
    the same up to the convergence test, whose scale ‖c q̂‖ + ‖f_int‖ does depend on c. With the same iteration
    counts (asserted) the states then differ only within the residual tolerance, 1e-10 of that scale; 1e-9 of the
    largest λ c and of the rise leaves a factor 10 over it (measured: at most 8e-15)."""
    nodes, members, held, loads, apex, rise = cases.toggle(per_member, 0.02985)
    runs = {}
    for c in (100.0, 1000.0, 1e4):
        r = solve_frame_3d_nonlinear(nodes, members, held=held, force={apex: (0.0, -c, 0.0)}, control="arc_length",
                                     arc_length=dict(stop_displacement=(apex, "uy", -2.0 * rise)))
        assert [p.kind for p in r.critical_points] == ["limit", "limit"], (c, r.critical_points)
        assert r.warnings == ()
        runs[c] = r
    ref = runs[100.0]
    for c, r in runs.items():
        assert np.array_equal(r.iteration_count, ref.iteration_count), c
        scale = float(np.max(np.abs(ref.load_factor))) * 100.0
        assert np.max(np.abs(r.load_factor * c - ref.load_factor * 100.0)) <= 1e-9 * scale
        assert np.max(np.abs(r.displacement - ref.displacement)) <= 1e-9 * rise
        for p, q in zip(r.critical_points, ref.critical_points):
            assert abs(p.load_factor * c - q.load_factor * 100.0) <= 1e-9 * scale


@pytest.mark.parametrize("name, model, options, limits", [
    ("the toggle, 2 elements per member, Δs from 1 to 2", cases.toggle(2, 0.02985),
     dict(initial=1.0, maximum=2.0), (34.3028729, 31.4126393)),
    ("the truss, Δs from 5", cases.two_bar_truss(), dict(initial=5.0), cases.TRUSS_LIMITS),
])
def test_a_long_arc_step_is_shortened_by_the_turn_of_the_path(name, model, options, limits):
    """An arc length long enough to step over both limit points in one step: the turn limit repeats such a step
    shorter, so both are found (the toggle's limits as found with the default steps)."""
    nodes, members, held, loads = model[:4]
    node = 2 if len(model) == 4 else model[4]
    stop = -0.25 if len(model) == 4 else -2.0 * model[5]
    r = solve_frame_3d_nonlinear(nodes, members, held=held, control="arc_length", **loads,
                                 arc_length=dict(stop_displacement=(node, "uy", stop), **options))
    found = [(p.kind, p.load_factor) for p in r.critical_points]
    assert [k for k, _ in found] == ["limit", "limit"], found
    for (_, lam), ref in zip(found, limits):
        ref = ref[0] if isinstance(ref, tuple) else ref
        assert lam == pytest.approx(ref, rel=1e-6)


# ------------------------------------------------------------------------------------------- why the path ended

def test_arc_length_lands_on_the_stop_load_factor():
    """The 45° bend to P = 600 with the default steps: the last state is at 600 exactly, and says so."""
    nodes, members, held, loads = cases.bend(8)
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        r = solve_frame_3d_nonlinear(nodes, members, held=held, control="arc_length",
                                     arc_length=dict(stop_load_factor=600.0), **loads)
    assert r.stop_reason == "stop_load_factor" and r.load_factor[-1] == 600.0
    assert np.all(r.load_factor[:-1] < 600.0) and r.warnings == ()


@pytest.mark.parametrize("stop", [-0.25, -0.1])
def test_arc_length_lands_on_the_stop_displacement(stop):
    nodes, members, held, loads = cases.two_bar_truss()
    r = solve_frame_3d_nonlinear(nodes, members, held=held, control="arc_length",
                                 arc_length=dict(initial=0.01, maximum=0.02, stop_displacement=(2, "uy", stop)),
                                 **loads)
    assert r.stop_reason == "stop_displacement"
    assert 0.0 <= stop - r.displacement[-1, 2, 1] <= 1e-12 * abs(stop)     # on the target, the stop holding
    assert np.all(r.displacement[:-1, 2, 1] > stop)


def test_a_path_that_runs_out_of_steps_says_so():
    nodes, members, held, loads = cases.bend(8)
    with pytest.warns(RuntimeWarning, match="max_steps = 10 .* before reaching stop_load_factor = 600"):
        r = solve_frame_3d_nonlinear(nodes, members, held=held, control="arc_length",
                                     arc_length=dict(stop_load_factor=600.0, max_steps=10), **loads)
    assert r.stop_reason == "max_steps" and len(r.load_factor) == 11 and r.load_factor[-1] < 600.0
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)                 # no stop condition: the budget is the end
        r = solve_frame_3d_nonlinear(nodes, members, held=held, control="arc_length",
                                     arc_length=dict(max_steps=5), **loads)
    assert r.stop_reason == "max_steps" and r.warnings == ()


def test_load_control_and_errors_report_why_the_path_ended():
    nodes, members, held, loads = cases.bend(8)
    r = solve_frame_3d_nonlinear(nodes, members, held=held, load_factors=[100.0, 200.0], **loads)
    assert r.stop_reason == "load_factors"
    nodes, members, held, loads = cases.two_bar_truss()
    with pytest.raises(FrameNonlinearError) as info:
        solve_frame_3d_nonlinear(nodes, members, held=held, load_factors=[1e-5, 3e-4], iteration_limit=1, **loads)
    assert info.value.path.stop_reason == "error"


def test_on_state_reports_every_kept_state_and_leaves_the_path_unchanged():
    nodes, members, held, loads = cases.bend(8)
    seen = []
    kw = dict(held=held, control="arc_length", arc_length=dict(stop_load_factor=600.0), **loads)
    plain = solve_frame_3d_nonlinear(nodes, members, **kw)
    r = solve_frame_3d_nonlinear(nodes, members, on_state=lambda k, lam: seen.append((k, lam)), **kw)
    assert seen == [(k, float(v)) for k, v in enumerate(r.load_factor) if k > 0]
    assert np.array_equal(r.displacement, plain.displacement) and r.stop_reason == plain.stop_reason


@pytest.mark.parametrize("control", ["load", "arc_length"])
def test_on_state_words_end_the_path_with_the_states_so_far(control):
    """A str from on_state ends the path after that state (stop_reason "caller"), every earlier state kept as it
    is without the callback; on the last state of a path its return is ignored."""
    nodes, members, held, loads = cases.bend(8)
    kw = dict(load_factors=[100.0, 200.0, 300.0, 400.0]) if control == "load" else \
        dict(control="arc_length", arc_length=dict(stop_load_factor=600.0))
    plain = solve_frame_3d_nonlinear(nodes, members, held=held, **kw, **loads)
    r = solve_frame_3d_nonlinear(nodes, members, held=held, on_state=lambda k, lam: "enough" if k == 2 else None,
                                 **kw, **loads)
    assert r.stop_reason == "caller" and len(r.load_factor) == 3
    assert np.array_equal(r.displacement, plain.displacement[:3])
    last = len(plain.load_factor) - 1
    r = solve_frame_3d_nonlinear(nodes, members, held=held, on_state=lambda k, lam: "enough" if k == last else None,
                                 **kw, **loads)
    assert r.stop_reason == plain.stop_reason and len(r.load_factor) == last + 1


def test_on_state_is_checked():
    nodes, members, held, loads = cases.bend(8)
    with pytest.raises(ValueError, match="on_state must be a callable"):
        solve_frame_3d_nonlinear(nodes, members, held=held, load_factors=[100.0], on_state=3, **loads)
    with pytest.raises(TypeError, match="on_state must return None or a non-empty str"):
        solve_frame_3d_nonlinear(nodes, members, held=held, load_factors=[100.0, 200.0], on_state=lambda k, l: "",
                                 **loads)


# ------------------------------------------------------------------------------------------- bifurcations, meshes

def pinned_arch(n, half_angle):
    """A circular arch of radius 10 and the given half-angle (degrees), pinned at both ends, n straight elements,
    a 0.1 × 0.1 steel section, 100 kN down at the crown; in its plane (out of plane held)."""
    ha = math.radians(half_angle)
    phi = np.linspace(-ha, ha, n + 1)
    nodes = np.c_[10.0 * np.sin(phi), 10.0 * (np.cos(phi) - math.cos(ha)), np.zeros(n + 1)]
    sec = rectangle_section(width=0.1, height=0.1, poisson_ratio=NU)
    members = [Member(i, i + 1, section=sec, youngs_modulus=E, shear_modulus=G, orientation=(0, 0, 1))
               for i in range(n)]
    held = {i: ("uz", "rx", "ry") for i in range(n + 1)}
    held[0] = held[n] = ("ux", "uy", "uz", "rx", "ry")
    return nodes, members, held, {n // 2: (0.0, -1e5, 0.0)}, n // 2


@pytest.mark.parametrize("half_angle, steps, bifurcation, limit", [
    (30.0, (None, 0.6, 0.8, 1.0, 1.2), 3.923015, 4.576280),
    (60.0, (None, 1.8, 3.0, 3.6), 1.987974, 2.427021),
])
def test_an_arch_bifurcation_is_placed_and_classified_on_coarse_steps(half_angle, steps, bifurcation, limit):
    """The symmetric arch bifurcates (antisymmetric mode) before its symmetric limit point. With the default steps
    and with fixed long steps (minimum = maximum, so a step may hold both points) both are reported, in order and of
    the right kind, at the same load factors (to 1e-5; the values are those of the default steps). Before, a long
    step reported the bifurcation as a "limit" at a wrong load (on the 30° arch 3.77, 2.27 and 4.37 for the
    bifurcation at 3.92, with fixed steps of 0.8, 1 and 1.2), and never narrowed its bracket."""
    nodes, members, held, force, crown = pinned_arch(8, half_angle)
    for ds in steps:
        options = dict(stop_displacement=(crown, "uy", -0.8 if half_angle < 45 else -3.0))
        if ds is not None:
            options.update(initial=ds, minimum=ds, maximum=ds, max_steps=3)
            options.pop("stop_displacement")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)            # the bifurcation's bracket stays wider
            r = solve_frame_3d_nonlinear(nodes, members, held=held, force=force, control="arc_length",
                                         arc_length=options)
        found = [(p.kind, p.load_factor) for p in r.critical_points]
        assert [k for k, _ in found] == ["bifurcation", "limit"], (ds, found)
        assert found[0][1] == pytest.approx(bifurcation, rel=1e-5) and found[1][1] == pytest.approx(limit, rel=1e-5)
        point = r.critical_points[0]
        member = float(np.linalg.norm(nodes[1] - nodes[0]))
        assert point.load_projection <= 1e-9 and point.bracket_width <= 1e-2 * member


def _column(n, base, top):
    sec = rectangle_section(width=0.06, height=0.1, poisson_ratio=NU)
    nodes = np.c_[np.zeros(n + 1), np.zeros(n + 1), np.linspace(0.0, 3.0, n + 1)]
    members = [Member(i, i + 1, section=sec, youngs_modulus=E, shear_modulus=G, orientation=(1, 0, 0))
               for i in range(n)]
    held = {i: ("uy", "rx", "rz") for i in range(n + 1)}           # buckling in the x-z plane, about ŷ
    held[0], held[n] = base, top
    return nodes, members, held, {n: (0.0, 0.0, -1.0)}


def _portal(n):
    from galerkin.frame3d import i_section
    sec = i_section(height=0.3, flange_width=0.15, flange_thickness=0.012, web_thickness=0.008, poisson_ratio=NU)
    left = np.c_[np.zeros(n + 1), np.linspace(0, 4.0, n + 1), np.zeros(n + 1)]
    beam = np.c_[np.linspace(0, 6.0, n + 1)[1:], np.full(n, 4.0), np.zeros(n)]
    right = np.c_[np.full(n, 6.0), np.linspace(4.0, 0, n + 1)[1:], np.zeros(n)]
    nodes = np.vstack([left, beam, right])
    members = [Member(i, i + 1, section=sec, youngs_modulus=E, shear_modulus=G, orientation=(0, 0, 1))
               for i in range(len(nodes) - 1)]
    held = {i: ("uz", "rx", "ry") for i in range(len(nodes))}
    held[0] = held[len(nodes) - 1] = ("ux", "uy", "uz", "rx", "ry")
    return nodes, members, held, {n: (0.0, -1.0, 0.0), 2 * n: (0.0, -1.0, 0.0)}


PIN = ("ux", "uy", "uz", "rx", "rz")
BUCKLING_CASES = {
    "pinned column": lambda n: _column(n, PIN, ("ux", "uy", "rx", "rz")),
    "clamped-free column": lambda n: _column(n, "clamped", ("uy", "rx", "rz")),
    "clamped-pinned column": lambda n: _column(n, "clamped", ("ux", "uy", "rx", "rz")),
    "clamped-clamped column": lambda n: _column(n, "clamped", ("ux", "uy", "rx", "ry", "rz")),
    "sway portal": _portal,
}


def _first_critical_error(case, n):
    """The first critical load of the nonlinear path at n elements per member, relative to solve_frame_buckling_3d
    at 64 elements per member."""
    from galerkin.frame3d import solve_frame_buckling_3d
    nodes, members, held, force = BUCKLING_CASES[case](64)
    reference = solve_frame_buckling_3d(nodes, members, held=held, force=force).load_factor[0]
    nodes, members, held, force = BUCKLING_CASES[case](n)
    r = solve_frame_3d_nonlinear(nodes, members, held=held, force=force, control="arc_length",
                                 arc_length=dict(stop_load_factor=2.0 * reference))
    assert r.critical_points[0].kind == "bifurcation"
    return r.critical_points[0].load_factor / reference - 1.0


@pytest.mark.parametrize("case", list(BUCKLING_CASES))
def test_the_exported_elements_per_member_keep_the_buckling_load_within_one_percent(case):
    from galerkin.frame3d import BUCKLING_ELEMENTS_PER_MEMBER
    assert BUCKLING_ELEMENTS_PER_MEMBER == 4
    assert 0.0 < _first_critical_error(case, BUCKLING_ELEMENTS_PER_MEMBER) < 0.01


def test_fewer_elements_per_member_are_off_by_more_than_one_percent():
    """The number is the smallest that works for every case: one element less leaves the clamped-clamped column
    2.4 % high, and one element per member leaves the clamped-pinned column 49 % high."""
    from galerkin.frame3d import BUCKLING_ELEMENTS_PER_MEMBER
    assert _first_critical_error("clamped-clamped column", BUCKLING_ELEMENTS_PER_MEMBER - 1) > 0.02
    assert _first_critical_error("clamped-pinned column", 1) > 0.48


def shallow_arch(chords=20):
    """A shallow parabolic arch, span 2 m and rise 0.15 m, ``chords`` straight one-element chords (nodes at equal
    steps in x), 20 mm square steel (E = 200 GPa), pinned in its plane at both ends, out of plane held; 10 kN down
    at the crown and 10 N (1e-3 of it) sideways."""
    x = np.linspace(-1.0, 1.0, chords + 1)
    nodes = np.c_[x, 0.15 * (1.0 - x * x), np.zeros(chords + 1)]
    sec = rectangle_section(width=0.02, height=0.02, poisson_ratio=NU)
    members = [Member(i, i + 1, section=sec, youngs_modulus=200e9, shear_modulus=200e9 / (2 * (1 + NU)),
                      orientation=(0, 0, 1)) for i in range(chords)]
    held = {i: ("uz", "rx", "ry") for i in range(chords + 1)}
    held[0] = held[chords] = ("ux", "uy", "uz", "rx", "ry")
    return nodes, members, held, {chords // 2: (10.0, -1e4, 0.0)}, chords // 2


#: the shallow arch's one limit point, measured with the arc length at most 5 mm and 20 mm (both 0.893092); with
#: the default steps the step after state 3 used to leave the branch (limits then 0.89376, unplaced, 1.0404,
#: -2.658, 2.690 and -1.126, and λ = 1 reached at state 6)
SHALLOW_ARCH_LIMIT = 0.893092


def test_an_arc_step_with_no_state_halfway_to_its_critical_point_is_repeated_shorter():
    """The step that crosses a critical point is repeated at half the arc length when no arc-length state exists
    halfway along its chord (the first state the placement would bisect to): the step left its branch."""
    nodes, members, held, force, crown = shallow_arch()
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)                 # the path is free of warnings
        r = solve_frame_3d_nonlinear(nodes, members, held=held, force=force, control="arc_length",
                                     arc_length=dict(stop_displacement=(crown, "uy", -0.3), max_steps=400))
    assert r.stop_reason == "stop_displacement"
    assert [p.kind for p in r.critical_points] == ["limit"]
    point = r.critical_points[0]
    assert point.refined and point.load_factor == pytest.approx(SHALLOW_ARCH_LIMIT, rel=1e-6)
    assert np.max(r.load_factor) < 1.0                                 # the full load is never reached
