# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.shell_large_displacement3d``: documents against ``galerkin.shell_path`` called with inputs written here, a
published snap-through, closed forms, what is reported of a path, and what is refused."""
import copy
import json
import subprocess
import sys
import warnings

import numpy as np
import pytest
from scipy.special import ellipk

from galerkin.laminated_plate import IsotropicPly, OrthotropicPly
from galerkin.mesh import ShellMesh, parametric_shell_mesh
from galerkin.shell_path import solve_laminated_shell_path
from simcase import Document, run
from simcase.diagnostics import DocumentError
from simcase.examples import EXAMPLES

TYPE = "mechanics.shell_large_displacement3d"
HINGE_LEFT, HINGE_RIGHT = ["ux", "uy", "uz", "rx", "rz"], ["uz", "rx", "rz"]
E, H, WIDTH = 1e9, 0.01, 0.1
STIFF = E * H ** 3 / 12                                        # per width, of a strip without a Poisson effect


def document(cells, domain, results=None, materials=None, **entry):
    """Lengths of ``domain`` ((x0, x1), (y0, y1)) in mm; the strip's section unless ``entry`` has another."""
    (x0, x1), (y0, y1) = domain
    section = {} if "layers" in entry else {"youngs_modulus": "1 GPa", "poisson_ratio": 0, "thickness": "10 mm"}
    return {"openphysics": "0.3", "name": "t", "materials": materials or {}, "mesh": {"subdivision_count": list(cells)},
            "geometry": {"length_unit": "mm", "depth": None, "domain": {"xmin": x0, "xmax": x1, "ymin": y0, "ymax": y1}},
            "physics": {"s": {"type": TYPE, "surface": {"type": "plane"}, **section, **entry}},
            **({"results": results} if results else {})}


def strip(cells=(8, 1), **entry):
    return document(cells, ((0, 1000), (0, 100)), **{"held": {"left": ["clamped"]}, **entry})


def tip(force, y="0 mm"):
    return [{"position": ["1000 mm", y, "0 mm"], "force": [f"{f} N" for f in force]}]


def solve(data):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return run(Document.from_dict(copy.deepcopy(data)), verbose=False)


def codes(result):
    return {d.code: d for d in result.doc.diagnostics if d.severity == "warning"}


def flat(p):
    return np.stack([p[:, 0], p[:, 1], 0 * p[:, 0]], 1)


def cylinder(p):
    return np.stack([p[:, 0], 0.1 * np.sin(p[:, 1] / 0.1), 0.1 * np.cos(p[:, 1] / 0.1)], 1)


def sphere(p):
    u, v = p[:, 0] / 2.0, p[:, 1] / 2.0
    return 2.0 * np.stack([np.sin(u) * np.cos(v), np.sin(u) * np.sin(v), np.cos(u)], 1)


PLY = {"cfrp": {"orthotropic": {"youngs_modulus": ["140 GPa", "10 GPa"], "poisson_ratio": 0.3,
                                "shear_modulus": ["5 GPa", "5 GPa", "3.5 GPa"],
                                "linear_expansion_coefficient": ["0 1/K", "30 ppm/K"]}}}
CROSS = [{"material": "cfrp", "thickness": "0.25 mm", "rotation": f"{a} deg"} for a in (0, 90)]


def cross(expansion=True):
    more = {"linear_expansion_coefficient": (0.0, 30 * 1e-6)} if expansion else {}
    return [OrthotropicPly(thickness=0.25e-3, youngs_modulus=(140e9, 10e9), poisson_ratio=0.3, shear_modulus=(5e9, 5e9, 3.5e9),
                           rotation=float(a * np.pi / 180), **more) for a in (0, 90)]


CLAMPED = {side: "clamped" for side in ("left", "right", "bottom", "top")}
HELD = {side: ["clamped"] for side in CLAMPED}


def tip_force():
    mesh = parametric_shell_mesh(flat, u_range=(0, 1.0), v_range=(0, 0.1), nx=8, ny=1)
    return strip(point_forces=tip((0, 0, 40))), mesh, dict(
        layers=[IsotropicPly(thickness=0.01, youngs_modulus=1e9, poisson_ratio=0.0)], material_axis=(1.0, 0, 0),
        held={"left": "clamped"}, force={8: (0, 0, 40.0)})


def heated_panel():
    mesh = parametric_shell_mesh(cylinder, u_range=(0, 0.2), v_range=(-0.05, 0.05), nx=6, ny=4)
    data = document((6, 4), ((0, 200), (-50, 50)), materials=PLY, layers=CROSS, material_axis=[1, 0.5, 0],
                    surface={"type": "cylinder", "radius": "0.1 m"}, held=HELD, gauge_pressure="-60 kPa",
                    pressure_load="fixed_direction", temperature_change="-40 K",
                    path={"control": "load", "load_factors": {"values": [0.4, 1]}})
    return data, mesh, dict(layers=cross(), material_axis=(1, 0.5, 0), held=CLAMPED, gauge_pressure=-6e4,
                            pressure_load="fixed_direction", temperature_change=-40.0, load_factors=[0.4, 1.0])


def dented_cap():
    mesh = parametric_shell_mesh(sphere, u_range=(0, 0.4), v_range=(-1.0, 1.0), nx=8, ny=6)
    u, v = 2 * np.arctan2(np.hypot(*mesh.nodes[:, :2].T), mesh.nodes[:, 2]), 2 * np.arctan2(mesh.nodes[:, 1], mesh.nodes[:, 0])
    move = 1e-3 * np.sin(2 * np.pi * (u - 0) / (0.4 - 0)) * np.sin(1 * np.pi * (v - -1.0) / (1.0 - -1.0))
    top = int(np.argmin(np.linalg.norm(mesh.nodes - sphere(np.array([[0.2, 0.0]])), axis=1)))
    bent = ShellMesh(mesh.nodes + move[:, None] * (mesh.nodes / 2.0), mesh.triangles, mesh.boundary_edges)
    data = document((8, 6), ((0, 400), (-1000, 1000)), surface={"type": "sphere", "radius": "2 m"}, held={"right": ["clamped"]},
                    traction=["1 kPa", "0 Pa", "-30 kPa"], imperfection={"amplitude": "1 mm", "half_waves": {"x": 2, "y": 1}},
                    path={"control": "arc_length", "arc_length": {
                        "initial_load_factor": 0.2, "maximum": "4 mm", "max_steps": 60, "stop_displacement": {
                            "position": [f"{c!r} m" for c in map(float, mesh.nodes[top])], "component": "uz", "value": "-1 mm"}}})
    return data, bent, dict(layers=[IsotropicPly(thickness=0.01, youngs_modulus=1e9, poisson_ratio=0.0)], material_axis=(1.0, 0, 0),
                            held={"right": "clamped"}, traction=(1e3, 0.0, -3e4), first_load_factor_step=0.2, largest_step=4e-3,
                            step_limit=60, stop_load_factor=None, stop_displacement=(top, "uz", -1e-3))


def squeezed_plate():
    mesh = parametric_shell_mesh(flat, u_range=(0, 0.1), v_range=(0, 0.08), nx=6, ny=4)
    move = -1e-5 * np.sin(1 * np.pi * (mesh.nodes[:, 0] - 0) / (0.1 - 0)) * np.sin(1 * np.pi * (mesh.nodes[:, 1] - 0) / (0.08 - 0))
    bent = ShellMesh(mesh.nodes + move[:, None] * [0, 0, 1.0], mesh.triangles, mesh.boundary_edges)
    data = document((6, 4), ((0, 100), (0, 80)), materials=PLY, layers=CROSS, material_axis=[1, 0, 0],
                    held={"left": ["ux", "uy", "uz"], "right": {"ux": "-0.2 mm", "uz": "0 mm"}, "bottom": ["uz"], "top": ["uz"]},
                    imperfection={"amplitude": "-10 um", "half_waves": {"x": 1, "y": 1}})
    return data, bent, dict(layers=cross(), material_axis=(1, 0, 0), prescribed={"right": {"ux": -0.2e-3, "uz": 0.0}},
                            held={"left": ("ux", "uy", "uz"), "bottom": ("uz",), "top": ("uz",)})


SAME = ("load_factor", "displacement", "rotation", "membrane_force_per_width", "moment_per_width", "shear_force_per_width",
        "strain_energy", "negative_eigenvalue_count", "largest_strain", "largest_facet_rotation", "edges")


@pytest.mark.parametrize("case", [tip_force, heated_panel, dented_cap, squeezed_plate])
def test_a_document_gives_the_engine_s_path_bit_for_bit(case, tmp_path):
    data, mesh, inputs = case()
    result = solve(data)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        path = solve_laminated_shell_path(mesh, **inputs)
    assert np.array_equal(result.mesh.nodes, mesh.nodes) and np.array_equal(result.mesh.triangles, mesh.triangles)
    got = result.arrays()
    for key in SAME:
        assert np.array_equal(got[key], getattr(path, key)), key
    for key in ("prescribed_value_work", "prescribed_value_stiffness"):
        assert np.array_equal(got.get(key), getattr(path, key)) and (key in got) == ("prescribed" in inputs)
    for k, name in enumerate(result.support_names):
        assert np.array_equal(got["support_force"][:, k], path.support_force[name])
        assert np.array_equal(got["support_moment"][:, k], path.support_moment[name])
    assert result.support_names == tuple(path.support_force) and result.solved.end == path.end
    assert result.solved.critical_points == path.critical_points and result.engine_warnings == [str(w.message) for w in caught]
    saved = np.load(result.save(tmp_path / "out") / "fields.npz")
    assert all(np.array_equal(saved[key], value) for key, value in got.items())
    summary = json.loads((tmp_path / "out" / "summary.json").read_text())
    assert summary["state_count"] == len(path.load_factor) and summary["support_names"] == list(path.support_force)


def test_the_units_of_a_document_change_no_bit():
    one = strip(point_forces=tip((0, 0, 40)), path={"control": "load", "load_factors": [0.5, 1]})
    two = document((8, 1), ((0, 1000), (0, 100)), held={"left": ["clamped"]}, path=one["physics"]["s"]["path"],
                   youngs_modulus="1000 MPa", thickness="0.01 m", point_forces=[{"position": ["1 m", "0 m", "0 m"],
                                                                                 "force": ["0 kN", "0 kN", "0.04 kN"]}])
    two["geometry"] = {"length_unit": "m", "depth": None, "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 0.1}}
    one, two = (solve(d).arrays() for d in (one, two))
    assert all(np.array_equal(one[key], two[key]) for key in one)


#: force (N) and deflection (mm) of the roof's middle: Sze, Liu and Lo (2004), as the COMSOL 6.4 tutorial quotes them
SZE = np.array([[155.1, 1.846], [574.2, 11.904], [485.1, 15.501], [24.9, 17.008], [-300.3, 14.520], [-381.3, 16.961], [-1.8, 24.824],
                [1469.4, 33.388]])


def test_the_hinged_roof_snaps_through_and_back_as_published():
    data = copy.deepcopy(EXAMPLES["shell_roof_snap_through"])
    data["mesh"]["subdivision_count"] = [10, 10]                    # for time; 12 as shipped are off by 1.32 %
    result = solve(data)
    s, summary = result.solved, result.summary()
    middle = int(np.argmin(np.linalg.norm(result.mesh.nodes - [0, 0, 2.54], axis=1)))
    scale = np.abs(SZE).max(axis=0)
    line = np.stack([1500 * s.load_factor, -1e3 * s.displacement[:, middle, 2]], 1) / [574.2, 33.388]
    for at in SZE / [574.2, 33.388]:
        along = np.diff(line, axis=0)
        t = np.clip(((at - line[:-1]) * along).sum(1) / (along ** 2).sum(1), 0, 1)
        assert np.linalg.norm(line[:-1] + t[:, None] * along - at, axis=1).min() < 0.02
    assert scale[1] == 33.388
    assert [c["kind"] for c in summary["critical_points"]] == ["limit", "limit"]
    assert not any(c["refined"] or "load_factor" in c for c in summary["critical_points"])
    assert 0.37 < summary["highest_stable_load_factor"]["value"] < 0.39
    found = codes(result)["W-LOAD-ABOVE-LIMIT"]
    assert found.path == "physics.roof.point_forces" and "snap-through" in found.message and found.acknowledged
    assert summary["load_above_limit"]["full_load_reached_again"]["state"] == len(s.load_factor) - 1
    assert summary["end_state"]["stability"] == "stable" and summary["complete"] and summary["full_load_reached"]
    assert {n["topic"] for n in summary["notes"]} == {"elastic", "end_stable", "limit"}


def test_a_strip_rolls_into_a_half_circle():
    result = solve(strip((16, 1), held={"left": {"ux": "0 mm", "uy": "0 mm", "uz": "0 mm", "rx": "0 deg", "rz": "0 deg", "ry": "90 deg"},
                               "right": {"uz": "0 mm", "rx": "0 deg", "rz": "0 deg", "ry": "-90 deg"}},
                         path={"control": "load", "load_factors": [0.25, 0.5, 0.75, 1]}))
    side = result.support_names.index("right")
    assert abs(result.arrays()["support_moment"][-1, side, 1]) == pytest.approx(STIFF * np.pi * WIDTH, rel=1e-6)
    assert 1 + result.solved.displacement[-1, 16, 0] == pytest.approx(2 / np.pi, rel=0.01)
    assert not codes(result)
    assert result.summary()["load_factor_scales"] == "held values"


def strut(shortening, cells=(16, 2), **more):
    return strip(cells, held={"left": HINGE_LEFT, "right": {"ux": f"-{shortening} mm", "uz": "0 mm", "rx": "0 deg", "rz": "0 deg"}}, **more)


def test_a_strut_buckles_and_carries_more_as_elastica_says():
    result = solve(strut(70, (16, 2), imperfection={"amplitude": "10 um", "half_waves": {"x": 1}}))
    force = -result.arrays()["support_force"][:, result.support_names.index("right"), 0]
    slope = np.abs(result.solved.rotation[:, 16, 1])
    euler = np.pi ** 2 * STIFF * WIDTH
    for a in (0.25, 0.5):
        assert np.interp(a, slope, force) == pytest.approx(
            euler * (2 * ellipk(np.sin(a / 2) ** 2) / np.pi) ** 2, rel=0.01)
    summary = result.summary()
    assert not codes(result) and summary["critical_points"] == [] and "force_past_peak" not in summary
    assert "no_instability" in {n["topic"] for n in summary["notes"]}
    assert summary["imperfection"]["largest_vertex_move"]["value"] == pytest.approx(1e-5, rel=1e-12)


def test_a_perfect_strut_stays_straight_and_the_document_says_what_to_add():
    result = solve(strut(0.4, (8, 1)))
    found = codes(result)
    assert set(found) == {"W-BIFURCATION-BELOW-LOAD", "W-PATH-END-UNSTABLE"}
    told = found["W-BIFURCATION-BELOW-LOAD"]
    assert told.path == "physics.s.held" and '"imperfection": {"amplitude": "0.1 mm"' in told.message
    assert np.abs(result.solved.displacement[..., 2]).max() < 1e-9
    summary = result.summary()
    bracket = summary["bifurcation_below_full_load"]["bracket"]["load_factor"]["values"]
    assert bracket[0] < bracket[1] and np.allclose(bracket, np.pi ** 2 * H ** 2 / 12 / 0.4e-3, rtol=0.03)
    assert summary["end_state"]["stability"] == "unstable" and "bifurcation" in {n["topic"] for n in summary["notes"]}


ARCH = document((1, 12), ((0, 50), (-300, 300)), surface={"type": "cylinder", "radius": "1500 mm"},
                held={"bottom": ["ux", "uy", "uz", "ry", "rz"], "top": ["ux", "uy", "uz", "ry", "rz"]},
                traction=["0 Pa", "0 Pa", "-20 kPa"])


def arch(**path):
    data = copy.deepcopy(ARCH)
    data["physics"]["s"].update({"path": path} if path else {})
    return data


def pushed_arch(factors=tuple(k / 20 for k in range(1, 21)), by=0.8):
    """Half of a shallow arch between hinges, its crown pushed down by the part ``by`` of its rise."""
    radius, half = 500.0, 500 * float(np.arcsin(0.2))
    rise = radius - (radius ** 2 - 1e4) ** 0.5
    return document((1, 16), ((0, 20), (0, round(half, 6))), surface={"type": "cylinder", "radius": "500 mm"}, thickness="1.5 mm",
                    youngs_modulus="70 GPa", path={"control": "load", "load_factors": list(factors)},
                    held={"top": ["ux", "uy", "uz", "ry", "rz"],
                          "bottom": {"uz": f"-{by * rise:.6f} mm", "uy": "0 mm", "rx": "0 deg", "rz": "0 deg"}})


def test_held_values_whose_force_peaks_are_reported_although_every_state_is_stable():
    result = solve(pushed_arch())
    found, summary = codes(result), result.summary()
    assert set(found) == {"W-FORCE-PAST-PEAK"} and found["W-FORCE-PAST-PEAK"].path == "physics.s.held"
    force = -result.arrays()["support_force"][:, result.support_names.index("bottom"), 2]
    peak = summary["force_past_peak"]
    assert peak["state"] == np.argmax(force) and 45 < force.max() < 50
    assert peak["support_force"]["bottom"]["values"][2] == -force.max()
    assert not result.solved.negative_eigenvalue_count.any() and summary["stable_while"] == "the values are held"


@pytest.mark.parametrize("factors", [[1], [0.5, 1], [0.4, 0.75]])
def test_few_load_factors_do_not_hide_the_peak_inside_a_step(factors):
    result = solve(pushed_arch(factors))
    peak = result.summary()["force_past_peak"]
    low, high = peak["bracket"]["load_factor"]["values"]
    assert peak["state"] == np.argmax(result.solved.prescribed_value_work)
    assert low < 0.6 < high and "more load factors" in codes(result)["W-FORCE-PAST-PEAK"].message
    assert "not a strength" in next(n["en"] for n in result.summary()["notes"] if n["topic"] == "force_past_peak")


@pytest.mark.parametrize("by, factors", [(0.55, [1]), (0.55, [0.5, 1]), (0.55, [0.25, 1]), (0.65, [0.25, 1])])
def test_a_small_fall_at_the_end_of_a_long_step_is_reported(by, factors):
    """The force ends a few percent below its peak, so its mean over every step still rises."""
    result = solve(pushed_arch(factors, by))
    peak = result.summary()["force_past_peak"]
    low, high = peak["bracket"]["load_factor"]["values"]
    assert low < 0.6 * 0.8 / by < high == 1.0 and "W-FORCE-PAST-PEAK" in codes(result)      # 0.6 of 0.8 is the peak of the arch above


@pytest.mark.parametrize("factors", [[1], [k / 10 for k in range(1, 11)]])
def test_an_arch_pushed_short_of_its_peak_is_not_reported(factors):
    assert "W-FORCE-PAST-PEAK" not in codes(solve(pushed_arch(factors, 0.4)))


def test_the_states_are_told_as_they_come_and_words_end_the_path_there():
    data, events = pushed_arch((0.25, 0.5, 0.75, 1), 0.4), []
    full = solve(data)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        told = run(Document.from_dict(copy.deepcopy(data)), verbose=False, on_event=events.append)
        with pytest.raises(DocumentError) as stop:
            run(Document.from_dict(copy.deepcopy(data)), verbose=False, on_event=lambda e: "enough" if e["state"] == 2 else None)
    assert events == [{"event": "state_converged", "state": k, "load_factor": float(v)}
                      for k, v in enumerate(full.solved.load_factor) if k]
    one, two, part = full.arrays(), told.arrays(), stop.value.partial
    assert all(np.array_equal(one[key], two[key]) for key in one)
    assert stop.value.code == "E-PATH-STOPPED" and part.summary()["stopped"]["reason"] == "enough" and part.solved.end == "caller"
    assert np.array_equal(part.solved.displacement, full.solved.displacement[:3]) and "enough" in str(stop.value)


def test_a_force_that_only_rises_is_not_reported_with_one_load_factor():
    result = solve(strut(20, (8, 1), imperfection={"amplitude": "0.1 mm", "half_waves": {"x": 1}},
                         path={"control": "load", "load_factors": [1]}))
    assert "W-FORCE-PAST-PEAK" not in codes(result)
    rolled = solve(strip(held={"left": ["clamped"], "right": {"ry": "-60 deg"}}, path={"control": "load", "load_factors": [1]}))
    assert "W-FORCE-PAST-PEAK" not in codes(rolled)


def test_a_plate_that_buckles_as_it_warms_up_says_so_before_the_loads():
    data = document((4, 4), ((0, 200), (0, 200)), materials=PLY, layers=CROSS[:1] * 4, material_axis=[1, 0, 0],
                    temperature_change="10 K", traction=["0 Pa", "0 Pa", "10 Pa"], held=dict.fromkeys(HELD, ["ux", "uy", "uz"]),
                    path={"control": "load", "load_factors": [1]})
    result = solve(data)
    summary = result.summary()
    assert set(codes(result)) == {"W-UNSTABLE-BEFORE-LOAD"} and summary["temperature_critical_points"]
    assert summary["highest_stable_load_factor"] is None and "no stable state" in result.headline()
    assert "unstable_before_load" in {n["topic"] for n in summary["notes"]}
    assert "An imperfection" in codes(result)["W-UNSTABLE-BEFORE-LOAD"].message


@pytest.mark.parametrize("path", [{}, {"path": {"control": "load", "load_factors": [0.5, 1]}}])
def test_a_squeezed_plate_that_is_unstable_from_the_heat_is_told_only_that(path):
    data = document((3, 3), ((0, 200), (0, 200)), materials=PLY, layers=CROSS[:1] * 4, material_axis=[1, 0, 0], **path,
                    temperature_change="12 K", held={"left": ["ux", "uy", "uz"], "right": {"ux": "-0.02 mm", "uz": "0 mm"},
                                                    "bottom": ["uy", "uz"], "top": ["uy", "uz"]})
    result = solve(data)
    assert result.solved.negative_eigenvalue_count[0] > 0 and result.solved.critical_points
    found = codes(result)
    assert "W-UNSTABLE-BEFORE-LOAD" in found and set(found) <= {"W-UNSTABLE-BEFORE-LOAD", "W-PATH-END-UNSTABLE"}
    assert not any(" nan" in text for text in (*(d.message for d in found.values()), result.headline(), json.dumps(result.summary()["notes"])))


def test_a_path_that_stops_on_a_descending_branch_says_that_its_end_is_unstable():
    result = solve(arch(control="arc_length", arc_length={"stop_displacement": {
        "position": ["0 mm", "0 mm", "1500 mm"], "component": "uz", "value": "-30 mm"}}))
    assert result.solved.end == "stop_displacement"
    assert result.solved.displacement[-1, int(np.argmax(result.mesh.nodes[:, 2])), 2] == pytest.approx(-0.03, rel=1e-6)
    found = codes(result)
    assert {"W-LOAD-ABOVE-LIMIT", "W-PATH-END-UNSTABLE"} == set(found)
    assert "not reached on the computed path" in found["W-LOAD-ABOVE-LIMIT"].message
    assert result.summary()["load_above_limit"]["full_load_reached_again"] is None


def test_a_limit_beyond_the_full_load_is_no_load_that_the_shell_fails_to_carry():
    data = arch(control="arc_length", arc_length={"stop_displacement": {
        "position": ["0 mm", "0 mm", "1500 mm"], "component": "uz", "value": "-30 mm"}})
    data["physics"]["s"]["traction"][2] = "-4 kPa"
    result = solve(data)
    summary = result.summary()
    assert set(codes(result)) == {"W-PATH-END-UNSTABLE"} and "load_above_limit" not in summary
    assert summary["highest_stable_load_factor"]["value"] > 1.3 and summary["full_load_reached"]


def test_given_load_factors_past_a_limit_say_so_and_name_the_jump():
    result = solve(arch(control="load", load_factors=[0.1, 0.2, 5, 6]))
    found = codes(result)
    assert set(found) == {"W-CRITICAL-POINT-PASSED", "W-PATH-JUMP"}
    assert {d.path for d in found.values()} == {"physics.s.path.load_factors[2]"}
    assert all("control arc_length" in d.message for d in found.values())
    assert result.summary()["highest_stable_load_factor"]["value"] < 0.3


def test_each_given_load_factor_has_one_warning_of_the_points_before_it():
    result = solve(strut(1.5, (8, 1), path={"control": "load", "load_factors": [0.3, 0.9, 1]}))
    found = [(d.code, d.path) for d in result.doc.diagnostics if d.severity == "warning"]
    assert found == [("W-CRITICAL-POINT-PASSED", f"physics.s.path.load_factors[{k}]") for k in (0, 1, 2)]
    assert len(result.solved.critical_points) > 2


def test_given_load_factors_that_cannot_be_reached_name_the_next_one():
    with pytest.raises(DocumentError) as stop:
        solve(strip(held={"left": ["clamped"], "right": {"ry": "-200 deg"}}, path={"control": "load", "load_factors": [0.5, 0.95, 1]}))
    error, summary = stop.value, stop.value.partial.summary()
    assert error.code == "E-PATH-STOPPED" and error.path == "physics.s.path.load_factors" and "above 3 rad" in str(error)
    assert not summary["complete"] and summary["stopped"]["target"]["value"] == 0.95
    assert summary["stopped"]["at_load_factor"]["value"] == error.partial.solved.load_factor[-1] < 0.95


def test_a_path_out_of_steps_keeps_and_saves_its_states(tmp_path):
    data = strip(point_forces=tip((0, 0, 40)), path={"control": "arc_length", "arc_length": {"max_steps": 2}})
    with pytest.raises(DocumentError) as stop:
        solve(data)
    error = stop.value
    assert error.code == "E-PATH-STOPPED" and error.path == "physics.s.path.arc_length" and "stop_load_factor 1" in str(error)
    mesh, inputs = tip_force()[1:]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        path = solve_laminated_shell_path(mesh, step_limit=2, **inputs)
    assert len(path.load_factor) == 3 and np.array_equal(error.partial.arrays()["displacement"], path.displacement)
    (tmp_path / "d.json").write_text(json.dumps(data))
    done = subprocess.run([sys.executable, "-m", "simcase", "run", "d.json", "-o", "out"], cwd=tmp_path, capture_output=True, text=True)
    assert done.returncode == 2 and "the path stopped" in done.stderr and "out/" in done.stderr
    assert json.loads((tmp_path / "out" / "summary.json").read_text())["complete"] is False


def test_too_much_strain_or_turning_have_codes_of_their_own():
    found = codes(solve(strip((2, 1), thickness="100 mm", held={"left": ["clamped"], "right": {"ry": "-60 deg"}})))
    assert set(found) == {"W-SMALL-STRAIN", "W-FACET-ROTATION"}
    assert found["W-FACET-ROTATION"].path == "physics.s.mesh.subdivision_count"[len("physics.s."):]


#: how each sentence of galerkin.shell_path begins; a new one there needs a code here
ENGINE_SAYS = ("before any load, as the temperatures come up, the shell passes", "as the temperatures come up, the path may",
               "the path is unstable from load factor", "at steps ", "state 3 came back to state 1", "the path ended early",
               "the largest strain is", "a point turned by")


def test_every_warning_of_the_engine_has_a_code_and_an_unknown_one_is_kept(monkeypatch):
    import dataclasses
    import inspect

    import galerkin.shell_path as engine
    assert inspect.getsource(engine._warn).count("say(") - 1 == len(ENGINE_SAYS)
    real = engine.solve_laminated_shell_path

    def talkative(*args, **kwargs):
        for text in (*ENGINE_SAYS, "something new"):
            warnings.warn(text, engine.ShellPathWarning)
        return real(*args, **kwargs)
    monkeypatch.setattr(engine, "solve_laminated_shell_path", talkative)
    result = solve(strip(point_forces=tip((0, 0, 1))))
    left = [d.message for d in result.doc.diagnostics if d.code == "W-ENGINE"]
    assert len(left) == 1 and "something new" in left[0]


def test_steps_that_may_have_changed_branch_are_reported(monkeypatch):
    import dataclasses

    import galerkin.shell_path as engine
    real = engine.solve_laminated_shell_path

    def unsure(*args, **kwargs):
        warnings.warn("at steps 1 the path may have changed branch", engine.ShellPathWarning)
        return dataclasses.replace(real(*args, **kwargs), unsure_steps=(1,), came_back=(2, 1))
    monkeypatch.setattr(engine, "solve_laminated_shell_path", unsure)
    result = solve(strip(point_forces=tip((0, 0, 1))))
    found = codes(result)
    assert set(found) == {"W-PATH-BRANCH-UNSURE"}
    assert "the states 1" in found["W-PATH-BRANCH-UNSURE"].message and "state 2 came back to state 1" in found["W-PATH-BRANCH-UNSURE"].message
    assert result.summary()["unsure_steps"] == [1] and result.summary()["came_back"] == [2, 1]
    notes = {n["topic"]: n["en"] for n in result.summary()["notes"]}
    assert "up to 0: the step to state 1 is not certain" in notes["step_not_certain"] and "no_instability" not in notes


LOAD = dict(point_forces=tip((0, 0, 1)))
P = "physics.s"


@pytest.mark.parametrize("entry, code, where", [
    ({}, "E-CONTRACT", P),
    (dict(point_forces=tip((0, 0, 0))), "E-CONTRACT", P),
    (dict(gauge_pressure="1 Pa"), "E-KEY-MISSING", f"{P}.pressure_load"),
    (dict(LOAD, pressure_load="fixed_direction"), "E-CONTRACT", f"{P}.pressure_load"),
    (dict(LOAD, held={"left": ["clamped"], "right": {"uz": "1 mm"}}), "E-CONTRACT", f"{P}.held.right.uz"),
    (dict(LOAD, failure={"criterion": "puck"}), "E-KEY-UNKNOWN", f"{P}.failure"),
    (dict(LOAD, critical_points=True), "E-KEY-UNKNOWN", f"{P}.critical_points"),
    (dict(LOAD, path={"control": "load"}), "E-KEY-MISSING", f"{P}.path.load_factors"),
    (dict(LOAD, path={"control": "load", "load_factors": [0.5, 0.4]}), "E-DOMAIN", f"{P}.path.load_factors[1]"),
    (dict(LOAD, path={"control": "load", "load_factors": [0, 0.4]}), "E-DOMAIN", f"{P}.path.load_factors[0]"),
    (dict(LOAD, path={"control": "load", "load_factors": []}), "E-DOMAIN", f"{P}.path.load_factors"),
    (dict(LOAD, path={"control": "load", "load_factors": [1], "arc_length": {}}), "E-CONTRACT", f"{P}.path.arc_length"),
    (dict(LOAD, path={"control": "arc_length", "load_factors": [1]}), "E-CONTRACT", f"{P}.path.load_factors"),
    (dict(LOAD, path={"control": "arc_length", "arc_length": {"initial": "1 mm"}}), "E-KEY-UNKNOWN", f"{P}.path.arc_length.initial"),
    (dict(LOAD, path={"control": "arc_length", "arc_length": {"minimum": "1 mm"}}), "E-KEY-UNKNOWN", f"{P}.path.arc_length.minimum"),
    (dict(LOAD, path={"control": "arc_length", "arc_length": {"maximum": "0 mm"}}), "E-DOMAIN", f"{P}.path.arc_length.maximum"),
    (dict(LOAD, path={"control": "arc_length", "arc_length": {"stop_load_factor": 0}}), "E-DOMAIN",
     f"{P}.path.arc_length.stop_load_factor"),
    (dict(LOAD, imperfection={"amplitude": "1 mm", "half_waves": {}}), "E-DOMAIN", f"{P}.imperfection.half_waves"),
    (dict(LOAD, imperfection={"amplitude": "0 mm", "half_waves": {"x": 1}}), "E-DOMAIN", f"{P}.imperfection.amplitude"),
    (dict(LOAD, imperfection={"amplitude": "1 mm", "half_waves": {"x": 3}}), "E-DOMAIN", f"{P}.imperfection.half_waves.x"),
])
def test_refusals_before_any_solve(entry, code, where):
    with pytest.raises(DocumentError) as refused:
        Document.from_dict(strip(**entry)).validate()
    assert (refused.value.code, refused.value.path) == (code, where), str(refused.value)


def test_more_refusals():
    def stop(position, component):
        return strip(**LOAD, path={"control": "arc_length", "arc_length": {
            "stop_displacement": {"position": position, "component": component, "value": "1 mm"}}})
    at = f"{P}.path.arc_length.stop_displacement"
    ring = document((4, 12), ((0, 100), (-314.159265359, 314.159265359)), surface={"type": "cylinder", "radius": "100 mm"},
                    held={"left": ["clamped"]}, traction=["1 Pa", "0 Pa", "0 Pa"],
                    imperfection={"amplitude": "1 mm", "half_waves": {"y": 3}})
    ball = document((4, 4), ((0, 100), (-50, 50)), surface={"type": "sphere", "radius": "100 mm"}, held={"right": ["clamped"]},
                    traction=["1 Pa", "0 Pa", "0 Pa"], imperfection={"amplitude": "1 mm", "half_waves": {"y": 1}})
    for data, where in [(stop(["0 mm", "0 mm", "0 mm"], "uz"), f"{at}.component"),
                        (stop(["3 mm", "0 mm", "0 mm"], "uz"), f"{at}.position"),
                        (strip((200, 51), **LOAD), "mesh.subdivision_count"), (ring, f"{P}.imperfection.half_waves.y"),
                        (ball, f"{P}.imperfection.half_waves"), ({**strip(**LOAD), "results": {"plots": True}}, "results.plots"),
                        ({**strip(**LOAD), "results": {"mesh_check": True}}, "results.mesh_check"),
                        ({**strip(**LOAD), "study": {"type": "ply_discount"}}, "study.type")]:
        with pytest.raises(DocumentError) as refused:
            solve(data)
        assert refused.value.path == where, str(refused.value)


def test_the_summary_of_a_large_document_says_how_long_a_state_takes():
    assert "a state" not in Document.from_dict(strip(**LOAD)).summary()
    assert "about 40 s and 3 GB of memory a state" in Document.from_dict(strip((100, 50), **LOAD)).summary()


def test_an_isotropic_shell_needs_no_axis_even_on_a_whole_sphere():
    data = document((16, 32), ((0, 314.159265359), (-314.159265359, 314.159265359)), surface={"type": "sphere", "radius": "100 mm"},
                    held={"bottom": ["ux", "uy", "uz"]}, gauge_pressure="1 Pa", pressure_load="fixed_direction",
                    path={"control": "load", "load_factors": [1]})
    result = solve(data)
    assert result.solved.end == "load_factors" and result.inputs["material_axis"] != (1.0, 0.0, 0.0)


# -- from small to large deflection ----------------------------------------------------------------------------------

def moved_over(name):
    """A shipped ``mechanics.shell3d`` example, changed as its own warnings' words say."""
    data = copy.deepcopy(EXAMPLES[name])
    (entry,) = data["physics"].values()
    entry["type"] = TYPE
    entry.pop("accept", None)
    if "gauge_pressure" in entry:
        entry["pressure_load"] = "fixed_direction"
    if entry.pop("failure", None):
        data.pop("study", None)
        data["materials"] = {k: {kk: v for kk, v in m.items() if kk != "strength"} for k, m in data["materials"].items()}
    return data, entry


def shrunk(value):
    """A load of a document times 1e-4."""
    if isinstance(value, list):
        return [shrunk(v) for v in value]
    number, unit = value.split(" ", 1)
    return f"{float(number) * 1e-4!r} {unit}"


@pytest.mark.parametrize("name", [name for name, data in EXAMPLES.items()
                                  if any(p.get("type") == "mechanics.shell3d" for p in (data.get("physics") or {}).values())])
def test_every_small_deflection_example_moves_over_and_agrees_at_small_load(name):
    data, entry = moved_over(name)
    Document.from_dict(copy.deepcopy(data)).validate()
    data["mesh"]["subdivision_count"] = [max(2, n // 2) for n in data["mesh"]["subdivision_count"]]
    entry["path"] = {"control": "load", "load_factors": [1]}
    for key in ("gauge_pressure", "traction", "temperature_change"):
        if key in entry:
            entry[key] = shrunk(entry[key])
    small = copy.deepcopy(data)
    (linear,) = small["physics"].values()
    linear["type"] = "mechanics.shell3d"
    del linear["path"]
    linear.pop("pressure_load", None)
    path, line = solve(data), solve(small)
    count = len(path.mesh.nodes)
    wanted = line.solved.displacement[:count]
    assert np.abs(wanted).max() > 0
    assert np.abs(path.solved.displacement[-1, :count] - wanted).max() < 1e-3 * np.abs(wanted).max()


def test_the_warnings_of_small_deflection_name_this_type():
    bent = strip(point_forces=tip((0, 0, 40)))
    pressed = document((4, 4), ((0, 1000), (0, 1000)), held=HELD, gauge_pressure="3 kPa")
    for data, words in ((bent, "turns by"), (pressed, '"pressure_load": "fixed_direction"')):
        data["physics"]["s"]["type"] = "mechanics.shell3d"
        told = codes(solve(data))["W-SMALL-STRAIN"].message
        assert f'"type": "{TYPE}"' in told and words in told
    plate = copy.deepcopy(EXAMPLES["plate_mindlin_square"])
    plate["physics"]["plate"]["gauge_pressure"] = "300 kPa"
    assert TYPE in codes(solve(plate))["W-SMALL-STRAIN"].message
    sheet = codes(solve(EXAMPLES["shell_ply_discount_panel"]))["W-DEFLECTION-LARGE"].message
    assert TYPE in sheet and "no ply failure" in sheet
