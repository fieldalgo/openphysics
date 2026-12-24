# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``em.electrostatic_actuation2d``: the registered gates D1 to D12 of the document kind.

The criteria were registered before the code; D3's error had been seen in a probe of the region mesh with the engine. The
engine's own gates are in tests/galerkin/test_electrostatic_actuation.py.
"""
import copy
import dataclasses
import json
import warnings
from pathlib import Path

import numpy as np
import pytest
from scipy.constants import epsilon_0
from scipy.optimize import brentq, minimize_scalar

import simcase
from simcase import actuation_mesh
from simcase import em_electrostatic_actuation2d as kind
from simcase.diagnostics import DocumentError
from simcase.examples import EXAMPLES
from simcase.schema import Document

ROOT = Path(__file__).resolve().parents[2]
E, NU = 1e6, 0.3
M = E*(1 - NU)/((1 + NU)*(1 - 2*NU))
# pull-in voltage over sqrt(E) L of the beam h/L = 1/20, g = h/3, nu = 0.3 on the engine's finest graded mesh
GRADED_BEAM = 28739.65320796802/np.sqrt(1e6)


def column(volts=None, unit="um", height=10, gap=1, size=0.5, modulus="1 MPa", travel=0.6):
    """An elastic column on rollers over a gap: exact in P2 on any mesh."""
    p = {"type": kind.TYPE, "solid_regions": ["solid"], "ground": ["bottom"], "sliding_boundary": ["left", "right"],
         "prescribed_displacement": {"top": {"x": f"0 {unit}", "y": f"0 {unit}"}, "left": {"x": f"0 {unit}"},
                                     "right": {"x": f"0 {unit}"}}, "maximum_travel": travel}
    if volts is not None:
        p["prescribed_electric_potential"] = {"unit": "V", "values": [float(v) for v in volts]}
    return {"openphysics": "0.3", "name": "column", "geometry": {"version": 1, "components": {"c": {
        "dimension": "2d", "length_unit": unit, "depth": f"2 {unit}",
        "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": gap + height}, "background": {"material": "physmat:vacuum"},
        "features": [{"name": "solid", "type": "rect", "x": 0, "y": gap, "w": 1, "h": height, "material": "m"}]}}},
        "materials": {"m": {"youngs_modulus": modulus, "poisson_ratio": NU}}, "physics": {"a": p},
        "mesh": {"element_size": f"{size} {unit}"}}


def force_law(x, r):
    """eps V^2/(2 M g^2) of the column at travel x, r = g/H."""
    F = 1 + r*x
    return (1 - x)**2*F*(F*F - 1)/2


def column_volts(x, r=0.1, g=1e-6):
    return np.sqrt(2*M*g*g*force_law(x, r)/epsilon_0)


def pull_in(r=0.1):
    x = minimize_scalar(lambda x: -force_law(x, r), bounds=(0.05, 0.95), method="bounded", options=dict(xatol=1e-12)).x
    return x, column_volts(x, r)


def run(document):
    with warnings.catch_warnings():
        warnings.simplefilter("error")                      # the engine's own warning must not leak
        return simcase.run(Document.from_dict(document), verbose=False)


def codes(result):
    return [d["code"] for d in result.summary()["diagnostics"] if d["code"].startswith("W-ACTUATION")]


def rippling_layer(size, width):
    """The shipped layer, g = H = 10 um, with voltages below the limit, between it and the maximum, and above both."""
    d = copy.deepcopy(EXAMPLES["em_rippling_layer"])
    cell = d["geometry"]["components"]["cell"]
    cell["domain"]["xmax"] = cell["features"][0]["w"] = width
    d["mesh"]["element_size"] = f"{size} um"
    top = 10*float(np.sqrt(2*0.24278589510897564*M*1e-12/epsilon_0))             # the voltage maximum, B1's equation
    d["physics"]["actuator"]["prescribed_electric_potential"]["values"] = [1000, 0.95*top, 1.05*top]
    return run(d)


def test_d1_a_run_is_the_engine_call():
    from galerkin.electrostatic_actuation import electrostatic_actuation_path_2d, solve_electrostatic_actuation_2d
    from galerkin.mesh import Mesh
    r = run(column([30, 60]))
    p, t = np.asarray(r.mesh.nodes), np.asarray(r.mesh.triangles)
    solid = np.array([r.region_materials[r.mesh.region_names[i]] == "m" for i in r.mesh.regions])
    # the test's own arguments, from coordinates only
    edges = np.sort(np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1)
    e, inverse, counts = np.unique(edges, axis=0, return_inverse=True, return_counts=True)
    of_solid = np.bincount(inverse.reshape(-1), weights=np.tile(solid, 3)) > 0
    q, w = p[e], 1e-6
    on = lambda axis, v: np.all(np.abs(q[..., axis] - v) < 1e-12, axis=1) & (counts == 1)      # noqa: E731
    tags = {"top": e[on(1, 11e-6)], "left": e[on(0, 0.0) & of_solid], "right": e[on(0, w) & of_solid],
            "wall_l": e[on(0, 0.0) & ~of_solid], "wall_r": e[on(0, w) & ~of_solid]}
    mesh = Mesh(p, t, {k: np.unique(v) for k, v in tags.items()}, tags, np.where(solid, 0, 1), ("solid", "gap"))
    kwargs = dict(youngs_modulus=1e6, poisson_ratio=NU, relative_permittivity=1.0,
                  ground=np.flatnonzero(p[:, 1] < 1e-15), sliding_boundary=("wall_l", "wall_r"),
                  prescribed_displacement={"top": (0, 0), "left": (0, None), "right": (0, None)})
    curve = electrostatic_actuation_path_2d(mesh, maximum_travel=0.6, **kwargs)
    s = solve_electrostatic_actuation_2d(mesh, electric_potential=[30*(1 - 1e-6), 30.0, 60*(1 - 1e-6), 60.0], **kwargs)
    for name in ("electric_potential", "displacement", "charge_per_depth", "reaction_force_per_depth", "travel",
                 "unstable_modes"):
        assert np.array_equal(getattr(r.curve, name), getattr(curve, name)), name
        assert np.array_equal(getattr(r.states, name), getattr(s, name)), name
    assert r.usable_limit == curve.stability_limit_electric_potential


def test_d2_d6_column_against_its_equation():
    x_top, top = pull_in()
    volts = [0.5*top, 0.999*top]
    r = run(column(volts))
    out = r.summary()
    assert list(out)[3] == "stability" and list(out["stability"])[0] == "usable_limit"
    limit = out["stability"]["usable_limit"]
    assert limit["reason"] == "pull_in" and limit["electric_potential"]["value"] == pytest.approx(top, rel=1e-9)
    assert out["stability"]["pull_in_electric_potential"]["value"] == limit["electric_potential"]["value"]
    assert out["stability"]["stable_up_to_the_voltage_maximum"] is True
    for v, row in zip(volts, out["voltages"]):
        x = brentq(lambda x: column_volts(x) - v, 0.0, x_top, xtol=1e-16, rtol=1e-14)
        force = 0.5*epsilon_0*(v/(1e-6*(1 - x)))**2*1e-6
        # near the limit the voltage's rounding is amplified by the sensitivity
        assert row["status"] == "stable" and row["travel"] == pytest.approx(x, rel=1e-9)
        assert row["maximum_displacement"]["value"] == pytest.approx(x*1e-6, rel=1e-9)
        assert row["electric_force_per_depth"]["y"]["value"] == pytest.approx(-force, rel=1e-9)
        assert row["electric_force"]["y"]["value"] == pytest.approx(-force*2e-6, rel=1e-9)
        assert row["charge_per_depth"]["value"] == pytest.approx(epsilon_0*v/(1 - x), rel=1e-9, abs=0)
        assert row["voltage_over_usable_limit"] == pytest.approx(v/top, rel=1e-9)
        h = 1e-6*x
        slope = (np.log(column_volts(x + h)) - np.log(column_volts(x - h)))/(np.log(x + h) - np.log(x - h))
        print("D6", v/top, row["travel_sensitivity"], 1/slope)
        assert row["travel_sensitivity"] == pytest.approx(1/slope, rel=0.01)
    assert codes(r) == ["W-ACTUATION-NEAR-LIMIT"]
    assert out["diagnostics"][-1]["path"].endswith("values[1]")


def test_d3_d12_beam_on_a_region_mesh():
    d = copy.deepcopy(EXAMPLES["em_actuated_beam"])
    c = d["geometry"]["components"]["switch"]
    c["domain"]["ymax"] = 6.4
    c["domain"]["xmax"] = c["features"][0]["w"] = 96
    c["features"][0].update(y=1.6, h=4.8)
    d["materials"]["silicon"] = {"youngs_modulus": "1 MPa", "poisson_ratio": NU}
    del d["physics"]["actuator"]["prescribed_electric_potential"]
    d["mesh"]["element_size"] = "2.4 um"
    r = run(d)
    out = r.summary()
    ratio = r.usable_limit/(GRADED_BEAM*np.sqrt(E)*96e-6)
    print("D3", ratio - 1, out["stability"]["gap_element_layers"])
    assert abs(ratio - 1) <= 2e-3 and out["voltages"] == []
    # D12: no early loss of stability here, and the mesh is still said to be able to hide one
    assert out["stability"]["usable_limit"]["reason"] == "pull_in" and codes(r) == []
    assert out["stability"]["gap_element_layers"] < 8 and "unsafe side" in out["stability"]["mesh_note"]
    assert any("unsafe side" in line for line in r.log)


def check_ripples(result):
    out = result.summary()
    s = out["stability"]
    print("D4", s["usable_limit_over_voltage_maximum"], "layers", s["gap_element_layers"])
    assert s["usable_limit"]["reason"] == "another_mode_before_the_voltage_maximum"
    assert s["stable_up_to_the_voltage_maximum"] is False and "pull_in_electric_potential" not in s
    assert s["voltage_maximum"]["value"] > s["usable_limit"]["electric_potential"]["value"]
    assert codes(result) == ["W-ACTUATION-EARLY-INSTABILITY"] + 2*["W-ACTUATION-ABOVE-LIMIT"]
    below, between, above = out["voltages"]
    assert below["status"] == "stable" and below["maximum_displacement"]["value"] > 0
    for row in (between, above):
        assert row["status"] == "no_stable_equilibrium" and row["travel"] is None and row["travel_sensitivity"] is None
        assert row["maximum_displacement"]["value"] is None and row["charge_per_depth"]["value"] is None
        assert row["electric_force_per_depth"]["y"]["value"] is None and row["voltage_over_usable_limit"] > 1
    assert any(line.startswith("usable limit") and "not a safe limit" in line for line in result.log)
    return s


@pytest.fixture
def one_mesh(monkeypatch):
    """Without the comparison of W-ACTUATION-MESH, half a minute for this layer: tests/simcase/test_actuation_mesh.py has it."""
    monkeypatch.setattr(actuation_mesh, "wanted", lambda result: False)


def test_d5_ripples_come_first(one_mesh):
    s = check_ripples(rippling_layer(2.5, 20))
    assert s["gap_element_layers"] < 8 and "unsafe side" in s["mesh_note"]
    assert s["usable_limit_over_voltage_maximum"] == pytest.approx(0.87145, abs=1e-4) and s["limited_by"] == "short_waves"
    # the limit of all motions of the mesh stays visible next to it (R10), with what is not judged (R11)
    mesh = s["limit_of_all_mesh_motions"]
    assert abs(mesh["over_usable_limit"] - 1) > 1e-3 and "mesh error" in mesh["note"]
    assert s["surface_edges_near_corners"] == 0 and "near corners" in s["ripples_note"]
    assert "independent reference in uniform states only" in s["ripples_note"]


def test_a_model_cut_at_planes_of_symmetry_says_so(one_mesh):
    r = rippling_layer(2.5, 20)
    s = check_ripples(r)
    assert "stable within the symmetry" in s["symmetry_note"] and f"symmetry: {s['symmetry_note']}" in r.result_lines()


@pytest.mark.slow
def test_d4_the_registered_layer():
    """D4: 0.872 +- 0.01 with 8 or more element layers, 4 g wide. First missed (0.8514) while the limit counted single-element
    motions of the mesh; that number is still in the summary."""
    s = check_ripples(rippling_layer(1.4, 40))
    assert s["gap_element_layers"] >= 8 and s["mesh_note"] is None
    assert abs(s["usable_limit_over_voltage_maximum"] - 0.872) <= 0.01
    assert s["limit_of_all_mesh_motions"]["over_usable_limit"] < 0.99


def test_d12_a_fine_gap_needs_no_note():
    r = run(column(height=2, size=0.12, travel=0.05))
    out = r.summary()["stability"]
    assert out["gap_element_layers"] >= 8 and out["mesh_note"] is None
    assert not any(line.startswith("note") for line in r.log)
    assert out["solid_element_layers"] >= 4 and out["surface_element_edge_over_gap"] <= 0.5
    # independent review: the note looked at the gap only; a coarse solid put a ripple limit 0.4 % too high
    note = dataclasses.replace(r, solid_element_layers=1).mesh_note()
    assert note.startswith("the solid has 1 element layer(s)") and "the gap has" not in note and "unsafe side" in note
    curve = dataclasses.replace(r.curve, longest_surface_element_edge=0.8*r.curve.gap)
    assert dataclasses.replace(r, curve=curve).mesh_note().startswith("elements at the surface are up to 0.8 of the gap long")


def test_solid_layers_are_counted_from_the_surface():
    from simcase.em_electrostatic_actuation2d import solid_layers
    strip = np.array([[k, k + 1, k + 2] for k in range(6)])                    # nodes 0..7, one more per triangle
    assert solid_layers(strip, np.array([0, 1]), 8) == 3 and solid_layers(strip, np.arange(8), 8) == 0


def block_document(size):
    """Independent review: a 10 um square of the elastomer, held on top only, 10 um over the ground."""
    d = copy.deepcopy(EXAMPLES["em_rippling_layer"])
    cell, p = d["geometry"]["components"]["cell"], d["physics"]["actuator"]
    cell["domain"]["xmax"] = 40
    cell["features"][0].update(x=15, w=10)
    p["prescribed_displacement"] = {"top": {"x": "0 um", "y": "0 um"}}
    del p["sliding_boundary"], p["maximum_travel"]
    p["prescribed_electric_potential"] = {"unit": "V", "values": [500, 2000]}
    d["mesh"]["element_size"] = f"{size} um"
    return d


def soft_block(size):
    return run(block_document(size))


@pytest.fixture(scope="module")
def coarse_block():
    return soft_block(5)


def check_block(r, compared=True):
    s = r.summary()
    assert codes(r) == ["W-ACTUATION-CORNERS", "W-ACTUATION-ABOVE-LIMIT"] + compared*["W-ACTUATION-MESH"]
    end = s["stability"]["curve_end"]
    assert end["reason"] == "solver_stopped" and end["travel"] < 0.6 and "the curve stopped at travel" in end["detail"]
    assert [row["status"] for row in s["voltages"]] == ["stable", "no_stable_equilibrium"]
    edges, near = s["stability"]["surface_edge_count"], s["stability"]["surface_edges_near_corners"]
    assert 0 < near < edges and f"{near} of {edges} surface edges" in s["stability"]["ripples_note"]
    assert "by an unknown amount; halve the element size" in s["stability"]["mesh_note"]
    return s["stability"]["usable_limit"]["electric_potential"]["value"]


def test_a_soft_block_with_corners_keeps_its_limit_and_warns(coarse_block):
    """The curve cannot be followed to maximum_travel, but the limit was found before: it is the answer."""
    assert check_block(coarse_block) == pytest.approx(1440, rel=1e-3)


@pytest.mark.slow
def test_the_limit_of_a_soft_block_with_corners_does_not_converge():
    """What the warning says; the numbers of the page."""
    assert [check_block(soft_block(size), size == 2.5) for size in (2.5, 1.7)] == pytest.approx([1055, 1013], rel=1e-3)


def test_corners_of_a_stiff_solid_do_not_warn_and_without_judged_edges_the_note_says_so(coarse_block):
    r = coarse_block
    stiff = dataclasses.replace(r, solver_arguments={**r.solver_arguments, "youngs_modulus": 169e9})
    assert r.pressure_over_modulus > 1e-2 and stiff.pressure_over_modulus < 1e-3
    stiff.doc = Document.from_dict(block_document(5))
    stiff.doc.validate()
    stiff.flag()
    assert "corner" not in (stiff.mesh_note() or "")
    assert any(d.code == "W-ACTUATION-ABOVE-LIMIT" for d in stiff.doc.diagnostics)
    assert not any(d.code == "W-ACTUATION-CORNERS" for d in stiff.doc.diagnostics)
    # a motion that the mesh cannot judge (galerkin's test_j1_j4) is this kind's own warning, with the voltage of the path's first loss
    assert r.stability()["unjudged_motion_electric_potential"]["value"] is None
    unsure = dataclasses.replace(r, curve=dataclasses.replace(r.curve, unjudged_motion_electric_potential=900.0,
                                                              mesh_stability_limit_electric_potential=800.0))
    unsure.doc = Document.from_dict(block_document(5))
    unsure.doc.validate()
    unsure.flag()
    said = [d.message for d in unsure.doc.diagnostics if d.code == "W-ACTUATION-UNJUDGED-MOTION"]
    assert len(said) == 1 and said[0].startswith("from 800 V on") and "unsafe" in said[0]
    assert unsure.stability()["unjudged_motion_electric_potential"]["value"] == 800.0
    whole = dataclasses.replace(r.curve, surface_edges_near_corners=r.curve.surface_edge_count)
    assert dataclasses.replace(r, curve=whole).stability()["ripples_note"].startswith("short ripples are not judged at all")


@pytest.mark.slow
def test_ripples_with_a_gap_much_coarser_than_the_solid():
    """Independent review: solid 0.6 um, gap 5 um. The mesh's own limit is 0.65 of the maximum; the usable one was 0.836 while
    only edges on the surface counted as resolution. Exact 0.8715; what remains is on the safe side."""
    d = copy.deepcopy(EXAMPLES["em_rippling_layer"])
    d["mesh"] = {"element_size": "5 um", "controls": [{"select": "layer", "element_size": "0.6 um"}]}
    s = run(d).summary()["stability"]
    print("graded", s["usable_limit_over_voltage_maximum"], s["limit_of_all_mesh_motions"]["over_usable_limit"])
    assert 0.865 < s["usable_limit_over_voltage_maximum"] < 0.8716 and "the gap has" in s["mesh_note"]


def test_d7_no_limit_found_is_null():
    _x, top = pull_in()
    r = run(column([0.0, 0.3*top, 0.95*top], travel=0.1))
    out = r.summary()
    s = out["stability"]
    assert s["usable_limit"]["electric_potential"]["value"] is None and s["usable_limit"]["reason"] is None
    assert s["voltage_maximum"]["value"] is None and s["stable_up_to_the_voltage_maximum"] is None
    assert s["curve_end"]["reason"] == "maximum_travel" and s["curve_end"]["travel"] == pytest.approx(0.1, rel=1e-9)
    assert [row["status"] for row in out["voltages"]] == ["stable", "stable", "beyond_the_end_of_the_curve"]
    assert out["voltages"][0]["travel"] == 0.0 and out["voltages"][0]["travel_sensitivity"] is None
    assert codes(r) == ["W-ACTUATION-ABOVE-LIMIT"]
    assert codes(run(column([0.3*top], travel=0.1))) == []


def changed(path, value):
    d = column([10])
    at = d
    *keys, last = path.split("/")
    for k in keys:
        at = at[k]
    if value is KeyError:
        del at[last]
    else:
        at[last] = value
    return d


P, C = "physics/a/", "geometry/components/c/"


@pytest.mark.parametrize("path, value, code, where", [
    (P + "solid_regions", ["beam"], "E-SELECTION-UNKNOWN", "physics.a.solid_regions[0]"),
    (P + "solid_regions", [], "E-KEY-MISSING", "physics.a.solid_regions"),
    (P + "solid_regions", ["solid", "background"], "E-CONTRACT", "physics.a.solid_regions"),
    (P + "ground", [], "E-KEY-MISSING", "physics.a.ground"),
    (P + "ground", ["floor"], "E-SELECTION-UNKNOWN", "physics.a.ground[0]"),
    (P + "ground", ["bottom", "left"], "E-CONTRACT", "physics.a.sliding_boundary[0]"),
    (P + "prescribed_displacement", {"left": {"x": "0 um"}}, "E-CONTRACT", "physics.a.prescribed_displacement"),
    (P + "prescribed_displacement/top/y", "1 um", "E-DOMAIN", "physics.a.prescribed_displacement.top.y"),
    (P + "prescribed_electric_potential", {"unit": "V", "values": [20, 10]}, "E-DOMAIN",
     "physics.a.prescribed_electric_potential"),
    (P + "prescribed_electric_potential", "-5 V", "E-DOMAIN", "physics.a.prescribed_electric_potential"),
    (P + "maximum_travel", 1.5, "E-DOMAIN", "physics.a.maximum_travel"),
    (P + "traction", {}, "E-CONTRACT", "physics.a.traction"),
    (P + "free_charge_density", "1 C/m^3", "E-CONTRACT", "physics.a.free_charge_density"),
    (P + "pull_in_electric_potential", "5 V", "E-CONTRACT", "physics.a.pull_in_electric_potential"),
    ("materials/m/youngs_modulus", KeyError, "E-PROPERTY-MISSING", "materials.m.youngs_modulus"),
    ("materials/m/poisson_ratio", 0.5, "E-DOMAIN", "materials.m.poisson_ratio"),
    (C + "dimension", "axisymmetric", None, None),
    ("results", {"plots": True}, "E-CONTRACT", "results.plots"),
])
def test_d8_refusals_before_the_engine(path, value, code, where, monkeypatch):
    import galerkin.electrostatic_actuation as engine
    monkeypatch.setattr(engine, "electrostatic_actuation_path_2d", lambda *a, **k: pytest.fail("the engine was called"))
    with pytest.raises(DocumentError) as caught:
        simcase.run(Document.from_dict(changed(path, value)), verbose=False)
    if code is not None:
        found = [(d.code, d.path) for d in caught.value.diagnostics] or [(caught.value.code, caught.value.path)]
        assert (code, where) in found


def test_d8_refusals_on_the_mesh():
    d = column([10])
    d["physics"]["a"]["ground"] = ["top"]
    d["physics"]["a"]["prescribed_displacement"] = {"left": {"x": "0 um", "y": "0 um"}}
    with pytest.raises(DocumentError, match="touches the solid"):
        simcase.run(Document.from_dict(d), verbose=False)


def test_the_permittivity_of_the_gap_scales_the_voltage():
    """The force depends on eps V^2 alone: with eps_r 2.5 every state is that of vacuum at V/sqrt(2.5), its charge larger by
    the same root."""
    volts, root = [0.3*pull_in()[1], 0.9*pull_in()[1]], np.sqrt(2.5)
    filled = column([v/root for v in volts])
    filled["geometry"]["components"]["c"]["background"]["material"] = "oil"
    filled["materials"]["oil"] = {"relative_permittivity": 2.5}
    vacuum, oil = run(column(volts)), run(filled)
    assert oil.usable_limit == pytest.approx(vacuum.usable_limit/root, rel=1e-9)
    assert oil.limit_reason == vacuum.limit_reason == "pull_in"
    assert oil.arrays()["displacement"] == pytest.approx(vacuum.arrays()["displacement"], rel=1e-9, abs=1e-18)
    for a, b in zip(oil.summary()["voltages"], vacuum.summary()["voltages"], strict=True):
        assert a["charge_per_depth"]["value"] == pytest.approx(root*b["charge_per_depth"]["value"], rel=1e-9, abs=0)
        assert a["electric_force_per_depth"]["y"]["value"] == pytest.approx(b["electric_force_per_depth"]["y"]["value"], rel=1e-9)


@pytest.mark.parametrize("value, code", [({"re": 2.5, "im": 0.1}, "E-VALUE-FORM"), (0, "E-DOMAIN"), (-2, "E-DOMAIN")])
def test_a_permittivity_that_is_not_real_and_positive_is_refused(value, code):
    d = column()
    d["geometry"]["components"]["c"]["background"]["material"] = "oil"
    d["materials"]["oil"] = {"relative_permittivity": value}
    with pytest.raises(DocumentError) as refused:
        Document.from_dict(d).validate()
    assert (refused.value.code, refused.value.path) == (code, "materials.oil.relative_permittivity")


def test_d9_units_do_not_matter():
    seen = []
    for unit, scale in (("um", 1e-6), ("nm", 1e-9), ("mm", 1e-3), ("m", 1.0)):
        out = run(column([20*scale/1e-6], unit=unit)).summary()
        seen.append((out["stability"]["usable_limit"]["electric_potential"]["value"]/scale,
                     out["voltages"][0]["travel"], out["voltages"][0]["charge_per_depth"]["value"]/scale,
                     out["voltages"][0]["electric_force_per_depth"]["y"]["value"]/scale))
    for other in seen[1:]:
        assert np.allclose(other, seen[0], rtol=1e-9, atol=0)


def test_d10_save_and_read_back(tmp_path):
    r = run(column([20, 40]))
    r.save(tmp_path/"out")
    summary = json.loads((tmp_path/"out"/"summary.json").read_text(encoding="utf-8"))
    assert summary["result_format"] == kind.RESULT_FORMAT and summary["stability"] == r.summary()["stability"]
    with np.load(tmp_path/"out"/"fields.npz", allow_pickle=False) as f:
        for name, spec in r.field_specs().items():
            assert list(f[name].shape) == spec["shape"], name
        assert np.array_equal(f["electric_potential"], [20.0, 40.0])
        assert np.array_equal(f["displacement"][1], r.displacement(r.state_index[40.0]))
    assert Document.load(tmp_path/"out"/"model.json").data["physics"]["a"]["ground"] == ["bottom"]
    with pytest.raises(FileExistsError):
        r.save(tmp_path/"out")


@pytest.mark.parametrize("name", ["em_actuated_beam", "em_rippling_layer"])
def test_shipped_documents(name):
    shipped = json.loads((ROOT/"examples"/"simcase"/f"{name}.json").read_text(encoding="utf-8"))
    assert shipped == EXAMPLES[name]
    Document.from_dict(shipped).validate()
