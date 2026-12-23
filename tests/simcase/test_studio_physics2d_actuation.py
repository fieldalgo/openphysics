# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's 2D physics page: the electrostatic actuation adapter (``physics2d_actuation``, ``workspace-physics2d-actuation.mjs``).

Criteria SA1-SA15, fixed before the implementation (docs/packages/simcase/workspace.md): the route is ``simcase.run`` bit for
bit; the texts are the record's numbers; painted values against numpy, no pixel of the gap painted; the curve's points and
its solid and dashed parts; the usable limit first, the voltage maximum as no safe limit where another motion gives way
first; a missing number is a dash with its status; every warning; refusals in the kind's words at their value's row; sessions
come back byte for byte. The words are checked by studio_physics2d_actuation.cjs, the page in a browser by
tools/studio_browser/physics2d_actuation_browser.mjs.
"""
from __future__ import annotations

import copy
import dataclasses
import json
import re
import subprocess
import sys
from html import unescape
from pathlib import Path

import numpy as np
import pytest
from fastapi.testclient import TestClient

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import studio_physics2d_cases as c  # noqa: E402
from test_studio_physics2d import direct, route, sha  # noqa: E402

from simcase import Document, DocumentError, results_common  # noqa: E402
from simcase.studio import app, physics2d_actuation, physics2d_runs, run_warnings  # noqa: E402

VOLTAGES = "prescribed_electric_potential"


def pages(*requests):
    """The page modules' answers to several requests, in one Node process."""
    out = subprocess.run(["node", str(HERE / "studio_physics2d_actuation_runner.mjs"), c.STATIC.as_uri() + "/"],
                         input=json.dumps(requests), capture_output=True, text=True, check=False, timeout=120)
    if out.returncode:
        raise RuntimeError(out.stderr)
    return json.loads(out.stdout)


def short_beam(volts=(0, 500, 5000), travel=0.6, modes=None) -> dict:
    """A stiff, short clamped beam, 20 um x 1 um over 1 um: pull-in near 1272 V, solved in under a second."""
    d = c.example("em_actuated_beam")
    cell, p = d["geometry"]["components"]["switch"], d["physics"]["actuator"]
    cell["domain"].update(xmax=20, ymax=2)
    cell["features"][0].update(w=20, h=1)
    p[VOLTAGES]["values"], p["maximum_travel"] = list(volts), travel
    if modes:
        p["mode_count"] = modes
        d["materials"]["silicon"]["mass_density"] = "2329 kg/m^3"
    return d


def ripples() -> dict:
    return c.example("em_rippling_layer")


def record_of(result, doc) -> dict:
    """The record of a run in this process, as the server stores it."""
    rec = run_warnings.add(physics2d_actuation.record(result), run_warnings.of(result))
    return json.loads(json.dumps({"result": physics2d_runs.RECORD, "run": "p2d-test", "adapter": "actuation2d",
                                  "kind": physics2d_actuation.TYPES[0], "document": doc, "document_sha256": "0" * 64,
                                  "seconds": 1.0, **rec}))


def mesh_gives_way(result):
    """``result`` as on a mesh whose single elements give way below its second voltage: stable, but no frequency."""
    volts = [r["volts"] for r in result.voltage_rows()]
    low = 0.5 * (volts[0] + volts[1])
    return dataclasses.replace(result, curve=dataclasses.replace(result.curve, mesh_stability_limit_electric_potential=low),
                               mode_index={v: k for v, k in result.mode_index.items() if v < low})


@pytest.fixture(scope="module")
def client():
    with TestClient(app) as cl:
        yield cl


def documents() -> dict:
    """Pull-in with modes, ripples, a curve that ends before any limit, and no voltage at all."""
    none = short_beam(travel=0.05)
    del none["physics"]["actuator"][VOLTAGES]
    return {"pull_in": short_beam(modes=2), "ripples": ripples(), "short": short_beam(travel=0.05, modes=1), "no_voltage": none}


@pytest.fixture(scope="module")
def solved():
    """{case: the run by simcase.run}."""
    return {k: direct(d) for k, d in documents().items()}


@pytest.fixture(scope="module")
def records(solved):
    out = {k: record_of(solved[k], d) for k, d in documents().items()}
    out["mesh"] = record_of(mesh_gives_way(solved["pull_in"]), short_beam(modes=2))
    return out


@pytest.fixture(scope="module")
def shown(records):
    """{case: the page's texts and curve}."""
    found = pages(*[{"action": a, "record": r} for r in records.values() for a in ("html", "curve")])
    return {k: {**found[2 * i], "curve": found[2 * i + 1]} for i, k in enumerate(records)}


def text(html) -> str:
    return unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]*>", " ", html))).strip()


def table(html, attr) -> list:
    """[(status, [cell texts])] of one table's body."""
    body = re.search(rf"<table[^>]*{attr}.*?<tbody>(.*?)</tbody>", html, re.S)[1]
    return [(m[1], [unescape(x) for x in re.findall(r"<t[hd][^>]*>(.*?)</t[hd]>", m[2])])
            for m in re.finditer(r'<tr data-status="(\w+)">(.*?)</tr>', body, re.S)]


def six(value) -> str:
    return "—" if value is None else f"{float(value):.6g}"


def same_number(cell, value) -> bool:
    return cell == "—" if value is None else float(cell) == float(six(value))


# --------------------------------------------------------------------------- SA1

def test_sa1_the_route_is_simcase_run(client, solved):
    result = solved["pull_in"]
    status, record, _seconds = route(client, short_beam(modes=2))
    assert status["status"] == "done", status
    assert record["result_sha256"] == {k: sha(v) for k, v in sorted(result.arrays().items())}
    s = json.loads(results_common.dumps_summary(result.summary()))
    assert record["actuation"] == {"stability": s["stability"], "voltages": s["voltages"], "vibration": s["vibration"]}
    a = result.arrays()
    for axis, name in (("x", "curve_travel"), ("y", "curve_electric_potential")):
        assert np.array_equal(record["curve"][axis]["values"], a[name])
    assert np.array_equal(record["curve"]["solid"], a["curve_stable"])
    force, charge = a["curve_electric_force_per_depth"], a["curve_charge_per_depth"]
    assert [v["values"] for v in record["curve"]["columns"]] == [force[:, 0].tolist(), force[:, 1].tolist(), charge.tolist()]


def test_sa1_fields_are_the_solids_arrays(solved, records):
    result, record = solved["pull_in"], records["pull_in"]
    a, fields = result.arrays(), {f["name"]: f for f in record["fields"]}
    solid = a["triangle_regions"] == result.summary()["region_names"].index("beam")
    assert np.array_equal(c.u32(record["mesh"]["parts"]["solid"]), np.flatnonzero(solid))
    inside = np.isin(np.arange(len(a["node_coordinates"])), a["triangles"][solid])
    assert record["default_field"] == "displacement_magnitude@1"          # the highest voltage with a state
    for k in (0, 1):
        for name, vector in (("displacement", a["displacement"][k]), ("mode_1", a["mode_shape"][k, 0]), ("mode_2", a["mode_shape"][k, 1])):
            for part, want in (("magnitude", np.hypot(*vector.T)), ("x", vector[:, 0]), ("y", vector[:, 1])):
                got = c.f32(fields[f"{name}_{part}@{k}"]["values"])
                assert np.all(np.isnan(got[~inside]))
                assert np.allclose(got[inside], want[inside], rtol=1e-7, atol=0)
    assert not any("@2" in name for name in fields)                       # no field for the voltage without a state
    assert [g["available"] for g in record["groups"]] == [True, True, False]
    assert fields["region"]["labels"] == ["beam (silicon): solid", "background (physmat:vacuum): gap"]


# --------------------------------------------------------------------------- SA2, SA5, SA6

def test_sa5_a_pull_in_limit(shown, records):
    st, page = records["pull_in"]["actuation"]["stability"], shown["pull_in"]
    block = text(page["limit"])
    assert f"Usable voltage limit {six(st['usable_limit']['electric_potential']['value'])} V" in block
    assert "Pull-in: the voltage has its maximum there." in block and "not a safe limit" not in block
    assert st["mesh_note"] in block and "on the unsafe side" in block
    assert page["run"].startswith("Run 1 ended after 2 s. Usable limit ") and "complete" not in page["run"]


def test_sa5_ripples_make_the_voltage_maximum_no_safe_limit(shown, records):
    st, page = records["ripples"]["actuation"]["stability"], shown["ripples"]
    limit, top = st["usable_limit"]["electric_potential"]["value"], st["voltage_maximum"]["value"]
    assert limit < 0.9 * top
    value = re.search(r"data-p2d-limit-value>(.*?)</p>", page["limit"])[1]
    assert value == f"{six(limit)} V"
    unsafe = re.search(r"data-p2d-unsafe[^>]*>(.*?)</p>", page["limit"])[1]
    assert unsafe == f"The voltage maximum, {six(top)} V, is not a safe limit: the usable limit is {six(limit / top)} of it."
    assert six(limit) in page["run"] and six(top) not in page["run"] and "p2d-attention" in page["limit"]


def test_a_model_cut_at_planes_of_symmetry_says_so_beside_the_limit(shown, records):
    for name in ("ripples", "pull_in"):
        note = records[name]["actuation"]["stability"]["symmetry_note"]
        assert (note is not None) == (name == "ripples") == ("data-p2d-symmetry-note" in shown[name]["limit"])
        assert note is None or note in text(shown[name]["limit"])


def test_no_limit_within_a_symmetry_is_not_called_higher_for_every_motion(shown):
    """The left half of the short beam, stable to its largest travel: the limit lies higher within the symmetry only."""
    half = short_beam(volts=(0, 500), travel=0.05)
    half["geometry"]["components"]["switch"]["domain"]["xmax"] = half["geometry"]["components"]["switch"]["features"][0]["w"] = 10
    half["physics"]["actuator"]["prescribed_displacement"]["right"] = {"x": "0 um"}
    half["physics"]["actuator"]["sliding_boundary"] = ["right"]
    record = record_of(direct(half), half)
    note, block = record["actuation"]["stability"]["symmetry_note"], text(pages({"action": "html", "record": record})[0]["limit"])
    assert note and f"The model may be cut at planes of symmetry: {note}" in block
    assert "Within this symmetry the solid was stable up to" in block and "The limit within this symmetry lies higher" in block
    assert "Its limit lies higher" not in block and "Its limit lies higher" in text(shown["short"]["limit"])


def test_sa6_no_limit_is_said_with_the_end_of_the_curve(shown, records):
    for name in ("short", "no_voltage"):
        end, block = records[name]["actuation"]["stability"]["curve_end"], text(shown[name]["limit"])
        assert block.startswith("Usable voltage limit Not found The solid was stable up to "
                                f"{six(end['electric_potential']['value'])} V, where the curve ended at its largest travel (0.05 of")
        assert "p2d-attention" in shown[name]["limit"] and "without finding a usable limit" in shown[name]["run"]
    assert "No voltage was requested" in shown["no_voltage"]["tables"]


def test_sa6_a_solver_that_stopped_is_told(records):
    r = copy.deepcopy(records["ripples"])
    r["actuation"]["stability"]["curve_end"].update(reason="solver_stopped", detail="the steps became too small")
    found = copy.deepcopy(records["short"])
    found["actuation"]["stability"]["curve_end"].update(reason="solver_stopped", detail="the steps became too small")
    after, none = pages({"action": "html", "record": r}, {"action": "html", "record": found})
    assert "The solver could not follow the curve past travel" in text(after["limit"]) and "too small" in after["limit"]
    assert "where the solver stopped. Its limit is not known." in text(none["limit"])


STATUS = {"stable": "stable", "no_stable_equilibrium": "no stable state: at or above the usable limit",
          "beyond_the_end_of_the_curve": "not known: above the end of the curve", "computed": "computed", "unbiased": "no voltage",
          "mesh_unstable": "not given: stable, but single elements of this mesh give way"}


@pytest.mark.parametrize("name, volts, frequencies", [
    ("pull_in", ["stable", "stable", "no_stable_equilibrium"], ["computed", "computed", "no_stable_equilibrium"]),
    ("ripples", ["stable", "no_stable_equilibrium"], None),
    ("short", ["stable", "stable", "beyond_the_end_of_the_curve"], ["computed", "computed", "beyond_the_end_of_the_curve"]),
    ("mesh", ["stable", "stable", "no_stable_equilibrium"], ["computed", "mesh_unstable", "no_stable_equilibrium"])])
def test_sa2_sa6_the_tables_are_the_records_numbers_and_statuses(shown, records, name, volts, frequencies):
    a = records[name]["actuation"]
    rows = table(shown[name]["tables"], "data-p2d-voltages")
    assert [r[0] for r in rows] == volts
    for (status, cells), v in zip(rows, a["voltages"], strict=True):
        force = v["electric_force_per_depth"]
        want = [v["maximum_displacement"]["value"], v["travel"], v["voltage_over_usable_limit"], force["x"]["value"],
                force["y"]["value"], v["charge_per_depth"]["value"], v["travel_sensitivity"]]
        assert same_number(cells[0], v["electric_potential"]["value"]) and cells[1] == STATUS[status]
        assert len(cells) == 9 and all(same_number(x, y) for x, y in zip(cells[2:], want, strict=True)), (cells, want)
        if status != "stable":
            assert [x for i, x in enumerate(cells) if i not in (0, 1, 4)] == ["—"] * 6
    if frequencies is None:
        assert "data-p2d-frequencies" not in shown[name]["tables"]
        return
    rows = table(shown[name]["tables"], "data-p2d-frequencies")
    assert [r[0] for r in rows] == ["unbiased", *frequencies]
    first = [f["value"] for f in a["vibration"]["unbiased_natural_frequencies"]]
    assert all(same_number(x, y) for x, y in zip(rows[0][1][2:], [*first, 1, None], strict=True))
    for (status, cells), v in zip(rows[1:], a["voltages"], strict=True):
        found = v["natural_frequencies"]
        want = ([f["value"] for f in found] if found else [None] * len(first)) + [
            v["frequency_over_unbiased"], max(v["unresolved_fraction"]) if found else None]
        assert cells[1] == STATUS[status] and all(same_number(x, y) for x, y in zip(cells[2:], want, strict=True)), (cells, want)


def test_sa2_the_values_and_the_probe(solved, records, shown):
    s = solved["pull_in"].summary()
    rows = dict(shown["pull_in"]["values"])
    st = s["stability"]
    assert rows["Mesh"] == f"{s['mesh']['nodes']} nodes, {s['mesh']['triangles']} triangles"
    for label, value in (("Gap", s["gap"]["value"]), ("Element layers in the gap", st["gap_element_layers"]),
                         ("Limit of all motions of the mesh", st["limit_of_all_mesh_motions"]["electric_potential"]["value"]),
                         ("Travel at the end of the curve", st["curve_end"]["travel"])):
        assert same_number(rows[label].split(" ")[0], value), label
    x = solved["pull_in"].arrays()["node_coordinates"]
    k = int(np.argmin(np.hypot(x[:, 0] - 10e-6, x[:, 1] - 1.5e-6)))
    inside, gap, region = pages(*[{"action": "probe", "record": records["pull_in"], "field": f, "points": [p]} for f, p in (
        ("displacement_y@1", x[k].tolist()), ("displacement_y@1", [10e-6, 0.5e-6]), ("region", [10e-6, 0.5e-6]))])
    want = float(np.float32(solved["pull_in"].arrays()["displacement"][1, k, 1]))
    assert inside[0].startswith(f"u_y = {json.dumps(float(six(want)))}".split("e")[0])
    assert float(inside[0].split(" ")[2]) == pytest.approx(want, rel=1e-5)
    assert gap == ["u_y has no value here."]
    assert region[0].startswith("region = background (physmat:vacuum): gap at x = ")


# --------------------------------------------------------------------------- SA3

@pytest.mark.parametrize("field", ["displacement_magnitude@1", "displacement_x@1", "mode_2_y@1"])
def test_sa3_painted_values_are_numpy_and_the_gap_is_not_painted(solved, records, field):
    w, h = 300, 60
    got, = pages({"action": "drawn", "record": records["pull_in"], "field": field, "width": w, "height": h})
    a = solved["pull_in"].arrays()
    vector = a["displacement"][1] if field.startswith("displacement") else a["mode_shape"][1, 1]
    part = field.split("@")[0].rsplit("_", 1)[1]
    values = np.hypot(*vector.T) if part == "magnitude" else vector[:, "xy".index(part)]
    x, tris = a["node_coordinates"], a["triangles"]
    solid = a["triangle_regions"] == solved["pull_in"].summary()["region_names"].index("beam")
    px, py = np.meshgrid(np.arange(w) + 0.5, np.arange(h) + 0.5)
    world = np.stack([got["center"][0] + (px - w / 2) / got["scale"], got["center"][1] - (py - h / 2) / got["scale"]], axis=-1)
    want, covered = np.full((h, w), np.nan), np.zeros((h, w), dtype=bool)
    for t in tris[solid]:
        p1, p2, p3 = x[t]
        T = np.linalg.inv(np.array([p1 - p3, p2 - p3]).T)
        l1, l2 = np.moveaxis((world - p3) @ T.T, -1, 0)
        lam = np.stack([l1, l2, 1 - l1 - l2])
        hit = np.all(lam > 1e-9, axis=0)
        want[hit] = np.tensordot(values[t], lam[:, hit], 1)
        covered |= np.all(lam > -1e-9, axis=0)
    drawn = np.array([[np.nan if v is None else v for v in got["values"][i * w:(i + 1) * w]] for i in range(h)])
    clear = ~np.isnan(want)
    assert clear.sum() > 1500 and np.array_equal(~np.isnan(drawn) & ~covered, np.zeros((h, w), dtype=bool))
    assert np.max(np.abs(drawn[clear] - want[clear])) <= 1e-6 * np.max(np.abs(values))
    gap = world[..., 1] < 1e-6 - 1e-12
    assert gap.sum() > 1000 and np.all(np.isnan(drawn[gap])) and got["coloured"] == int(np.sum(~np.isnan(drawn)))


# --------------------------------------------------------------------------- SA4

@pytest.mark.parametrize("name", ["pull_in", "ripples", "short"])
def test_sa4_the_curve_on_the_drawing(solved, records, shown, name):
    a, page = solved[name].arrays(), shown[name]["curve"]
    v, u, stable = a["curve_electric_potential"], a["curve_travel"], a["curve_stable"]
    b = page["box"]
    sx = b["left"] + (b["width"] - b["left"] - b["right"]) * u / u.max()
    sy = b["height"] - b["bottom"] - (b["height"] - b["top"] - b["bottom"]) * v / (1.05 * v.max())
    assert np.max(np.abs(np.array(page["points"]) - np.stack([sx, sy], axis=1))) <= 0.5
    # a line is solid from a stable point on, so up to the limit (itself not stable), and goes through the requested states
    assert all(s["solid"] == stable[s["after"]] for s in page["segments"])
    assert [p["to"] for p in page["segments"][:-1]] == [p["from"] for p in page["segments"][1:]]
    ends = [page["segments"][0]["from"], *(s["to"] for s in page["segments"])]
    states = [m["at"] for m in page["marks"] if m["kind"] == "requested" and m["onCurve"]]
    assert [p for p in ends if p in page["points"]] == page["points"] and all(m in ends for m in states)
    assert len(ends) == len(page["points"]) + sum(m not in page["points"] for m in states)
    # the drawing itself: every segment in the path of its kind, at its points
    lines = dict(re.findall(r'data-line="(\w+)"[^>]* d="([^"]*)"', shown[name]["svg"]))
    for kind, wanted in (("solid", True), ("dashed", False)):
        ends = [s for s in page["segments"] if s["solid"] is wanted]
        drawn = re.findall(r"M([\d.]+) ([\d.]+)L([\d.]+) ([\d.]+)", lines.get(kind, ""))
        assert len(drawn) == len(ends)
        for got, s in zip(drawn, ends):
            assert np.max(np.abs(np.array(got, float) - np.array([*s["from"], *s["to"]]))) <= 0.5
    marks = {m["kind"]: m for m in page["marks"] if m["kind"] != "requested"}
    st = records[name]["actuation"]["stability"]
    if st["usable_limit"]["electric_potential"]["value"] is None:
        assert "limit" not in marks and 'data-mark="limit"' not in shown[name]["svg"]
    else:
        assert marks["limit"]["y"] == st["usable_limit"]["electric_potential"]["value"]
        assert marks["limit"]["x"] == st["usable_limit"]["travel"] and marks["maximum"]["y"] == st["voltage_maximum"]["value"]
        assert abs(marks["limit"]["at"][0] - (b["left"] + (b["width"] - b["left"] - b["right"]) * marks["limit"]["x"] / u.max())) <= 0.5
    asked = [m for m in records[name]["curve"]["marks"] if m["kind"] == "requested"]
    rows = records[name]["actuation"]["voltages"]
    assert [(m["x"], m["y"]) for m in asked] == [(r["travel"], r["electric_potential"]["value"]) for r in rows]
    above = sum(m["y"] > 1.05 * v.max() for m in asked)
    assert page["above"] == above and ("above the curve" in text(shown[name]["legend"])) == (above > 0)
    status = {r["status"] for r in rows}
    said = text(shown[name]["legend"])
    assert ("without a stable state" in said) == ("no_stable_equilibrium" in status)
    assert ("its state not known" in said) == ("beyond_the_end_of_the_curve" in status)
    for k, line in enumerate(page["texts"]):
        assert line.startswith(f"Point {k + 1} of {len(v)}: voltage ") and line.endswith("; stable" if stable[k] else "; not stable")
        assert same_number(line.split("voltage ")[1].split(" ")[0], v[k])


def test_the_legend_does_not_call_an_unknown_state_unstable():
    """500 V lies on this curve, 610 V above its end, on the drawing: no limit was found, so its state is not known."""
    d = short_beam(volts=(0, 500, 610), travel=0.05)
    page, curve = pages(*[{"action": a, "record": record_of(direct(d), d)} for a in ("html", "curve")])
    assert [r[0] for r in table(page["tables"], "data-p2d-voltages")][-1] == "beyond_the_end_of_the_curve"
    assert curve["above"] == 0 and page["svg"].count('data-mark="requested-off"') == 1
    said = text(page["legend"])
    assert said.count("□") == 1 and "its state not known" in said and "without a stable state" not in said


# --------------------------------------------------------------------------- SA7, SA8

def test_sa7_every_warning_is_shown(solved, records, shown):
    for name in ("pull_in", "ripples", "short"):
        wanted = [d for d in solved[name].summary()["diagnostics"] if d["severity"] == "warning"]
        assert wanted and len(shown[name]["warnings"]) == len(wanted)
        for line, d in zip(shown[name]["warnings"], wanted):
            assert line.startswith(f"{d['code']} at {d['path']}: ") and d["message"] in line


def altered(path, value):
    d = short_beam(modes=2)
    *keys, last = path
    at = d
    for k in keys:
        at = at[k]
    if value is None:
        del at[last]
    else:
        at[last] = value
    return d


P, M = ("physics", "actuator"), ("materials", "silicon")
REFUSALS = {
    "order": ((*P, VOLTAGES), {"unit": "V", "values": [100, 50]}, "voltages", "increasing order"),
    "negative": ((*P, VOLTAGES), {"unit": "V", "values": [-5, 50]}, "voltages", ">= 0"),
    "no mode": ((*P, "mode_count"), 0, "modes", "mode_count"),
    "too many modes": ((*P, "mode_count"), 21, "modes", "1 to 20 natural frequencies"),
    "density": ((*M, "mass_density"), None, "materials.silicon", "needs it for mode_count"),
    "poisson": ((*M, "poisson_ratio"), 0.5, "materials.silicon", "poisson_ratio"),
    "travel": ((*P, "maximum_travel"), 1.5, "travel", "maximum_travel"),
    "size": (("mesh", "element_size"), "0 um", "element_size", "element_size"),
    "region": ((*P, "solid_regions"), ["bridge"], "shape", "is not a region with a material"),
    "load": ((*P, "traction"), {"top": ["0 Pa", "1 Pa"]}, "type", "mechanical loads are not taken"),
}


def test_sa8_refusals_in_the_kinds_words_at_their_row(client):
    answers = {}
    for name, (path, value, _row, words) in REFUSALS.items():
        doc = altered(path, value)
        got = client.post("/api/physics2d/check", json={"doc": doc}).json()
        with pytest.raises(DocumentError) as raised:
            d = Document.from_dict(copy.deepcopy(doc))
            d.validate()
        assert not got["ok"] and got["detail"] == str(raised.value) and words in got["detail"], name
        assert got["path"] == raised.value.path, name
        answers[name] = doc, got
    rows = pages(*[q for doc, got in answers.values() for q in (
        {"action": "paths", "doc": doc, "paths": [got["path"]]}, {"action": "rows", "doc": doc, "refusal": got},
        *({"action": "settings", "doc": doc, "selection": REFUSALS[name][2], "refusal": got} for name in REFUSALS
          if answers[name][0] is doc))])
    for i, (name, (_path, _value, row, _words)) in enumerate(REFUSALS.items()):
        where, tree, settings = rows[3 * i:3 * i + 3]
        assert where == [row], name
        assert [r[0] for r in tree if r[2].endswith("⚠")] == [row], name
        assert f"<p refused={row}>{answers[name][1]['detail']}</p>" in settings, name


def test_a_run_too_large_for_a_record_is_refused_before_the_solve(monkeypatch):
    monkeypatch.setattr(physics2d_actuation, "RECORD_BYTES", 15_000)
    with pytest.raises(DocumentError, match="3 voltages with 2 modes each on 99 mesh nodes give 27 fields") as raised:
        physics2d_actuation.mesh(physics2d_actuation.read(short_beam(modes=2)))
    assert raised.value.path == "physics.actuator.mode_count"


# --------------------------------------------------------------------------- SA9, the document's edits

def test_sa9_sessions_come_back_byte_for_byte(records):
    runs = [records[k] for k in ("pull_in", "ripples", "short", "mesh")]
    first, = pages({"action": "session", "doc": short_beam(), "runs": runs})
    back, = pages({"action": "read", "text": first["text"]})
    again, = pages({"action": "session", "doc": back["document"], "runs": back["runs"]})
    assert back == {"document": short_beam(), "runs": runs} and again["text"] == first["text"]


def test_a_record_that_contradicts_itself_is_refused(records):
    def bad(change):
        r = copy.deepcopy(records["pull_in"])
        change(r)
        return {"action": "session", "doc": short_beam(), "runs": [r]}
    asked = {
        "no known status": lambda r: r["actuation"]["voltages"][2].pop("status"),
        "says otherwise": lambda r: r["actuation"]["voltages"][2]["maximum_displacement"].update(value=0.0),
        "without its reason": lambda r: r["actuation"]["stability"]["usable_limit"].update(reason=None),
        "do not match their status": lambda r: r["actuation"]["voltages"][1].update(natural_frequencies=None),
        "every column": lambda r: r["curve"]["solid"].pop(),
        "not a part of its mesh": lambda r: r["mesh"]["parts"].clear(),
        "belongs to no state": lambda r: r["groups"][1].update(available=False)}
    for (words, _), answer in zip(asked.items(), pages(*map(bad, asked.values()))):
        assert words in answer["error"], (words, answer)


def test_edits_change_only_their_value_and_are_read_by_the_kind():
    doc = short_beam()
    doc["materials"]["silicon"]["youngs_modulus"] = {"value": "169 GPa", "accept": {"W-MAGNITUDE": "as measured"}}
    ops = {
        "volts": [["setVoltages", "10, 20.5, 3e1 V"]], "own units": [["setVoltages", "0.9 kV, 1, 2 kV"]],
        "no volts": [["setVoltages", ""]], "same volts": [["setVoltages", "0, 500, 5000 V"]],
        "travel": [["setTravel", "0.3"]], "default travel": [["setTravel", ""]],
        "modes": [["setMaterial", "silicon", {"mass_density": "2.329 g/cm^3"}], ["setModes", "3"]],
        "same material": [["setMaterial", "silicon", {"youngs_modulus": "169 GPa", "poisson_ratio": "0.22", "mass_density": ""}]],
        "modulus": [["setMaterial", "silicon", {"youngs_modulus": "130 GPa"}]],
        "gap": [["setGapPermittivity", "2.5"]], "same gap": [["setGapPermittivity", "1"]], "size": [["setElementSize", "500 nm"]]}
    got = dict(zip(ops, pages(*[{"action": "edit", "doc": doc, "ops": o} for o in ops.values()]), strict=True))
    for name, answer in got.items():
        d = Document.from_dict(copy.deepcopy(answer["doc"]))
        d.validate()
        got[name] = answer["doc"], d.si
    si = {k: v[1]["physics"]["actuator"] for k, v in got.items()}
    assert si["volts"][VOLTAGES] == [10, 20.5, 30] and np.allclose(si["own units"][VOLTAGES], [900, 1000, 2000], rtol=1e-15)
    assert VOLTAGES not in got["no volts"][0]["physics"]["actuator"]
    for name in ("same volts", "same material", "same gap"):
        assert got[name][0] == doc, name
    assert si["travel"]["maximum_travel"] == 0.3 and si["default travel"]["maximum_travel"] == 0.6
    assert si["modes"]["mode_count"] == 3 and got["modes"][1]["materials"]["silicon"]["mass_density"] == pytest.approx(2329)
    assert got["modulus"][0]["materials"]["silicon"]["youngs_modulus"] == "130 GPa"
    assert got["size"][1]["mesh"]["element_size"] == pytest.approx(5e-7)
    gap = got["gap"][0]
    assert gap["geometry"]["components"]["switch"]["background"]["material"] == "gap_dielectric"
    assert gap["materials"] == {**doc["materials"], "gap_dielectric": {"relative_permittivity": 2.5}}
    again, own = pages({"action": "edit", "doc": gap, "ops": [["setGapPermittivity", "3"]]},
                       {"action": "paths", "doc": gap, "paths": ["materials.gap_dielectric.relative_permittivity"]})
    assert again["doc"]["materials"]["gap_dielectric"] == {"relative_permittivity": 3} and own == ["gap"]


def test_the_setters_refuse_in_named_words():
    asked = {"Give the voltages a unit": ["setVoltages", "10, 20"], "in the same unit": ["setVoltages", "900 mV, 1 V"], "is not one": ["setVoltages", "10, x V"],
             "A is not a unit of the voltages": ["setVoltages", "10 A"], "without a unit": ["setTravel", "0.3 um"],
             "whole number": ["setModes", "2.5"], "must be above 0": ["setMaterial", "silicon", {"youngs_modulus": "-1 GPa"}],
             "No material named steel": ["setMaterial", "steel", {}], "as a number": ["setGapPermittivity", ""],
             "Give the element size a unit": ["setElementSize", "1"]}
    for (words, _), answer in zip(asked.items(), pages(*[{"action": "edit", "doc": short_beam(), "ops": [o]} for o in asked.values()])):
        assert words in answer["error"], (words, answer)


def test_every_unit_the_page_takes_is_the_readers():
    units, = pages({"action": "units"})
    for key, path in (("youngs_modulus", (*M, "youngs_modulus")), ("mass_density", (*M, "mass_density")),
                      ("length", ("mesh", "element_size"))):
        for unit, factor in units[key].items():
            size = {"youngs_modulus": 1e11, "mass_density": 2000, "length": 1e-6}[key]
            si = Document.from_dict(altered(path, f"{size / factor!r} {unit}")).si
            for k in path:
                si = si[k]
            assert si == pytest.approx(size, rel=1e-12), (key, unit)
    for unit, factor in units["voltage"].items():
        si = Document.from_dict(altered((*P, VOLTAGES), {"unit": unit, "values": [5 / factor]})).si
        assert si["physics"]["actuator"][VOLTAGES] == pytest.approx([5], rel=1e-12), unit


def test_the_examples_and_the_check(client):
    shipped = json.loads((c.STATIC / "physics2d-actuation-examples.json").read_text(encoding="utf-8"))
    assert [x["name"] for x in shipped] == ["em_actuated_beam", "em_rippling_layer", "actuated_beam_modes"]
    assert shipped[0]["document"] == c.example("em_actuated_beam") and shipped[1]["document"] == c.example("em_rippling_layer")
    assert shipped[2]["document"]["physics"]["actuator"]["mode_count"] == 3
    for x in shipped:
        got = client.post("/api/physics2d/check", json={"doc": x["document"]}).json()
        assert got["ok"] and got["adapter"] == "actuation2d" and got["estimated_triangles"] > 0
    types = client.get("/api/physics2d/types").json()["adapters"]
    assert {"adapter": "actuation2d", "title": "Electrostatic actuation", "types": ["em.electrostatic_actuation2d"],
            "max_triangles": physics2d_actuation.MAX_TRIANGLES} in types
