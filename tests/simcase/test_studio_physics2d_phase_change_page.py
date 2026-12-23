# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Phase change on Studio's 2D physics page, the page's side: the phase-change adapter's page module
(``workspace-physics2d-phase-change.mjs``) and the shell's record functions run in node on the route's records
(registered before the code, 2026-12-23).

- PC2, PC3: the shell accepts the records; the page shows no rate at the first instant and step k - 1 at instant k.
- PC4: the page's melt front (f = 0.5) equals a numpy marching-triangles reference within 1e-9 of the domain's largest
  extent; on the strip, the segments' mean x is within one cell (10 mm) of the melted length at each kept instant,
  and at 0.25 s within two cells of the similarity solution's front.
- PC6: each refusal of the check route names a tree row.
- PC8: a document with a front and one where nothing melts: the second gives no segment and the page says so.
- The estimate: a range in the adapter's check line, its slow end the one the confirmation reads.
- K: the setters rebuild the shipped square from its geometry byte for byte and that document runs as the shipped
  one (PC1); each setter and its removal give the document back; the setters refuse in named words before the
  document changes; a table is kept through Save and Open; a session is written, read and written again alike; the
  reader accepts every unit spelling the page offers; every path names a tree row.
"""

from __future__ import annotations

import copy
import json
import math
import re
import subprocess

import numpy as np
import pytest
from fastapi.testclient import TestClient
from scipy.optimize import brentq
from simcase import Document, run
from simcase.studio import physics2d_phase_change as pc2, physics2d_runs
from simcase.studio.server import app
from studio_physics2d_cases import f32, f64, u32
from test_studio_physics2d_phase_change import (
    HERE,
    REFUSALS,
    SHIPPED,
    SQUARE_GEOMETRY,
    STATIC,
    direct,
    route,
    routed,
    sha,
    side_nodes_by_coordinates,
    square,
    strip,
)

RUNNER = HERE / "studio_physics2d_phase_change_runner.mjs"


def node(request: dict):
    out = subprocess.run(["node", str(RUNNER), STATIC.as_uri() + "/"], input=json.dumps(request), capture_output=True,
                         text=True, timeout=120, check=False)
    assert out.returncode == 0, out.stderr
    return json.loads(out.stdout)


@pytest.fixture(scope="module")
def client():
    with TestClient(app) as cl:
        yield cl


# --------------------------------------------------------------------------------------------- PC2, PC3, PC6

@pytest.mark.parametrize("name", ["strip", "square", "cold"])
def test_pc2_the_shell_accepts_the_record(client, name):
    _doc, status, record = routed(client, name)
    assert status["status"] == "done", status
    assert node({"action": "check", "record": record}) == {"ok": True}


@pytest.mark.parametrize("name, build", REFUSALS, ids=[n for n, _ in REFUSALS])
def test_pc6_each_refusal_names_a_tree_row(client, name, build):
    doc = build()
    answer = client.post("/api/physics2d/check", json={"doc": doc}).json()
    assert answer["ok"] is False, answer
    rows = [r[0] for r in node({"action": "rows", "doc": doc, "refusal": answer})]
    row = node({"action": "paths", "doc": doc, "paths": [answer["path"]]})[0]
    assert row in rows and row != "type", (name, row)
    marked = [r for r in node({"action": "rows", "doc": doc, "refusal": answer}) if r[2].endswith("⚠")]
    assert marked, (name, answer["path"])

def test_pc3_the_page_shows_no_rate_at_the_first_instant_and_step_k_minus_1_at_k(client):
    _doc, _status, record = routed(client, "square")
    first = node({"action": "tables", "record": record, "instant": 0})
    assert all(cell == "—" for row in first["boundary"]["rows"] for cell in row[1:])
    assert dict(first["values"])["Newton iterations of the step to this instant"] == "—"
    third = node({"action": "tables", "record": record, "instant": 2})
    a = direct("square").arrays()
    left = next(r for r in third["boundary"]["rows"] if r[0] == "left")
    want = float(np.sum(a["outward_convective_heat_rate_per_depth"][1][side_nodes_by_coordinates(a["node_coordinates"])["left"]]))
    assert left[3] == str(float(f"{want:.6g}"))
    assert third["time"] == "t = 36 s (instant 3 of 101)"


# --------------------------------------------------------------------------------------------- PC4, PC8

def marching_triangles(x, tris, f, level):
    """The reference: the zero set of the P1 interpolant of f - level on each triangle (a node at the level counts as
    above), as sorted segments."""
    up = f >= level
    out = []
    for t in tris:
        if up[t[0]] == up[t[1]] == up[t[2]]:
            continue
        ends = []
        for i, j in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
            if up[i] != up[j]:
                s = (level - f[i]) / (f[j] - f[i])
                ends.append(x[i] + s * (x[j] - x[i]))
        out.append(ends)
    return np.array(out).reshape(-1, 2, 2)


def canonical(segments):
    segs = np.asarray(segments, dtype=float).reshape(-1, 2, 2)
    flipped = np.where((segs[:, 0, 0] > segs[:, 1, 0])[:, None, None], segs[:, ::-1], segs)
    order = np.lexsort((flipped[:, 0, 1], flipped[:, 0, 0]))
    return flipped[order]


def neumann_front(t):
    """The two-phase Neumann problem of the shipped strip: s(t) = 2 lambda sqrt(alpha_l t), written from the closed form."""
    from scipy.special import erf, erfc  # noqa: F401
    kl, cl, ks, cs, lat, tm, tw, ti = 1.0, 1.0, 2.0, 1.5, 10.0, 273.15, 283.15, 263.15
    al, as_ = kl / cl, ks / cs
    nu = math.sqrt(al / as_)
    st_l, st_s = cl * (tw - tm) / lat, cs * (tm - ti) / lat
    f = lambda lam: st_l / (math.exp(lam ** 2) * math.erf(lam)) - st_s / (
        nu * math.exp(nu ** 2 * lam ** 2) * math.erfc(nu * lam)) - lam * math.sqrt(math.pi)
    return 2 * brentq(f, 1e-6, 5.0, xtol=1e-15) * math.sqrt(al * t)


@pytest.mark.parametrize("name", ["strip", "square"])
def test_pc4_the_page_front_is_the_marching_triangles_reference(client, name):
    _doc, _status, record = routed(client, name)
    page = node({"action": "isolines", "record": record})
    x = f64(record["mesh"]["nodes"]).reshape(-1, 2)
    tris = u32(record["mesh"]["triangles"]).reshape(-1, 3).astype(int)
    extent = float((x.max(axis=0) - x.min(axis=0)).max())
    worst, drawn = 0.0, 0
    for j, front in enumerate(page):
        (line,) = front
        assert line["title"] == "melt front"
        f = f32(record["steps"]["fields"]["liquid_fraction"][j]).astype(float)
        want = canonical(marching_triangles(x, tris, f, 0.5))
        got = canonical(line["segments"])
        assert got.shape == want.shape, (j, got.shape, want.shape)
        if want.size:
            worst = max(worst, float(np.abs(got - want).max()))
            drawn += 1
    print(f"PC4 {name}: {drawn} instants with a front; largest difference {worst:.2e} m ({worst / extent:.2e} of the extent)")
    assert drawn > 0 and worst <= 1e-9 * extent


def test_pc4_the_strip_front_is_at_the_melted_length_and_the_similarity_front(client):
    _doc, _status, record = routed(client, "strip")
    page = node({"action": "isolines", "record": record})
    h = 4.0 / 400
    a = direct("strip").arrays()
    kept = pc2.kept_instants(len(a["time"]))
    worst = 0.0
    for j, k in enumerate(kept):
        segments = np.asarray(page[j][0]["segments"], dtype=float).reshape(-1, 2, 2)
        melted = float(a["melted_length"][k])
        if not segments.size:
            assert melted <= h, (j, melted)
            continue
        mean_x = float(segments[..., 0].mean())
        worst = max(worst, abs(mean_x - melted))
    last = np.asarray(page[-1][0]["segments"], dtype=float).reshape(-1, 2, 2)
    exact = neumann_front(0.25)
    off = abs(float(last[..., 0].mean()) - exact)
    print(f"PC4 strip: front against the melted length within {worst * 1e3:.3g} mm (one cell {h * 1e3:g} mm); "
          f"at 0.25 s {float(last[..., 0].mean()):.6g} m against the similarity front {exact:.6g} m ({off * 1e3:.3g} mm)")
    assert record["time"]["values"][-1] == 0.25
    assert worst <= h and off <= 2 * h


def test_pc8_a_front_and_none(client):
    _doc, status, record = routed(client, "cold")
    assert status["status"] == "done", status
    assert float(np.max(direct("cold").arrays()["liquid_fraction"])) == 0.0
    page = node({"action": "isolines", "record": record})
    for (line,) in page:
        assert line["segments"] == [] and line["length"] == 0
        assert line["text"] == "No melt front here: f is below 0.5 everywhere."
    _doc, _status, melted = routed(client, "square")
    last = node({"action": "isolines", "record": melted})[-1][0]
    assert last["segments"] and last["text"] == "melt front: f = 0.5 (the white and black line)"


# --------------------------------------------------------------------------------------------- the estimate (S9)

def test_the_estimate_is_a_range_and_its_slow_end_asks(client):
    got = client.post("/api/physics2d/check", json={"doc": square()}).json()
    (a_low, a_high), (b_low, b_high) = pc2.SECONDS_PER_STEP, pc2.SECONDS_PER_TRIANGLE_STEP
    assert got["estimated_triangles"] == 800
    # (per step + per triangle and step) x steps, and the child's own seconds (physics2d_runs.CHILD_SECONDS)
    assert got["estimated_seconds_low"] == pytest.approx((a_low + b_low * 800) * 100 + physics2d_runs.CHILD_SECONDS)
    assert got["estimated_seconds"] == pytest.approx((a_high + b_high * 800) * 100 + physics2d_runs.CHILD_SECONDS)
    assert node({"action": "lines", "checked": got}) == [
        "Estimated solve time: 0.34 to 1.1 s (an estimate from runs with one thread on one machine; the Newton iterations "
        "per step vary with the front)."]
    big = client.post("/api/physics2d/check", json={"doc": square(100, 800, 1800.0)}).json()
    assert big["estimated_seconds"] > 120 >= big["estimated_seconds_low"]


# --------------------------------------------------------------------------------------------- K

BUILD = [["setPhase", "solid", {"thermal_conductivity": "0.24 W/(m K)", "volumetric_heat_capacity": "1.8e6 J/(m^3 K)"}],
         ["setPhase", "liquid", {"thermal_conductivity": "0.15 W/(m K)", "volumetric_heat_capacity": "1.9e6 J/(m^3 K)"}],
         ["setLatentHeat", "1.9e8 J/m^3"], ["setMelting", {"mode": "isothermal", "melting_temperature": "300 K"}],
         ["setInitialTemperature", "295 K"],
         ["setSide", "left", {"condition": "convection", "h": "200 W/(m^2 K)", "ambient": "350 K"}],
         ["setSide", "top", {"condition": "temperature", "value": "295 K"}],
         ["setSubdivisions", 20, 20], ["setStudyTimes", "1800 s", 100]]
START = {"name": "Wax square heated on one side", "geometry": SQUARE_GEOMETRY, "material": "wax",
         "source": "illustrative values for a paraffin wax (not measured data)"}


def test_k_the_setters_rebuild_the_shipped_square_byte_for_byte_and_it_runs_as_shipped(client):
    built = node({"action": "build", "start": START, "ops": BUILD})["doc"]
    shipped = SHIPPED[1]["document"]
    assert json.dumps(built, ensure_ascii=False) == json.dumps(shipped, ensure_ascii=False)
    status, record = route(client, built)
    assert status["status"] == "done", status
    want = run(Document.from_dict(copy.deepcopy(shipped)), verbose=False).arrays()
    assert record["result_sha256"] == {k: sha(v) for k, v in sorted(want.items())}


ROUND_TRIPS = [
    ([["setSource", "1e4 W/m^3"]], [["setSource", ""]]),
    ([["setMass", "consistent"]], [["setMass", "lumped"]]),
    ([["setSide", "right", {"condition": "flux", "value": "100 W/m^2"}]], [["setSide", "right", {"condition": "insulated"}]]),
    ([["setSide", "bottom", {"condition": "convection", "h": "5 W/(m^2 K)", "ambient": "290 K"}]],
     [["setSide", "bottom", {"condition": "insulated"}]]),
    ([["setMelting", {"mode": "mushy", "solidus": "299 K", "liquidus": "301 K"}]],
     [["setMelting", {"mode": "isothermal", "melting_temperature": "300 K"}]]),
]


@pytest.mark.parametrize("ops, back", ROUND_TRIPS, ids=[o[0][0] + "-" + str(i) for i, (o, _b) in enumerate(ROUND_TRIPS)])
def test_k_each_setter_and_its_removal_give_the_document_back(ops, back):
    doc = square()
    changed = node({"action": "edit", "doc": doc, "ops": ops})["doc"]
    assert changed != doc
    Document.from_dict(copy.deepcopy(changed)).validate()
    assert node({"action": "edit", "doc": changed, "ops": back})["doc"] == doc


REFUSED_EDITS = [
    ("k at 0", [["setPhase", "solid", {"thermal_conductivity": "0 W/(m K)", "volumetric_heat_capacity": "1 J/(m^3 K)"}]],
     "The solid thermal conductivity must be above 0."),
    ("L below 0", [["setLatentHeat", "-1 J/m^3"]], "The volumetric latent heat must not be negative (0 for none)."),
    ("solidus at the liquidus", [["setMelting", {"mode": "mushy", "solidus": "300 K", "liquidus": "300 K"}]],
     "The solidus temperature must be below the liquidus temperature (for one temperature, melt at one temperature)."),
    ("a count of 0", [["setSubdivisions", 0, 20]], "The subdivision counts are whole numbers of at least 1."),
    ("no steps", [["setStudyTimes", "1 s", 0]], "The time steps are a whole number from 1 to 20000."),
    ("a unit", [["setInitialTemperature", "300 F"]], "F is not a unit of the initial temperature (K, degC)."),
]


@pytest.mark.parametrize("name, ops, words", REFUSED_EDITS, ids=[n for n, _o, _w in REFUSED_EDITS])
def test_k_the_setters_refuse_in_named_words(name, ops, words):
    assert node({"action": "edit", "doc": square(), "ops": ops}) == {"error": words}


def test_k_a_table_is_kept_and_a_step_that_breaks_it_is_refused():
    doc = strip()
    rows = {k: t for k, _l, t in node({"action": "rows", "doc": doc})}
    assert rows["side.left"] == "Temperature a table of 801 values, one per study time"
    assert node({"action": "edit", "doc": doc, "ops": [["setStudyTimes", "0.25 s", 400]]}) == {"error": (
        "left: its temperature table has 801 values, one per study time; 401 study times would break it (edit the "
        "table in the document, or keep 800 steps).")}
    assert node({"action": "edit", "doc": doc, "ops": [["setSide", "left", {"condition": "insulated"}]]}) == {
        "error": "left: a temperature table per study time, edited in the document."}
    edited = node({"action": "edit", "doc": doc, "ops": [["setLatentHeat", "12 J/m^3"], ["setSubdivisions", 200, 1]]})["doc"]
    assert edited["physics"] == doc["physics"] and edited["study"] == doc["study"]
    text = node({"action": "session", "doc": edited, "runs": []})["text"]
    back = node({"action": "read", "text": text})
    assert back["document"] == edited
    assert node({"action": "session", "doc": back["document"], "runs": []})["text"] == text


def test_k_a_session_with_a_run_is_written_read_and_written_again_alike(client):
    doc, _status, record = routed(client, "square")
    text = node({"action": "session", "doc": doc, "runs": [record]})["text"]
    back = node({"action": "read", "text": text})
    assert back["document"] == doc and back["runs"] == [record]
    assert node({"action": "session", "doc": back["document"], "runs": back["runs"]})["text"] == text


UNITS = {"conductivity": ("materials", "wax", "phase_change", "solid", "thermal_conductivity"),
         "heat_capacity": ("materials", "wax", "phase_change", "solid", "volumetric_heat_capacity"),
         "latent": ("materials", "wax", "phase_change", "volumetric_latent_heat"),
         "temperature": ("physics", "pc", "convection", "left", "ambient_temperature"),
         "film": ("physics", "pc", "convection", "left", "heat_transfer_coefficient"),
         "source": ("physics", "pc", "heat_source_density")}


def test_k_the_reader_accepts_every_unit_spelling_the_page_offers():
    text = (STATIC / "workspace-physics2d-phase-change.mjs").read_text(encoding="utf-8")
    start = text.index("export const UNITS=Object.freeze({")
    block = text[start:text.index("});", start)]
    spellings = {kind: re.findall(r"'([^']+)':", body) for kind, body in re.findall(r"(\w+):\{([^}]*)\}", block)}
    for kind, path in UNITS.items():
        for unit in spellings[kind]:
            d = square(4, 2, 10.0)
            holder = d
            for key in path[:-1]:
                holder = holder[key]
            holder[path[-1]] = f"1 {unit}" if kind != "temperature" else ("350 K" if unit == "K" else "76.85 degC")
            Document.from_dict(d).validate()
    for unit in spellings["heat_flux"]:
        d = square(4, 2, 10.0)
        d["physics"]["pc"]["inward_heat_flux"] = {"right": f"1 {unit}"}
        Document.from_dict(d).validate()
    for unit in spellings["time"]:
        d = square(4, 2, 10.0)
        d["study"]["time"] = {"unit": unit, "values": [0, 1, 2]}
        Document.from_dict(d).validate()


def test_k_every_refusal_and_warning_path_names_a_row():
    doc = square()
    rows = [r[0] for r in node({"action": "rows", "doc": doc})]
    paths = ["materials.wax.phase_change.solid.thermal_conductivity", "materials.wax.phase_change.liquid",
             "materials.wax.phase_change.volumetric_latent_heat", "materials.wax.phase_change.liquidus_temperature",
             "materials.wax.source", "physics.pc.initial_temperature", "physics.pc.prescribed_temperature.top",
             "physics.pc.convection.left.heat_transfer_coefficient", "physics.pc.inward_heat_flux.right",
             "physics.pc.heat_source_density", "physics.pc.mass", "mesh.subdivision_count", "study.time", "physics.pc"]
    got = node({"action": "paths", "doc": doc, "paths": paths})
    assert got == ["phase.solid", "phase.liquid", "latent", "melting", "material", "initial", "side.top", "side.left",
                   "side.right", "source", "mass", "mesh", "times", "type"]
    assert set(got) <= set(rows)

