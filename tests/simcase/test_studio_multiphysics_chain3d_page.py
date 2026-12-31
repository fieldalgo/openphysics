# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""What Studio's multiphysics page shows of a 3D chain run is what the engine stored.

The server's reply of a chain (``test_studio_multiphysics_chain3d.py``) goes through the page's own modules
(``workspace-multiphysics-chain3d.mjs``, ``workspace-multiphysics-session.mjs``) in Node, and what comes out is
compared with the arrays of ``simcase.run`` for the same document.

Checks fixed before the code:

- PG1: the surface drawn is the engine's node positions about the middle of their box, each boundary facing its
  axis; the values the picture is drawn from are the float32 of the engine's value at each surface node, or in the
  tetrahedron behind each surface triangle on its three corners; the colour range is the float64 range of the
  engine's values on the surface; the unit is the engine's.
- PG2: the numbers of the legend and of the extremes table are the engine's float64 numbers to seven digits; an
  extreme is placed at the node or the tetrahedron centre the engine's array has it, in the geometry's unit, and is
  said to be inside the body exactly when that place is on no outer face.
- PG3: the coupling page's numbers are the ones in the two summaries the engine wrote, with every digit.
- PG4: the deformed shape moves each surface node by the stored displacement times one scale.
- PG5: a session file holding the run reads back the same. A stored value changed is refused in words: an end of a
  map's range by the range, whatever the record's check value says, and a value between the ends by the check
  value. The file of the shipped bar is far below the session limit.

The picture itself (pixels) is checked in a browser by ``tools/studio_browser/multiphysics_chain3d_browser.mjs``,
which does not run in CI.
"""

import json
import os
import re
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

import simcase
from multiphysics_chain3d_fixtures import surface_of

ROOT = Path(__file__).resolve().parents[2]
DRIVER = Path(__file__).resolve().parent / "drivers" / "multiphysics_chain3d_driver.cjs"
STATIC = Path(simcase.__file__).resolve().parent / "studio" / "static"      # the page under test, also when installed
BAR = "multiphysics_joule_thermoelastic_bar3d"
MM = 1e-3


class Outer:
    """The outer surface of the engine's mesh: its nodes in rising order, the tetrahedron behind each outer face."""

    def __init__(self, nodes, owner, triangles):
        self.nodes, self.owner, self.triangles = nodes, owner, triangles


def driver(mode, payload):
    if not shutil.which("node"):
        pytest.skip("Node.js runs the page's modules")
    job = subprocess.run(["node", str(DRIVER), mode], input=json.dumps(payload), capture_output=True, text=True,
                         timeout=120, cwd=str(ROOT), env={**os.environ, "OPENPHYSICS_STUDIO_STATIC": str(STATIC)})
    assert job.returncode == 0, job.stderr[-2000:]
    return json.loads(job.stdout)


def cooled():
    """The shipped bar cooled on four sides: its hottest node is inside the body."""
    tree = simcase.examples.document(BAR)
    tree["physics"]["heat"]["convection"] = {
        side: {"heat_transfer_coefficient": "2000 W/(m^2 K)", "ambient_temperature": "300 K"}
        for side in ("bottom", "top", "z0", "z1")}
    return tree


@pytest.fixture(scope="module", params=["shipped", "cooled"])
def case(request):
    pytest.importorskip("fastapi")
    from simcase.studio import multiphysics_api as api
    tree = simcase.examples.document(BAR) if request.param == "shipped" else cooled()
    engine = simcase.run(simcase.Document.from_dict(json.loads(json.dumps(tree))), verbose=False)
    jobs = api.Jobs()
    reply = jobs.result(jobs.start(json.loads(json.dumps(tree)), [], lambda target, args: target(*args))["job"])
    first = next(iter(engine.results.values()))
    faces, owner = surface_of(first.mesh)                               # found here, not by Studio's code
    return {"name": request.param, "tree": tree, "engine": engine, "reply": reply, "surface": Outer(np.unique(faces), owner, faces),
            "mesh": first.mesh, "page": driver("page", {"reply": reply, "document": tree})}


def engine_fields(case, name):
    """Each map of a physics as the engine has it: (id, location, float64 values per node or tetrahedron)."""
    from simcase.studio import multiphysics_chain3d as chain3d
    res = case["engine"].results[name]
    arrays, summary = res.arrays(), res.summary()
    out = []
    for key in chain3d.TYPES[summary["physics_type"]]["fields"]:
        array = np.asarray(arrays[key], dtype=float)
        location = "node" if summary["field_locations"][key] == "nodes" else "element"
        if array.ndim == 1:
            out.append((key, location, array, summary["field_units"][key]))
        elif array.ndim == 2:
            for axis, label in enumerate(summary["field_components"][key]):
                out.append((f"{key}.{label}", location, array[:, axis], summary["field_units"][key]))
            out.append((f"{key}.magnitude", location, np.sqrt((array ** 2).sum(axis=1)), summary["field_units"][key]))
        else:
            labels = np.asarray(summary["field_components"][key]).reshape(3, 3)
            for row, column in ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)):
                out.append((f"{key}.{labels[row, column]}", location, array[:, row, column], summary["field_units"][key]))
    return out


def seven(text):
    """The first number of a text the page shows."""
    return float(re.match(r"\s*(-?[0-9.]+(?:e[-+]?[0-9]+)?)", text).group(1))


def test_pg1_the_picture_is_drawn_from_the_engines_values(case):
    surface, page = case["surface"], case["page"]
    assert page["counts"] == {"nodes": len(surface.nodes), "triangles": len(surface.triangles)}
    # the surface about the middle of its box, where the view looks: the engine's node positions less that middle
    stored = np.asarray(case["mesh"].nodes, dtype=float)[surface.nodes].astype(np.float32).astype(float)
    middle = (stored.min(axis=0) + stored.max(axis=0)) / 2
    assert page["origin_m"] == middle.tolist() and page["half_extent_m"] == ((stored.max(axis=0) - stored.min(axis=0)) / 2).tolist()
    assert np.array_equal(np.asarray(page["positions"], dtype=np.float32), (stored - middle).astype(np.float32).ravel())
    assert {f["names"][0]: f["axis"] for f in page["faces"]} == {"left": "x", "right": "x", "bottom": "y", "top": "y", "z0": "z", "z1": "z"}
    for name in case["engine"].results:
        fields = engine_fields(case, name)
        assert [f["id"] for f in page["physics"][name]["fields"]] == [f[0] for f in fields]
        for shown, (key, location, values, unit) in zip(page["physics"][name]["fields"], fields):
            assert shown["location"] == location and shown["unit"] == unit, key
            on_surface = values[surface.nodes] if location == "node" else values[surface.owner]
            want = on_surface.astype(np.float32) if location == "node" else np.repeat(on_surface.astype(np.float32), 3)
            got = np.asarray(shown["values"], dtype=np.float32)
            assert got.shape == want.shape and np.array_equal(got, want), (name, key)
            assert shown["vertices"] == len(want)
            assert shown["range"] == [float(on_surface.min()), float(on_surface.max())], (name, key)


def test_pg2_the_legend_and_the_extremes_are_the_engines_numbers_and_places(case):
    surface, mesh, page = case["surface"], case["mesh"], case["page"]
    nodes = np.asarray(mesh.nodes, dtype=float)
    centres = nodes[np.asarray(mesh.tets, dtype=np.int64)].mean(axis=1)
    outer = np.zeros(len(nodes), dtype=bool)
    outer[np.unique(np.asarray(mesh.outward_boundary_faces(), dtype=np.int64))] = True
    touches = np.zeros(mesh.num_tets, dtype=bool)
    touches[np.unique(surface.owner)] = True
    assert page["length"] == {"unit": "mm", "metres": MM}
    inside_rows = 0
    for name in case["engine"].results:
        for shown, (key, location, values, unit) in zip(page["physics"][name]["fields"], engine_fields(case, name)):
            on_surface = values[surface.nodes] if location == "node" else values[surface.owner]
            assert seven(shown["legend"]["low"]) == float(f"{on_surface.min():.7g}"), key
            assert seven(shown["legend"]["high"]) == float(f"{on_surface.max():.7g}"), key
            whole = on_surface.min() == values.min() and on_surface.max() == values.max()
            assert shown["legend"]["same"] is bool(whole), key
            assert ("whole body goes from" in shown["legend"]["note"]) is (not whole)
            for row, index in zip(shown["extremes"], (int(np.argmin(values)), int(np.argmax(values)))):
                assert seven(row["value"]) == float(f"{values[index]:.7g}"), (key, row)
                where = nodes[index] if location == "node" else centres[index]
                assert row["place"].startswith(f"{'node' if location == 'node' else 'tetrahedron'} {index} · "), (key, row)
                placed = [float(x) for x in re.search(r"\(([^)]*)\) mm$", row["place"]).group(1).split(", ")]
                assert placed == [float(f"{c / MM:.7g}") for c in where], (key, row)
                is_inside = not (outer[index] if location == "node" else touches[index])
                assert row["inside"] is bool(is_inside), (key, row)
                assert ("inside the body" in row["note"]) is bool(is_inside)
                inside_rows += bool(is_inside)
    if case["name"] == "cooled":                                       # the hottest node is inside: said on the heat page
        hot = page["physics"]["heat"]["fields"][0]["extremes"][1]
        assert hot["inside"] is True and page["physics"]["heat"]["html"]["inside"] >= 1 and inside_rows >= 1
    assert all(p["html"]["stage"] for p in page["physics"].values())
    assert [page["physics"][n]["first"] for n in ("dc", "heat", "structure")] == ["electric_potential", "temperature", "displacement.magnitude"]


def test_pg3_the_coupling_page_shows_the_two_summaries_numbers_with_every_digit(case):
    summaries = {name: res.summary() for name, res in case["engine"].results.items()}
    rows = {row["name"]: row for row in case["page"]["couplings"]}
    sent, received = summaries["dc"]["balance"]["joule_power"]["value"], summaries["heat"]["generated_heat_rate"]["value"]
    assert rows["joule_heat"]["sent"].endswith(" W · dc: balance.joule_power")
    assert float(rows["joule_heat"]["sent"].split(" W")[0]) == sent and float(rows["joule_heat"]["received"].split(" W")[0]) == received
    assert rows["joule_heat"]["received"].endswith(" W · heat: generated_heat_rate")
    assert rows["joule_heat"]["check"] == "Same mesh · largest difference 0 W/m³ · conservation residual 0" and rows["joule_heat"]["passed"] is True
    low, high = summaries["heat"]["minimum_temperature"]["value"], summaries["heat"]["maximum_temperature"]["value"]
    got = [float(x) for x in re.findall(r"([0-9.]+) K", rows["expansion"]["sent"])]
    assert got == [low, high]
    got = [float(x) for x in re.findall(r"([0-9.]+) K", rows["expansion"]["received"])]
    assert got == [summaries["structure"]["minimum_temperature"]["value"], summaries["structure"]["maximum_temperature"]["value"]]
    assert rows["expansion"]["received"].endswith(" · structure: minimum_temperature, maximum_temperature")
    shown = {name: {key for _, _, key in case["page"]["physics"][name]["summary"]} for name in summaries}
    assert shown["heat"] >= {"minimum_temperature", "maximum_temperature", "generated_heat_rate", "outward_reaction_heat_rate",
                             "heat_rate_imbalance", "relative_conservation_residual", "reaction_heat_rate_by_boundary.left",
                             "reaction_heat_rate_by_boundary.right"}
    assert shown["dc"] >= {"balance.joule_power", "balance.resistance", "balance.potential_difference", "balance.current_imbalance",
                           "balance.inward_current.left", "balance.inward_current.right"}
    assert shown["structure"] >= {"maximum_displacement", "maximum_von_mises_stress_by_region.alloy", "force_imbalance",
                                  "reaction_force_by_support.left", "reaction_force_by_support.right"}
    for name in summaries:                                              # every summary number shown is the summary's, to seven digits
        for label, text, key in case["page"]["physics"][name]["summary"]:
            value = summaries[name]
            for part in key.split("."):
                value = value[part]
            if "values" in value:
                continue
            assert seven(text) == float(f"{float(value['value']):.7g}"), (name, key)


def test_pg4_the_deformed_shape_is_the_stored_displacement_times_one_scale(case):
    surface, d = case["surface"], case["page"]["deformed"]
    u = np.asarray(case["engine"].results["structure"].arrays()["displacement"], dtype=float)
    largest = float(np.sqrt((u ** 2).sum(axis=1)).max())
    assert d["scale"] == pytest.approx(0.02 * d["diagonal"] / largest, rel=1e-12)
    assert d["diagonal"] == pytest.approx(float(np.linalg.norm([0.02, 0.01, 0.005])), rel=1e-6)
    on_surface = np.sqrt((u[surface.nodes].astype(np.float32).astype(float) ** 2).sum(axis=1)).max()
    assert d["largest"] == pytest.approx(d["scale"] * on_surface, rel=1e-5)


def test_pg5_a_session_file_keeps_the_run_and_refuses_a_changed_value(case):
    payload = {"reply": case["reply"], "document": case["tree"]}
    kept = driver("session", payload)
    assert kept["same"] is True and kept["maps"] == "kept" and kept["version"] == 8
    assert kept["bytes"] < 4 * 1024 * 1024 and 0 < kept["mapBytes"] < kept["bytes"]
    on_surface = np.asarray(case["engine"].results["heat"].arrays()["temperature"])[case["surface"].nodes]
    hottest, middle = int(np.argmax(on_surface)), int(np.argsort(on_surface)[len(on_surface) // 2])
    # the hottest stored value changed: the map no longer agrees with its range, whatever the check value says
    change = {"physics": "heat", "field": 0, "index": hottest, "value": 999.0}
    words = "Run 1's heat temperature range does not equal the smallest and largest of its stored values."
    assert driver("session", {**payload, "change": change})["refused"] == words
    assert driver("session", {**payload, "change": {**change, "digest": True}})["refused"] == words
    # a value between the two ends changed: the record's check value no longer matches
    change = {"physics": "heat", "field": 0, "index": middle, "value": float(on_surface[middle]) + 0.5}
    assert driver("session", {**payload, "change": change})["refused"] == "Run 1 changed after it was saved (its check value does not match)."
