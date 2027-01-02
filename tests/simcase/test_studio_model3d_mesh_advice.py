# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""U1: an E-MESH-ESTIMATE refusal answers what Studio needs for a plain message.

The check's ``mesh`` refusal keeps the engine's words (``refused``, ``code``, ``path``) and adds
``tetrahedra`` (the estimate of this document), ``limit`` (its element_count_limit) and
``suggested_size``: the smallest mesh element size, on a grid of three significant digits in the
component's unit, that ``simcase.estimate_mesh3d`` accepts. The test takes every number from the
estimate at test time (nothing pinned): N is accepted, and the grid value just below N is refused.
"""
import copy
import json
import math

import pytest

import simcase

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

from simcase.studio import app  # noqa: E402

CARD = __import__("pathlib").Path(simcase.__file__).parent / "studio" / "static" / "model3d-layer-stack-3d.json"


@pytest.fixture(scope="module")
def client():
    return TestClient(app)


def card(size):
    doc = json.loads(CARD.read_text(encoding="utf-8"))
    doc["mesh"].pop("controls", None)  # card 1 without its via mesh control: its geometry at this file's sizes
    doc["mesh"]["element_size"] = size
    return doc


def accepted(doc):
    try:
        simcase.estimate_mesh3d(doc)
        return True
    except simcase.GeometryError as exc:
        assert exc.code == "E-MESH-ESTIMATE", exc
        return False


def test_an_estimate_refusal_answers_the_count_the_limit_and_the_smallest_size(client):
    doc = card("1 um")
    mesh = client.post("/api/model3d/check", json={"doc": doc}).json()["mesh"]
    assert mesh["ok"] is False and mesh["code"] == "E-MESH-ESTIMATE"
    raised = copy.deepcopy(doc)
    raised["mesh"]["element_count_limit"] = 10 ** 12
    assert mesh["tetrahedra"] == simcase.estimate_mesh3d(raised).tetrahedra
    assert mesh["limit"] == 600000
    n = mesh["suggested_size"]
    step = 10 ** (math.floor(math.log10(n)) - 2)
    assert n == float(f"{n:.3g}"), "three significant digits"
    assert accepted(card(f"{n} um")), "N is accepted by the same estimate"
    below = round(n - step, 12)
    assert not accepted(card(f"{below} um")), "the grid value below N is refused"


def test_other_mesh_refusals_are_unchanged(client):
    doc = card("40 um")
    answer = client.post("/api/model3d/check", json={"doc": doc}).json()
    assert answer["mesh"]["ok"] is True and "suggested_size" not in answer["mesh"]


def estimate(size):
    doc = card(size)
    doc["mesh"]["element_count_limit"] = 10 ** 12
    return simcase.estimate_mesh3d(doc)


def test_v3_the_refusal_also_answers_a_size_that_meshes_in_about_a_minute(client):
    """V3 (X4: 45 s): ``suggested_minute`` is the smallest grid size whose estimate (seconds, the engine's
    2 s plus 0.26 ms per estimated tetrahedron) is at most 45 s and within the limit, so it reads "under a minute"; at the grid
    value below it the estimate is over 45 s (or the limit). Both sizes come with their estimates. All numbers are the engine's at test
    time; the engine's own keys are unchanged."""
    mesh = client.post("/api/model3d/check", json={"doc": card("2 um")}).json()["mesh"]
    assert mesh["code"] == "E-MESH-ESTIMATE"
    assert set(mesh) == {"ok", "refused", "code", "path", "feature_index", "tetrahedra", "limit", "suggested_size",
                         "suggested_tetrahedra", "suggested_seconds", "suggested_minute", "minute_tetrahedra",
                         "minute_seconds"}
    n, m = mesh["suggested_size"], mesh["suggested_minute"]
    at_n, at_m = estimate(f"{n} um"), estimate(f"{m} um")
    assert (mesh["suggested_tetrahedra"], mesh["suggested_seconds"]) == (at_n.tetrahedra, at_n.seconds)
    assert (mesh["minute_tetrahedra"], mesh["minute_seconds"]) == (at_m.tetrahedra, at_m.seconds)
    assert at_m.seconds <= 45 and at_m.tetrahedra <= mesh["limit"] and m >= n
    assert m == float(f"{m:.3g}"), "three significant digits"
    below = round(m - 10 ** (math.floor(math.log10(m)) - 2), 12)
    under = estimate(f"{below} um")
    assert under.seconds > 45 or under.tetrahedra > mesh["limit"], "the grid value below is over 45 s"


def box(lx, ly, lz, size):
    comp = {"dimension": "3d", "length_unit": "mm",
            "domain": {"xmin": 0, "xmax": lx, "ymin": 0, "ymax": ly, "zmin": 0, "zmax": lz},
            "background": {"material": "Si"}, "features": []}
    return {"openphysics": "0.3", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": {"Si": {"thermal_conductivity": "130 W/(m K)"}}, "mesh": {"element_size": size}}


def raised(doc, size, unit):
    trial = copy.deepcopy(doc)
    trial["mesh"]["element_size"], trial["mesh"]["element_count_limit"] = f"{size} {unit}", 10 ** 12
    return simcase.estimate_mesh3d(trial)


@pytest.mark.parametrize(("doc", "unit", "minute"), [
    (box(2100, 70, 70, "0.5 mm"), "mm", 7.32),       # elongated: the search started too high and stopped short
    (box(2400, 80, 80, "0.5 mm"), "mm", 8.37),
    (card("2 um"), "um", 9.8),                       # card 1, a cube and a plate: unchanged
    (box(10, 10, 10, "0.05 mm"), "mm", 0.337),
    (box(100, 100, 2, "0.05 mm"), "mm", 0.914),
], ids=["2100x70x70", "2400x80x80", "card1", "cube", "plate"])
def test_the_minute_size_is_the_smallest_on_long_domains_too(client, doc, unit, minute):
    """X4: ``suggested_minute`` is the smallest grid size whose estimate is at most 45 s and within the
    limit, on elongated domains too. Their search used to start from seconds proportional to tetrahedra,
    which the 2 s fixed part makes too high for a small probe, and its 60-step walk down stopped short
    (2100 x 70 x 70 mm offered 8.63 mm, 131 grid steps above 7.32)."""
    mesh = client.post("/api/model3d/check", json={"doc": doc}).json()["mesh"]
    assert mesh["code"] == "E-MESH-ESTIMATE"
    m = mesh["suggested_minute"]
    assert m == minute
    at = raised(doc, m, unit)
    assert at.seconds <= 45 and at.tetrahedra <= mesh["limit"]
    below = raised(doc, round(m - 10 ** (math.floor(math.log10(m)) - 2), 12), unit)
    assert below.seconds > 45 or below.tetrahedra > mesh["limit"], "one grid step down is not accepted"


def thin_layer(size):
    """A 40 x 40 x 10 um block with a 0.33 um oxide layer and a via through it: the thin layer keeps the
    count high at every element size."""
    doc = card(size)
    doc["geometry"]["parameters"] = {}
    comp = doc["geometry"]["components"]["stack3d"]
    comp["domain"] = {"xmin": 0, "xmax": 40, "ymin": 0, "ymax": 40, "zmin": 0, "zmax": 10}
    comp["features"] = [
        {"name": "stack", "type": "layers", "z0": 0, "layers": [
            {"name": "sub", "thickness": 5, "material": "Si"}, {"name": "oxide", "thickness": 0.33, "material": "SiO2"},
            {"name": "top", "thickness": 4.67, "material": "Si (top)"}]},
        {"name": "via", "type": "box", "xmin": 15, "xmax": 25, "ymin": 15, "ymax": 25, "zmin": 5, "zmax": 5.33,
         "material": "Cu"}]
    return doc


def test_no_minute_size_is_offered_when_no_size_meshes_in_under_a_minute(client):
    """X4's edge: when no size within the limit is estimated at 45 s or less, ``suggested_minute`` and its
    estimate are None, while ``suggested_size`` is still answered. Every size up to the largest the search
    takes (a quarter of the domain diagonal) is estimated over 45 s here."""
    doc = thin_layer("0.3 um")
    mesh = client.post("/api/model3d/check", json={"doc": doc}).json()["mesh"]
    assert mesh["code"] == "E-MESH-ESTIMATE"
    assert (mesh["suggested_minute"], mesh["minute_tetrahedra"], mesh["minute_seconds"]) == (None, None, None)
    n = mesh["suggested_size"]
    assert n is not None and mesh["suggested_tetrahedra"] <= mesh["limit"]
    assert raised(doc, n, "um").seconds > 45
    largest = math.sqrt(40 ** 2 + 40 ** 2 + 10 ** 2) / 4
    assert raised(doc, largest, "um").seconds > 45, "no size the search takes meshes in under a minute"


def test_the_minute_size_is_the_limit_size_when_the_limit_binds_first(client):
    """X4's other edge: with a low ``element_count_limit`` every accepted size is estimated under 45 s,
    so the minute size is the limit size itself, with the same estimate; it is never a size the limit
    refuses. The search starts from the limit size there: started from the count the minute admits,
    far below it, its walk up would stop short."""
    doc = card("0.1 um")
    doc["mesh"]["element_count_limit"] = 30000
    mesh = client.post("/api/model3d/check", json={"doc": doc}).json()["mesh"]
    assert mesh["code"] == "E-MESH-ESTIMATE" and mesh["limit"] == 30000
    assert mesh["suggested_size"] is not None
    assert mesh["suggested_minute"] == mesh["suggested_size"]
    assert (mesh["minute_tetrahedra"], mesh["minute_seconds"]) == (mesh["suggested_tetrahedra"], mesh["suggested_seconds"])
    assert mesh["minute_tetrahedra"] <= 30000 and mesh["minute_seconds"] <= 45
    m = mesh["suggested_minute"]
    below = raised(doc, round(m - 10 ** (math.floor(math.log10(m)) - 2), 12), "um")
    assert below.tetrahedra > 30000, "one grid step down is refused by the limit"
