# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The numbers of docs/guide/warnings.md: shipped examples, changed as the page says, with their errors and warnings."""
import json
import math
import re
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, run

ROOT = Path(__file__).resolve().parents[2]
PAGES = [ROOT / "docs/guide/warnings.md", ROOT / "docs/locales/ko/pages/guide/warnings.md"]


def _example(name):
    return json.loads((ROOT / f"examples/simcase/{name}.json").read_text(encoding="utf-8"))


def _run(data):
    result = run(Document.from_dict(data), verbose=False)
    return result, {d.code: d.message for d in result.doc.diagnostics if d.severity == "warning"}


def _numbers(page):
    """Every number of the page's tables, in order, whatever the language around them."""
    rows = [line for line in page.read_text(encoding="utf-8").splitlines() if line.startswith("|")]
    return [re.findall(r"[+−-]?\d+(?:\.\d+)?(?: (?:%|K|MPa|mm))?", row) for row in rows]


def test_both_languages_have_the_same_numbers_and_codes():
    english, korean = (page.read_text(encoding="utf-8") for page in PAGES)
    codes = [re.findall(r"`(W-[A-Z0-9*-]+)`", text) for text in (english, korean)]
    assert sorted(codes[0]) == sorted(codes[1])
    for a, b in zip(*(_numbers(page) for page in PAGES), strict=True):
        assert [x for x in a if x[0] in "+−"] == [x for x in b if x[0] in "+−"]


def test_a_locked_strip():
    data = _example("elastic_plate")
    entry = data["physics"]["plate"]
    entry["prescribed_displacement"] = {"left": {"x": "0 mm", "y": "0 mm"}}
    entry["traction"] = {"right": ["0 MPa", "1 MPa"]}
    found = {}
    for cells in ((10, 2), (20, 4), (40, 8), (320, 64)):
        data["mesh"]["subdivision_count"] = list(cells)
        result, warnings = _run(data)
        found[cells] = result.summary()["balance"]["maximum_displacement"]["value"], warnings.get("W-P1-LOCKING")
    off = {cells: value / found[320, 64][0] - 1 for cells, (value, _) in found.items()}
    assert off[10, 2] == pytest.approx(-0.46, abs=0.01) and "about 46 %" in found[10, 2][1]
    assert off[20, 4] == pytest.approx(-0.18, abs=0.01) and "about 18 %" in found[20, 4][1]
    assert off[40, 8] == pytest.approx(-0.05, abs=0.01) and found[40, 8][1] is None


def test_a_crack_on_a_coarse_grid():
    data = _example("elastic_plate")
    data["geometry"]["domain"] = {"xmin": 0, "xmax": 100, "ymin": 0, "ymax": 100}
    entry = data["physics"]["plate"]
    entry["prescribed_displacement"] = {"bottom": {"y": "0 mm"}, "right": {"x": "0 mm"}}
    entry["traction"] = {"top": ["0 MPa", "1 MPa"]}
    found = {}
    for n in (8, 16, 32, 128):
        data["mesh"]["subdivision_count"] = [n, n]
        entry["edge_crack"] = {"side": "left", "mouth_position": ["0 mm", "50 mm"], "length": "25 mm",
                               "integration_annulus_radii": {"unit": "mm", "values": [[150 / n, 22 if n > 8 else 24]]}}
        result, warnings = _run(data)
        value = result.summary()["crack_tip"]["opening_stress_intensity_factor"]
        found[n] = float(np.ravel(value["values"] if isinstance(value, dict) else value)[0]), warnings.get("W-CRACK-GRID")
    for n, off, said in ((8, -0.11, "about 15 %"), (16, -0.058, "about 8.3 %"), (32, -0.026, None)):
        assert found[n][0] / found[128][0] - 1 == pytest.approx(off, abs=0.005)
        assert found[n][1] is None if said is None else said in found[n][1]


def test_long_time_steps():
    data = _example("transient_thermal_boundary")

    def temperatures(steps):
        data["study"]["time"]["values"] = [80.0 * i / steps for i in range(steps + 1)]
        result, warnings = _run(data)
        return np.asarray(result.solution.temperature), "W-TIME-STEP" in warnings
    fine, _ = temperatures(1024)
    for steps, largest, at_end, warned in ((1, 2.8, 2.8, True), (2, 2.4, 1.3, True), (4, 2.0, 0.6, True), (8, 1.5, 0.3, True),
                                           (16, 1.1, 0.1, False)):
        got, told = temperatures(steps)
        off = np.abs(got - fine[::1024 // steps]).max(axis=1)
        assert (round(float(off.max()), 1), round(float(off[-1]), 1), told) == (largest, at_end, warned)


def test_a_contact_that_slides_away():
    data = _example("sliding_cylinder_on_block")
    path = data["physics"]["slide"]["load_path"]["translation"]
    path["top"] = path["top"][::6][:3] + path["top"][-1:]                  # fewer steps to the same end, to be quick
    place = {}
    for sliding in ("large", "small"):
        data["physics"]["slide"]["sliding"] = sliding
        result, warnings = _run(data)
        f = result.fields
        x, pressure = f["node_coordinates"][f["contact_node_ids"], 0], f["contact_pressure"][-1]
        place[sliding] = 1e3 * float(x @ pressure / pressure.sum()), float(pressure.max())
        assert ("W-CONTACT-LARGE-SLIDING" in warnings) == (sliding == "small")
    assert place["large"][0] == pytest.approx(1.95, abs=0.05) and place["small"][0] == pytest.approx(-0.05, abs=0.05)
    assert place["small"][1] == pytest.approx(place["large"][1], rel=0.01)


def test_a_contact_with_few_elements():
    data = _example("contact_cylinder_on_block")
    found = {}
    for size in ("1 mm", "0.5 mm", "0.25 mm", "0.08 mm"):
        data["mesh"]["element_size"] = size
        result, warnings = _run(data)
        found[size] = float(result.fields["contact_force_per_depth"][:, 1].sum()), set(warnings)
    for size, off, code in (("1 mm", 0.084, "W-CONTACT-COARSE"), ("0.5 mm", 0.020, "W-CONTACT-COARSE"),
                            ("0.25 mm", 0.006, "W-CONTACT-PRESSURE")):
        assert found[size][0] / found["0.08 mm"][0] - 1 == pytest.approx(off, abs=0.005) and code in found[size][1]
    hertz = 2 / math.pi * 1e9 / (1 - 0.3**2) * math.sqrt(0.02 / 50)
    assert hertz == pytest.approx(14.0e6, rel=0.005)
