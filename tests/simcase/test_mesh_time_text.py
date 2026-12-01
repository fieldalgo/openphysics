# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""One rule for writing an estimated 3D mesh time, in Python and in the pages.

``mesh3d_estimate.mesh_time_text`` follows the case table that the page's ``meshTimeText`` follows too
(``mesh_time_text_cases.json``, read by ``studio_mesh_time_cases.cjs``). The engine's and the builder
route's ``I-MESH-ESTIMATE`` ending and the extrude route's range are written with it.
"""
import copy
import json
from pathlib import Path

import pytest

from simcase import mesh3d_estimate as M

CASES = json.loads((Path(__file__).with_name("mesh_time_text_cases.json")).read_text(encoding="utf-8"))["cases"]


@pytest.mark.parametrize("case", CASES, ids=lambda c: repr(c["seconds"]))
def test_mesh_time_text_follows_the_shared_case_table(case):
    seconds = float(case["seconds"]) if isinstance(case["seconds"], str) else case["seconds"]
    assert M.mesh_time_text(seconds) == case["text"]


def test_the_table_reaches_both_sides_of_the_minute_and_the_refusals():
    texts = {c["text"] for c in CASES}
    assert {"about 60 s", "about 1 min", "about 2 min", "time not estimated"} <= texts


@pytest.mark.parametrize(("tetrahedra", "words"), [
    (7892, "about 5 s"), (25200, "about 9 s"), (134278, "about 37 s"),
    (223076, "about 60 s"),        # 59.9998 s
    (223077, "about 2 min"),       # 60.0000 s: "about 61 s" before
    (230769, "about 2 min"),       # 62.0 s: "about 62 s" before
    (597583, "about 3 min"),       # card 1 at 6.36 um, 157.37 s: "about 158 s" before
    (600000, "about 3 min"),       # the largest an accepted document shows, 158.0 s: "about 158 s" before
])
def test_the_estimate_ending_says_the_time_in_the_same_words(tetrahedra, words):
    text = M.mesh_seconds_text(tetrahedra)
    assert M.mesh_time_text(M.mesh_seconds(tetrahedra)) == words
    assert text == (f"{words} (estimated from the element count; a document whose count is under-estimated, "
                    "or a slower machine, can take longer)")


@pytest.mark.parametrize(("tetrahedra", "words"), [
    (1000, "roughly 1 s"),                 # "roughly 0.4-0.6 s" before
    (30000, "roughly 12 s to 18 s"),       # "roughly 12-18 s"
    (100000, "roughly 40 s to 60 s"),      # "roughly 40-60 s"
    (150000, "roughly 60 s to 2 min"),     # "roughly 60-90 s"
    (200000, "roughly 2 min"),             # "roughly 80-120 s"
    (500000, "roughly 4 min to 5 min"),    # "roughly 200-300 s"
])
def test_the_extrude_range_uses_the_same_rounding(tetrahedra, words):
    assert M.extrude_seconds_text(tetrahedra * M.EXTRUDE_SECONDS_PER_TETRAHEDRON) == words


def test_the_extrude_route_s_estimate_ends_in_that_range():
    pytest.importorskip("meshloom")
    import test_thermal_steady3d as k3
    found = M.estimate_mesh3d(copy.deepcopy(k3.e1(0.8)))
    (info,) = found.diagnostics
    assert found.route == "extrude"
    assert info.message.endswith(f"; meshing takes {M.extrude_seconds_text(found.seconds)} "
                                 "(rough: the extrude route was not measured)")
    assert "-" not in info.message.split("meshing takes")[1], info.message
