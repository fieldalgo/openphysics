# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A flat face that a STEP file writes as a surface of revolution is sampled and meshed in finite time.

Some writers give the plane end of a turned part as a straight line revolved about the axis. The kernel reads it as a
spline surface, and the sampler split every flat quad on it about a centre that stayed in the plane: each round made
more flat quads, and the replay for meshing ran past its limit. The ring (r 10 to 15 mm, 2 mm tall) is exported by the
worker and its two PLANE entities are rewritten; its volume is pi (15^2 - 10^2) 2 mm^3.
"""
import json
import math
import re
from pathlib import Path

import cad_worker
import pytest

pytest.importorskip("fastapi")
from simcase.studio import cad_replay

CASES = json.loads((Path(__file__).parent / "cad_analysis_cases.json").read_text(encoding="utf-8"))
VOLUME = math.pi * (15**2 - 10**2) * 2
H = 2.0


def revolved_ends(text):
    """``text`` with every PLANE (its axis along the ring's, y) written as a radial line turned about that axis"""
    entities = dict(re.findall(r"#(\d+)\s*=\s*([^;]*);", text))
    last = max(map(int, entities))
    lines = []

    def turned(match):
        nonlocal last
        placement = entities[match[2]]
        origin, axis = re.findall(r"#(\d+)", placement)[:2]
        y = float(re.search(r"\(([^()]+)\)\s*\)$", entities[origin])[1].split(",")[1])
        n = last
        last += 8
        lines.extend([
            f"#{n + 1}=CARTESIAN_POINT('',(0.,{y!r},0.));", f"#{n + 2}=DIRECTION('',(1.,0.,0.));",
            f"#{n + 3}=VECTOR('',#{n + 2},1.);", f"#{n + 4}=CARTESIAN_POINT('',(10.,{y!r},0.));",
            f"#{n + 5}=LINE('',#{n + 4},#{n + 3});", f"#{n + 6}=AXIS1_PLACEMENT('',#{n + 1},#{axis});"])
        return f"{match[1]}=SURFACE_OF_REVOLUTION('',#{n + 5},#{n + 6});"

    out, count = re.subn(r"(#\d+)\s*=\s*PLANE\s*\(\s*'[^']*'\s*,\s*#(\d+)\s*\)\s*;", turned, text)
    assert count == 2
    return out.replace("ENDSEC;\nEND-ISO", "\n".join(lines) + "\nENDSEC;\nEND-ISO")


@pytest.fixture
def ring(monkeypatch):
    if not cad_worker.worker_path():
        pytest.skip("Pinned CAD worker required")
    monkeypatch.setenv("OPENPHYSICS_CAD_CACHE", "")
    text = revolved_ends(cad_replay.step_export(CASES["fixtures"]["ring"])["text"])
    (solid,) = cad_replay.step_list("ring.step", text)["solids"]
    assert solid["closed"] is True and solid["measure"]["volume"] == pytest.approx(VOLUME, rel=1e-9)
    sha256, size = cad_replay.text_digest(text)
    return {"format": "openphysics-cad", "version": 7, "name": "ring", "unit": "mm", "next_id": 3,
            "files": [{"id": "file1", "name": "ring.step", "sha256": sha256, "bytes": size, "text": text}],
            "workplanes": [], "materials": [], "bodies": [], "interfaces": [], "conditions": [],
            "commands": [{"op": "import", "id": "import1", "file": "file1", "body": "body2", "item": solid["item"],
                          "occurrence": solid["occurrence"]}]}


def test_the_replay_for_meshing_ends_and_covers_the_flat_faces(ring):
    reply = cad_replay.replay(ring, for_mesh=True, h_mm=H)
    assert reply["ok"] is True, reply
    plc = reply["plc"]
    assert len(plc["vertices_mm"]) < 5000
    area = 0.0
    for facet in plc["facets"]:
        a, b, c = (plc["vertices_mm"][v] for v in facet[0][:3]) if len(facet[0]) == 3 else (None, None, None)
        if a is None or max(a[1], b[1], c[1]) - min(a[1], b[1], c[1]) > 1e-9:
            continue
        area += abs((b[0] - a[0]) * (c[2] - a[2]) - (b[2] - a[2]) * (c[0] - a[0])) / 2
    # both ends: the polygon through the samples of the two circles, inside the true ring by less than 2 %
    assert area == pytest.approx(2 * math.pi * (15**2 - 10**2), rel=0.02)
