# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Face geometry (cad_document_v16.md section 10): with `--face-geometry` each face-table row of a plane,
cylinder, cone or sphere carries `geometry`, in part and assembly replies alike.

The plate of test_studio_cad_defeature.py has known planes (outward normals) and cylinders (its holes and
fillets); the shell fixture has two concentric spheres. Placed in an assembly, the plate's rows give the same
numbers as the part's, and the placed geometry is moved. Without the option nothing changes by a byte.

The tests need the CAD worker; without it they are skipped, not passed.
"""
import copy
import json
import subprocess
from pathlib import Path

import pytest
import cad_worker
from test_studio_cad_defeature import plate


@pytest.fixture(scope="module")
def worker():
    path = cad_worker.worker_path()
    if not path:
        pytest.skip("the CAD worker is not installed")
    return path


def ask(worker, doc, *options):
    return subprocess.run([worker, *options], input=json.dumps(doc).encode(), capture_output=True, timeout=600, check=True).stdout


def placed(doc, translation):
    part = {"id": "partdef1", "name": "Plate", "next_id": doc["next_id"], "files": [], "workplanes": doc["workplanes"],
            "commands": copy.deepcopy(doc["commands"])}
    return {"format": "openphysics-cad", "version": 16, "kind": "assembly", "name": "A", "unit": "mm", "next_id": 300,
            "parts": [part], "instances": [{"id": "inst90", "part": "partdef1", "placement": {"translation": translation}}],
            "constraints": [], "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": []}


def test_the_plates_planes_and_cylinders(worker):
    doc, _ = plate()
    rows = json.loads(ask(worker, doc, "--face-geometry"))["bodies"][0]["face_table"]
    for row in rows:
        g = row.get("geometry")
        if row["surface"] == "plane":
            assert sorted(g) == ["normal", "point_mm"]
            assert sum(c * c for c in g["normal"]) == pytest.approx(1, abs=1e-15)
        elif row["surface"] == "cylinder":
            assert sorted(g) == ["axis", "axis_point_mm", "radius_mm"]
        else:
            assert g is None
    flat = sorted((r["geometry"]["point_mm"][2], r["geometry"]["normal"][2]) for r in rows
                  if r["surface"] == "plane" and abs(r["geometry"]["normal"][2]) > 0.99)
    # the bottom faces down, the top and the blind hole's floor face up: outward
    assert [(z, n) for z, n in flat] == [(0.0, -1.0), (2.0, 1.0), (5.0, 1.0)]
    radii = sorted(round(r["geometry"]["radius_mm"], 9) for r in rows if r["surface"] == "cylinder")
    assert radii == [1.0, 1.0, 1.5, 2.0, 2.0, 3.0]


def test_spheres_have_centre_and_radius(worker):
    shell = json.loads((Path(__file__).parent / "cad_part_cases.json").read_text())["fixtures"]["shell"]
    rows = json.loads(ask(worker, shell, "--face-geometry"))["bodies"][0]["face_table"]
    assert sorted((r["geometry"]["center_mm"], r["geometry"]["radius_mm"]) for r in rows) == [([0.0, 0.0, 0.0], 5.0), ([0.0, 0.0, 0.0], 10.0)]


def test_part_and_assembly_rows_give_the_same_numbers(worker):
    doc, _ = plate()
    part_rows = json.loads(ask(worker, doc, "--face-geometry"))["bodies"][0]["face_table"]
    assembly = placed(doc, [100, 0, 0])
    rows = json.loads(ask(worker, assembly, "--face-geometry"))["bodies"][0]["face_table"]
    assert [r.get("geometry") for r in rows] == [r.get("geometry") for r in part_rows]
    for r in rows:
        if r["surface"] == "cylinder":
            g, p = r["geometry"], r["placed_geometry"]
            assert p["radius_mm"] == g["radius_mm"] and p["axis_point_mm"][0] == pytest.approx(g["axis_point_mm"][0] + 100)


@pytest.mark.parametrize("which", ["part", "assembly", "plc"])
def test_without_the_option_nothing_changes(worker, which):
    doc, _ = plate()
    target, options = {"part": (doc, []), "assembly": (placed(doc, [0, 0, 7]), []), "plc": (doc, ["--plc", "--h-mm=5.0"])}[which]
    plain = json.loads(ask(worker, target, *options))
    with_option = json.loads(ask(worker, target, *options, "--face-geometry"))
    for reply in (plain, with_option):
        for b in reply["bodies"]:
            for r in b["face_table"]:
                if which != "assembly":
                    r.pop("geometry", None)
                else:
                    for key in ("geometry", "placed_geometry"):
                        if key in r:
                            r[key] = {k: v for k, v in r[key].items() if k not in ("radius_mm", "half_angle_deg")}
    assert plain == with_option
    assert "geometry" not in json.dumps(plain) or which == "assembly"
