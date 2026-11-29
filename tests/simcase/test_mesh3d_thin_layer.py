# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``I-THIN-LAYER``: a region with fewer than two elements through its thickness (info).

Card 1's oxide is 10 um thick; at the card's default 40 um, and at 20 um, the mesh has one
tetrahedron layer through it, and the Tmax rise is about 8 % low against an independent reference
(thermal_steady3d.md). The diagnostic names such regions. It changes no mesh.

Pre-registered (coordinator decision 2026-11-29). t is the smallest extent of the region's exact
axis-aligned bounding box. n is t over the median tetrahedron extent along that axis (meshloom
route), or the exact sub-layer count (extrude route). The diagnostic fires when n < 2, with code
I-THIN-LAYER at geometry.components.<name> and the words
"region '<r>' is <t> <unit> thick and the mesh has about <n> element(s) through it (fewer than 2);
results that vary across it are under-resolved. Give it a smaller element size (mesh.controls) to
add elements through it" (n at 2 significant figures on the meshloom route, an integer on the
extrude route).
- T1: card 1 at 40 and 20 um: exactly SiO2 and via, n in [0.9, 1.5]; not Si or Si (top).
- T2: card 1 at 10 um: none. FAILED as registered; now a regression pin (see its docstring).
- T6 (pre-registered after T2, before measuring): card 1 with SiO2 and via at 3.4 um: none.
- T3: E1 on the extrude route: the core at h 0.8 mm (n = 1); none at 0.4 mm; lower and upper never.
- T4: the meshes are bit-identical with the diagnostic bypassed.
- T5: simcase.run and Studio's mesh job report it for card 1 at 40 um.
"""
import copy
import hashlib
import json
import re
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import simcase  # noqa: E402
from simcase import Document, build_mesh3d, build_thermal3d_mesh, mesh3d_thin, run  # noqa: E402

STATIC = Path(simcase.__file__).parent / "studio" / "static"
CARD1 = STATIC / "model3d-layer-stack-3d.json"
WORDS = re.compile(r"region '(?P<region>[^']+)' is (?P<t>[0-9.e+-]+) (?P<unit>\S+) thick and the mesh has about "
                   r"(?P<n>[0-9.e+-]+) element\(s\) through it \(fewer than 2\); results that vary across it are "
                   r"under-resolved\. Give it a smaller element size \(mesh\.controls\) to add elements through it")

E1 = {"openphysics": "0.3", "name": "three-layer slab",
      "geometry": {"version": 1, "components": {"pkg": {
          "dimension": "3d", "length_unit": "mm",
          "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 2.5},
          "background": {"material": None},
          "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [
              {"name": "a", "thickness": 1, "material": "lower"},
              {"name": "b", "thickness": 0.5, "material": "core"},
              {"name": "c", "thickness": 1, "material": "upper"}]}]}}},
      "materials": {"lower": {"thermal_conductivity": "1 W/(m K)"},
                    "core": {"thermal_conductivity": "0.01 W/(m K)"},
                    "upper": {"thermal_conductivity": "1 W/(m K)"}},
      "physics": {"heat": {"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K", "z1": "301 K"}}},
      "mesh": {"element_size": "0.4 mm"}}


def card1(size):
    d = json.loads(CARD1.read_text(encoding="utf-8"))
    d["mesh"]["element_size"] = f"{size} um"
    return d


def e1(size_mm):
    d = copy.deepcopy(E1)
    d["mesh"]["element_size"] = f"{size_mm} mm"
    return d


def thin(diagnostics):
    out = {}
    for d in diagnostics:
        if d.code == mesh3d_thin.CODE:
            found = WORDS.fullmatch(d.message)
            assert found, d.message
            assert d.path.startswith("geometry.components."), d.path
            out[found["region"]] = found
    return out


@pytest.mark.parametrize("size", [40, 20])
def test_t1_card1_names_the_oxide_and_the_via(size):
    found = thin(build_mesh3d(card1(size)).diagnostics)
    print(f"card 1 at {size} um:", {r: (m["t"], m["n"]) for r, m in found.items()})
    assert sorted(found) == ["SiO2", "via"]
    for region, m in found.items():
        assert m["t"] == "10" and m["unit"] == "um", (region, m.group(0))
        assert 0.9 <= float(m["n"]) <= 1.5, (region, m["n"])


def test_t2_card1_at_10_um_names_the_oxide_and_the_via_too():
    """A regression pin of observed behaviour, not new evidence. T2 was registered as "card 1 at 10 um:
    none" and FAILED (2026-11-29): the 505 um level exists only around the via, and 98 % of the oxide's
    tetrahedra still span the whole 10 um, so n = 1 there as at 40 and 20 um. By the coordinator's
    decision of that day the definition and the threshold stay, and T2 pins this result; T6 is the
    pre-registered negative case."""
    found = thin(build_mesh3d(card1(10)).diagnostics)
    print("card 1 at 10 um:", {r: (m["t"], m["n"]) for r, m in found.items()})
    assert sorted(found) == ["SiO2", "via"]
    for region, m in found.items():
        assert 0.9 <= float(m["n"]) <= 1.5, (region, m["n"])


def test_t6_card1_with_the_oxide_and_via_at_3_4_um_names_nothing():
    """T6, pre-registered before measuring (coordinator 2026-11-29): card 1 with mesh.controls
    element_size 3.4 um on SiO2 and via (X2''s document): no I-THIN-LAYER for any region (n >= 2)."""
    d = card1(40)
    d["mesh"]["controls"] = [{"select": "SiO2", "element_size": "3.4 um"},
                             {"select": "via", "element_size": "3.4 um"}]
    found = thin(build_mesh3d(d).diagnostics)
    print("card 1, SiO2 and via at 3.4 um:", {r: (m["t"], m["n"]) for r, m in found.items()})
    assert found == {}


def _extrude_diagnostics(doc):
    result = run(Document.from_dict(doc), verbose=False)
    assert result.route == "extrude"
    return thin(result.doc.diagnostics)


def test_t3_extrude_route_counts_the_sub_layers():
    coarse = _extrude_diagnostics(e1(0.8))
    assert sorted(coarse) == ["core"]
    assert (coarse["core"]["t"], coarse["core"]["unit"], coarse["core"]["n"]) == ("0.5", "mm", "1")
    assert _extrude_diagnostics(e1(0.4)) == {}


def _digest(mesh):
    h = hashlib.sha256()
    for a in (mesh.nodes, mesh.tets, mesh.regions):
        h.update(np.ascontiguousarray(a).tobytes())
    return h.hexdigest()


@pytest.mark.parametrize("make", [lambda: card1(40), lambda: card1(20), lambda: card1(10),
                                  lambda: e1(0.8), lambda: e1(0.4)], ids=["card1-40", "card1-20", "card1-10",
                                                                          "e1-0.8", "e1-0.4"])
def test_t4_the_meshes_are_unchanged(make, monkeypatch):
    def mesh_of(built):
        return getattr(built, "mesh", built)
    with_it = _digest(mesh_of(build_thermal3d_mesh(make())))
    monkeypatch.setattr(mesh3d_thin, "meshloom_route", lambda *a, **k: [])
    monkeypatch.setattr(mesh3d_thin, "extrude_route", lambda *a, **k: [])
    assert _digest(mesh_of(build_thermal3d_mesh(make()))) == with_it


def test_t5_run_and_studio_report_it():
    d = card1(40)
    result = run(Document.from_dict(d), verbose=False)
    assert sorted(thin(result.doc.diagnostics)) == ["SiO2", "via"]

    pytest.importorskip("fastapi", reason="the studio extra is not installed")
    import time
    from fastapi.testclient import TestClient
    from simcase.studio import app, model3d_api
    client = TestClient(app)
    try:
        job = client.post("/api/model3d/mesh", json={"doc": d}).json()["job"]
        t0 = time.monotonic()
        while (status := client.get(f"/api/model3d/jobs/{job}").json())["status"] == "running":
            assert time.monotonic() - t0 < 120, status
            time.sleep(0.05)
        assert status["status"] == "done", status
        view = client.get(f"/api/model3d/jobs/{job}/result").json()
        notes = [m for m in view["diagnostics"] if WORDS.fullmatch(m)]
        assert sorted(WORDS.fullmatch(m)["region"] for m in notes) == ["SiO2", "via"], view["diagnostics"]
    finally:
        model3d_api.jobs.shutdown()
        model3d_api.jobs.kept.clear()
