# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""A void feature in a two-region builder shape: a void via through the slab or a void sphere in the box.

``via_in_slab`` (C4) and ``sphere_in_box`` (C5) were recognised with a void via or sphere, which nothing
downstream handles: a lone void sphere raised ``KeyError: None`` (``prepare``'s volumes; Studio's check
answered HTTP 500), a full-height void via or card 2 with a void via raised ``KeyError: 'via_side'`` at mesh,
and the estimate counted the void's volume. ``recognise`` now stages a void feature in those two shapes, so
the general route (``geometry_curved3d``) meshes the hole, as it already did for a void cylinder that does
not span the domain.

Gates (registered 2026-11-29, before the fix):
- five documents (a lone void sphere, a lone void cylinder, a void sphere beside a filled one, a full-height
  void via, card 2 with its via void) agree through all five entries: Studio's check and view answer 200
  with ok; the estimate does not count the void (the regions it sums hold the domain less the void); the mesh
  builds with volume = domain - void within the sampled bound; thermal.steady3d runs; for card 2 also
  joule.steady3d with potentials on via.bottom and via.top (a worded refusal with code and path, if the
  contract refuses a potential on a hole's wall); and with potentials on via.side and x0 it runs;
- every builder-route document with materials keeps its route (C1, C4, C5, C11 at three sizes).
"""

import copy
import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's kernel is not built", allow_module_level=True)

sys.path.insert(0, str(Path(__file__).parent))
from fastapi.testclient import TestClient  # noqa: E402

import simcase  # noqa: E402
import test_geometry_engine3d_curved as B  # noqa: E402
from simcase import Document, DocumentError, run  # noqa: E402
from simcase.geometry_document import GeometryError  # noqa: E402
from simcase.geometry_engine3d import build_mesh3d  # noqa: E402
from simcase.studio import app, model3d_api  # noqa: E402
from shared_meshes import shared_meshes  # noqa: E402,F401  (every entry point meshes the same five documents)

CARD2 = Path(simcase.__file__).parent / "studio" / "static" / "model3d-via-slab-3d.json"
SPHERE = {"name": "f0", "type": "sphere", "cx": 3, "cy": 3, "cz": 2, "r": 0.5, "material": None}
CYLINDER = {"name": "f0", "type": "cylinder", "cx": 3, "cy": 3, "r": 0.5, "zmin": 1, "zmax": 3, "material": None}
FILLED = {"name": "f1", "type": "sphere", "cx": 7, "cy": 7, "cz": 2, "r": 0.5, "material": "cu"}
VIA = {"name": "f0", "type": "cylinder", "cx": 3, "cy": 3, "r": 0.5, "zmin": 0, "zmax": 5, "material": None}


def doc(features):
    return {"openphysics": "0.3",
            "materials": {"air": {"thermal_conductivity": "0.03 W/(m K)"},
                          "cu": {"thermal_conductivity": "400 W/(m K)"}},
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 5},
                "background": {"material": "air"}, "features": copy.deepcopy(features)}}},
            "physics": {"heat": {"type": "thermal.steady3d", "check_resolution": False,
                                 "prescribed_temperature": {"z0": "300 K", "z1": "301 K"}}},
            "mesh": {"element_size": "0.8 mm"}}


def card2_void():
    d = json.loads(CARD2.read_text(encoding="utf-8"))
    next(f for f in d["geometry"]["components"]["c"]["features"] if f["type"] == "cylinder")["material"] = None
    return d


DOCS = {"a lone void sphere": lambda: doc([SPHERE]), "a lone void cylinder": lambda: doc([CYLINDER]),
        "a void sphere beside a filled one": lambda: doc([SPHERE, FILLED]),
        "a full-height void via": lambda: doc([VIA]), "card 2 with a void via": card2_void}


def _void_volume(d):
    """The voids' exact volume and its lower bound as sampled (a cylinder's sampled hole holds its disk of
    radius r cos(pi/8), m >= 8; a sphere's polyhedron its inradius ball, at least 0.79 r at frequency 1)."""
    comp = d["geometry"]["components"]["c"]
    exact = low = 0.0
    scale = 1e-3 if comp["length_unit"] == "mm" else 1.0
    for f in comp["features"]:
        if f["material"] is not None:
            continue
        r = f["r"] * scale
        if f["type"] == "sphere":
            exact += 4 / 3 * math.pi * r ** 3
            low += 4 / 3 * math.pi * (0.79 * r) ** 3
        else:
            height = (f["zmax"] - f["zmin"]) * scale
            exact += math.pi * r ** 2 * height
            low += math.pi * (r * math.cos(math.pi / 8)) ** 2 * height
    dom = comp["domain"]
    box = ((dom["xmax"] - dom["xmin"]) * (dom["ymax"] - dom["ymin"]) * (dom["zmax"] - dom["zmin"])) * scale ** 3
    return box, exact, low


@pytest.fixture(scope="module")
def client():
    model3d_api.clear_display_cache()
    with TestClient(app) as c:
        yield c


@pytest.mark.parametrize("name", list(DOCS))
def test_the_route_and_the_estimate(name):
    d = DOCS[name]()
    assert simcase.mesh3d_route(d) == "meshloom"
    assert simcase.estimate_mesh3d(d).tetrahedra > 0
    # the estimate sums V / h^3 over the complex's meshed regions: they hold the domain less the void, exactly
    cx = build_mesh3d(d).complex
    box, exact, _ = _void_volume(d)
    assert abs(sum(cx.volume_m3(r) for r in cx.region_names()) - (box - exact)) <= 1e-12 * box


@pytest.mark.parametrize("name", list(DOCS))
def test_the_mesh_leaves_the_hole(name):
    d = DOCS[name]()
    result = build_mesh3d(d)
    nodes, tets = np.asarray(result.mesh.nodes), np.asarray(result.mesh.tets)
    a, b, c, e = (nodes[tets[:, i]] for i in range(4))
    meshed = float(np.abs(np.einsum("ij,ij->i", b - a, np.cross(c - a, e - a))).sum() / 6)
    box, exact, low = _void_volume(d)
    assert box - exact - 1e-12 * box <= meshed <= box - low + 1e-12 * box, (meshed, box, exact, low)


@pytest.mark.parametrize("endpoint", ["/api/model3d/check", "/api/model3d/display"])
@pytest.mark.parametrize("name", list(DOCS))
def test_studio_s_check_and_view_answer(client, name, endpoint):
    reply = client.post(endpoint, json={"doc": DOCS[name](), "component": "c"})
    assert reply.status_code == 200, reply.text
    assert reply.json()["ok"] is True, reply.json()


@pytest.mark.parametrize("name", list(DOCS))
def test_thermal_steady3d_runs(name):
    result = run(Document.from_dict(DOCS[name]()), verbose=False)
    t = np.asarray(result.temperature)
    assert np.all(np.isfinite(t)) and 300 - 1e-9 <= t.min() and t.max() <= 301 + 1e-9


def test_joule_with_potentials_on_the_hole_s_ends():
    d = card2_void()
    d["materials"]["slab"]["electrical_conductivity"] = "1 S/m"
    d["physics"] = {"joule": {"type": "joule.steady3d",
                              "prescribed_electric_potential": {"via.bottom": "1 V", "via.top": "0 V"},
                              "prescribed_temperature": {"z0": "300 K"}}}
    try:
        result = run(Document.from_dict(d), verbose=False)
    except (DocumentError, GeometryError) as err:
        assert getattr(err, "code", None) and getattr(err, "path", None), repr(err)
        return
    assert np.all(np.isfinite(np.asarray(result.electric_potential)))


@pytest.mark.parametrize("h", [0.4, 0.2, 0.1])
@pytest.mark.parametrize("make", [B.c1, B.c4, B.c5, B.c11])
def test_a_builder_shape_with_materials_keeps_its_route(make, h):
    assert simcase.mesh3d_route(make(h)[0]) == "builder"


def test_joule_with_a_potential_on_the_hole_s_wall():
    """The hole's wall (via.side) is selectable: with a second terminal on the domain side x0 the kind runs
    (added 2026-12-01); the potential lies between the terminals'."""
    d = card2_void()
    d["materials"]["slab"]["electrical_conductivity"] = "1 S/m"
    d["physics"] = {"joule": {"type": "joule.steady3d",
                              "prescribed_electric_potential": {"via.side": "1 V", "x0": "0 V"},
                              "prescribed_temperature": {"z0": "300 K"}}}
    result = run(Document.from_dict(d), verbose=False)
    v = np.asarray(result.electric_potential)
    assert np.all(np.isfinite(v)) and v.min() >= -1e-9 and v.max() <= 1 + 1e-9


@pytest.mark.parametrize("ends", [("via.bottom", "via.top"), ("via.side", "x0")], ids=["hole's ends", "hole's wall"])
def test_joule_transient3d_with_potentials_on_the_hole(ends):
    """The transient Joule kind on card 2 with a void via (added 2026-12-07): potentials on the hole's ends are
    refused by name (they select no face), and on its wall with a second terminal on x0 the kind runs."""
    d = card2_void()
    d["materials"]["slab"].update(electrical_conductivity="1 S/m", volumetric_heat_capacity="1e6 J/(m^3 K)")
    d["physics"] = {"joule": {"type": "joule.transient3d",
                              "prescribed_electric_potential": {ends[0]: "1 V", ends[1]: "0 V"},
                              "initial_temperature": "300 K", "iteration": {"temperature_tolerance": "1e-6 K"},
                              "prescribed_temperature": {"z0": "300 K"}}}
    d["study"] = {"type": "transient", "time": {"unit": "s", "values": [0, 1, 2]}}
    if ends[0] == "via.bottom":
        with pytest.raises(DocumentError) as err:
            run(Document.from_dict(d), verbose=False)
        assert (err.value.code, err.value.path) == (
            "E-SELECTION-UNKNOWN", "physics.joule.prescribed_electric_potential.via.bottom")
        return
    result = run(Document.from_dict(d), verbose=False)
    assert type(result).__name__ == "TransientJoule3DRunResult"
