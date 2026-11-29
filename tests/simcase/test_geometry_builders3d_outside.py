# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""A cylinder through the domain height whose disk lies wholly outside a domain side.

The builder route took it as ``via_in_slab`` (C4): the contract's stems refuse a cylinder that touches or
crosses a side, but not one wholly outside, so meshloom's builder raised ``ValueError: the via must lie inside
the slab``; Studio's check answered HTTP 500 for card 2 with its via moved to cx = 1.5. ``recognise`` now
gives such a cylinder the staged refusal every cylinder outside a builder shape gets (E-3D-COMBINATION at the
feature, its existing words), before the builder is called.

Gates: card 2 with the via beyond each of the four sides and beyond a corner, through Studio's check (HTTP
200, ok false, the refusal's code, path and words) and view (HTTP 200, ok false, the same words),
estimate_mesh3d, build_mesh3d and run: never a ValueError or a 500. ``recognise`` stages such a cylinder,
so it reaches the general route, where it has no part, as a box outside has none: the estimate, the mesh and
the run equal those of the same document without the feature, and of a box at the same place, exactly.
The check and the view refuse it with the staged words.
Nothing that builds today changes (the builder documents' and card 2's routes and mesh digests, compared
before and after the change; recorded in its commit).
"""

import copy
import json
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's kernel is not built", allow_module_level=True)

from fastapi.testclient import TestClient  # noqa: E402

import simcase  # noqa: E402
from simcase import Document, run  # noqa: E402
from simcase.geometry_engine3d import build_mesh3d  # noqa: E402
from simcase.studio import app  # noqa: E402

CARD2 = json.loads((Path(simcase.__file__).parent / "studio" / "static" / "model3d-via-slab-3d.json")
                   .read_text(encoding="utf-8"))
#: card 2's domain is [-1, 1]^2 x [0, 1] m and its via has r = 0.3 m: each centre puts the disk wholly outside
PLACES = {"beyond x1": (1.5, 0), "beyond x0": (-1.5, 0), "beyond y1": (0, 1.5), "beyond y0": (0, -1.5),
          "beyond a corner": (1.5, 1.5)}
PATH = "geometry.components.c.features[0]"
STEM = "cylinder 'via' is not taken yet in a 3d component"


def card2(cx, cy):
    d = copy.deepcopy(CARD2)
    d["geometry"]["components"]["c"]["features"][0].update(cx=cx, cy=cy)
    return d


@pytest.mark.parametrize("place", list(PLACES))
def test_studio_s_check_refuses_by_name(place):
    with TestClient(app) as client:
        reply = client.post("/api/model3d/check", json={"doc": card2(*PLACES[place]), "component": "c"})
    assert reply.status_code == 200, reply.text
    answer = reply.json()
    assert answer["ok"] is False and STEM in answer["refused"], answer
    assert (answer["code"], answer["path"]) == ("E-3D-COMBINATION", PATH), answer


def _features(feature):
    d = copy.deepcopy(CARD2)
    d["geometry"]["components"]["c"]["features"] = [] if feature is None else [feature]
    return d


def _box(cx, cy):
    """A box over the cylinder's square at the same place: a box wholly outside a domain side."""
    r = CARD2["geometry"]["components"]["c"]["features"][0]["r"]
    return {"name": "via", "type": "box", "xmin": cx - r, "xmax": cx + r, "ymin": cy - r, "ymax": cy + r,
            "zmin": 0, "zmax": 1, "material": "copper"}


def _answer(d, entry):
    """What an entry point gives, for an exact comparison: the estimate's route, count and diagnostics;
    the mesh's arrays, names, face tags and diagnostics; the run's temperature and heat flux."""
    if entry == "estimate":
        e = simcase.estimate_mesh3d(d)
        return e.route, e.tetrahedra, [(x.code, x.message) for x in e.diagnostics]
    if entry == "mesh":
        r = build_mesh3d(d)
        m = r.mesh
        return ([np.asarray(a) for a in (m.nodes, m.tets, m.regions)], list(m.region_names),
                {k: np.asarray(v) for k, v in m.tagged_faces.items()}, [(x.code, x.message) for x in r.diagnostics])
    out = run(Document.from_dict(d), verbose=False)
    return [np.asarray(out.temperature), np.asarray(out.heat_flux)], out.route


def _same(a, b):
    if isinstance(a, np.ndarray) or isinstance(b, np.ndarray):
        return isinstance(a, np.ndarray) and isinstance(b, np.ndarray) and a.shape == b.shape and np.array_equal(a, b)
    if isinstance(a, dict):
        return isinstance(b, dict) and a.keys() == b.keys() and all(_same(a[k], b[k]) for k in a)
    if isinstance(a, (list, tuple)):
        return isinstance(b, (list, tuple)) and len(a) == len(b) and all(_same(x, y) for x, y in zip(a, b))
    return a == b


@pytest.mark.parametrize("entry", ["estimate", "mesh", "run"])
@pytest.mark.parametrize("place", list(PLACES))
def test_the_general_route_meshes_the_slab_alone(place, entry):
    """On the general route a cylinder wholly outside the domain has no part, as a box outside has none:
    each entry point answers exactly as for the same document without the feature, and as for a box at
    the same place. Exact: the mesh is bit for bit the same, so the run assembles and solves the same
    system in this process, and its temperature and heat flux are equal as arrays."""
    cylinder = card2(*PLACES[place])
    alone = _answer(_features(None), entry)
    assert _same(_answer(cylinder, entry), alone)
    assert _same(_answer(_features(_box(*PLACES[place])), entry), alone)
    if entry == "estimate":
        route, _count, diagnostics = alone
        assert route == "meshloom" and [code for code, _ in diagnostics] == ["I-MESH-ESTIMATE"]
    if entry == "mesh":
        (_nodes, _tets, _regions), names, tags, diagnostics = alone
        assert names == ["background"] and sorted(tags) == ["x0", "x1", "y0", "y1", "z0", "z1"]
        assert [code for code, _ in diagnostics] == ["I-MESH-ESTIMATE"]   # no note for a feature with no part


@pytest.mark.parametrize("place", list(PLACES))
def test_studio_s_view_refuses_in_the_same_words(place):
    """The view drew such a document before; it now refuses it as it refuses every staged shape."""
    with TestClient(app) as client:
        reply = client.post("/api/model3d/display", json={"doc": card2(*PLACES[place]), "component": "c"})
    assert reply.status_code == 200, reply.text
    answer = reply.json()
    assert answer["ok"] is False and STEM in answer["refused"], answer
