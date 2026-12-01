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
estimate_mesh3d, build_mesh3d and run: the staged refusal at geometry.components.c.features[0], never a
ValueError or a 500.
Nothing that builds today changes (the builder documents' and card 2's routes and mesh digests, compared
before and after the change; recorded in its commit).
"""

import copy
import json
from pathlib import Path

import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's kernel is not built", allow_module_level=True)

from fastapi.testclient import TestClient  # noqa: E402

import simcase  # noqa: E402
from simcase import Document, DocumentError, run  # noqa: E402
from simcase.geometry_document import GeometryError  # noqa: E402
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


def _refused(err):
    assert (getattr(err, "code", None), getattr(err, "path", None)) == ("E-3D-COMBINATION", PATH), repr(err)
    assert STEM in str(err), str(err)


@pytest.mark.parametrize("place", list(PLACES))
def test_studio_s_check_refuses_by_name(place):
    with TestClient(app) as client:
        reply = client.post("/api/model3d/check", json={"doc": card2(*PLACES[place]), "component": "c"})
    assert reply.status_code == 200, reply.text
    answer = reply.json()
    assert answer["ok"] is False and STEM in answer["refused"], answer
    assert (answer["code"], answer["path"]) == ("E-3D-COMBINATION", PATH), answer


@pytest.mark.parametrize("entry", ["estimate", "mesh", "run"])
@pytest.mark.parametrize("place", list(PLACES))
def test_the_library_refuses_by_name(place, entry):
    d = card2(*PLACES[place])
    call = {"estimate": lambda: simcase.estimate_mesh3d(d), "mesh": lambda: build_mesh3d(d),
            "run": lambda: run(Document.from_dict(d), verbose=False)}[entry]
    with pytest.raises((GeometryError, DocumentError)) as err:
        call()
    _refused(err.value)


@pytest.mark.parametrize("place", list(PLACES))
def test_studio_s_view_refuses_in_the_same_words(place):
    """The view drew such a document before; it now refuses it as it refuses every staged shape."""
    with TestClient(app) as client:
        reply = client.post("/api/model3d/display", json={"doc": card2(*PLACES[place]), "component": "c"})
    assert reply.status_code == 200, reply.text
    answer = reply.json()
    assert answer["ok"] is False and STEM in answer["refused"], answer
