# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``simcase.mesh3d_route``: which route meshes a ``3d`` component, without meshing or estimating.

Studio must know the route even when the mesh estimate is refused; the rule lived in two private
functions (``thermal3d.is_extrude_route``, ``geometry_builders3d.has_curved`` / ``builder_shape``) and was
repeated in ``estimate_mesh3d`` and the kinds. ``mesh3d_route(document, component=None)`` is now the one
implementation: "extrude" for a lone ``layers`` feature, "builder" for cylinders and spheres in a meshloom
builder shape, "meshloom" otherwise (prisms, and general cylinders and spheres).

Checks (pre-registered 2026-11-29): it equals ``estimate_mesh3d(doc).route`` on the 35
G-RP2 documents, the 200 G1c seeds, Studio cards 1 and 2, E1 (extrude) and the builder shapes C1, C4, C5
and C11; it answers for documents whose estimate is refused; a document the parser refuses raises the
parser's GeometryError unchanged.
"""

import copy
import json
import sys
from pathlib import Path

import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's kernel is not built", allow_module_level=True)

sys.path.insert(0, str(Path(__file__).parent))
import simcase  # noqa: E402
import test_geometry_curved3d as T  # noqa: E402
import test_geometry_curved3d_digests as D  # noqa: E402
import test_geometry_curved3d_estimate as X  # noqa: E402
import test_geometry_engine3d as s1  # noqa: E402
import test_geometry_engine3d_curved as B  # noqa: E402
from simcase import GeometryError, estimate_mesh3d, mesh3d_route  # noqa: E402

STATIC = Path(simcase.__file__).parent / "studio" / "static"


def corpus() -> dict:
    out = {f"35/{k}": v for k, v in D.documents().items()}
    out.update({f"G1c/{s}": T.g1c_doc(s)[0] for s in range(200)})
    out["card 1"] = json.loads((STATIC / "model3d-layer-stack-3d.json").read_text(encoding="utf-8"))
    out["card 2"] = json.loads((STATIC / "model3d-via-slab-3d.json").read_text(encoding="utf-8"))
    out["E1"] = s1.e1()
    for name, make in (("C1", B.c1), ("C4", B.c4), ("C5", B.c5), ("C11", B.c11)):
        out[name] = make(0.2)[0]                 # (document, the builder's reference, tags, interfaces)
    return out


DOCUMENTS = corpus()           # built once, in under a second; every test takes its own copy of one document
NAMES = list(DOCUMENTS)


@pytest.mark.parametrize("name", NAMES)
def test_the_route_is_the_estimate_s(name):
    doc = copy.deepcopy(DOCUMENTS[name])
    try:
        expected = estimate_mesh3d(doc).route
    except GeometryError:                       # a refused estimate has no route; the route still answers
        assert mesh3d_route(doc) in ("meshloom", "builder", "extrude"), name
        return
    assert mesh3d_route(doc) == expected


def test_it_answers_where_the_estimate_is_refused():
    with pytest.raises(GeometryError):
        estimate_mesh3d(X.disk(0.001))
    assert mesh3d_route(X.disk(0.001)) == "meshloom"
    footprint = s1._with_plan(s1.doc([{"name": "stack", "type": "layers", "z0": 0,
                                        "layers": [{"name": "sub", "thickness": 1, "footprint": "plan"}]}]))
    assert mesh3d_route(footprint, "c") == "extrude"


def test_a_document_the_parser_refuses_raises_the_parser_s_error():
    bad = s1.doc([{"name": "blk", "type": "box", "xmin": 1, "xmax": 0, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 1,
                   "material": "m"}])
    with pytest.raises(GeometryError) as parsed:
        simcase.parse_geometry(bad)
    with pytest.raises(GeometryError) as routed:
        mesh3d_route(bad)
    assert (routed.value.code, routed.value.path, str(routed.value)) == \
        (parsed.value.code, parsed.value.path, str(parsed.value))
