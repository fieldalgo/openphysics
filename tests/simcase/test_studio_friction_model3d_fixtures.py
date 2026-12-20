# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The friction and model run record fixtures are the run route's records (F1), solved on stored meshes.

studio_session_fixtures/model3d-friction-run-record.json, model3d-mooney-rivlin-run-record.json and
model3d-ogden-run-record.json are the /record of the friction, Mooney-Rivlin and Ogden keys of
model3d-friction-model-documents.json on asymmetric loads (``make``; post hoc), solved on the
stored meshes beside them (``model3d-<name>-mesh.npz``: the mesh job's own files, made once on Linux; the 3D mesher
builds other tetrahedra on macOS arm64), which the test puts in the kept meshes through the job's reader so that Run
reuses them. Pre-registered rules (those of test_studio_structure3d_fixtures.py): exact apart from solve results; a
solve-derived float64 within 1e-9 of its scale; a solve-derived float32 array within 1e-6 of its largest entry.
A fixture is never regenerated silently.
"""
import copy
import json
from pathlib import Path

import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase.studio import app, model3d_api  # noqa: E402

import studio_nonlinear3d_fixtures as fx  # noqa: E402
import test_studio_nonlinear3d_fixtures as nf  # noqa: E402
import test_studio_structure3d_fixtures as rules  # noqa: E402

FIXTURES = Path(__file__).parent / "studio_session_fixtures"
DOCUMENTS = json.loads((FIXTURES / "model3d-friction-model-documents.json").read_text(encoding="utf-8"))
CASES = {"model3d-friction-run-record.json": ("friction", "h3d-00000000f001"),
         "model3d-mooney-rivlin-run-record.json": ("mooney_rivlin", "h3d-00000000f002"),
         "model3d-ogden-run-record.json": ("ogden", "h3d-00000000f003")}


def make(name):
    """The fixture's document: the keys of the document of the same name in model3d-friction-model-documents.json
    on the asymmetric loads of studio_nonlinear3d_fixtures (post hoc, 2026-12-20: the registered documents load a
    symmetric or homogeneous body, where the location of a maximum is a tie the BLAS kernel's rounding decides and
    some reactions are zero by symmetry; measured: Haswell gave tetrahedron 84 where SkylakeX gave 161)."""
    key = CASES[name][0]

    def build():
        if key == "friction":
            doc = fx.contact_card()
            entry = doc["physics"]["solid"]
            entry["friction_coefficient"] = DOCUMENTS[key]["physics"]["indent"]["friction_coefficient"]
            entry["load_factors"] = {"values": [0.25, 0.5, 0.75, 1]}
            return doc
        doc = fx.hyperelasticity_card()
        doc["physics"]["solid"]["model"] = copy.deepcopy(DOCUMENTS[key]["physics"]["stretch"]["model"])
        return doc
    return build


@pytest.fixture
def client():
    yield TestClient(app)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()


@pytest.mark.parametrize("name", list(CASES))
def test_the_fixture_is_the_route_s_record(client, name):
    fresh = nf.fresh_record(client, make(name), CASES[name][1], fx.mesh_path(name))
    kept = json.loads((FIXTURES / name).read_text(encoding="utf-8"))
    problems, worst = [], {"f64": 0.0, "f32": 0.0}
    rules._compare(fresh, kept, "", kept, problems, worst)
    print(f"{name}: exact apart from solve rounding {not problems}; largest solve difference "
          f"{worst['f64']:.3g} (float64, of its scale), {worst['f32']:.3g} (float32 arrays, of their largest entry)")
    assert problems == [], problems[:10]
