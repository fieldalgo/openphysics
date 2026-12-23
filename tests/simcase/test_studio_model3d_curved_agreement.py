"""D1' of stage 5, slice 5-display: Studio's check, display, mesh estimate, mesh and run agree on general
cylinders and spheres (after-result decision 2026-11-29-openphysics-geometry-stage5-slice5-display-d1-after-
result; D1 as first registered is recorded failing by definition on the two documents without a mesh block).

Seven documents: the four W5 documents of slice 3 (two of test_studio_model3d_check.py with no mesh block,
two of test_studio_model3d_check_curved_w5.py) and G1c seeds 0, 8 and 16. Each must either be accepted
everywhere or refused everywhere with the same code and words: 7/7.
- Accepted: the check answers ok with display faces, the display answers ok, the estimate ok, the mesh job
  ends ready ("done"), and Run ends "done" for a thermal.steady3d document, or for any other document is
  refused before forming with Run's own words (it takes thermal.steady3d documents only).
- For a document without a mesh block the check's ``mesh`` part is the check's answer for meshing: it, the
  estimate and the mesh job refuse with the same code and words.
Studio's /mesh/estimate and /mesh replies carry no path, so path is compared at the engine refusal they
are built from (``simcase.estimate_mesh3d``, which both routes call): its code, path and words equal the
check's ``mesh`` part's.
Pull requests start the mesh job and Run on G1c seed 0 only; OPENPHYSICS_GEOMETRY3D_FULL=1 (geometry3d-full)
starts them on all seven.
"""

import os
import sys
import time
from pathlib import Path

import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's kernel is not built", allow_module_level=True)

sys.path.insert(0, str(Path(__file__).parent))
from fastapi.testclient import TestClient  # noqa: E402

from simcase.studio import app  # noqa: E402

FULL = os.environ.get("OPENPHYSICS_GEOMETRY3D_FULL") == "1"
RUN_NOT_THERMAL = ("Run takes an acoustics.modes3d, acoustics.pressure3d, em.driven3d, em.eddy_current3d, em.induction_heating3d, em.magnetostatics3d, em.moving_conductor3d, flow.navier_stokes3d, flow.stokes3d, joule.steady3d, mechanics.contact3d, mechanics.elasticity3d, mechanics.explicit_dynamics3d, mechanics.finite_strain_plasticity3d, mechanics.homogenization3d, mechanics.hygrothermal3d, mechanics.hyperelasticity3d, mechanics.modes3d, mechanics.plasticity3d, mechanics.prestressed_modes3d, mechanics.rotating_modes3d, mechanics.thermoelastic3d, mechanics.topology3d, moisture.transient3d, piezoelectric.harmonic3d, piezoelectric.modes3d, thermal.conjugate3d, "
                   "thermal.homogenization3d, thermal.steady3d, thermal.transient3d, thermoelectric.steady3d or thermoelectric.transient3d document (one physics entry of type 'acoustics.modes3d', "
                   "'acoustics.pressure3d', 'em.driven3d', 'em.eddy_current3d', 'em.induction_heating3d', 'em.magnetostatics3d', 'em.moving_conductor3d', 'flow.navier_stokes3d', 'flow.stokes3d', 'joule.steady3d', "   # W1: four more kinds
                   "'mechanics.contact3d', 'mechanics.elasticity3d', 'mechanics.explicit_dynamics3d', 'mechanics.finite_strain_plasticity3d', 'mechanics.homogenization3d', 'mechanics.hygrothermal3d', 'mechanics.hyperelasticity3d', 'mechanics.modes3d', 'mechanics.plasticity3d', 'mechanics.prestressed_modes3d', 'mechanics.rotating_modes3d', 'mechanics.thermoelastic3d', 'mechanics.topology3d', 'moisture.transient3d', 'piezoelectric.harmonic3d', 'piezoelectric.modes3d', 'thermal.conjugate3d', 'thermal.homogenization3d', 'thermal.steady3d', "
                   "'thermal.transient3d', 'thermoelectric.steady3d' or 'thermoelectric.transient3d')")


def documents():
    import test_geometry_curved3d as T
    import test_studio_model3d_check as C
    import test_studio_model3d_check_curved_w5 as W
    s3cyl = {"name": "pin", "type": "cylinder", "axis": "z", "cx": 5, "cy": 5, "r": 1, "zmin": 0, "zmax": 1,
             "material": "m"}
    s3ball = [C.box("b0", (0, 0, 0), (1, 1, 1)), C.box("b1", (1, 1, 1), (2, 2, 2)),
              {"name": "ball", "type": "sphere", "cx": 5, "cy": 5, "cz": 2, "r": 1, "material": "m"}]
    out = {"W5 cylinder (no mesh block)": C.doc3d([s3cyl]), "W5 sphere among boxes (no mesh block)": C.doc3d(s3ball),
           "W5 card 2 via to z 0.5": W.cylinder(zmax=0.5),
           "W5 card 2 sphere beside a box": W.features([W.BOX, W.sphere("ball", 0.3, 0.5, 0.2)], "slab")}
    for seed in (0, 8, 16):
        out[f"G1c seed {seed}"] = T.g1c_doc(seed)[0]
    return out


@pytest.fixture(scope="module")
def client():
    return TestClient(app)


def _poll(client, path):
    status = {}
    for _ in range(2400):
        status = client.get(path).json()
        if status.get("status") in ("done", "error", "cancelled"):
            return status
        time.sleep(0.25)
    return status


def _refusal(code, words):
    return ("refused", code, words)


DOCS = documents()


@pytest.mark.parametrize("name", list(DOCS))
def test_d1_prime_studio_s_answers_agree(client, name, record_property):
    doc = DOCS[name]
    check = client.post("/api/model3d/check", json={"doc": doc})
    assert check.status_code == 200, check.text[:300]
    check = check.json()
    display = client.post("/api/model3d/display", json={"doc": doc}).json()
    estimate = client.post("/api/model3d/mesh/estimate", json={"doc": doc}).json()
    record_property("check", str({k: check.get(k) for k in ("ok", "code", "refused")}))
    if not check["ok"]:                                  # refused while forming: everything refuses alike
        assert display == {"ok": False, "refused": check["refused"]}
        assert not estimate["ok"] and _refusal(estimate["code"], estimate["refused"]) == \
            _refusal(check["code"], check["refused"])
        return
    assert check["display"]["faces"] and display["ok"]
    m = check["mesh"]
    meshing = ("ok",) if m["ok"] else _refusal(m["code"], m["refused"])
    estimated = ("ok",) if estimate["ok"] else _refusal(estimate["code"], estimate["refused"])
    assert meshing == estimated, (meshing, estimated)
    if not m["ok"]:                                     # path, at the engine refusal both routes report
        import simcase
        with pytest.raises(simcase.GeometryError) as engine:
            simcase.estimate_mesh3d(doc)
        e = engine.value
        assert (e.code, e.path, str(e)) == (m["code"], m["path"], m["refused"])
    start = FULL or name == "G1c seed 0"
    if not start:
        return
    job = client.post("/api/model3d/mesh", json={"doc": doc})
    if estimate["ok"]:
        assert job.status_code == 200, job.text[:300]
        status = _poll(client, f"/api/model3d/jobs/{job.json()['job']}")
        assert status["status"] == "done", status
    else:
        assert job.status_code == 400 and _refusal(job.json().get("code"), job.json()["detail"]) == estimated
    run = client.post("/api/model3d/run", json={"doc": doc})
    thermal = any(p.get("type") == "thermal.steady3d" for p in (doc.get("physics") or {}).values())
    if thermal and estimate["ok"]:
        assert run.status_code == 200, run.text[:300]
        status = _poll(client, f"/api/model3d/runs/{run.json()['run']}")
        assert status["status"] == "done", status
    elif not thermal:
        assert run.status_code == 400 and run.json()["detail"] == RUN_NOT_THERMAL
    else:
        assert run.status_code == 400
