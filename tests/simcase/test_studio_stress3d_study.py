# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""TS5 (study, recorded only, no gate on the curvature): the engine's three-layer strip through Studio's 3D run.

Pre-registered with Studio's thermal stress (S1). The document of the engine's TS5
(``test_mechanics_thermoelastic3d_study.strip``), written as Studio writes it (the one physics entry at
``physics.heat``), runs through ``POST /api/model3d/run`` at the engine study's three sizes. Each row's
displacement equals the engine's own ``simcase.run`` of the same document bit for bit, so the route adds
no rounding; the fitted curvature, its error against ``refsol.bimetal.curvature`` and the slope are printed
("TS5 route ...") and recorded in docs/packages/simcase/studio_3d.md. Nothing is asserted about them.
"""

import copy
import json
import time

import numpy as np
import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from refsol.bimetal import curvature  # noqa: E402
from simcase import Document, run  # noqa: E402
from simcase.studio import app, model3d_api  # noqa: E402

import test_mechanics_thermoelastic3d_study as engine  # noqa: E402

WAIT = 600.0


def studio(data: dict) -> dict:
    data = copy.deepcopy(data)
    (entry,) = data["physics"].values()
    data["physics"] = {"heat": entry}
    return data


def test_ts5_the_three_layer_strip_through_the_route_is_the_engine_s_and_is_recorded():
    client = TestClient(app)
    try:
        reference = curvature(thickness=[t * 1e-3 for _n, t, _e, _a in engine.LAYERS],
                              youngs_modulus=[e for _n, _t, e, _a in engine.LAYERS],
                              linear_expansion_coefficient=[a for *_x, a in engine.LAYERS],
                              temperature_change=engine.DT).curvature
        rows = []
        for size in engine.SIZES:
            doc = studio(engine.strip(size))
            reply = client.post("/api/model3d/run", json={"doc": copy.deepcopy(doc)})
            assert reply.status_code == 200, reply.text
            run_id, t0 = reply.json()["run"], time.monotonic()
            while (status := client.get(f"/api/model3d/runs/{run_id}").json())["status"] == "running":
                assert time.monotonic() - t0 < WAIT, status
                time.sleep(0.05)
            assert status["status"] == "done", status["error"]
            routed = model3d_api.runs.get(run_id).result
            direct = run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
            assert np.array_equal(routed.displacement, direct.displacement)     # the route adds nothing
            kappa = engine.fitted_curvature(routed)
            rows.append({"element_size": size, "tetrahedra": int(routed.mesh.num_tets), "curvature": kappa,
                         "relative_error": abs(kappa - reference) / abs(reference)})
        h = np.array([float(r["element_size"].split()[0]) for r in rows])
        e = np.array([r["relative_error"] for r in rows])
        slope = float(np.polyfit(np.log(h), np.log(e), 1)[0]) if np.all(e > 0) else None
        print("TS5 route", json.dumps({"reference_curvature": reference, "rows": rows, "slope": slope}))
    finally:
        model3d_api.runs.shutdown()
        model3d_api.jobs.shutdown()
        model3d_api.jobs.kept.clear()
        model3d_api.runs.runs.clear()
