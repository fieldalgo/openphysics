# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's 3D run of a ``mechanics.explicit_dynamics3d`` document with J2 plasticity (``studio/explicit3d_runs.py``):
the shipped Taylor example's document, run to 20 us (the shipped example runs to 80 us).

- P1: every warning the kind raised is shown (W-EXPLICIT-PLASTIC-SHOCK among them), with its words and path;
- P2: the energy history holds the plastic work D_p as the kind's history.csv gives it, so the graphed energies keep
  the impact energy (K + W + E_c + D_p at the last output equals the kind's);
- P3: the values give the kind's plasticity block (the largest equivalent plastic strain with its place, the plastic
  work and its ratio, the pressure range) as the summary gives it.
"""

import copy
import time

import numpy as np
import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, run  # noqa: E402
from simcase.mechanics_explicit3d_examples import EXPLICIT_TAYLOR_BAR  # noqa: E402
from simcase.studio import app, model3d_api  # noqa: E402

WAIT = 300.0
#: about 6 s (a solve child and a direct run); slow, post hoc, to keep the default addition under 20 s: it runs in the
#: full suite
pytestmark = pytest.mark.slow


def taylor():
    tree = copy.deepcopy(EXPLICIT_TAYLOR_BAR)
    tree["study"]["time"]["values"] = [0, 10, 20]
    return tree


@pytest.fixture(scope="module")
def pair():
    client = TestClient(app)
    try:
        reply = client.post("/api/model3d/run", json={"doc": taylor()})
        assert reply.status_code == 200, reply.text
        run_id = reply.json()["run"]
        t0 = time.monotonic()
        while (status := client.get(f"/api/model3d/runs/{run_id}").json())["status"] == "running":
            assert time.monotonic() - t0 < WAIT, status
            time.sleep(0.05)
        assert status["status"] == "done", status.get("error")
        values = client.get(f"/api/model3d/runs/{run_id}/values").json()
        yield values, run(Document.from_dict(taylor()), verbose=False)
    finally:
        model3d_api.runs.shutdown()
        model3d_api.jobs.shutdown()
        model3d_api.jobs.kept.clear()
        model3d_api.runs.runs.clear()


def test_p1_every_warning_the_kind_raised_is_shown(pair):
    values, whole = pair
    raised = {(d.code, d.path, d.message) for d in whole.doc.diagnostics if d.code.startswith("W-")}
    shown = {(w["code"], w["path"], w["message"]) for w in values["warnings"]}
    assert ("W-EXPLICIT-PLASTIC-SHOCK", "physics.impact.initial_velocity.bar") in {(c, p) for c, p, _m in raised}
    assert shown == raised


def test_p2_the_energy_history_holds_the_plastic_work(pair):
    values, whole = pair
    series = values["history"]["series"]
    s = whole.solved
    assert series["plastic_dissipated_energy"]["unit"] == "J"
    assert series["plastic_dissipated_energy"]["values"] == [float(v) for v in s.plastic_dissipated_energy]
    graphed = sum(series[k]["values"][-1] for k in ("kinetic_energy", "strain_energy", "contact_energy",
                                                    "plastic_dissipated_energy"))
    kind = float(s.kinetic_energy[-1] + s.strain_energy[-1] + s.contact_energy[-1] + s.plastic_dissipated_energy[-1])
    print(f"P2: graphed energies at the end {graphed:.6g} J; without D_p {graphed - series['plastic_dissipated_energy']['values'][-1]:.6g} J")
    assert abs(graphed - kind) <= 1e-9 * kind and np.isclose(graphed, whole.energy_scale, rtol=0.02)


def test_p3_the_values_give_the_plasticity_block(pair):
    values, whole = pair
    assert values["plasticity"] == whole.summary()["plasticity"]
    assert values["model"] == "j2_plasticity"
