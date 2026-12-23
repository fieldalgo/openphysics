# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D run dispatches by document kind (batch R0).

Pre-registered checks (fixed before implementation; never loosened):

- R0-1b: in one process, for card 1 (``model3d-layer-stack-3d.json``) and card 2
  (``model3d-via-slab-3d.json``) as shipped:
  - the record of ``POST /api/model3d/run`` (dispatched through ``run_kinds``) equals the record built
    by calling ``simcase.build_thermal3d_mesh`` and ``simcase.solve_thermal3d`` directly and writing it
    with the run record writer (``Heat3DRuns._values`` and ``.record`` on a Run that carries the route's
    kept surface). The records are compared in canonical JSON, excluding only ``run``,
    ``values.run`` and ``surface.run`` (the random run id);
  - the route's kept mesh arrays equal ``mesh3d_to_arrays`` of the direct mesh byte for byte.
  Threshold: equal, 2/2. (R0-1a, the one-time comparison with main 2b101aa, is in the PR.)
- R0-2: a document whose one physics entry is of a kind not in ``RUN_KINDS`` is refused by
  ``/api/model3d/check`` (run part) and by ``POST /api/model3d/run`` with ``E-CONTRACT`` and the words
  "Studio's 3D run does not take <kind> documents yet; it takes acoustics.modes3d, acoustics.pressure3d,
  em.driven3d, em.eddy_current3d, em.induction_heating3d, em.magnetostatics3d, em.moving_conductor3d, flow.navier_stokes3d, flow.stokes3d, joule.steady3d, mechanics.contact3d,
  mechanics.elasticity3d, mechanics.explicit_dynamics3d, mechanics.finite_strain_plasticity3d, mechanics.homogenization3d, mechanics.hygrothermal3d, mechanics.hyperelasticity3d, mechanics.modes3d, mechanics.plasticity3d, mechanics.rotating_modes3d,
  mechanics.thermoelastic3d, mechanics.topology3d, moisture.transient3d, piezoelectric.harmonic3d, piezoelectric.modes3d, thermal.conjugate3d, thermal.homogenization3d, thermal.steady3d, thermal.transient3d, thermoelectric.steady3d, thermoelectric.transient3d."
  (T1 wired thermal.transient3d: the list gained it, and the case took thermal.transient2d; J1 added
  joule.steady3d; E1 and M1 added mechanics.elasticity3d and mechanics.modes3d; N1 added
  mechanics.contact3d, mechanics.hyperelasticity3d and mechanics.plasticity3d; W1 added acoustics.modes3d,
  acoustics.pressure3d, em.driven3d and em.induction_heating3d; X1 added mechanics.explicit_dynamics3d); nothing starts
  (``processes_started``, the mesh jobs and the runs are unchanged). Zero entries keep today's words.
- R0-3: the kind-to-solver table is one place in code, ``studio/run_kinds.py``: it lists
  thermal.steady3d with its record, mesher and solver, and ``heat3d_runs`` and ``mesh3d_jobs`` name
  neither ``solve_thermal3d`` nor ``build_thermal3d_mesh``.
- R0-4 (review of #490): ``heat3d_runs`` names no kind beside the table (no ``RECORD``, no
  ``PHYSICS``; the zero-entry words are built from ``RUN_KINDS`` and stay as R0-2 has them), and a
  physics entry whose ``type`` is not a string (5, 1.5, true, [1, "a"], {"a": 1}) is refused by
  ``/api/model3d/check`` and ``POST /api/model3d/run`` with ``E-CONTRACT`` in the words "Studio's 3D
  run takes a physics type written as a name in quotes; this entry's type is <the type as JSON>. It
  takes thermal.steady3d." (the JSON cut to 40 characters and "…"), never a Python repr.
"""
import copy
import json
import time
from pathlib import Path

import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import simcase  # noqa: E402
from simcase import Document, mesh3d_to_arrays  # noqa: E402
from simcase.studio import app, heat3d_runs, mesh3d_jobs, model3d_api, run_kinds  # noqa: E402

STATIC = Path(model3d_api.__file__).parent / "static"
CARDS = ("model3d-layer-stack-3d.json", "model3d-via-slab-3d.json")
WAIT = 300.0
NO_PHYSICS = ("Run takes an acoustics.modes3d, acoustics.pressure3d, em.driven3d, em.eddy_current3d, em.induction_heating3d, em.magnetostatics3d, em.moving_conductor3d, flow.navier_stokes3d, flow.stokes3d, joule.steady3d, mechanics.contact3d, mechanics.elasticity3d, mechanics.explicit_dynamics3d, mechanics.finite_strain_plasticity3d, mechanics.homogenization3d, mechanics.hygrothermal3d, mechanics.hyperelasticity3d, mechanics.modes3d, mechanics.plasticity3d, mechanics.prestressed_modes3d, mechanics.rotating_modes3d, mechanics.thermoelastic3d, mechanics.topology3d, moisture.transient3d, piezoelectric.harmonic3d, piezoelectric.modes3d, thermal.conjugate3d, thermal.homogenization3d, thermal.steady3d, thermal.transient3d, thermoelectric.steady3d or thermoelectric.transient3d document "
              "(one physics entry of type 'acoustics.modes3d', 'acoustics.pressure3d', 'em.driven3d', 'em.eddy_current3d', 'em.induction_heating3d', 'em.magnetostatics3d', 'em.moving_conductor3d', 'flow.navier_stokes3d', 'flow.stokes3d', 'joule.steady3d', 'mechanics.contact3d', 'mechanics.elasticity3d', 'mechanics.explicit_dynamics3d', 'mechanics.finite_strain_plasticity3d', 'mechanics.homogenization3d', 'mechanics.hygrothermal3d', 'mechanics.hyperelasticity3d', 'mechanics.modes3d', 'mechanics.plasticity3d', 'mechanics.prestressed_modes3d', 'mechanics.rotating_modes3d', 'mechanics.thermoelastic3d', 'mechanics.topology3d', 'moisture.transient3d', 'piezoelectric.harmonic3d', 'piezoelectric.modes3d', 'thermal.conjugate3d', 'thermal.homogenization3d', 'thermal.steady3d', "
              "'thermal.transient3d', 'thermoelectric.steady3d' or 'thermoelectric.transient3d')")


@pytest.fixture
def client():
    yield TestClient(app)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()


def card(name):
    return json.loads((STATIC / name).read_text(encoding="utf-8"))


def canonical(record):
    """The record in canonical JSON without the three run ids."""
    record = copy.deepcopy(record)
    for part in (record, record["values"], record["surface"]):
        part.pop("run")
    return json.dumps(record, sort_keys=True, separators=(",", ":"), ensure_ascii=True, allow_nan=False)


def run_through_route(client, doc):
    reply = client.post("/api/model3d/run", json={"doc": doc})
    assert reply.status_code == 200, reply.text
    run_id = reply.json()["run"]
    t0 = time.monotonic()
    while (status := client.get(f"/api/model3d/runs/{run_id}").json())["status"] == "running":
        assert time.monotonic() - t0 < WAIT, status
        time.sleep(0.05)
    assert status["status"] == "done", status
    return run_id


@pytest.mark.parametrize("name", CARDS)
def test_r0_1b_the_dispatched_route_equals_the_mesher_and_solver_called_directly(client, name):
    doc = card(name)
    route_id = run_through_route(client, copy.deepcopy(doc))
    route_record = client.get(f"/api/model3d/runs/{route_id}/record").json()
    runs = model3d_api.runs
    route_run = runs.get(route_id)
    kept = route_run.kept

    built = simcase.build_thermal3d_mesh(copy.deepcopy(doc), route_run.component)
    direct_arrays = mesh3d_to_arrays(built, doc, route_run.component)
    assert sorted(direct_arrays) == sorted(kept.mesh_arrays)
    for k, a in direct_arrays.items():
        b = kept.mesh_arrays[k]
        assert a.dtype == b.dtype and a.shape == b.shape and a.tobytes() == b.tobytes(), k

    result = simcase.solve_thermal3d(Document.from_dict(copy.deepcopy(doc)), built, verbose=False)
    direct = heat3d_runs.Run("h3d-000000000000", route_run.key, route_run.component, copy.deepcopy(doc),
                             route_run.expected, status="done", step="done", reused=route_run.reused,
                             route=route_run.route, kept=kept, unit=route_run.unit, pm_per_unit=route_run.pm_per_unit)
    direct.result = result
    direct.values = runs._values(direct, result, kept)
    with runs.lock:
        runs.runs[direct.id] = direct
    direct_record = runs.record(direct.id)
    got, want = canonical(route_record), canonical(direct_record)
    print(f"R0-1b {name}: route {len(got)} bytes, direct {len(want)} bytes, equal {got == want}")
    assert got == want
    assert route_record["result"] == "thermal-steady3d-run-v1"


@pytest.mark.parametrize("kind", ["thermal.transient2d", "thermal.steady2d"])
def test_r0_2_a_kind_that_is_not_wired_is_refused_and_nothing_starts(client, kind):
    doc = card(CARDS[0])
    doc["physics"] = {"heat": {"type": kind}}
    words = (f"Studio's 3D run does not take {kind} documents yet; it takes acoustics.modes3d, acoustics.pressure3d, "
             "em.driven3d, em.eddy_current3d, em.induction_heating3d, em.magnetostatics3d, em.moving_conductor3d, flow.navier_stokes3d, flow.stokes3d, joule.steady3d, mechanics.contact3d, mechanics.elasticity3d, "
             "mechanics.explicit_dynamics3d, mechanics.finite_strain_plasticity3d, mechanics.homogenization3d, mechanics.hygrothermal3d, mechanics.hyperelasticity3d, mechanics.modes3d, mechanics.plasticity3d, mechanics.prestressed_modes3d, mechanics.rotating_modes3d, mechanics.thermoelastic3d, mechanics.topology3d, moisture.transient3d, piezoelectric.harmonic3d, piezoelectric.modes3d, thermal.conjugate3d, thermal.homogenization3d, thermal.steady3d, thermal.transient3d, thermoelectric.steady3d, thermoelectric.transient3d.")
    jobs, runs = model3d_api.jobs, model3d_api.runs
    before = (jobs.processes_started, sorted(jobs.jobs), sorted(runs.runs))
    answer = client.post("/api/model3d/check", json={"doc": doc})
    assert answer.status_code == 200, answer.text
    assert answer.json()["run"] == {"ok": False, "refused": words, "code": "E-CONTRACT"}
    reply = client.post("/api/model3d/run", json={"doc": doc})
    print(f"R0-2 {kind}: {reply.status_code} {reply.json()}")
    assert reply.status_code == 400 and reply.json() == {"detail": words, "code": "E-CONTRACT"}
    assert (jobs.processes_started, sorted(jobs.jobs), sorted(runs.runs)) == before


def test_r0_2_zero_entries_are_worded_from_the_table(client):
    doc = card(CARDS[0])
    doc.pop("physics")
    assert client.post("/api/model3d/check", json={"doc": doc}).json()["run"] == {
        "ok": False, "refused": NO_PHYSICS, "code": None}
    assert client.post("/api/model3d/run", json={"doc": doc}).json() == {"detail": NO_PHYSICS}


def test_r0_3_the_kind_table_is_one_place():
    assert list(run_kinds.RUN_KINDS) == ["thermal.steady3d", "thermal.transient3d", "joule.steady3d",
                                        "mechanics.thermoelastic3d", "mechanics.elasticity3d",
                                        "mechanics.modes3d", "mechanics.contact3d", "mechanics.plasticity3d",
                                        "mechanics.hyperelasticity3d", "mechanics.finite_strain_plasticity3d",
                                        "em.driven3d", "em.induction_heating3d",
                                        "acoustics.pressure3d", "acoustics.modes3d", "em.magnetostatics3d",
                                        "em.eddy_current3d", "piezoelectric.modes3d",
                                        "piezoelectric.harmonic3d", "mechanics.topology3d",
                                        "thermal.conjugate3d",
                                        "flow.stokes3d", "flow.navier_stokes3d", "em.moving_conductor3d",
                                        "mechanics.explicit_dynamics3d",
                                        "moisture.transient3d", "mechanics.hygrothermal3d",
                                        "mechanics.prestressed_modes3d", "mechanics.homogenization3d", "thermal.homogenization3d", "thermoelectric.steady3d",
                                        "thermoelectric.transient3d", "mechanics.rotating_modes3d"]   # T1, J1, S1, E1, M1, N1, W1, M2, R12, C1; large-strain plasticity; 3D flow; moving conductors; X1
    row = run_kinds.RUN_KINDS["thermal.steady3d"]
    assert (row.physics, row.record) == ("thermal.steady3d", "thermal-steady3d-run-v1")
    assert row.mesher is simcase.build_thermal3d_mesh and row.solver is simcase.solve_thermal3d
    assert run_kinds.mesher_for({"geometry": {}}) is simcase.build_thermal3d_mesh       # a mesh-only document
    for module in (heat3d_runs, mesh3d_jobs):
        code = "\n".join(line for line in Path(module.__file__).read_text(encoding="utf-8").splitlines()
                         if not line.lstrip().startswith("#"))
        code = code.split('"""', 2)[2]                       # without the module docstring
        for name in ("solve_thermal3d", "build_thermal3d_mesh"):
            assert name not in code, (module.__name__, name)


def test_r0_4_heat3d_runs_names_no_kind_beside_the_table():
    assert not hasattr(heat3d_runs, "RECORD") and not hasattr(heat3d_runs, "PHYSICS")
    assert run_kinds.no_kind() == NO_PHYSICS                # W1: "an" before a kind that starts with a vowel


@pytest.mark.parametrize("kind, shown", [(5, "5"), (1.5, "1.5"), (True, "true"), ([1, "a"], '[1, "a"]'),
                                         ({"a": 1}, '{"a": 1}'), (["x" * 50], '["' + "x" * 38 + "…")])
def test_r0_4_a_type_that_is_not_a_string_is_refused_in_json_words(client, kind, shown):
    doc = card(CARDS[0])
    doc["physics"] = {"heat": {"type": kind}}
    words = (f"Studio's 3D run takes a physics type written as a name in quotes; this entry's type is {shown}. "
             "It takes acoustics.modes3d, acoustics.pressure3d, em.driven3d, em.eddy_current3d, em.induction_heating3d, "
             "em.magnetostatics3d, em.moving_conductor3d, flow.navier_stokes3d, flow.stokes3d, "
             "joule.steady3d, mechanics.contact3d, mechanics.elasticity3d, mechanics.explicit_dynamics3d, mechanics.finite_strain_plasticity3d, mechanics.homogenization3d, mechanics.hygrothermal3d, mechanics.hyperelasticity3d, mechanics.modes3d, mechanics.plasticity3d, mechanics.prestressed_modes3d, mechanics.rotating_modes3d, mechanics.thermoelastic3d, mechanics.topology3d, moisture.transient3d, piezoelectric.harmonic3d, piezoelectric.modes3d, "
             "thermal.conjugate3d, thermal.homogenization3d, thermal.steady3d, thermal.transient3d, thermoelectric.steady3d, thermoelectric.transient3d.")
    answer = client.post("/api/model3d/check", json={"doc": doc})
    print(f"R0-4 {kind!r}: {answer.json()['run']}")
    assert answer.json()["run"] == {"ok": False, "refused": words, "code": "E-CONTRACT"}
    reply = client.post("/api/model3d/run", json={"doc": doc})
    assert reply.status_code == 400 and reply.json() == {"detail": words, "code": "E-CONTRACT"}


def test_r0_5_the_kinds_are_worded_by_one_function_for_one_two_and_more_kinds():
    """Every refusal takes the table's kinds from run_kinds.kinds_words: one kind keeps today's words."""
    one, two, three = ["thermal.steady3d"], ["thermal.steady3d", "thermal.transient3d"], \
        ["joule.steady3d", "thermal.steady3d", "thermal.transient3d"]
    assert [run_kinds.kinds_words(n, "or") for n in (one, two, three)] == [
        "thermal.steady3d", "thermal.steady3d or thermal.transient3d",
        "joule.steady3d, thermal.steady3d or thermal.transient3d"]
    assert [run_kinds.kinds_words(n, "list") for n in (one, two, three)] == [
        "thermal.steady3d", "thermal.steady3d, thermal.transient3d",
        "joule.steady3d, thermal.steady3d, thermal.transient3d"]
    words = run_kinds.NO_KIND.format(article="a", kinds=run_kinds.kinds_words(one, "or"),
                                     types=run_kinds.kinds_words(["'thermal.steady3d'"], "or"))
    assert words == "Run takes a thermal.steady3d document (one physics entry of type 'thermal.steady3d')"
    assert run_kinds.no_kind() == NO_PHYSICS
