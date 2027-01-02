# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D thermal stress run (S1): ``mechanics.thermoelastic3d`` documents through ``POST /api/model3d/run``.

Pre-registered checks (accepted 2026-11-29 before implementation; never loosened). Through the Studio
route these are route checks: TS1 is identity with the engine; TS2-TS4 re-run the engine's own cases
(tests/simcase/test_mechanics_thermoelastic3d.py) through the route.

- TS1 (PR): Studio's card 1 (``model3d-layer-stack-3d.json``) + Solid mechanics (``stress_card``)
  through the route against ``simcase.solve_thermoelastic3d`` on the route's kept mesh read back (the engine's TS1 equates that with the heat solve and
  ``solve_thermoelasticity_3d`` called directly): SHA-256 of u, sigma and the reactions identical; the
  route's record equals the record written from that direct result (run ids excluded).
- TS2 (PR): one material, uniform 350 K, stress free at 300 K, rollers on three faces (3-2-1), on the
  extrude, meshloom and builder routes: |u - alpha dT (x - x0)| <= 1e-10 relative and |sigma| <= 1e-6
  E alpha dT.
- TS3 (PR): the engine's powered bar at three sizes: at the finest size stress <= 15 %, displacement
  <= 5 %, end forces <= 3 %, each strictly decreasing. Why "decreasing" is not masked by a fixed
  parameter (stated before measuring): only mesh.element_size changes; the tetrahedron counts must grow
  at least 4x per halving and no run may reach mesh.element_count_limit; the references are
  mesh-independent (the exact cell means of the closed form, the closed form's own extremum, the end
  reaction sums); and the route's u, sigma and reactions equal the engine's for the same document bit
  for bit, so the route adds no rounding or clamping.
- TS4 (PR): the engine's four support sets that free a translation or a rotation are refused in
  Studio's words (the engine's sentence with the component named as the tree names it, "Supports leave
  Component 1 free to move or turn in N independent way(s); fix one face, or add rollers on three faces,
  normal to x, y and z."), with no solver call: by the check route once the component's mesh is kept (no process), and
  by the run route after the mesh step and before the solve; 4/4. A missing thermal expansion
  coefficient and a Poisson ratio outside (-1, 0.5) are refused in Studio's words by the check and the
  run route before anything starts.
- PX1 (PR): Mesh, then steady, transient, Joule and stress runs of one geometry (Studio's card 1): mesh
  children after the first 0.
Also: the record's surface keys are exactly the approved set (Q2); the record's values hold the stress
values and F3's heat keys only; field= answers for this kind; heat runs keep their words.
"""
import copy
import hashlib
from pathlib import Path
import json
import time

import numpy as np
import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import galerkin.thermal3d  # noqa: E402
import galerkin.thermoelasticity3d  # noqa: E402
from simcase import Document, mesh3d_from_arrays, run, solve_thermoelastic3d  # noqa: E402
from simcase.studio import app, heat3d_runs, model3d_api, stress3d_runs  # noqa: E402

import test_mechanics_thermoelastic3d as m3  # noqa: E402
import test_thermal_transient3d as t3  # noqa: E402

WAIT = 600.0
KIND = "mechanics.thermoelastic3d"
STEADY_SURFACE = {"component", "unit", "origin_m", "faces", "regions", "region_names", "counts", "positions",
                  "indices", "triangle_faces", "triangle_regions", "ok", "run", "temperature", "temperature_min",
                  "temperature_max"}
RECORD_SURFACE = STEADY_SURFACE | {"displacement", "von_mises_stress", "displacement_max", "von_mises_stress_min",
                                   "von_mises_stress_max"}
F3_VALUES = {"run", "component", "document_sha256", "heat_rate_by_selection", "heat_rate_rule", "total_source",
             "balance_residual", "relative_balance_residual", "temperature_min", "temperature_max", "mesh"}   # the steady record's
STRESS_VALUES = {"maximum_displacement", "maximum_von_mises_stress_by_region", "reaction_force_by_support"}
def rigid(k, motions):
    """The engine's free-support sentence for one body, its component named as the tree names it (B2)."""
    return (f"Supports leave Component 1 free to move or turn in {k} independent way{'' if k == 1 else 's'} ({motions}); "
            + (f"hold one face along {motions[-1]}, with a roller on a face normal to it." if k == 1 else
               "fix one face, or add rollers on three faces, normal to x, y and z."))
CARD = Path(heat3d_runs.__file__).parent / "static" / "model3d-layer-stack-3d.json"
#: E, nu, alpha of Studio's card 1 materials (the engine tests' values for silicon, oxide and copper)
ELASTIC = {"Si": ("130 GPa", 0.28, "2.6 ppm/K"), "Si (top)": ("130 GPa", 0.28, "2.6 ppm/K"),
           "SiO2": ("70 GPa", 0.17, "0.5 ppm/K"), "Cu": ("120 GPa", 0.34, "17 ppm/K")}


def stress_card(supports=None) -> dict:
    """Studio's card 1 ("Via in a layer stack (3D heat)", 40 um) with Solid mechanics as Studio writes it:
    the heat entry turned mechanics.thermoelastic3d at physics.heat, stress free at 300 K, z0 fixed."""
    data = json.loads(CARD.read_text(encoding="utf-8"))
    data["mesh"].pop("controls", None)  # card 1 without its via mesh control: its geometry at this file's sizes
    for name, (e, nu, alpha) in ELASTIC.items():
        data["materials"][name].update({"youngs_modulus": e, "poisson_ratio": nu, "linear_expansion_coefficient": alpha})
    data["physics"]["heat"].update({"type": KIND, "stress_free_temperature": "300 K",
                                    "supports": supports or {"z0": "fixed"}})
    return data


@pytest.fixture
def client():
    yield TestClient(app)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()


@pytest.fixture
def solver_calls(monkeypatch):
    """Counts the galerkin heat and elastic solves of the process (the run route solves on a thread)."""
    calls = []
    for module, name in ((galerkin.thermal3d, "solve_steady_heat_3d"),
                         (galerkin.thermoelasticity3d, "solve_thermoelasticity_3d")):
        real = getattr(module, name)

        def counted(*args, _real=real, _name=name, **kwargs):
            calls.append(_name)
            return _real(*args, **kwargs)
        monkeypatch.setattr(module, name, counted)
    return calls


def studio(data: dict) -> dict:
    """A document as Studio writes it: the one physics entry at ``physics.heat`` (B7)."""
    data = copy.deepcopy(data)
    (entry,) = data["physics"].values()
    data["physics"] = {"heat": entry}
    return data


def started(client, doc):
    reply = client.post("/api/model3d/run", json={"doc": doc})
    assert reply.status_code == 200, reply.text
    run_id = reply.json()["run"]
    t0 = time.monotonic()
    while (status := client.get(f"/api/model3d/runs/{run_id}").json())["status"] == "running":
        assert time.monotonic() - t0 < WAIT, status
        time.sleep(0.05)
    return run_id, status


def done(client, doc):
    run_id, status = started(client, doc)
    assert status["status"] == "done", status["error"]
    return run_id


def meshed(client, doc):
    job = client.post("/api/model3d/mesh", json={"doc": copy.deepcopy(doc)}).json()
    t0 = time.monotonic()
    while client.get(f"/api/model3d/jobs/{job['job']}").json()["status"] == "running":
        assert time.monotonic() - t0 < WAIT
        time.sleep(0.05)


def checked(client, doc):
    reply = client.post("/api/model3d/check", json={"doc": copy.deepcopy(doc)})
    assert reply.status_code == 200, reply.text
    return reply.json()["run"]


def held(run_id):
    return model3d_api.runs.get(run_id).result


def counts():
    return model3d_api.jobs.processes_started, sorted(model3d_api.jobs.jobs), sorted(model3d_api.runs.runs)


def sha(result) -> str:
    h = hashlib.sha256()
    for a in (result.displacement, result.stress, result.reaction_force):
        h.update(np.ascontiguousarray(np.asarray(a, dtype=np.float64)).tobytes())
    return h.hexdigest()


def canonical(record):
    record = copy.deepcopy(record)
    for part in (record, record["values"], record["surface"]):
        part.pop("run")
    return json.dumps(record, sort_keys=True, separators=(",", ":"), ensure_ascii=True, allow_nan=False)


# ----------------------------------------------------------------------------- TS1

@pytest.mark.parametrize("case", ["studio card 1", "3D view card"])
def test_ts1_card1_through_the_route_is_the_engine_bit_for_bit(client, case):
    # TS1 is Studio's card 1; the 3D view card (the engine tests' card1(), model3d-via-stack.json) is an extra case
    data = stress_card() if case == "studio card 1" else studio(m3.card1())
    route_id = done(client, copy.deepcopy(data))
    got = held(route_id)
    run_ = model3d_api.runs.get(route_id)
    mesh = mesh3d_from_arrays(run_.kept.mesh_arrays, copy.deepcopy(data), run_.component)
    direct = solve_thermoelastic3d(Document.from_dict(copy.deepcopy(data)), mesh, verbose=False)
    engine = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    print(f"TS1 {case} ({got.mesh.num_tets} tets): route {sha(got)}, direct {sha(direct)}, engine run {sha(engine)}")
    assert sha(got) == sha(direct) == sha(engine)

    record = client.get(f"/api/model3d/runs/{route_id}/record").json()
    runs = model3d_api.runs
    twin = heat3d_runs.Run("h3d-000000000000", run_.key, run_.component, copy.deepcopy(data), run_.expected,
                           status="done", step="done", reused=run_.reused, route=run_.route, kept=run_.kept,
                           unit=run_.unit, pm_per_unit=run_.pm_per_unit)
    twin.result = direct
    twin.values = runs._values(twin, direct, run_.kept)
    with runs.lock:
        runs.runs[twin.id] = twin
    want = json.loads(json.dumps(runs.record(twin.id)))
    print(f"TS1 record: equal {canonical(record) == canonical(want)}")
    assert canonical(record) == canonical(want)
    assert record["result"] == "mechanics-thermoelastic3d-run-v1"


def test_the_record_keeps_the_approved_values_and_surface_fields_only(client):
    data = studio(m3.card1())
    run_id = done(client, data)
    record = client.get(f"/api/model3d/runs/{run_id}/record").json()
    print("record keys", sorted(record), sorted(record["values"]), sorted(record["surface"]))
    assert set(record) == {"result", "run", "document", "document_sha256", "values", "mesh", "maps", "surface",
                           "warnings"}
    # card 1's mesh is coarse: at 40 um its highest temperature is 303.51 K, 29 % of the rise low against quadratic
    # elements at 0.5 um (304.96 K), which the heat source check sees
    assert [w["code"] for w in record["warnings"]] == ["W-SOURCE-RESOLUTION", "W-P1-LOCKING", "I-STRESS-UNBOUNDED"]
    assert set(record["values"]) == F3_VALUES | STRESS_VALUES
    assert set(record["surface"]) == RECORD_SURFACE
    n = record["surface"]["counts"]
    import base64
    u = np.frombuffer(base64.b64decode(record["surface"]["displacement"]), dtype="<f4")
    vm = np.frombuffer(base64.b64decode(record["surface"]["von_mises_stress"]), dtype="<f4")
    assert u.size == 3 * n["vertices"] and vm.size == n["triangles"]
    for key in ("displacement_max", "von_mises_stress_min", "von_mises_stress_max"):
        assert set(record["surface"][key]) == {"value", "unit"}
    values = record["values"]
    result = held(run_id)
    assert values["maximum_displacement"]["value"] == result.maximum_displacement
    assert values["maximum_displacement"]["node"] == result.maximum_displacement_node
    assert set(values["reaction_force_by_support"]) == {"z0", "x0", "y0"}          # the document's keys (Q1)
    for key, force in result.reaction_force_by_support().items():
        assert values["reaction_force_by_support"][key] == {"value": [float(v) for v in force], "unit": "N"}
    assert set(values["maximum_von_mises_stress_by_region"]) == set(result.mesh.region_names)
    for name, entry in values["maximum_von_mises_stress_by_region"].items():
        j = list(result.mesh.region_names).index(name)
        assert entry["value"] == float(np.asarray(result.von_mises_stress)[result.mesh.regions == j].max())
    unmapped = client.get(f"/api/model3d/runs/{run_id}/record?maps=not kept").json()
    assert "surface" not in unmapped and set(unmapped["counts"]) == {"surface_nodes", "surface_triangles"}


# ----------------------------------------------------------------------------- TS2

@pytest.mark.parametrize("route", ["extrude", "meshloom", "builder"])
def test_ts2_uniform_temperature_with_3_2_1_rollers_is_free_expansion_through_the_route(client, route):
    data = studio(m3._one_material(route))
    run_id = done(client, data)
    result = held(run_id)
    assert model3d_api.runs.get(run_id).route == route
    np.testing.assert_array_equal(result.temperature, 350.0)
    x = result.mesh.nodes
    reference = m3.ALPHA2 * m3.DT2 * (x - x.min(axis=0))
    error = np.abs(result.displacement - reference).max() / np.abs(reference).max()
    stress = np.abs(result.stress).max() / (m3.E2 * m3.ALPHA2 * m3.DT2)
    print("TS2", route, result.mesh.num_tets, error, stress)
    assert error <= 1e-10
    assert stress <= 1e-6


# ----------------------------------------------------------------------------- TS3

def test_ts3_the_powered_bar_through_the_route_converges_as_the_engine_does(client):
    extrema = np.roots([m3.CURV, -m3.SLOPE, m3.MEAN_RISE])
    peak_u = np.max(np.abs(m3._axial_displacement(extrema[(extrema > 0) & (extrema < m3.LENGTH)])))
    errors = {"stress": [], "displacement": [], "force": []}
    tets = []
    for size in m3.SIZES:
        data = studio(m3._bar(size))
        run_id = done(client, data)
        result = held(run_id)
        engine = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
        assert sha(result) == sha(engine)                       # the route adds no rounding or clamping
        mesh = result.mesh
        limit = Document.from_dict(copy.deepcopy(data)).si["mesh"].get("element_count_limit", 600_000)
        assert mesh.num_tets < float(limit)
        tets.append(int(mesh.num_tets))
        z = mesh.nodes[:, 2]
        cell_z = z[mesh.tets]
        mean_z2 = (cell_z.sum(axis=1) ** 2 + (cell_z ** 2).sum(axis=1)) / 20
        cell_rise = m3.SLOPE * cell_z.mean(axis=1) - m3.CURV * mean_z2
        strain = np.zeros_like(result.strain)
        strain[:, 2, 2] = m3.ALPHA3 * (cell_rise - m3.MEAN_RISE)
        stress = m3.E3 * (strain - m3.ALPHA3 * cell_rise[:, None, None] * np.eye(3))
        errors["stress"].append(np.abs(result.stress - stress).max() / abs(m3.AXIAL_STRESS))
        errors["displacement"].append(np.abs(result.displacement[:, 2] - m3._axial_displacement(z)).max() / peak_u)
        forces = model3d_api.runs.get(run_id).values["reaction_force_by_support"]
        f0, f1 = forces["z0"]["value"][2], forces["z1"]["value"][2]
        errors["force"].append(max(abs(f0 - m3.END_FORCE), abs(f1 + m3.END_FORCE)) / m3.END_FORCE)
    print("TS3", tets, {k: [float(f"{e:.4g}") for e in v] for k, v in errors.items()})
    assert tets[1] >= 4 * tets[0] and tets[2] >= 4 * tets[1]
    for key in ("stress", "displacement", "force"):
        assert errors[key][2] < errors[key][1] < errors[key][0], key
    assert errors["stress"][-1] <= 0.15
    assert errors["displacement"][-1] <= 0.05
    assert errors["force"][-1] <= 0.03


# ----------------------------------------------------------------------------- the engine's size bound

def test_the_engine_s_unknowns_bound_is_studio_s_card_1_at_10_um_runs_and_is_refused_over_the_bound(
        client, solver_calls, monkeypatch):
    """Studio has no stress limit of its own: the engine's bound on displacement unknowns (3 x nodes) is the
    one limit, refused after the mesh step and before any solve, in the engine's words (the count, the bound
    and what to change). Card 1 at 10 um (26,172 nodes, 78,516 unknowns) is under the factored bound and
    runs. At 8 um (48,272 nodes, 144,816 unknowns) it is above the factored bound and under the size bound,
    so the engine would solve it by iteration alone; with the size bound set one unknown below it, the run
    ends with the engine's refusal and no solve starts."""
    import simcase.mechanics3d as engine
    coarse = studio(stress_card())
    coarse["mesh"]["element_size"] = "10 um"
    run_id = done(client, coarse)
    assert 3 * held(run_id).mesh.num_nodes == 78_516 <= engine.MAXIMUM_FACTORED_UNKNOWNS
    assert engine.MAXIMUM_FACTORED_UNKNOWNS < 144_816 <= engine.MAXIMUM_UNKNOWNS
    monkeypatch.setattr(engine, "MAXIMUM_UNKNOWNS", 144_815)
    solver_calls.clear()
    fine = studio(stress_card())
    fine["mesh"]["element_size"] = "8 um"
    _run, status = started(client, fine)
    print(f"8 um: {status['status']} {status['error']}")
    assert status["status"] == "error" and status["error"]["code"] == "E-MESH-COUNT"
    assert status["error"]["message"].startswith(
        "mesh.element_size: 48,272 nodes × 3 = 144,816 displacement unknowns; the limit is 144,815. "
        "Use a larger mesh.element_size;")
    assert solver_calls == []


# ----------------------------------------------------------------------------- TS4

@pytest.mark.parametrize("case", list(m3.LOOSE))
def test_ts4_supports_that_free_a_motion_are_refused_in_studio_s_words_before_any_solve(client, case, solver_calls):
    data = studio(m3.card1(m3.LOOSE[case]))
    assert checked(client, data) == {"ok": True}                  # no kept mesh: the check route cannot tell (B1)
    meshed(client, data)
    before = counts()
    answer = checked(client, data)
    print(f"TS4 {case}: check {answer}")
    assert answer == {"ok": False, "refused": rigid(*m3.FREE[case]), "code": "E-CONTRACT", "path": "physics.heat.supports"}
    assert counts() == before                                      # no process, no job, no run
    run_id, status = started(client, data)
    print(f"TS4 {case}: run {status['status']} {status['error']}")
    assert status["status"] == "error" and status["error"]["message"] == rigid(*m3.FREE[case])
    assert status["error"]["code"] == "E-CONTRACT"
    assert model3d_api.jobs.processes_started == before[0]         # the kept mesh: no mesh child either
    assert solver_calls == []


def test_ts4_a_mesh_not_kept_is_refused_after_the_mesh_step_before_the_solve(client, solver_calls):
    data = studio(m3.card1(m3.LOOSE["two rollers (y free)"]))
    first = model3d_api.jobs.processes_started
    run_id, status = started(client, data)
    assert status["status"] == "error" and status["error"]["message"] == rigid(1, "translation along y")
    assert model3d_api.jobs.processes_started == first + 1          # the mesh child the check needs
    assert solver_calls == []


def _without(key):
    data = studio(m3.card1())
    del data["materials"]["copper"][key]
    return data


def _poisson(nu):
    data = studio(m3.card1())
    data["materials"]["silicon"]["poisson_ratio"] = nu
    return data


TS4_WORDS = {
    "alpha-missing": (lambda: _without("linear_expansion_coefficient"),
                      "Thermal expansion coefficient is missing for copper.",
                      "materials.copper.linear_expansion_coefficient", "E-PROPERTY-MISSING"),
    "E-missing": (lambda: _without("youngs_modulus"), "Young's modulus is missing for copper.",
                  "materials.copper.youngs_modulus", "E-PROPERTY-MISSING"),
    **{f"nu={nu}": (lambda nu=nu: _poisson(nu), "Poisson ratio must be between −1 and 0.5.",
                    "materials.silicon.poisson_ratio", "E-DOMAIN") for nu in (0.5, -1, 0.7, -1.5)},
}


@pytest.mark.parametrize("case", list(TS4_WORDS))
def test_ts4_material_refusals_are_in_studio_s_words_before_anything_starts(client, case, solver_calls):
    make, words, path, code = TS4_WORDS[case]
    data = make()
    before = counts()
    answer = checked(client, data)
    reply = client.post("/api/model3d/run", json={"doc": data})
    print(f"TS4 {case}: {answer} / {reply.status_code} {reply.json()}")
    assert answer == {"ok": False, "refused": words, "code": code, "path": path}
    assert reply.status_code == 400 and reply.json()["detail"] == words
    assert counts() == before and solver_calls == []


# ----------------------------------------------------------------------------- PX1

def _variants():
    """One geometry and mesh block (Studio's card 1 at 40 um) as steady heat, transient heat, Joule and stress."""
    stress = stress_card()
    base = {k: v for k, v in stress.items() if k not in ("physics", "materials", "study")}
    heat_materials = {m: {"thermal_conductivity": p["thermal_conductivity"]} for m, p in stress["materials"].items()}
    steady = {**copy.deepcopy(base), "materials": copy.deepcopy(heat_materials),
              "physics": {"heat": {"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K"},
                                   "heat_source_density": {"Si (top)": "1e12 W/m^3"}}}}
    transient = {**copy.deepcopy(base),
                 "materials": {m: {**p, "volumetric_heat_capacity": "1.6e6 J/(m^3 K)"} for m, p in heat_materials.items()},
                 "physics": {"heat": {"type": "thermal.transient3d", "initial_temperature": "300 K",
                                      "prescribed_temperature": {"z0": "300 K"},
                                      "heat_source_density": {"Si (top)": "1e12 W/m^3"}}},
                 "study": copy.deepcopy(t3.card()["study"])}
    joule = {**copy.deepcopy(base),
             "materials": {m: {**p, "electrical_conductivity": "1e6 S/m"} for m, p in heat_materials.items()},
             "physics": {"heat": {"type": "joule.steady3d", "prescribed_electric_potential": {"z0": "1 mV", "z1": "0 V"},
                                  "prescribed_temperature": {"z0": "300 K"}}}}
    return {"steady": steady, "transient": transient, "joule": joule, "stress": stress}


def test_px1_one_mesh_for_the_steady_transient_joule_and_stress_runs(client):
    docs = _variants()
    keys = {name: heat3d_runs.mesh3d_jobs.reuse_key(d) for name, d in docs.items()}
    assert len(set(keys.values())) == 1
    meshed(client, docs["steady"])
    first = model3d_api.jobs.processes_started
    ids = {name: done(client, copy.deepcopy(d)) for name, d in docs.items()}
    print(f"PX1: mesh children after the first: {model3d_api.jobs.processes_started - first}")
    assert model3d_api.jobs.processes_started - first == 0
    assert all(model3d_api.runs.get(i).reused for i in ids.values())


# ----------------------------------------------------------------------------- fields

def test_the_stress_fields_answer_on_the_surface_the_cut_and_the_probe(client):
    data = studio(m3.card1())
    run_id = done(client, data)
    result = held(run_id)
    import base64
    for name in stress3d_runs.FIELDS:
        if name == "temperature":
            continue
        answer = client.get(f"/api/model3d/runs/{run_id}/surface?field={name}").json()
        assert answer["field"] == name and answer["ok"] is True, answer
        values = np.frombuffer(base64.b64decode(answer["values"]), dtype="<f4")
        where = stress3d_runs.FIELDS[name][0]
        n = answer["counts"]["vertices" if where == "nodes" else "triangles"]
        assert values.size == n * (3 if name == "displacement" else 1)
        cut = client.post(f"/api/model3d/runs/{run_id}/cut", json={"axis": "z", "at": 2, "field": name}).json()
        assert cut["ok"] is True and cut["field"] == name
    probe = client.post(f"/api/model3d/runs/{run_id}/probe", json={"point": [5, 5, 2]}).json()
    assert probe["ok"] is True
    t = probe["tetrahedron"]
    assert probe["von_mises_stress"]["value"] == float(np.asarray(result.von_mises_stress)[t])
    s = np.asarray(result.stress)[t]
    assert probe["stress"]["value"] == {"xx": s[0, 0], "yy": s[1, 1], "zz": s[2, 2], "xy": s[0, 1], "yz": s[1, 2],
                                        "xz": s[0, 2]}
    corners = result.mesh.tets[t]
    u = np.asarray(probe["barycentric"]) @ np.asarray(result.displacement)[corners]
    assert probe["displacement"]["value"] == [float(v) for v in u]
    assert client.get(f"/api/model3d/runs/{run_id}/surface?field=electric_potential").json() == {
        "detail": stress3d_runs.UNKNOWN_FIELD}
    csv = client.get(f"/api/model3d/runs/{run_id}/export/surface.csv?field=displacement_x")
    assert csv.status_code == 200 and "x_m,y_m,z_m,displacement_x_m" in csv.text
    rows = [line for line in csv.text.splitlines() if not line.startswith("#")][1:]
    assert len(rows) == client.get(f"/api/model3d/runs/{run_id}/surface").json()["counts"]["vertices"]
    vector = client.get(f"/api/model3d/runs/{run_id}/export/surface.csv?field=displacement")
    assert vector.status_code == 400 and vector.json() == {
        "detail": "field: displacement is a vector; export displacement_x, displacement_y and displacement_z"}
    cut = client.get(f"/api/model3d/runs/{run_id}/export/cut.csv?field=von_mises_stress&axis=z&at=2")
    assert cut.status_code == 200 and "von_mises_stress_Pa" in cut.text


def test_a_heat_run_keeps_its_words_for_a_stress_field(client):
    from simcase.studio import joule3d_runs
    heat_id = done(client, _variants()["steady"])
    # unchanged words: an unknown field reads as before S1 (J1's list); a known Joule field is heat-only
    assert client.get(f"/api/model3d/runs/{heat_id}/surface?field=von_mises_stress").json() == {
        "detail": joule3d_runs.UNKNOWN_FIELD}
    assert client.get(f"/api/model3d/runs/{heat_id}/surface?field=electric_potential").json() == {
        "detail": "field: a heat run has temperature only"}
