# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D runs of the magnetic and piezoelectric dynamic kinds (M2): ``em.magnetostatics3d``,
``em.eddy_current3d``, ``piezoelectric.modes3d`` and ``piezoelectric.harmonic3d`` through ``POST /api/model3d/run``.

Pre-registered checks (fixed before implementation, 2026-12-20; never loosened). rel(a, b) = max|a - b| /
max(max|b|, S), S the reference array's largest absolute entry. Every numeric check is run with
OPENBLAS_NUM_THREADS=1 under OPENBLAS_CORETYPE=Haswell and SkylakeX.

- Documents (a)-(d): studio_session_fixtures/model3d-magnetic-piezo-documents.json (the screen's setters write them:
  studio_model3d_magnetic_piezo.cjs, I1).
- I2: the SHA-256 of every array of ``result.arrays()`` is the same for the route, ``simcase.solve_<kind>`` on the
  route's kept mesh read back, and ``simcase.run``. I3: the CLI's ``fields.npz`` has the route's SHA-256. I4: the
  record equals the record written from the direct result; its values equal the summary. D1: two route runs give the
  same SHA-256 and the same record.
- A1-A6: the engine tests' closed forms and thresholds, through the route. S1, S2: menus and derived fields. R1: the
  engine's refusals through the route. P1, P2: the time and record budgets.
"""
import base64
import copy
import hashlib
import json
import math
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import simcase  # noqa: E402
from simcase import Document, mesh3d_from_arrays, run  # noqa: E402
from simcase.studio import app, heat3d_runs, model3d_api, run_kinds  # noqa: E402

import test_em_magnetic3d as em  # noqa: E402
import test_piezoelectric_harmonic3d as ph  # noqa: E402
import test_piezoelectric_modes3d as pm  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
DOCUMENTS = json.loads((Path(__file__).parent / "studio_session_fixtures" / "model3d-magnetic-piezo-documents.json")
                       .read_text(encoding="utf-8"))
WAIT = 600.0
SOLVERS = {"em.magnetostatics3d": simcase.solve_magnetic3d, "em.eddy_current3d": simcase.solve_magnetic3d,
           "piezoelectric.modes3d": simcase.solve_piezoelectric_modes3d,
           "piezoelectric.harmonic3d": simcase.solve_piezoelectric_harmonic3d}
RECORDS = {"magnetostatics": "em-magnetostatics3d-run-v1", "eddy": "em-eddy-current3d-run-v1",
           "piezo_modes": "piezoelectric-modes3d-run-v1", "piezo_harmonic": "piezoelectric-harmonic3d-run-v1"}


@pytest.fixture
def client():
    yield TestClient(app)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()


def document(name):
    return copy.deepcopy(DOCUMENTS[name])


def finish(client, run_id):
    t0 = time.monotonic()
    while (status := client.get(f"/api/model3d/runs/{run_id}").json())["status"] == "running":
        assert time.monotonic() - t0 < WAIT, status
        time.sleep(0.05)
    return status


def done(client, doc):
    reply = client.post("/api/model3d/run", json={"doc": doc})
    assert reply.status_code == 200, reply.text
    run_id = reply.json()["run"]
    status = finish(client, run_id)
    assert status["status"] == "done", status["error"]
    return run_id


def held(run_id):
    return model3d_api.runs.get(run_id)


def decoded(text):
    return np.frombuffer(base64.b64decode(text), dtype="<f4").astype(np.float64)


def answer(client, run_id, what, **params):
    reply = client.get(f"/api/model3d/runs/{run_id}/{what}", params=params)
    assert reply.status_code == 200, reply.text
    return reply.json()


def sha(a):
    a = np.ascontiguousarray(np.asarray(a))
    h = hashlib.sha256()
    h.update(str(a.dtype).encode())
    h.update(str(a.shape).encode())
    h.update(a.tobytes())
    return h.hexdigest()


def shas(arrays):
    return {k: sha(v) for k, v in arrays.items()}


def rel(a, b):
    a, b = np.asarray(a), np.asarray(b)
    scale = max(float(np.max(np.abs(b), initial=0.0)), np.finfo(float).tiny)
    return float(np.max(np.abs(a - b), initial=0.0)) / scale


def canonical(record, reuse=True):
    """The record without its run ids; with ``reuse`` False also without whether the run reused a kept mesh (a fact
    of the run, not of its result: D1's second run reuses the first one's mesh)."""
    record = copy.deepcopy(record)
    for part in (record, record["values"], record["surface"]):
        part.pop("run")
    if not reuse:
        for mesh in (record["mesh"], record["values"]["mesh"]):
            mesh.pop("reused", None)
    return json.dumps(record, sort_keys=True, separators=(",", ":"), ensure_ascii=True, allow_nan=False)


def direct_record(runs, route, result, doc):
    direct = heat3d_runs.Run("h3d-000000000000", route.key, route.component, copy.deepcopy(doc), route.expected,
                             status="done", step="done", reused=route.reused, route=route.route, kept=route.kept,
                             unit=route.unit, pm_per_unit=route.pm_per_unit)
    direct.result = result
    direct.values = runs._values(direct, result, route.kept)
    with runs.lock:
        runs.runs[direct.id] = direct
    return runs.record(direct.id)


# ----------------------------------------------------------------------------- I2, I3, I4, D1, P1, P2

@pytest.mark.parametrize("name", list(DOCUMENTS))
def test_i2_the_route_has_the_sha_of_the_solve_on_the_kept_mesh_and_of_simcase_run(client, name):
    doc = document(name)
    run_id = done(client, copy.deepcopy(doc))
    route = held(run_id)
    mesh = mesh3d_from_arrays(route.kept.mesh_arrays, copy.deepcopy(doc), route.component)
    direct = SOLVERS[run_kinds.kind_of(doc)](Document.from_dict(copy.deepcopy(doc)), mesh, verbose=False)
    whole = run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    got = shas(route.result.arrays())
    assert got == shas(direct.arrays()), name
    assert got == shas(whole.arrays()), name
    print(f"I2 {name}: {len(got)} arrays, SHA-256 equal to the solve on the kept mesh and to simcase.run")


@pytest.mark.parametrize("name", ["magnetostatics", "piezo_harmonic"])
def test_i3_the_cli_writes_the_route_s_arrays(client, name, tmp_path):
    doc = document(name)
    run_id = done(client, copy.deepcopy(doc))
    model = tmp_path / "model.json"
    model.write_text(json.dumps(doc), encoding="utf-8")
    out = tmp_path / "out"
    subprocess.run([sys.executable, "-m", "simcase", "run", str(model), "-o", str(out), "-q"], check=True, cwd=ROOT)
    arrays = held(run_id).result.arrays()
    with np.load(out / "fields.npz") as npz:
        saved = {k: npz[k] for k in arrays}
    assert shas(saved) == shas(arrays)


def summary_values(name, s):
    if name == "magnetostatics":
        return {"linkage": [p["flux_linkage"]["value"] for p in s["ports"].values()], "energy": s["magnetic_energy"]["value"]}
    if name == "eddy":
        return {"z": [s["impedance_matrix"]["re"], s["impedance_matrix"]["im"]]}
    if name == "piezo_modes":
        return {"fr": [m["resonant_frequency"]["value"] for m in s["modes"]],
                "fa": [m["antiresonant_frequency"]["value"] for m in s["modes"]]}
    return {"y": [(f["admittance"]["re"], f["admittance"]["im"]) for f in s["frequencies"]]}


def route_values(name, v):
    if name == "magnetostatics":
        return {"linkage": [p["flux_linkage"]["value"] for p in v["ports"]], "energy": v["magnetic_energy"]["value"]}
    if name == "eddy":
        z = v["impedance_matrix"]
        return {"z": [[[c["re"] for c in row] for row in z], [[c["im"] for c in row] for row in z]]}
    if name == "piezo_modes":
        return {"fr": [m["resonant_frequency"]["value"] for m in v["modes"]],
                "fa": [m["antiresonant_frequency"]["value"] for m in v["modes"]]}
    return {"y": [(f["admittance"]["re"], f["admittance"]["im"]) for f in v["frequencies"]]}


@pytest.mark.parametrize("name", list(DOCUMENTS))
def test_i4_the_record_equals_the_record_written_from_the_direct_result(client, name):
    doc = document(name)
    t0 = time.monotonic()
    run_id = done(client, copy.deepcopy(doc))
    first = time.monotonic() - t0
    reply = client.get(f"/api/model3d/runs/{run_id}/record")
    route_record = reply.json()
    runs, route = model3d_api.runs, held(run_id)
    mesh = mesh3d_from_arrays(route.kept.mesh_arrays, copy.deepcopy(doc), route.component)
    result = SOLVERS[run_kinds.kind_of(doc)](Document.from_dict(copy.deepcopy(doc)), mesh, verbose=False)
    assert route_record["result"] == RECORDS[name]
    assert canonical(route_record) == canonical(direct_record(runs, route, result, doc))
    assert route_record["document"] == doc
    whole = run(Document.from_dict(copy.deepcopy(doc)), verbose=False).summary()
    assert route_values(name, route_record["values"]) == summary_values(name, whole)
    # D1: a second run on the same kept mesh gives the same arrays and the same record
    t0 = time.monotonic()
    again = done(client, copy.deepcopy(doc))
    reused = time.monotonic() - t0
    assert shas(held(again).result.arrays()) == shas(route.result.arrays())
    assert canonical(client.get(f"/api/model3d/runs/{again}/record").json(), reuse=False) == canonical(route_record, reuse=False)
    # P1, P2: the route run with the mesh reused within 10 s; the record within 4 MB
    print(f"P {name}: first run {first:.2f} s, mesh reused {reused:.2f} s, record {len(reply.content)} bytes")
    assert reused <= 10.0 and len(reply.content) <= 4 * 2 ** 20


# ----------------------------------------------------------------------------- A1-A4: magnetic closed forms

def test_a1_the_linear_iron_rod(client):
    res = held(done(client, em.document("em.magnetostatics3d", 2, rod={"relative_permeability": 100}))).result
    exact = em.air_inductance(100 * math.pi * em.A ** 2)
    err = res.inductance[0, 0] / exact - 1
    bz = em.bz_error(res, em.rod_mask(res), 100 * em.MU0 * em.N * em.CURRENT)
    print(f"A1: inductance {err:.3g}, B_z {bz:.3g}")
    assert abs(err) <= 1e-2 and bz <= 2e-2


def test_a2_the_coaxial_line_at_dc(client):
    res = held(done(client, em.coax("em.magnetostatics3d"))).result
    exact = em.MU0 * em.HEIGHT / (2 * math.pi) * (math.log(em.R_SHELL / em.A) + 0.25)
    err = res.inductance[0, 0] / exact - 1
    print(f"A2: inductance {err:.3g}")
    assert abs(err) <= 1e-2


def test_a3_the_saturating_frohlich_rod(client):
    run_id = done(client, em.document("em.magnetostatics3d", 2, rod=em.frohlich_model()))
    res = held(run_id).result
    h0 = em.N * em.CURRENT
    b0 = em.frohlich_b(h0)
    bz = em.bz_error(res, em.rod_mask(res), b0)
    energy = res.magnetic_energy / em.nonlinear_energy(h0, b0) - 1
    newton = answer(client, run_id, "values")["newton"]["relative_residual"]
    print(f"A3: B_z {bz:.3g}, energy {energy:.3g}, Newton residual {newton:.3g}")
    assert bz <= 2e-2 and abs(energy) <= 2e-2 and newton <= 1e-10
    assert answer(client, run_id, "values")["inductance_matrix"] is None


def test_x3_the_inductance_matrix_is_the_engine_s_in_its_order(client):
    """Post hoc (added after the X3 injection, 2026-12-20, not registered): two linear coils, whose engine matrix is
    not bitwise symmetric, so a transposed matrix differs; the route's rows are the engine's rows, entry for entry, and
    equal the summary's matrix."""
    doc = document("magnetostatics")
    doc["materials"]["iron"] = {"relative_permeability": 100}
    second = copy.deepcopy(doc["physics"]["field"]["coils"]["solenoid"])
    second.update(inner_radius="2.2 mm", outer_radius="2.6 mm")
    doc["physics"]["field"]["coils"]["second"] = second
    run_id = done(client, doc)
    engine = np.asarray(held(run_id).result.inductance, dtype=float)
    shown = answer(client, run_id, "values")["inductance_matrix"]
    whole = run(Document.from_dict(copy.deepcopy(doc)), verbose=False).summary()["inductance_matrix"]
    print(f"X3: engine L {engine.tolist()}, symmetric bit for bit {bool((engine == engine.T).all())}")
    assert shown["unit"] == "H" and shown["values"] == engine.tolist()
    assert np.asarray(whole, dtype=float).tolist() == engine.tolist()


def test_a4_the_rod_in_a_solenoid_at_one_skin_depth(client):
    ref = em.Cylinder(a=em.A, sigma=em.SIGMA, frequency=em.frequency(em.A), h0=em.N * em.CURRENT, k_in=1.0, k_out=1.0,
                      outer=em.R_SHELL, wall=300.0)
    z, omega = em.solenoid_impedance(1.0)
    run_id = done(client, em.rod_in_solenoid(1.0, 2))
    res = held(run_id).result
    loss = res.induced_power / (ref.loss_per_length * em.HEIGHT) - 1
    r, ell = res.resistance_inductance()
    er, el = r[0, 0] / z.real - 1, ell[0, 0] / (z.imag / omega) - 1
    print(f"A4: loss {loss:.3g}, R {er:.3g}, L {el:.3g}")
    assert abs(loss) <= 1e-2 and abs(er) <= 2e-2 and abs(el) <= 1e-2
    shown = answer(client, run_id, "values")["impedance_matrix"][0][0]
    engine = complex(np.asarray(res.impedance())[0, 0])
    assert (shown["re"], shown["im"]) == (engine.real, engine.imag)
    assert engine == complex(r[0, 0], -omega * ell[0, 0]) or abs(engine - complex(r[0, 0], -omega * ell[0, 0])) <= 1e-12 * abs(engine)


# ----------------------------------------------------------------------------- A5, A6: piezoelectric closed forms

def test_a5_the_thickness_mode(client):
    run_id = done(client, pm.sized(pm.resonator(), 0.0625, 2))
    res = held(run_id).result
    fr, fa, kt = pm.thickness_closed_form()
    got_r, got_a = float(res.resonant_frequency[1]), float(res.antiresonant_frequency[1])
    keff = math.sqrt(1 - (fr / fa) ** 2)
    ek = abs(math.sqrt(res.coupling_squared[1]) - keff) / keff
    print(f"A5: resonance {abs(got_r - fr) / fr:.3g}, antiresonance {abs(got_a - fa) / fa:.3g}, coupling {ek:.3g}")
    assert abs(got_r - fr) / fr <= 1e-6 and abs(got_a - fa) / fa <= 1e-6 and ek <= 1e-5
    values = answer(client, run_id, "values")
    assert values["modes"][1]["resonant_frequency"]["value"] == got_r


def test_a6_the_thickness_admittance(client):
    run_id = done(client, ph.at_ratios(2, 0.0625))
    res = held(run_id).result
    fa = ph.thickness_closed_form()[0]
    worst = 0.0
    for j, ratio in enumerate(ph.RATIOS):
        got = float(np.real(res.charge["z1"][j]))
        want = ph.charge_per_volt(ratio * fa)
        worst = max(worst, abs(got - want) / abs(want))
    y = np.array([complex(f["admittance"]["re"], f["admittance"]["im"]) for f in answer(client, run_id, "values")["frequencies"]])
    q = np.asarray(res.charge["z1"])
    ey = rel(y, -1j * 2 * np.pi * np.asarray(res.frequency) * q / 1.0)
    print(f"A6: charge per volt {worst:.3g}; Y against -i omega Q / V {ey:.3g}")
    assert worst <= 1e-5 and ey <= 1e-12


# ----------------------------------------------------------------------------- S1, S2

def surface_nodes(run_id):
    return np.asarray(held(run_id).kept.surface["surface_nodes"], dtype=np.int64)


def tri_tets(run_id):
    return model3d_api.runs._tri_tets(held(run_id))


def close32(got, want):
    return rel(got, np.asarray(want, dtype=np.float64)) <= 1e-6


def test_s2_the_magnetostatic_fields(client):
    run_id = done(client, document("magnetostatics"))
    res, tt = held(run_id).result, tri_tets(run_id)
    a = res.arrays()
    b = a["magnetic_flux_density"][tt]
    want = {"magnetic_flux_density_magnitude": np.linalg.norm(b, axis=1), "magnetic_flux_density_x": b[:, 0],
            "magnetic_flux_density_y": b[:, 1], "magnetic_flux_density_z": b[:, 2],
            "magnetic_field_magnitude": np.linalg.norm(a["magnetic_field"][tt], axis=1),
            "relative_permeability": a["relative_permeability"][tt],
            "current_density_magnitude": np.linalg.norm(a["current_density"][tt], axis=1)}
    for field, v in want.items():
        assert close32(decoded(answer(client, run_id, "surface", field=field)["values"]), v), field
    assert client.get(f"/api/model3d/runs/{run_id}/surface", params={"mode": "1"}).status_code == 400


def test_s2_the_eddy_current_fields(client):
    run_id = done(client, document("eddy"))
    res, tt = held(run_id).result, tri_tets(run_id)
    a = res.arrays()
    b, j = a["magnetic_flux_density"][tt], a["current_density"][tt]
    want = {"magnetic_flux_density_magnitude": np.sqrt(np.sum(b.real ** 2 + b.imag ** 2, axis=1)),
            "current_density_magnitude": np.sqrt(np.sum(np.abs(j) ** 2, axis=1)),
            "joule_power_density": a["joule_power_density"][tt]}
    for field, v in want.items():
        assert close32(decoded(answer(client, run_id, "surface", field=field)["values"]), v), field


def test_s1_s2_the_piezoelectric_modes(client):
    run_id = done(client, document("piezo_modes"))
    res, used = held(run_id).result, surface_nodes(run_id)
    shapes = res.arrays()["mass_normalized_displacement"][:, used, :]
    record = client.get(f"/api/model3d/runs/{run_id}/record").json()
    stored = decoded(record["surface"]["mode_shapes"]).reshape(3, -1, 3)
    for m in (1, 2, 3):
        s = shapes[m - 1]
        assert close32(decoded(answer(client, run_id, "surface", mode=str(m))["values"]), np.linalg.norm(s, axis=1))
        for k, axis in enumerate("xyz"):
            got = decoded(answer(client, run_id, "surface", mode=str(m), field=f"mode_shape_{axis}")["values"])
            assert close32(got, s[:, k]) or np.max(np.abs(s[:, k])) == 0 and np.max(np.abs(got)) == 0
        assert close32(stored[m - 1], s)
    reply = client.get(f"/api/model3d/runs/{run_id}/surface", params={"mode": "4"})
    assert reply.status_code == 400 and reply.json()["detail"] == "mode: 1 to 3"


def test_s1_s2_the_piezoelectric_frequencies(client):
    run_id = done(client, document("piezo_harmonic"))
    res, used = held(run_id).result, surface_nodes(run_id)
    a = res.arrays()
    record = client.get(f"/api/model3d/runs/{run_id}/record").json()
    stored = decoded(record["surface"]["frequency_fields"]).reshape(3, 3, -1)
    n = len(res.mesh.nodes)
    for j in (1, 2, 3):
        u, phi = a["displacement"][j - 1][:n][used], a["electric_potential"][j - 1][:n][used]
        amp = np.sqrt(np.sum(np.abs(u) ** 2, axis=1))
        assert close32(decoded(answer(client, run_id, "surface", mode=str(j))["values"]), amp)
        assert close32(stored[j - 1, 0], amp)
        assert close32(decoded(answer(client, run_id, "surface", mode=str(j), field="electric_potential_magnitude")["values"]),
                       np.abs(phi))
        ph_ = decoded(answer(client, run_id, "surface", mode=str(j), field="electric_potential_phase")["values"])
        whole = np.abs(a["electric_potential"][j - 1][:n]).max()
        keep = np.abs(phi) >= 1e-6 * whole
        assert np.all(np.isnan(ph_[~keep])) and np.all(np.isfinite(ph_[keep]))
        d = (ph_[keep] - np.degrees(np.angle(phi[keep])) + 180.0) % 360.0 - 180.0
        assert np.max(np.abs(d), initial=0.0) <= 1e-6 * 180.0
    reply = client.get(f"/api/model3d/runs/{run_id}/surface", params={"mode": "4"})
    assert reply.status_code == 400 and reply.json()["detail"] == "frequency: 1 to 3"


# ----------------------------------------------------------------------------- R1

def refused_run(client, doc):
    reply = client.post("/api/model3d/run", json={"doc": doc})
    if reply.status_code == 400:
        return reply.json()["detail"], reply.json().get("code"), reply.json().get("path")
    assert reply.status_code == 200, reply.text
    status = finish(client, reply.json()["run"])
    assert status["status"] == "error", status
    return status["error"]["message"], status["error"]["code"], status["error"].get("path")


def engine_refusal(doc):
    with pytest.raises(simcase.DocumentError) as err:
        simcase.run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    e = err.value
    errors = [d for d in e.diagnostics if d.severity == "error"]
    return (errors[0].message, errors[0].code, errors[0].path) if len(errors) == 1 else (str(e), e.code, e.path)


def r1_cases():
    out = {}
    d = document("eddy")
    d["materials"]["copper"]["bh_model"] = {"type": "frohlich", "initial_relative_permeability": 100,
                                            "saturation_flux_density": "1 T"}
    out["magnetic: a bh_model on an eddy-current material"] = d
    d = document("magnetostatics")
    d["physics"]["field"]["coils"]["second"] = copy.deepcopy(d["physics"]["field"]["coils"]["solenoid"])
    d["physics"]["field"]["coils"]["second"]["inner_radius"] = "2.2 mm"
    d["physics"]["field"]["coils"]["second"]["outer_radius"] = "2.6 mm"
    out["magnetic: two ports with a nonlinear material"] = d
    d = document("eddy")
    d["physics"]["line"]["flux_walls"] = ["z0", "shell.side"]
    out["magnetic: a terminal off the flux walls"] = d
    d = document("magnetostatics")
    d["physics"]["field"]["coils"]["solenoid"]["inner_radius"] = "0.5 mm"
    d["materials"]["iron"] = {"relative_permeability": 100, "electrical_conductivity": "1e6 S/m"}
    out["magnetic: a coil through a conductor"] = None   # filled below on the eddy kind, whose materials conduct
    d = document("eddy")
    d["physics"]["line"] = {"type": "em.eddy_current3d", "frequency": "10 kHz",
                            "coils": {"solenoid": {"type": "solenoid", "center": ["0 mm", "0 mm"], "inner_radius": "0.5 mm",
                                                   "outer_radius": "2 mm", "zmin": "0 mm", "zmax": "0.5 mm", "turns": 1,
                                                   "current": "1 A"}}}
    out["magnetic: a coil through a conductor"] = d
    d = document("piezo_modes")
    d["materials"]["pzt4"].pop("mass_density")
    out["piezoelectric: a material without mass density"] = d
    d = document("piezo_modes")
    d["mesh"]["element_size"] = "1 mm"
    d["physics"]["thickness"]["element_order"] = 1
    d["physics"]["thickness"]["mode_count"] = 100
    out["piezoelectric: a mode count above the free components"] = d
    d = document("piezo_harmonic")
    d["physics"]["drive"]["supports"] = {}
    d["physics"]["drive"]["frequency"] = "0 Hz"
    out["piezoelectric: a frequency of 0 on a body left free"] = d
    d = document("piezo_harmonic")
    d["physics"]["drive"]["mode_count"] = 3
    out["piezoelectric: a key the type does not take"] = d
    return out


@pytest.mark.parametrize("case", list(r1_cases()))
def test_r1_the_engine_s_refusals_through_the_route(client, case):
    doc = r1_cases()[case]
    want = engine_refusal(doc)
    got = refused_run(client, doc)
    print(f"R1 {case}: {got}")
    assert got[0] == want[0] and got[1] == want[1]
    assert got[2] in (None, want[2])
