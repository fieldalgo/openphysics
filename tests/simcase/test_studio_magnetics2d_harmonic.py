# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's 2D magnetics page: eddy currents at frequencies, induction heating and the core loss.

Registered on 2026-12-23 before the code: G1, a record equals ``simcase.run`` bit for bit (values, mesh, graphs; the maps as
float32); G2, the B map against 3600 phases of the period; G7, refusals in named words before the solve; G10, injected faults,
each caught here or in ``studio_magnetics2d_harmonic.cjs``. The records of ``studio_session_fixtures/magnetics2d-harmonic.json``
(coarse meshes) are what the page's own test reads; ``python tests/simcase/test_studio_magnetics2d_harmonic.py`` writes them.
"""
from __future__ import annotations

import base64
import copy
import json
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")

import simcase  # noqa: E402
from simcase import Document  # noqa: E402
from simcase.results_common import dumps_summary  # noqa: E402
from simcase.studio import magnetics2d_runs as m  # noqa: E402
from test_studio_magnetics2d import canonical, client, done, f32, f64  # noqa: E402, F401

HERE = Path(__file__).resolve().parent
FIXTURE = HERE / "studio_session_fixtures" / "magnetics2d-harmonic.json"
LAW = {"law": "steinmetz", "reference_core_loss_density": "1e4 W/m^3", "reference_frequency": "50 Hz",
       "reference_magnetic_flux_density": "1 T", "frequency_exponent": 1.4, "flux_density_exponent": 2.0}


def example(name) -> dict:
    return json.loads((HERE.parents[1] / "examples" / "simcase" / f"{name}.json").read_text(encoding="utf-8"))


def entry(doc) -> dict:
    return next(iter(doc["physics"].values()))


def core_loss() -> dict:
    """The shipped core-loss document at two frequencies, its currents 60 degrees apart, the bars Bertotti's neighbours."""
    doc = example("eddy_current_core_loss")
    entry(doc)["frequency"] = {"unit": "Hz", "values": [50, 400]}
    entry(doc)["conductors"]["b"]["current"] = {"amplitude": "200 A", "phase": "60 deg"}
    return doc


def transient(periods=3) -> dict:
    doc = example("eddy_current_core_loss")
    p = entry(doc)
    p["type"] = m.EDDY
    del p["frequency"]
    for name, phase in (("a", "0 deg"), ("b", "180 deg")):
        p["conductors"][name]["current"] = {"waveform": "sine", "amplitude": "200 A", "frequency": "400 Hz", "phase": phase}
    p["core_loss"]["period"] = "2.5 ms"
    doc["study"] = {"type": "transient", "time": {"unit": "s", "values": [k / 16000 for k in range(int(40 * periods) + 1)]}}
    return doc


DOCUMENTS = {"busbars": lambda: example("eddy_current_busbar_pair"), "core loss": core_loss,
             "induction": lambda: example("induction_rod_axisymmetric"), "transient core loss": transient}


def expected(a, kind) -> dict:
    """The maps written out here again, from the arrays of ``simcase.run``."""
    b = a["magnetic_flux_density"]
    if kind == m.EDDY:
        return {"core_loss_density": a["core_loss_density"][None]}
    x, y = b[..., 0], b[..., 1]
    peak = np.sqrt((abs(x) ** 2 + abs(y) ** 2 + abs(x * x + y * y)) / 2)
    out = {"magnetic_flux_density_magnitude": peak, "magnetic_vector_potential": abs(a["magnetic_vector_potential"]),
           "current_density": abs(a["current_density"])}
    for name in ("core_loss_density", "joule_power_density", "temperature"):
        if name in a:
            out[name] = a[name]
    return {k: v[None] for k, v in out.items()} if kind == m.HEATING else out


@pytest.mark.parametrize("name", list(DOCUMENTS))
def test_g1_a_record_is_the_run(client, name):  # noqa: F811
    doc = DOCUMENTS[name]()
    kind = m.kind_of(doc)
    run_id, _status = done(client, doc)
    record = client.get(f"/api/magnetics2d/runs/{run_id}/record").json()
    ran = simcase.run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    a, s = ran.arrays(), json.loads(dumps_summary(ran.summary()))
    np.testing.assert_array_equal(f64(record["mesh"]["nodes"]), a["node_coordinates"].ravel())
    np.testing.assert_array_equal(np.frombuffer(base64.b64decode(record["mesh"]["triangles"]), "<u4"), a["triangles"].ravel())
    for field, values in expected(a, kind).items():
        frames = record["frames"][field]
        assert len(frames) == (1 if kind == m.EDDY else len(record["kept"]))
        for frame, row in zip(frames, values):
            if field in a:                                   # the run's own array; the amplitudes to float32's last place
                np.testing.assert_array_equal(f32(frame), np.abs(row).astype(np.float32))
            else:
                np.testing.assert_allclose(f32(frame), row.astype(np.float32), rtol=2e-7, atol=0)
    values = record["values"]
    for key in values:
        if key == "regions":
            assert values[key] == {r: {"joule_power": v["joule_power"]} for r, v in s[key].items()}
        else:
            assert canonical(values[key]) == canonical(s[key]), key
    if kind == m.HARMONIC:
        assert record["axis"] == "frequency" and f64(record["instants"]).tolist() == a["frequency"].tolist()
        for quantity in ("resistance_per_length", "inductance_per_length"):
            got = f64(record["series"][quantity]["values"]).reshape(record["series"][quantity]["shape"])
            for i, label in enumerate(record["series"][quantity]["labels"]):
                assert label == ran.impedance.conductors[i]
                np.testing.assert_array_equal(got[:, i], a[quantity][:, i, i])
        for quantity in ("joule_power_per_depth", *(["core_loss_per_depth"] if name == "core loss" else [])):
            np.testing.assert_array_equal(f64(record["series"][quantity]["values"]), a[quantity])
    if kind == m.HEATING:
        assert record["axis"] == "none" and record["series"] == {} and record["kept"] == [0]
        assert f64(record["instants"]).tolist() == [s["frequency"]["value"]]
    assert ("core_loss" in values) == ("core loss" in name) == ("core_loss_density" in record["fields"])


def test_g1_the_mesh_and_the_solve_apart_are_the_run():
    for name in ("busbars", "induction"):
        doc = DOCUMENTS[name]()
        mesh_of, solve = (getattr(simcase, f) for f in m.STAGES[m.kind_of(doc)])
        apart, whole = solve(doc, mesh_of(doc)).arrays(), simcase.run(Document.from_dict(doc), verbose=False).arrays()
        assert list(apart) == list(whole) and all(np.array_equal(apart[k], whole[k]) for k in whole)
        with pytest.raises(simcase.DocumentError, match="documents, not"):
            mesh_of(transient())


def test_g2_the_b_map_is_the_largest_value_in_a_period():
    doc = core_loss()
    b = simcase.run(Document.from_dict(doc), verbose=False).magnetic_flux_density
    peak = m.largest_in_a_period(b)
    seen = np.zeros(peak.shape)
    for t in np.linspace(0, 2 * np.pi, 3600, endpoint=False):
        seen = np.maximum(seen, np.linalg.norm((b * np.exp(-1j * t)).real, axis=-1))
    corner = peak == 0                                       # a triangle in a corner of two flux walls has no field
    assert corner.sum() <= 8 and not seen[corner].any()
    seen, peak, b = seen[~corner], peak[~corner], b[~corner]
    low = ((seen - peak) / peak).max()
    print(f"G2: below by at most {((peak - seen) / peak).max():.3g}, above by at most {low:.3g}")
    assert ((peak - seen) / peak).max() <= 1e-6 and low <= 1e-12
    # the ellipse is a real one here: neither sqrt(|Bx|^2 + |By|^2) nor its rms is that value
    assert (np.linalg.norm(b, axis=-1) / peak).max() > 1.05


def test_g4_the_warnings_of_the_solve_are_in_the_record(client):  # noqa: F811
    def codes(doc):
        run_id, _status = done(client, doc)
        return [(w["code"], w["acknowledged"]) for w in client.get(f"/api/magnetics2d/runs/{run_id}/record").json().get("warnings", [])]
    assert codes(transient()) == []
    assert codes(transient(1.5)) == [("W-PERIODIC-STATE", None)]
    doc = example("induction_rod_axisymmetric")
    entry(doc)["frequency"] = "10 MHz"
    assert codes(doc) == [("W-SKIN-DEPTH", None)]
    doc["mesh"]["element_size"] = {"value": "0.125 mm", "accept": {"W-SKIN-DEPTH": "a coarse look"}}
    assert codes(doc) == [("W-SKIN-DEPTH", "a coarse look")]


def test_g7_refusals(client, monkeypatch):  # noqa: F811
    doc = example("eddy_current_busbar_pair")
    entry(doc)["frequency"] = "50 T"
    reply = client.post("/api/magnetics2d/run", json={"doc": doc})
    assert reply.status_code == 400 and "50 T" in reply.json()["detail"]
    other = example("transient_eddy_busbar_pair")
    entry(other)["type"] = "em.electrostatics2d"
    detail = client.post("/api/magnetics2d/run", json={"doc": other}).json()["detail"]
    assert detail.startswith("2D magnetics runs ") and m.HARMONIC in detail and "em.electrostatics2d" in detail

    def failed(doc):
        run_id = client.post("/api/magnetics2d/run", json={"doc": doc}).json()["run"]
        while (status := client.get(f"/api/magnetics2d/runs/{run_id}").json())["status"] == "running":
            pass
        return status["error"]
    monkeypatch.setattr(m, "solve", lambda *a: pytest.fail("solved"))
    monkeypatch.setattr(m, "MAX_NODES", 100)
    for name in ("busbars", "induction"):
        error = failed(DOCUMENTS[name]())
        assert error["code"] == "E-MESH-COUNT" and "Studio solves at most 100" in error["detail"]
    monkeypatch.undo()
    monkeypatch.setattr(m, "RECORD_BYTES", 100_000)
    assert "do not fit Studio's record" in failed(example("eddy_current_busbar_pair"))["detail"]


# ----------------------------------------------------------------------------- what the page's test reads

def coarse(name) -> dict:
    doc = DOCUMENTS[name]()
    if name == "transient core loss":
        doc["study"]["time"]["values"] = [k / 8000 for k in range(41)]
    if name != "induction":
        doc["mesh"] = {"element_size": "4 mm"}
        for component in doc["geometry"]["components"].values():
            for feature in component["features"]:
                feature.pop("element_size", None)
    else:
        doc["mesh"] = {"element_size": "0.4 mm"}
        doc["geometry"]["components"]["slice"]["features"][1]["element_size"] = "0.2 mm"
    return doc


def coarse_record(name) -> dict:
    doc = coarse(name)
    read = m.read(doc)
    record = m.record_of("m2d-fixture", doc, m.solve(read, m.mesh(read)[0]), m.kind_of(doc))
    return json.loads(json.dumps(record))


def shape(tree):
    """A record without its numbers: keys, texts, and the kind of the rest."""
    if isinstance(tree, dict):
        return {k: shape(v) for k, v in tree.items() if k not in ("kept", "document_sha256", "warnings")}
    return "list" if isinstance(tree, list) else tree if isinstance(tree, str) and len(tree) < 80 and " " in tree else type(tree).__name__


def test_the_stored_records_have_the_shape_of_today_s():
    stored = json.loads(FIXTURE.read_text(encoding="utf-8"))
    assert list(stored) == list(DOCUMENTS) and FIXTURE.stat().st_size <= 1_500_000
    for name, record in stored.items():
        assert shape(record) == shape(coarse_record(name)), name
        assert record["document"] == coarse(name)


if __name__ == "__main__":
    FIXTURE.write_text(json.dumps({name: coarse_record(name) for name in DOCUMENTS}, separators=(",", ":")) + "\n", encoding="utf-8")
