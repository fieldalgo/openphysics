# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Species transport on Studio's 2D physics page, through the page's own modules (``studio_physics2d_species_runner.mjs``),
registered before the code (2026-12-23).

- SP3: for each species, the field the page draws is the record's ``concentration[s]`` in float32 exactly, and its
  probe is the P1 interpolation of those values within 1e-12 relative (steady, in the document's order when it is not
  sorted, and at instants of a run in time).
- K: every unit spelling the setters accept is the reader's, at physmat's factor; the setters write documents the
  reader accepts; a rate constant accepted by the setter and refused by the reader for its order is shown at its
  reaction's row; a session
  writes, reads and writes again equal, and an older Studio (the adapters before this one) refuses it in its words.
"""
from __future__ import annotations

import copy
import json
import subprocess
from pathlib import Path

import numpy as np
import pytest
from fastapi.testclient import TestClient

import simcase
from simcase import Document
from simcase.studio.server import app

import test_studio_physics2d_species as sp
from studio_physics2d_cases import f32, f64, u32

HERE = Path(__file__).resolve().parent
RUNNER = HERE / "studio_physics2d_species_runner.mjs"
STATIC = Path(simcase.__file__).resolve().parent / "studio" / "static"


def page(request: dict):
    out = subprocess.run(["node", str(RUNNER), STATIC.as_uri() + "/"], input=json.dumps(request), capture_output=True,
                         text=True, check=False, timeout=600)
    if out.returncode:
        raise RuntimeError(out.stderr)
    return json.loads(out.stdout)


@pytest.fixture(scope="module")
def client():
    with TestClient(app) as cl:
        yield cl


def routed(client, name):
    return sp.routed(client, name)


def p1(record, values, points):
    """The test's own P1 interpolation of nodal values (float64 arithmetic) at points inside the mesh."""
    x = f64(record["mesh"]["nodes"]).reshape(-1, 2)
    tri = u32(record["mesh"]["triangles"]).reshape(-1, 3).astype(int)
    out = []
    for p in points:
        for t in tri:
            a, b, c = x[t]
            m = np.array([[b[0] - a[0], c[0] - a[0]], [b[1] - a[1], c[1] - a[1]]])
            l2, l3 = np.linalg.solve(m, np.asarray(p) - a)
            lam = np.array([1 - l2 - l3, l2, l3])
            if lam.min() >= -1e-12:
                out.append(float(lam @ values[t]))
                break
        else:
            raise AssertionError(f"{p} is outside the mesh")
    return out


POINTS = [[0.0123, 0.0011], [0.05, 0.0025], [0.0871, 0.0042], [0.0999, 0.0049]]


def check_choice(record, conc, species, instant=None, points=POINTS):
    drawn = page({"action": "fields", "record": record, "instant": instant})
    for i, nm in enumerate(species):
        exact = np.asarray(conc[i], dtype=np.float32)
        assert np.array_equal(np.asarray(drawn[f"concentration_{nm}"], dtype=np.float32), exact), nm
        probe = page({"action": "probe", "record": record, "field": f"concentration_{nm}", "points": points,
                      "instant": instant})
        ref = p1(record, exact.astype(np.float64), points)
        for got, want in zip(probe, ref):
            assert abs(got - want) <= 1e-12 * max(abs(want), 1e-300), (nm, got, want)


@pytest.mark.parametrize("name", ["tube", "reordered"])
def test_sp3_each_species_is_drawn_and_probed_as_its_concentration(client, name):
    doc, status, record = routed(client, name)
    assert status["status"] == "done", status
    result = sp.direct(name)
    species = list(doc["physics"]["reactor"]["species"])
    check_choice(record, result.arrays()["concentration"], species)
    # the select lists them in the document's order, and the default is the first
    assert [f["name"] for f in record["fields"]][:3] == [f"concentration_{nm}" for nm in species]
    assert record["default_field"] == f"concentration_{species[0]}"


def test_sp3_each_species_at_instants_of_a_run_in_time(client):
    doc, status, record = routed(client, "filling")
    assert status["status"] == "done", status
    conc = sp.direct("filling").arrays()["concentration"]
    species = list(doc["physics"]["reactor"]["species"])
    for k in (1, 6, len(record["time"]["values"]) - 1):
        check_choice(record, conc[k], species, instant=k)
    tables = page({"action": "tables", "record": record, "instant": 6})
    assert tables["time"] == "t = 60 s (instant 7 of 13)"
    # every (boundary, species) pair is in the table, under the species in the document's order
    assert [r[0] for r in tables["boundary"]["rows"]][:4] == ["bottom · A", "left · A", "right · A", "top · A"]
    assert [s["name"] for s in tables["history"]["series"]] == species


def test_sp3_the_shell_accepts_the_records(client):
    for name in ("tube", "channel", "filling", "channel_in_time"):
        _doc, _status, record = routed(client, name)
        assert page({"action": "check", "record": record}) == {"ok": True}, name


# --------------------------------------------------------------------------------------------------- K

def test_k_every_unit_the_setters_accept_is_the_readers():
    units = page({"action": "units"})
    e = lambda d: d["physics"]["reactor"]  # noqa: E731
    put = {"diffusion": lambda d, u: e(d)["species"]["A"].update({"diffusion_coefficient": f"1 {u}"}),
           "velocity": lambda d, u: e(d).update({"advection_velocity": [f"1 {u}", f"0 {u}"]}),
           "concentration": lambda d, u: e(d).update({"prescribed_concentration": {"right": {"A": f"0.5 {u}"}}}),
           "flux": lambda d, u: e(d).update({"inward_species_flux": {"top": {"B": f"1e-6 {u}"}}}),
           "transfer": lambda d, u: e(d)["mass_transfer"]["left"]["A"].update({"mass_transfer_coefficient": f"1 {u}"}),
           "temperature": lambda d, u: e(d).update({"temperature": f"300 {u}"}),
           "length": lambda d, u: d["mesh"].update({"element_size": f"{ {'m': 0.001, 'mm': 1, 'cm': 0.1}[u]} {u}"}),
           "time": lambda d, u: d.update(study={"type": "transient", "time": {"unit": u, "values": [0, 1]}})}
    assert set(units) == set(put)
    for kind, spellings in units.items():
        for u in spellings:
            d = sp.tube()
            put[kind](d, u)
            if kind == "time":
                e(d)["initial_concentration"] = {n: "0 mol/m^3" for n in "ABC"}
            Document.from_dict(d).validate()


def test_k_every_unit_factor_is_physmats():
    """Each factor of the page's unit table is physmat's SI scale of that spelling, for the quantity the setter
    writes: the difference between 2 and 1 of the unit (so degC, an offset from K, is a scale of 1)."""
    from physmat import units as pu
    quantity = {"diffusion": "diffusion_coefficient", "velocity": "advection_velocity",
                "concentration": "initial_concentration", "flux": "inward_species_flux",
                "transfer": "mass_transfer_coefficient", "temperature": "temperature", "length": "element_size",
                "time": "time"}
    units = page({"action": "units"})
    assert set(units) == set(quantity)
    wrong = {}
    for kind, factors in units.items():
        for u, factor in factors.items():
            scale = pu.q(f"2 {u}", quantity[kind]) - pu.q(f"1 {u}", quantity[kind])
            if abs(scale - factor) > 1e-12 * abs(scale):
                wrong[f"{kind} {u}"] = (factor, scale)
    assert not wrong, wrong

def test_k_the_setters_write_documents_the_reader_accepts():
    ops = [["setDiffusion", "B", "2 cm^2/s"], ["setRate", 0, "forward", "0.5 1/min"],
           ["setRate", 1, "reverse", "0.01 1/s"], ["setVelocity", ["2 mm/s", "0 mm/s"]], ["setTemperature", "310 K"],
           ["setCondition", "right", "A", {"concentration": "0 mol/m^3"}],
           ["setCondition", "top", "C", {"flux": "1e-7 mol/(m^2 s)"}],
           ["setCondition", "left", "B", {"mass_transfer": {"k_m": "2 mm/s", "c_b": "0.1 mol/m^3"}}],
           ["setStabilization", "supg"], ["setElementSize", "2 mm"], ["setStudy", "transient"],
           ["setInitial", "A", "0.5 mol/m^3"], ["setStudyTimes", "30 s", 6], ["setTimeStepping", "fixed"]]
    d = page({"action": "edit", "doc": sp.tube(), "ops": ops})["doc"]
    Document.from_dict(copy.deepcopy(d)).validate()
    e = d["physics"]["reactor"]
    assert e["prescribed_concentration"] == {"right": {"A": "0 mol/m^3"}}
    assert e["inward_species_flux"] == {"top": {"C": "1e-7 mol/(m^2 s)"}}
    assert e["mass_transfer"]["left"]["B"] == {"mass_transfer_coefficient": "2 mm/s", "bulk_concentration": "0.1 mol/m^3"}
    assert e["reactions"][1]["reverse_rate_constant"] == "0.01 1/s" and e["time_stepping"] == "fixed"
    assert d["study"]["time"]["values"] == [0, 5, 10, 15, 20, 25, 30]


def test_k_a_rate_constant_accepted_by_the_setter_and_refused_for_its_order_is_shown_at_its_row(client):
    accepted = page({"action": "edit", "doc": sp.tube(), "ops": [["setRate", 0, "forward", "0.6 1/min"]]})["doc"]
    assert client.post("/api/physics2d/check", json={"doc": accepted}).json()["ok"] is True
    wrong = page({"action": "edit", "doc": sp.tube(), "ops": [["setRate", 0, "forward", "0.6 m^3/(mol s)"]]})["doc"]
    answer = client.post("/api/physics2d/check", json={"doc": wrong}).json()
    assert answer["ok"] is False and answer["code"] == "E-UNIT-DIMENSION"
    assert answer["path"] == "physics.reactor.reactions[0].forward_rate_constant"
    assert "total order n = 1" in answer["detail"] and "1/s" in answer["detail"]
    assert page({"action": "paths", "doc": wrong, "paths": [answer["path"]]}) == ["reactions.0"]
    rows = {r[0]: r[2] for r in page({"action": "rows", "doc": wrong, "refusal": answer})}
    assert rows["reactions.0"].endswith("⚠")


def test_k_a_warnings_path_names_a_row(client):
    """W-INFLOW-NO-INLET: the velocity enters through the left side, where A has no inlet value."""
    d = sp.tube()
    del d["physics"]["reactor"]["mass_transfer"]["left"]["A"]
    d["physics"]["reactor"]["prescribed_concentration"] = {"right": {"A": "0 mol/m^3"}}
    d["mesh"]["element_size"] = "2.5 mm"
    status, record = sp.route(client, d)
    assert status["status"] == "done", status
    codes = [w["code"] for w in record["warnings"]]
    assert codes == ["W-INFLOW-NO-INLET"]
    path = record["warnings"][0]["path"]
    assert page({"action": "paths", "doc": d, "paths": [path]}) == ["boundaries.left.A"]


def test_k_a_session_writes_reads_and_writes_again_equal_and_an_older_studio_refuses_it(client):
    doc, _status, record = routed(client, "filling")
    text = page({"action": "session", "doc": doc, "runs": [record]})["text"]
    back = page({"action": "read", "text": text})
    assert back["document"] == doc and back["runs"] == [record]
    assert page({"action": "session", "doc": back["document"], "runs": back["runs"]})["text"] == text
    older = page({"action": "older", "text": text})
    assert older["error"].startswith("This 2D physics session holds a species.transport2d record, which this Studio "
                                     "does not run; it runs flow.stokes2d"), older
    assert "species.transport2d" not in older["error"].split("it runs ")[1]
