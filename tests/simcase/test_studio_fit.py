# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's parameter-fit page (``fit_runs`` and ``fit-model.mjs``), against ``simcase.fit`` and closed forms.

Registered before the code (2026-12-23; amendments 1 and 1b; thresholds never loosened):

- G1: the record's ``fit`` equals ``simcase.fit`` called directly on the same document and spec, bit for bit (floats
  as hex; everything but the timings), for the slab (CSV form, the spec built by the page module from the typed
  texts), the bar, a ``not_converged`` spec and a ``run_failed`` spec; ``fitted_document`` is what ``save`` writes.
- G2 B1 (a wiring check): the band against this file's own finite differences of ``simcase.run`` on the curve document
  and q √(g C gᵀ), within 1e-9 relative; σ given, σ not given (t, s²) and one parameter at a bound.
- G2 B2: against the slab's closed form, its analytic ∂T/∂k and ∂T/∂q and the fit's C: within 2 % at every curve
  point at 1 mm and 0.5 mm, the error at 0.5 mm not larger.
- G2 B3: the curve at the data points equals the fit's model values within 1e-12 relative; a point off the segment
  gives the rows view; two rows at one place keep the segment view.
- G3: the CSV and spec refusals by code and path (through the check route, no run).
- G4: Cancel during a Jacobian of runs ≥ 0.5 s: ``cancelled``, the child gone within 2 s, nothing kept, the next
  fit runs.
- G5: a session with a converged and a ``not_converged`` record reopens with the records equal byte for byte and the
  same page text.
- G7: the statuses shown as such (``not_converged``, ``run_failed``, a bound, a pair not determined).
- G12a: the residuals the page draws equal data − model within 1e-12 relative to the largest |data|.
- G14: with rows in K, degC and mK the drawn data and half-bars equal the SI data and σ within 1e-12 relative.
- G8 (amendment 1c): the fit's per-entry ``conditional on`` flag beside the interval it qualifies (a parameter at a
  bound; two parameters not determined and a third conditional on them), none for F1-doc; the identifiability ratio
  and threshold in the record's spelling.
- G15 (amendment 1c): the fit's sentence that an interval with an estimate at a bound is not at its level, beside
  the interval, from the record; none for F1-doc.
- G16 (amendment 1d): the fit's flag ``interval reaches the upper bound`` beside q's interval when its bound lies
  1.5 standard errors above an interior estimate; none for F1-doc.
- G17 (amendment 1e): "q ended at its bound; the other intervals hold only if that bound is right." beside k's
  interval when q is at its bound, built from the record's flags; none for F1-doc.
- G12b (amendment 1c): the record's goodness of fit as given; the misfit sentence from the record's report for the
  slab fitted without its source, none for F1-doc.
G6 and G13 are in ``studio_fit.cjs``; G9 and G10 in ``tools/studio_browser/fit_browser.mjs``.
"""
from __future__ import annotations

import copy
import json
import math
from fractions import Fraction
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pytest
from fastapi.testclient import TestClient

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import studio_fit_cases as c  # noqa: E402

from simcase import Document, fit, run  # noqa: E402
from simcase.studio import app, fit_runs  # noqa: E402


@pytest.fixture(scope="module")
def client():
    with TestClient(app) as cl:
        yield cl


_ROUTED: dict = {}


def routed(client, name):
    """The record of a named case, run once per module."""
    if name not in _ROUTED:
        doc, spec, csv = CASES[name]()
        _ROUTED[name] = (doc, spec, csv, *c.route(client, doc, spec, csv))
    return _ROUTED[name]


def _slab():
    inputs = {"parameters": [{**c.K, "start": "1.2345678 W/(m K)"}, c.Q_FLUX], "result": "derived.T"}
    return c.SLAB, c.page({"action": "spec", "inputs": inputs}), c.SLAB_CSV


def _slab_no_sigma():
    """σ not given (t, s²; G2 B1), on the slab with two rows at one place (G2 B3: probes 2 and 3 both at 10 mm)."""
    doc, spec, _csv = _same_place()
    values = c.slab_rows(0)
    values[3] = c.exact_temperature(0.010) + 0.03
    return doc, spec, c.csv_text(values, sigmas=None)


def _slab_bound():
    q = {**c.Q_FLUX, "upper": "1.5e4 W/m^2", "start": "1e4 W/m^2"}
    return c.SLAB, {"parameters": [{**c.K, "start": "2 W/(m K)"}, q], "data": {"result": "derived.T"}}, c.SLAB_CSV


def _slab_fine():
    doc = copy.deepcopy(c.SLAB)
    doc["mesh"]["element_size"] = "0.5 mm"
    return doc, c.NEAR_SPEC, c.SLAB_CSV


def _held():
    doc = copy.deepcopy(c.SLAB)
    doc["physics"]["heat"]["prescribed_temperature"] = {"left": "300 K", "right": "300 K"}
    del doc["physics"]["heat"]["inward_heat_flux"]
    source = {"name": "Q", "path": "physics.heat.heat_source_density", "lower": "1e5 W/m^3", "upper": "1e7 W/m^3",
              "start": "5e5 W/m^3"}
    values = [300 + 1e6 * (x * 1e-3) * (0.02 - x * 1e-3) / 4 for x in c.XS]
    return doc, {"parameters": [source, c.K], "data": {"result": "derived.T"}}, c.csv_text(values)


def _withheld_and_conditional():
    """Q and k not determined (both faces at 300 K, a source), the left temperature conditional on them."""
    doc, spec, csv = _held()
    left = {"name": "TL", "path": "physics.heat.prescribed_temperature.left", "lower": "250 K", "upper": "350 K",
            "start": "310 K"}
    return doc, {**spec, "parameters": [*spec["parameters"], left]}, csv


def _no_source():
    """The slab's data (with its source) fitted by the same document without a source."""
    doc = copy.deepcopy(c.SLAB)
    del doc["physics"]["heat"]["heat_source_density"]
    return doc, c.NEAR_SPEC, c.SLAB_CSV


def _reaches():
    """q's upper bound 1.5 standard errors above its F1-doc estimate (19949.45 W/m^2, SE 67.88; amendment 1d)."""
    q = {**c.Q_FLUX, "upper": "2.0051e4 W/m^2", "start": "1e4 W/m^2"}
    return c.SLAB, {"parameters": [c.K, q], "data": {"result": "derived.T"}}, c.SLAB_CSV


def _off_segment():
    doc = copy.deepcopy(c.SLAB)
    doc["results"]["derived"][0]["points"][2] = ["10 mm", "1.5 mm"]
    return doc, c.NEAR_SPEC, c.SLAB_CSV


def _same_place():
    doc = copy.deepcopy(c.SLAB)
    doc["results"]["derived"][0]["points"][3] = ["10 mm", "1 mm"]
    values = c.slab_rows(0)
    values[3] = c.exact_temperature(0.010) + 0.03
    return doc, c.NEAR_SPEC, c.csv_text(values)


def _units():
    """Rows in K, degC and mK (G14), on the slab with one probe point off the segment (G2 B3: the rows view)."""
    doc = _off_segment()[0]
    values = c.slab_rows(0)
    texts = [values[0], values[1] - 273.15, values[2] * 1e3, values[3], values[4] - 273.15]
    return doc, c.NEAR_SPEC, c.csv_text(texts, units=["K", "degC", "mK", "K", "degC"],
                                           sigmas=[0.05, 0.05, 50.0, 0.05, 0.05])


CASES = {"slab": _slab, "no_sigma": _slab_no_sigma, "bound": _slab_bound, "fine": _slab_fine,
         "bar": lambda: (c.BAR, c.BAR_SPEC, c.BAR_CSV),
         "not_converged": lambda: (c.SLAB, {**c.SLAB_SPEC, "max_evaluations": 3}, c.SLAB_CSV),
         "run_failed": lambda: (c.SLAB, {**c.SLAB_SPEC, "max_nodes": 10}, c.SLAB_CSV),
         "withheld": _withheld_and_conditional, "no_source": _no_source, "reaches": _reaches, "units": _units}


# -- G1 ----------------------------------------------------------------------------------------------

@pytest.mark.parametrize("name", ["slab", "bar", "not_converged", "run_failed"])
def test_g1_the_record_is_simcase_fit_bit_for_bit(client, name, tmp_path):
    doc, spec, csv, status, record = routed(client, name)
    assert status["status"] == "done", status
    (tmp_path / "data.csv").write_text(csv, encoding="utf-8", newline="")
    sent = copy.deepcopy(spec)
    sent["data"] = {**sent.get("data", {}), "csv": str(tmp_path / "data.csv")}
    if "max_evaluations" not in sent:
        sent["max_evaluations"] = min(100 * (len(sent["parameters"]) + 1), fit_runs.MAX_EVALUATIONS)
    direct = fit(sent, model=doc)
    assert c.hexed(c.without_timings(record["fit"])) == c.hexed(c.without_timings(direct.as_dict()))
    assert record["fit"]["status"] == {"slab": "converged", "bar": "converged", "not_converged": "not_converged",
                                       "run_failed": "run_failed"}[name]
    if direct.document is not None:
        direct.save(tmp_path / "out")
        assert record["fitted_document"] == json.loads((tmp_path / "out" / "model.json").read_text(encoding="utf-8"))
    else:
        assert record["fitted_document"] is None
    assert record["csv_text"] == csv and record["spec"]["data"]["csv"] == "data.csv"
    if name == "slab":                    # the start as typed reached the fit (S1: no rounding by the page)
        assert record["spec"]["parameters"][0]["start"] == "1.2345678 W/(m K)"
        assert record["fit"]["history"][0]["values"]["k"] == 1.2345678


# -- G2 ----------------------------------------------------------------------------------------------

def _summary(doc):
    import tempfile
    result = run(Document.from_dict(doc), verbose=False)
    with tempfile.TemporaryDirectory() as folder:
        result.save(Path(folder) / "r")
        return json.loads((Path(folder) / "r" / "summary.json").read_text(encoding="utf-8"))


def _own_band(record):
    """This test's own band: forward differences of simcase.run on its own curve document, q sqrt(g C g^T)."""
    fitted = copy.deepcopy(record["fitted_document"])
    curve = record["curve"]
    (ax, ay), (ux, uy) = curve["x"]["line"]["start_m"], curve["x"]["line"]["direction"]
    assert (ax, ay) == (0.002, 0.001) and (ux, uy) == (1.0, 0.0)
    xs = [ax + x * 1e-3 for x in curve["x"]["values"]]      # the distance in mm from (2 mm, 1 mm), along x
    fitted["results"]["derived"].append({"name": "own", "type": "probe", "field": "temperature",
                                         "points": [[f"{x!r} m", "0.001 m"] for x in xs]})
    f = record["fit"]
    spec = {p["name"]: p for p in record["spec"]["parameters"]}
    entries = [p for p in f["parameters"] if p["at_bound"] is None]
    h = f["jacobian"]["step"]
    from physmat import units

    def si(text):
        return float(units.convert(text, "thermal_conductivity" if "(m K)" in text else "heat_flux").value)

    def at(values):
        doc = copy.deepcopy(fitted)
        for p in f["parameters"]:
            text = f"{values[p['name']]!r} {p['unit']}"
            node = doc
            *head, last = p["path"].split(".")
            for key in head:
                node = node[key]
            node[last] = text
        return np.array(_summary(doc)["derived"]["own"]["value"])
    # The fit's own point: its scaled optimum u (the history's run at the fitted values) and u + h in the scaled box,
    # each SI value lower + u (upper - lower) exactly, written as the float it is (the fit's text reads back as it).
    theta = {p["name"]: p["value_si"] for p in f["parameters"]}
    u = next(r["scaled"] for r in f["history"] if r["values"] == theta)
    names = [p["name"] for p in f["parameters"]]
    f0 = at(theta)
    cols = []
    for p in entries:
        j = names.index(p["name"])
        lower, upper = Fraction(si(spec[p["name"]]["lower"])), Fraction(si(spec[p["name"]]["upper"]))
        moved = u[j] + h if u[j] + h <= 1.0 else u[j] - h        # forward; a step out of the box turns round
        value = float(lower + Fraction(moved) * (upper - lower))
        cols.append((at({**theta, p["name"]: value}) - f0) / ((moved - u[j]) * float(upper - lower)))
    g = np.column_stack(cols)
    idx = [i for i, p in enumerate(f["parameters"]) if p["at_bound"] is None]
    C = np.array([[f["covariance"][a][b] for b in idx] for a in idx])
    return f["quantile"] * np.sqrt(np.einsum("ij,jk,ik->i", g, C, g)), f0


@pytest.mark.parametrize("name", ["slab", "no_sigma", "bound"])
def test_g2_b1_the_band_is_wired_to_the_fit(client, name):
    _doc, _spec, _csv, status, record = routed(client, name)
    assert status["status"] == "done" and record["fit"]["status"] == "converged", record["fit"]["message"]
    band = record["curve"]["band"]
    assert band is not None, record["curve"]["band_reason"]
    own, f0 = _own_band(record)
    page = np.array(band["half_width"])
    error = float(np.max(np.abs(page - own) / np.abs(own)))
    print(f"G2 B1 {name}: largest relative difference {error:.3e}")
    assert error <= 1e-9
    assert np.max(np.abs(np.array(record["curve"]["model"]["values"]) - f0) / np.abs(f0)) <= 1e-12
    if name == "no_sigma":
        assert record["fit"]["sigma"] == "estimated" and record["fit"]["scale"] is not None
        assert record["fit"]["quantile"] == pytest.approx(3.182446305284263, rel=1e-12)   # t with 3 dof
    if name == "bound":
        assert record["fit"]["conditional_on"] == ["q"] and band["conditional_on"] == ["q"] and band["free"] == ["k"]
        text = c.page({"action": "view", "record": record})["band"]
        assert "conditional on q held at the bound" in text


def _b2_error(record):
    f = record["fit"]
    p = {e["name"]: e for e in f["parameters"]}
    k, q = p["k"]["value_si"], p["q"]["value_si"]
    x = record["curve"]["x"]["line"]["start_m"][0] + np.array(record["curve"]["x"]["values"]) * 1e-3
    rise = (c.Q_SOURCE * c.L + q) * x - c.Q_SOURCE * x ** 2 / 2
    g = np.column_stack([-rise / k ** 2, x / k])
    names = [e["name"] for e in f["parameters"]]
    order = [names.index("k"), names.index("q")]
    C = np.array([[f["covariance"][a][b] for b in order] for a in order])
    exact = f["quantile"] * np.sqrt(np.einsum("ij,jk,ik->i", g, C, g))
    return float(np.max(np.abs(np.array(record["curve"]["band"]["half_width"]) - exact) / exact))


def test_g2_b2_the_band_against_the_closed_form_at_two_element_sizes(client):
    coarse = _b2_error(routed(client, "slab")[4])
    fine = _b2_error(routed(client, "fine")[4])
    print(f"G2 B2: band error {coarse:.3e} at 1 mm, {fine:.3e} at 0.5 mm")
    assert coarse <= 0.02 and fine <= 0.02 and fine <= coarse


def test_g2_b3_the_curve_at_the_rows_is_the_fit_and_the_segment_cases(client):
    record = routed(client, "slab")[4]
    at_rows = np.array(record["curve"]["at_rows"])
    model = np.array([r["model"] for r in record["fit"]["residuals"]])
    error = float(np.max(np.abs(at_rows - model) / np.abs(model)))
    print(f"G2 B3: the curve at the rows against the fit's model: {error:.3e}")
    assert record["curve"]["view"] == "segment" and error <= 1e-12
    assert record["curve"]["rows_x"] == [0.0, 4.0, 8.0, 12.0, 16.0] and len(record["curve"]["x"]["values"]) == 101
    off = routed(client, "units")[4]                 # one probe off the segment (and rows in K, degC, mK)
    assert off["curve"]["view"] == "rows" and off["curve"]["at_rows"] is None and off["curve"]["runs"] == 0
    assert off["curve"]["band"] is not None          # the rows view's band from the fit's own runs
    same = routed(client, "no_sigma")[4]             # probes 2 and 3 at one place (and σ not given)
    assert same["curve"]["view"] == "segment" and same["curve"]["rows_x"][2] == same["curve"]["rows_x"][3] == 8.0
    assert same["curve"]["x"]["values"] == record["curve"]["x"]["values"]


# -- G3 ----------------------------------------------------------------------------------------------

def checked(client, doc=c.SLAB, spec=c.SLAB_SPEC, csv=c.SLAB_CSV):
    reply = client.post("/api/fit/check", json=c.body(doc, spec, csv))
    assert reply.status_code == 200, reply.text
    return reply.json()


def _padded(total: int) -> bytes:
    head = b"name,value,unit,sigma\n"
    rows = [f"T{i},{300 + i},K,0.05\n".encode() for i in range(5)]
    text = head + b"".join(rows)
    pad = total - len(text)
    for i in range(5):                   # spread over the rows: one CSV field holds at most 131,072 characters
        share = pad // 5 + (1 if i < pad % 5 else 0)
        rows[i] = rows[i].replace(f"T{i},".encode(), f"T{i}".encode() + b"x" * share + b",")
    out = head + b"".join(rows)
    assert len(out) == total
    return out


def test_g3_the_csv_limits_and_encoding(client):
    assert checked(client, csv=_padded(fit_runs.MAX_CSV_BYTES))["ok"]
    over = checked(client, csv=_padded(fit_runs.MAX_CSV_BYTES + 1))
    assert (over["ok"], over["code"], over["path"]) == (False, "E-DOMAIN", "data.csv")
    rows = "name,value,unit,sigma\n" + "".join(f"T{i},300,K,0.05\n" for i in range(2000))
    assert checked(client, csv=rows)["ok"]
    many = checked(client, csv=rows + "T2000,300,K,0.05\n")
    assert (many["code"], many["path"]) == ("E-DOMAIN", "data.csv")
    latin = checked(client, csv=c.SLAB_CSV.encode("utf-8").replace(b"T1", b"T\xe9"))
    assert (latin["code"], latin["path"]) == ("E-CONTRACT", "data.csv") and "not UTF-8" in latin["detail"]
    assert checked(client, csv=b"\xef\xbb\xbf" + c.SLAB_CSV.encode("utf-8"))["ok"]


@pytest.mark.parametrize("csv, path, line", [
    ("name,value,unit,sigma\nT0,abc,K,0.05\nT1,300,K,0.05\n", "data.csv[0]", 2),
    ("name,value,unit,sigma\nT0,300,K,0.05\nT1,301,K,-1\n", "data[1].sigma", 3),
    ("name,value,unit,sigma\nT0,300,K,0.05\nT1,301,K,\n", "data[1].sigma", 3),
    ("name,value,unit,sigma\nT0,300,K,0.05\nT0,301,K,0.05\n", "data[1].name", 3),
    ("name,value,unit,sigma\nT0,300,K,0.05\n", "data", None),
    ("name,value,unit,sigma\nT0,300,K,0.05,extra\nT1,301,K,0.05\n", "data.csv[0]", 2),
    ("name,value,unit,sigma\nT0,300,K,0.05\nT1\n", "data.csv[1]", 3),
    ("name,value,unit,sigma\nT0,300,K,0.05\n\nT1,abc,K,0.05\n", "data.csv[1]", 4),
    ("name,value,unit,sigma\n\nT0,300,K,0.05\nT1,301,K,-1\n", "data[1].sigma", 4),
])
def test_g3_each_fit_row_refusal_keeps_the_fit_path_and_adds_the_line(client, csv, path, line):
    answer = checked(client, csv=csv)
    assert (answer["ok"], answer["code"], answer["path"], answer.get("line")) == (False, "E-CONTRACT", path, line), answer


def test_g3_a_csv_row_without_a_result_is_refused(client):
    answer = checked(client, spec={**c.SLAB_SPEC, "data": {}})
    assert (answer["code"], answer["path"], answer["line"]) == ("E-CONTRACT", "data.csv[0]", 2)
    assert "has no result" in answer["detail"]


@pytest.mark.parametrize("change, code, path", [
    (lambda s: s["parameters"].append({"name": "L", "path": "geometry.domain.xmax", "lower": "10 mm",
                                       "upper": "30 mm"}), "E-CONTRACT", "parameters[2].path"),
    (lambda s: s.update(parameters=[{**c.K, "name": f"k{i}"} for i in range(5)]), "E-DOMAIN", "parameters"),
    (lambda s: s.update(max_evaluations=401), "E-DOMAIN", "max_evaluations"),
    (lambda s: s.update(starts={"count": 5, "seed": 0}), "E-DOMAIN", "starts.count"),
    (lambda s: s.update(max_nodes=50_001), "E-DOMAIN", "max_nodes"),
    (lambda s: s.update(max_nodes=None), "E-DOMAIN", "max_nodes"),
    (lambda s: s.update(workers=2), "E-CONTRACT", "workers"),
])
def test_g3_spec_refusals_and_caps(client, change, code, path):
    spec = copy.deepcopy(c.SLAB_SPEC)
    change(spec)
    answer = checked(client, spec=spec)
    assert (answer["ok"], answer["code"], answer["path"]) == (False, code, path), answer
    if path == "parameters[2].path":
        assert "remeshes" in answer["detail"]


def test_g3_the_geometry_leaves_are_listed_with_the_fit_refusal_and_another_kind_is_refused(client):
    answer = client.post("/api/fit/check", json={"doc": c.SLAB}).json()
    byp = {leaf["path"]: leaf for leaf in answer["leaves"]}
    assert byp["materials.wall.thermal_conductivity"]["accepted"] and byp["materials.wall.thermal_conductivity"]["si_unit"] == "W/(m K)"
    xmax = byp["geometry.domain.xmax"]
    assert not xmax["accepted"] and xmax["refusal"]["code"] == "E-CONTRACT" and "remeshes" in xmax["refusal"]["detail"]
    other = copy.deepcopy(c.SLAB)
    other["physics"]["heat"]["type"] = "thermal.transient2d"
    refused = client.post("/api/fit/check", json={"doc": other}).json()
    assert (refused["ok"], refused["code"], refused["path"]) == (False, "E-CONTRACT", "physics")
    assert "thermal.steady2d and mechanics.elasticity2d" in refused["detail"]
    reply = client.post("/api/fit/run", json=c.body(other, c.SLAB_SPEC, c.SLAB_CSV))
    assert reply.status_code == 400 and reply.json()["path"] == "physics"


# -- G4 ----------------------------------------------------------------------------------------------

def test_g4_cancel_during_a_jacobian_ends_the_child_and_keeps_nothing(client, tmp_path, monkeypatch):
    """Cancel ends the child within 2 s, keeps no record and leaves no temp folder; the next fit runs."""
    import tempfile
    monkeypatch.setenv("TMPDIR", str(tmp_path))
    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
    doc = copy.deepcopy(c.SLAB)
    doc["mesh"]["element_size"] = "0.1 mm"
    reply = client.post("/api/fit/run", json=c.body(doc, c.SLAB_SPEC, c.SLAB_CSV))
    run_id = reply.json()["run"]
    start = time.monotonic()
    while client.get(f"/api/fit/runs/{run_id}").json()["runs"] < 2:     # run 0 done: the first Jacobian has begun
        assert time.monotonic() - start < 120
        time.sleep(0.02)
    first = time.monotonic() - start
    asked = time.monotonic()
    answer = client.post(f"/api/fit/runs/{run_id}/cancel").json()
    process = fit_runs.runs.get(run_id).process
    while process.is_alive() and time.monotonic() - asked < 5:
        time.sleep(0.01)
    gone = time.monotonic() - asked
    print(f"G4: two runs after {first:.2f} s; the child gone {gone:.3f} s after Cancel")
    assert answer["status"] == "cancelled" and not process.is_alive() and gone <= 2.0
    assert client.get(f"/api/fit/runs/{run_id}").json()["status"] == "cancelled"
    assert client.get(f"/api/fit/runs/{run_id}/record").status_code == 409
    while list(tmp_path.glob("studio-fit-*")) and time.monotonic() - asked < 10:
        time.sleep(0.05)
    assert list(tmp_path.glob("studio-fit-*")) == []                       # Cancel leaves no temp folder
    if "units" in _ROUTED:                                                 # the next fit: G14's, shared when unrun
        status, record = c.route(client, c.BAR, c.BAR_SPEC, c.BAR_CSV)
    else:
        status, record = routed(client, "units")[3:]
    assert status["status"] == "done" and record["fit"]["status"] == "converged"


def test_g4_a_server_exiting_mid_fit_ends_the_child_and_deletes_its_folder(tmp_path):
    """A server process that exits while a fit runs: the exit hook ends the child and deletes the run's folder
    (the waiting thread that deletes it after the child's answer dies with the process)."""
    script = tmp_path / "exiting.py"
    work = tmp_path / "work"
    work.mkdir()
    script.write_text(
        "import json, sys, tempfile, time\n"
        "if __name__ == '__main__':\n"
        "    tempfile.tempdir = sys.argv[2]\n"
        "    sys.path.insert(0, sys.argv[1])\n"
        "    import studio_fit_cases as c\n"
        "    from simcase.studio import fit_runs\n"
        "    doc = dict(c.SLAB, mesh=dict(c.SLAB['mesh'], element_size='0.1 mm'))\n"
        "    b = c.body(doc, c.SLAB_SPEC, c.SLAB_CSV)\n"
        "    run = fit_runs.runs.start(b['doc'], b['spec'], b['csv'])['run']\n"
        "    start = time.monotonic()\n"
        "    while fit_runs.runs.get(run).runs < 2 and time.monotonic() - start < 120:\n"
        "        time.sleep(0.02)\n"
        "    r = fit_runs.runs.get(run)\n"
        "    print(json.dumps({'folder': r.folder, 'pid': r.process.pid, 'status': r.status}), flush=True)\n",
        encoding="utf-8")
    out = subprocess.run([sys.executable, str(script), str(Path(__file__).resolve().parent), str(work)],
                         capture_output=True, text=True, timeout=180)
    assert out.returncode == 0, out.stderr
    seen = json.loads(out.stdout.strip().splitlines()[-1])
    assert seen["status"] == "running" and Path(seen["folder"]).parent == work    # it exited mid-fit
    assert list(work.glob("studio-fit-*")) == []
    import os
    try:
        os.kill(seen["pid"], 0)
        alive = True
    except OSError:
        alive = False
    assert not alive


# -- G5, G7, G12a, G14: the page module on the records -------------------------------------------------

def test_g5_a_session_reopens_with_its_records_byte_for_byte(client):
    good, stopped = routed(client, "slab")[4], routed(client, "not_converged")[4]
    answer = c.page({"action": "session", "document": c.SLAB, "spec": c.SLAB_SPEC, "csvText": c.SLAB_CSV,
                     "runs": [good, stopped]})
    sent = [c.page({"action": "view", "record": r}) for r in (good, stopped)]
    assert answer["csvText"] == c.SLAB_CSV
    assert [json.loads(t) for t in answer["records"]] == [good, stopped]
    assert answer["views"] == sent


def test_g7_the_statuses_are_shown_as_such(client):
    stopped = c.page({"action": "view", "record": routed(client, "not_converged")[4]})
    assert stopped["status"]["text"] == "not converged" and not stopped["status"]["intervals"]
    assert all(r["interval"] is None for r in stopped["rows"]) and "data-fit-no-curve" in stopped["svg"]
    assert "budget" in stopped["status"]["message"]
    failed = routed(client, "run_failed")[4]
    shown = c.page({"action": "view", "record": failed})
    assert shown["status"]["text"] == "run failed" and shown["status"]["message"] == failed["fit"]["message"]
    assert "MeshLimitError" in failed["fit"]["message"] and failed["curve"] is None and "data-fit-no-curve" in shown["svg"]
    bound = c.page({"action": "view", "record": routed(client, "bound")[4]})
    q = next(r for r in bound["rows"] if r["name"] == "q")
    assert [f["flag"] for f in q["flags"]] == ["at the upper bound"] and q["interval"] is None
    assert "data-fit-band" in bound["svg"]
    held = routed(client, "withheld")[4]                 # Q and k not determined (and TL conditional on them; G8 b)
    shown = c.page({"action": "view", "record": held})
    flags = {r["name"]: [f["flag"] for f in r["flags"]] for r in shown["rows"]}
    print("G7 held pair:", flags, held["fit"]["singular_values"])
    assert any("not determined" in f or "not determined within the bounds" in f for v in flags.values() for f in v)
    assert held["curve"]["band"] is None and shown["bandReason"]["key"] == "band_none_not_determined"
    assert "data-fit-band" not in shown["svg"]


@pytest.mark.parametrize("name", ["slab", "bound", "no_sigma"])
def test_g12a_the_residuals_drawn_are_data_minus_model(client, name):
    record = routed(client, name)[4]
    drawn = c.page({"action": "plot", "record": record})
    rows = record["fit"]["residuals"]
    scale = max(abs(r["data"]) for r in rows)
    for got, row in zip(drawn["rows"], rows):
        assert abs(got["residual"] - (row["data"] - row["model"])) <= 1e-12 * scale


def test_g14_the_error_bars_in_si_for_rows_in_k_degc_and_mk(client):
    record = routed(client, "units")[4]
    drawn = c.page({"action": "plot", "record": record})["rows"]
    values = c.slab_rows(0)
    sigma = [0.05, 0.05, 0.05, 0.05, 0.05]
    want = [values[0], (values[1] - 273.15) + 273.15, values[2] * 1e3 / 1e3, values[3], (values[4] - 273.15) + 273.15]
    for got, v, s in zip(drawn, want, sigma):
        assert abs(got["data"] - v) <= 1e-12 * abs(v) and abs(got["sigma"] - s) <= 1e-12 * s, (got, v, s)


# -- G8, G12b: the fit's amendment 2 on the page -------------------------------------------------------

def _conditional(view):
    return {r["name"]: (r["conditional"] or {}).get("text") for r in view["rows"]}


def row_interval(shown, name):
    return next(r for r in shown["rows"] if r["name"] == name)["interval"]


def test_g8_the_conditional_flag_beside_the_interval_it_qualifies(client):
    bound = routed(client, "bound")[4]
    shown = c.page({"action": "view", "record": bound})
    k = next(p for p in bound["fit"]["parameters"] if p["name"] == "k")
    assert k["conditional_on"] == ["q"] and "conditional on q" in k["flags"]
    assert _conditional(shown) == {"k": "conditional on q", "q": None}
    row = {r["name"]: r for r in shown["rows"]}
    assert row["k"]["interval"] is not None and row["q"]["interval"] is None
    assert "conditional on q" not in [f["flag"] for f in row["k"]["flags"]]      # once, beside the interval
    withheld = routed(client, "withheld")[4]
    shown = c.page({"action": "view", "record": withheld})
    flags = {r["name"]: [f["flag"] for f in r["flags"]] for r in shown["rows"]}
    print("G8 (b):", flags, _conditional(shown))
    assert flags["Q"] == ["not determined"] and flags["k"] == ["not determined"]
    # since fit amendment 5e only the dropped direction of Q and k is held, so TL's interval is not conditional on
    # them (it was "conditional on Q, k")
    assert _conditional(shown) == {"Q": None, "k": None, "TL": None}
    assert row_interval(shown, "TL") is not None
    rows = {r["name"]: r for r in shown["rows"]}
    assert rows["Q"]["interval"] is None and rows["k"]["interval"] is None and rows["TL"]["interval"] is not None
    plain = c.page({"action": "view", "record": routed(client, "slab")[4]})
    assert set(_conditional(plain).values()) == {None}
    for record, view in ((bound, c.page({"action": "view", "record": bound})), (routed(client, "slab")[4], plain)):
        ident = record["fit"]["identifiability"]
        assert f"ratio: {ident['ratio']!r}" in view["identifiability"]
        assert f"threshold: {ident['threshold']!r}" in view["identifiability"]


def test_g12b_the_goodness_of_fit_and_the_misfit_sentence_as_the_fit_gives_them(client):
    misfit = "the residuals are larger than sigma explains; the intervals assume that the model is right"
    wrong = routed(client, "no_source")[4]
    shown = c.page({"action": "view", "record": wrong})
    g = wrong["fit"]["goodness_of_fit"]
    print("G12b no source:", g)
    assert g["probability"] < 0.01 and misfit in [line.strip() for line in wrong["report"].splitlines()]
    assert shown["misfit"] == misfit
    good = routed(client, "slab")[4]
    plain = c.page({"action": "view", "record": good})
    assert plain["misfit"] is None and misfit not in good["report"]
    gg = good["fit"]["goodness_of_fit"]

    chi, reduced, p = c.page({"action": "format", "values": [gg["chi_square"], gg["reduced_chi_square"],
                                                             gg["probability"]]})
    assert plain["goodness"] == [f"χ² = {chi} with {gg['dof']} degree(s) of freedom; reduced χ² = "
                                 f"{reduced}; probability {p}"]
    estimated = c.page({"action": "view", "record": routed(client, "no_sigma")[4]})
    assert len(estimated["goodness"]) == 1 and estimated["goodness"][0].startswith("residual standard deviation s = ")


# -- G15: an interval with an estimate at a bound ------------------------------------------------------

def test_g15_the_fit_says_an_interval_with_an_estimate_at_a_bound_is_not_at_its_level(client):
    bound = routed(client, "bound")[4]
    sentence = "with an estimate at a bound the interval is not a 95 % one"
    assert bound["fit"]["interval_warning"] == sentence and sentence in [line.strip() for line in bound["report"].splitlines()]
    rows = {r["name"]: r for r in c.page({"action": "view", "record": bound})["rows"]}
    entries = {p["name"]: p for p in bound["fit"]["parameters"]}
    assert rows["k"]["warning"] == entries["k"]["interval_warning"] == sentence and rows["k"]["interval"] is not None
    assert rows["q"]["warning"] is None and rows["q"]["interval"] is None
    plain = c.page({"action": "view", "record": routed(client, "slab")[4]})
    assert routed(client, "slab")[4]["fit"]["interval_warning"] is None
    assert all(r["warning"] is None for r in plain["rows"])


# -- G16: an interval that reaches a bound -------------------------------------------------------------

def test_g16_an_interval_that_reaches_a_bound_is_flagged_beside_it(client):
    record = routed(client, "reaches")[4]
    q = next(p for p in record["fit"]["parameters"] if p["name"] == "q")
    upper = 2.0051e4
    print(f"G16: q = {q['value']!r} W/m^2, SE {q['standard_error']!r}, interval {q['interval']}, flags {q['flags']}, "
          f"interval_reaches {q.get('interval_reaches')}, ({upper} - q) / SE = {(upper - q['value']) / q['standard_error']:.3f}")
    assert record["fit"]["status"] == "converged" and q["at_bound"] is None and q["interval"][1] > upper
    assert "interval reaches the upper bound" in q["flags"]
    rows = {r["name"]: r for r in c.page({"action": "view", "record": record})["rows"]}
    assert [f["flag"] for f in rows["q"]["reach"]] == ["interval reaches the upper bound"]
    assert rows["q"]["reach"][0]["text"] == "interval reaches the upper bound"
    assert "interval reaches the upper bound" not in [f["flag"] for f in rows["q"]["flags"]]
    assert rows["q"]["interval"] is not None
    plain = c.page({"action": "view", "record": routed(client, "slab")[4]})
    assert all(r["reach"] == [] for r in plain["rows"])


# -- G17: a parameter that ended at its bound, in words ------------------------------------------------

def test_g17_a_parameter_at_its_bound_is_named_beside_the_other_intervals(client):
    bound = routed(client, "bound")[4]
    assert next(p for p in bound["fit"]["parameters"] if p["name"] == "q")["flags"][0] == "at the upper bound"
    rows = {r["name"]: r for r in c.page({"action": "view", "record": bound})["rows"]}
    assert rows["k"]["boundNotes"] == ["q ended at its bound; the other intervals hold only if that bound is right."]
    assert rows["q"]["boundNotes"] == []
    plain = c.page({"action": "view", "record": routed(client, "slab")[4]})
    assert all(r["boundNotes"] == [] for r in plain["rows"])



def test_the_page_docs_state_the_fits_at_bound_rule():
    root = Path(__file__).resolve().parents[2] / "docs"
    english = (root / "packages/simcase/studio_fit.md").read_text(encoding="utf-8")       # docs pages, not package files
    korean = (root / "locales/ko/pages/packages/simcase/studio_fit.md").read_text(encoding="utf-8")
    assert "within one standard error" not in english and "표준오차 하나 이내" not in korean
    assert "fit.md#the-uncertainty-at-the-optimum" in english and "fit.md#최적점의-불확도" in korean



def test_fit_runs_uses_only_simcases_public_names():
    import types
    import simcase
    from simcase.studio import fit_runs as module
    own = set(vars(module))
    for value in list(vars(module).values()):
        if isinstance(value, type) and value.__module__ == module.__name__:
            own.update(vars(value))                   # its own methods and attributes (self._prune)

    def codes(code):
        yield code
        for const in code.co_consts:
            if isinstance(const, types.CodeType):
                yield from codes(const)
    found = set()
    for value in list(vars(module).values()):
        if getattr(value, "__module__", None) != module.__name__:
            continue                                  # only what fit_runs defines, not what it imports
        code = getattr(value, "__code__", None)
        if code is None and isinstance(value, type):
            for member in vars(value).values():
                if getattr(member, "__code__", None) is not None:
                    for c in codes(member.__code__):
                        found.update(c.co_names)
        elif code is not None:
            for c in codes(code):
                found.update(c.co_names)
    modules = sorted(n for n in found if n.startswith("simcase."))
    private = sorted(n for n in found if n.startswith("_") and not n.startswith("__") and n not in own)
    submodules = sorted(found & {"parameter_fit", "optimization", "uncertainty_analysis", "sweep", "points"})
    assert modules == [] and private == [] and submodules == [], (modules, private, submodules)
    used = {n for n in found if n in simcase.__all__}
    assert {"fit", "fit_check", "fit_parameter", "fit_difference_points", "fit_read"} <= used | set(simcase.__all__)



def test_the_running_fit_is_given_by_its_route(client):
    doc = copy.deepcopy(c.SLAB)
    doc["mesh"]["element_size"] = "0.1 mm"
    run_id = client.post("/api/fit/run", json=c.body(doc, c.SLAB_SPEC, c.SLAB_CSV)).json()["run"]
    running = client.get("/api/fit/running")
    assert running.status_code == 200, running.text
    body = running.json()
    assert body["run"] == run_id and body["status"] == "running" and body["document"] == doc
    assert body["csv_text"] == c.SLAB_CSV and body["spec"]["parameters"]
    client.post(f"/api/fit/runs/{run_id}/cancel")
    assert client.get("/api/fit/running").json() == {"run": None}


# -- F23 on the page (fit amendment 5): a run warning beside the interval, and strict ------------------------------

RUBBER = {"openphysics": "0.3", "name": "cantilever",
          "geometry": {"length_unit": "mm", "depth": None, "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 2},
                       "background": {"material": "rubber"}},
          "materials": {"rubber": {"youngs_modulus": "10 MPa", "poisson_ratio": 0.495}},
          "physics": {"beam": {"type": "mechanics.elasticity2d", "plane": "strain",
                               "prescribed_displacement": {"left": {"x": "0 mm", "y": "0 mm"}},
                               "traction": {"right": ["0 Pa", "1e4 Pa"]}}},
          "mesh": {"element_size": "2 mm"}}
RUBBER_SPEC = {"parameters": [{"name": "E", "path": "materials.rubber.youngs_modulus", "lower": "1 MPa",
                               "upper": "30 MPa", "start": "5 MPa"}], "data": {}}


def _rubber_csv():
    summary = _summary(RUBBER)["balance"]
    u, w = summary["maximum_displacement"], summary["strain_energy_per_depth"]
    return ("name,value,unit,sigma,result\n"
            f"u,{u['value']!r},{u['unit']},{0.01 * u['value']!r},balance.maximum_displacement\n"
            f"W,{w['value']!r},{w['unit']},{0.01 * w['value']!r},balance.strain_energy_per_depth\n")


def test_f23_page_the_record_carries_the_run_warning_and_the_page_shows_it_beside_the_interval(client):
    csv = _rubber_csv()
    status, record = c.route(client, RUBBER, RUBBER_SPEC, csv)
    assert status["status"] == "done" and record["fit"]["status"] == "converged"
    (w,) = [w for w in record["fit"]["run_warnings"] if w["code"] == "W-MAGNITUDE"]
    assert w["acknowledged"] is None and w["last_run"] is True
    # the P1 runs also raise W-P1-LOCKING (stiff linear triangles), a warning of the run
    words = "unacknowledged in the last run: W-MAGNITUDE, W-P1-LOCKING"
    assert record["fit"]["interval_note"] and words in record["report"]
    shown = c.page({"action": "view", "record": record})
    assert shown["rows"][0]["runWarning"] == words
    assert any("W-MAGNITUDE" in line for line in shown["warnings"]) and shown["note"] == record["fit"]["interval_note"]


def test_f23_page_strict_finishes_the_fit_and_shows_the_refusal_beside_it(client):
    # S3 (fit amendment 6): strict ran nothing before; now the record holds the finished result and the refusal
    plain_status, plain = c.route(client, RUBBER, RUBBER_SPEC, _rubber_csv())
    status, record = c.route(client, RUBBER, {**RUBBER_SPEC, "strict": True}, _rubber_csv())
    assert status["status"] == "done" and record["fit"]["status"] == "converged", status
    assert record["fit"]["evaluations"] == plain["fit"]["evaluations"] and status["runs"] == plain_status["runs"]
    refusal = record["strict_refusal"]
    assert refusal["code"] == "E-FIT-STRICT" and refusal["path"] == "materials.rubber.poisson_ratio"
    assert "W-MAGNITUDE" in refusal["detail"] and "the fit finished" in refusal["detail"]
    assert "strict_refusal" not in plain
    shown = c.page({"action": "view", "record": record})
    assert shown["strict"][0] == refusal["detail"] and "E-FIT-STRICT" in shown["strict"]
    assert c.page({"action": "view", "record": plain})["strict"] is None
    reply = client.post("/api/fit/check", json=c.body(RUBBER, {**RUBBER_SPEC, "strict": "yes"}, _rubber_csv()))
    assert reply.json()["ok"] is False and reply.json()["path"] == "strict", reply.text


# -- F26 (b) on the page (fit amendment 5b): the review's ratio case through the routes -----------------------------

RATIO_POINTS = [(4, 4), (6, 10), (8, 7), (10, 2), (10, 16), (12, 12), (14, 9), (16, 5)]


def _ratio_doc(kh, ki, size="2 mm"):
    return {"openphysics": "0.3", "name": "inc",
            "geometry": {"length_unit": "mm", "depth": None, "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 20},
                         "background": {"material": "host"},
                         "shapes": [{"name": "inc", "type": "rect", "x": 7, "y": 0, "w": 6, "h": 9, "material": "inc"}]},
            "materials": {"host": {"thermal_conductivity": f"{kh} W/(m K)"},
                          "inc": {"thermal_conductivity": f"{ki} W/(m K)"}},
            "physics": {"heat": {"type": "thermal.steady2d",
                                 "prescribed_temperature": {"left": "400 K", "right": "300 K"}}},
            "mesh": {"element_size": size},
            "results": {"derived": [{"name": "T", "type": "probe", "field": "temperature",
                                     "points": [[f"{x} mm", f"{y} mm"] for x, y in RATIO_POINTS]}]}}


def _ratio_case(start, size="2 mm"):
    import numpy as np
    y = np.round(np.array(_summary(_ratio_doc(1, 0.2, size))["derived"]["T"]["value"]), 2)
    csv = "name,value,unit\n" + "".join(f"T{i},{v},K\n" for i, v in enumerate(y))
    spec = {"parameters": [{"name": n, "path": f"materials.{m}.thermal_conductivity", "lower": "0.01 W/(m K)",
                            "upper": "400 W/(m K)", "start": f"{v} W/(m K)"}
                           for n, m, v in (("kh", "host", start[0]), ("ki", "inc", start[1]))],
            "jacobian": {"scheme": "central"}, "data": {"result": "derived.T"}}
    return _ratio_doc(1, 0.2, size), spec, csv


def _check_ratio(client, start, size="2 mm"):
    doc, spec, csv = _ratio_case(start, size)
    status, record = c.route(client, doc, spec, csv)
    assert status["status"] == "done", status
    assert all(p["interval"] is None for p in record["fit"]["parameters"]), record["fit"]["parameters"]
    assert not record["curve"]["band"]


def test_f26b_page_the_reviews_ratio_case_gives_no_interval_and_no_band(client):
    _check_ratio(client, (0.1, 0.1))


@pytest.mark.slow
@pytest.mark.parametrize("start", [(1, 0.1), (0.5, 0.5), (2, 2), (10, 1), (0.2, 0.1), (30, 30)])
def test_f26b_page_the_reviews_ratio_case_from_every_start(client, start):
    # the six other starts on a 4 mm mesh since amendment 5f (the review's own 2 mm runs by default); on 9f6238c8 the
    # 4 mm case gives intervals too: k_h 0.502 [0.461, 0.544] from (0.1, 0.1), 0.999 [0.762, 1.235] from (1, 0.1)
    _check_ratio(client, start, "4 mm")
