# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio fit page's line of the points the reader left out (M9).

The slab of studio_fit_cases.py with rows T1 and T3 left out: the record holds the spec's left_out and the CSV as
sent, its fit equals simcase.fit called directly bit for bit, and the page's line (English and Korean), its hollow
markers and its saved file come from that record alone; a fit with nothing left out says so.
"""
from __future__ import annotations

import copy
import hashlib
import json
import re
import sys
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import studio_fit_cases as c  # noqa: E402

from simcase import fit  # noqa: E402
from simcase.studio import app, fit_runs  # noqa: E402

LEFT = [{"row": "T1", "reason": "the probe came loose"}, {"row": "T3", "reason": "outlier"}]
SPEC = {**c.NEAR_SPEC, "left_out": LEFT}
EN = "Points left out (not in the fit): 2 of 5 — T1 (line 3): the probe came loose; T3 (line 5): outlier"
KO = "제외한 점 (맞춤에 쓰지 않음): 5개 중 2개 — T1 (3행): the probe came loose; T3 (5행): outlier"


@pytest.fixture(scope="module")
def client():
    with TestClient(app) as cl:
        yield cl


@pytest.fixture(scope="module")
def left(client):
    status, record = c.route(client, c.SLAB, SPEC, c.SLAB_CSV)
    assert status["status"] == "done", status
    return record


@pytest.fixture(scope="module")
def plain(client):
    status, record = c.route(client, c.SLAB, c.NEAR_SPEC, c.SLAB_CSV)
    assert status["status"] == "done", status
    return record


def test_m9a_the_record_keeps_the_csv_and_the_spec_and_is_the_fit_bit_for_bit(left, tmp_path):
    assert left["spec"]["left_out"] == LEFT
    assert left["csv_text"] == c.SLAB_CSV
    assert left["csv_sha256"] == hashlib.sha256(c.SLAB_CSV.encode("utf-8")).hexdigest()
    (tmp_path / "data.csv").write_text(c.SLAB_CSV, encoding="utf-8", newline="")
    sent = copy.deepcopy(SPEC)
    sent["data"] = {**sent["data"], "csv": str(tmp_path / "data.csv")}
    sent["max_evaluations"] = min(100 * (len(sent["parameters"]) + 1), fit_runs.MAX_EVALUATIONS)
    direct = fit(sent, model=c.SLAB)
    assert c.hexed(c.without_timings(left["fit"])) == c.hexed(c.without_timings(direct.as_dict()))
    assert left["fit"]["format"] == "simcase-fit-v2" and [e["name"] for e in left["fit"]["left_out"]] == ["T1", "T3"]
    assert [p["name"] for p in left["curve"]["left_out"]] == ["T1", "T3"]
    assert all(isinstance(p["x"], float) for p in left["curve"]["left_out"])


def test_m9b_the_line_in_english_and_korean_and_with_nothing_left_out(left, plain):
    assert c.page({"action": "left_out", "record": left, "lang": "en"})["line"] == EN
    assert c.page({"action": "left_out", "record": left, "lang": "ko"})["line"] == KO
    assert plain["fit"]["format"] == "simcase-fit-v1" and "left_out" not in plain["fit"]
    assert c.page({"action": "left_out", "record": plain, "lang": "en"})["line"] == "Points left out: none of 5"
    assert c.page({"action": "left_out", "record": plain, "lang": "ko"})["line"] == "제외한 점: 5개 중 없음"
    report = left["report"].split("\n")
    assert "  left out: 2 of 5 points (not in the fit): T1 (line 3): the probe came loose; T3 (line 5): outlier" in report


def test_m9c_the_plot_draws_the_points_left_out_hollow_and_not_in_the_residuals(left, plain):
    svg = c.page({"action": "left_out", "record": left})["svg"]
    assert len(re.findall(r'data-fit-left-out="\d+"', svg)) == 2
    assert "T1: left out: the probe came loose" in svg and "T3: left out: outlier" in svg
    assert len(re.findall(r'data-fit-residual="\d+"', svg)) == 3
    assert len(re.findall(r'data-fit-point="\d+"', svg)) == 3
    assert "data-fit-left-out" not in c.page({"action": "left_out", "record": plain})["svg"]


def test_m9d_a_saved_file_reopens_with_the_record_and_its_line(left, plain):
    answer = c.page({"action": "session", "document": c.SLAB, "spec": SPEC, "csvText": c.SLAB_CSV,
                     "runs": [left, plain]})
    assert [json.loads(t) for t in answer["records"]] == [left, plain]
    again = [json.loads(t) for t in answer["records"]]
    assert c.page({"action": "left_out", "record": again[0]})["line"] == EN


@pytest.mark.parametrize("left_out, path, words", [
    ([{"row": "T1", "reason": ""}], "left_out[0].reason", "missing or empty"),
    ([{"row": "T1"}], "left_out[0].reason", "missing or empty"),
    ([{"row": f"T{i}", "reason": "x"} for i in range(5)], "left_out", "leaves every row out"),
    ([{"row": "T9", "reason": "x"}], "left_out[0].row", "not a row"),
])
def test_m9e_a_left_out_list_the_fit_refuses_is_refused_by_the_page(client, left_out, path, words):
    reply = client.post("/api/fit/check", json=c.body(c.SLAB, {**c.NEAR_SPEC, "left_out": left_out}, c.SLAB_CSV))
    answer = reply.json()
    assert (answer["ok"], answer["code"], answer["path"]) == (False, "E-CONTRACT", path), answer
    assert words in answer["detail"]


def test_m9e_the_page_refuses_several_curves(client):
    spec = {**c.NEAR_SPEC, "curves": [{"name": "a", "data": []}]}
    answer = client.post("/api/fit/check", json=c.body(c.SLAB, spec, c.SLAB_CSV)).json()
    assert (answer["ok"], answer["code"], answer["path"]) == (False, "E-CONTRACT", "curves"), answer


def test_m9f_every_left_out_word_has_a_korean_entry(left):
    assert c.page({"action": "left_out", "record": left})["missing"] == []
