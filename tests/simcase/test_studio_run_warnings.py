# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Every Studio run route keeps the warnings of its run (``simcase.studio.run_warnings``).

Until 2026-12-23 the pages ran a document the reader or the solve warned about and said nothing. For each route: a value outside
its usual range is in the record with code, place, sentence and the document's reason; a warning the solve adds is there too;
without a warning the record has no such key. The page side is ``studio_run_warnings.cjs``.
"""
from __future__ import annotations

import copy
import inspect
import json
import re
import time
from pathlib import Path

import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

import simcase  # noqa: E402
import simcase.studio  # noqa: E402
from physmat.units import Diagnostic  # noqa: E402
from simcase import Document, registry  # noqa: E402
from simcase.studio import app, run_kinds, run_warnings, shell_runs  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
STATIC = Path(simcase.studio.__file__).parent / "static"
LATE = Diagnostic("W-MAGNITUDE", "study", "found after the solve")


@pytest.fixture(scope="module")
def client():
    with TestClient(app) as c:
        yield c


def example(name) -> dict:
    return json.loads((ROOT / "examples" / "simcase" / f"{name}.json").read_text(encoding="utf-8"))


def stack(kind="thermal.steady3d") -> dict:
    if not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("the 3D page meshes with meshloom's kernel")
    doc = json.loads((STATIC / "model3d-layer-stack-3d.json").read_text(encoding="utf-8"))
    if kind == "thermal.transient3d":
        entry = doc["physics"]["heat"]
        entry.update(type=kind, initial_temperature="300 K")
        doc["study"] = {"type": "transient", "time": {"unit": "s", "values": [0, 1e-6, 2e-6]}}
        for m in doc["materials"].values():
            m["volumetric_heat_capacity"] = "1.6e6 J/(m^3 K)"
    return doc


def put(tree, key, value) -> bool:
    """Set the first ``key`` found in the tree."""
    if isinstance(tree, dict):
        if key in tree:
            tree[key] = value
            return True
        return any(put(v, key, value) for v in tree.values())
    return isinstance(tree, list) and any(put(v, key, value) for v in tree)


def record(client, base, doc) -> dict:
    reply = client.post(f"/api/{base}/run", json={"doc": doc})
    assert reply.status_code == 200, reply.text
    run = reply.json()["run"]
    for _ in range(1200):
        status = client.get(f"/api/{base}/runs/{run}").json()
        if status["status"] != "running":
            break
        time.sleep(0.05)
    assert status["status"] == "done", status
    return client.get(f"/api/{base}/runs/{run}/record").json()


CASES = {"shell": ("shell", lambda: example("plate_mindlin_square"), "youngs_modulus", "1e20 Pa"),
         "steady 3D heat": ("model3d", stack, "thermal_conductivity", "1e9 W/(m K)"),
         "transient 3D heat": ("model3d", lambda: stack("thermal.transient3d"), "thermal_conductivity", "1e9 W/(m K)")}


@pytest.mark.parametrize("case", list(CASES))
def test_a_reader_s_warning_is_in_the_record(client, case):
    base, build, key, value = CASES[case]
    assert "warnings" not in record(client, base, build())
    doc = build()
    assert put(doc, key, value)
    said = [d for d in Document.from_dict(copy.deepcopy(doc)).diagnostics if d.severity == "warning"]
    assert [d.code for d in said] == ["W-MAGNITUDE"]
    assert record(client, base, doc)["warnings"] == [
        {"code": "W-MAGNITUDE", "path": said[0].path, "message": said[0].message, "acknowledged": None}]


def test_an_accepted_warning_says_so(client):
    doc = example("plate_mindlin_square")
    assert put(doc, "youngs_modulus", {"value": "1e20 Pa", "accept": {"W-MAGNITUDE": "a stiff test plate"}})
    assert [w["acknowledged"] for w in record(client, "shell", doc)["warnings"]] == ["a stiff test plate"]


def test_a_warning_the_solve_adds_is_in_the_record(client, monkeypatch):
    record_of = shell_runs.record_of

    def late(run_id, tree, result):
        result.doc.diagnostics.append(LATE)
        return record_of(run_id, tree, result)
    monkeypatch.setattr(shell_runs, "record_of", late)
    found = record(client, "shell", example("plate_mindlin_square"))["warnings"]
    assert [(w["path"], w["message"]) for w in found] == [("study", "found after the solve")]


def test_a_flow_run_keeps_the_warning_of_its_solve(client):
    from test_flow2d_laminar_limit import pipe
    assert [w["code"] for w in record(client, "physics2d", pipe(0.5))["warnings"]] == ["W-LAMINAR-LIMIT"]
    assert "warnings" not in record(client, "physics2d", pipe(0.05))


@pytest.mark.parametrize("name", ["thermal_slab", "joule_rectangle"])
def test_the_summary_the_2d_heat_and_joule_pages_read_has_the_diagnostics(name):
    """Those pages show ``summary.diagnostics`` of the solver's reply; the server sent it before too."""
    doc = example(name)
    assert put(doc, "thermal_conductivity", "1e9 W/(m K)")
    found = run_warnings.of_diagnostics(simcase.run(Document.from_dict(doc), verbose=False).summary()["diagnostics"])
    assert [w["code"] for w in found] == ["W-MAGNITUDE"] and set(found[0]) == set(run_warnings.KEYS)


def test_every_kind_of_the_3d_page_returns_a_result_with_its_document():
    """``run_warnings.of`` reads ``result.doc``: each result class sets it (the kinds that need meshloom do not run here)."""
    types = set(run_kinds.RUN_KINDS)
    classes = {c for k in registry.kinds() if types & set(k.types) for c in k.result_types}
    assert len(classes) >= 12
    for c in classes:
        fields = {name for base in c.__mro__ for name in getattr(base, "__annotations__", {})}
        sets = any(re.search(r"self\.doc\b(, self\.\w+)* = ", inspect.getsource(base)) for base in c.__mro__ if base.__module__.startswith("simcase"))
        assert "doc" in fields or sets, c


def test_the_page_leaves_out_the_registry_s_own_sentence_on_how_to_accept_a_warning():
    """``warningLines`` drops it from an accepted warning by its words: both of physmat's sentences must fit the page's pattern."""
    from physmat import units
    text = (STATIC / "workspace-warnings.mjs").read_text(encoding="utf-8")
    pattern = re.search(r"const HOW_TO_ACCEPT=/(.*)/;", text).group(1)
    for value, name in (("1e9 W/(m K)", "thermal_conductivity"), ("101325 Pa", "gauge_pressure")):
        (found,) = units.convert(value, name, path="p").diagnostics
        assert "acknowledge" in found.message and "acknowledge" not in re.sub(pattern, "", found.message)


def moisture(kind) -> dict:
    if not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("the 3D page meshes with meshloom's kernel")
    from test_moisture3d_documents import package
    doc = copy.deepcopy(package(kind))              # its materials are shared between the tests
    doc["study"]["time"].pop("maximum_step", None)           # the solve's W-STEP-UNBOUNDED
    if kind == "mechanics.hygrothermal3d":
        assert put(doc, "youngs_modulus", "2e12 Pa")         # the reader's W-MAGNITUDE (diffusion alone reads no value with a range)
    return doc


@pytest.mark.parametrize("kind", ["moisture.transient3d", "mechanics.hygrothermal3d"])
def test_a_moisture_run_keeps_its_warnings(client, kind):
    """The solve runs in a process of its own; the held run has the engine's summary, not the document."""
    doc = moisture(kind)
    engine = simcase.run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    expected = run_warnings.of_diagnostics(engine.summary()["diagnostics"])
    assert {w["code"] for w in expected} == {"W-STEP-UNBOUNDED", *(["W-MAGNITUDE"] if "hygro" in kind else [])}
    assert record(client, "model3d", doc)["warnings"] == expected


def test_the_korean_sentences_are_the_registry_s():
    assert run_warnings.WORDS.read_text(encoding="utf-8") == run_warnings.words()
