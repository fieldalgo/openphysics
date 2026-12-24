# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Study step of Studio's 3D page, for every 3D kind that Studio runs: it names the physics that Run solves, and what the
document still lacks.

Until 2026-12-23 it said "solves Heat transfer (3D)" and "add a fixed temperature" for every kind but the moisture ones. The
page now builds both from the kind's own rows of the model tree. The reference here is the engine's reader: a key or a
material property whose removal it refuses is one the page must report, and a complete document has nothing missing.
A new kind fails here until it has a complete document in ``complete``.
"""
import copy
import json
import re
import shutil
import subprocess
from pathlib import Path

import pytest

from simcase import Document, studio
from test_moisture3d_documents import column, package

HERE = Path(__file__).resolve().parent
STATIC = Path(studio.__file__).resolve().parent / "static"
EXAMPLES, FIXTURES = HERE.parents[1] / "examples" / "simcase", HERE / "studio_session_fixtures"
HEAT = {"thermal.steady3d", "thermal.transient3d", "joule.steady3d", "mechanics.thermoelastic3d"}


def entry(doc):
    (value,) = doc["physics"].values()
    return value


def conducting_cell():
    """The shipped cell of layers as one of the thermal kind: its materials' conductivities alone."""
    doc = json.loads((EXAMPLES / "homogenization_layer_stack.json").read_text(encoding="utf-8"))
    (name,) = doc["physics"]
    doc["physics"][name] = {"type": "thermal.homogenization3d", "cell": "whole"}
    doc["materials"] = {m: {"thermal_conductivity": f"{k + 1} W/(m K)"} for k, m in enumerate(doc["materials"])}
    return doc


def complete():
    """One complete document of each kind."""
    found = {}
    documents = [json.loads(p.read_text(encoding="utf-8")) for p in sorted(EXAMPLES.glob("*.json"))]
    documents += [json.loads(p.read_text(encoding="utf-8"))["document"] for p in sorted(FIXTURES.glob("model3d-*run-record.json"))]
    for doc in documents + [column(), package(), conducting_cell()]:
        if len(doc.get("physics", {})) == 1:
            found.setdefault(entry(doc)["type"], doc)
    return found


def refusal(doc):
    try:
        Document.from_dict(copy.deepcopy(doc)).validate()
    except ValueError as err:
        return str(err)
    return None


def without_one(doc):
    """``(what, document)`` for each key of the physics entry and each property of each material taken away."""
    for key in entry(doc):
        if key != "type":
            out = copy.deepcopy(doc)
            del entry(out)[key]
            yield key, out
    for name, record in doc.get("materials", {}).items():
        for key in record if isinstance(record, dict) else ():
            out = copy.deepcopy(doc)
            del out["materials"][name][key]
            yield f"{name}.{key}", out


def read(documents):
    node = shutil.which("node")
    if not node:
        pytest.skip("Node.js is not installed")
    out = subprocess.run([node, str(HERE / "studio_model3d_study_runner.mjs"), str(STATIC)], input=json.dumps(documents),
                         capture_output=True, text=True, encoding="utf-8", timeout=60)
    assert out.returncode == 0, out.stderr
    return json.loads(out.stdout)


@pytest.fixture(scope="module")
def shown():
    documents = {}
    for kind, doc in complete().items():
        documents[kind] = doc
        for what, less in without_one(doc):
            documents[f"{kind} - {what}"] = less
    answer = read(documents)
    return {**answer, "sent": documents}


def test_every_kind_of_the_page_has_a_complete_document_here(shown):
    assert set(shown["kinds"]) <= set(complete())
    for kind in shown["kinds"]:
        assert refusal(shown["sent"][kind]) is None, kind


def test_the_step_names_what_each_kind_solves(shown):
    named = {}
    for kind in shown["kinds"]:
        said = shown["documents"][kind]
        assert said["names"] and said["missing"] == [], (kind, said)
        for text in (said["en"], said["sequence"]["en"]):
            assert all(n in text for n in said["names"]), (kind, text)
            assert ("Heat transfer" in text) == (kind in HEAT) and "temperature" not in text, (kind, text)
        for text in (said["ko"], said["sequence"]["ko"]):
            assert not re.search(r"[A-Za-z]{3,}", text), (kind, text)
        named.setdefault(tuple(said["names"]), []).append(kind)
    assert [kinds for kinds in named.values() if len(kinds) > 1] == [["thermal.steady3d", "thermal.transient3d"],
                                                                     ["thermoelectric.steady3d", "thermoelectric.transient3d"]]


def test_the_step_is_called_after_what_the_document_gives(shown):
    """Its study times, its rotation speeds, its frequencies or the number of modes to find; steady without any of them."""
    for kind in shown["kinds"]:
        doc = shown["sent"][kind]
        want = ("Output times" if kind == "mechanics.explicit_dynamics3d" else "Time dependent" if "time" in doc.get("study", {}) else "Rotation speeds" if "angular_velocity" in entry(doc) else
                "Frequency" if "frequency" in entry(doc) else "Natural frequencies" if "mode_count" in entry(doc) else "Steady")
        said = shown["documents"][kind]
        assert said["study"] == f"Study 1 · {want}", kind
        assert said["sequence"]["en"].startswith(said["study"]) and "Study" not in said["sequence"]["ko"], kind


def test_what_the_reader_needs_and_the_document_lacks_is_said(shown):
    """Listed by the page itself, or, where the model tree has no row that knows it (a property of a material, a value needed only
    beside another), said by the server's check, whose words the step shows as the reason that Run is off."""
    pytest.importorskip("fastapi", reason="the studio extra is not installed")
    from fastapi.testclient import TestClient
    from simcase.studio import app
    client = TestClient(app)
    silent, false, english, heat = [], [], [], []
    for name, said in shown["documents"].items():
        kind = name.split(" - ")[0]
        if name == kind:
            continue
        refused = refusal(shown["sent"][name])
        if refused is not None and not said["missing"]:
            run = client.post("/api/model3d/check", json={"doc": shown["sent"][name]}).json().get("run") or {}
            if run.get("ok") is False and run.get("refused"):
                continue
            silent.append((name, refused[:110]))
        if refused is None and said["missing"]:
            false.append((name, said["missing"]))
        if said["missing"]:
            line = said["ko"].split("\n", 1)[1]
            for m in said["missing"]:
                line = line.replace(m["materials"] or "\0", "")
            if re.search(r"[A-Za-z]{4,}", line.replace("flow 블록", "")):          # a key of the document
                english.append((name, line))
        if kind not in HEAT and "fixed temperature" in said["en"].lower():
            heat.append((name, said["en"]))
    assert (silent, false, english, heat) == ([], [], [], [])


QUANTITY = re.compile(r"^([-+0-9.eE]+) (\S.*)$")


def vectors(node, path=()):
    """The lists of quantity texts in a document: ``(path, [values], unit)``."""
    if isinstance(node, dict):
        for key, value in node.items():
            yield from vectors(value, (*path, key))
    elif isinstance(node, list) and node and all(isinstance(x, str) and QUANTITY.match(x) for x in node):
        units = {QUANTITY.match(x)[2] for x in node}
        if len(units) == 1:
            yield path, [float(QUANTITY.match(x)[1]) for x in node], units.pop()


def test_a_vector_written_as_unit_and_values_is_shown(shown):
    """The reader takes ``["1 Pa", "2 Pa", "3 Pa"]`` and ``{"unit": "Pa", "values": [1, 2, 3]}``. The second made the page of some
    kinds fail to draw, and hid or garbled the load on others."""
    sent = {}
    for kind in shown["kinds"]:
        doc = copy.deepcopy(shown["sent"][kind])
        for load in ({"body_force_density": ["0 N/m^3", "0 N/m^3", "5 N/m^3"]}, {}):
            more = copy.deepcopy(doc)
            entry(more).update({k: v for k, v in load.items() if k not in entry(more)})
            if refusal(more) is None:
                break
        for path, values, unit in vectors(more["physics"]):
            tagged = {"physics": copy.deepcopy(more["physics"])}
            at = tagged["physics"]
            for key in path[:-1]:
                at = at[key]
            at[path[-1]] = {"unit": unit, "values": values}
            tagged = {**copy.deepcopy(more), **tagged}
            if refusal(tagged) is None:
                sent[f"{kind} {'.'.join(path)}"] = (more, tagged)
    assert {name.split(" ")[0] for name in sent} >= {"mechanics.elasticity3d", "mechanics.topology3d", "mechanics.rotating_modes3d"}
    plain, tagged = (read({name: pair[i] for name, pair in sent.items()})["documents"] for i in (0, 1))
    for name in sent:
        want, got = ([n.replace(".0 ", " ") for n in d[name]["notes"]] for d in (plain, tagged))
        assert got == want, name
