# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""One upgrade to the current CAD document version (16) in Studio, the worker and the oracles
(section 11 of cad_document_v6.md and cad_document_v7.md and their section 13, section 9 of
cad_document_v8.md and cad_document_v9.md, section 12 of cad_document_v10.md to cad_document_v12.md).

Studio's reader (drivers/cad_document_driver.cjs over the imported package's static files), the
worker's ``--upgrade`` (cad_replay.upgrade, which the heat route embeds in a record) and, for
version 4 and 5 files, the independent oracle (cad_parametric_oracle.upgrade_v4 to upgrade_v15) give
the same document: the same keys in the same order and the same values. A document error is refused
by Studio and the worker with the same code and pointer.
"""
import copy
import json
import shutil
import subprocess
from pathlib import Path

import pytest
import cad_worker


import simcase
from simcase.studio import cad_replay
from cad_parametric_oracle import upgrade_v4, upgrade_v5, upgrade_v6, upgrade_v7, upgrade_v8, upgrade_v9, upgrade_v10, upgrade_v11, upgrade_v12, upgrade_v13, upgrade_v14, upgrade_v15, upgrade_v16


def to_current(doc):
    """A version 12 document in the current version (17): versions 13 to 17 change only the version."""
    return upgrade_v16(upgrade_v15(upgrade_v14(upgrade_v13(upgrade_v12(doc)))))


HERE = Path(__file__).parent
DRIVER = HERE / "drivers" / "cad_document_driver.cjs"
STATIC = Path(simcase.__file__).parent / "studio" / "static"
NODE_ENV = cad_worker.node_env(OPENPHYSICS_STUDIO_STATIC=str(STATIC))  # the worker for the Node driver too
STAGE2 = json.loads((HERE / "cad_face_tracking_cases.json").read_text(encoding="utf-8"))
STAGE3 = json.loads((HERE / "cad_parametric_cases.json").read_text(encoding="utf-8"))


def files():
    """Every CAD file of the stage 2 and 3 corpora, versions 1-5, by name."""
    out = {name: doc for name, doc in STAGE2["legacy_files"].items() if name != "about"}
    for corpus, tag in ((STAGE2, "stage2"), (STAGE3, "stage3")):
        out.update({f"{tag}/{name}": doc for name, doc in corpus["fixtures"].items()
                    if isinstance(doc, dict) and doc.get("format") == "openphysics-cad"})
    return out


FILES = files()


@pytest.fixture
def tools():
    if not cad_worker.worker_path():
        pytest.skip("the CAD worker is not installed")
    if not shutil.which("node"):
        pytest.skip("Node.js runs Studio's reader")


def studio(mode, doc, *args):
    job = subprocess.run(["node", str(DRIVER), mode, *map(str, args)], input=json.dumps(doc),
                         capture_output=True, text=True, timeout=60, cwd=HERE.parents[1], env=NODE_ENV)
    assert job.returncode == 0, job.stderr
    return json.loads(job.stdout)


def as_read(doc):
    """A document as the readers give it back: of the current version (cad_document_v17.md section 1 changes only the
    version of a version 16 one)."""
    return {**doc, "version": cad_replay.DOCUMENT_VERSION} if doc.get("version") == 16 else doc


def ordered(value):
    """A JSON value with object keys kept in order, for a comparison that includes the key order."""
    if isinstance(value, dict):
        return [(k, ordered(v)) for k, v in value.items()]
    if isinstance(value, list):
        return [ordered(v) for v in value]
    return value


def test_the_corpora_cover_every_older_version():
    assert {doc["version"] for doc in FILES.values()} == {1, 2, 3, 4, 5}


@pytest.mark.parametrize("name", sorted(FILES))
def test_studio_the_worker_and_the_oracle_upgrade_alike(tools, name):
    doc = FILES[name]
    mine = studio("read", doc)
    worker = cad_replay.upgrade(doc)
    assert worker["ok"], worker
    assert ordered(worker["document"]) == ordered(mine), name
    assert mine["version"] == cad_replay.DOCUMENT_VERSION and list(mine)[5] == "files" and list(mine)[8:11] == ["materials", "bodies", "interfaces"]
    assert list(mine)[-2:] == ["conditions", "studies"] and mine["studies"] == []
    if doc["version"] in (4, 5):
        oracle = to_current(upgrade_v11(upgrade_v10(upgrade_v9(upgrade_v8(upgrade_v7(upgrade_v6(upgrade_v5(upgrade_v4(doc) if doc["version"] == 4 else doc))))))))
        assert ordered(oracle) == ordered(mine), name
    # a version 16 document upgrades to itself
    assert ordered(cad_replay.upgrade(mine)["document"]) == ordered(mine)


def test_a_document_error_is_refused_alike(tools):
    v5 = STAGE3["fixtures"]["v5_plate_caps"]
    bad = [dict(v5, colour="red"), dict(v5, materials=[]), dict(v5, files=[]), dict(v5, version=8), dict(v5, version=9), dict(v5, version=10), dict(v5, version=11), dict(v5, version=12), dict(v5, version=13), dict(v5, version=14), dict(v5, version=15), dict(v5, version=16),
           dict(v5, conditions=[dict(v5["conditions"][0], kelvin=2001)])]
    for doc in bad:
        mine, worker = studio("read", doc)["error"], cad_replay.upgrade(doc)
        assert worker["ok"] is False
        assert (worker["code"], worker.get("path")) == (mine["code"], mine["path"]), doc


def test_the_run_material_reference(tools):
    # cad_document_v6.md section 9: mat<next_id>, "Material", next_id + 1, one entry per body in the
    # order of the new features, a heat source only when it is not 0
    v4 = STAGE3["fixtures"]["v4_plate_caps"]
    out = studio("run-material", v4, 10, 0)
    upgraded = cad_replay.upgrade(v4)["document"]
    assert out["next_id"] == upgraded["next_id"] + 1 == 7
    assert out["materials"] == [{"id": "mat6", "name": "Material", "thermal_conductivity": 10}]
    assert out["bodies"] == [{"body": "body3", "material": "mat6"}]
    assert ordered({**out, "next_id": upgraded["next_id"], "materials": [], "bodies": []}) == ordered(upgraded)
    assert studio("run-material", v4, 10, 8e6)["bodies"] == [{"body": "body3", "material": "mat6", "heat_source_density": 8e6}]


def test_the_upgrade_request_takes_no_option(tools):
    # Studio builds the worker's arguments, so an extra one is a worker error (CAD_WORKER) refused
    # before the document is read, as an unknown option of --plc is
    worker = cad_worker.worker_path()
    v5 = json.dumps(STAGE3["fixtures"]["v5_plate_caps"])
    for extra in (["--h-mm=1"], ["--plc"], ["x", "y"]):
        job = subprocess.run([worker, "--upgrade", *extra], input=v5, capture_output=True, text=True, timeout=20)
        reply = json.loads(job.stdout)
        assert (reply["ok"], reply["code"]) == (False, "CAD_WORKER"), extra
        assert reply["refused"] == f"Unknown worker option {extra[0]}", extra
    # an invalid document with an extra argument: the argument is refused first
    job = subprocess.run([worker, "--upgrade", "--h-mm=1"], input="{}", capture_output=True, text=True, timeout=20)
    assert json.loads(job.stdout)["code"] == "CAD_WORKER"
    job = subprocess.run([worker, "--upgrade"], input=v5, capture_output=True, text=True, timeout=20)
    assert json.loads(job.stdout)["ok"] is True


def test_a_version_7_document_reads_alike(tools):
    # cad_document_v7.md sections 1-7: files, an import, a fillet with an edge entry and face edits,
    # read by Studio and written back by the worker key for key; a hand-edited text is refused alike
    import hashlib
    # DEL and U+0085 are kept (section 3: only U+0000-U+001F other than TAB, LF and CR are refused)
    text = "ISO-10303-21;\r\nHEADER;\r\nENDSEC;\r\nDATA;\r\n#187=MANIFOLD_SOLID_BREP('\u007f\u0085',#188);\r\nENDSEC;\r\nEND-ISO-10303-21;\r\n"
    raw = text.encode("utf-8")
    doc = {"format": "openphysics-cad", "version": 7, "name": "Bracket", "unit": "mm", "next_id": 9,
           "files": [{"id": "file1", "name": "bracket.step", "sha256": hashlib.sha256(raw).hexdigest(),
                      "bytes": len(raw), "text": text}],
           "workplanes": [],
           "commands": [{"op": "import", "id": "import2", "file": "file1", "body": "body3", "item": 187, "occurrence": [0, 1]},
                        {"op": "fillet", "id": "fillet4", "body": "body3", "radius": 2,
                         "edges": [{"id": "e5", "faces": ["body3/import2/face/58", "body3/import2/face/31"]}]},
                        {"op": "offset_faces", "id": "offset6", "body": "body3", "distance": -1.5,
                         "faces": ["body3/import2/face/102"]},
                        {"op": "delete_faces", "id": "delete7", "body": "body3", "faces": ["body3/import2/face/7"]}],
           "materials": [{"id": "mat8", "name": "Aluminium", "thermal_conductivity": 167}],
           "bodies": [{"body": "body3", "material": "mat8"}], "interfaces": [], "conditions": []}
    mine = studio("read", doc)
    worker = cad_replay.upgrade(doc)
    assert worker["ok"], worker
    # sections 9 of versions 8 and 9: only the version changes; section 12 of version 10: studies [];
    # section 12 of versions 11 to 14: only the version changes
    assert ordered(worker["document"]) == ordered(mine) == ordered(to_current(upgrade_v11(upgrade_v10(upgrade_v9(upgrade_v8(upgrade_v7(doc)))))))
    edited = json.loads(json.dumps(doc))
    edited["files"][0]["text"] = text.replace("187", "186")
    mine, worker = studio("read", edited)["error"], cad_replay.upgrade(edited)
    assert (worker["code"], worker["path"], worker["params"]) == (mine["code"], mine["path"], mine["params"]) == \
        ("CAD_IMPORT", "/files/0", {"reason": "hash", "field": "sha256"})


def contract_example(version=8):
    """The example of cad_document_v<version>.md section 1, as the page writes it."""
    import re
    page = (HERE.parents[1] / f"docs/packages/simcase/cad_document_v{version}.md").read_text(encoding="utf-8")
    return json.loads(re.search(r"```json\n(.*?)\n```", page, re.S).group(1))


def test_a_version_8_document_reads_alike(tools):
    # cad_document_v8.md sections 1, 3 and 4: a pattern with a direction, a draft and a shell, read
    # by Studio and written back by the worker key for key (directions in their own key order); a
    # pattern past its limit is refused alike
    doc = contract_example()
    mine = studio("read", doc)
    worker = cad_replay.upgrade(doc)
    assert worker["ok"], worker
    assert ordered(worker["document"]) == ordered(mine) == ordered(to_current(upgrade_v11(upgrade_v10(upgrade_v9(upgrade_v8(doc))))))
    as_v7 = dict(doc, version=7, commands=[c for c in doc["commands"] if c["op"] not in ("pattern", "draft", "shell")],
                 conditions=[c for c in doc["conditions"] if not any("pattern" in f for f in c["faces"])])
    assert ordered(cad_replay.upgrade(as_v7)["document"]) == ordered(to_current(upgrade_v11(upgrade_v10(upgrade_v9(upgrade_v8(upgrade_v7(as_v7)))))))
    many = json.loads(json.dumps(doc))
    pattern = next(c for c in many["commands"] if c["op"] == "pattern")
    pattern.update(features=["extrude10"] * 1, count=64)
    for k in range(4):
        many["commands"].insert(many["commands"].index(pattern) + 1, dict(pattern, id=f"pattern{20 + k}"))
    mine, worker = studio("read", many)["error"], cad_replay.upgrade(many)
    assert (worker["code"], worker["path"], worker["params"]) == (mine["code"], mine["path"], mine["params"]) == \
        ("CAD_PATTERN", "/commands/8", {"reason": "limit", "applications": 315, "limit": 256})


def test_a_version_9_document_reads_alike(tools):
    # cad_document_v9.md sections 1, 3 and 4: sweeps along a path sketch and a helix and lofts through
    # two and three sections, read by Studio and written back by the worker key for key (paths and
    # sections in their own key order); a path that branches and a section of two loops are refused
    # alike, with the same params
    doc = contract_example(9)
    mine = studio("read", doc)
    worker = cad_replay.upgrade(doc)
    assert worker["ok"], worker
    assert ordered(worker["document"]) == ordered(mine) == ordered(to_current(upgrade_v11(upgrade_v10(upgrade_v9(doc)))))
    as_v8 = dict(doc, version=8, commands=[c for c in doc["commands"] if c["op"] not in ("sweep", "loft")],
                 bodies=[], materials=[], conditions=[])
    assert ordered(cad_replay.upgrade(as_v8)["document"]) == ordered(to_current(upgrade_v11(upgrade_v10(upgrade_v9(upgrade_v8(as_v8))))))
    branched = json.loads(json.dumps(doc))
    path = branched["commands"][0]
    path["points"].append({"id": "x", "xy": [20, -10]})
    path["lines"].append({"id": "spur", "start": "b", "end": "x"})
    two = json.loads(json.dumps(doc))
    two["commands"][8]["circles"].append({"id": "extra", "center": "v1", "r": 1})
    for bad, expect in ((branched, ("CAD_SWEEP", "/commands/2/path", {"reason": "path", "cause": "branch", "point": "b"})),
                        (two, ("CAD_LOFT", "/commands/11/sections/0",
                               {"reason": "section", "sketch": "sketch16", "cause": "several"}))):
        mine, worker = studio("read", bad)["error"], cad_replay.upgrade(bad)
        assert (worker["code"], worker["path"], worker["params"]) == (mine["code"], mine["path"], mine["params"]) == expect


def test_a_version_10_document_reads_alike(tools):
    # cad_document_v10.md sections 1 and 3-6: material properties, a potential, and electric, Joule
    # and transient heat studies, read by Studio and written back by the worker key for key (studies and
    # time grids in their own key order); a version 9 file upgrades alike; the new refusals are alike
    doc = contract_example(10)
    mine = studio("read", doc)
    worker = cad_replay.upgrade(doc)
    assert worker["ok"], worker
    assert ordered(worker["document"]) == ordered(mine) == ordered(to_current(upgrade_v11(upgrade_v10(doc))))
    as_v9 = dict({k: v for k, v in doc.items() if k != "studies"}, version=9,
                 materials=[{k: m[k] for k in ("id", "name", "thermal_conductivity")} for m in doc["materials"]],
                 conditions=[c for c in doc["conditions"] if c["kind"] != "potential"])
    assert ordered(cad_replay.upgrade(as_v9)["document"]) == ordered(studio("read", as_v9)) == ordered(to_current(upgrade_v11(upgrade_v10(upgrade_v9(as_v9)))))
    cases = []
    for change, expect in (
            (lambda d: d["studies"][1]["time"].update(steps=10001), ("CAD_RANGE", "/studies/1/time/steps")),
            (lambda d: d["studies"][1]["time"].update(steps=2001), ("CAD_RANGE", "/studies/1/time/save_every")),
            (lambda d: d["studies"][1]["time"].update(steps=120.5), ("CAD_SCHEMA", "/studies/1/time/steps")),
            (lambda d: d["studies"][0].update(time={"end_s": 1, "steps": 1}), ("CAD_SCHEMA", "/studies/0/time")),
            (lambda d: d["studies"][1].pop("initial_kelvin"), ("CAD_SCHEMA", "/studies/1")),
            (lambda d: d["conditions"][1].update(volts=2e6), ("CAD_RANGE", "/conditions/1/volts")),
            (lambda d: d["conditions"][1].update(kind="current"), ("CAD_SCHEMA", "/conditions/1/kind")),
            (lambda d: d["materials"][0].update(electrical_conductivity=0), ("CAD_RANGE", "/materials/0/electrical_conductivity")),
            (lambda d: d.pop("studies"), ("CAD_SCHEMA", "/studies"))):
        bad = json.loads(json.dumps(doc))
        change(bad)
        cases.append((bad, expect))
    as_v9_with_studies = dict(as_v9, studies=[])
    cases.append((as_v9_with_studies, ("CAD_SCHEMA", "/studies")))
    for bad, expect in cases:
        mine, worker = studio("read", bad)["error"], cad_replay.upgrade(bad)
        assert (worker["code"], worker["path"]) == (mine["code"], mine["path"]) == expect, expect


def test_a_version_11_document_reads_alike(tools):
    # cad_document_v11.md sections 1 and 3-6: elastic properties, supports and loads, and structural
    # and thermo-structural studies (one naming its heat study), read by Studio and written back by the
    # worker key for key; a version 10 file upgrades alike; the new refusals are alike
    doc = contract_example(11)
    mine = studio("read", doc)
    worker = cad_replay.upgrade(doc)
    assert worker["ok"], worker
    assert ordered(worker["document"]) == ordered(mine) == ordered(to_current(upgrade_v11(doc)))
    with_displacement = json.loads(json.dumps(doc))
    with_displacement["conditions"].append({"id": "bc14", "kind": "displacement", "dx": 0, "dz": -0.5,
                                            "faces": ["body3/extrude2/sketch1/side/bottom"], "unresolved": []})
    with_displacement["next_id"] = 15
    assert ordered(cad_replay.upgrade(with_displacement)["document"]) == ordered(studio("read", with_displacement)) \
        == ordered(to_current(upgrade_v11(with_displacement)))
    structural = ("fixed", "displacement", "symmetry", "pressure", "force")
    as_v10 = dict(doc, version=10,
                  materials=[{k: v for k, v in m.items() if k not in ("young_modulus", "poisson_ratio", "thermal_expansion")}
                             for m in doc["materials"]],
                  conditions=[c for c in doc["conditions"] if c["kind"] not in structural],
                  studies=[x for x in doc["studies"] if x["kind"] not in ("structural", "thermo_structural")])
    assert ordered(cad_replay.upgrade(as_v10)["document"]) == ordered(studio("read", as_v10)) == ordered(to_current(upgrade_v11(upgrade_v10(as_v10))))
    cases = []
    for change, expect in (
            (lambda d: d["materials"][0].update(poisson_ratio=0.5), ("CAD_RANGE", "/materials/0/poisson_ratio")),
            (lambda d: d["materials"][0].update(young_modulus=0), ("CAD_RANGE", "/materials/0/young_modulus")),
            (lambda d: d["conditions"][1].update(fy=-2e9), ("CAD_RANGE", "/conditions/1/fy")),
            (lambda d: d["conditions"][1].pop("fz"), ("CAD_SCHEMA", "/conditions/1/fz")),
            (lambda d: d["conditions"][4].update(kind="displacement"), ("CAD_SCHEMA", "/conditions/4")),
            (lambda d: d["conditions"][4].update(kind="displacement", dy=2e6), ("CAD_RANGE", "/conditions/4/dy")),
            (lambda d: d["conditions"][4].update(faces=d["conditions"][0]["faces"]), ("CAD_CONDITION_OVERLAP", "/conditions/4/faces/0")),
            (lambda d: d["studies"][1].update(reference_kelvin=0), ("CAD_RANGE", "/studies/1/reference_kelvin")),
            (lambda d: d["studies"][1].pop("reference_kelvin"), ("CAD_SCHEMA", "/studies/1/reference_kelvin")),
            (lambda d: d["studies"][3].update(heat="study10"), ("CAD_SCHEMA", "/studies/3/heat")),
            (lambda d: d["studies"][3].update(heat="study99"), ("CAD_ID_UNKNOWN", "/studies/3/heat")),
            (lambda d: d["studies"][0].update(heat="study12"), ("CAD_SCHEMA", "/studies/0/heat"))):
        bad = json.loads(json.dumps(doc))
        change(bad)
        cases.append((bad, expect))
    cases.append((dict(as_v10, conditions=[*as_v10["conditions"], doc["conditions"][0]]), ("CAD_SCHEMA", "/conditions/2/kind")))
    cases.append((dict(as_v10, studies=[*as_v10["studies"], doc["studies"][0]]), ("CAD_SCHEMA", "/studies/1/kind")))
    # one elastic key: with several unknown keys in one object the readers may name different ones
    # (Studio the first in the file, the worker the first in its map's order)
    cases.append((dict(as_v10, materials=[dict(as_v10["materials"][0], young_modulus=6.9e10)]),
                  ("CAD_SCHEMA", "/materials/0/young_modulus")))
    for bad, expect in cases:
        mine, worker = studio("read", bad)["error"], cad_replay.upgrade(bad)
        assert (worker["code"], worker["path"]) == (mine["code"], mine["path"]) == expect, expect
        assert worker.get("params") == mine.get("params"), expect


def test_a_version_12_document_reads_alike(tools):
    # cad_document_v12.md sections 1, 3 and 5: a sweep of the electric study over a sketch dimension,
    # read by Studio and written back by the worker key for key; a version 11 file upgrades alike; the
    # refusals of a sweep's study, parameter and values are alike, with the same params
    doc = contract_example(12)
    mine = studio("read", doc)
    worker = cad_replay.upgrade(doc)
    assert worker["ok"], worker
    assert ordered(worker["document"]) == ordered(mine) == ordered(to_current(doc))
    as_v11 = dict(doc, version=11, studies=[x for x in doc["studies"] if x["kind"] != "sweep"])
    assert ordered(cad_replay.upgrade(as_v11)["document"]) == ordered(studio("read", as_v11)) == ordered(to_current(upgrade_v11(as_v11)))
    dim = {"kind": "dimension", "sketch": "sketch1", "constraint": "length"}
    cases = []
    for parameter, values, extra, expect in (
            (dim, [20], {}, ("CAD_SCHEMA", "/studies/1/values")),
            (dim, list(range(1, 18)), {}, ("CAD_SCHEMA", "/studies/1/values")),
            (dim, [20, 10], {}, ("CAD_SCHEMA", "/studies/1/values/1")),
            (dim, [10, 10], {}, ("CAD_SCHEMA", "/studies/1/values/1")),
            (dim, [-1, 20], {}, ("CAD_RANGE", "/studies/1/values/0")),
            (dim, [1, 2e6], {}, ("CAD_RANGE", "/studies/1/values/1")),
            (dict(dim, sketch="sketch9"), [1, 2], {}, ("CAD_ID_UNKNOWN", "/studies/1/parameter/sketch")),
            (dict(dim, constraint="origin"), [1, 2], {}, ("CAD_SCHEMA", "/studies/1/parameter/constraint")),
            ({"kind": "mesh"}, [1, 2], {}, ("CAD_SCHEMA", "/studies/1/parameter/kind")),
            ({"kind": "feature", "feature": "extrude2", "key": "radius"}, [1, 2], {}, ("CAD_SCHEMA", "/studies/1/parameter/key")),
            ({"kind": "feature", "feature": "extrude2", "key": "depth"}, [0, 1], {}, ("CAD_RANGE", "/studies/1/values/0")),
            ({"kind": "material", "material": "mat4", "key": "electrical_conductivity"}, [0, 1], {}, ("CAD_RANGE", "/studies/1/values/0")),
            ({"kind": "material", "material": "mat9", "key": "density"}, [1, 2], {}, ("CAD_ID_UNKNOWN", "/studies/1/parameter/material")),
            ({"kind": "condition", "condition": "bc5", "key": "volts"}, [0, 2e6], {}, ("CAD_RANGE", "/studies/1/values/1")),
            ({"kind": "condition", "condition": "bc5", "key": "kelvin"}, [1, 2], {}, ("CAD_SCHEMA", "/studies/1/parameter/key")),
            ({"kind": "body", "body": "body3", "key": "heat_source_density"}, [-1, 1], {}, ("CAD_RANGE", "/studies/1/values/0")),
            ({"kind": "body", "body": "body3", "key": "mesh_size"}, [1, 2], {}, ("CAD_SCHEMA", "/studies/1/parameter/key")),
            (dim, [1, 2], {"study": "study99"}, ("CAD_ID_UNKNOWN", "/studies/1/study"))):
        bad = json.loads(json.dumps(doc))
        bad["studies"][1].update(parameter=parameter, values=values, **extra)
        cases.append((bad, expect))
    sized = json.loads(json.dumps(doc))
    sized["conditions"].append({"id": "bc9", "kind": "mesh_size", "size": 1,
                                "faces": ["body3/extrude2/sketch1/end"], "unresolved": []})
    sized["next_id"] = 10
    sized["studies"][1].update(parameter={"kind": "condition", "condition": "bc9", "key": "size"}, values=[1, 2])
    cases.append((sized, ("CAD_SCHEMA", "/studies/1/parameter/key")))
    cases.append((dict(as_v11, studies=doc["studies"]), ("CAD_SCHEMA", "/studies/1/kind")))
    for bad, expect in cases:
        mine, worker = studio("read", bad)["error"], cad_replay.upgrade(bad)
        assert (worker["code"], worker["path"]) == (mine["code"], mine["path"]) == expect, expect
        assert worker.get("params") == mine.get("params"), expect


def assembly_fixture():
    """A version 13 assembly: two part definitions, three instances, constraints, part-level and instance
    body entries, an interface, a condition and a sweep of a part dimension (cad_document_v13.md)."""
    return json.loads((HERE / "cad_v13_assembly.json").read_text(encoding="utf-8"))


def test_a_version_13_assembly_reads_alike(tools):
    # cad_document_v13.md sections 1 to 11: an assembly is read by Studio and written back by the worker
    # key for key; each refusal of its grammar, references, ranges and limits has the same code, pointer
    # and params in both readers
    doc = assembly_fixture()
    mine = studio("read", doc)
    worker = cad_replay.upgrade(doc)
    assert worker["ok"], worker
    # section 12 of versions 14 and 15, section 11 of version 16: a version 13 assembly upgrades by its version only
    assert ordered(worker["document"]) == ordered(mine) == ordered({**doc, "version": cad_replay.DOCUMENT_VERSION})
    # a part document may write its kind as "part"; it means the same
    v12 = contract_example(12)
    part = {"format": v12["format"], "version": 13, "kind": "part", **{k: v for k, v in v12.items() if k not in ("format", "version")}}
    assert ordered(cad_replay.upgrade(part)["document"]) == ordered(studio("read", part)) == ordered({**part, "version": cad_replay.DOCUMENT_VERSION})
    for angle, axis in ((180, [0, 0, 1]), (90, [1, 1, 0]), (1e-9, [0, -1, 0])):
        turned = assembly_fixture()
        turned["instances"][1]["placement"]["rotation"] = {"axis": axis, "angle": angle}
        assert cad_replay.upgrade(turned)["ok"] and studio("read", turned) == {**turned, "version": cad_replay.DOCUMENT_VERSION}, (angle, axis)

    def case(edit, code, path, params=None):
        bad = assembly_fixture()
        edit(bad)
        return bad, (code, path), params

    def box_part(pid, bodies):
        # `bodies` boxes, each its own sketch and new extrusion, every ID of a sketch given a suffix
        part = json.loads(json.dumps(doc["parts"][0]))
        part["id"] = pid
        sketch, extrude = part["commands"]
        part["commands"] = []
        for k in range(bodies):
            n = lambda x: f"{x}_{k}"
            copy = dict(sketch, id=n(sketch["id"]),
                        points=[dict(x, id=n(x["id"])) for x in sketch["points"]],
                        lines=[dict(x, id=n(x["id"]), start=n(x["start"]), end=n(x["end"])) for x in sketch["lines"]],
                        constraints=[dict(x, id=n(x["id"]), **{f: n(x[f]) for f in ("point", "line") if f in x})
                                     for x in sketch["constraints"]])
            part["commands"] += [copy, dict(extrude, id=f"extrude{10 + k}", sketch=copy["id"], body=f"body{20 + k}")]
        part["next_id"] = 40
        return part

    def many_instances(d, n, part="partdef1"):
        d["instances"] = [{"id": f"i{k}", "part": part} for k in range(n)]
        d["constraints"], d["interfaces"], d["conditions"], d["bodies"] = [], [], [], [d["bodies"][0]]

    def many_parts(d, n):
        d["parts"] += [dict(json.loads(json.dumps(d["parts"][1])), id=f"pd{k}") for k in range(n - len(d["parts"]))]

    def unresolved(c, item):
        c["unresolved"] = [item]

    cases = [
        case(lambda d: d.update(commands=[]), "CAD_SCHEMA", "/commands"),
        case(lambda d: d.update(files=[]), "CAD_SCHEMA", "/files"),
        case(lambda d: d.update(kind="group"), "CAD_SCHEMA", "/kind"),
        case(lambda d: d.pop("constraints"), "CAD_SCHEMA", "/constraints"),
        case(lambda d: d["parts"][0].update(colour="red"), "CAD_SCHEMA", "/parts/0/colour"),
        case(lambda d: d["parts"][1]["commands"][1].update(depth=-1), "CAD_RANGE", "/parts/1/commands/1/depth"),
        case(lambda d: d["parts"][1]["commands"][1].update(sketch="sketch9"), "CAD_ID_UNKNOWN", "/parts/1/commands/1/sketch"),
        case(lambda d: d["instances"][2].update(id="i" * 33), "CAD_SCHEMA", "/instances/2/id"),
        case(lambda d: d["instances"][2].update(name=" "), "CAD_SCHEMA", "/instances/2/name"),
        case(lambda d: d["instances"][1].update(part="partdef9"), "CAD_ID_UNKNOWN", "/instances/1/part"),
        case(lambda d: d["instances"][1]["placement"].update(scale=2), "CAD_SCHEMA", "/instances/1/placement/scale"),
        case(lambda d: d["instances"][1]["placement"].update(translation=[2e6, 0, 0]), "CAD_RANGE", "/instances/1/placement/translation/0"),
        case(lambda d: d["instances"][1]["placement"].update(translation=[0, 0]), "CAD_SCHEMA", "/instances/1/placement/translation"),
        case(lambda d: d["instances"][1]["placement"].update(rotation={"axis": [0, 0, 0], "angle": 90}), "CAD_SCHEMA", "/instances/1/placement/rotation/axis"),
        case(lambda d: d["instances"][1]["placement"].update(rotation={"axis": [0, 0, 1], "angle": 0}), "CAD_SCHEMA", "/instances/1/placement/rotation/angle"),
        case(lambda d: d["instances"][1]["placement"].update(rotation={"axis": [0, 0, 1], "angle": 200}), "CAD_SCHEMA", "/instances/1/placement/rotation/angle"),
        case(lambda d: d["instances"][1]["placement"].update(rotation={"axis": [0, 0, 1], "angle": "90"}), "CAD_SCHEMA", "/instances/1/placement/rotation/angle"),
        case(lambda d: d["instances"][1]["placement"].update(rotation={"axis": [0, -1, 1], "angle": 180}), "CAD_SCHEMA", "/instances/1/placement/rotation/axis"),
        case(lambda d: d["constraints"][1].update(kind="glue"), "CAD_SCHEMA", "/constraints/1/kind"),
        case(lambda d: d["constraints"][0].update(instance="inst9"), "CAD_ID_UNKNOWN", "/constraints/0/instance"),
        case(lambda d: d["constraints"][0].update(offset=1), "CAD_SCHEMA", "/constraints/0/offset"),
        case(lambda d: d["constraints"][1]["faces"].__setitem__(1, "inst3:body3/extrude2/sketch1/start"), "CAD_SCHEMA", "/constraints/1/faces"),
        case(lambda d: d["constraints"][1]["faces"].__setitem__(1, "inst9:body3/extrude2/sketch1/start"), "CAD_ID_UNKNOWN", "/constraints/1/faces/1"),
        case(lambda d: d["constraints"][1]["faces"].__setitem__(0, "body3/extrude2/sketch1/end"), "CAD_ID_UNKNOWN", "/constraints/1/faces/0"),
        case(lambda d: d["constraints"][1]["faces"].pop(), "CAD_SCHEMA", "/constraints/1/faces"),
        case(lambda d: d["constraints"][2].update(offset=2e6), "CAD_RANGE", "/constraints/2/offset"),
        case(lambda d: unresolved(d["constraints"][1], {"face": "inst5:body3/extrude2/sketch1/end", "reason": "deleted", "candidates": []}),
             "CAD_SCHEMA", "/constraints/1/unresolved/0/face"),
        case(lambda d: unresolved(d["constraints"][1], {"face": "inst4:body3/extrude2/sketch1/start", "reason": "replaced", "candidates": []}),
             "CAD_SCHEMA", "/constraints/1/unresolved/0/part"),
        case(lambda d: unresolved(d["constraints"][1], {"face": "inst4:body3/extrude2/sketch1/start", "reason": "deleted", "candidates": [], "part": "partdef2"}),
             "CAD_SCHEMA", "/constraints/1/unresolved/0/part"),
        case(lambda d: unresolved(d["constraints"][1], {"face": "inst4:body3/extrude2/sketch1/start", "reason": "split", "candidates": ["inst8:body3/x"]}),
             "CAD_ID_UNKNOWN", "/constraints/1/unresolved/0/candidates/0"),
        case(lambda d: d["bodies"][1].update(body="inst9:body3"), "CAD_ID_UNKNOWN", "/bodies/1/body"),
        case(lambda d: d["bodies"][0].update(body="partdef1:body7"), "CAD_ID_UNKNOWN", "/bodies/0/body"),
        case(lambda d: d["bodies"].append({"body": "inst4:body3", "material": "mat9"}), "CAD_SCHEMA", "/bodies/2"),
        case(lambda d: d["interfaces"][0]["bodies"].__setitem__(0, "partdef2:body3"), "CAD_ID_UNKNOWN", "/interfaces/0/bodies/0"),
        case(lambda d: d["conditions"][0]["faces"].__setitem__(0, "inst9:body3/extrude2/sketch1/start"), "CAD_ID_UNKNOWN", "/conditions/0/faces/0"),
        case(lambda d: d["conditions"][0]["unresolved"].append({"face": "inst3:body3/extrude2/sketch1/end", "reason": "replaced", "candidates": []}),
             "CAD_SCHEMA", "/conditions/0/unresolved/0/part"),
        case(lambda d: d["instances"][0].update(id="partdef1"), "CAD_ID_DUPLICATE", "/instances/0/id"),
        case(lambda d: d["studies"][0]["parameter"].pop("part"), "CAD_SCHEMA", "/studies/0/parameter/part"),
        case(lambda d: d["studies"][0]["parameter"].update(part="partdef9"), "CAD_ID_UNKNOWN", "/studies/0/parameter/part"),
        case(lambda d: d["studies"][0]["parameter"].update(part="partdef2", constraint="length"), "CAD_ID_UNKNOWN", "/studies/0/parameter/constraint"),
        case(lambda d: d["studies"][0].update(values=[-1, 20]), "CAD_RANGE", "/studies/0/values/0"),
        case(lambda d: d["studies"][0].update(parameter={"kind": "body", "body": "inst4:body3", "key": "heat_source_density"}, values=[-1, 1]),
             "CAD_RANGE", "/studies/0/values/0"),
        case(lambda d: many_instances(d, 0), "CAD_ASSEMBLY_LIMIT", "/instances", {"reason": "instances", "count": 0, "limit": 64}),
        case(lambda d: many_instances(d, 65), "CAD_ASSEMBLY_LIMIT", "/instances", {"reason": "instances", "count": 65, "limit": 64}),
        case(lambda d: many_parts(d, 33), "CAD_ASSEMBLY_LIMIT", "/parts", {"reason": "parts", "count": 33, "limit": 32}),
        case(lambda d: (d["parts"].append(box_part("partdef12", 5)), many_instances(d, 52, "partdef12")),
             "CAD_ASSEMBLY_LIMIT", "/instances", {"reason": "bodies", "count": 260, "limit": 256}),
    ]
    for bad, expect, params in cases:
        mine, worker = studio("read", bad)["error"], cad_replay.upgrade(bad)
        assert (worker["code"], worker["path"]) == (mine["code"], mine["path"]) == expect, (expect, worker, mine)
        assert worker.get("params") == mine.get("params") == params, (expect, worker.get("params"), mine.get("params"))


def assembly_faces(doc, extra=None):
    """Protocol 9 reply bodies for the assembly fixture's instances: each box's six planar faces in its part
    definition's coordinates (the plate 20 x 10, the heater 10 x 10, both 5 thick from z 0), plus `extra`
    faces by instance."""
    size = {"partdef1": (20, 10), "partdef2": (10, 10)}
    def planes(w, h):
        s = "body3/extrude2/sketch1/"
        return [(s + "start", [0, 0, 0], [0, 0, -1]), (s + "end", [0, 0, 5], [0, 0, 1]),
                (s + "side/left", [0, 0, 0], [-1, 0, 0]), (s + "side/right", [w, 0, 0], [1, 0, 0]),
                (s + "side/bottom", [0, 0, 0], [0, -1, 0]), (s + "side/top", [0, h, 0], [0, 1, 0])]
    bodies = []
    for x in doc["instances"]:
        faces = [dict(reference=f"{x['id']}:{r}", surface="plane", geometry=dict(point_mm=p, normal=n))
                 for r, p, n in planes(*size.get(x["part"], (10, 10)))]
        faces += [dict(reference=f"{x['id']}:{r}", surface=s, geometry=g) for r, s, g in (extra or {}).get(x["id"], [])]
        bodies.append(dict(id=f"{x['id']}:body3", instance=x["id"], part=x["part"], face_table=faces))
    return {"bodies": bodies}


def worker_diagnostics(doc, faces):
    """The worker's diagnostics of an assembly from its stored placements (--assembly-diagnostics)."""
    job = subprocess.run([cad_worker.worker_path(), "--assembly-diagnostics"],
                         input=json.dumps({"document": doc, "faces": faces}), capture_output=True, text=True,
                         timeout=60, check=True)
    return json.loads(job.stdout)


def same_diagnostics(js, rust, size):
    """Equal counts, IDs, kinds and lists; numbers within 1e-9 of the model size (section 5)."""
    if isinstance(js, dict):
        assert isinstance(rust, dict) and sorted(js) == sorted(rust), (js, rust)
        for k in js:
            same_diagnostics(js[k], rust[k], size)
    elif isinstance(js, list):
        assert isinstance(rust, list) and len(js) == len(rust), (js, rust)
        for a, b in zip(js, rust):
            same_diagnostics(a, b, size)
    elif isinstance(js, float) or isinstance(rust, float):
        assert abs(js - rust) <= 1e-9 * size, (js, rust)
    else:
        assert js == rust, (js, rust)


def test_a_version_13_assembly_is_diagnosed_alike(tools):
    # cad_document_v13.md sections 5 and 11: the worker's diagnostics from the stored placements equal
    # Studio's cadAssemblyDiagnostics on the same document and face tables, refusals included
    s = "body3/extrude2/sketch1/"
    def mate(cid, a, b, offset=None):
        c = {"id": cid, "kind": "mate", "faces": [a, b]}
        return {**c, "offset": offset} if offset is not None else c
    def with_constraints(constraints, edit=None):
        doc = assembly_fixture()
        doc["constraints"] = constraints
        if edit:
            edit(doc)
        return doc
    base = assembly_fixture()["constraints"]
    fixed2 = {"id": "ac13", "kind": "fixed", "instance": "inst3"}
    determined = base + [mate("ac13", f"inst3:{s}side/left", f"inst4:{s}side/right", -10),
                         mate("ac14", f"inst3:{s}side/bottom", f"inst4:{s}side/top", -10),
                         mate("ac15", f"inst4:{s}side/left", f"inst5:{s}side/right", -20),
                         mate("ac16", f"inst4:{s}side/bottom", f"inst5:{s}side/top", -10)]
    def turned(angle, axis, translation):
        def edit(doc):
            doc["instances"][1]["placement"] = {"translation": translation, "rotation": {"axis": axis, "angle": angle}}
        return edit
    hole, pin = s + "side/right", s + "side/left"
    axes = {"inst3": [(hole, "cylinder", {"axis_point_mm": [10, 5, 0], "axis": [0, 0, 1]})],
            "inst4": [(pin, "cylinder", {"axis_point_mm": [5, 5, 0], "axis": [0, 0, -1]})]}
    cases = [
        ("fixture", assembly_fixture(), None),
        ("second fixed", with_constraints(base + [fixed2]), None),
        ("conflicting mate", with_constraints(base + [mate("ac13", f"inst3:{s}end", f"inst5:{s}start")]), None),
        ("offset mate", with_constraints([base[0], mate("ac7", base[1]["faces"][0], base[1]["faces"][1], 2.5), base[2]]), None),
        ("determined", with_constraints(determined), None),
        ("determined, placed off", with_constraints(determined, turned(37, [0.3, -0.2, 1], [1.25, -3, 9])), None),
        ("37 degrees about a slanted axis", with_constraints(base, turned(37, [0.3, -0.2, 1], [1.25, -3, 9])), None),
        ("a half turn to mate", with_constraints(base, turned(180, [1, 0, 0], [5, 10, 5])), None),
        ("a quarter turn", with_constraints(base, turned(90, [0, 1, 0], [5, 0, 5])), None),
        ("no fixed instance", with_constraints(base[1:]), None),
        ("nothing", with_constraints([]), None),
        ("unresolved left out", with_constraints([base[0], {**base[1], "unresolved": [
            {"face": base[1]["faces"][1], "reason": "deleted", "candidates": []}]}, base[2]]), None),
        ("concentric", with_constraints([base[0], {"id": "ac7", "kind": "concentric", "faces": [f"inst3:{hole}", f"inst4:{pin}"]}]), axes),
        ("concentric of a plane", with_constraints([base[0], {"id": "ac7", "kind": "concentric", "faces": [f"inst3:{s}end", f"inst4:{pin}"]}]), axes),
        ("mate of a cylinder", with_constraints([base[0], mate("ac7", f"inst3:{hole}", f"inst4:{s}start")]), axes),
        # both faces unsuited: the face of the instance the constraint places is named, whichever side
        ("mate of two cylinders", with_constraints([base[0], mate("ac7", f"inst3:{hole}", f"inst4:{pin}")]), axes),
        ("mate of two cylinders, moving side first", with_constraints([base[0], mate("ac7", f"inst4:{pin}", f"inst3:{hole}")]), axes),
        ("a face without a table", with_constraints([base[0], mate("ac7", f"inst3:{s}end", f"inst4:{s}side/missing")]), None),
    ]
    named = {}
    diagnosed = set()
    for name, doc, extra in cases:
        assert "error" not in studio("read", doc), name
        faces = assembly_faces(doc, extra)
        mine = studio("assembly-diagnostics", {"document": doc, "faces": faces})
        worker = worker_diagnostics(doc, faces)
        if "error" in mine:
            assert not worker["ok"], (name, worker)
            assert (worker["code"], worker.get("params")) == (mine["error"]["code"], mine["error"]["params"]), name
            diagnosed.add(mine["error"]["code"])
            named[name] = mine["error"]["params"]["face"]
            continue
        assert worker["ok"], (name, worker)
        same_diagnostics(mine, worker["diagnostics"], 25)
        diagnosed.add((mine["degrees_of_freedom"] == 0, bool(mine["conflicting"]), bool(mine["redundant"])))
    assert named["mate of two cylinders"] == named["mate of two cylinders, moving side first"] == f"inst4:{pin}"
    # the cases reach every outcome: determined, free, conflicting, redundant and the face refusal
    assert {(True, False, False), (False, False, False), (False, True, False), (False, False, True),
            "CAD_ASSEMBLY_FACE"} <= diagnosed, diagnosed


def cr1_document(cr1, edit=None):
    """The acceptance cases' CR1 plate (version 14, upgraded from the case's version 5 fixture) with its material, and
    `edit` applied: a material property replaced as written (key order kept), or a study added."""
    doc = studio("read", cr1["plate"])
    material = {"id": "mat0", "name": "Material", **copy.deepcopy(cr1["material"])}
    doc["materials"] = [material]
    doc["bodies"] = [{"body": cr1["body"], "material": "mat0"}]
    doc["next_id"] = max(doc["next_id"], 10)
    if edit and "material_key" in edit:
        material[edit["material_key"]] = copy.deepcopy(edit["value"])
    if edit and "study" in edit:
        study = copy.deepcopy(edit["study"])
        if study["kind"] == "sweep":
            doc["studies"] = [{"id": "first", "name": "First", "kind": "joule"},
                              {"id": "sweep", "name": "Sweep", **study}]
        else:
            doc["studies"] = [{"id": "study9", "name": "Study", **study}]
    return doc


def test_a_version_14_table_or_coupling_is_refused_alike(tools):
    # cad_document_v14.md sections 4, 5 and 7: each of the acceptance cases' CR1 documents (tests/simcase/cad_v14_cr1.json)
    # is refused by Studio and the worker with the registered code and the exact path; the valid tables
    # and couplings read in both and are written back key for key
    cr1 = json.loads((HERE / "cad_v14_cr1.json").read_text())
    assert len(cr1["refused"]) == 20
    good = cr1_document(cr1)
    good["materials"][0]["thermal_expansion"] = {"kelvin": [250.0, 500.0], "values": [2.2e-06, 3.4e-06]}
    good["studies"] = [{"id": "study9", "name": "Heater", "kind": "joule",
                        "coupling": {"tolerance_k": 1e-08, "iterations": 20, "relaxation": 0.5}},
                       {"id": "study10", "name": "Hot wall", "kind": "thermo_structural", "reference_kelvin": 293.15,
                        "heat": "study9", "coupling": {"thermoelastic": True, "iterations": 3}}]
    mine, worker = studio("read", good), cad_replay.upgrade(good)
    assert worker["ok"], worker
    assert ordered(worker["document"]) == ordered(mine) == ordered(as_read(good))
    # and replay: the worker's typed materials take a table as well as a number
    for doc in (cr1_document(cr1), good):
        replayed = cad_replay.replay(doc)
        assert replayed["ok"], replayed
    for case in cr1["refused"]:
        doc = cr1_document(cr1, case["edit"])
        mine, worker = studio("read", doc)["error"], cad_replay.upgrade(doc)
        expected = (case["code"], case["path"])
        assert (mine["code"], mine["path"]) == expected, (case["label"], mine)
        assert worker["ok"] is False and (worker["code"], worker.get("path")) == expected, (case["label"], worker)
    # a version 13 document has no tables or coupling: both are refused at their paths as before
    v13 = {**good, "version": 13}
    mine, worker = studio("read", v13)["error"], cad_replay.upgrade(v13)
    assert (mine["code"], mine["path"]) == ("CAD_SCHEMA", "/materials/0/electrical_conductivity")
    assert (worker["code"], worker.get("path")) == ("CAD_SCHEMA", "/materials/0/electrical_conductivity")


def test_a_version_15_study_mesh_is_refused_alike(tools):
    # cad_document_v15.md section 5: a study's mesh settings read alike in Studio and the worker, written back
    # key for key; each fault is refused by both with the same code and path, in the section's order (the
    # object at M, then a value's type at M/<key>, then its range at M/<key>)
    cr1 = json.loads((HERE / "cad_v14_cr1.json").read_text())

    def document(*studies):
        doc = cr1_document(cr1)
        doc["studies"] = [copy.deepcopy(s) for s in studies]
        return doc

    heat = {"id": "study1", "name": "Heat", "kind": "transient_heat", "initial_kelvin": 300.0,
            "time": {"end_s": 10.0, "steps": 5}, "mesh": {"h_mm": 2.0}}
    joule = {"id": "study2", "name": "Heater", "kind": "joule", "mesh": {"h_mm": 1.0},
             "electric_mesh": {"h_mm": 0.5, "curve_tolerance_mm": 0.02},
             "coupling": {"tolerance_k": 1e-08, "iterations": 20, "relaxation": 0.5}}
    bracket = {"id": "study3", "name": "Bracket", "kind": "thermo_structural", "reference_kelvin": 293.15,
               "mesh": {"h_mm": 1.3}, "heat_mesh": {"h_mm": 2.0}}
    over = {"id": "study4", "name": "Over heat", "kind": "thermo_structural", "reference_kelvin": 293.15,
            "heat": "study1", "mesh": {"curve_tolerance_mm": 0.05}}
    plain = [{"id": f"study{5 + i}", "name": kind, "kind": kind, "mesh": {}}
             for i, kind in enumerate(("electric", "structural"))]
    good = document(heat, joule, bracket, over, *plain)
    mine, worker = studio("read", good), cad_replay.upgrade(good)
    assert worker["ok"], worker
    assert ordered(worker["document"]) == ordered(mine) == ordered(as_read(good))
    # the worker's typed read takes them too: the document replays and gives its PLC
    for for_mesh in (False, True):
        replayed = cad_replay.replay(good, for_mesh=for_mesh, h_mm=2.0)
        assert replayed["ok"], replayed
    sweep = {"id": "study9", "name": "Sweep", "kind": "sweep", "study": "study1",
             "parameter": {"kind": "material", "material": "mat0", "key": "thermal_conductivity"}, "values": [10, 20]}
    electric = {"id": "study1", "name": "E", "kind": "electric"}
    refused = [
        ("electric_mesh on an electric study", [{**electric, "electric_mesh": {"h_mm": 1}}],
         "CAD_SCHEMA", "/studies/0/electric_mesh"),
        ("heat_mesh on a joule study", [{**joule, "id": "study1", "heat_mesh": {"h_mm": 1}}],
         "CAD_SCHEMA", "/studies/0/heat_mesh"),
        ("heat_mesh beside heat", [heat, {**over, "heat_mesh": {"h_mm": 2}}], "CAD_SCHEMA", "/studies/1/heat_mesh"),
        ("mesh on a sweep", [heat, {**sweep, "mesh": {"h_mm": 1}}], "CAD_SCHEMA", "/studies/1/mesh"),
        ("mesh not an object", [{**electric, "mesh": [1]}], "CAD_SCHEMA", "/studies/0/mesh"),
        ("an unknown mesh key", [{**electric, "mesh": {"h": 1}}], "CAD_SCHEMA", "/studies/0/mesh"),
        ("mesh keys out of order", [{**electric, "mesh": {"curve_tolerance_mm": 0.1, "h_mm": 1}}],
         "CAD_SCHEMA", "/studies/0/mesh"),
        ("a size that is not a number", [{**electric, "mesh": {"h_mm": "1"}}], "CAD_SCHEMA", "/studies/0/mesh/h_mm"),
        ("a boolean tolerance", [{**electric, "mesh": {"curve_tolerance_mm": True}}],
         "CAD_SCHEMA", "/studies/0/mesh/curve_tolerance_mm"),
        ("a type before a range", [{**electric, "mesh": {"h_mm": 0, "curve_tolerance_mm": None}}],
         "CAD_SCHEMA", "/studies/0/mesh/curve_tolerance_mm"),
        ("a size of 0", [{**electric, "mesh": {"h_mm": 0}}], "CAD_RANGE", "/studies/0/mesh/h_mm"),
        ("a negative size", [{**joule, "id": "study1", "electric_mesh": {"h_mm": -1}}],
         "CAD_RANGE", "/studies/0/electric_mesh/h_mm"),
        ("a tolerance of 0", [{**electric, "mesh": {"curve_tolerance_mm": 0}}],
         "CAD_RANGE", "/studies/0/mesh/curve_tolerance_mm"),
        ("a tolerance above the size", [{**bracket, "id": "study1", "heat_mesh": {"h_mm": 1, "curve_tolerance_mm": 1.5}}],
         "CAD_RANGE", "/studies/0/heat_mesh/curve_tolerance_mm"),
    ]
    for label, studies, code, path in refused:
        doc = document(*studies)
        mine, worker = studio("read", doc)["error"], cad_replay.upgrade(doc)
        assert (mine["code"], mine["path"]) == (code, path), (label, mine)
        assert worker["ok"] is False and (worker["code"], worker.get("path")) == (code, path), (label, worker)
    # a version 14 document has no study meshes: the key is unknown at its path, as before
    v14 = {**document({**electric, "mesh": {"h_mm": 1}}), "version": 14}
    mine, worker = studio("read", v14)["error"], cad_replay.upgrade(v14)
    assert (mine["code"], mine["path"]) == ("CAD_SCHEMA", "/studies/0/mesh")
    assert (worker["code"], worker.get("path")) == ("CAD_SCHEMA", "/studies/0/mesh")


def v16_import_document(name=None, appearance=None, version=16):
    """A part document of one import of a hand-written STEP text (as in the version 7 test), with the
    import's version 16 display keys in the writers' order when given."""
    import hashlib
    text = "ISO-10303-21;\r\nHEADER;\r\nENDSEC;\r\nDATA;\r\n#187=MANIFOLD_SOLID_BREP('',#188);\r\nENDSEC;\r\nEND-ISO-10303-21;\r\n"
    raw = text.encode("utf-8")
    command = {"op": "import", "id": "import2", "file": "file1", "body": "body3", "item": 187, "occurrence": [0, 1]}
    if name is not None:
        command["name"] = name
    if appearance is not None:
        command["appearance"] = appearance
    return {"format": "openphysics-cad", "version": version, "name": "Bracket", "unit": "mm", "next_id": 5,
            "files": [{"id": "file1", "name": "bracket.step", "sha256": hashlib.sha256(raw).hexdigest(),
                       "bytes": len(raw), "text": text}],
            "workplanes": [], "commands": [command],
            "materials": [{"id": "mat4", "name": "Aluminium", "thermal_conductivity": 167}],
            "bodies": [{"body": "body3", "material": "mat4"}], "interfaces": [], "conditions": [], "studies": []}


def test_a_version_16_import_name_and_appearance_read_alike(tools):
    # cad_document_v16.md section 4.1: an import may carry `name` (1 to 80 characters, not only spaces) and
    # `appearance` {"color": [r, g, b]}, each in [0, 1]; Studio and the worker read them alike, write them
    # back key for key, and refuse each fault with the same code and path: the key's type or shape is
    # CAD_SCHEMA at the key (or at the element), a component outside [0, 1] CAD_RANGE at the component
    for name, appearance in (("Bracket", {"color": [0.8, 0.5, 0.25]}), ("x" * 80, {"color": [0, 1, 1]}),
                             (" Bracket, left ", None), (None, {"color": [0.0, 0.0, 0.0]})):
        good = v16_import_document(name, appearance)
        mine, worker = studio("read", good), cad_replay.upgrade(good)
        assert worker["ok"], worker
        assert ordered(worker["document"]) == ordered(mine) == ordered(as_read(good)), (name, appearance)
    at = "/commands/0"
    refused = [
        ("an empty name", dict(name=""), "CAD_SCHEMA", at + "/name"),
        ("a name of spaces", dict(name="   "), "CAD_SCHEMA", at + "/name"),
        ("a name of ideographic spaces", dict(name="\u3000\u3000"), "CAD_SCHEMA", at + "/name"),
        ("a name of 81 characters", dict(name="x" * 81), "CAD_SCHEMA", at + "/name"),
        ("a name that is not text", dict(name=5), "CAD_SCHEMA", at + "/name"),
        ("an appearance that is not an object", dict(appearance=[0.5, 0.5, 0.5]), "CAD_SCHEMA", at + "/appearance"),
        ("an appearance with an extra key", dict(appearance={"color": [0.5, 0.5, 0.5], "opacity": 1}),
         "CAD_SCHEMA", at + "/appearance/opacity"),
        ("an appearance without color", dict(appearance={}), "CAD_SCHEMA", at + "/appearance/color"),
        ("a color of 2 numbers", dict(appearance={"color": [0.5, 0.5]}), "CAD_SCHEMA", at + "/appearance/color"),
        ("a color of 4 numbers", dict(appearance={"color": [0.5, 0.5, 0.5, 1]}), "CAD_SCHEMA", at + "/appearance/color"),
        ("a color that is not a list", dict(appearance={"color": "red"}), "CAD_SCHEMA", at + "/appearance/color"),
        ("a component that is not a number", dict(appearance={"color": [0.5, "0.5", 0.5]}),
         "CAD_SCHEMA", at + "/appearance/color/1"),
        ("a boolean component", dict(appearance={"color": [True, 0.5, 0.5]}), "CAD_SCHEMA", at + "/appearance/color/0"),
        ("a type before a range", dict(appearance={"color": [-0.1, 0.5, None]}), "CAD_SCHEMA", at + "/appearance/color/2"),
        ("a component of -0.1", dict(appearance={"color": [0.5, -0.1, 0.5]}), "CAD_RANGE", at + "/appearance/color/1"),
        ("a component of 1.5", dict(appearance={"color": [0.5, 0.5, 1.5]}), "CAD_RANGE", at + "/appearance/color/2"),
    ]
    for label, keys, code, path in refused:
        doc = v16_import_document(**keys)
        mine, worker = studio("read", doc)["error"], cad_replay.upgrade(doc)
        assert (mine["code"], mine["path"]) == (code, path), (label, mine)
        assert worker["ok"] is False and (worker["code"], worker.get("path")) == (code, path), (label, worker)
    # a version 15 import has no display keys: either is an unknown key at its path, as before
    for keys, path in ((dict(name="Bracket"), at + "/name"), (dict(appearance={"color": [0.5, 0.5, 0.5]}), at + "/appearance")):
        doc = v16_import_document(**keys, version=15)
        mine, worker = studio("read", doc)["error"], cad_replay.upgrade(doc)
        assert (mine["code"], mine["path"]) == ("CAD_SCHEMA", path), (keys, mine)
        assert (worker["code"], worker.get("path")) == ("CAD_SCHEMA", path), (keys, worker)


def test_a_version_15_import_upgrades_to_16_by_its_version_only(tools):
    # cad_document_v16.md section 11: a version 15 file is checked against the version 15 grammar, then only
    # `version` becomes 16, alike in Studio, the worker and the oracle
    v15 = v16_import_document(version=15)
    mine, worker = studio("read", v15), cad_replay.upgrade(v15)
    assert worker["ok"], worker
    assert ordered(worker["document"]) == ordered(mine) == ordered(upgrade_v16(upgrade_v15(v15))) == ordered({**v15, "version": 17})
    assert v15["version"] == 15, "the input is left unchanged"
    # a version 16 document upgrades to itself
    assert ordered(cad_replay.upgrade(mine)["document"]) == ordered(mine)


def test_an_import_name_and_appearance_change_no_geometry_and_no_mesh_input(tools):
    # cad_document_v16.md sections 4.1 and 11: name and appearance are display only, so a document with them
    # replays to the same bodies, face table and PLC as without them, and the inputs of the mesh key beside
    # the PLC (cad_mesh._size_inputs) are the same: the mesh key is the same
    from simcase.studio import cad_mesh
    ring = json.loads((HERE / "cad_analysis_cases.json").read_text(encoding="utf-8"))["fixtures"]["ring"]
    exported = cad_replay.step_export(ring)
    assert exported["ok"], exported
    listed = cad_replay.step_list("ring.step", exported["text"])
    assert listed["ok"], listed
    (solid,) = listed["solids"]
    plain = {"format": "openphysics-cad", "version": 16, "name": "Ring", "unit": "mm", "next_id": 4,
             "files": [{"id": "file1", "name": "ring.step", "sha256": exported["sha256"], "bytes": exported["bytes"],
                        "text": exported["text"]}],
             "workplanes": [],
             "commands": [{"op": "import", "id": "import2", "file": "file1", "body": "body3", "item": solid["item"],
                           "occurrence": solid["occurrence"]}],
             "materials": [], "bodies": [{"body": "body3", "mesh_size": 1.5}], "interfaces": [],
             "conditions": [], "studies": []}
    named = copy.deepcopy(plain)
    named["commands"][0].update(name="Ring, renamed", appearance={"color": [0.9, 0.1, 0.2]})
    for for_mesh in (False, True):
        a = cad_replay.replay(plain, for_mesh=for_mesh, h_mm=2.0 if for_mesh else None)
        b = cad_replay.replay(named, for_mesh=for_mesh, h_mm=2.0 if for_mesh else None)
        assert a["ok"] and b["ok"], (a, b)
        assert json.dumps(a, sort_keys=True) == json.dumps(b, sort_keys=True), for_mesh
    assert cad_mesh._size_inputs(plain) == cad_mesh._size_inputs(named)
