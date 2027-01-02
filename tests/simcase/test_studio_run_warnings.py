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
        # check_resolution off: these tests follow the reader's and the engine's warnings, not the mesh. On this card at
        # 0.2 ms the mesh check reads the via's lowest temperature 4.96 % of its rise low; against meshes refined twice
        # and four times (via control too) it is 338.28 K against 338.76 and 339.01 K, about 2.5 % extrapolated: a run
        # between 2 and 5 % off, where no criterion judges the warning
        entry.update(type=kind, initial_temperature="300 K", check_resolution=False)
        doc["study"] = {"type": "transient", "time": {"unit": "s", "values": [5e-6 * i for i in range(41)]}}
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


CASES = {"shell": ("shell", lambda: example("plate_shelf_two_supports"), "youngs_modulus", "1e20 Pa"),
         "steady 3D heat": ("model3d", stack, "thermal_conductivity", "1e9 W/(m K)"),
         "transient 3D heat": ("model3d", lambda: stack("thermal.transient3d"), "thermal_conductivity", "1e9 W/(m K)")}


@pytest.mark.parametrize("case", list(CASES))
def test_a_reader_s_warning_is_in_the_record(client, case):
    base, build, key, value = CASES[case]
    assert "warnings" not in record(client, base, build())
    doc = build()
    assert put(doc, key, value)
    if case == "steady 3D heat":
        doc["physics"]["heat"]["check_resolution"] = False   # the reader's warning is followed here, not the mesh
    said = [d for d in Document.from_dict(copy.deepcopy(doc)).diagnostics if d.severity == "warning"]
    assert [d.code for d in said] == ["W-MAGNITUDE"]
    assert record(client, base, doc)["warnings"] == [
        {"code": "W-MAGNITUDE", "path": said[0].path, "message": said[0].message, "acknowledged": None}]


def test_an_accepted_warning_says_so(client):
    doc = example("plate_shelf_two_supports")
    assert put(doc, "youngs_modulus", {"value": "1e20 Pa", "accept": {"W-MAGNITUDE": "a stiff test plate"}})
    assert [w["acknowledged"] for w in record(client, "shell", doc)["warnings"]] == ["a stiff test plate"]


def test_a_warning_the_solve_adds_is_in_the_record(client, monkeypatch):
    record_of = shell_runs.record_of

    def late(run_id, tree, result):
        result.doc.diagnostics.append(LATE)
        return record_of(run_id, tree, result)
    monkeypatch.setattr(shell_runs, "record_of", late)
    found = record(client, "shell", example("plate_shelf_two_supports"))["warnings"]
    assert [(w["path"], w["message"]) for w in found] == [("study", "found after the solve")]


def test_a_flow_run_keeps_the_warning_of_its_solve(client):
    from test_flow2d_laminar_limit import pipe
    assert [w["code"] for w in record(client, "physics2d", pipe(0.5))["warnings"]] == ["W-LAMINAR-LIMIT"]
    assert "warnings" not in record(client, "physics2d", pipe(0.05))


def heavy(doc) -> dict:
    """The document with a material that nothing uses and whose density is outside the usual range."""
    doc.setdefault("materials", {})["spare"] = {"mass_density": "1e6 kg/m^3"}
    return doc


def a_node_off_the_grid(doc):
    doc["geometry"]["frame"]["nodes"]["A"][0] = 4.938e-13                  # m: 0.49 pm, stored as 0
    return doc


def a_weak_gravity(doc):
    doc["physics"]["frame"]["gravitational_acceleration"] = ["0 m/s^2", "0 m/s^2", "-1e-3 m/s^2"]
    return doc


#: the two warnings a frame document can get, W-MAGNITUDE at each of its places (the solve's own are in test_frame_warnings.py)
FRAMES = {"material, static": ("frame_portal_lateral_load", heavy, "W-MAGNITUDE", "materials.spare.mass_density"),
          "material, modes": ("frame_beam_modes", heavy, "W-MAGNITUDE", "materials.spare.mass_density"),
          "material, buckling": ("frame_column_buckling", heavy, "W-MAGNITUDE", "materials.spare.mass_density"),
          "gravity": ("frame_portal_lateral_load", a_weak_gravity, "W-MAGNITUDE", "physics.frame.gravitational_acceleration[2]"),
          "node": ("frame_portal_lateral_load", a_node_off_the_grid, "W-PM-ROUNDING", "geometry.frame.nodes.A[0]")}


@pytest.mark.parametrize("case", list(FRAMES))
def test_a_frame_run_keeps_the_warnings_of_its_document(client, case):
    name, change, code, path = FRAMES[case]
    assert "warnings" not in record(client, "frame", example(name))
    doc = change(example(name))
    (said,) = [d for d in Document.from_dict(copy.deepcopy(doc)).diagnostics if d.severity == "warning"]
    assert record(client, "frame", doc)["warnings"] == [{"code": code, "path": path, "message": said.message, "acknowledged": None}]


def cell(kind) -> dict:
    """A periodic cell of two layers for a 3D homogenization kind."""
    return {"openphysics": "0.3", "name": "layers", "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "um", "domain": {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 2, "zmin": 0, "zmax": 2},
                "background": {"material": None}, "features": [{"name": "s", "type": "layers", "z0": 0, "layers": [
                    {"name": "low", "thickness": 1, "material": "a"}, {"name": "high", "thickness": 1, "material": "b"}]}]}}},
            "materials": {n: {"youngs_modulus": f"{e} GPa", "poisson_ratio": 0.3, "thermal_conductivity": f"{e} W/(m K)"} for n, e in (("a", 10), ("b", 70))},
            "physics": {"p": {"type": kind, "cell": "whole"}}, "mesh": {"element_size": "1 um"}}


def solved_in_a_child() -> dict:
    """A document per kind of the 3D page that is solved in a process of its own, with the warnings of its run."""
    from simcase.flow3d import NAVIER_STOKES, STOKES
    from test_flow3d import ordered_duct
    from test_moisture3d_documents import DIFFUSION, STRESS, package
    heat = stack("thermal.transient3d")
    del heat["physics"]["heat"]["check_resolution"]          # here the mesh check's warning must survive the child too
    inlet = ("W-PRESCRIBED-FLOW", "physics.f.prescribed_velocity.z0")
    coarse = ("W-CELLS-ACROSS", "mesh.element_size")
    spare = ("W-MAGNITUDE", "materials.spare.mass_density")
    uptake = ("W-EXPOSURE-MESH", "mesh.element_size")
    return {"thermal.transient3d": (heavy(heat), [spare, ("W-HEAT-RESOLUTION", "physics.heat")]),
            STOKES: (heavy(ordered_duct("walls first", "2 mm")), [spare, coarse, inlet]),
            NAVIER_STOKES: (heavy(ordered_duct("walls first", "2 mm", NAVIER_STOKES)), [spare, coarse, inlet]),
            "moisture.transient3d": (heavy(package(DIFFUSION)), [spare, uptake]),
            "mechanics.hygrothermal3d": (heavy(package(STRESS)), [spare, uptake, ("W-P1-LOCKING", "mesh.element_size"), ("I-STRESS-UNBOUNDED", "physics.s")]),
            "mechanics.explicit_dynamics3d": (heavy(example("explicit_bar_impact")), [spare]),
            "em.moving_conductor3d": (heavy(example("moving_conductor3d_plate_under_coil")), [spare]),
            "mechanics.prestressed_modes3d": (heavy(example("prestressed_modes_tension_bar")), [spare]),
            "mechanics.rotating_modes3d": (heavy(example("rotating_blade_oblique")), [spare]),
            "thermoelectric.steady3d": (heavy(example("thermoelectric_generator_leg")), [spare]),
            "thermoelectric.transient3d": (heavy(example("thermoelectric_pulse_cooling")), [spare]),
            "mechanics.homogenization3d": (heavy(cell("mechanics.homogenization3d")), [spare]),
            "thermal.homogenization3d": (heavy(cell("thermal.homogenization3d")), [spare])}


def test_a_run_solved_in_its_own_process_keeps_every_warning(client):
    """Its result comes back without a document: until 2026-12-23 3D flow and moisture runs said nothing."""
    if not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("the 3D page meshes with meshloom's kernel")
    cases = solved_in_a_child()
    assert set(cases) == {k for k, row in run_kinds.RUN_KINDS.items() if row.child_solve}
    for kind, (doc, want) in cases.items():
        assert next(iter(doc["physics"].values()))["type"] == kind
        assert [(w["code"], w["path"]) for w in record(client, "model3d", doc)["warnings"]] == want, kind


def bar(kind, **entry) -> dict:
    """A 100 x 5 x 5 mm steel bar held at one end, one linear tetrahedron across: far too stiff in bending."""
    return {"openphysics": "0.3", "name": "bar", "geometry": {"version": 1, "components": {"bar": {
                "dimension": "3d", "length_unit": "mm", "background": {"material": "steel"}, "features": [],
                "domain": {"xmin": 0, "xmax": 100, "ymin": 0, "ymax": 5, "zmin": 0, "zmax": 5}}}},
            "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "mass_density": "7850 kg/m^3"}},
            "physics": {"s": {"type": kind, "supports": {"x0": "fixed"}, **entry}}, "mesh": {"element_size": "5 mm"}}


@pytest.mark.filterwarnings("ignore::UserWarning")
@pytest.mark.parametrize("kind,entry", [("mechanics.elasticity3d", {"traction": {"x1": ["0 Pa", "0 Pa", "1 kPa"]}}),
                                        ("mechanics.modes3d", {"mode_count": 2}),
                                        ("mechanics.prestressed_modes3d", {
                                            "mode_count": 2, "element_order": 1, "traction": {"x1": ["1 kPa", "0 Pa", "0 Pa"]}})])
def test_a_warning_the_engine_raises_is_in_the_record_as_in_a_run(client, kind, entry):
    """The page solves on the mesh it keeps, not through ``simcase.run``: until 2026-12-24 it lost what an engine raised as
    a Python warning, so the frequencies of this bar, far too high, stood on the page without a word."""
    if not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("the 3D page meshes with meshloom's kernel")
    doc = bar(kind, **entry)
    said = run_warnings.of(simcase.run(Document.from_dict(copy.deepcopy(doc)), verbose=False))
    assert "W-P1-LOCKING" in [w["code"] for w in said]
    assert record(client, "model3d", doc)["warnings"] == said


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
    doc = package(kind)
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
    assert {w["code"] for w in expected} == {"W-STEP-UNBOUNDED", "W-EXPOSURE-MESH",
                                             *(["W-MAGNITUDE", "W-P1-LOCKING", "I-STRESS-UNBOUNDED"] if "hygro" in kind else [])}
    assert record(client, "model3d", doc)["warnings"] == expected


def test_the_korean_sentences_are_the_registry_s():
    assert run_warnings.WORDS.read_text(encoding="utf-8") == run_warnings.words()
