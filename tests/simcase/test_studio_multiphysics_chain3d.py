# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Studio's multiphysics routes run the 3D chain: electric conduction, heat and thermal stress on one 3D component.

The routes, the job and the engine call are the ones of the 2D model (``/api/multiphysics/*``, ``Jobs``,
``simcase.multiphysics.run``). What is new is which documents pass (``multiphysics_chain3d``), the reply of a
chain (the surface and the engine's values on it, instead of volume arrays), a size bound said before anything
is solved, and a stop that keeps the physics already solved.

Checks fixed before the code:

- SC1: the result Studio's job gets from the engine is ``simcase.run``'s for the same document: every array the
  same bytes, the coupling records, the summaries without timing and the diagnostics the same. For the shipped
  bar, the same bar at about 10,000 nodes and the two chains of two physics. The job calls the engine once, and
  Studio's two modules name no solve function of their own.
- SC2: the reply is the engine's arrays: the surface is every outer face of the mesh; each drawn value is the
  float32 of the engine's value at that node or in that triangle's tetrahedron; the range on the surface and the
  extremes of the whole array (value, where, on the surface or inside) are the float64 ones; a vector's magnitude
  is the norm of its stored row; the summaries are the engine's. An extreme inside the body is said to be inside.
- SC3: what a coupling handed over is read from the two summaries the engine wrote, with their keys.
- SC4: which documents run: the chain and its two-physics parts; a chain type beside another type is refused
  in words that name the other and say what to do; one 3D physics, the 2D chain and a 2D model beside a 3D type
  keep the sentences they had. What the engine refuses comes back at the entry it belongs to.
- SC5: a chain above the page's bound is refused before the engine is called, with both numbers and what to do;
  the engine's own mesh limit comes back in the engine's words, with this page's bound added when that limit is
  above the bound (at Run, also when the first physics has built a mesh above the limit, and in the check where
  the check counts the mesh).
- SC6: a stop keeps the physics solved before it, as a run that is not complete; its maps are the whole run's;
  a stop before anything is solved keeps nothing; a stop of the 2D model is as it was.
- SC7: the capabilities keep every value they had for the types of 2D models and say under a key of their own
  what a 3D model adds; the template of the 2D model is its bytes, and ``?model=chain3d`` is the shipped bar.
- SC8: when a job has ended the server holds its reply and nothing of the engine's: no result object, no array.
"""

import ast
import base64
import copy
import gc
import json
import shutil
import subprocess
import threading
import time
import weakref
from pathlib import Path

import numpy as np
import pytest

import simcase
from simcase import Document, multiphysics
from multiphysics_chain3d_fixtures import surface_of

ROOT = Path(__file__).resolve().parents[2]
EXAMPLES = ROOT / "examples" / "simcase"
STUDIO = Path(simcase.__file__).parent / "studio"
CHAIN = ("electric.steady3d", "thermal.steady3d", "mechanics.thermoelastic3d")


@pytest.fixture(scope="module")
def client():
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient
    from simcase.studio import app
    return TestClient(app)


@pytest.fixture
def api():
    from simcase.studio import multiphysics_api
    return multiphysics_api


@pytest.fixture
def chain3d():
    from simcase.studio import multiphysics_chain3d
    return multiphysics_chain3d


def bar(**change):
    tree = json.loads((EXAMPLES / "multiphysics_joule_thermoelastic_bar3d.json").read_text(encoding="utf-8"))
    for key, value in change.items():
        tree[key] = value
    return tree


def pair(first, second):
    """The bar with two of its three physics and the coupling between them."""
    tree = bar()
    tree["physics"] = {name: entry for name, entry in tree["physics"].items() if name in (first, second)}
    tree["couplings"] = {name: link for name, link in tree["couplings"].items()
                         if link["from"].split(".")[0] in (first, second) and link["to"].split(".")[0] in (first, second)}
    return tree


def finish(client, job, seconds=120.0):
    end = time.monotonic() + seconds
    while time.monotonic() < end:
        status = client.get(f"/api/multiphysics/jobs/{job}").json()
        if status["status"] != "running":
            return status
        time.sleep(0.02)
    raise AssertionError("the job did not finish")


def run_in_studio(client, tree):
    reply = client.post("/api/multiphysics/run", json={"doc": tree})
    assert reply.status_code == 200, reply.text
    status = finish(client, reply.json()["job"])
    assert status["status"] == "done", status
    return client.get(f"/api/multiphysics/jobs/{reply.json()['job']}/result").json()


def without_timing(value):
    if isinstance(value, dict):
        return {k: without_timing(v) for k, v in value.items() if k != "timing"}
    if isinstance(value, list):
        return [without_timing(v) for v in value]
    return value


def decoded(text, kind="<f4"):
    return np.frombuffer(base64.b64decode(text), dtype=kind)


# ----------------------------------------------------------------------------- SC1

@pytest.mark.parametrize("label, tree", [
    ("the shipped bar", bar()),
    ("the bar at about 10,000 nodes", bar(mesh={"element_size": "0.625 mm"})),
    ("conduction and heat", pair("dc", "heat")),
    ("heat and stress", pair("heat", "structure")),
], ids=["shipped-bar", "about-10000-nodes", "conduction-and-heat", "heat-and-stress"])
def test_sc1_the_result_studio_gets_is_simcase_runs(label, tree, client, api, monkeypatch):
    got = []
    real = api.multiphysics.run

    def seen(doc, verbose=True, **hooks):
        got.append(real(doc, verbose, **hooks))
        return got[-1]
    monkeypatch.setattr(api.multiphysics, "run", seen)
    reply = run_in_studio(client, copy.deepcopy(tree))
    monkeypatch.undo()
    assert len(got) == 1                                              # one call of the engine for the whole job
    studio, direct = got[0], simcase.run(Document.from_dict(copy.deepcopy(tree)), verbose=False)
    assert list(studio.results) == list(direct.results) == list(reply["physics"])
    for name in direct.results:
        ours, theirs = studio.results[name].arrays(), direct.results[name].arrays()
        assert list(ours) == list(theirs)
        for key in theirs:
            assert ours[key].dtype == theirs[key].dtype and ours[key].shape == theirs[key].shape, (name, key)
            assert ours[key].tobytes() == theirs[key].tobytes(), (name, key)
    assert studio.couplings == direct.couplings and studio.solve_order == direct.solve_order
    assert without_timing(studio.summary()) == without_timing(direct.summary())
    assert reply["couplings"] == json.loads(json.dumps(direct.summary()["couplings"]))
    assert reply["diagnostics"] == json.loads(json.dumps(direct.summary()["diagnostics"]))


def test_sc1_studio_names_no_solve_of_its_own():
    """The two modules reach the engine through ``multiphysics.run`` and ``simcase.run`` alone: a check of what
    they import and name, not of what they compute (SC2 compares every number of the reply with the engine's)."""
    for name in ("multiphysics_api.py", "multiphysics_chain3d.py"):
        tree = ast.parse((STUDIO / name).read_text(encoding="utf-8"))
        imported = {alias.name for node in ast.walk(tree) if isinstance(node, ast.ImportFrom) and node.module == "simcase"
                    for alias in node.names}
        # DEFAULT_ELEMENT_COUNT_LIMIT: a number, the engine's mesh limit when the document gives none
        assert imported <= {"Document", "DocumentError", "multiphysics", "providers", "reader", "run",
                            "build_thermal3d_mesh", "estimate_mesh3d", "examples",
                            "DEFAULT_ELEMENT_COUNT_LIMIT"}, (name, imported)
        used = {node.attr for node in ast.walk(tree) if isinstance(node, ast.Attribute)
                and isinstance(node.value, ast.Name) and node.value.id == "multiphysics"}
        assert used <= {"run", "ENVELOPE", "RESULT_FORMAT", "solve_order", "LoopNotConverged",
                        "LIBRARY_REFERENCE_TEMPERATURE"}, (name, used)
        names = {node.id for node in ast.walk(tree) if isinstance(node, ast.Name)} | \
                {node.attr for node in ast.walk(tree) if isinstance(node, ast.Attribute)}
        assert not {n for n in names if n.startswith("solve_") and n != "solve_order"}, name
        # no solver library, no part of the engine but the names above, and of numpy's linear algebra the norm alone
        modules = {alias.name.split(".")[0] for node in ast.walk(tree) if isinstance(node, ast.Import) for alias in node.names} | \
                  {(node.module or "").split(".")[0] for node in ast.walk(tree) if isinstance(node, ast.ImportFrom) and node.level == 0}
        assert modules <= {"__future__", "base64", "json", "threading", "time", "uuid", "pathlib", "numpy", "simcase",
                           "physmat"}, (name, modules)                 # physmat: material data of the 2D model, no solver
        deep = {node.module for node in ast.walk(tree) if isinstance(node, ast.ImportFrom) and node.level == 0
                and (node.module or "").startswith("simcase.")}
        assert not deep, (name, deep)
        assert not names & {"solve", "spsolve", "lstsq", "inv", "pinv", "factorized", "splu", "cg", "gmres", "eigh", "eigsh"}, name
        linalg = {node.attr for node in ast.walk(tree) if isinstance(node, ast.Attribute) and isinstance(node.value, ast.Attribute)
                  and node.value.attr == "linalg"}
        assert linalg <= {"norm"}, (name, linalg)


# ----------------------------------------------------------------------------- SC2

def check_reply_against(reply, result):
    first = next(iter(result.results.values()))
    mesh = first.mesh
    faces, owner = surface_of(mesh)
    nodes = np.asarray(mesh.nodes, dtype=float)
    used = np.unique(faces)
    told = reply["mesh"]
    assert told["dimension"] == 3 and told["unit"] == "m"
    assert told["counts"] == {"nodes": mesh.num_nodes, "tetrahedra": mesh.num_tets, "surface_nodes": len(used),
                              "surface_triangles": len(faces)}
    positions = decoded(told["positions"]).reshape(-1, 3)
    assert positions.tobytes() == nodes[used].astype("<f4").tobytes()
    triangles = np.asarray(told["triangles"])
    assert np.array_equal(used[triangles], faces)                     # every outer face, in the mesh's own order
    assert told["regions"] == np.asarray(mesh.regions)[owner].tolist() and told["region_names"] == list(mesh.region_names)
    names = told["boundaries"]["names"]
    assert names == sorted(mesh.tagged_faces)
    of_face = {frozenset(map(int, face)): name for name, group in mesh.tagged_faces.items() for face in np.asarray(group)}
    assert [names[i] for i in told["boundaries"]["triangle"]] == [of_face[frozenset(map(int, f))] for f in faces]
    centroids = nodes[np.asarray(mesh.tets)].mean(axis=1)
    on_node, on_tet = np.isin(np.arange(mesh.num_nodes), used), np.isin(np.arange(mesh.num_tets), owner)
    for name, res in result.results.items():
        told_physics = reply["physics"][name]
        summary = res.summary()
        assert without_timing(told_physics["summary"]) == without_timing(json.loads(json.dumps(summary, default=float)))
        arrays = res.arrays()
        seen = set()
        for field in told_physics["fields"]:
            array = np.asarray(arrays[field["name"]], dtype=float)
            component = field["component"]
            if array.ndim == 1:
                assert component is None
                values = array
            elif component == "magnitude":
                assert array.ndim == 2
                values = np.sqrt((array ** 2).sum(axis=1))
                assert np.array_equal(values, np.linalg.norm(array, axis=1))
            elif array.ndim == 2:
                values = array[:, summary["field_components"][field["name"]].index(component)]
            else:
                flat = summary["field_components"][field["name"]].index(component)
                values = array[:, flat // 3, flat % 3]
            seen.add((field["name"], component))
            assert field["unit"] == summary["field_units"][field["name"]]
            node = summary["field_locations"][field["name"]] == "nodes"
            assert field["location"] == ("node" if node else "element")
            pick, where, on = (used, nodes, on_node) if node else (owner, centroids, on_tet)
            assert len(values) == (mesh.num_nodes if node else mesh.num_tets)
            drawn = decoded(field["values"])
            assert drawn.tobytes() == values[pick].astype("<f4").tobytes(), (name, field["name"], component)
            assert field["surface"] == {"min": float(values[pick].min()), "max": float(values[pick].max())}
            for end, index in (("min", int(np.argmin(values))), ("max", int(np.argmax(values)))):
                assert field["volume"][end] == {"value": float(values[index]), "index": index,
                                                "position": [float(c) for c in where[index]],
                                                "on_surface": bool(on[index])}, (name, field["name"], component, end)
        yield name, seen


def test_sc2_the_reply_is_the_engines_arrays_on_the_surface(client, api, monkeypatch):
    got = []
    real = api.multiphysics.run
    monkeypatch.setattr(api.multiphysics, "run", lambda doc, verbose=True, **hooks: got.append(real(doc, verbose, **hooks)) or got[-1])
    reply = run_in_studio(client, bar())
    monkeypatch.undo()
    assert reply["result"] == "multiphysics-run-v1" and reply["solve_order"] == [["dc"], ["heat"], ["structure"]]
    seen = dict(check_reply_against(reply, got[0]))
    assert seen["dc"] == {("electric_potential", None), ("joule_power_density", None), ("current_density", "x"),
                          ("current_density", "y"), ("current_density", "z"), ("current_density", "magnitude")}
    assert seen["heat"] == {("temperature", None), ("heat_flux", "x"), ("heat_flux", "y"), ("heat_flux", "z"),
                            ("heat_flux", "magnitude")}
    assert seen["structure"] == {("displacement", "x"), ("displacement", "y"), ("displacement", "z"),
                                 ("displacement", "magnitude"), ("von_mises_stress", None), ("stress", "stress_xx"),
                                 ("stress", "stress_yy"), ("stress", "stress_zz"), ("stress", "stress_xy"),
                                 ("stress", "stress_xz"), ("stress", "stress_yz")}
    units = {(f["name"]): f["unit"] for p in reply["physics"].values() for f in p["fields"]}
    assert units == {"electric_potential": "V", "current_density": "A/m^2", "joule_power_density": "W/m^3",
                     "temperature": "K", "heat_flux": "W/m^2", "displacement": "m", "von_mises_stress": "Pa",
                     "stress": "Pa"}
    # what the all-examples test of the route reads
    assert reply["mesh"]["triangles"] and len(reply["mesh"]["regions"]) == len(reply["mesh"]["triangles"])


def test_sc2_each_surface_triangle_has_the_region_of_its_tetrahedron(client, api, monkeypatch):
    """Two layers of two materials: the reply's region of each surface triangle is the region of the tetrahedron
    behind it (found here without Studio's code), the underside lies in the lower layer and the upper side in the
    upper one."""
    tree = bar()
    tree["materials"]["cap_alloy"] = dict(tree["materials"]["alloy"], electrical_conductivity="2e5 S/m")
    tree["geometry"]["components"]["bar"]["features"][0]["layers"] = [
        {"name": "base", "thickness": 2, "material": "alloy"}, {"name": "cap", "thickness": 3, "material": "cap_alloy"}]
    got = []
    real = api.multiphysics.run
    monkeypatch.setattr(api.multiphysics, "run", lambda doc, verbose=True, **hooks: got.append(real(doc, verbose, **hooks)) or got[-1])
    reply = run_in_studio(client, tree)
    monkeypatch.undo()
    dict(check_reply_against(reply, got[0]))
    mesh, told = next(iter(got[0].results.values())).mesh, reply["mesh"]
    assert len(told["region_names"]) == 2 and set(told["regions"]) == {0, 1}
    names, of_triangle = told["boundaries"]["names"], told["boundaries"]["triangle"]
    heights = np.asarray(mesh.nodes)[np.asarray(mesh.tets)].mean(axis=1)[:, 2]
    lower = int(np.asarray(mesh.regions)[np.argmin(heights)])
    side = lambda name: {told["regions"][k] for k, f in enumerate(of_triangle) if names[f] == name}
    assert side("z0") == {lower} and side("z1") == {1 - lower} and side("left") == {0, 1}


def test_sc2_an_extreme_inside_the_body_is_said_to_be_inside(client, api, monkeypatch):
    tree = bar()
    tree["physics"]["heat"]["convection"] = {
        side: {"heat_transfer_coefficient": "2000 W/(m^2 K)", "ambient_temperature": "300 K"}
        for side in ("bottom", "top", "z0", "z1")}
    got = []
    real = api.multiphysics.run
    monkeypatch.setattr(api.multiphysics, "run", lambda doc, verbose=True, **hooks: got.append(real(doc, verbose, **hooks)) or got[-1])
    reply = run_in_studio(client, tree)
    monkeypatch.undo()
    dict(check_reply_against(reply, got[0]))
    temperature = next(f for f in reply["physics"]["heat"]["fields"] if f["name"] == "temperature")
    hottest = temperature["volume"]["max"]
    assert hottest["on_surface"] is False                              # cooled on four sides: the hottest node is inside
    assert temperature["surface"]["max"] < hottest["value"]            # and the surface does not show it
    x, y, z = hottest["position"]
    assert 0 < y < 0.01 and 0 < z < 0.005


# ----------------------------------------------------------------------------- SC3

def test_sc3_what_a_coupling_handed_over_is_read_from_the_two_summaries(client):
    reply = run_in_studio(client, bar())
    physics = reply["physics"]
    assert reply["handed_over"] == {
        "joule_heat": {"kind": "total",
                       "sent": {"physics": "dc", "summary_keys": ["balance.joule_power"],
                                "values": [physics["dc"]["summary"]["balance"]["joule_power"]]},
                       "received": {"physics": "heat", "summary_keys": ["generated_heat_rate"],
                                    "values": [physics["heat"]["summary"]["generated_heat_rate"]]}},
        "expansion": {"kind": "range",
                      "sent": {"physics": "heat", "summary_keys": ["minimum_temperature", "maximum_temperature"],
                               "values": [physics["heat"]["summary"]["minimum_temperature"],
                                          physics["heat"]["summary"]["maximum_temperature"]]},
                      "received": {"physics": "structure",
                                   "summary_keys": ["minimum_temperature", "maximum_temperature"],
                                   "values": [physics["structure"]["summary"]["minimum_temperature"],
                                              physics["structure"]["summary"]["maximum_temperature"]]}}}
    sent = reply["handed_over"]["joule_heat"]["sent"]["values"][0]
    # the closed form V^2 sigma A / L; its last digit follows the BLAS kernel, so not compared bit for bit
    assert sent["unit"] == "W" and sent["value"] == pytest.approx(2.5, rel=1e-12, abs=0)
    assert reply["couplings"]["joule_heat"]["conservation_residual"] == 0.0
    assert set(reply["couplings"]["joule_heat"]) == {"from", "to", "quantity", "unit", "transfer", "location",
                                                     "mesh_signature", "max_abs_difference", "conservation_residual"}


# ----------------------------------------------------------------------------- SC4

def test_sc4_which_documents_run_and_what_the_others_are_told(api, chain3d, client):
    assert api.studio_refusal(bar()) is None
    assert api.studio_refusal(pair("dc", "heat")) is None and api.studio_refusal(pair("heat", "structure")) is None
    mixed = bar()
    mixed["physics"]["modes"] = {"type": "em.modes2d", "formulation": "scalar", "vacuum_wavelength": "1550 nm"}
    mixed["physics"]["warm"] = {"type": "thermal.transient3d"}
    said = api.studio_refusal(mixed)
    assert said == ("Studio runs a 3D multiphysics model whose physics are electric.steady3d, thermal.steady3d and "
                    "mechanics.thermoelastic3d; this model also has em.modes2d, thermal.transient3d. Give every "
                    "physics one of the three types, or remove the others, to run it here.")
    reply = client.post("/api/multiphysics/run", json={"doc": mixed})
    assert reply.status_code == 400 and reply.json()["detail"] == said
    swept = bar(study={"type": "sweep"})
    assert api.studio_refusal(swept) == api.SWEEP_REFUSAL
    # the sentences that were there stay for what they were said to
    alone = bar()
    alone["openphysics"], alone["physics"] = "0.3", {"dc": alone["physics"]["dc"]}
    del alone["couplings"]
    assert api.studio_refusal(alone) == "This workspace does not run electric.steady3d documents. Run it with simcase run."
    strip = json.loads((EXAMPLES / "multiphysics_joule_thermoelastic_strip.json").read_text(encoding="utf-8"))
    assert api.studio_refusal(strip) == ("Studio runs heat transfer and optical modes in a multiphysics model; this "
                                         "model also has electric.steady2d, mechanics.thermoelastic2d. Run it with "
                                         "simcase run.")
    slab = json.loads((EXAMPLES / "multiphysics_heated_slab.json").read_text(encoding="utf-8"))
    assert api.studio_refusal(slab) is None
    slab["physics"]["cavity"] = {"type": "em.cavity3d"}
    assert api.studio_refusal(slab) == ("Studio runs heat transfer and optical modes in a multiphysics model; this "
                                        "model also has em.cavity3d. Run it with simcase run.")
    assert not chain3d.concerns(slab) and not chain3d.concerns(strip) and not chain3d.concerns(alone)
    # a model of 2D regions with a physics of one of the chain's types added keeps the sentence of the 2D model
    slab = json.loads((EXAMPLES / "multiphysics_heated_slab.json").read_text(encoding="utf-8"))
    slab["physics"]["extra"] = {"type": "thermal.steady3d"}
    assert api.studio_refusal(slab) == ("Studio runs heat transfer and optical modes in a multiphysics model; this "
                                        "model also has thermal.steady3d. Run it with simcase run.")
    assert not chain3d.concerns(slab)
    # one physics is not a chain, whatever envelope the file has: the same sentence
    single = bar()
    single["physics"] = {"dc": single["physics"]["dc"]}
    del single["couplings"]
    assert not chain3d.concerns(single)
    assert api.studio_refusal(single) == "This workspace does not run electric.steady3d documents. Run it with simcase run."


def feedback():
    """The bar with a conductivity that follows the temperature, in an accepted loop."""
    tree = bar()
    tree["materials"]["alloy"]["electrical_conductivity"] = {
        "model": "linear_resistivity", "reference_conductivity": "1e5 S/m", "reference_temperature": "300 K",
        "resistivity_temperature_coefficient": "0.004 1/K", "valid": {"temperature": ["200 K", "1500 K"]}}
    tree["physics"]["dc"]["initial_temperature"] = "300 K"
    tree["couplings"]["feedback"] = {"from": "heat.temperature", "to": "dc.temperature", "transfer": "same_mesh"}
    tree["study"] = {"type": "single", "loops": [{
        "physics": ["dc", "heat"], "method": "fixed_point", "max_iterations": 30, "relaxation": 0.5,
        "tolerance": {"port": "heat.temperature", "norm": "max_abs", "value": "1e-6 K"}}]}
    return tree


def test_a_temperature_back_into_the_conduction_is_checked_here_and_its_run_is_refused_in_words(api, client):
    """Never a one-way run in its place: the engine takes the model, and the page says where it runs."""
    tree = feedback()
    reply = client.post("/api/multiphysics/validate", json={"doc": tree}).json()
    assert reply["ok"] is True and reply["solve_order"] == [["dc", "heat"], ["structure"]]
    assert reply["run_refusal"] == api.studio_refusal(tree)
    assert "the temperature goes back into the electric conduction" in reply["run_refusal"]
    assert reply["run_refusal"].endswith("Run it with simcase run.")
    refused = client.post("/api/multiphysics/run", json={"doc": tree})
    assert refused.status_code == 400 and refused.json()["detail"] == reply["run_refusal"]


def test_the_temperature_input_is_marked_for_models_whose_conductivity_follows_it(client):
    types = {t["type"]: t for p in client.get("/api/multiphysics/capabilities").json()["providers"] for t in p["types"]}
    marked = {(name, port["name"]): port["when"] for name, t in types.items() for port in t["ports"] if "when" in port}
    assert marked == {("electric.steady3d", "temperature"): "conductivity_model"}
    assert [p["name"] for p in types["joule.steady3d"]["ports"]] == ["electric_potential", "current_density",
                                                                     "joule_power_density"]


def test_the_page_shows_the_temperature_input_only_where_it_is_read(client):
    """The page's own functions with the server's own list of types: no new suggestion or input for a chain of constant
    conductivities; the input and its suggestion for a model; the connections and the offered loop of a feedback document."""
    if not shutil.which("node"):
        pytest.skip("Node.js runs the page's modules")
    caps = client.get("/api/multiphysics/capabilities").json()
    open_ = feedback()
    del open_["couplings"]["feedback"], open_["study"]
    table = copy.deepcopy(open_)
    table["materials"]["alloy"]["electrical_conductivity"] = "physmat:copper_vs_temperature"
    constant = feedback()
    constant["materials"] = bar()["materials"]
    documents = {"plain": bar(), "model": open_, "table": table, "fed": feedback(), "constant": constant}
    script = """
import {readFileSync} from 'node:fs';
const m=await import(process.argv[1]),c=await import(process.argv[1].replace('.mjs','-chain3d.mjs')),{caps,documents}=JSON.parse(readFileSync(0,'utf8')),catalog=m.kindCatalog(caps),out={};
for(const [name,doc] of Object.entries(documents))out[name]={suggested:m.suggestedCouplings(doc,catalog),
 rows:c.physicsRows(doc,'dc').filter(r=>r.quantity?.[2]==='initial_temperature'||r.coupling).map(r=>r.coupling||r.label),
 inputs:m.portsOf(doc,catalog,'dc').filter(p=>p.direction==='input').map(p=>p.name),
 targets:m.targetChoices(doc,catalog,'heat.temperature').map(t=>[t.spec,t.ok]),graph:m.renderMultiphysicsGraph(m.connectionLayout(doc,catalog,[['dc','heat'],['structure']]),null).includes('dc--input--temperature')};
console.log(JSON.stringify(out));
"""
    module = (STUDIO / "static" / "workspace-multiphysics.mjs").as_uri()
    job = subprocess.run(["node", "--input-type=module", "-e", script, module], capture_output=True, text=True, timeout=60,
                         input=json.dumps({"caps": caps, "documents": documents}))
    assert job.returncode == 0, job.stderr[-2000:]
    found = json.loads(job.stdout)
    assert found["plain"]["suggested"] == [] and found["plain"]["inputs"] == []
    assert {name: f["graph"] for name, f in found.items()} == {"plain": False, "model": True, "table": True, "fed": True,
                                                               "constant": True}
    assert "dc.temperature" not in [spec for spec, _ok in found["plain"]["targets"]]
    assert found["plain"]["rows"] == [] and found["fed"]["rows"] == ["feedback", "Initial temperature"]
    for name in ("model", "table"):
        assert found[name]["suggested"] == [{"from": "heat.temperature", "to": "dc.temperature"}]
        assert found[name]["inputs"] == ["temperature"]
    for name in ("fed", "constant"):
        assert found[name]["suggested"] == [] and found[name]["inputs"] == ["temperature"]


@pytest.mark.parametrize("label, change, code, path, words", [
    ("a 2D heat entry in the 3D chain", lambda t: t["physics"]["heat"].update(type="thermal.steady2d"),
     "E-CONTRACT", "physics", "couples physics of one 3d component or physics of 2d regions, not both"),
    ("a transient heat entry", lambda t: t["physics"]["heat"].update(type="thermal.transient3d"),
     "E-CONTRACT", "physics.heat.type", 'is not coupled in this release; run it as its own "0.3" document'),
    ("another 3D type", lambda t: t["physics"]["dc"].update(type="joule.steady3d"),
     "E-CONTRACT", "physics.dc.type", 'is not coupled in this release; run it as its own "0.3" document'),
    ("a conductivity that depends on temperature",
     lambda t: t["materials"]["alloy"].update(electrical_conductivity="physmat:copper_vs_temperature"),
     "E-CONTRACT", "materials.alloy.electrical_conductivity", "give one constant value such as"),
], ids=["2d-in-3d", "transient", "another-3d-type", "conductivity-by-temperature"])
def test_sc4_what_the_engine_refuses_comes_back_at_its_entry(label, change, code, path, words, client):
    tree = bar()
    change(tree)
    reply = client.post("/api/multiphysics/validate", json={"doc": tree}).json()
    assert reply["ok"] is False
    found = [d for d in reply["diagnostics"] if d["severity"] == "error"]
    assert any(d["code"] == code and d["path"] == path and words in d["message"] for d in found), found
    run = client.post("/api/multiphysics/run", json={"doc": tree})
    assert run.status_code == 400                                     # nothing is started


# ----------------------------------------------------------------------------- SC5

def test_sc5_a_chain_above_the_bound_is_refused_before_the_engine_is_called(client, api, chain3d, monkeypatch):
    calls = []
    monkeypatch.setattr(api.multiphysics, "run", lambda *a, **k: calls.append(1))
    monkeypatch.setattr(chain3d, "LIMIT_TETRAHEDRA", 6_143)           # the shipped bar has 6,144
    reply = client.post("/api/multiphysics/run", json={"doc": bar()})
    assert reply.status_code == 400 and reply.json()["detail"] == (
        "This model has 6,144 tetrahedra. Studio's multiphysics page runs a 3D chain of up to 6,143. Use a larger "
        "mesh.element_size, or run it with simcase run.")
    assert calls == []
    monkeypatch.setattr(chain3d, "LIMIT_TETRAHEDRA", 6_144)
    assert chain3d.size_refusal(bar()) is None


NOTE = (" Studio's multiphysics page runs a 3D chain of up to 417,792 tetrahedra whatever mesh.element_count_limit "
        "is: raising it helps simcase run, not a run on this page.")
CYLINDER = {"name": "cyl", "type": "cylinder", "cx": 10, "cy": 5, "r": 2.5, "zmin": 0, "zmax": 5, "axis": "z",
            "material": "alloy"}
BLOCK = {"name": "block", "type": "box", "xmin": 0, "xmax": 20, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 5,
         "material": "alloy"}


def shaped(features, background, size, **mesh):
    """The bar's chain on a geometry that is not a stack of layers, held and driven through z0 and z1."""
    tree = bar(mesh={"element_size": size, **mesh})
    block = tree["geometry"]["components"]["bar"]
    block["features"], block["background"] = copy.deepcopy(features), {"material": background}
    tree["physics"]["dc"]["prescribed_electric_potential"] = {"z0": "0.1 V", "z1": "0 V"}
    tree["physics"]["heat"]["prescribed_temperature"] = {"z0": "300 K", "z1": "300 K"}
    tree["physics"]["structure"]["supports"] = {"z0": "roller", "z1": "roller"}
    return tree


def test_sc5_above_the_engines_limit_the_engines_words_stay_and_this_pages_bound_is_added(client, api, chain3d,
                                                                                         monkeypatch):
    """Above the engine's own limit (600,000) the engine says to raise mesh.element_count_limit. That is right for
    simcase run, and would not let the model run on this page, whose bound is lower: the refusal is the engine's
    words, then this page's bound and that raising the limit does not help here."""
    calls = []
    monkeypatch.setattr(api.multiphysics, "run", lambda *a, **k: calls.append(1))
    fine = bar(mesh={"element_size": "0.26 mm"})
    with pytest.raises(simcase.GeometryError) as engine:
        simcase.estimate_mesh3d(fine)
    words = str(engine.value)
    assert words == ("component bar: 983,040 tetrahedra on the extrude route (3 x footprint triangles x sub-layers); "
                     "the limit is 600,000. Use a larger mesh.element_size or raise mesh.element_count_limit.")
    reply = client.post("/api/multiphysics/run", json={"doc": fine})
    assert reply.status_code == 400 and reply.json()["detail"] == words + NOTE and calls == []
    # the check passes such a stack (it does not count it), so Run is where the page says it
    assert client.post("/api/multiphysics/validate", json={"doc": fine}).json()["ok"] is True
    # the limit of simcase run is the document's: with a higher one simcase run takes the model, and this page
    # refuses it by its own bound, in its own sentence
    raised = bar(mesh={"element_size": "0.26 mm", "element_count_limit": 1_000_000})
    assert simcase.estimate_mesh3d(raised).tetrahedra == 983_040
    assert chain3d.size_refusal(raised) == (
        "This model has 983,040 tetrahedra. Studio's multiphysics page runs a 3D chain of up to 417,792. Use a "
        "larger mesh.element_size, or run it with simcase run.")
    # a limit the document set below this page's bound: raising it can help here, so the engine's words stay alone
    own = bar(mesh={"element_size": "1.25 mm", "element_count_limit": 5000})
    with pytest.raises(simcase.GeometryError) as engine:
        simcase.estimate_mesh3d(own)
    assert chain3d.size_refusal(own) == str(engine.value) and "the limit is 5,000" in str(engine.value)
    # the note is for a limit above this page's bound. At a limit of exactly the bound an estimate the engine
    # refuses can round to the bound itself, and the model may then run here with a higher limit
    for at_most in (417_791, 417_792):
        assert NOTE not in chain3d.size_refusal(bar(mesh={"element_size": "0.26 mm", "element_count_limit": at_most}))
    assert chain3d.size_refusal(bar(mesh={"element_size": "0.26 mm", "element_count_limit": 417_793})).endswith(NOTE)
    assert calls == []


def test_sc5_the_note_is_for_the_limit_on_the_mesh_and_for_nothing_else(chain3d, monkeypatch):
    from physmat.units import Diagnostic
    limit = [Diagnostic("E-MESH-ESTIMATE", "mesh.element_count_limit", "the limit")]
    assert chain3d.limit_note(bar(), limit) == NOTE
    assert chain3d.limit_note(bar(), [Diagnostic("E-CONTRACT", "physics.dc", "other"), *limit]) == NOTE
    # the same limit met after meshing: the built count is above it
    assert chain3d.limit_note(bar(), [Diagnostic("E-MESH-COUNT", "mesh.element_count_limit", "built more")]) == NOTE
    for other in ([], None, [Diagnostic("E-MESH-ESTIMATE", "geometry.components.bar.features[0]", "face strips")],
                  [Diagnostic("E-MESH-COUNT", "geometry.components.bar", "elsewhere")],
                  [Diagnostic("E-CONTRACT", "mesh.element_count_limit", "a positive integer")],
                  [Diagnostic("E-MESH-ESTIMATE", "study.time", "too many values")]):
        assert chain3d.limit_note(bar(), other) == ""
    for low in (417_792, 417_791, 5000, 1):
        assert chain3d.limit_note(bar(mesh={"element_size": "1 mm", "element_count_limit": low}), limit) == ""
    assert chain3d.limit_note(bar(mesh={"element_size": "1 mm", "element_count_limit": 417_793}), limit) == NOTE
    for odd in (True, "600000", 6e5, None):          # a limit the reader refuses is not this page's to judge
        assert chain3d.limit_note(bar(mesh={"element_size": "1 mm", "element_count_limit": odd}), limit) == ""
    assert chain3d.limit_note(bar(mesh="no"), limit) == NOTE
    # the note follows the engine's words as a sentence, after the line of the limit
    assert chain3d.noted("the limit is 600000 (mesh.element_count_limit)", NOTE) == (
        "the limit is 600000 (mesh.element_count_limit)." + NOTE)
    assert chain3d.noted("Use a larger mesh.element_size.", NOTE) == "Use a larger mesh.element_size." + NOTE
    assert chain3d.noted("words", "") == "words"
    several = simcase.DocumentError("", diagnostics=[
        Diagnostic("E-KEY-UNKNOWN", "physics.dc.a", "unknown key"), *limit, Diagnostic("E-KEY-UNKNOWN", "physics.heat.b", "unknown key")])
    lines = chain3d.refused_words(bar(), several).split("\n")
    assert len(lines) == 3 and lines[1].startswith("mesh.element_count_limit: the limit") and lines[1].endswith("." + NOTE)
    assert NOTE not in lines[0] and NOTE not in lines[2]
    assert chain3d.refused_words(bar(mesh={"element_size": "1 mm", "element_count_limit": 9}), several) == str(several)
    monkeypatch.setattr(chain3d, "LIMIT_TETRAHEDRA", 700_000)      # a bound above the engine's default limit
    assert chain3d.limit_note(bar(), limit) == ""
    assert chain3d.limit_note(bar(mesh={"element_size": "1 mm", "element_count_limit": 700_001}), limit) == (
        NOTE.replace("417,792", "700,000"))


@pytest.mark.parametrize("label, features, background, checked", [
    ("flat faces", [BLOCK], None, False),
    ("a curved face", [CYLINDER], None, True),
    ("a cylinder in a box", [CYLINDER], "alloy", True),
])
def test_sc5_a_geometry_that_is_not_a_stack_gets_the_note_where_the_engine_refuses_it(client, api, chain3d, monkeypatch,
                                                                                      label, features, background,
                                                                                      checked):
    """A geometry that is not a stack of layers is refused for the engine's limit by Run, and one with a curved face
    by the check already: on both routes the page adds its bound to the engine's words. At a size the engine takes,
    the same model passes the check."""
    calls = []
    monkeypatch.setattr(api.multiphysics, "run", lambda *a, **k: calls.append(1))
    assert client.post("/api/multiphysics/validate", json={"doc": shaped(features, background, "1.25 mm")}).json()["ok"]
    tree = shaped(features, background, "0.05 mm")
    with pytest.raises(simcase.GeometryError) as engine:
        simcase.estimate_mesh3d(tree)
    words = str(engine.value)
    assert engine.value.code == "E-MESH-ESTIMATE" and "the limit is 600000 (mesh.element_count_limit)" in words
    assert not words.endswith(".") and chain3d.size_refusal(tree) == words + "." + NOTE
    found = client.post("/api/multiphysics/validate", json={"doc": tree}).json()
    limits = [d for d in found["diagnostics"] if d["code"] == "E-MESH-ESTIMATE"]
    assert (found["ok"] is False) is checked and len(limits) == (1 if checked else 0)
    for item in limits:
        assert item["path"] == "mesh.element_count_limit" and item["message"] == words + "." + NOTE
    reply = client.post("/api/multiphysics/run", json={"doc": tree})
    assert reply.status_code == 400 and calls == []
    detail = reply.json()["detail"]
    assert words in detail and detail.endswith(NOTE) and detail.count(NOTE) == 1
    # with another error beside it: the note is on the diagnostic of the limit, and after its line, and nowhere else
    both = copy.deepcopy(tree)
    both["physics"]["structure"]["no_such_key"] = 1
    found = client.post("/api/multiphysics/validate", json={"doc": both}).json()
    codes = [d["code"] for d in found["diagnostics"] if d["severity"] == "error"]
    assert "E-KEY-UNKNOWN" in codes and ("E-MESH-ESTIMATE" in codes) is checked
    assert [NOTE in d["message"] for d in found["diagnostics"]] == [
        d["code"] == "E-MESH-ESTIMATE" for d in found["diagnostics"]]
    lines = client.post("/api/multiphysics/run", json={"doc": both}).json()["detail"].split("\n")
    assert any("no_such_key" in line for line in lines) and calls == []
    assert [NOTE in line for line in lines] == [line.startswith("mesh.element_count_limit:") for line in lines]
    assert sum(NOTE in line for line in lines) == (1 if checked else 0)
    # a chain refused for the unknown key alone has no note
    alone = shaped(features, background, "1.25 mm")
    alone["physics"]["structure"]["no_such_key"] = 1
    reply = client.post("/api/multiphysics/run", json={"doc": alone})
    assert reply.status_code == 400 and "no_such_key" in reply.json()["detail"] and "Studio's" not in reply.json()["detail"]
    # the document's own limit below this page's bound: no note on either route
    own = shaped(features, background, "0.5 mm", element_count_limit=100)
    found = client.post("/api/multiphysics/validate", json={"doc": own}).json()
    assert all(NOTE not in d["message"] for d in found["diagnostics"])
    reply = client.post("/api/multiphysics/run", json={"doc": own})
    assert reply.status_code == 400 and "the limit is 100 (mesh.element_count_limit)" in reply.json()["detail"]
    assert NOTE not in reply.json()["detail"] and calls == []


def test_sc5_the_engines_limit_met_once_the_mesh_is_built_gets_the_note_too(api, chain3d, monkeypatch):
    """A geometry that is not a stack is estimated before the run and counted when the first physics has built its
    mesh. A built count above the document's limit is the engine's refusal (E-MESH-COUNT): when that limit is above
    this page's bound, the job's error is the engine's words and the page's bound."""
    monkeypatch.setattr(chain3d, "LIMIT_TETRAHEDRA", 20_500)
    monkeypatch.setattr(chain3d, "LIMIT_SURFACE_TRIANGLES", 10 ** 9)
    note = NOTE.replace("417,792", "20,500")

    def plate(limit):
        tree = bar(mesh={"element_size": "1 mm", "element_count_limit": limit})
        block = tree["geometry"]["components"]["bar"]
        block["domain"] = {"xmin": 0, "xmax": 40, "ymin": 0, "ymax": 40, "zmin": 0, "zmax": 2}
        block["features"] = [{"name": "plate", "type": "box", "xmin": 0, "xmax": 40, "ymin": 0, "ymax": 40, "zmin": 0,
                              "zmax": 2, "material": "alloy"}]
        tree["physics"]["dc"]["prescribed_electric_potential"] = {"x0": "0.1 V", "x1": "0 V"}
        tree["physics"]["heat"]["prescribed_temperature"] = {"x0": "300 K", "x1": "300 K"}
        tree["physics"]["structure"]["supports"] = {"x0": "roller", "x1": "roller", "y0": "roller", "z0": "roller"}
        return tree

    def error_of(limit):
        assert simcase.estimate_mesh3d(plate(limit)).tetrahedra <= 20_500          # the estimate lets the run start
        jobs = api.Jobs()
        status = jobs.status(jobs.start(plate(limit), [], lambda target, args: target(*args))["job"])
        assert status["status"] == "error" and status["has_result"] is False
        return status["error"]
    above = error_of(21_000)
    assert above["physics"] == "dc" and above["diagnostics"][0]["code"] == "E-MESH-COUNT"
    assert "over the limit of 21000 (mesh.element_count_limit)" in above["message"] and above["message"].endswith("." + note)
    at = error_of(20_500)                             # the limit is the bound: the engine's words alone
    assert "over the limit of 20500 (mesh.element_count_limit)" in at["message"] and "Studio's" not in at["message"]
    own = error_of(30_000)                            # the engine takes the mesh; the page's bound refuses it
    assert own == {"physics": None, "message": own["message"]} and own["message"].startswith("This model has ")
    assert "Studio's multiphysics page runs a 3D chain of up to 20,500." in own["message"]


def test_sc5_the_note_is_not_said_of_a_2d_model(client, api, chain3d, monkeypatch):
    """The check's reply for a model that is not a 3D chain is the engine's, word for word."""
    said = []
    note = chain3d.limit_note
    monkeypatch.setattr(chain3d, "limit_note", lambda *a: (said.append(1), note(*a))[1])
    tree = json.loads((EXAMPLES / "multiphysics_heated_slab.json").read_text(encoding="utf-8"))
    tree["physics"][next(iter(tree["physics"]))]["no_such_key"] = 1
    found = client.post("/api/multiphysics/validate", json={"doc": tree}).json()
    assert found["ok"] is False and said == []
    broken = bar(); broken["physics"]["dc"]["no_such_key"] = 1
    found = client.post("/api/multiphysics/validate", json={"doc": broken}).json()
    assert found["ok"] is False and said and all("Studio's multiphysics page" not in d["message"] for d in found["diagnostics"])


def test_sc5_the_bound_is_the_registered_one_and_below_the_engines(chain3d, api):
    assert chain3d.LIMIT_TETRAHEDRA == 417_792 < simcase.estimate_mesh3d(bar()).limit == 600_000
    assert chain3d.LIMIT_SURFACE_TRIANGLES == 28_000
    assert api.capabilities()["limits"] == {"running_jobs": 2, "chain3d_tetrahedra": 417_792,
                                            "chain3d_surface_triangles": 28_000}


def test_sc5_a_mesh_that_is_only_estimated_is_counted_when_the_first_physics_has_built_it(api, chain3d, monkeypatch):
    """A geometry that is not a stack of layers has an estimate before the run. An estimate above the bound is
    refused as one. One below lets the run start, and the mesh the first physics builds is counted: above the
    bound the run ends there, in words, with nothing kept and the next physics not started."""
    told = lambda count: simcase.mesh3d_estimate.Mesh3DEstimate("bar", count, 600_000, 0.0, [], "meshloom", "estimate")
    monkeypatch.setattr(chain3d, "LIMIT_TETRAHEDRA", 6_143)           # the shipped bar has 6,144
    monkeypatch.setattr(chain3d, "estimate_mesh3d", lambda tree: told(9_000))
    assert chain3d.size_refusal(bar()) == (
        "This model has about 9,000 tetrahedra (an estimate). Studio's multiphysics page runs a 3D chain of up to "
        "6,143. Use a larger mesh.element_size, or run it with simcase run.")
    lower = simcase.mesh3d_estimate.Mesh3DEstimate("bar", 9_000, 600_000, 0.0, [], "extrude", "lower bound")
    monkeypatch.setattr(chain3d, "estimate_mesh3d", lambda tree: lower)
    assert chain3d.size_refusal(bar()).startswith("This model has at least 9,000 tetrahedra. Studio's multiphysics page runs")
    monkeypatch.setattr(chain3d, "estimate_mesh3d", lambda tree: told(5_000))      # an estimate that is too low
    assert chain3d.size_refusal(bar()) is None
    jobs = api.Jobs()
    job = jobs.start(bar(), [], lambda target, args: target(*args))["job"]
    status = jobs.status(job)
    assert status["status"] == "error" and status["has_result"] is False and status.get("has_partial") is None
    assert status["error"] == {"physics": None, "message": (
        "This model has 6,144 tetrahedra. Studio's multiphysics page runs a 3D chain of up to 6,143. Use a larger "
        "mesh.element_size, or run it with simcase run.")}
    assert [(e["event"], e["physics"]) for e in status["events"]] == [("physics_started", "dc")]
    with pytest.raises(api.Refused):
        jobs.result(job)


def test_sc5_a_surface_larger_than_the_page_draws_is_refused_when_the_mesh_is_known(api, chain3d, monkeypatch):
    """A reply grows with the surface. A thin, wide body far below the bound in tetrahedra has more surface
    triangles than the page draws: said when the first physics has built the mesh, with nothing kept."""
    surface = len(simcase.build_thermal3d_mesh(bar()).outward_boundary_faces())
    assert surface == 1_408
    monkeypatch.setattr(chain3d, "LIMIT_SURFACE_TRIANGLES", surface - 1)
    jobs = api.Jobs()
    job = jobs.start(bar(), [], lambda target, args: target(*args))["job"]
    status = jobs.status(job)
    assert status["status"] == "error" and status["has_result"] is False and status["error"] == {
        "physics": None, "message": "The surface of this model's mesh has 1,408 triangles. Studio's multiphysics page "
                                    "draws a 3D chain of up to 1,407. Use a larger mesh.element_size, or run it with "
                                    "simcase run."}
    assert [(e["event"], e["physics"]) for e in status["events"]] == [("physics_started", "dc")]
    monkeypatch.setattr(chain3d, "LIMIT_SURFACE_TRIANGLES", surface)
    job = jobs.start(bar(), [], lambda target, args: target(*args))["job"]
    assert jobs.status(job)["status"] == "done"
    # the real bound: a plate one layer thick with 28,160 triangles on its two faces alone is far below 417,792 tetrahedra
    monkeypatch.undo()
    plate = bar(mesh={"element_size": "1.25 mm"})
    plate["geometry"]["components"]["bar"]["domain"].update(xmax=110, ymax=100, zmax=1.25)
    plate["geometry"]["components"]["bar"]["features"][0]["layers"][0]["thickness"] = 1.25
    mesh = simcase.build_thermal3d_mesh(copy.deepcopy(plate))
    assert mesh.num_tets < chain3d.LIMIT_TETRAHEDRA / 3 and chain3d.size_refusal(plate) is None
    assert chain3d.mesh_refusal(mesh).startswith(f"The surface of this model's mesh has {len(mesh.outward_boundary_faces()):,} triangles.")


def test_sc5_a_footprint_the_estimate_cannot_count_is_meshed_and_counted(chain3d, monkeypatch):
    wide = bar(mesh={"element_size": "1.25 mm"})
    wide["geometry"]["components"]["bar"]["domain"].update(xmax=160, ymax=100)
    estimate = simcase.estimate_mesh3d(copy.deepcopy(wide))
    assert estimate.count != "exact"
    exact = simcase.build_thermal3d_mesh(copy.deepcopy(wide)).num_tets
    assert exact > estimate.tetrahedra
    monkeypatch.setattr(chain3d, "LIMIT_TETRAHEDRA", exact - 1)       # the lower bound alone would let it through
    assert chain3d.size_refusal(wide) == (
        f"This model has {exact:,} tetrahedra. Studio's multiphysics page runs a 3D chain of up to {exact - 1:,}. "
        "Use a larger mesh.element_size, or run it with simcase run.")
    monkeypatch.setattr(chain3d, "LIMIT_TETRAHEDRA", exact)
    assert chain3d.size_refusal(wide) is None


# ----------------------------------------------------------------------------- SC6

def stopped_at(api, monkeypatch, event, physics, tree=None):
    """A job run in this thread whose stop is asked when ``event`` of ``physics`` arrives."""
    jobs = api.Jobs()
    real = api.multiphysics.run

    def run(doc, verbose=True, *, on_event=None, **hooks):
        def relay(item):
            if (item["event"], item["physics"]) == (event, physics):
                (job_id,) = jobs.jobs
                assert jobs.stop(job_id) == {"job": job_id, "status": "running", "stopping": True, "keeps": True}
            on_event(item)
        return real(doc, verbose, on_event=relay, **hooks)
    monkeypatch.setattr(api.multiphysics, "run", run)
    started = jobs.start(tree or bar(), [], lambda target, args: target(*args))
    monkeypatch.undo()
    return jobs, started["job"]


def test_sc6_a_stop_keeps_what_was_solved_as_a_run_that_is_not_complete(api, monkeypatch, client):
    whole = run_in_studio(client, bar())
    jobs, job = stopped_at(api, monkeypatch, "physics_started", "structure")
    status = jobs.status(job)
    assert status["status"] == "stopped" and status["has_result"] is False and status["has_partial"] is True
    assert status["error"] == {"message": "Run stopped after heat. What was solved before the stop is kept (dc, heat); "
                                          "structure was not solved, and this run is not complete."}
    assert [(e["event"], e["physics"]) for e in status["events"]] == [
        ("physics_started", "dc"), ("physics_finished", "dc"), ("physics_started", "heat"),
        ("physics_finished", "heat"), ("physics_started", "structure")]
    partial = jobs.result(job)
    assert partial["stopped"] == {"solved": ["dc", "heat"], "not_solved": ["structure"]}
    assert list(partial["physics"]) == ["dc", "heat"] and partial["couplings"] == {} and partial["handed_over"] == {}
    assert partial["result"] == "multiphysics-run-v1" and partial["solve_order"] == [["dc"], ["heat"], ["structure"]]
    assert partial["mesh"] == whole["mesh"]
    assert partial["name"] == whole["name"] == bar()["name"]
    assert partial["diagnostics"] and all(d in whole["diagnostics"] for d in partial["diagnostics"])
    assert {d["path"].split(".")[1] for d in partial["diagnostics"]} == {"dc", "heat"}      # those of the physics solved
    assert set(partial["timing"]["physics"]) == {"dc", "heat"}        # the layout of a whole run's timing
    assert all(set(t) == {"value", "unit"} and t["unit"] == "s" for t in partial["timing"]["physics"].values())
    assert all(set(t) == {"value", "unit"} for t in whole["timing"]["physics"].values())
    for name in ("dc", "heat"):
        assert partial["physics"][name]["fields"] == whole["physics"][name]["fields"]
        assert without_timing(partial["physics"][name]["summary"]) == without_timing(whole["physics"][name]["summary"])
    assert "stopped" not in whole
    # asked before anything is solved: nothing to keep, in the words of the 2D model
    jobs, job = stopped_at(api, monkeypatch, "physics_started", "dc")
    assert jobs.status(job)["status"] == "stopped" and jobs.status(job).get("has_partial") is None
    assert jobs.status(job)["error"] == {"message": "Run stopped. No result was kept."}
    with pytest.raises(api.Refused) as refused:
        jobs.result(job)
    assert refused.value.status == 409
    # asked while the first physics is being solved: that one is finished and kept
    jobs, job = stopped_at(api, monkeypatch, "physics_finished", "dc")
    assert jobs.result(job)["stopped"] == {"solved": ["dc"], "not_solved": ["heat", "structure"]}
    assert jobs.status(job)["error"]["message"] == (
        "Run stopped after dc. What was solved before the stop is kept (dc); heat, structure were not solved, and "
        "this run is not complete.")


def test_sc6_a_stop_asked_while_the_last_physics_is_solved_leaves_a_whole_run(api, monkeypatch, client):
    jobs, job = stopped_at(api, monkeypatch, "physics_finished", "structure")
    status = jobs.status(job)
    assert status["status"] == "done" and status["has_result"] is True and "has_partial" not in status
    result = jobs.result(job)
    assert "stopped" not in result and list(result["physics"]) == ["dc", "heat", "structure"]
    assert result["physics"] == {name: {**entry, "summary": result["physics"][name]["summary"]}
                                 for name, entry in run_in_studio(client, bar())["physics"].items()}


def test_sc6_the_stop_of_the_2d_model_is_as_it_was(api, monkeypatch):
    slab = json.loads((EXAMPLES / "multiphysics_heated_slab.json").read_text(encoding="utf-8"))
    jobs = api.Jobs()
    real = api.multiphysics.run

    def run(doc, verbose=True, *, on_event=None):                       # the 2D job passes no other hook
        def relay(item):
            if (item["event"], item["physics"]) == ("physics_finished", "heat1"):
                (job_id,) = jobs.jobs
                assert jobs.stop(job_id) == {"job": job_id, "status": "running", "stopping": True}
            on_event(item)
        return real(doc, verbose, on_event=relay)
    monkeypatch.setattr(api.multiphysics, "run", run)
    job = jobs.start(slab, [], lambda target, args: target(*args))["job"]
    status = jobs.status(job)
    assert status["status"] == "stopped" and status["error"] == {"message": "Run stopped. No result was kept."}
    assert "has_partial" not in status and status["has_result"] is False
    with pytest.raises(api.Refused):
        jobs.result(job)


# ----------------------------------------------------------------------------- SC7

def test_sc7_the_capabilities_keep_what_they_said_and_add_the_chain_under_its_own_key(client, api, chain3d):
    caps = client.get("/api/multiphysics/capabilities").json()
    types = {t["type"]: t for p in caps["providers"] for t in p["types"]}
    for name, entry in types.items():
        studio = api.STUDIO_TYPES.get(name)
        assert entry["addable"] is (studio is not None)
        assert entry["label"] == (studio["label"] if studio else name)
        assert entry["prefix"] == (studio["prefix"] if studio else None)
        assert entry["entry"] == (studio["entry"] if studio else None)
        if name in CHAIN:
            assert entry["reason"] == "is added to a model on a 3D component"
            assert entry["chain3d"] == {key: chain3d.TYPES[name][key] for key in ("label", "prefix", "entry")}
        else:
            assert entry["chain3d"] is None
            if studio is None and name not in api.COMPOUND_TYPES:
                assert entry["reason"] == "is not part of multiphysics models in Studio in this release"
    assert {name for name, entry in types.items() if entry["chain3d"]} == set(CHAIN)
    # written out here, not read from the tables the route reads
    assert {n: (types[n]["label"], types[n]["prefix"], types[n]["entry"]) for n in ("thermal.steady2d", "em.modes2d")} == {
        "thermal.steady2d": ("Heat transfer", "heat", {"type": "thermal.steady2d", "prescribed_temperature": {"bottom": "300 K"}}),
        "em.modes2d": ("Optical modes", "modes", {"type": "em.modes2d", "formulation": "scalar", "vacuum_wavelength": "1550 nm",
                                                  "mode_count": 1})}
    assert {n: types[n]["chain3d"] for n in CHAIN} == {
        "electric.steady3d": {"label": "Electric conduction", "prefix": "dc", "entry": {
            "type": "electric.steady3d", "prescribed_electric_potential": {"left": "0.1 V", "right": "0 V"}}},
        "thermal.steady3d": {"label": "Heat transfer", "prefix": "heat", "entry": {
            "type": "thermal.steady3d", "prescribed_temperature": {"left": "300 K"}}},
        "mechanics.thermoelastic3d": {"label": "Thermal stress", "prefix": "structure", "entry": {
            "type": "mechanics.thermoelastic3d", "stress_free_temperature": "300 K", "supports": {"left": "fixed"}}}}
    assert all(types[n]["label"] == n and types[n]["prefix"] is None and types[n]["entry"] is None for n in CHAIN)
    assert caps["chain3d"] == {"types": list(CHAIN), "template": "chain3d", "links": [
        ["electric.steady3d.joule_power_density", "thermal.steady3d.heat_source_density"],
        ["thermal.steady3d.temperature", "mechanics.thermoelastic3d.temperature"]]}
    # each starting entry is one the engine reads, on the bar's own boundary names
    tree = bar()
    tree["physics"] = {chain3d.TYPES[name]["prefix"]: copy.deepcopy(chain3d.TYPES[name]["entry"]) for name in CHAIN}
    assert client.post("/api/multiphysics/validate", json={"doc": tree}).json()["ok"] is True


def test_sc7_the_templates(client):
    default = client.get("/api/multiphysics/template")
    assert default.content == (STUDIO / "static" / "multiphysics-template.json").read_bytes()
    chain = client.get("/api/multiphysics/template?model=chain3d")
    assert chain.status_code == 200 and chain.headers["cache-control"] == "no-store"
    assert chain.json() == bar() == simcase.examples.document("multiphysics_joule_thermoelastic_bar3d")
    other = client.get("/api/multiphysics/template?model=nothing")
    assert other.status_code == 404 and other.json() == {
        "detail": 'no multiphysics template is named "nothing"; the templates are the default one and "chain3d"'}


# ----------------------------------------------------------------------------- SC8

def test_sc8_a_finished_job_holds_its_reply_and_nothing_of_the_engines(api, monkeypatch):
    jobs = api.Jobs()
    job = jobs.start(bar(), [], lambda target, args: target(*args))["job"]
    held = jobs.jobs[job]
    assert set(held) == {"status", "events", "solving", "stop", "error", "result", "chain", "partial", "order"}
    assert json.loads(json.dumps(held)) == held                        # plain data: lists, numbers and text
    assert len(json.dumps(held["result"])) < 300_000                   # the shipped bar: 218 kB of reply
    jobs, job = stopped_at(api, monkeypatch, "physics_started", "structure")
    held = jobs.jobs[job]
    assert json.loads(json.dumps(held)) == held and held["result"] is None and held["partial"] is not None


def test_sc8_the_engines_result_is_let_go_when_a_job_has_ended(api, monkeypatch):
    """Nothing keeps the engine's result alive once the reply is built: not for a finished job, not for a stopped one."""
    seen = []
    real = api.multiphysics.run

    def run(doc, verbose=True, **hooks):
        kept = hooks.get("on_result")
        hooks["on_result"] = lambda name, result: (seen.append(weakref.ref(result)), kept(name, result))[1]
        whole = real(doc, verbose, **hooks)
        seen.append(weakref.ref(whole))
        return whole
    monkeypatch.setattr(api.multiphysics, "run", run)
    jobs = api.Jobs()
    job = jobs.start(bar(), [], lambda target, args: target(*args))["job"]
    assert jobs.status(job)["status"] == "done" and len(seen) == 4
    gc.collect()
    assert [ref() for ref in seen] == [None] * 4
    del seen[:]
    monkeypatch.undo()
    monkeypatch.setattr(api.multiphysics, "run", run)
    jobs, job = stopped_at(api, monkeypatch, "physics_started", "structure")
    assert jobs.status(job)["status"] == "stopped" and len(seen) == 2
    gc.collect()
    assert [ref() for ref in seen] == [None, None]


def test_sc8_the_server_keeps_the_replies_of_the_last_finished_jobs_only(api):
    """When a job starts, all finished jobs but the last eight are dropped: after eleven runs one after another
    the server answers for nine, and the first two are gone."""
    assert api.MAX_FINISHED == 8 and api.MAX_RUNNING == 2
    jobs, started = api.Jobs(), []
    for _ in range(11):
        started.append(jobs.start(pair("dc", "heat"), [], lambda target, args: target(*args))["job"])
    assert len(jobs.jobs) == 9 and list(jobs.jobs) == started[2:]
    for gone in started[:2]:
        with pytest.raises(api.Refused) as refused:
            jobs.status(gone)
        assert refused.value.status == 404
    assert all(jobs.status(job)["has_result"] for job in started[2:])
