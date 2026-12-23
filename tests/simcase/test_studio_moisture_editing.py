# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 3D page's moisture inputs against the document reader and the solver.

Registered before the implementation (2026-12-23). E1: documents made with the page's functions alone are the ones
written by hand, and solve to the same arrays. E3: a value the page takes is one the reader takes, and a value the
reader refuses is refused by the page, which leaves the document as it was. E6: with a constant D, drying from 1 to 0
is one minus the uptake from 0 to 1. The page's own rules are in ``studio_model3d_moisture_edit.cjs``."""
import copy
import json
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

import simcase
from simcase import Document, DocumentError, run

EDIT = Path(simcase.__file__).parent / "studio" / "static" / "workspace-model3d-moisture-edit.mjs"
#: stdin: a list of {doc, steps: [[function, argument, ...]]}; stdout: {doc} or {error, unchanged} for each
SCRIPT = """
const E=await import(process.argv[1]),V=await import(new URL('workspace-model3d-wave.mjs',process.argv[1]));
let text='';for await(const part of process.stdin)text+=part;
console.log(JSON.stringify(JSON.parse(text).map(({doc,steps})=>{
 const before=JSON.stringify(doc);
 try{for(const [f,...a] of steps){const out=f==='changed'?E.changedPhysics(doc,V.addWave(doc,...a)):(E[f]??V[f])(doc,...a);doc=out.doc??out;}return {doc};}
 catch(e){return {error:e.message,unchanged:JSON.stringify(doc)===before};}})));
"""


def page(jobs):
    node = shutil.which("node")
    if node is None:
        pytest.skip("node is not installed; studio_model3d_moisture_edit.cjs checks the page's functions")
    done = subprocess.run([node, "--input-type=module", "-e", SCRIPT, EDIT.as_uri()], input=json.dumps(jobs),
                          capture_output=True, text=True, encoding="utf-8")
    assert done.returncode == 0, done.stderr
    return json.loads(done.stdout)


def shape(layers):
    """Layers of 1 mm x 1 mm, each 0.5 mm thick; the extruded mesh needs no mesher."""
    return {"version": 1, "components": {"c": {
        "dimension": "3d", "length_unit": "mm", "background": {"material": None},
        "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 0.5 * len(layers)},
        "features": [{"name": "stack", "type": "layers", "z0": 0,
                      "layers": [{"name": m, "thickness": 0.5, "material": m} for m in layers]}]}}}


def blank(*layers):
    return {"openphysics": "0.3", "name": "made on the page", "geometry": shape(layers), "mesh": {"element_size": "0.25 mm"}}


COMPOUND = {"diffusion_coefficient": "1e-12 m^2/s", "saturated_moisture_concentration": "4 kg/m^3"}
VALUES = [["setMoistureMaterial", "compound", k, v] for k, v in COMPOUND.items()]
TIMES = [["setStoredList", "0, 6, 24, 72 h"], ["setLongestStep", "2 h"]]
STUDY = {"type": "transient", "time": {"unit": "h", "values": [0, 6, 24, 72], "maximum_step": "2 h"}}


def exposed(initial, held):
    steps = [["addWave", "moisture.transient3d"], ["setInitialHumidity", initial], ["setHumidity", "z1", held], *VALUES, *TIMES]
    hand = {**blank("compound"), "materials": {"compound": COMPOUND}, "study": STUDY, "physics": {"moisture": {
        "type": "moisture.transient3d", "initial_relative_humidity": initial, "prescribed_relative_humidity": {"z1": held}}}}
    return {"doc": blank("compound"), "steps": steps}, hand


def swelling():
    steps = [["addWave", "mechanics.hygrothermal3d"], ["setHumidity", "z1", "85 %"], ["setMoistureSupport", "z0", "fixed"],
             ["setStressFreeHumidity", "0.1"], ["setTemperatures", "358 K", "175 degC"], ["setMoistureMaterial", "die", "diffusion_coefficient", "1e-12 m^2/s"], ["setImpermeable", "die", True],
             *VALUES, ["setMoistureMaterial", "compound", "hygroscopic_expansion_coefficient", "2e-4 m^3/kg"],
             *[["setMoistureMaterial", m, k, v] for m, given in (("die", ("169 GPa", "0.28", "2.6 ppm/K")), ("compound", ("24 GPa", "0.3", "10 ppm/K")))
               for k, v in zip(("youngs_modulus", "poisson_ratio", "linear_expansion_coefficient"), given)], *TIMES]
    hand = {**blank("die", "compound"), "study": STUDY, "materials": {
        "die": {"impermeable": True, "youngs_modulus": "169 GPa", "poisson_ratio": 0.28, "linear_expansion_coefficient": "2.6 ppm/K"},
        "compound": {**COMPOUND, "hygroscopic_expansion_coefficient": "2e-4 m^3/kg", "youngs_modulus": "24 GPa",
                     "poisson_ratio": 0.3, "linear_expansion_coefficient": "10 ppm/K"}},
        "physics": {"moisture": {"type": "mechanics.hygrothermal3d", "initial_relative_humidity": "0 %",
                                 "prescribed_relative_humidity": {"z1": "85 %"}, "supports": {"z0": "fixed"},
                                 "stress_free_relative_humidity": 0.1, "temperature": "358 K", "stress_free_temperature": "175 degC"}}}
    return {"doc": blank("die", "compound"), "steps": steps}, hand


def arrays(doc):
    return run(Document.from_dict(copy.deepcopy(doc)), verbose=False).arrays()


def test_e1_e6_documents_made_on_the_page_are_those_written_by_hand():
    cases = {"uptake": exposed("0 %", "100 %"), "drying": exposed("100 %", "0 %"), "swelling": swelling()}
    solved = {}
    for (name, (_job, hand)), answer in zip(cases.items(), page([job for job, _hand in cases.values()])):
        assert answer.get("doc") == hand, (name, answer)
        solved[name], other = arrays(answer["doc"]), arrays(hand)
        assert solved[name].keys() == other.keys()
        for key, value in other.items():
            np.testing.assert_array_equal(solved[name][key], value, err_msg=f"{name} {key}")
    wet, dry = (solved[k]["relative_humidity"] for k in ("uptake", "drying"))
    assert 0.05 < wet[2].min() < wet[2].max() == 1.0                      # part of the way: the comparison says something
    assert np.abs(dry - (1 - wet)).max() <= 1e-12


# E3: (the page's function and its arguments before the value, the text typed, where the document holds the value,
#      the value the document would hold as typed)
P, C = ("physics", "moisture"), ("materials", "compound")
INITIAL, HELD = (*P, "initial_relative_humidity"), (*P, "prescribed_relative_humidity", "z1")


def material(key, *texts):
    return [(["setMoistureMaterial", "compound", key], t, (*C, key), t) for t in texts]


E3 = [
    *[(["setInitialHumidity"], t, INITIAL, v) for t, v in (
        ("-1 %", "-1 %"), ("0", 0), ("1", 1), ("100 %", "100 %"), ("101 %", "101 %"), ("85", 85), ("85%", "85%"),
        ("1.0001", 1.0001), ("-0.1", -0.1), ("50 K", "50 K"), ("wet", "wet"))],
    *[(["setHumidity", "z1"], t, HELD, v) for t, v in (("0 %", "0 %"), ("0.5", 0.5), ("100.1 %", "100.1 %"), ("2", 2))],
    *[(["setStressFreeHumidity"], t, (*P, "stress_free_relative_humidity"), v) for t, v in (("30 %", "30 %"), ("-0.2", -0.2), ("30", 30))],
    *material("diffusion_coefficient", "1e-12 m^2/s", "1e-8 cm^2/s", "0 m^2/s", "-1e-12 m^2/s", "1e-6 mm^2/s", "1e-12", "1e-12 m/s"),
    *[(["setMoistureMaterial", "compound", "diffusion_coefficient"], ", ".join(v), (*C, "diffusion_coefficient"), v) for v in (
        ["8e-12 m^2/s", "4e-8 cm^2/s", "1e-12 m^2/s"], ["8e-12 m^2/s", "0 m^2/s", "1e-12 m^2/s"], ["8e-12 m^2/s", "1e-12 m^2/s"],
        ["1e-12 m^2/s"] * 4, ["8e-12 m^2/s", "-1e-12 m^2/s", "1e-12 m^2/s"], ["8e-12 m^2/s", "1 K", "1e-12 m^2/s"])],
    *material("saturated_moisture_concentration", "4 kg/m^3", "0 kg/m^3", "-4 kg/m^3", "0.004 g/cm^3", "4"),
    *material("hygroscopic_expansion_coefficient", "2e-4 m^3/kg", "0 m^3/kg", "-1e-4 m^3/kg", "0.2 cm^3/g", "2e-4"),
    *material("youngs_modulus", "24 GPa", "0 GPa", "-1 GPa", "24", "24 kg"),
    *[(["setMoistureMaterial", "compound", "poisson_ratio"], t, (*C, "poisson_ratio"), v) for t, v in (
        ("0.3", 0.3), ("0.5", 0.5), ("0.499", 0.499), ("-1", -1), ("0", 0))],
    *[(["setLongestStep"], t, ("study", "time", "maximum_step"), t) for t in ("1 h", "90 min", "0 s", "-1 h", "5", "1 kg")],
    *[(["setStoredList"], t, ("study", "time", "values"), v) for t, v in (
        ("0, 1 h", [0, 1]), ("2, 1 h", [2, 1]), ("0, 0 h", [0, 0]), ("0 h", [0]), ("-1, 1 h", [-1, 1]), ("1, 2, 4 h", [1, 2, 4]))],
    *[(["setMoistureSupport", "z0"], t, (*P, "supports", "z0"), t) for t in ("fixed", "roller", "glued")],
    *[(["setMoistureOrder"], t, (*P, "element_order"), v) for t, v in (("1", 1), ("2", 2), ("3", 3))],
]


def reads(doc):
    try:
        Document.from_dict(copy.deepcopy(doc))
        return True
    except DocumentError:
        return False


def test_e3_the_page_takes_what_the_reader_takes():
    base = swelling()[1]
    assert reads(base) and len(E3) >= 30
    found = page([{"doc": base, "steps": [[*call, text]]} for call, text, _path, _value in E3])
    for (call, text, path, value), answer in zip(E3, found):
        typed = copy.deepcopy(base)
        at = typed
        for key in path[:-1]:
            at = at[key]
        at[path[-1]] = value
        said = f"{call} {text!r}: {answer.get('error')}"
        if "error" in answer:
            assert answer["unchanged"] and not reads(typed), said          # and the page refuses nothing the reader takes
        else:
            assert reads(answer["doc"]) and reads(typed), said
    refused = sum("error" in a for a in found)
    assert 15 < refused < len(E3) - 15


def test_taking_the_stress_off_an_orthotropic_model_leaves_a_document_the_reader_takes():
    """The orthotropic record stayed and the reader refused it, with no field to remove it (found in review)."""
    meshloom = pytest.importorskip("meshloom")
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")
    from test_moisture3d_documents import package
    base = package()
    assert reads(base)
    (answer,) = page([{"doc": base, "steps": [["changed", "moisture.transient3d"]]}])
    assert reads(answer["doc"])


def test_a_number_without_a_digit_beside_its_point_is_written_as_the_reader_wants():
    """The page takes ".5 %" and writes "0.5 %"; the reader refuses the first (found in review, 2026-12-23)."""
    base = swelling()[1]
    typed = [(call, text, path, want) for call, path, kind in (
        (["setHumidity", "z1"], HELD, "%"), (["setMoistureMaterial", "compound", "youngs_modulus"], (*C, "youngs_modulus"), "GPa"),
        (["setLongestStep"], ("study", "time", "maximum_step"), "h")) for text, want in (
        (f".5 {kind}", f"0.5 {kind}"), (f"5. {kind}", f"5 {kind}"), (f"+.5e0 {kind}", f"+0.5e0 {kind}"))]
    for (call, text, path, want), answer in zip(typed, page([{"doc": base, "steps": [[*c, t]]} for c, t, _p, _w in typed])):
        at, raw = answer["doc"], copy.deepcopy(base)
        for key in path:
            at = at[key]
        assert at == want and reads(answer["doc"]), text
        holder = raw
        for key in path[:-1]:
            holder = holder[key]
        holder[path[-1]] = text
        assert not reads(raw), text


def test_temperatures_come_together_and_above_absolute_zero():
    base = swelling()[1]
    given = [("85 degC", "448 K"), ("0 K", "448 K"), ("-273.15 degC", "448 K"), ("358 K", ""), ("358", "448 K"), ("", "")]
    found = page([{"doc": base, "steps": [["setTemperatures", *pair]]} for pair in given])
    assert ["error" in a for a in found] == [False, True, True, True, True, False]
    for answer in (found[0], found[-1]):
        assert reads(answer["doc"])
    assert "temperature" not in found[-1]["doc"]["physics"]["moisture"]


def test_the_check_answers_the_readers_warnings_of_a_moisture_document():
    pytest.importorskip("fastapi", reason="the studio extra is not installed")
    from simcase.studio.model3d_api import _run_part
    doc = copy.deepcopy(swelling()[1])                                   # its study is shared between the tests
    assert _run_part(doc) == {"ok": True}
    del doc["study"]["time"]["maximum_step"]
    answer = _run_part(doc)
    assert answer["ok"] and [w["code"] for w in answer["warnings"]] == ["W-STEP-UNBOUNDED"]
    assert "give a maximum_step of about" in answer["warnings"][0]["message"]
    del doc["study"]                                                      # a model whose times are not set yet
    answer = _run_part(doc)
    assert not answer["ok"] and (answer["code"], answer["path"]) == ("E-KEY-MISSING", "study")
