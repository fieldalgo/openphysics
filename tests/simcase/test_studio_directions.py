# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 3D page's material axes, orthotropic records and conductivities of three values against the document reader and
the solver.

Registered before the implementation (2026-12-23). H1: documents made with the page's functions alone are the ones
written by hand, and solve to the same arrays. H3: a value the page takes is one the reader takes, and a value the
reader refuses is refused by the page, or written in the reader's spelling; what several values decide together is the
reader's to refuse, at the record. H4: an isotropic material made orthotropic gives the same solution within 1e-11. H8:
axes 1 and 2 exchanged, the sign of the angle, the order of G and a missing G are each caught. The page's own rules are in
``studio_model3d_directions.cjs``."""
import copy
import json
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

import simcase
from simcase import Document, DocumentError, run

EDIT = Path(simcase.__file__).parent / "studio" / "static" / "workspace-model3d-directions.mjs"
#: stdin: a list of {doc, steps: [[function, argument, ...]]}; stdout: {doc} or {error, unchanged} for each
SCRIPT = """
const at=n=>import(new URL(`workspace-model3d${n}.mjs`,process.argv[1]));
const F=Object.assign({},...await Promise.all(['','-structure','-stress','-directions'].map(at)));
let text='';for await(const part of process.stdin)text+=part;
console.log(JSON.stringify(JSON.parse(text).map(({doc,steps})=>{
 const before=JSON.stringify(doc);
 try{for(const [f,...a] of steps){const out=F[f](doc,...a);doc=out.doc??out;}return {doc};}
 catch(e){return {error:e.message,unchanged:JSON.stringify(doc)===before};}})));
"""


def page(jobs, module=EDIT):
    node = shutil.which("node")
    if node is None:
        pytest.skip("node is not installed; studio_model3d_directions.cjs checks the page's functions")
    done = subprocess.run([node, "--input-type=module", "-e", SCRIPT, module.as_uri()], input=json.dumps(jobs),
                          capture_output=True, text=True, encoding="utf-8")
    assert done.returncode == 0, done.stderr
    return json.loads(done.stdout)


def blank(*layers, materials=None):
    """Layers of 1 mm x 1 mm, each 0.5 mm thick, {region: material}; the extruded mesh needs no mesher."""
    return {"openphysics": "0.3", "name": "made on the page", "mesh": {"element_size": "0.25 mm"},
            "materials": {m: {} for m in dict.fromkeys(m for _r, m in layers)} if materials is None else materials,
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "mm", "background": {"material": None},
                "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 0.5 * len(layers)},
                "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [
                    {"name": r, "thickness": 0.5, "material": m, "region": r} for r, m in layers]}]}}}}


RECORD = {"youngs_modulus": ["140 GPa", "10 GPa", "10 GPa"], "poisson_ratio": [0.3, 0.3, 0.45],
          "shear_modulus": ["5 GPa", "5 GPa", "3.4 GPa"], "linear_expansion_coefficient": ["0.5 ppm/K", "30 ppm/K", "30 ppm/K"]}
CFRP_K = ["5 W/(m K)", "0.7 W/(m K)", "0.7 W/(m K)"]
CROSS = {"axis_1": [0, 1, 0], "axis_2": [-1, 0, 0]}
#: an isotropic start: the page makes a material orthotropic from its E and nu
START = [["setYoungsModulus", "cfrp", "10 GPa"], ["setPoissonRatio", "cfrp", "0.3"], ["setOrthotropic", "cfrp", True]]


def record_steps(keys=tuple(RECORD)):
    typed = {"youngs_modulus": "140, 10, 10 GPa", "poisson_ratio": "0.3, 0.3, 0.45", "shear_modulus": "5, 5, 3.4 GPa",
             "linear_expansion_coefficient": "0.5, 30, 30 ppm/K"}
    return [["setRecordValue", "cfrp", k, typed[k]] for k in keys]


def cross_ply():
    """The thermal stress of a [0/90] laminate whose plies conduct differently along and across the fibre."""
    base = blank(("ply_0", "cfrp"), ("ply_90", "cfrp"))
    steps = [["setFixedTemperature", "left", "300"], ["setFixedTemperature", "right", "320 K"], ["addSolidMechanics"],
             ["setSupport", "z0", "fixed"], ["setStressFree", "400"], ["setConductivity", "cfrp", "5, .7, .7 W/(m K)"], *START,
             *record_steps(), ["setTurn", "ply_90", "90"]]
    hand = {**base, "materials": {"cfrp": {"thermal_conductivity": CFRP_K, "orthotropic": RECORD}},
            "physics": {"heat": {"type": "mechanics.thermoelastic3d", "prescribed_temperature": {"left": "300 K", "right": "320 K"},
                                 "supports": {"z0": "fixed"}, "stress_free_temperature": "400 K",
                                 "material_axes": {"ply_90": CROSS}}}}
    return base, steps, hand


def skewed():
    """A ply turned out of the plane under a skew traction."""
    base = blank(("base", "steel"), ("ply", "cfrp"))
    steps = [["addStructure"], ["setSolidSupport", "z0", "fixed"], ["setTraction", "z1", ["1 MPa", "2 MPa", "3 MPa"]],
             ["setYoungsModulus", "steel", "200 GPa"], ["setPoissonRatio", "steel", "0.3"], *START,
             *record_steps(("youngs_modulus", "poisson_ratio", "shear_modulus")), ["setAxes", "ply", "0, .6, .8", "1, 0, 0"]]
    hand = {**base, "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3},
                                  "cfrp": {"orthotropic": {k: v for k, v in RECORD.items() if k[0] != "l"}}},
            "physics": {"solid": {"type": "mechanics.elasticity3d", "supports": {"z0": "fixed"},
                                  "traction": {"z1": ["1 MPa", "2 MPa", "3 MPa"]},
                                  "material_axes": {"ply": {"axis_1": [0, 0.6, 0.8], "axis_2": [1, 0, 0]}}}}}
    return base, steps, hand


def spreader():
    """Steady heat through a board that conducts along y once it is turned."""
    base = blank(("board", "fr4"), ("lid", "cu"))
    steps = [["setFixedTemperature", "left", "300"], ["setHeatSource", "lid", "1e7 W/m^3"], ["setConductivity", "cu", "400"],
             ["setConductivity", "fr4", "18, 2, 0.35 W/(m K)"], ["setTurn", "board", "-90"]]
    hand = {**base, "materials": {"fr4": {"thermal_conductivity": ["18 W/(m K)", "2 W/(m K)", "0.35 W/(m K)"]},
                                  "cu": {"thermal_conductivity": "400 W/(m K)"}},
            "physics": {"heat": {"type": "thermal.steady3d", "prescribed_temperature": {"left": "300 K"},
                                 "heat_source_density": {"lid": "1e7 W/m^3"},
                                 "material_axes": {"board": {"axis_1": [0, -1, 0], "axis_2": [1, 0, 0]}}}}}
    return base, steps, hand


CASES = {"cross ply": cross_ply, "skewed": skewed, "spreader": spreader}


def arrays(doc):
    return run(Document.from_dict(copy.deepcopy(doc)), verbose=False).arrays()


def test_h1_documents_made_on_the_page_are_those_written_by_hand():
    made = {name: case() for name, case in CASES.items()}
    for (name, (_base, _steps, hand)), answer in zip(made.items(), page([{"doc": b, "steps": s} for b, s, _h in made.values()])):
        assert answer.get("doc") == hand, (name, answer)
        got, want = arrays(answer["doc"]), arrays(hand)
        for key, value in want.items():
            np.testing.assert_array_equal(got[key], value, err_msg=f"{name} {key}")


def isotropic(kind):
    base = blank(("a", "steel"), ("b", "alu"), materials={
        "steel": {"thermal_conductivity": "50 W/(m K)", "youngs_modulus": "200 GPa", "poisson_ratio": 0.3,
                  "linear_expansion_coefficient": "12 ppm/K"},
        "alu": {"thermal_conductivity": "200 W/(m K)", "youngs_modulus": "7e4 MPa", "poisson_ratio": 0.33,
                "linear_expansion_coefficient": "2.3e-5 1/K"}})
    load = {"traction": {"z1": ["1 MPa", "2 MPa", "3 MPa"]}} if kind == "mechanics.elasticity3d" else {
        "prescribed_temperature": {"z0": "300 K", "z1": "350 K"}, "stress_free_temperature": "300 K"}
    return {**base, "physics": {"heat": {"type": kind, "supports": {"z0": "fixed"}, **load}}}


@pytest.mark.parametrize("kind", ["mechanics.elasticity3d", "mechanics.thermoelastic3d"])
def test_h4_a_material_made_orthotropic_is_the_same_material(kind):
    base = isotropic(kind)
    (answer,) = page([{"doc": base, "steps": [["setOrthotropic", "steel", True], ["setOrthotropic", "alu", True]]}])
    assert set(answer["doc"]["materials"]["alu"]) == {"thermal_conductivity", "orthotropic"}
    got, want = arrays(answer["doc"]), arrays(base)
    for key in ("displacement", "stress", "reaction_force"):
        error = np.abs(got[key] - want[key]).max() / np.abs(want[key]).max()
        print("H4", kind, key, error)
        assert error <= 1e-11


# H3: (the page's function and its arguments before the values, the texts typed, the path in the document, the values
#      as typed)
CFRP, HEAT = ("materials", "cfrp", "orthotropic"), ("physics", "heat")


def record(key, *values):
    return [(["setRecordValue", "cfrp", key], [", ".join(str(x) for x in v)], (*CFRP, key), v) for v in values]


H3 = [
    *record("youngs_modulus", ["140 GPa", "10 GPa", "10 GPa"], ["1e5 MPa", "9e9 Pa", "9 GPa"], ["140 GPa", "0 GPa", "10 GPa"],
            ["-1 GPa", "10 GPa", "10 GPa"], ["140 GPa", "10 GPa"], ["140 GPa"], ["1 GPa"] * 4, ["140 kg", "10 GPa", "10 GPa"],
            [140, 10, 10], ["a GPa", "10 GPa", "10 GPa"]),
    *record("shear_modulus", ["5 GPa", "5 GPa", "3.4 GPa"], ["5 GPa", "5 GPa", "0 GPa"], ["5 GPa", "5 GPa"], ["5 K"] * 3),
    *record("poisson_ratio", [0.3, 0.3, 0.45], [0, 0, 0], [-0.2, 0.1, 0.1], [0.6, 0.3, 0.3], [0.3, 0.3], [0.3], [0.3] * 4,
            ["0.3 GPa", 0.3, 0.3], ["x", 0.3, 0.3]),
    *record("linear_expansion_coefficient", ["0.5 ppm/K", "30 ppm/K", "30 ppm/K"], ["-1 ppm/K", "3e-5 1/K", "0 ppm/K"],
            ["1 ppm/K", "2 ppm/K"], ["1 K"] * 3, [1e-6, 1e-6, 1e-6]),
    *[(["setAxes", "ply"], [", ".join(str(x) for x in one), ", ".join(str(x) for x in two)], (*HEAT, "material_axes", "ply"),
       {"axis_1": one, "axis_2": two}) for one, two in (
        ([1, 0, 0], [0, 1, 0]), ([0, 0.6, 0.8], [1, 0, 0]), ([3, 4, 0], [-8, 6, 0]), ([1, 0, 0], [0, 0, -2]),
        ([1, 0, 0], [1, 1, 0]), ([1, 0, 0], [1e-6, 1, 0]), ([1, 0, 0], [1e-10, 1, 0]), ([0, 0, 0], [0, 1, 0]),
        ([1, 0, 0], [0, 0, 0]), ([1, 0], [0, 1, 0]), ([1, 0, 0, 0], [0, 1, 0]), ([1, 0, 0], ["y", 1, 0]),
        ([1e200, 0, 0], [0, 1e-200, 0]))],
    *[(["setConductivity", "cfrp"], [", ".join(str(x) for x in v)], ("materials", "cfrp", "thermal_conductivity"), v) for v in (
        CFRP_K, ["1 W/(m K)"] * 2, ["1 W/(m K)"] * 4, ["1 W/(m K)", "0 W/(m K)", "1 W/(m K)"], ["1 W/(m K)", "-1 W/(m K)", "1 W/(m K)"],
        ["1 W/(m K)", "1 K", "1 W/(m K)"])],
]


def placed(base, path, value):
    typed = copy.deepcopy(base)
    at = typed
    for key in path[:-1]:
        at = at.setdefault(key, {})
    at[path[-1]] = value
    return typed


def reads(doc):
    try:
        Document.from_dict(copy.deepcopy(doc))
        return True
    except DocumentError:
        return False


def base_h3():
    base = cross_ply()[2]
    return {**base, "geometry": blank(("base", "cfrp"), ("ply", "cfrp"))["geometry"],
            "physics": {"heat": {**base["physics"]["heat"], "material_axes": {"base": CROSS}}}}


def test_h3_the_page_takes_what_the_reader_takes():
    base = base_h3()
    assert reads(base) and len(H3) >= 40
    found = page([{"doc": base, "steps": [[*call, *texts]]} for call, texts, _path, _value in H3])
    for (call, texts, path, value), answer in zip(H3, found):
        said = f"{call} {texts!r}: {answer.get('error')}"
        if "error" in answer:
            assert answer["unchanged"] and not reads(placed(base, path, value)), said          # nothing the reader takes
        else:
            assert reads(answer["doc"]) and reads(placed(base, path, value)), said
    refused = sum("error" in a for a in found)
    assert 15 < refused < len(H3) - 12


def test_h3_numbers_are_written_as_the_reader_spells_them():
    base = base_h3()
    typed = [(["setRecordValue", "cfrp", "shear_modulus", ".5, 5., 3.4 GPa"], (*CFRP, "shear_modulus"), ["0.5 GPa", "5 GPa", "3.4 GPa"]),
             (["setRecordValue", "cfrp", "poisson_ratio", ".3, 0.30, 3e-1"], (*CFRP, "poisson_ratio"), [0.3, 0.3, 0.3]),
             (["setConductivity", "cfrp", ".7, 5., 1 W/(m·K)"], ("materials", "cfrp", "thermal_conductivity"),
              ["0.7 W/(m K)", "5 W/(m K)", "1 W/(m K)"]),
             (["setAxes", "ply", ".6, .8, 0.", "-.8, .6, 0"], (*HEAT, "material_axes", "ply"),
              {"axis_1": [0.6, 0.8, 0], "axis_2": [-0.8, 0.6, 0]})]
    for (step, path, want), answer in zip(typed, page([{"doc": base, "steps": [step]} for step, _p, _w in typed])):
        at = answer["doc"]
        for key in path:
            at = at[key]
        assert at == want and reads(answer["doc"]), step


def test_h3_values_that_no_solid_has_together_are_the_readers_to_refuse():
    """The limit |nu_ij| < sqrt(E_i / E_j) needs both fields: the page writes them and shows the reader's words, whose path
    is the one the page looks for."""
    base = base_h3()
    (answer,) = page([{"doc": base, "steps": [["setRecordValue", "cfrp", "poisson_ratio", "0.3, 0.3, 1.01"]]}])
    with pytest.raises(DocumentError) as err:
        Document.from_dict(answer["doc"])
    errors = [(d.code, d.path) for d in err.value.diagnostics if d.severity == "error"]
    assert errors == [("E-DOMAIN", "materials.cfrp.orthotropic.poisson_ratio")]


#: a fault in the page's module: (the text it replaces, the fault, the case it must break)
FAULTS = {
    "axes exchanged": ("e.material_axes[name]=axes;", "e.material_axes[name]={axis_1:axes.axis_2,axis_2:axes.axis_1};", "skewed"),
    "angle reversed": ("axesFromAngle(Number(m[1]))", "axesFromAngle(-Number(m[1]))", "spreader"),
    "shear order": (" },words);\n return out;", " },words);if(key==='shear_modulus')m.orthotropic[key].reverse();\n return out;", "skewed"),
    "no shear": ("shear_modulus:same(", "unknown:same(", None),
}


@pytest.mark.parametrize("fault", FAULTS)
def test_h8_a_fault_in_the_page_is_caught(fault, tmp_path):
    right, wrong, case = FAULTS[fault]
    for module in EDIT.parent.glob("*.mjs"):
        shutil.copy(module, tmp_path)
    module = tmp_path / EDIT.name
    text = module.read_text(encoding="utf-8")
    assert text.count(right) == 1
    module.write_text(text.replace(right, wrong), encoding="utf-8")
    if case is None:                                                      # H4: the converted material is not even read
        (answer,) = page([{"doc": isotropic("mechanics.elasticity3d"), "steps": [["setOrthotropic", "steel", True]]}], module)
        assert not reads(answer["doc"])
        return
    base, steps, hand = CASES[case]()                                     # H1: not the document written by hand
    (answer,) = page([{"doc": base, "steps": steps}], module)
    assert "doc" in answer and answer["doc"] != hand
