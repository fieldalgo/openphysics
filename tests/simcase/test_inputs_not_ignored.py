# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What a document gives is used, kept or refused: never dropped without a word, and never an error after the solve.

Each case was seen to fail before its fix (2026-12-23).
"""
import copy
import json
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, DocumentError, run
from simcase.thermal_regions import build_region_mesh_03

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def example(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def refusal(data):
    with pytest.raises(DocumentError) as err:
        Document.from_dict(copy.deepcopy(data)).validate()
    exc = err.value
    found = [(d.code, d.path, d.message) for d in exc.diagnostics if d.code.startswith("E-")]
    return found[0] if found else (exc.code, exc.path, exc.message)


# ----------------------------------------------------------------------------- material values that the solve does not read

#: the thermoelectric examples with the fewest unknowns, and the three piezoelectric types
UNREAD = ("piezoelectric_bimorph", "piezo_thickness_admittance", "piezo_thickness_resonator",
          "thermoelectric_generator_leg", "thermoelectric_pulse_cooling")


@pytest.mark.parametrize("name", UNREAD)
def test_material_values_that_are_not_read_are_kept_in_the_summary(name, tmp_path):
    data = example(name)
    given = {"relative_permeability": 1.5, "refractive_index": 2.0, "source": "a handbook"}
    if name.startswith("thermoelectric"):
        given["relative_permittivity"] = 3.0
    plain = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    for record in data["materials"].values():
        record.update(given)
    result = run(Document.from_dict(data), verbose=False)
    before, after = plain.arrays(), result.arrays()
    assert before.keys() == after.keys() and all(np.array_equal(before[k], after[k], equal_nan=before[k].dtype.kind in "fc") for k in before)
    out = Path(result.save(tmp_path / "out"))
    saved = json.loads((out / "summary.json").read_text(encoding="utf-8"))["materials"]
    for m, record in plain.summary()["materials"].items():
        assert {k: saved[m][k] for k in record} == json.loads(json.dumps(record))          # the values read stay as they were
        assert (saved[m]["relative_permeability"]["re"], saved[m]["refractive_index"]["re"]) == (1.5, 2.0)
        assert saved[m]["source"] == "a handbook"
        if name.startswith("thermoelectric"):
            assert saved[m]["relative_permittivity"]["re"] == 3.0


SELLMEIER = {"model": "sellmeier", "terms": [{"strength": 1.0, "resonance_wavelength_squared": "0.01 um^2"}], "reference_medium": "vacuum"}
LINEAR = {"model": "linear_resistivity", "reference_conductivity": "5.8e7 S/m", "reference_temperature": "300 K",
          "resistivity_temperature_coefficient": "0.0039 1/K", "valid": {"temperature": ["250 K", "900 K"]}}


def table(unit):
    return {"model": "temperature_table", "temperature": {"unit": "K", "values": [250, 900]}, "values": {"unit": unit, "values": [5, 4]}}


#: every model a material property takes
MODELS = {"sellmeier": ("refractive_index", SELLMEIER), "linear_resistivity": ("electrical_conductivity", LINEAR),
          "sigma table": ("electrical_conductivity", table("S/m")), "k table": ("thermal_conductivity", table("W/(m K)")),
          "seebeck table": ("seebeck_coefficient", table("V/K"))}


def joule_3d(kind):
    pytest.importorskip("meshloom")
    if kind == "steady":
        from test_joule_steady3d_temperature import doc
        return doc(0.5)
    from test_joule_transient3d_sigma_t import L, document
    return document(L / 4)


#: the documents whose summary writes a conductivity model in words of its own, and the models each takes
SUMMARIES = {"joule_temperature_regions": 2, "thermoelectric_generator_leg": 5, "thermoelectric_pulse_cooling": 5,
             "steady": 2, "transient": 2}


@pytest.mark.parametrize("name", SUMMARIES)
def test_a_model_that_is_not_read_is_kept_in_the_summary(name, tmp_path):
    data = joule_3d(name) if name in ("steady", "transient") else example(name)
    taken = {}
    for model, (key, value) in MODELS.items():
        changed = copy.deepcopy(data)
        changed["materials"]["spare"] = {key: copy.deepcopy(value)}
        try:
            Document.from_dict(copy.deepcopy(changed)).validate()
        except DocumentError:
            continue
        taken[model] = changed
    assert len(taken) == SUMMARIES[name] and "sellmeier" in taken
    for record in taken["sellmeier"]["materials"].values():
        record["refractive_index"] = copy.deepcopy(SELLMEIER)
    for model, changed in taken.items():
        doc = Document.from_dict(changed)
        doc.summary()
        out = Path(run(doc, verbose=False).save(tmp_path / model))
        saved = json.loads((out / "summary.json").read_text(encoding="utf-8"))
        kept = saved.get("materials", {}).get("spare")
        if kept is not None:
            assert kept[MODELS[model][0]]["model"] == MODELS[model][1]["model"]


# ----------------------------------------------------------------------------- temperatures on plies without an expansion

@pytest.mark.parametrize("load", [{"temperature_change": "50 K"}, {"temperature_gradient": "100 K/m"}])
@pytest.mark.parametrize("name", ["plate_angle_ply_clamped", "shell_cross_ply_panel"])
def test_a_temperature_on_a_ply_without_expansion_is_refused(name, load):
    data = example(name)
    (entry,) = data["physics"].values()
    entry.update(load)
    (record,) = data["materials"].values()
    record["orthotropic"].pop("linear_expansion_coefficient", None)
    (material,), (key,) = data["materials"], load
    code, path, said = refusal(data)
    assert (code, path) == ("E-PROPERTY-MISSING", f"materials.{material}.orthotropic.linear_expansion_coefficient")
    assert key in said
    entry[key] = load[key].replace("50 ", "0 ").replace("100 ", "0 ")                         # no temperature: nothing to expand
    Document.from_dict(copy.deepcopy(data)).validate()
    entry.update(load)
    record["orthotropic"]["linear_expansion_coefficient"] = ["0 1/K", "0 1/K"]             # a ply that does not expand says so
    Document.from_dict(copy.deepcopy(data)).validate()


def test_the_isotropic_ply_that_lacks_it_is_the_one_named():
    data = example("plate_angle_ply_clamped")
    entry = data["physics"]["plate"]
    data["materials"]["m2"] = {"youngs_modulus": "70 GPa", "poisson_ratio": 0.3}
    entry["layers"].append({"material": "m2", "thickness": "1 mm"})
    Document.from_dict(copy.deepcopy(data)).validate()                                      # no temperature: not needed
    entry["temperature_gradient"] = "100 K/m"
    assert refusal(data)[:2] == ("E-PROPERTY-MISSING", "materials.m2.linear_expansion_coefficient")


# ----------------------------------------------------------------------------- mesh keys that do nothing

MESH = {"element_size": "1 mm", "minimum_angle": "20 deg", "element_count_limit": 5000, "subdivision_count": [4, 4],
        "controls": [], "grading": {"position": ["0 mm", "0 mm"], "near": "0.1 mm", "far": "1 mm", "refinement_distance": "1 mm"}}


@pytest.mark.parametrize("key", MESH)
@pytest.mark.parametrize("name", ["machine_slotless_4pole", "machine_cogging_12s8p"])
def test_a_machine_takes_no_mesh_key(name, key):
    data = example(name)
    data["mesh"] = {key: MESH[key]}
    code, path, said = refusal(data)
    assert (code, path) == ("E-KEY-UNKNOWN", f"mesh.{key}") and "angular_divisions" in said
    data["mesh"] = {}
    Document.from_dict(data).validate()


def meshed_cavity():
    data = example("em_driven3d_dielectric_slab")
    data["physics"] = {"modes": {"type": "em.cavity3d", "boundary": "pec", "mode_count": 1, "search": "near_target", "target_frequency": "10 GHz"}}
    data.pop("results", None)
    return data


@pytest.mark.parametrize("key", ["minimum_angle", "grading"])
@pytest.mark.parametrize("make", [lambda: example("em_driven3d_dielectric_slab"), meshed_cavity], ids=["driven3d", "cavity3d"])
def test_a_box_meshed_by_element_size_takes_no_grading_and_no_minimum_angle(make, key):
    data = make()
    Document.from_dict(copy.deepcopy(data)).validate()
    data["mesh"][key] = MESH[key]
    code, path, said = refusal(data)
    assert (code, path) == ("E-KEY-UNKNOWN", f"mesh.{key}") and "use mesh.controls" in said


def triangle_count(data):
    doc = Document.from_dict(copy.deepcopy(data))
    doc.validate()
    return len(build_region_mesh_03(doc)[0].triangles)


@pytest.mark.parametrize("name, void, size", [("flow_channel_post", "post", "0.05 mm"),
                                              ("electrochemistry_secondary_cell", "rod", "0.01 mm")])
def test_an_element_size_on_a_void_beside_a_region_acts(name, void, size):
    """It is that of the void's edge (test_region_arc_refinement.py): neither the control nor the void's own is refused or said
    to have no effect."""
    data = example(name)
    before = triangle_count(data)
    controlled, own = copy.deepcopy(data), copy.deepcopy(data)
    controlled["mesh"]["controls"] = [{"select": void, "element_size": size}]
    (comp,) = own["geometry"]["components"].values()
    next(f for f in comp["features"] if f["name"] == void)["element_size"] = size
    for changed in (controlled, own):
        assert triangle_count(changed) > 1.2 * before and grading_warnings(changed) == []


def test_an_element_size_on_a_selection_that_is_partly_meshed_is_taken():
    data = example("electrochemistry_secondary_cell")
    data["mesh"]["controls"] = [{"select": {"any": ["rod", "background"]}, "element_size": "0.3 mm"}]
    Document.from_dict(data).validate()


# ----------------------------------------------------------------------------- a grading of the mesh that no physics reads

def example_types():
    """One example meshed by element_size per combination of physics types."""
    found = {}
    for path in sorted(EXAMPLES.glob("*.json")):
        data = json.loads(path.read_text(encoding="utf-8"))
        if isinstance(data, dict) and isinstance(data.get("physics"), dict) and "element_size" in data.get("mesh", {}):
            found.setdefault("+".join(sorted({p["type"] for p in data["physics"].values()})), path.stem)
    return found


TYPES = example_types()
#: the 2D types that mesh their own regions, but for em.modes2d, which reads mesh.grading
REGION_TYPES = ["em.eddy_current_axisymmetric", "em.electrostatics2d", "em.magnetostatics2d", "em.tm0_axisymmetric",
                "em.transient_eddy2d", "thermal.steady2d", "thermal.transient2d", "thermal.conjugate2d",
                "thermal.homogenization2d", "mechanics.elasticity2d", "mechanics.thermoelastic2d", "mechanics.topology2d",
                "mechanics.homogenization2d", "electrochemistry.secondary2d", "electrochemistry.tertiary2d",
                "flow.stokes2d", "flow.navier_stokes2d", "flow.transient_navier_stokes2d", "flow.darcy2d",
                "joule.temperature2d", "electric.steady2d+mechanics.thermoelastic2d+thermal.steady2d"]


def graded(name, size="1 mm"):
    data = example(name)
    data["mesh"]["grading"] = {"position": ["0 mm", "0 mm"], "near": size, "far": size, "refinement_distance": "1 mm"}
    return data


def grading_warnings(data):
    doc = Document.from_dict(copy.deepcopy(data))
    doc.validate()
    return [(d.severity, d.path) for d in doc.diagnostics if d.code == "W-MESH-INPUT-UNUSED"]


def sizes_on_what_is_not_meshed():
    """(document, the path of the size, what it is given to)"""
    post = example("flow_channel_post")                       # a void in the post's void: no meshed region touches it
    features = post["geometry"]["components"]["channel"]["features"]
    assert features[0]["type"] == "circle" and features[0]["material"] is None
    features.append({"name": "bore", "type": "circle", "cx": features[0]["cx"], "cy": features[0]["cy"],
                     "r": features[0]["r"] / 2, "material": None, "element_size": "0.05 mm"})
    piles = example("porous_sheet_pile_seepage")
    piles["geometry"]["components"]["ground"]["features"][1]["element_size"] = "0.05 m"
    layers = example("transient_plate")
    (name, comp), = layers["geometry"]["components"].items()
    assert comp["background"]["material"] is None
    comp["background"]["element_size"] = "1 mm"
    return {"a buried void": (post, "geometry.components.channel.features[1].element_size"),
            "a segment": (piles, "geometry.components.ground.features[1].element_size"),
            "a void background, 3D": (layers, f"geometry.components.{name}.background.element_size")}


@pytest.mark.parametrize("what", ["a buried void", "a segment", "a void background, 3D"])
def test_an_element_size_on_what_is_not_meshed_is_said_and_taken(what):
    data, path = sizes_on_what_is_not_meshed()[what]
    assert grading_warnings(data) == [("warning", path)]
    (key,) = [k for k in ("features", "background") if f".{k}" in path]
    (comp,) = data["geometry"]["components"].values()
    holder = comp[key] if key == "background" else comp[key][int(path.split("[")[1][0])]
    holder["element_size"] = {"value": holder["element_size"], "accept": {"W-MESH-INPUT-UNUSED": "the void was a region before"}}
    said = [d for d in Document.from_dict(copy.deepcopy(data)).diagnostics if d.code == "W-MESH-INPUT-UNUSED"]
    assert [d.acknowledged for d in said] == ["the void was a region before"]
    del holder["element_size"]
    assert grading_warnings(data) == []


def test_the_size_of_a_void_is_not_counted_in_the_mesh_estimate():
    data = example("flow_channel_post")
    data["geometry"]["components"]["channel"]["features"][0]["element_size"] = "1 um"      # counted, 2.3 million triangles
    assert grading_warnings(data) == []


@pytest.mark.parametrize("types", REGION_TYPES)
def test_a_grading_that_nothing_reads_is_said_once(types):
    name = TYPES[types]
    assert grading_warnings(example(name)) == []
    assert grading_warnings(graded(name)) == [("warning", "mesh.grading")]


def test_no_type_takes_a_grading_without_reading_warning_or_refusing_it():
    said = {}
    for types, name in TYPES.items():
        try:
            said[types] = len(grading_warnings(graded(name)))
        except DocumentError:
            continue
    assert {t for t, n in said.items() if n == 0} == {"em.modes2d"}
    assert set(REGION_TYPES) <= set(said) and set(said.values()) <= {0, 1}


def test_no_other_2d_type_reads_a_grading():
    """The types without an example too: the warning is given for each kind that does not read the key."""
    from simcase.checks import reads_grading
    from simcase.registry import kind_of_type, physics_types
    flat = {t for t in physics_types() if ("2d" in t or "axisymmetric" in t) and t.partition(".")[0] != "test"}
    assert len(flat) > 25 and {t for t in flat if reads_grading(kind_of_type(t))} == {"em.modes2d"}


def test_a_modes_entry_reads_the_grading_for_the_document():
    data = graded(TYPES["em.modes2d+thermal.steady2d"])
    data["couplings"] = {}                                      # same_mesh refuses the grading: the heat mesh would differ
    assert grading_warnings(data) == []


def test_an_unread_grading_is_not_counted_in_the_mesh_estimate():
    """1 nm elements that nothing builds were counted, and the document refused as too fine."""
    assert grading_warnings(graded(TYPES["mechanics.elasticity2d"], size="1 nm")) == [("warning", "mesh.grading")]
    assert refusal(graded("soi_strip", size="1 pm"))[0] == "E-MESH-ESTIMATE"


def test_nothing_is_said_for_a_kind_of_another_provider():
    """Such a kind may read the key; simcase does not know."""
    from dataclasses import replace

    from simcase.checks import reads_grading
    from simcase.registry import kind_of_type
    kind = kind_of_type("mechanics.elasticity2d")
    assert not reads_grading(kind) and reads_grading(kind_of_type("em.modes2d"))
    assert reads_grading(replace(kind, name="another provider's"))


def test_strict_refuses_an_unread_grading(tmp_path):
    from simcase.cli import main
    path = tmp_path / "graded.json"
    path.write_text(json.dumps(graded(TYPES["mechanics.elasticity2d"])), encoding="utf-8")
    assert main(["validate", str(path)]) == 0
    assert main(["validate", str(path), "--strict"]) == 3


@pytest.mark.parametrize("name", [TYPES[t] for t in REGION_TYPES])
def test_the_written_minimum_angle_reaches_the_mesher(name, monkeypatch):
    class Reached(Exception):
        pass

    def generate(*args, min_angle=None, **kwargs):
        raise Reached(min_angle)

    data = example(name)
    data["mesh"]["minimum_angle"] = "21 deg"
    monkeypatch.setattr("meshine.generate", generate)
    with pytest.raises(Reached) as err:
        run(Document.from_dict(data), verbose=False)
    assert err.value.args == (21.0,)
