# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""J2 plasticity in ``mechanics.explicit_dynamics3d`` documents (``model: {"type": "j2_plasticity"}``), the
registered gates:

* XP1 a document's run equals ``galerkin.explicit_dynamics3d.solve_explicit_dynamics_3d`` called here with a
  ``J2Plasticity`` this test builds from the document's JSON, by the SHA-256 of every result array (the three
  plasticity arrays included) and the step counts: the Taylor example, a Voce bar on a support with a velocity drive,
  a table-hardening block in contact with a sphere;
* XP2 MPa / Pa and GPa / Pa give the same bytes (the unit reader gives the same double for both spellings);
* XP3 the kind's stable step against the engine's first estimate, and the predicted steps against the steps taken;
* XP4 the energy ratio with the plastic work in the scale, against the one recomputed from the engine's arrays;
* XP5 every refusal by code and path before any engine call (the regions that differ, inside the body and outside it;
  a start beyond yield and one at 0.9 of it);
* XP6 the elastic documents: the shipped bar against a direct engine call, and no plasticity output on an elastic
  run (the study holds the digests of every existing document on the base and on the change);
* XP7 the summary's plastic values against the arrays and the history;
* XP9 W-EXPLICIT-PLASTIC-SHOCK on the Taylor example and on the aluminium case amendment 3 registered (its 1.5 mm
  documents; the 0.75 mm runs are the study's), with post hoc checks on the example's copper.
"""
from __future__ import annotations

import copy
import hashlib
import math
from fractions import Fraction

import numpy as np
import pytest

from galerkin.explicit_dynamics3d import (J2Plasticity, LinearHardening, RigidPlane3D, RigidSphere3D, TabularHardening,
                                          VoceHardening, solve_explicit_dynamics_3d)
from simcase import Document, DocumentError, run
from simcase import thermal3d as t3
from simcase.mechanics_explicit3d_examples import EXPLICIT_BAR_IMPACT, EXPLICIT_TAYLOR_BAR
import simcase.mechanics_explicit3d as kind

RESULT_ARRAYS = ("time", "displacement", "velocity", "kinetic_energy", "strain_energy", "external_work",
                 "dissipated_energy", "energy_balance_error", "linear_momentum", "angular_momentum", "impulse",
                 "stable_time_step", "time_step", "reaction_force", "interpolated", "contact_force", "contact_energy",
                 "frictional_dissipated_energy", "rigid_surface_work", "minimum_gap", "plastic_dissipated_energy",
                 "equivalent_plastic_strain", "pressure", "contact_step_limited", "contact_step_product")
#: the copper of the Taylor example, as the test reads it from the document (SI)
COPPER = dict(E=117e9, nu=0.35, rho=8930.0, sy=400e6, H=100085500.0)


# ----------------------------------------------------------------------------- documents

def layers(name, x, y, z, layer_list):
    return {"dimension": "3d", "length_unit": "mm", "domain": {"xmin": 0, "xmax": x, "ymin": 0, "ymax": y,
                                                              "zmin": 0, "zmax": z},
            "background": {"material": None},
            "features": [{"name": name, "type": "layers", "z0": 0, "layers": layer_list}]}


def document(component, materials, physics, times, element_size):
    return {"openphysics": "0.3", "name": "explicit plasticity",
            "geometry": {"version": 1, "components": {"body": component}}, "materials": materials,
            "physics": {"run": {"type": "mechanics.explicit_dynamics3d", **physics}},
            "study": {"type": "transient", "time": {"unit": "s", "values": list(times)}},
            "mesh": {"element_size": element_size}}


#: the tests' Taylor run: the shipped example's document to 20 us (three outputs), so the file stays fast; the
#: shipped example itself (to 80 us) is unchanged
TAYLOR_TIMES_US = [0, 10, 20]


def taylor():
    tree = copy.deepcopy(EXPLICIT_TAYLOR_BAR)
    tree["study"]["time"]["values"] = list(TAYLOR_TIMES_US)
    return tree


VOCE_STEEL = {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "mass_density": "7800 kg/m^3",
              "yield_stress": "250 MPa", "saturation_stress": "150 MPa", "saturation_rate": 20,
              "isotropic_hardening_modulus": "1 GPa"}
VOCE_TIMES = np.linspace(0.0, 5e-5, 6)
VOCE_DRIVE = ([0.0, 1e-5, 5e-5], [0.0, -5.0, -5.0])


def voce_bar():
    """A 10 x 10 x 40 mm steel bar fixed on z0, its z1 end pushed by a prescribed velocity ramped to 5 m/s over
    10 us (about 0.56 % compression at 50 us), Voce hardening, the element volume ratio (nodal_volume false)."""
    physics = {"model": {"type": "j2_plasticity", "hardening": "voce", "nodal_volume": False},
               "supports": {"z0": "fixed"},
               "prescribed_velocity": {"z1": {"z": {"waveform": "table",
                                                    "time": {"unit": "s", "values": VOCE_DRIVE[0]},
                                                    "values": {"unit": "m/s", "values": VOCE_DRIVE[1]}}}}}
    return document(layers("bar", 10, 10, 40, [{"name": "steel", "thickness": 40, "material": "steel"}]),
                    {"steel": dict(VOCE_STEEL)}, physics, VOCE_TIMES, "5 mm")


TABLE_ALUMINIUM = {"youngs_modulus": "70 GPa", "poisson_ratio": 0.33, "mass_density": "2700 kg/m^3",
                   "yield_stress": "100 MPa",
                   "flow_stress_table": {"equivalent_plastic_strain": [0, 0.05, 0.2],
                                         "flow_stress": {"unit": "MPa", "values": [100, 150, 200]}}}
TABLE_TIMES = np.linspace(0.0, 1e-5, 6)


def table_block():
    """A 10 x 10 x 5 mm aluminium block fixed on z0, a 6 mm rigid sphere pressed 0.2 mm into z1 over 10 us, table
    hardening (the largest equivalent plastic strain passes the table's second point)."""
    physics = {"model": {"type": "j2_plasticity", "hardening": "table"}, "supports": {"z0": "fixed"},
               "contact": {"ball": {"boundary": "z1",
                                    "rigid_sphere": {"center": ["5 mm", "5 mm", "11.0001 mm"], "radius": "6 mm"},
                                    "displacement": {"value": ["0 mm", "0 mm", "-0.2 mm"],
                                                     "factor": {"waveform": "table",
                                                                "time": {"unit": "s", "values": [0, 1e-5]},
                                                                "values": {"values": [0, 1]}}}}}}
    return document(layers("block", 10, 10, 5, [{"name": "aluminium", "thickness": 5, "material": "aluminium"}]),
                    {"aluminium": copy.deepcopy(TABLE_ALUMINIUM)}, physics, TABLE_TIMES, "2.5 mm")


# ----------------------------------------------------------------------------- the test's own engine calls

def built(tree):
    doc = Document.from_dict(copy.deepcopy(tree))
    doc.validate()
    return t3.build(doc)


def interp(times, values):
    times, values = np.asarray(times, dtype=float), np.asarray(values, dtype=float)
    return lambda t: float(np.interp(float(t), times, values))


def nodes_of(faces):
    return np.unique(np.asarray(faces)).tolist()


def api_taylor(mesh):
    law = J2Plasticity(yield_stress=COPPER["sy"], hardening=LinearHardening(isotropic_hardening_modulus=COPPER["H"]))
    region = list(mesh.region_names)[0]
    return dict(youngs_modulus={region: COPPER["E"]}, poisson_ratio={region: COPPER["nu"]},
                mass_density={region: COPPER["rho"]},
                time=np.array([float(Fraction(t, 10 ** 6)) for t in TAYLOR_TIMES_US]), model=law,
                initial_velocity=np.tile([0.0, 0.0, -227.0], (mesh.num_nodes, 1)),
                contact={"z0": RigidPlane3D([0.0, 0.0, -1e-9], [0.0, 0.0, 1.0])}, contact_step_limit=0.25)


def api_voce(mesh):
    law = J2Plasticity(yield_stress=250e6, hardening=VoceHardening(saturation_stress=150e6, saturation_rate=20.0,
                                                                   isotropic_hardening_modulus=1e9),
                       nodal_volume=False)
    held = {(n, c): 0.0 for n in nodes_of(mesh.tagged_faces["z0"]) for c in range(3)}
    pushed = {(n, 2): interp(*VOCE_DRIVE) for n in nodes_of(mesh.tagged_faces["z1"])}
    return dict(youngs_modulus={"steel": 200e9}, poisson_ratio={"steel": 0.3}, mass_density={"steel": 7800.0},
                time=VOCE_TIMES, model=law, prescribed_displacement=dict(sorted(held.items())),
                prescribed_velocity=dict(sorted(pushed.items())))


def api_table(mesh):
    law = J2Plasticity(yield_stress=100e6, hardening=TabularHardening(equivalent_plastic_strain=[0.0, 0.05, 0.2],
                                                                      flow_stress=[100e6, 150e6, 200e6]))
    held = {(n, c): 0.0 for n in nodes_of(mesh.tagged_faces["z0"]) for c in range(3)}
    factor = interp([0.0, 1e-5], [0.0, 1.0])
    ball = RigidSphere3D([0.005, 0.005, 0.0110001], radius=0.006,
                         displacement=lambda t: np.array([0.0, 0.0, -2e-4]) * factor(t))
    return dict(youngs_modulus={"aluminium": 70e9}, poisson_ratio={"aluminium": 0.33},
                mass_density={"aluminium": 2700.0}, time=TABLE_TIMES, model=law,
                prescribed_displacement=dict(sorted(held.items())), contact={"z1": ball})


def digest(solved) -> dict:
    out = {key: hashlib.sha256(np.ascontiguousarray(np.asarray(getattr(solved, key))).tobytes()).hexdigest()
           for key in RESULT_ARRAYS}
    out["steps"] = (int(solved.step_count), int(solved.rollback_count))
    return out


def solved(tree):
    return run(Document.from_dict(copy.deepcopy(tree)), verbose=False)


CASES = {"taylor": (taylor, api_taylor), "voce": (voce_bar, api_voce), "table": (table_block, api_table)}


class Runs(dict):
    """The XP1 documents' runs and the test's own engine calls on their meshes, each made when first asked for (so
    that one document that fails does not stop the others' checks)."""

    def __missing__(self, key):
        make, api = CASES[key]
        mesh, _route, _built = built(make())
        self[key] = (solved(make()), solve_explicit_dynamics_3d(mesh, **api(mesh)))
        return self[key]

    def items(self):
        return [(key, self[key]) for key in CASES]


@pytest.fixture(scope="module")
def runs():
    """Shared by XP1-XP4, XP7 and XP9."""
    return Runs()


# ----------------------------------------------------------------------------- XP1

@pytest.mark.parametrize("key", list(CASES))
def test_xp1_the_run_equals_the_engine_called_with_the_documents_law(key, runs):
    result, reference = runs[key]
    assert type(result.law) is J2Plasticity
    assert digest(result.solved) == digest(reference)
    ep = np.asarray(reference.equivalent_plastic_strain)
    print(f"XP1 {key}: {result.mesh.num_tets} tetrahedra, {reference.step_count} steps, largest ep {ep.max():.4g}, "
          f"plastic work {float(reference.plastic_dissipated_energy[-1]):.4g} J")
    assert ep.max() > 0                      # each document yields, so the law is exercised


# ----------------------------------------------------------------------------- XP2

def test_xp2_the_unit_reader_gives_one_double_for_both_spellings():
    from physmat import units
    pairs = (("400 MPa", "4e8 Pa", "yield_stress"), ("117 GPa", "1.17e11 Pa", "youngs_modulus"),
             ("100.0855 MPa", "100085500 Pa", "isotropic_hardening_modulus"), ("150 MPa", "1.5e8 Pa", "saturation_stress"),
             ("1 GPa", "1e9 Pa", "isotropic_hardening_modulus"))
    for a, b, quantity in pairs:
        x, y = units.convert(a, quantity).value, units.convert(b, quantity).value
        print(f"XP2 reader: {a!r} -> {x!r}, {b!r} -> {y!r}")
        assert x == y and np.float64(x).tobytes() == np.float64(y).tobytes()


def comparable(result):
    summary = {k: v for k, v in result.summary().items() if k not in ("timing", "resolved_inputs", "extent")}
    return digest(result.solved), summary, result.history_csv(), {k: v.tobytes() for k, v in result.arrays().items()}


def taylor_in_pa(tree):
    m = tree["materials"]["copper"]
    m.update(youngs_modulus="117000000000 Pa", yield_stress="400000000 Pa", isotropic_hardening_modulus="100085500 Pa")


def voce_in_pa(tree):
    tree["materials"]["steel"].update(youngs_modulus="2e11 Pa", yield_stress="2.5e8 Pa", saturation_stress="1.5e8 Pa",
                                      isotropic_hardening_modulus="1e9 Pa")


def table_in_pa(tree):
    m = tree["materials"]["aluminium"]
    m.update(youngs_modulus="7e10 Pa", yield_stress="1e8 Pa")
    m["flow_stress_table"]["flow_stress"] = {"unit": "Pa", "values": [1e8, 1.5e8, 2e8]}


@pytest.mark.parametrize("key,change", [("taylor", taylor_in_pa), ("voce", voce_in_pa), ("table", table_in_pa)])
def test_xp2_mpa_gpa_and_pa_give_the_same_bytes(key, change, runs):
    tree = CASES[key][0]()
    change(tree)
    assert comparable(solved(tree)) == comparable(runs[key][0])


# ----------------------------------------------------------------------------- XP3, XP4, XP7

def test_xp3_the_kinds_stable_step_is_the_engines_first_estimate(runs):
    for key, (result, _ref) in runs.items():
        mine, engine = result.cost["stable_time_step"], float(result.solved.stable_time_step[0])
        print(f"XP3 {key}: kind {mine!r} s, engine {engine!r} s, relative {abs(mine / engine - 1):.2e}")
        assert abs(mine / engine - 1.0) <= 1e-10


@pytest.mark.parametrize("key", ["taylor", "voce"])
def test_xp3_the_predicted_steps_are_the_steps_taken(key, runs):
    result = runs[key][0]
    print(f"XP3 {key}: {result.solved.step_count} steps, predicted {result.cost['steps']}, contact step cap "
          f"{'set the step' if result.cost['contact_step_limited'] else 'not limiting'}")
    assert result.solved.step_count == result.cost["steps"]


def test_xp4_the_energy_ratio_is_the_engine_s_over_the_largest_stored_energy(runs):
    result, reference = runs["taylor"]
    s = reference
    stored = np.asarray(s.kinetic_energy) + np.asarray(s.strain_energy) + np.asarray(s.contact_energy)
    scale = float(np.max(stored))       # the bar's kinetic energy at the start: plastic work and outer work are left out
    at_outputs = float(np.max(np.abs(np.asarray(s.energy_balance_error))))
    summary = result.summary()["energy"]
    print(f"XP4: ratio {result.energy_ratio:.6e} (at the outputs {at_outputs / scale:.6e}), scale {scale:.6g} J, "
          f"plastic work {float(s.plastic_dissipated_energy[-1]):.6g} J")
    assert scale == stored[0] and scale <= result.energy_scale <= 1.01 * scale          # every step, not only the outputs
    assert result.energy_error == s.largest_energy_balance_error >= at_outputs > 0      # over every step
    assert result.energy_scale == s.energy_scale and result.energy_ratio == result.energy_error / s.energy_scale
    assert summary["ratio"] == result.energy_ratio and summary["level"] == kind.ENERGY_LEVEL == 1e-2
    assert ("W-EXPLICIT-ENERGY-BALANCE" in {d.code for d in result.doc.diagnostics}) is (result.energy_ratio > 1e-2)


@pytest.mark.parametrize("key", list(CASES))
def test_xp7_the_summary_values_are_the_arrays(key, runs):
    result, _ref = runs[key]
    plasticity = result.summary()["plasticity"]
    ep = np.asarray(result.solved.equivalent_plastic_strain)
    k, t = np.unravel_index(int(np.argmax(ep)), ep.shape)
    largest = plasticity["largest_equivalent_plastic_strain"]
    assert largest["value"]["value"] == float(ep.max())
    assert (largest["time"]["value"], largest["tetrahedron"]) == (float(result.time[k]), int(t))
    assert largest["region"] == result.mesh.region_names[int(np.asarray(result.mesh.regions)[t])]
    header, *rows = [line.split(",") for line in result.history_csv().strip().split("\n")]
    column = header.index("plastic_dissipated_energy_J")
    assert column == header.index("energy_balance_error_J") - 1
    last = float(rows[-1][column])
    assert plasticity["final_plastic_work"]["value"] == last == float(result.solved.plastic_dissipated_energy[-1])
    pressure = np.asarray(result.solved.pressure)
    assert plasticity["pressure_range"]["minimum"]["value"] == float(pressure.min())
    assert plasticity["pressure_range"]["maximum"]["value"] == float(pressure.max())
    arrays = result.arrays()
    assert np.array_equal(arrays["equivalent_plastic_strain"], ep)
    assert np.array_equal(arrays["pressure"], pressure)
    shapes = result.summary()["field_locations"]
    assert shapes["equivalent_plastic_strain"] == shapes["pressure"] == "times_tetrahedra"


# ----------------------------------------------------------------------------- XP9 (the Taylor example)

def test_xp9_the_taylor_example_warns_of_its_plastic_shock(runs):
    result = runs["taylor"][0]
    found = [d for d in result.doc.diagnostics if d.code == "W-EXPLICIT-PLASTIC-SHOCK"]
    assert [d.path for d in found] == ["physics.impact.initial_velocity.bar"]
    lim = closed_form_hel(COPPER["E"], COPPER["nu"], COPPER["rho"], COPPER["sy"])
    print(f"XP9 Taylor: v 227 m/s against v_HEL {lim['velocity']:.6g} m/s; {found[0].message[:200]}")
    assert 21.0 < lim["velocity"] < 21.3
    assert "227 m/s" in found[0].message and f"{lim['velocity']:.6g} m/s" in found[0].message
    assert any(d["code"] == "W-EXPLICIT-PLASTIC-SHOCK" for d in result.summary()["diagnostics"])
    # the shipped example itself (to 80 us), before its solve
    assert [w for w, _m in shock(copy.deepcopy(EXPLICIT_TAYLOR_BAR))[0]] == ["physics.impact.initial_velocity.bar"]


# ----------------------------------------------------------------------------- XP5

@pytest.fixture
def engine_calls(monkeypatch):
    """Counts the engine calls; the stand-in stops a run there, so nothing large runs."""
    import galerkin.explicit_dynamics3d as engine

    class Reached(Exception):
        pass

    class Calls(list):
        reached = Reached
    calls = Calls()

    def stand_in(*args, **kwargs):
        calls.append(kwargs)
        raise Reached
    monkeypatch.setattr(engine, "solve_explicit_dynamics_3d", stand_in)
    return calls


P = ["physics", "run"]


def edit(tree, path, value=None, delete=False):
    *head, last = path
    node = tree
    for key in head:
        node = node[key]
    if delete:
        del node[last]
    else:
        node[last] = value
    return tree


def plastic_block(**material):
    """A small steel block on z0, its z1 face pushed at 1 m/s, linear hardening; ``material`` edits its record."""
    record = {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "mass_density": "7800 kg/m^3",
              "yield_stress": "250 MPa", "isotropic_hardening_modulus": "1 GPa", **material}
    record = {k: v for k, v in record.items() if v is not None}
    physics = {"model": {"type": "j2_plasticity"}, "supports": {"z0": "fixed"},
               "prescribed_velocity": {"z1": {"z": "-1 m/s"}}}
    return document(layers("block", 10, 10, 10, [{"name": "steel", "thickness": 10, "material": "steel"}]),
                    {"steel": record}, physics, [0.0, 1e-6], "5 mm")


def with_model(tree, **model):
    tree["physics"]["run"]["model"].update(model)
    return tree


def two_layers(yield_b="300 MPa"):
    """Two slab layers of two materials that give different yield stresses (both in the body)."""
    tree = plastic_block()
    steel = tree["materials"]["steel"]
    tree["materials"]["harder"] = dict(steel, yield_stress=yield_b)
    tree["geometry"]["components"]["body"]["features"][0]["layers"] = [
        {"name": "lower", "thickness": 5, "material": "steel"}, {"name": "upper", "thickness": 5, "material": "harder"}]
    return tree


def hidden_region(yield_hidden="300 MPa"):
    """A feature wholly covered by a later one: its region (and material) is outside the body the mesh solves."""
    tree = plastic_block()
    steel = tree["materials"]["steel"]
    tree["materials"]["other"] = dict(steel, yield_stress=yield_hidden)
    tree["geometry"]["components"]["body"]["features"] = [
        {"name": "hidden", "type": "box", "xmin": 2, "xmax": 6, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 10,
         "material": "other"},
        {"name": "block", "type": "box", "xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 10,
         "material": "steel"}]
    tree["physics"]["run"]["supports"] = {"z0": "fixed"}
    return tree


def table_record(strains, stresses_mpa, yield_stress="100 MPa"):
    return {"yield_stress": yield_stress, "isotropic_hardening_modulus": None,
            "flow_stress_table": {"equivalent_plastic_strain": strains,
                                  "flow_stress": {"unit": "MPa", "values": stresses_mpa}}}


def table_doc(strains, stresses_mpa, yield_stress="100 MPa"):
    return with_model(plastic_block(**table_record(strains, stresses_mpa, yield_stress)), hardening="table")


M = ["materials", "steel"]
REFUSALS = {
    "no_yield_stress": (lambda: plastic_block(yield_stress=None), "E-PROPERTY-MISSING", "materials.steel.yield_stress"),
    "zero_yield_stress": (lambda: plastic_block(yield_stress="0 MPa"), "E-DOMAIN", "materials.steel.yield_stress"),
    # amendment 2: a yield stress above Young's modulus (a yield strain above 1; most likely a unit slip)
    "yield_stress_above_e": (lambda: plastic_block(yield_stress="250 GPa"), "E-DOMAIN", "materials.steel.yield_stress"),
    "negative_hardening": (lambda: plastic_block(isotropic_hardening_modulus="-1 MPa"), "E-DOMAIN",
                           "materials.steel.isotropic_hardening_modulus"),
    "voce_without_rate": (lambda: with_model(plastic_block(saturation_stress="100 MPa"), hardening="voce"),
                          "E-PROPERTY-MISSING", "materials.steel.saturation_rate"),
    "voce_negative_saturation": (lambda: with_model(plastic_block(saturation_stress="-100 MPa", saturation_rate=10),
                                                    hardening="voce"), "E-DOMAIN", "materials.steel.saturation_stress"),
    "table_missing": (lambda: with_model(plastic_block(), hardening="table"), "E-PROPERTY-MISSING",
                      "materials.steel.flow_stress_table"),
    "table_unsorted": (lambda: table_doc([0, 0.2, 0.1], [100, 150, 200]), "E-DOMAIN",
                       "materials.steel.flow_stress_table.equivalent_plastic_strain"),
    "table_not_from_zero": (lambda: table_doc([0.01, 0.1, 0.2], [100, 150, 200]), "E-DOMAIN",
                            "materials.steel.flow_stress_table.equivalent_plastic_strain"),
    "table_decreasing": (lambda: table_doc([0, 0.1, 0.2], [100, 150, 120]), "E-DOMAIN",
                         "materials.steel.flow_stress_table.flow_stress"),
    "table_first_not_yield": (lambda: table_doc([0, 0.1, 0.2], [110, 150, 200]), "E-DOMAIN",
                              "materials.steel.flow_stress_table.flow_stress"),
    "c01_fraction": (lambda: with_model(plastic_block(), c01_fraction=0.2), "E-KEY-UNKNOWN",
                     "physics.run.model.c01_fraction"),
    "terms": (lambda: with_model(plastic_block(), terms=[{"weight": 1, "exponent": 2}]), "E-KEY-UNKNOWN",
              "physics.run.model.terms"),
    "hardening_on_an_elastic_model": (lambda: edit(plastic_block(), P + ["model"],
                                                   {"type": "mooney_rivlin", "c01_fraction": 0.2, "hardening": "voce"}),
                                      "E-KEY-UNKNOWN", "physics.run.model.hardening"),
    "poisson_above_045": (lambda: plastic_block(poisson_ratio=0.46), "E-DOMAIN", "materials.steel.poisson_ratio"),
    "kinematic_hardening": (lambda: plastic_block(kinematic_hardening_modulus="1 GPa"), "E-CONTRACT",
                            "materials.steel.kinematic_hardening_modulus"),
    "regions_differ": (two_layers, "E-CONTRACT", "materials.harder.yield_stress"),
}


@pytest.mark.parametrize("case", list(REFUSALS))
def test_xp5_each_refusal_by_code_and_path_before_any_engine_call(case, engine_calls):
    make, code, path = REFUSALS[case]
    with pytest.raises(DocumentError) as caught:
        solved(make())
    print(f"XP5 {case}: {caught.value.code} at {caught.value.path}: {str(caught.value)[:200]}")
    assert engine_calls == []
    assert (caught.value.code, caught.value.path) == (code, path)


def test_xp5_the_regions_that_differ_are_named_with_their_materials(engine_calls):
    with pytest.raises(DocumentError) as caught:
        solved(two_layers())
    words = str(caught.value)
    # slab layers name their regions by their materials
    assert "regions 'steel' (material 'steel') and 'harder' (material 'harder')" in words


def test_xp5_a_region_outside_the_body_is_not_compared(engine_calls):
    doc = Document.from_dict(copy.deepcopy(hidden_region()))
    doc.validate()
    assert set(t3._plan(doc).regions.values()) == {"steel"}       # the hidden feature is not meshed
    with pytest.raises(engine_calls.reached):
        solved(hidden_region())
    assert engine_calls[-1]["model"].yield_stress == 250e6


def test_xp5_the_same_values_in_two_materials_are_one_law(engine_calls):
    with pytest.raises(engine_calls.reached):
        solved(two_layers("250 MPa"))


# a start beyond yield: the block displaced by delta along x with z0 held, so the bottom elements shear

def start_tree(delta_mm):
    tree = plastic_block()
    run_ = tree["physics"]["run"]
    run_.pop("prescribed_velocity")
    run_["initial_displacement"] = {"steel": [f"{delta_mm!r} mm", "0 mm", "0 mm"]}
    return tree


def independent_start_ratio(mesh, delta):
    """max over the tetrahedra of the von Mises equivalent of the Hencky stress at the start, over sigma_y, written
    here: F = I + grad u by each tetrahedron's edges, b = F F^T, tau = 2 mu dev(1/2 ln b)."""
    u = np.zeros((mesh.num_nodes, 3))
    u[:, 0] = delta
    u[np.unique(np.asarray(mesh.tagged_faces["z0"]))] = 0.0
    mu = 200e9 / (2 * 1.3)
    worst = 0.0
    for tet in np.asarray(mesh.tets):
        x = np.asarray(mesh.nodes)[tet]
        dx = (x[1:] - x[0]).T
        du = (u[tet][1:] - u[tet][0]).T
        f = np.eye(3) + du @ np.linalg.inv(dx)
        w = np.linalg.eigvalsh(f @ f.T)
        e = 0.5 * np.log(w)
        dev = e - e.mean()
        worst = max(worst, math.sqrt(1.5) * 2 * mu * float(np.linalg.norm(dev)))
    return worst / 250e6


def test_xp5_a_start_beyond_yield_is_refused_and_one_at_09_of_it_runs(engine_calls):
    mesh, _route, _b = built(start_tree(0.001))
    at_one_um = independent_start_ratio(mesh, 1e-6)
    delta = 0.9 / at_one_um * 1e-6                    # metres; the stress is linear in delta to O(strain)
    ratio = independent_start_ratio(mesh, delta)
    print(f"XP5 start: 0.9 sigma_y at delta {delta * 1e3:.6g} mm (independent ratio {ratio:.6f})")
    assert 0.89 <= ratio <= 0.91
    with pytest.raises(engine_calls.reached):
        solved(start_tree(delta * 1e3))
    assert len(engine_calls) == 1
    beyond = 1.2 * delta
    assert independent_start_ratio(mesh, beyond) > 1.0
    with pytest.raises(DocumentError) as caught:
        solved(start_tree(beyond * 1e3))
    print("XP5 start beyond yield:", str(caught.value)[:240])
    assert (caught.value.code, caught.value.path) == ("E-DOMAIN", "physics.run.initial_displacement.steel")
    assert len(engine_calls) == 1


# ----------------------------------------------------------------------------- XP6 (elastic documents)

#: the outputs of an elastic run, as before plasticity (the history header and the fields)
ELASTIC_HISTORY = ["time_s", "interpolated", "kinetic_energy_J", "strain_energy_J", "external_work_J",
                   "dissipated_energy_J", "contact_energy_J", "frictional_dissipated_energy_J", "rigid_surface_work_J",
                   "energy_balance_error_J", "contact_force_x_N", "contact_force_y_N", "contact_force_z_N",
                   "minimum_gap_m", "linear_momentum_x_kg_m_per_s", "linear_momentum_y_kg_m_per_s",
                   "linear_momentum_z_kg_m_per_s", "stable_time_step_s", "time_step_s"]


def free_bar():
    physics = {"initial_velocity": {"steel": ["1 m/s", "0.5 m/s", "0 m/s"]}}
    return document(layers("bar", 200, 20, 20, [{"name": "steel", "thickness": 20, "material": "steel"}]),
                    {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.0, "mass_density": "7800 kg/m^3"}},
                    physics, np.linspace(0.0, 1e-4, 11), "10 mm")


def test_xp6_an_elastic_run_writes_no_plasticity_output():
    result = solved(free_bar())
    assert set(result.arrays()) == {"node_coordinates", "tetrahedra", "tetrahedron_regions", "time", "interpolated",
                                    "displacement", "velocity", "reaction_force"}
    assert result.history_rows()[0] == ELASTIC_HISTORY
    summary = result.summary()
    assert "plasticity" not in summary and summary["model"] == "neo_hookean"
    assert not np.any(np.asarray(result.solved.plastic_dissipated_energy))


def test_xp6_plasticity_keys_on_an_elastic_run_are_read_and_not_used():
    tree = free_bar()
    tree["materials"]["steel"]["yield_stress"] = "250 MPa"
    result = solved(tree)
    assert {d.path for d in result.doc.diagnostics if d.code == "I-UNUSED-PROPERTY"} == {"materials.steel.yield_stress"}
    assert "plasticity" not in result.summary()


#: the shipped bar's document to its 25th output (0.12 ms, inside the contact), so that the check runs on every PR
BAR_OUTPUTS = 25


def shipped_bar():
    tree = copy.deepcopy(EXPLICIT_BAR_IMPACT)
    tree["study"]["time"]["values"] = tree["study"]["time"]["values"][:BAR_OUTPUTS]
    return tree


def api_bar_impact(mesh):
    region = list(mesh.region_names)[0]
    return dict(youngs_modulus={region: 200e9}, poisson_ratio={region: 0.0}, mass_density={region: 7800.0},
                time=np.array([float(Fraction(5 * k, 10 ** 6)) for k in range(BAR_OUTPUTS)]),
                initial_velocity=np.tile([-1.0, 0.0, 0.0], (mesh.num_nodes, 1)),
                contact={"left": RigidPlane3D([-1e-6, 0.0, 0.0], [1.0, 0.0, 0.0])})


def test_xp6_the_shipped_bar_equals_the_engine():
    """Amendment 1: no digest constant; the kind's run of a shipped elastic example against a direct engine call on
    its mesh, bit for bit (the documents of the kind's own test are its G1). Post hoc, for the time budget: the
    shipped bar's document to 0.12 ms (25 outputs, the bar on the wall), and the sphere indentation (15 s for the
    pair) is compared by the study's digests only."""
    tree = shipped_bar()
    mesh, _route, _b = built(tree)
    result = solved(tree).solved
    assert np.any(np.asarray(result.contact_force))                    # the contact acts in the shortened run
    assert digest(result) == digest(solve_explicit_dynamics_3d(mesh, **api_bar_impact(mesh)))


# ----------------------------------------------------------------------------- XP9, post hoc (the copper)

def driven_bar(drive):
    """Post hoc: the Taylor example's copper as a 10 x 10 x 40 mm bar fixed on z0, its z1 face driven along z."""
    copper = {k: v for k, v in EXPLICIT_TAYLOR_BAR["materials"]["copper"].items() if k != "source"}
    physics = {"model": {"type": "j2_plasticity"}, "supports": {"z0": "fixed"},
               "prescribed_velocity": {"z1": {"z": drive}}}
    return document(layers("bar", 10, 10, 40, [{"name": "copper", "thickness": 40, "material": "copper"}]),
                    {"copper": copper}, physics, np.linspace(0.0, 2e-5, 5), "5 mm")


def shock(tree):
    doc = Document.from_dict(copy.deepcopy(tree))
    doc.validate()
    doc = doc.copy()
    doc.validate()
    mesh, _route, built_ = t3.build(doc)
    law = kind.plasticity_model(doc, mesh)
    found = kind.plastic_shock(doc, mesh, built_, law)
    return found, mesh


def ramp(speed, duration):
    return {"waveform": "table", "time": {"unit": "s", "values": [0, duration, 1]},
            "values": {"unit": "m/s", "values": [0, speed, speed]}}


def closed_form_hel(e, nu, rho, sy):
    """The uniaxial-strain Hugoniot elastic limit, written here: c_L and v_HEL = sigma_y (1 - nu)/(1 - 2 nu)/(rho c_L)."""
    c_l = math.sqrt(e * (1 - nu) / ((1 + nu) * (1 - 2 * nu) * rho))
    return {"speed": c_l, "velocity": sy * (1 - nu) / (1 - 2 * nu) / (rho * c_l)}


V_HEL = closed_form_hel(COPPER["E"], COPPER["nu"], COPPER["rho"], COPPER["sy"])


def test_xp9_post_hoc_v_hel_is_the_uniaxial_strain_closed_form():
    e, rho, sy = COPPER["E"], COPPER["rho"], COPPER["sy"]
    mine = kind.hugoniot_limit(COPPER["sy"], COPPER["E"], COPPER["nu"], COPPER["rho"])
    assert abs(mine["velocity"] / V_HEL["velocity"] - 1) <= 1e-12 and abs(mine["speed"] / V_HEL["speed"] - 1) <= 1e-12
    # the bar speed and sigma_y would give 12.4 m/s, not 21.2
    assert abs(sy / (rho * math.sqrt(e / rho)) - V_HEL["velocity"]) > 5.0


def test_xp9_post_hoc_a_step_above_v_hel_warns_and_one_at_09_does_not():
    found, mesh = shock(driven_bar(f"{-1.1 * V_HEL['velocity']!r} m/s"))
    assert [w for w, _m in found] == ["physics.run.prescribed_velocity.z1"]
    found, _ = shock(driven_bar(f"{-0.9 * V_HEL['velocity']!r} m/s"))
    assert found == []


def test_xp9_post_hoc_a_ramp_over_three_transit_times_does_not_warn_and_a_faster_one_does():
    _f, mesh = shock(driven_bar("0 m/s"))
    window = kind.SHOCK_TRANSIT_TIMES * kind.smallest_edge(mesh) / V_HEL["speed"]
    print(f"XP9 post hoc: h_min {kind.smallest_edge(mesh):.4g} m, window {window:.4g} s, v_HEL {V_HEL['velocity']:.6g}")
    assert shock(driven_bar(ramp(-227.0, 1.01 * window)))[0] == []
    assert len(shock(driven_bar(ramp(-227.0, 0.5 * window)))[0]) == 1
    assert len(shock(driven_bar(ramp(-227.0, 0.0 + 1e-12)))[0]) == 1


def test_xp9_the_window_is_18_transit_times_from_the_ladder():
    """Amendment 2 (post hoc after the review): the measured uniaxial-strain ladder (copper, 200 and 60 m/s, 1.5 and
    0.75 mm) gives a mean plastic strain error above 10 % for every ramp up to 12 h_min/c_L and at most 7.4 % at 18,
    so a ramp shorter than 18 h_min/c_L is a step: one over 12 warns, one over 18.5 does not."""
    _f, mesh = shock(driven_bar("0 m/s"))
    transit = kind.smallest_edge(mesh) / V_HEL["speed"]
    assert len(shock(driven_bar(ramp(-200.0, 12 * transit)))[0]) == 1
    assert shock(driven_bar(ramp(-200.0, 18.5 * transit)))[0] == []
    (path, words), = shock(driven_bar(ramp(-200.0, 12 * transit)))[0]
    assert "18 h_min / c_L" in words


def copper_bar(physics):
    """Amendment 2: the copper bar of driven_bar with other physics (the moving parts given another way)."""
    tree = driven_bar("0 m/s")
    run_ = tree["physics"]["run"]
    run_.pop("prescribed_velocity")
    run_.pop("supports")
    run_.update(physics)
    return tree


def displacement_ramp(mm, over):
    return {"waveform": "table", "time": {"unit": "s", "values": [0, over, 1]},
            "values": {"unit": "mm", "values": [0, mm, mm]}}


#: amendment 2 (the review's finding 3): the same shock given another way, each with the path it is warned at
OTHER_ROUTES = {
    "prescribed_displacement_slope": (
        {"supports": {"z0": "fixed"}, "prescribed_displacement": {"z1": {"z": displacement_ramp(-1.6, 8e-6)}}},
        "physics.run.prescribed_displacement.z1"),
    "initial_velocity_onto_a_roller": (
        {"supports": {"z0": "roller"}, "initial_velocity": {"copper": ["0 m/s", "0 m/s", "-200 m/s"]}},
        "physics.run.supports.z0"),
    "initial_velocity_against_a_held_displacement": (
        {"prescribed_displacement": {"z0": {"z": "0 mm"}}, "initial_velocity": {"copper": ["0 m/s", "0 m/s", "-200 m/s"]}},
        "physics.run.prescribed_displacement.z0"),
    "traction_step": (
        {"supports": {"z0": "fixed"}, "traction": {"z1": ["0 GPa", "0 GPa", "-4 GPa"]}},
        "physics.run.traction.z1"),
    "traction_factor_step": (
        {"supports": {"z0": "fixed"},
         "traction": {"z1": {"value": ["0 GPa", "0 GPa", "-4 GPa"],
                             "factor": {"waveform": "table", "time": {"unit": "s", "values": [0, 1e-6, 2e-6, 1]},
                                        "values": {"values": [0, 0, 1, 1]}}}}},
        "physics.run.traction.z1"),
}
#: and the same routes below their limits: a slow displacement ramp, 0.9 v_HEL onto a roller, 0.5 GPa (sigma_HEL 0.867)
QUIET_ROUTES = {
    "slow_displacement_ramp": {"supports": {"z0": "fixed"},
                               "prescribed_displacement": {"z1": {"z": displacement_ramp(-0.01, 8e-6)}}},
    "slow_impact_onto_a_roller": {"supports": {"z0": "roller"},
                                  "initial_velocity": {"copper": ["0 m/s", "0 m/s", "-19 m/s"]}},
    "traction_below_the_hel": {"supports": {"z0": "fixed"}, "traction": {"z1": ["0 GPa", "0 GPa", "-0.5 GPa"]}},
}


@pytest.mark.parametrize("case", list(OTHER_ROUTES))
def test_xp9_the_same_shock_given_another_way_warns(case):
    physics, path = OTHER_ROUTES[case]
    found, _ = shock(copper_bar(copy.deepcopy(physics)))
    print(f"XP9 {case}: {[w for w, _m in found]}; {found[0][1][:160] if found else ''}")
    assert [w for w, _m in found] == [path]


@pytest.mark.parametrize("case", list(QUIET_ROUTES))
def test_xp9_the_other_routes_below_their_limits_do_not_warn(case):
    assert shock(copper_bar(copy.deepcopy(QUIET_ROUTES[case])))[0] == []


def test_xp9_a_long_sine_s_start_jump_above_v_hel_warns():
    """Review follow-up: a sine with more than _SINE_EXTREMA extrema over the run is judged by its half period
    (2 x amplitude when faster than the window) and, like every drive, by its jump at time[0]. Here the half period
    (25 us) is longer than the window (18 h_min/c_L, 10.4 us), so only the start jump of 30 m/s, above v_HEL, warns;
    at phase 0 it does not."""
    def long_sine(phase):
        tree = driven_bar({"waveform": "sine", "amplitude": "-30 m/s", "frequency": "20000 Hz", "phase": phase})
        tree["study"]["time"]["values"] = [0.0, 30.0]
        return tree
    spec = {"waveform": "sine", "amplitude": -30.0, "frequency": 2e4, "phase": math.pi / 2}
    assert kind._drive_points(spec, 0.0, 30.0) is None                     # the many-extrema branch
    found, _ = shock(long_sine(f"{math.pi / 2!r} rad"))
    assert [w for w, _m in found] == ["physics.run.prescribed_velocity.z1"] and "t = 0 s" in found[0][1]
    assert shock(long_sine("0 rad"))[0] == []


def test_xp9_post_hoc_an_impact_at_09_v_hel_does_not_warn():
    tree = taylor()
    tree["physics"]["impact"]["initial_velocity"]["bar"] = ["0 m/s", "0 m/s", f"{-0.9 * V_HEL['velocity']!r} m/s"]
    assert shock(tree)[0] == []
    tree["physics"]["impact"]["initial_velocity"]["bar"] = ["0 m/s", "0 m/s", f"{-1.1 * V_HEL['velocity']!r} m/s"]
    assert [w for w, _m in shock(tree)[0]] == ["physics.impact.initial_velocity.bar"]


def test_xp9_the_warning_can_be_acknowledged():
    tree = driven_bar("-100 m/s")
    tree["physics"]["run"]["accept"] = {"W-EXPLICIT-PLASTIC-SHOCK": "a step on purpose"}
    doc = Document.from_dict(copy.deepcopy(tree))
    doc.validate()
    doc = doc.copy()
    doc.validate()
    mesh, _route, built_ = t3.build(doc)
    kind.plastic_shock(doc, mesh, built_, kind.plasticity_model(doc, mesh))
    (d,) = [d for d in doc.diagnostics if d.code == "W-EXPLICIT-PLASTIC-SHOCK"]
    assert d.acknowledged == "a step on purpose"


# ----------------------------------------------------------------------------- XP9, the aluminium case (amendment 3)

#: amendment 3's aluminium: E, nu, rho, sigma_y, H (SI)
ALUMINIUM = dict(E=70e9, nu=0.33, rho=2700.0, sy=300e6, H=700e6)
AL_HEL = closed_form_hel(ALUMINIUM["E"], ALUMINIUM["nu"], ALUMINIUM["rho"], ALUMINIUM["sy"])


def aluminium_bar(drive, size="1.5 mm"):
    """Amendment 3: a 3 x 3 x 60 mm aluminium bar on rollers (uniaxial strain), its z0 face driven along +z, to 8 us."""
    return document(layers("bar", 3, 3, 60, [{"name": "aluminium", "thickness": 60, "material": "aluminium"}]),
                    {"aluminium": {"youngs_modulus": "70 GPa", "poisson_ratio": 0.33, "mass_density": "2700 kg/m^3",
                                   "yield_stress": "300 MPa", "isotropic_hardening_modulus": "700 MPa"}},
                    {"model": {"type": "j2_plasticity"},
                     "supports": {s: "roller" for s in ("left", "right", "bottom", "top")},
                     "prescribed_velocity": {"z0": {"z": drive}}}, [0.0, 4e-6, 8e-6], size)


def two_shock_plastic_strain(v, p=ALUMINIUM):
    """The exact Lagrangian two-shock solution of the Hencky law in uniaxial strain, written here: the equivalent
    plastic strain behind the plastic shock of a drive at v."""
    mu = p["E"] / (2 * (1 + p["nu"]))
    k = p["E"] / (3 * (1 - 2 * p["nu"]))
    m, mp = k + 4 * mu / 3, k + 4 * mu * p["H"] / (3 * (3 * mu + p["H"]))
    ey = p["sy"] / (2 * mu)
    nominal = lambda e: (m * e if e <= ey else m * ey + mp * (e - ey)) * math.exp(e)
    strain = lambda e: 1 - math.exp(-e)
    v_y = math.sqrt(nominal(ey) / (p["rho"] * strain(ey))) * strain(ey)
    after = lambda e: v_y + math.sqrt((nominal(e) - nominal(ey)) / (p["rho"] * (strain(e) - strain(ey)))) * (
        strain(e) - strain(ey))
    lo, hi = ey * (1 + 1e-9), 0.5
    for _ in range(200):
        lo, hi = ((lo + hi) / 2, hi) if after((lo + hi) / 2) < v else (lo, (lo + hi) / 2)
    return (2 * mu * (lo + hi) / 2 - p["sy"]) / (3 * mu + p["H"])


def aluminium_window():
    _f, mesh = shock(aluminium_bar("0 m/s"))
    return 1.02 * 18 * kind.smallest_edge(mesh) / AL_HEL["speed"]


ALUMINIUM_CASES = {"XP9-a 400 m/s step": ("400 m/s", True), "XP9-b 150 m/s step": ("150 m/s", True),
                   "XP9-c 400 m/s ramped": (400.0, False), "XP9-c 150 m/s ramped": (150.0, False),
                   "XP9-d 0.9 v_HEL step": (None, False)}


@pytest.mark.parametrize("case", list(ALUMINIUM_CASES))
def test_xp9_aluminium_warns_on_the_steps_only(case):
    drive, warns = ALUMINIUM_CASES[case]
    if drive is None:
        drive = f"{0.9 * AL_HEL['velocity']!r} m/s"                # 31.79 m/s; the bar speed would give 21.82
    elif not isinstance(drive, str):
        drive = ramp(drive, aluminium_window())
    found, _ = shock(aluminium_bar(drive))
    assert [w for w, _m in found] == (["physics.run.prescribed_velocity.z0"] if warns else []), case


@pytest.mark.parametrize("speed", [400.0, 150.0])
def test_xp9_aluminium_ramped_over_the_window_is_within_10_percent(speed):
    """Amendment 3, XP9-c at 1.5 mm (the 0.75 mm runs are the study's): the mean equivalent plastic strain over
    8-16 mm at 8 us within 10 % of the two-shock solution, with no warning."""
    result = solved(aluminium_bar(ramp(speed, aluminium_window())))
    mesh = result.mesh
    x = np.asarray(mesh.nodes)[np.asarray(mesh.tets)]
    centroid = x.mean(axis=1)[:, 2]
    volume = np.abs(np.einsum("ti,ti->t", x[:, 1] - x[:, 0], np.cross(x[:, 2] - x[:, 0], x[:, 3] - x[:, 0]))) / 6
    inside = (centroid >= 8e-3) & (centroid <= 16e-3)
    mean = float(np.asarray(result.solved.equivalent_plastic_strain)[-1][inside] @ volume[inside] / volume[inside].sum())
    reference = two_shock_plastic_strain(speed)
    print(f"XP9-c {speed:g} m/s at 1.5 mm: {mean:.5g} against {reference:.5g}, {mean / reference - 1:+.2%}")
    assert abs(mean / reference - 1) <= 0.10
    assert "W-EXPLICIT-PLASTIC-SHOCK" not in {d.code for d in result.doc.diagnostics}
