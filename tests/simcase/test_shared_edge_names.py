# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Two names of a document on the same boundary edges: ``ends`` (right and top) and ``top``.

Every pair of boundary keys of the 2D kinds was solved this way against the same conditions written without an overlap
(survey of 2026-12-23, criteria registered before it): a document is refused, or equals the one without an overlap,
whatever the order of its names. The pairs that did not are here:

- ``electrochemistry.tertiary2d``: a species flux on an edge of prescribed concentration was dropped, and of two
  concentrations on one edge (or of a bulk and a concentration) one was; the species of an electrode's reaction were
  too where another name holds the concentration (survey of 2026-12-24, each pair against the same pair under one name);
- ``thermal.steady2d``: an edge under ``radiation`` by one name and ``enclosure_radiation`` by another radiated twice;
- ``em.electrostatics2d`` and ``3d``: of two potentials on one edge or face the first written won without a word.
"""
import copy
import json
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, DocumentError, run

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def square(entry, material):
    """A 1 mm square with a round hole (its border is ``outer``)."""
    return {"openphysics": json.loads((EXAMPLES / "thermal_slab.json").read_text(encoding="utf-8"))["openphysics"],
            "name": "shared-edges", "materials": {"m": material}, "physics": {"p": entry}, "study": {"type": "single"},
            "mesh": {"element_size": "0.2 mm"}, "results": {"save_fields": True, "plots": False},
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "2d", "length_unit": "mm", "depth": None, "background": {"material": "m"},
                "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1},
                "features": [{"name": "hole", "type": "circle", "cx": 0.4, "cy": 0.4, "r": 0.2, "material": None}],
                "selections": {"ends": {"boundary": {"any": ["right", "top"]}}, "roof": {"boundary": "top"}}}}}}


def solve(data):
    return run(Document.from_dict(copy.deepcopy(data)), verbose=False)


def refusal(data):
    with pytest.raises(DocumentError) as caught:
        solve(data)
    assert caught.value.code == "E-CONTRACT"
    return caught.value.path, str(caught.value)


def fields(result, folder):
    result.save(folder)
    with np.load(folder / "fields.npz") as saved:
        return {k: saved[k] for k in saved.files if saved[k].dtype.kind == "f"}


def layer(**conditions):
    return square({"type": "electrochemistry.tertiary2d", "temperature": "298.15 K", "transport": "supporting-electrolyte",
                   "species": {"M": {"charge_number": 2, "diffusion_coefficient": "1e-9 m^2/s"}},
                   "bulk": {"outer": BULK}, **conditions}, {"electrical_conductivity": "1 S/m"})


BULK = {"concentration": {"M": "100 mol/m^3"}, "electric_potential": "0 V"}
HELD = {"concentration": {"M": "100 mol/m^3"}}
FLUX = {"M": "1e-3 mol/(m^2 s)"}


def m(value):
    return {"M": f"{value} mol/m^3"}


@pytest.mark.parametrize("held, loaded", [("ends", "top"), ("top", "ends"), ("top", "roof")])
def test_a_species_flux_on_an_edge_of_prescribed_concentration_is_refused(held, loaded):
    path, words = refusal(layer(prescribed_concentration={held: m(100)}, inward_species_flux={loaded: FLUX}))
    assert path == "physics.p"
    assert f"inward_species_flux of 'M' tag {loaded!r} and prescribed_concentration tag {held!r} share" in words
    assert "would have no effect there" in words


@pytest.mark.parametrize("conditions", [
    {"prescribed_concentration": {"ends": m(100), "top": m(50)}},
    {"prescribed_concentration": {"top": m(50), "ends": m(100)}},
    {"prescribed_concentration": {"top": m(50)}, "bulk": {"outer": BULK, "ends": HELD}},
    {"prescribed_concentration": {"ends": m(50)}, "bulk": {"outer": BULK, "top": HELD}}])
def test_two_concentrations_of_a_species_on_one_edge_are_refused(conditions):
    path, words = refusal(layer(**conditions))
    assert path == "physics.p" and "give them different concentrations of 'M'" in words


def test_one_concentration_under_two_names_and_a_corner_still_solve(tmp_path):
    twice = fields(solve(layer(prescribed_concentration={"ends": m(50), "top": m(50)})), tmp_path / "twice")
    once = fields(solve(layer(prescribed_concentration={"ends": m(50)})), tmp_path / "once")
    assert twice.keys() == once.keys() and "concentration" in once
    for key in once:
        assert np.array_equal(twice[key], once[key]), key
    solve(layer(prescribed_concentration={"right": m(100), "top": m(50)}))            # they meet in one node only


REACTION = {"exchange_current_density": "10 A/m^2", "electrode_potential": "-0.05 V", "kinetics": "butler-volmer", "electrons": 2,
            "stoichiometry": {"M": 1}, "cathodic_orders": {"M": 1}, "reference_concentration": m(100)}


@pytest.mark.parametrize("electrode, held", [("ends", "top"), ("top", "ends"), ("top", "roof")])
@pytest.mark.parametrize("key", ["bulk", "prescribed_concentration"])
def test_an_electrode_on_an_edge_of_held_concentration_is_refused(key, electrode, held):
    """The metal the reaction uses was dropped there; under one name the pair was refused before."""
    held_by = {"bulk": {"outer": BULK, held: HELD}} if key == "bulk" else {key: {held: m(50)}}
    path, words = refusal(layer(electrodes={electrode: REACTION}, **held_by))
    assert path == f"physics.p.{key}.{held}" and f"with {electrode!r}, which is named in electrodes" in words
    assert "A boundary takes one condition" in words


def test_an_electrode_beside_a_held_species_its_reaction_does_not_use_solves():
    """The electrode uses M alone and ``roof`` holds N: both act, as the engine solves them under one tag."""
    from galerkin.electrochemistry import solve_tertiary_current_distribution
    data = layer(electrodes={"top": REACTION}, prescribed_concentration={"roof": {"N": "5 mol/m^3"}})
    entry = data["physics"]["p"]
    entry["species"]["N"] = {"charge_number": 0, "diffusion_coefficient": "2e-9 m^2/s"}
    entry["bulk"] = {"outer": {**BULK, "concentration": {**BULK["concentration"], "N": "1 mol/m^3"}}}
    both = solve(data)
    arguments = {**both.solver_arguments, "prescribed_concentration": {"top": {"N": 5.0}}}
    one = solve_tertiary_current_distribution(both.mesh, **arguments)
    top = np.unique(both.mesh.boundary_edges["top"])
    assert np.array_equal(both.concentration["N"][top], np.full(len(top), 5.0)) and both.concentration["M"][top].min() < 99.9
    assert np.abs(both.electric_potential - one.electric_potential).max() <= 1e-12
    for name in ("M", "N"):
        assert np.abs(both.concentration[name] - one.concentration[name]).max() <= 1e-10
    entry["prescribed_concentration"]["roof"]["M"] = "50 mol/m^3"
    assert "the concentration of 'M' is held there" in refusal(data)[1]


def test_an_electrode_on_a_bulk_with_a_potential_is_refused_by_the_engine():
    """There the whole reaction is dropped, not its species alone, and the engine's refusal says so."""
    path, words = refusal(layer(electrodes={"top": REACTION}, bulk={"outer": BULK, "ends": BULK}))
    assert path == "physics.p" and "electrodes tag 'top' and bulk with an electric_potential tag 'ends' share" in words


def test_an_electrode_that_meets_a_held_concentration_in_a_corner_solves():
    solve(layer(electrodes={"right": REACTION}, prescribed_concentration={"top": m(50)}))


@pytest.mark.parametrize("a, b", [
    ({"electrodes": REACTION}, {"inward_species_flux": FLUX}), ({"electrodes": REACTION}, {"inward_current_density": "5 A/m^2"}),
    ({"inward_current_density": "5 A/m^2"}, {"inward_species_flux": FLUX}),
    ({"inward_current_density": "5 A/m^2"}, {"prescribed_concentration": m(50)}),
    ({"inward_current_density": "5 A/m^2"}, {"bulk": {"concentration": m(50)}}),
    ({"prescribed_electric_potential": "0.01 V"}, {"bulk": {"concentration": m(50)}}),
    ({"prescribed_electric_potential": "0.01 V"}, {"prescribed_concentration": m(50)}),
    ({"prescribed_electric_potential": "0.01 V"}, {"inward_species_flux": FLUX})])
def test_the_other_pairs_of_a_tertiary_edge_both_act(a, b):
    """As the engine solves them under one tag, and not as either of them alone."""
    from galerkin.electrochemistry import solve_tertiary_current_distribution

    def given(*pairs):
        conditions = {"bulk": {"outer": BULK}}
        for name, table in pairs:
            for key, value in table.items():
                conditions[key] = {**conditions.get(key, {}), name: value}
        return solve(layer(**conditions))
    both = given(("top", a), ("roof", b))
    arguments = {key: ({"top" if tag == "roof" else tag: v for tag, v in value.items()}
                       if key in ("bulk", "prescribed_concentration", "inward_species_flux") else value)
                 for key, value in both.solver_arguments.items()}
    one = solve_tertiary_current_distribution(both.mesh, **arguments)

    def far(other):
        return max(np.abs(both.concentration["M"] - other.concentration["M"]).max() / 100, np.abs(both.electric_potential - other.electric_potential).max())
    assert far(one) <= 1e-12
    assert min(far(given(("top", a))), far(given(("roof", b)))) > 1e-9


def hot(**conditions):
    return square({"type": "thermal.steady2d", "prescribed_temperature": {"outer": "400 K"}, **conditions},
                  {"thermal_conductivity": "10 W/(m K)"})


GREY = {"emissivity": 0.8, "ambient_temperature": "300 K"}


@pytest.mark.parametrize("open_, enclosed", [("ends", "top"), ("top", "ends"), ("top", "roof")])
def test_two_radiation_models_on_one_edge_are_refused(open_, enclosed):
    path, words = refusal(hot(radiation={open_: GREY}, enclosure_radiation={enclosed: GREY}))
    assert path == f"physics.p.enclosure_radiation.{enclosed}"
    assert f"{enclosed!r} shares mesh edges with {open_!r}" in words and "takes one radiation model" in words


@pytest.mark.parametrize("key", ["radiation", "enclosure_radiation"])
def test_a_radiation_entry_given_twice_or_on_a_fixed_edge_is_refused_with_its_path(key):
    assert refusal(hot(**{key: {"ends": GREY, "top": GREY}}))[0] == f"physics.p.{key}"
    data = hot(**{key: {"top": GREY}})
    data["physics"]["p"]["prescribed_temperature"]["ends"] = "350 K"
    assert refusal(data)[0] == f"physics.p.{key}.top"


@pytest.mark.parametrize("a, b", [("radiation", "convection"), ("convection", "radiation"),
                                  ("enclosure_radiation", "inward_heat_flux"), ("convection", "inward_heat_flux")])
def test_conditions_that_add_equal_the_document_without_an_overlap(a, b, tmp_path):
    value = {"radiation": GREY, "enclosure_radiation": GREY, "inward_heat_flux": "1000 W/m^2",
             "convection": {"heat_transfer_coefficient": "100 W/(m^2 K)", "ambient_temperature": "300 K"}}
    shared = fields(solve(hot(**{a: {"ends": value[a]}, b: {"top": value[b]}})), tmp_path / "shared")
    apart = fields(solve(hot(**{a: {"right": value[a], "top": value[a]}, b: {"top": value[b]}})), tmp_path / "apart")
    alone = fields(solve(hot(**{a: {"ends": value[a]}})), tmp_path / "alone")
    for key in apart:
        assert np.abs(shared[key] - apart[key]).max(initial=0) <= 1e-9 * np.abs(apart[key]).max(initial=0), key
    assert np.abs(shared["temperature"] - alone["temperature"]).max() > 1e-6          # the second condition acts


@pytest.mark.parametrize("potentials", [{"ends": "1 V", "top": "2 V"}, {"top": "2 V", "ends": "1 V"}])
def test_two_potentials_on_one_edge_are_refused_in_either_order(potentials):
    second = list(potentials)[1]
    path, words = refusal(square({"type": "em.electrostatics2d", "prescribed_electric_potential": {"outer": "0 V", **potentials}},
                                 {"relative_permittivity": 2}))
    assert path == f"physics.p.prescribed_electric_potential.{second}" and "give them different values" in words


@pytest.mark.parametrize("potentials", [{"ends": "1 V", "upper": "2 V"}, {"upper": "2 V", "ends": "1 V"}])
def test_two_potentials_on_one_face_are_refused_in_either_order(potentials):
    meshloom = pytest.importorskip("meshloom")
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")
    data = square({"type": "em.electrostatics3d", "prescribed_electric_potential": {"floor": "0 V", **potentials}},
                  {"relative_permittivity": 2})
    data["geometry"]["components"]["c"] = {
        "dimension": "3d", "length_unit": "mm", "background": {"material": "m"}, "features": [],
        "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 1},
        "selections": {"ends": {"boundary": {"any": ["domain.x1", "domain.z1"]}}, "upper": {"boundary": "domain.z1"},
                       "floor": {"boundary": "domain.z0"}}}
    data["mesh"]["element_size"] = "0.5 mm"
    second = list(potentials)[1]
    path, words = refusal(data)
    assert path == f"physics.p.prescribed_electric_potential.{second}" and "give them different potentials" in words
