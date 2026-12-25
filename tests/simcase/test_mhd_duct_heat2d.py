# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``thermal.mhd_duct2d``: heat in liquid-metal ducts through documents. The names K1 to K17 are the registered checks
(docs/packages/simcase/mhd_duct_heat2d.md#validation); those against reference solutions ran by hand, with one of each
kept here."""
import copy
import functools
import json

import numpy as np
import pytest

from simcase import mhd_duct_heat2d as kind
from simcase.diagnostics import DocumentError
from simcase.examples import EXAMPLES
from simcase.schema import Document

P = "physics.heat"
NAMES = ("mhd_duct_heat_side_wall", "mhd_duct_heat_entry", "mhd_duct_heat_upward")
G = "axial_gravitational_acceleration"


def plates(**change):
    """A strip between two plates 100 mm apart at Ha 20, top heated; ``None`` takes a key out."""
    physics = {"type": kind.KIND_TYPE, "magnetic_flux_density": ["0 T", "4.899 mT"], "volumetric_flow_rate":
               "5e-5 m^3/s", "velocity_symmetry": ["left", "right"], "floating_electrodes": [["left"], ["right"]],
               "inward_heat_flux": {"top": "1e4 W/m^2"}, "flow_heat": False, **change}
    liquid = {"dynamic_viscosity": "4.5e-4 Pa s", "electrical_conductivity": "3e6 S/m", "thermal_conductivity":
              "50 W/(m K)", "volumetric_heat_capacity": "2.1e6 J/(m^3 K)", "source": "document values"}
    if change.get(G):
        liquid.update(mass_density="500 kg/m^3", isobaric_expansion_coefficient="2e-4 1/K")
    controls = [{"select": side, "near": "1.2 mm", "far": "5 mm", "refinement_distance": "13 mm"}
                for side in ("bottom", "top")]
    return {"openphysics": "0.3", "name": "plates", "geometry": {"version": 1, "components": {"duct": {
                "dimension": "2d", "length_unit": "mm", "depth": "1 m",
                "domain": {"xmin": 0, "xmax": 10, "ymin": -50, "ymax": 50}, "background": {"material": "liquid"}}}},
            "materials": {"liquid": liquid}, "physics": {"heat": {k: v for k, v in physics.items() if v is not None}},
            "mesh": {"element_size": "5 mm", "controls": controls}, "study": {"type": "single"},
            "results": {"save_fields": True, "plots": False}}


def entry(*places, **change):
    return plates(**{"inlet_temperature": "600 K", "positions": {"unit": "m", "values": list(places)}, **change})


def run(tree):
    return kind.run(Document.from_dict(tree), verbose=False)


def codes(result):
    return {d.code: d for d in result.doc.diagnostics if d.code.startswith("W-")}


@functools.lru_cache
def example(name):
    return run(EXAMPLES[name])


# ----------------------------------------------------------------------------- the engine behind it

def test_k1_the_examples_equal_calls_written_by_hand():
    from galerkin.duct_buoyancy import solve_buoyant_mhd_duct
    from galerkin.duct_heat import solve_duct_heat, solve_duct_heat_entry
    from galerkin.mhd_duct import solve_mhd_duct
    metal = dict(dynamic_viscosity=4.5e-4, electrical_conductivity=3e6)
    thermal = dict(thermal_conductivity=50.0, volumetric_heat_capacity=2.1e6)
    side, along, up = (example(name) for name in NAMES)
    flow = solve_mhd_duct(side.mesh, **metal, magnetic_flux_density=(0.0, 0.024495), volumetric_flow_rate=5e-4,
                          wall_sheet_conductance={"bottom": 7500.0, "top": 7500.0})
    heat = solve_duct_heat(flow, **thermal, inward_heat_flux={"right": 1e4})
    assert np.array_equal(heat.temperature_rise, side.heat.temperature_rise) and side.state == kind.DEVELOPED
    flow = solve_mhd_duct(along.mesh, **metal, magnetic_flux_density=(0.0, 0.004899), volumetric_flow_rate=1.25e-4,
                          velocity_symmetry=("bottom",))
    heat = solve_duct_heat_entry(flow, positions=along.heat.positions, inlet_temperature=573.15, **thermal,
                                 inward_heat_flux={"top": 1e4}, joule_heating=False, viscous_heating=False)
    assert np.array_equal(heat.temperature, along.heat.temperature) and along.state == kind.ENTRY
    assert np.isin([0.2, 0.5, 1, 2, 5, 10], along.heat.positions).all() and len(along.arrays()["temperature"]) == 6
    both = solve_buoyant_mhd_duct(up.mesh, **metal, magnetic_flux_density=(0.0, 0.004899), volumetric_flow_rate=5e-4,
                                  mass_density=500.0, isobaric_expansion_coefficient=2e-4, **thermal,
                                  axial_gravitational_acceleration=-9.81,
                                  inward_heat_flux=dict.fromkeys(("left", "right", "bottom", "top"), 1e4))
    assert np.array_equal(both.flow.axial_velocity, up.solved.axial_velocity) and up.state == kind.BUOYANT
    assert np.array_equal(both.heat.temperature_rise, up.heat.temperature_rise)


def test_k2_k3_plates_against_the_modes_of_the_section():
    both = {"top": "1e4 W/m^2", "bottom": "1e4 W/m^2"}
    assert run(plates(inward_heat_flux=both)).heat.nusselt_number == pytest.approx(10.984470, rel=5e-3)
    scale = 2.1e6*0.05*0.2**2/50                                                                       # D Pe in m
    result = run(entry(1e-3*scale, 1e-2*scale, 1e-1*scale, inward_heat_flux=both))
    assert result.summary()["nusselt_number"] == pytest.approx([24.515208, 12.250313, 10.984470], rel=1e-2)
    assert list(codes(result)) == [] and result.heat.developed_length/scale == pytest.approx(0.01437, rel=0.4)
    at = np.searchsorted(result.heat.positions, result.heat.developed_length)
    assert result.heat.positions[at-1]/scale < 0.0143666 <= result.heat.positions[at]/scale


def test_k6_k7_heating_at_the_critical_one_is_refused_and_near_it_named():
    """Plates at Ha 20: the critical L is -1100.4, and -4483 of an even half."""
    def down(share):
        flux = share*1100.4*50*4.5e-4*0.05/(500*9.81*2e-4*0.05**3)
        return plates(**{G: "9.81 m/s^2", "inward_heat_flux": {s: f"{flux!r} W/m^2" for s in ("top", "bottom")}})
    calm, near = run(down(0.45)), run(down(0.9))
    assert codes(calm) == {} and calm.summary()["whole_critical_heating_share"] == pytest.approx(0.45, rel=2e-3)
    assert "up to about 10" in codes(near)["W-MHD-NEAR-CRITICAL"].message
    half = down(1.5)
    half["geometry"]["components"]["duct"]["domain"]["ymin"] = 0
    half["mesh"]["controls"].pop(0)
    half["physics"]["heat"].update(velocity_symmetry=["left", "right", "bottom"], volumetric_flow_rate="2.5e-5 m^3/s")
    del half["physics"]["heat"]["inward_heat_flux"]["bottom"]
    beyond = copy.deepcopy(half)                    # past the half's own limit too: it once admitted 4 times too much
    flux = beyond["physics"]["heat"]["inward_heat_flux"]
    flux["top"] = f"{4*float(flux['top'].split()[0])!r} W/m^2"
    for tree, times in ((down(1.02), 1.02), (half, 1.5), (beyond, 6.0), (down(3e4), 3e4)):
        with pytest.raises(DocumentError) as refused:
            run(tree)
        assert (refused.value.code, refused.value.path) == ("E-MHD-CRITICAL-HEATING", f"{P}.{G}")
        less = float(str(refused.value).split("Give less than ")[1].split()[0])
        assert less*times == pytest.approx(1, rel=3e-3)
        flux = tree["physics"]["heat"]["inward_heat_flux"]
        flux.update({side: f"{0.999*less*float(value.split()[0])!r} W/m^2" for side, value in flux.items()})
        assert 0.99 < run(tree).summary()["whole_critical_heating_share"] < 1


def test_k8_the_sign_of_gravity():
    """z = x cross y: heated upward flow is rate > 0 with g < 0, or both reversed; heating then helps the flow."""
    def wall(rate, g, flux):
        heat = run(plates(**{G: f"{g} m/s^2", "volumetric_flow_rate": f"{rate} m^3/s",
                             "inward_heat_flux": {s: f"{flux} W/m^2" for s in ("top", "bottom")}}))
        return abs(heat.heat.wall_temperature_rise["top"]), heat.summary()["critical_heating_share"]
    forced = abs(run(plates(inward_heat_flux={s: "400 W/m^2" for s in ("top", "bottom")})
                     ).heat.wall_temperature_rise["top"])
    for rate, g, flux, helps in ((5e-5, -9.81, 400, True), (5e-5, 9.81, 400, False), (5e-5, -9.81, -400, False)):
        (one, share), (other, same) = wall(rate, g, flux), wall(-rate, -g, flux)
        assert other == pytest.approx(one, rel=1e-9) and same == pytest.approx(share, abs=1e-12)
        assert (share == 0 and one < forced) if helps else (share > 0 and one > forced)


# ----------------------------------------------------------------------------- warnings

def test_k9_the_outlet_says_whether_it_is_developed():
    scale = 2.1e6*0.05*0.2**2/50
    held = dict(inward_heat_flux=None, prescribed_temperature={"top": "700 K", "bottom": "700 K"})
    for tree, warned in ((entry(1.0, 0.03*scale), True), (entry(1.0, 0.09*scale), False),          # 0.0585 is developed
                         (entry(0.1, 0.004*scale, **held), True), (entry(1.0, 0.05*scale, **held), False),
                         (entry(1.0, 3*scale, **held), False)):
        assert ("W-MHD-NOT-DEVELOPED" in codes(run(tree))) == warned, tree["physics"]["heat"]["positions"]
    two = entry(0.1, 0.00244*scale, inward_heat_flux=None, prescribed_temperature={"top": "700 K", "bottom": "610 K"})
    assert "changes its sign" in codes(run(two))["W-MHD-NOT-DEVELOPED"].message
    two["physics"]["heat"].update(positions={"unit": "m", "values": [0.05, 0.08]},                # no heat there yet
                                  prescribed_temperature={"top": "700 K", "bottom": "600 K"})
    said = [d.message for d in run(two).doc.diagnostics if d.code == "W-MHD-NOT-DEVELOPED"]
    assert ["'top' has a Nusselt number that" in said[0], "'bottom' has no Nusselt number" in said[1]] == [True, True]


def test_the_heat_of_a_group_is_that_of_all_its_walls():
    heat = run(plates(inward_heat_flux=None, axially_uniform_heat=[{"boundaries": ["bottom", "top"],
                                                                   "heat_rate_per_depth": "20 W/m"}])).heat
    assert heat.axial_temperature_gradient == pytest.approx(20/(2.1e6*5e-5), rel=1e-9)
    assert heat.wall_temperature_rise["top"] == pytest.approx(heat.wall_temperature_rise["bottom"], rel=1e-9)


def test_k10_each_warning_has_its_document():
    pe = 2.1e6*0.05*0.2/50                                                                               # 420
    near, far = (run(entry(k*0.2/pe, 10.0)) for k in (4.0, 6.0))
    assert "closer to the inlet" in codes(near)["W-MHD-AXIAL-CONDUCTION"].message
    assert "W-MHD-AXIAL-CONDUCTION" not in codes(far)
    slow = codes(run(entry(1.0, 10.0, volumetric_flow_rate="5e-6 m^3/s")))
    assert "below 50" in slow["W-MHD-AXIAL-CONDUCTION"].message
    coarse = entry(1e-4, 10.0)
    coarse["mesh"].pop("controls")
    found = codes(run(coarse))
    assert "is good from about" in found["W-MHD-ENTRY-MESH"].message
    assert "Nusselt number" in found["W-MHD-HARTMANN-LAYER"].message
    good = float(found["W-MHD-ENTRY-MESH"].message.split("good from about ")[1].split()[0])
    coarse["physics"]["heat"]["positions"]["values"][0] = 1.05*good
    assert "W-MHD-ENTRY-MESH" not in codes(run(coarse))
    one = entry(1e-3, 10.0, magnetic_flux_density=["0 T", "0 T"], inward_heat_flux={"bottom": "1e4 W/m^2",
                                                                                   "top": "1e4 W/m^2"})
    one["mesh"]["controls"] = [{**one["mesh"]["controls"][0], "near": "0.3 mm", "refinement_distance": "20 mm"}]
    assert "the wall 'top'" in codes(run(one))["W-MHD-ENTRY-MESH"].message                 # not hidden by a fine one
    up = {G: "-9.81 m/s^2"}
    own = codes(run(plates(**up, inward_heat_flux={"top": "1e-2 W/m^2"})))
    assert own["W-MHD-OWN-HEAT"].path == f"{P}.flow_heat"
    tree = plates(**up)
    assert "W-NON-BOUSSINESQ" not in codes(run(tree))
    tree["physics"]["heat"][G] = "-1e-6 m/s^2"                                       # no buoyancy to speak of
    largest = float(abs(run(tree).heat.temperature_rise).max())
    for change, warned in ((0.09, False), (0.11, True)):
        tree["materials"]["liquid"]["isobaric_expansion_coefficient"] = f"{change/largest!r} 1/K"
        assert ("W-NON-BOUSSINESQ" in codes(run(tree))) == warned
    for name in NAMES:
        assert codes(example(name)) == {}, name


# ----------------------------------------------------------------------------- refusals

def _wall(tree, **material):
    tree["geometry"]["components"]["duct"]["features"] = [
        {"name": "plate", "type": "rect", "x": 0, "y": 45, "w": 10, "h": 5, "material": "steel"}]
    tree["materials"]["steel"] = {"electrical_conductivity": "1e6 S/m", "thermal_conductivity": "20 W/(m K)",
                                  "source": "document values", **material}
    tree["physics"]["heat"]["solid_regions"] = ["plate"]
    return tree


def _without(tree, key):
    del tree["materials"]["liquid"][key]
    return tree


UP = {G: "-9.81 m/s^2"}
REFUSED = {
    "positions without inlet": (lambda: entry(1.0, inlet_temperature=None), "E-KEY-MISSING", f"{P}.inlet_temperature"),
    "inlet without positions": (lambda: plates(inlet_temperature="600 K"), "E-KEY-MISSING", f"{P}.positions"),
    "positions fall": (lambda: entry(2.0, 1.0), "E-DOMAIN", f"{P}.positions"),
    "position below 0": (lambda: entry(-1.0, 1.0), "E-DOMAIN", f"{P}.positions"),
    "position 0 only": (lambda: entry(0.0), "E-DOMAIN", f"{P}.positions"),
    "inlet with gravity": (lambda: entry(1.0, **UP), "E-CONTRACT", f"{P}.inlet_temperature"),
    "own heat with gravity": (lambda: plates(**UP, flow_heat=True), "E-CONTRACT", f"{P}.flow_heat"),
    "gradient with gravity": (lambda: plates(**UP, volumetric_flow_rate=None, pressure_gradient="1 Pa/m"), "E-CONTRACT",
                              f"{P}.pressure_gradient"),
    "no flow with gravity": (lambda: plates(**UP, volumetric_flow_rate="0 m^3/s"), "E-DOMAIN",
                             f"{P}.volumetric_flow_rate"),
    "gradient and rate": (lambda: plates(pressure_gradient="1 Pa/m"), "E-CONTRACT", f"{P}.volumetric_flow_rate"),
    "given wall temperature, developed": (lambda: plates(prescribed_temperature={"bottom": "700 K"}), "E-CONTRACT",
                                          f"{P}.prescribed_temperature"),
    "two conditions": (lambda: entry(1.0, prescribed_temperature={"top": "700 K"}), "E-CONTRACT",
                       f"{P}.prescribed_temperature.top"),
    "flux in a group too": (lambda: plates(axially_uniform_heat=[{"boundaries": ["bottom", "top"],
                                                                  "heat_rate_per_depth": "1 W/m"}]), "E-CONTRACT",
                            f"{P}.axially_uniform_heat[0].boundaries[1]"),
    "empty group": (lambda: plates(axially_uniform_heat=[{"boundaries": [], "heat_rate_per_depth": "1 W/m"}]),
                    "E-CONTRACT", f"{P}.axially_uniform_heat[0].boundaries"),
    "heat through a symmetry side": (lambda: plates(inward_heat_flux={"left": "1 W/m^2"}), "E-CONTRACT",
                                     f"{P}.inward_heat_flux.left"),
    "unknown boundary": (lambda: plates(inward_heat_flux={"lid": "1 W/m^2"}), "E-SELECTION-UNKNOWN",
                         f"{P}.inward_heat_flux.lid"),
    "unknown source region": (lambda: plates(heat_source_density={"lid": "1 W/m^3"}), "E-SELECTION-UNKNOWN",
                              f"{P}.heat_source_density.lid"),
    "nothing heats": (lambda: plates(inward_heat_flux=None), "E-KEY-MISSING", f"{P}.inward_heat_flux"),
    "flow_heat missing": (lambda: plates(flow_heat=None), "E-KEY-MISSING", f"{P}.flow_heat"),
    "conductivity missing": (lambda: _without(plates(), "thermal_conductivity"), "E-PROPERTY-MISSING",
                             "materials.liquid.thermal_conductivity"),
    "capacity missing": (lambda: _without(plates(), "volumetric_heat_capacity"), "E-PROPERTY-MISSING",
                         "materials.liquid.volumetric_heat_capacity"),
    "density missing": (lambda: _without(plates(**UP), "mass_density"), "E-PROPERTY-MISSING",
                        "materials.liquid.mass_density"),
    "expansion missing": (lambda: _without(plates(**UP), "isobaric_expansion_coefficient"), "E-PROPERTY-MISSING",
                          "materials.liquid.isobaric_expansion_coefficient"),
    "capacity of a wall": (lambda: _wall(plates(), volumetric_heat_capacity="4e6 J/(m^3 K)"), "E-CONTRACT",
                           "materials.steel.volumetric_heat_capacity"),
    "wall conductivity missing": (lambda: _wall(plates(), thermal_conductivity=None), "E-PROPERTY-MISSING",
                                  "materials.steel.thermal_conductivity"),
    "viscosity of a wall": (lambda: _wall(plates(), dynamic_viscosity="1e-3 Pa s"), "E-CONTRACT",
                            "materials.steel.dynamic_viscosity"),
    "a study in time": (lambda: {**plates(), "study": {"type": "transient"}}, "E-CONTRACT", "study.type"),
    "plots": (lambda: {**plates(), "results": {"save_fields": True, "plots": True}}, "E-CONTRACT", "results.plots"),
}


@pytest.mark.parametrize("name", REFUSED)
def test_k11_refusals_by_code_and_path(name):
    make, code, path = REFUSED[name]
    tree = make()
    if name == "wall conductivity missing":
        del tree["materials"]["steel"]["thermal_conductivity"]
    with pytest.raises(DocumentError) as refused:
        Document.from_dict(tree).validate()
    found = [(d.code, d.path) for d in getattr(refused.value, "diagnostics", None) or [] if d.code.startswith("E-")]
    assert (code, path) in found or (refused.value.code, refused.value.path) == (code, path), found


def test_an_expansion_without_gravity_is_refused_and_not_ignored():
    tree = plates()
    tree["materials"]["liquid"]["isobaric_expansion_coefficient"] = "2e-4 1/K"
    with pytest.raises(DocumentError, match="would change nothing"):
        Document.from_dict(tree).validate()


# ----------------------------------------------------------------------------- inputs, walls and files

def test_k12_other_units_give_the_same_numbers():
    one = entry(0.5, 20.0, prescribed_temperature={"bottom": "700 K"})
    other = entry(500.0, 20000.0, prescribed_temperature={"bottom": "426.85 degC"}, inlet_temperature="326.85 degC",
                  inward_heat_flux={"top": "1 W/cm^2"}, magnetic_flux_density=["0 T", "4.899e-3 T"])
    other["physics"]["heat"]["positions"]["unit"] = "mm"
    other["materials"]["liquid"].update(electrical_conductivity="3 MS/m", volumetric_heat_capacity="2.1 J/(cm^3 K)")
    duct = other["geometry"]["components"]["duct"]
    duct.update(length_unit="m", domain={k: v/1000 for k, v in duct["domain"].items()})
    a, b = run(one), run(other)
    assert b.asked == pytest.approx(a.asked, rel=1e-14)
    assert b.arrays()["temperature"]-600 == pytest.approx(a.arrays()["temperature"]-600, rel=1e-9, abs=1e-9)


def test_k13_every_input_changes_the_result():
    def number(tree):
        heat = run(tree).heat
        return float(heat.temperature[-1].sum() if hasattr(heat, "positions") else abs(heat.temperature_rise).sum())
    base = entry(1.0, 3.0, prescribed_temperature={"bottom": "650 K"}, heat_source_density="1e4 W/m^3")
    plain = number(base)
    for key, value in (("inlet_temperature", "610 K"), ("inward_heat_flux", {"top": "2e4 W/m^2"}), ("flow_heat", True),
                       ("prescribed_temperature", {"bottom": "660 K"}), ("volumetric_flow_rate", "6e-5 m^3/s"),
                       ("heat_source_density", {"background": "2e4 W/m^3"}), ("magnetic_flux_density", ["0 T", "2 mT"]),
                       ("positions", {"unit": "m", "values": [1.0, 4.0]})):
        tree = copy.deepcopy(base)
        tree["physics"]["heat"][key] = value
        assert number(tree) != plain, key
    base = plates(**UP, inward_heat_flux=None, axially_uniform_heat=[{"boundaries": ["bottom", "top"],
                                                                     "heat_rate_per_depth": "20 W/m"}])
    plain = number(base)
    for where, key, value in (("materials", "mass_density", "600 kg/m^3"),
                              ("materials", "dynamic_viscosity", "5e-4 Pa s"),
                              ("materials", "isobaric_expansion_coefficient", "3e-4 1/K"),
                              ("materials", "volumetric_heat_capacity", "2.2e6 J/(m^3 K)"),
                              ("materials", "thermal_conductivity", "51 W/(m K)"),
                              ("materials", "electrical_conductivity", "2e6 S/m"), ("physics", G, "-5 m/s^2"),
                              ("physics", "axially_uniform_heat", [{"boundaries": ["bottom", "top"],
                                                                    "heat_rate_per_depth": "21 W/m"}])):
        tree = copy.deepcopy(base)
        tree[where]["liquid" if where == "materials" else "heat"][key] = value
        assert number(tree) != plain, key


def test_a_solid_wall_conducts_and_the_layer_is_that_of_its_inner_side():
    tree = _wall(entry(1e-4, 10.0))
    result = run(tree)
    summary = result.summary()
    assert summary["regions"]["plate"]["solid"] and "interface with plate" in summary["wall_temperature"]
    outer, inner = (np.array(summary["wall_temperature"][name]["values"]) for name in ("top", "interface with plate"))
    assert (outer-inner)[-1] == pytest.approx(1e4*0.005/20, rel=1e-3)                        # q t/k through the wall
    cells, thick = kind.heated_layer_cells(result.solved, ["top"], {"background": 50.0, "plate": 20.0},
                                           {"background": 2.1e6}, 1.0)
    assert 2e-4 < thick < 5e-2 and cells > 1


def test_the_cells_across_the_heated_layer_are_those_at_the_wall():
    """1.2 mm edges at the wall and 5 mm inside: about 1 mm high. The layer in a slug flow of 50 mm/s would be thinner."""
    result = run(entry(1.0, 10.0))
    cells, thick = kind.heated_layer_cells(result.solved, ["top"], {"background": 50.0}, {"background": 2.1e6}, 1.0)
    assert 0.7e-3 < thick/cells < 1.3e-3
    assert thick > (50*1.0/(2.1e6*result.solved.axial_velocity.max()))**0.5


def test_k14_saved_and_repeated(tmp_path):
    result = example("mhd_duct_heat_entry")
    result.save(tmp_path/"one")
    again = kind.run(Document.from_dict(json.loads((tmp_path/"one/model.json").read_text())), verbose=False)
    a, b = result.summary(), again.summary()
    for one in (a, b):
        one.pop("timing", None)
    assert {k for k in a if a[k] != b.get(k)} <= {"provenance", "document_sha256"}
    with np.load(tmp_path/"one/fields.npz") as saved:
        assert saved["temperature"].shape == (6, len(result.mesh.nodes)+len(result.solved.edges))
        assert str(saved["result_format"]) == kind.RESULT_FORMAT
    assert "developed from" in (tmp_path/"one/log.txt").read_text()
    assert a["thermal_state"] == "entry" and a["marching_places"] > 6 and a["relative_energy_balance"] < 1e-9


def test_the_places_of_the_march():
    places = kind.marching_places([1.0, 10.0], 100.0)
    assert {1.0, 8.0, 10.0} <= set(places) and places[0] == pytest.approx(0.01) and np.all(np.diff(places) > 0)
    assert np.diff(places).max() <= 2.0+1e-12 and np.max(places[1:]/places[:-1]) <= 10**(1/8)+1e-12
    assert len(kind.marching_places([1e3], 1.0)) < 250
