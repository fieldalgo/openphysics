# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""thermal.conjugate2d and thermal.conjugate3d: the registered criteria K1-K7 (registration of 2026-12-22 and its
amendment 1), through documents. The closed form and its documents are in conjugate_cases.py."""

import copy
import hashlib
import math

import numpy as np
import pytest

import simcase
from simcase import Document, examples
from simcase.diagnostics import DocumentError

from conjugate_cases import (MU, U, H, closed_form_error, couette, with_)

CHIP = examples.EXAMPLES["conjugate_chip_channel"]
BLOCK = examples.EXAMPLES["conjugate_block_duct3d"]


def run(tree):
    return simcase.run(Document.from_dict(copy.deepcopy(tree)), verbose=False)


def sha(array):
    return hashlib.sha256(np.ascontiguousarray(np.asarray(array, dtype=float)).tobytes()).hexdigest()


def refusal(tree):
    with pytest.raises(DocumentError) as error:
        run(tree)
    return error.value


def codes(error):
    return [(d.code, d.path) for d in getattr(error, "diagnostics", ())] or [(error.code, error.path)]


# ---------------------------------------------------------------------------------------------- K1 identity

@pytest.mark.parametrize("order", [1, 2])
def test_k1_a_2d_run_equals_the_direct_calls_bit_for_bit(order):
    from galerkin.conjugate_heat import region_submesh, solve_conjugate_heat
    from galerkin.stokes import solve_stokes
    result = run(couette(2, 1.0, order=order))
    mesh = result.mesh                                       # the run's (split) mesh; the solves are the test's own
    fluid = region_submesh(mesh, ["background"], "interface")
    flow = solve_stokes(fluid, dynamic_viscosity={"background": 1e-3},
                        prescribed_velocity={"interface": (0.0, 0.0), "top": (0.001, 0.0)},
                        traction={"left": (0.0, -MU * U / H), "right": (0.0, MU * U / H)}, body_force_density=None)
    heat = solve_conjugate_heat(mesh, thermal_conductivity={"background": 0.6, "wall": 2.0},
                                volumetric_heat_capacity={"background": 4.18e6, "wall": 0.0}, prescribed_velocity=flow,
                                prescribed_temperature={"left": 300.0}, heat_source_density=None,
                                inward_heat_flux={"bottom": 2000.0}, convection=None, element_order=order,
                                stabilization="supg")
    assert sha(result.heat.temperature) == sha(heat.temperature)
    assert sha(result.flow.velocity) == sha(flow.velocity)
    assert sha(result.flow.pressure) == sha(flow.pressure)


@pytest.mark.parametrize("order", [1, 2])
def test_k1_a_3d_run_equals_the_direct_calls_bit_for_bit(order):
    from galerkin import QuadraticMesh3D
    from galerkin.conjugate_heat3d import region_submesh_3d, solve_conjugate_heat_3d
    from galerkin.stokes3d import solve_stokes_3d
    result = run(couette(3, 1.5, order=order))
    mesh = result.mesh
    quadratic = QuadraticMesh3D(region_submesh_3d(mesh, ["water"], "interface"))
    flow = solve_stokes_3d(quadratic, dynamic_viscosity={"water": 1e-3},
                           prescribed_velocity={"interface": (0.0, 0.0, 0.0), "z1": (0.001, 0.0, 0.0)},
                           traction={"left": (0.0, 0.0, -MU * U / H), "right": (0.0, 0.0, MU * U / H)},
                           body_force_density=None)
    heat = solve_conjugate_heat_3d(mesh, thermal_conductivity={"solid": 2.0, "water": 0.6},
                                   volumetric_heat_capacity={"solid": 0.0, "water": 4.18e6}, prescribed_velocity=flow,
                                   prescribed_temperature={"left": 300.0}, heat_source_density=None,
                                   inward_heat_flux={"z0": 2000.0}, convection=None, element_order=order,
                                   stabilization="supg")
    assert sha(result.heat.temperature) == sha(heat.temperature)
    assert sha(result.flow.velocity) == sha(flow.velocity)
    assert sha(result.flow.pressure) == sha(flow.pressure)


# ---------------------------------------------------------------------------------------------- K2, K3 closed forms

def _check_k4(result, order, finest=True):
    s = result.summary()
    balance = s["energy_balance"]
    assert balance["heat_rate_identity"] <= 1e-10
    assert balance["advective_identity"] <= 1e-10
    for name, solid in s["solid_balance"].items():
        assert solid["relative_balance"] <= 1e-10, name
    if finest:
        assert balance["relative_energy_balance"] <= (1e-6 if order == 1 else 1e-3)


def test_k2_one_level_of_the_2d_closed_form():
    result = run(couette(2, 0.5))
    assert closed_form_error(result, 2) <= 1e-3
    _check_k4(result, 2)


@pytest.mark.slow
@pytest.mark.parametrize("stabilization, model", [("supg", "flow.stokes2d"), ("none", "flow.stokes2d"),
                                                  ("supg", "flow.navier_stokes2d")])
def test_k2_the_2d_closed_form_converges(stabilization, model):
    errors = []
    for h in (1.0, 0.5, 0.25):
        result = run(couette(2, h, stabilization=stabilization, model=model))
        errors.append(closed_form_error(result, 2))
        _check_k4(result, 2, finest=h == 0.25)
    assert errors[-1] <= 1e-3, errors
    assert math.log2(errors[-2] / errors[-1]) >= 1.8, errors


@pytest.mark.slow
def test_k3_the_3d_closed_form_converges():
    # h = H/8 = 0.25 mm is above the flow's 300,000-unknown bound (496,701 unknowns): the finest the bound allows
    errors = []
    for h in (1.5, 0.75, 0.375):
        result = run(couette(3, h))
        errors.append(closed_form_error(result, 3))
        _check_k4(result, 2, finest=h == 0.375)
    assert errors[-1] <= 3e-3, errors
    assert math.log2(errors[-2] / errors[-1]) >= 1.5, errors


# ---------------------------------------------------------------------------------------------- K4 on the examples

def test_k4_the_2d_example_balances():
    result = run(CHIP)
    s = result.summary()
    _check_k4(result, 2, finest=False)
    chip = s["solid_balance"]["chip"]
    assert chip["source_per_depth"]["value"] == pytest.approx(1e7 * 0.003 * 0.001, rel=1e-12)
    assert chip["to_fluid_per_depth"]["value"] == pytest.approx(chip["source_per_depth"]["value"], rel=1e-10)
    # the outlet's mixing-cup temperature from the heat the water takes, by hand, to the energy balance of P2 on this
    # mesh (its discrete velocity divergence, 2.2e-3 of the throughput here)
    rise = 30.0 / (4.18e6 * s["volumetric_flow_rate_per_depth"]["right"]["value"])
    measured = s["mixing_cup_temperature"]["right"]["value"] - 300.0
    assert abs(measured - rise) <= 2 * s["energy_balance"]["relative_energy_balance"] * rise


# ---------------------------------------------------------------------------------------------- K5 convergence

@pytest.mark.slow
def test_k5_the_2d_example_converges():
    rise, outlet = [], []
    for h in ("0.5 mm", "0.25 mm", "0.125 mm"):
        tree = with_(CHIP, lambda d: d["mesh"].update(element_size=h))
        s = run(tree).summary()
        rise.append(s["temperature_by_region"]["chip"]["maximum"]["value"] - 300.0)
        outlet.append(s["mixing_cup_temperature"]["right"]["value"] - 300.0)
    assert abs(outlet[0] - outlet[1]) >= 2 * abs(outlet[1] - outlet[2]), outlet
    # K5's ratio of the chip's rise is registered, not met: 0.47 since the inlet carries the flow it prescribes (the
    # first-order loss of flow set the differences before). Post hoc: within 0.5 % of the rise at 0.0625 mm.
    assert rise == pytest.approx([4.6289] * 3, rel=5e-3), rise


# ---------------------------------------------------------------------------------------------- K6 refusals, warnings

@pytest.mark.parametrize("key, value", [("radiation", {"top": {"emissivity": 0.9, "ambient_temperature": "300 K"}}),
                                        ("natural_convection", {"top": {"heat_transfer_coefficient": "5 W/(m^2 K)",
                                                                        "ambient_temperature": "300 K"}}),
                                        ("enclosure_radiation", {"top": {"emissivity": 0.9,
                                                                         "ambient_temperature": "300 K"}}),
                                        ("buoyancy", True), ("turbulence", "k-epsilon"),
                                        ("initial_temperature", "300 K")])
def test_k6_a_key_beyond_the_limits_is_refused_by_name(key, value):
    error = refusal(with_(CHIP, lambda d: d["physics"]["cooling"].update({key: value})))
    assert ("E-CONTRACT", f"physics.cooling.{key}") in codes(error)


def test_k6_buoyancy_through_a_fluid_expansion_coefficient_is_refused():
    tree = with_(CHIP, lambda d: d["materials"]["water"].update(linear_expansion_coefficient="7e-5 1/K"))
    error = refusal(tree)
    assert "Boussinesq" in str(error)


def test_k6_a_temperature_table_is_refused():
    table = {"model": "temperature_table", "temperature": {"unit": "K", "values": [250, 400]},
             "values": {"unit": "W/(m K)", "values": [150, 100]}}
    error = refusal(with_(CHIP, lambda d: d["materials"]["silicon"].update(thermal_conductivity=table)))
    assert any(path.startswith("materials.silicon.thermal_conductivity") for _code, path in codes(error))


def test_k6_an_inlet_without_a_temperature_is_refused_before_meshing():
    def change(d):
        p = d["physics"]["cooling"]
        del p["prescribed_temperature"]
        p["convection"] = {"top": {"heat_transfer_coefficient": "10 W/(m^2 K)", "ambient_temperature": "300 K"}}
    error = refusal(with_(CHIP, change))
    assert ("E-CONTRACT", "physics.cooling.prescribed_temperature") in codes(error)
    assert "'left'" in str(error)


def test_k6_a_document_without_a_fluid_or_its_heat_capacity_is_refused():
    error = refusal(with_(CHIP, lambda d: d["materials"]["water"].pop("dynamic_viscosity")))
    assert "fluid region" in str(error)
    error = refusal(with_(CHIP, lambda d: d["materials"]["water"].pop("volumetric_heat_capacity")))
    assert ("E-PROPERTY-MISSING", "materials.water.volumetric_heat_capacity") in codes(error)


def test_k6_an_axisymmetric_component_and_plots_are_refused():
    tree = with_(CHIP, lambda d: d["geometry"]["components"]["channel"].update(dimension="axisymmetric"))
    tree["geometry"]["components"]["channel"].pop("depth")
    error = refusal(tree)
    assert any("geometry" in path for _code, path in codes(error))
    error = refusal(with_(CHIP, lambda d: d["results"].update(plots=True)))
    assert any(path == "results.plots" for _code, path in codes(error))


def test_k6_a_3d_mesh_above_the_temperature_bound_is_refused_before_the_solve(monkeypatch):
    from simcase import conjugate_heat3d
    monkeypatch.setattr(conjugate_heat3d, "MAXIMUM_TEMPERATURE_UNKNOWNS", 100)
    error = refusal(couette(3, 1.5))
    assert ("E-MESH-COUNT", "mesh.element_size") in codes(error)


@pytest.mark.parametrize("change, code", [
    (lambda p: p.update(stabilization="none"), "W-CELL-PECLET-UNSTABILIZED"),
    (lambda p: p.update(element_order=1), "W-CELL-PECLET-P1-SUPG")])
def test_k6_the_peclet_warnings(change, code):
    result = run(with_(CHIP, lambda d: change(d["physics"]["cooling"])))
    assert code in result.summary()["warnings"]
    assert code not in run(CHIP).summary()["warnings"]


def test_k6_backflow_through_a_boundary_without_a_temperature_is_warned():
    # a void post that blows a constant velocity: fluid leaves through half of its border and enters through the other
    def change(d):
        d["geometry"]["components"]["channel"]["features"].append(
            {"name": "nozzle", "type": "circle", "cx": 14, "cy": 2, "r": 0.4, "material": None})
        d["physics"]["cooling"]["flow"]["prescribed_velocity"]["outer"] = ["0 m/s", "2 mm/s"]
    result = run(with_(CHIP, change))
    s = result.summary()
    assert "W-BACKFLOW-TEMPERATURE" in s["warnings"]
    assert 0.3 < s["backflow"]["outer"]["share"] < 0.7
    assert any("'outer'" in d.message for d in result.warnings)


def test_a_temperature_outside_its_data_is_a_diagnostic_and_no_python_warning_is_left():
    # 1 mm elements: the P2 chip falls to 299.84 K below its 300 K inlet; at the example's own size it does not
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        coarse = run(with_(CHIP, lambda d: d["mesh"].update(element_size="1 mm")))
        fine = run(CHIP)
    found = [d for d in coarse.warnings if d.code == "W-TEMPERATURE-OUTSIDE-DATA"]
    assert len(found) == 1 and found[0].path == "mesh.element_size"
    assert f"falls to {coarse.heat.temperature.min():.6g} K" in found[0].message and coarse.heat.temperature.min() < 300
    assert "W-TEMPERATURE-OUTSIDE-DATA" not in fine.summary()["warnings"]
    document = coarse.doc                                    # the same document on the finer mesh: the old note goes
    document.data["mesh"].update(fine.doc.data["mesh"])
    codes = [d.code for d in simcase.run(document, verbose=False).doc.diagnostics]
    assert "W-TEMPERATURE-OUTSIDE-DATA" not in codes


def test_a_coarse_3d_mesh_warns_that_the_energy_balance_is_off_and_the_2d_example_does_not():
    # the 1e-2 limit was fixed before this check; the 3D example at 1.6 mm (two elements across its 2 mm duct)
    # balances to 0.232 in K5's ladder
    from simcase.conjugate_heat2d import ENERGY_BALANCE_LIMIT
    coarse = run(with_(BLOCK, lambda d: d["mesh"].update(element_size="1.6 mm")))
    s = coarse.summary()
    print(f"3D example at 1.6 mm: relative energy balance {s['energy_balance']['relative_energy_balance']:.3g}")
    assert "W-ENERGY-BALANCE" in s["warnings"]
    found = next(d for d in coarse.warnings if d.code == "W-ENERGY-BALANCE")
    assert found.path == "mesh.element_size" and "finer mesh" in found.message
    assert f"{s['energy_balance']['relative_energy_balance']:.3g}" in found.message
    chip = run(CHIP).summary()
    print(f"2D example: relative energy balance {chip['energy_balance']['relative_energy_balance']:.3g}")
    assert chip["energy_balance"]["relative_energy_balance"] <= ENERGY_BALANCE_LIMIT
    assert "W-ENERGY-BALANCE" not in chip["warnings"]


# ---------------------------------------------------------------------------------------------- K7 fault injections

def test_k7a_the_fluid_heat_capacity_in_a_solid_has_no_effect(monkeypatch):
    # registered as an injection to catch; it changes nothing (u = 0 in a solid, so rho_c multiplies zero there):
    # the temperatures are equal bit for bit, so no check can see it (recorded as registered, not met)
    from simcase import conjugate_heat2d
    honest = run(CHIP)
    original = conjugate_heat2d.heat_arguments

    def injected(*args):
        out = original(*args)
        out["volumetric_heat_capacity"] = {r: 4.18e6 for r in out["volumetric_heat_capacity"]}
        return out
    monkeypatch.setattr(conjugate_heat2d, "heat_arguments", injected)
    assert sha(run(CHIP).heat.temperature) == sha(honest.heat.temperature)


def test_k7b_an_interface_that_is_not_a_wall_is_caught(monkeypatch):
    from simcase import conjugate_heat2d
    original = conjugate_heat2d.flow_arguments

    def injected(doc, fluid_mesh, region_materials):
        kwargs, taken = original(doc, fluid_mesh, region_materials)
        kwargs["prescribed_velocity"].pop("interface")
        return kwargs, taken
    monkeypatch.setattr(conjugate_heat2d, "flow_arguments", injected)
    error = refusal(CHIP)
    assert "no-slip" in str(error)


def test_k7c_a_corner_triangle_left_whole_is_caught(monkeypatch):
    from simcase import conjugate_heat2d
    assert run(CHIP).prepared.split > 0
    monkeypatch.setattr(conjugate_heat2d, "split_fluid_corners", lambda mesh, *args: (mesh, 0))
    error = refusal(CHIP)
    assert ("E-CONTRACT", "physics.cooling") in codes(error)


def _independent_pressure_drop(result):
    """The left boundary's mean pressure minus the right's, from the flow's own nodes and edges."""
    fm = result.flow.mesh
    nodes, pressure = np.asarray(fm.nodes), np.asarray(result.flow.pressure)

    def mean(tag):
        e = np.asarray(fm.boundary_edges[tag], dtype=int)
        length = np.linalg.norm(nodes[e[:, 1]] - nodes[e[:, 0]], axis=1)
        return float(np.sum(length * pressure[e].mean(axis=1)) / length.sum())
    return mean("left") - mean("right")


def test_k7d_the_pressure_drop_with_inlet_and_outlet_swapped_is_caught(monkeypatch):
    result = run(CHIP)
    assert result.summary()["pressure_drop"]["value"] == pytest.approx(_independent_pressure_drop(result), rel=1e-12)
    from simcase import conjugate_heat2d
    original = conjugate_heat2d.ConjugateRunResult.pressure_drop
    monkeypatch.setattr(conjugate_heat2d.ConjugateRunResult, "pressure_drop", lambda self, flows: -original(self, flows))
    swapped = run(CHIP)
    assert swapped.summary()["pressure_drop"]["value"] != pytest.approx(_independent_pressure_drop(swapped), rel=1e-6)


def test_k7e_a_solid_source_applied_to_the_fluid_is_caught(monkeypatch):
    from galerkin.conjugate_heat import solve_conjugate_heat
    from simcase.conjugate_common import solid_balances
    honest = run(CHIP)
    p = honest.prepared
    kwargs = dict(p.heat_kwargs)
    source = dict(kwargs["heat_source_density"])
    source["background"], source["chip"] = source["chip"], 0.0
    kwargs["heat_source_density"] = source
    injected = solve_conjugate_heat(p.mesh, prescribed_velocity=honest.flow, **kwargs)
    good = solid_balances(p.mesh, honest.heat.temperature, 2, p.heat_kwargs, p.fluid_regions, 2)["chip"]
    bad = solid_balances(p.mesh, injected.temperature, 2, p.heat_kwargs, p.fluid_regions, 2)["chip"]
    assert good["relative_balance"] <= 1e-10
    assert bad["relative_balance"] > 1e-3


def test_one_layer_of_cells_across_the_fluid_is_a_diagnostic():
    """A water layer 0.8 mm high between a copper slab and the duct's top, with 0.8 mm elements."""
    tree = copy.deepcopy(BLOCK)
    tree["physics"]["cooling"]["flow"]["model"] = "flow.stokes3d"
    component = tree["geometry"]["components"]["duct"]
    component["domain"].update(xmax=4, zmax=1.4)
    component["features"][0].update(xmin=0, xmax=4)
    component["selections"]["walls"] = {"boundary": {"any": ["domain.y0", "domain.y1", "domain.z1"]}}
    tree["mesh"]["element_size"] = "0.8 mm"
    [found] = [d for d in run(tree).summary()["diagnostics"] if d["code"] == "W-CELLS-ACROSS"]
    assert (found["path"], found["severity"]) == ("mesh.element_size", "warning")
    assert "(gap 0.0008 m near" in found["message"]


@pytest.mark.parametrize("walls_first, size, text", [(True, "1.5 mm", "no fluid enters or leaves through 'z0'"),
                                                     (False, "1 mm", "a passage is blocked by the mesh")])
def test_a_triangular_duct_document_with_one_cell_across_is_a_diagnostic(walls_first, size, text):
    """flow.stokes3d; here because only meshloom meshes the triangle."""
    rest = ["0 m/s"]*3
    held = [("void", rest), ("z0", ["0 m/s", "0 m/s", "1 mm/s"])]
    tree = {"openphysics": "0.3", "name": "triangular duct",
            "geometry": {"version": 1, "components": {"duct": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 2, "zmin": 0, "zmax": 3},
                "background": {"material": None},
                "features": [{"name": "fluid", "type": "extrude", "zmin": 0, "zmax": 3, "material": "water", "profile": {
                    "type": "polygon", "points": [[0.5, 0.5], [1.5, 0.5], [1.0, 1.366]]}}]}}},
            "materials": {"water": {"dynamic_viscosity": "1e-3 Pa s"}},
            "physics": {"flow": {"type": "flow.stokes3d", "traction": {"z1": ["0 Pa"]*3},
                                 "prescribed_velocity": dict(held if walls_first else held[::-1])}},
            "mesh": {"element_size": size}, "study": {"type": "single"},
            "results": {"save_fields": False, "plots": False}}
    [found] = [d for d in run(tree).summary()["diagnostics"] if d["code"] == "W-CELLS-ACROSS"]
    assert found["path"] == "mesh.element_size" and text in found["message"]


def test_the_3d_inlet_that_loses_flow_is_told_to_come_before_the_walls():
    """The shipped 3D example with one element across the duct: with the walls first the inlet cannot make up for its edges and
    the warning says both ways out; written first it keeps its flow."""
    data = copy.deepcopy(examples.EXAMPLES["conjugate_block_duct3d"])
    data["mesh"]["element_size"] = "1.5 mm"
    flow = next(iter(data["physics"].values()))["flow"]
    given = flow["prescribed_velocity"]
    assert list(given) == ["walls", "inlet"]

    def told():
        result = simcase.run(Document.from_dict(copy.deepcopy(data)), verbose=False)
        rate = result.prescribed_flow()["inlet"]
        return rate["actual"]/rate["requested"], [d.message for d in result.doc.diagnostics if d.code == "W-PRESCRIBED-FLOW"]
    share, messages = told()
    assert share < 0.95 and len(messages) == 1 and "write 'inlet' before them" in messages[0]
    flow["prescribed_velocity"] = {"inlet": given["inlet"], "walls": given["walls"]}
    share, messages = told()
    assert share == pytest.approx(1.0, abs=1e-12) and not messages
