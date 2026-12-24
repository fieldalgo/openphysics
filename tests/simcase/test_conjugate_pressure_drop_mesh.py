# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mesh_dependent_mean_pressure`` and ``W-PRESSURE-DROP-MESH``: the mean pressure of an inlet that meets a wall grows by the
same amount with every halving of the mesh (registration of 2026-12-24 with its two amendments, part 2)."""
import copy
import math

import pytest

import simcase
from simcase import Document
from simcase.corner_pressure import corner_factor

RIGHT = 2 * (math.pi / 2) / (math.pi ** 2 / 4 - 1)                              # Taylor's scraper: r p / (mu U) = 2.1409


def channel(dimension=2, speed="2 mm/s", element="0.5 mm", model="stokes", lid=False, driven=False, height=2, length=10):
    """Water between two copper plates of 1 mm (2D), or in a 2 x 2 mm duct on one (3D)."""
    n = dimension
    if n == 2:
        block = {"dimension": "2d", "depth": None, "domain": {"xmin": 0, "xmax": length, "ymin": 0,
                                                              "ymax": height + (1 if lid else 2)},
                 "background": {"material": "copper"},
                 "features": [{"name": "duct", "type": "rect", "x": 0, "y": 1, "w": length, "h": height,
                               "material": "water"}],
                 "selections": {"entry": {"boundary": "duct.left"}, "exit": {"boundary": "duct.right"}}}
        entry, exit_ = "entry", "exit"
    else:
        block = {"dimension": "3d", "domain": {"xmin": 0, "xmax": length, "ymin": 0, "ymax": 2, "zmin": 0, "zmax": 3},
                 "background": {"material": None}, "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [
                     {"name": "plate", "thickness": 1, "material": "copper"},
                     {"name": "duct", "thickness": 2, "material": "water"}]}]}
        entry, exit_ = "stack.duct.domain.x0", "stack.duct.domain.x1"
    still = ["0"] * (n - 1)
    flow = {"model": f"flow.{model}{n}d", "prescribed_velocity": {entry: [speed, *(f"{v} m/s" for v in still)]},
            "traction": {exit_: ["0 Pa"] * n}}
    if lid:
        flow["prescribed_velocity"]["top"] = [speed, "0 m/s"]
    if driven:
        flow["prescribed_velocity"] = {"wall": ["0 m/s", "0 m/s"]}
        block["selections"]["wall"] = {"boundary": "duct.top"}
        block["domain"]["ymax"] = height + 1
        flow["traction"][entry] = ["0.06 Pa", "0 Pa"]
    return {"openphysics": "0.3", "name": "channel between plates", "geometry": {
                "version": 1, "components": {"channel": {"length_unit": "mm", **block}}},
            "materials": {"water": {"dynamic_viscosity": "1e-3 Pa s", "mass_density": "1000 kg/m^3",
                                    "thermal_conductivity": "0.6 W/(m K)", "volumetric_heat_capacity": "4.18e6 J/(m^3 K)"},
                          "copper": {"thermal_conductivity": "400 W/(m K)"}},
            "physics": {"cooling": {"type": f"thermal.conjugate{n}d", "flow": flow,
                                    "prescribed_temperature": {entry: "300 K"}}},
            "mesh": {"element_size": element}}


def solved(tree):
    result = simcase.run(Document.from_dict(copy.deepcopy(tree)), verbose=False)
    return result, result.summary()["mesh_dependent_mean_pressure"], [
        d for d in result.doc.diagnostics if d.code == "W-PRESSURE-DROP-MESH"]


def test_the_factor_is_taylors_at_a_right_angle_and_mirrors():
    assert corner_factor(1, 0, math.pi / 2) == pytest.approx(RIGHT, rel=1e-14) and RIGHT == pytest.approx(2.1409, abs=5e-5)
    assert corner_factor(2, 0, math.pi / 2) == pytest.approx(2 * RIGHT, rel=1e-14)
    # a horizontal inlet velocity against a wall that rises at 30 degrees (the reviewer's independent value)
    assert corner_factor(math.cos(math.pi / 6), -math.sin(math.pi / 6), math.pi / 3) == pytest.approx(8.541, abs=5e-4)


@pytest.mark.parametrize("lid, corners", [(False, 2), (True, 1)])
def test_the_summary_gives_the_change_of_a_halving(lid, corners):
    _result, given, _found = solved(channel(lid=lid))
    assert list(given) == ["entry"]
    assert given["entry"]["slow_flow_change_per_halving"] == {
        "value": pytest.approx(math.log(2) * corners * RIGHT * 1e-3 * 2e-3 / 2e-3, rel=1e-9), "unit": "Pa"}
    assert given["entry"]["cell_reynolds_number"] == 0                                       # Stokes: no inertia


def test_the_edges_of_a_3d_inlet_count_by_their_length():
    _result, given, found = solved(channel(3, element="1 mm", length=6))
    [entry] = given.values()
    assert entry["slow_flow_change_per_halving"]["value"] == pytest.approx(
        math.log(2) * RIGHT * 1e-3 * 2e-3 * 8e-3 / 4e-6, rel=1e-9)                           # four edges of 2 mm on 2 x 2 mm
    assert [d.path for d in found] == ["physics.cooling.flow.prescribed_velocity"]


def test_a_flow_driven_by_tractions_has_none():
    _result, given, found = solved(channel(driven=True))
    assert given == {} and not found


def test_inertia_is_in_the_warning_and_the_cell_reynolds_number_in_the_summary():
    _result, given, found = solved(channel(speed="50 mm/s", model="navier_stokes", element="0.25 mm"))
    assert 8 < given["entry"]["cell_reynolds_number"] < 16                                   # U h / nu, h about 0.25 mm
    assert len(found) == 1 and "lower estimate" in found[0].message and "each further one again" in found[0].message
