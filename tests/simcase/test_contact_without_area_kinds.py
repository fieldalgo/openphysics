# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-CONTACT-WITHOUT-AREA`` in the kinds that solve heat with something else, in plane heat and in ``flow.mhd2d``.

Two squares of a good conductor meet at a point, or two blocks along an edge, in a poorer material. The heat that goes over the point
is counted here from the temperatures alone: what the elements of one square bring to the balance of that node."""

import copy
import re

import numpy as np
import pytest

import simcase
from simcase import _mhd_contact, heat_contact

CODE = "W-CONTACT-WITHOUT-AREA"


def sheet(kind, entry, ratio=100.0, h=0.5, wide=0.0, axisymmetric=False, times=None):
    """A copper square at the lower left and one at the upper right of 8 x 8 mm, in a material that conducts ``ratio`` times less;
    ``wide`` mm makes the second one reach over the first."""
    component = {"dimension": "axisymmetric" if axisymmetric else "2d", "length_unit": "mm",
                 "domain": {"xmin": 0, "xmax": 8, "ymin": 0, "ymax": 8}, "background": {"material": "poor"},
                 "features": [{"name": "a", "type": "rect", "x": 0, "y": 0, "w": 4, "h": 4, "material": "copper"},
                              {"name": "b", "type": "rect", "x": 4 - wide, "y": 4, "w": 4 + wide, "h": 4, "material": "copper"}]}
    if not axisymmetric:
        component["depth"] = "1 m"
    elastic = {"youngs_modulus": "1e11 Pa", "poisson_ratio": 0.3, "linear_expansion_coefficient": "1e-5 1/K"}
    more = (elastic if kind == "mechanics.thermoelastic2d" else {"electrical_conductivity": "1e5 S/m"} if kind.startswith("joule")
            else {"volumetric_heat_capacity": "3e6 J/(m^3 K)"} if times else {})
    tree = {"openphysics": "0.3", "name": "Squares", "mesh": {"element_size": f"{h} mm"},
            "geometry": {"version": 1, "components": {"c": component}},
            "materials": {"copper": {"thermal_conductivity": "400 W/(m K)", **more},
                          "poor": {"thermal_conductivity": f"{400 / ratio} W/(m K)", **more}},
            "physics": {"p": {"type": kind, **copy.deepcopy(entry)}}}
    if times:
        tree["study"] = {"type": "transient", "time": {"unit": "s", "values": times}}
    return tree


SOURCE = {"heat_source_density": {"a": "1e7 W/m^3"}, "prescribed_temperature": {"right": "300 K"}}
CURRENT = {"prescribed_electric_potential": {"left": "0 V", "right": "50 mV"}, "prescribed_temperature": {"right": "300 K"}}


def plane(kind, **more):
    if kind == "thermal.transient2d":
        return sheet(kind, {**SOURCE, "initial_temperature": "300 K"}, times=[0, 0.1, 1, 10], **more)
    if kind == "mechanics.thermoelastic2d":
        return sheet(kind, {**SOURCE, "plane": "stress", "stress_free_temperature": "300 K",
                            "prescribed_displacement": {"left": {"x": "0 mm", "y": "0 mm"}}}, **more)
    if kind == "joule.temperature2d":
        return sheet(kind, {**CURRENT, "initial_temperature": "300 K", "iteration": {
            "temperature_tolerance": "1e-6 K", "relative_tolerance": 1e-9, "iteration_limit": 50}}, **more)
    return sheet(kind, CURRENT if kind.startswith("joule") else SOURCE, **more)


PLANE = ["thermal.steady2d", "thermal.transient2d", "mechanics.thermoelastic2d", "joule.steady2d", "joule.temperature2d"]


def blocks(kind, order=1, meet=True):
    """A hot block and a cold one that meet along an edge (or share a face): only the hot one has a source."""
    sides = ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")
    parts = [("hot", "copper", (0, 4, 0, 4, 0, 2)), ("cold", "aluminium", (4 if meet else 3, 8, 0, 4, 2, 4))]
    tree = {"openphysics": "0.3", "name": "Blocks", "mesh": {"element_size": "1 mm"},
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "mm", "domain": dict(zip(sides, (0, 8, 0, 4, 0, 4))), "background": {"material": None},
                "features": [{"name": n, "type": "box", "material": m, **dict(zip(sides, at))} for n, m, at in parts]}}},
            "materials": {"copper": {"thermal_conductivity": "400 W/(m K)"}, "aluminium": {"thermal_conductivity": "200 W/(m K)"}},
            "physics": {"p": {"type": kind, "prescribed_temperature": {"cold.x1": "300 K"}, "convection": {
                "hot.x0": {"heat_transfer_coefficient": "1000 W/(m^2 K)", "ambient_temperature": "300 K"}}}}}
    entry, materials = tree["physics"]["p"], tree["materials"]
    if kind.startswith("joule"):                            # the cold block carries no current: only the heat meets the edge
        materials["copper"]["electrical_conductivity"], materials["aluminium"]["electrical_conductivity"] = "1e5 S/m", "1e-3 S/m"
        entry["prescribed_electric_potential"] = {"hot.y0": "60 mV", "hot.y1": "0 V"}
    else:
        entry.update(heat_source_density={"hot": "1e7 W/m^3"}, stress_free_temperature="300 K",
                     supports={"hot.x0": "fixed", "cold.x1": "fixed"})
        for material in materials.values():
            material.update(youngs_modulus="1e11 Pa", poisson_ratio=0.3, linear_expansion_coefficient="2e-5 1/K")
        if order == 2:
            entry["element_order"] = 2
    if kind == "joule.transient3d":
        entry.update(initial_temperature="300 K", iteration={
            "temperature_tolerance": "1e-6 K", "relative_tolerance": 1e-9, "iteration_limit": 50})
        tree["study"] = {"type": "transient", "time": {"unit": "s", "values": [0, 1, 2]}}
        for material in materials.values():
            material["volumetric_heat_capacity"] = "3e6 J/(m^3 K)"
    return tree


def duct(meet=True, conducts=400.0):
    """A cold block on the floor of a water duct and a heated one above it, which meet along an edge (or share a face)."""
    sides = ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")
    metal = {"thermal_conductivity": f"{conducts} W/(m K)"}
    return {"openphysics": "0.3", "name": "Duct", "mesh": {"element_size": "0.5 mm"}, "study": {"type": "single"},
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "mm", "domain": dict(zip(sides, (0, 8, 0, 1, 0, 2))), "background": {"material": "water"},
                "features": [{"name": "low", "type": "box", "material": "metal", **dict(zip(sides, (2, 4, 0, 1, 0, 1)))},
                             {"name": "chip", "type": "box", "material": "metal",
                              **dict(zip(sides, (4 if meet else 3, 5.5, 0, 1, 1, 1.5)))}],
                "selections": {"inlet": {"boundary": "domain.x0"}, "outlet": {"boundary": "domain.x1"},
                               "walls": {"boundary": {"any": ["domain.y0", "domain.y1", "domain.z0", "domain.z1"]}}}}}},
            "materials": {"metal": metal, "water": {"dynamic_viscosity": "1e-3 Pa s", "mass_density": "1000 kg/m^3",
                                                    "thermal_conductivity": "0.6 W/(m K)", "volumetric_heat_capacity": "4.18e6 J/(m^3 K)"}},
            "physics": {"p": {"type": "thermal.conjugate3d", "flow": {
                "model": "flow.navier_stokes3d", "traction": {"outlet": ["0 Pa"] * 3},
                "prescribed_velocity": {"walls": ["0 m/s"] * 3, "inlet": ["10 mm/s", "0 m/s", "0 m/s"]}},
                "prescribed_temperature": {"inlet": "300 K"}, "heat_source_density": {"chip": "1e7 W/m^3"}}}}


def liquids(ratio=100.0, wide=0.0, h=0.5):
    """Two squares of a liquid metal in a poorer one, a voltage across them and a field normal to the plane, in very slow flow."""
    tree = sheet("flow.mhd2d", {}, h=h, wide=wide)
    for name, sigma in (("copper", 1e6), ("poor", 1e6 / ratio)):
        tree["materials"][name] = {"dynamic_viscosity": "1e-3 Pa s", "electrical_conductivity": f"{sigma} S/m"}
    tree["physics"]["p"].update(
        inertia=False, magnetic_flux_density=["0 T", "0 T", "1e-6 T"], prescribed_velocity={s: ["0 m/s", "0 m/s"] for s in ("left", "right", "bottom", "top")},
        prescribed_electric_potential={"left": "0 V", "right": "3e-6 V"})
    return tree


KINDS = {**{kind: lambda kind=kind, **more: plane(kind, **more) for kind in PLANE},
         "joule.steady3d": lambda **more: blocks("joule.steady3d", **more), "joule.transient3d": lambda **more: blocks("joule.transient3d", **more),
         "mechanics.thermoelastic3d": lambda **more: blocks("mechanics.thermoelastic3d", **more),
         "mechanics.thermoelastic3d of order 2": lambda **more: blocks("mechanics.thermoelastic3d", order=2, **more),
         "thermal.conjugate3d": duct, "flow.mhd2d": liquids}


def solve(tree):
    result = simcase.run(simcase.Document.from_dict(tree), verbose=False)
    return result, [d for d in result.doc.diagnostics if d.code == CODE]


def arrays(result, folder):
    """The bytes of every array that a result saves."""
    result.save(folder)
    out = {}
    for path in sorted(folder.rglob("*.npz")):
        with np.load(path, allow_pickle=True) as held:
            out.update({(path.name, name): held[name].tobytes() for name in held.files if name != "metadata_json"})
    return out


@pytest.mark.parametrize("kind", KINDS)
def test_it_is_told_once_and_moves_no_number(kind, monkeypatch, tmp_path):
    tree = KINDS[kind]()
    result, found = solve(tree)
    assert [d.path for d in found] == ["physics.p"]
    assert not any(d.code == "W-HEAT-RESOLUTION" for d in result.doc.diagnostics)      # smaller elements do not mend it
    for name in ("steady", "history"):
        monkeypatch.setattr(heat_contact.Watch, name, lambda *_a, **_k: False)
    for module, name in ((heat_contact, "flat"), (heat_contact, "among_solids"), (_mhd_contact, "flag")):
        monkeypatch.setattr(module, name, lambda *_a, **_k: False)
    plain, silent = solve(KINDS[kind]())
    assert silent == []
    before, after = arrays(plain, tmp_path / "plain"), arrays(result, tmp_path / "told")
    assert before and before == after


@pytest.mark.parametrize("kind", KINDS)
def test_what_shares_a_side_or_a_face_is_not_told(kind):
    more = {"meet": False} if kind in ("joule.steady3d", "joule.transient3d", "thermal.conjugate3d") or "3d" in kind else {"wide": 1.0}
    assert solve(KINDS[kind](**more))[1] == []


@pytest.mark.parametrize("kind", ["joule.steady3d", "joule.transient3d"])
def test_the_contact_is_opened_with_the_heat_of_the_current(kind):
    _result, (found,) = solve(KINDS[kind]())
    opened, run = (float(v) for v in re.search(r"highest temperature (\S+) K and not (\S+) K", found.message).groups())
    assert opened > run + 1.0                                            # without that heat the block would be at 300 K


def test_accept_acknowledges_it():
    for kind in ("thermal.steady2d", "joule.steady3d", "flow.mhd2d"):
        tree = KINDS[kind]()
        tree["physics"]["p"]["accept"] = {CODE: "checked"}
        _result, (found,) = solve(tree)
        assert found.acknowledged == "checked"


@pytest.mark.parametrize("axisymmetric", [False, True])
@pytest.mark.parametrize("ratio", [10.0, 100.0])
def test_the_share_is_what_the_elements_of_one_square_bring_to_the_point(ratio, axisymmetric):
    result, found = solve(sheet("thermal.steady2d", SOURCE, ratio=ratio, axisymmetric=axisymmetric))
    if ratio < 20:                                                       # the material between joins them
        return None if found == [] else pytest.fail(str(found))
    mesh, temperature = result.mesh, np.asarray(result.temperature)
    at = int(np.argmin(np.linalg.norm(np.asarray(mesh.nodes) - [0.004, 0.004], axis=1)))
    over = taken = 0.0
    for cell, region in zip(np.asarray(mesh.triangles).tolist(), np.asarray(mesh.regions)):
        if mesh.region_names[region] != "a":
            continue
        x = np.asarray(mesh.nodes)[cell]
        slopes = np.linalg.inv(np.column_stack([np.ones(3), x]))[1:]     # of the three linear functions
        area = 0.5 * abs(np.linalg.det(np.column_stack([np.ones(3), x])))
        around = 2 * np.pi * x[:, 0].mean() if axisymmetric else 1.0
        taken += 1e7 * area * around
        if at in cell:
            k = cell.index(at)
            over -= 400.0 * area * around * (slopes.T @ slopes)[k] @ temperature[cell]
            over += 1e7 * area * (2 * np.pi * (x[:, 0].sum() + x[k, 0]) / 12 if axisymmetric else 1 / 3)
    told = float(re.search(r"about (\S+) % of the heat", found[0].message).group(1))
    assert told == pytest.approx(100 * over / taken, rel=0.05) and told > 1


def test_solids_that_conduct_little_more_than_the_fluid():
    assert len(solve(duct(conducts=6.0))[1]) == 1                        # 10 times the water: a solid beside them would join them
    assert solve(duct(conducts=2.0))[1] == []


def test_a_wall_that_ends_at_the_rim_of_an_inlet():
    tree = duct(meet=False)
    component = tree["geometry"]["components"]["c"]
    component["background"] = {"material": "metal"}                      # a floor of 0.5 mm all along, beside the inlet and not on it
    component["features"] = [{"name": "water", "type": "box", "material": "water", **component["domain"], "zmin": 0.5}]
    component["selections"] = {"inlet": {"boundary": "water.x0"}, "outlet": {"boundary": "water.x1"}}
    entry = tree["physics"]["p"]
    del entry["flow"]["prescribed_velocity"]["walls"]
    entry["heat_source_density"] = {"background": "1e7 W/m^3"}
    assert solve(tree)[1] == []


@pytest.mark.parametrize("ratio, is_told", [(3.0, False), (20.0, True), (100.0, True)])
def test_the_current_of_two_liquids_lies_between_the_two_it_names(ratio, is_told):
    """The conductance of a checkerboard is the geometric mean of the two: an exact answer."""
    result, found = solve(liquids(ratio))
    exact = 1e6 / np.sqrt(ratio) * 3e-6
    assert bool(found) == is_told
    if is_told:
        low, high = (float(v) for v in re.search(r"it is (\S+) A/m here and (\S+) A/m", found[0].message).groups())
        assert low * high > 0 and abs(low) < 0.95 * exact < 1.05 * exact < abs(high)


def test_a_current_that_no_electrode_drives_is_not_asked(monkeypatch):
    tree = liquids()
    del tree["physics"]["p"]["prescribed_electric_potential"]
    monkeypatch.setattr(_mhd_contact, "_linear", lambda *_a: pytest.fail("solved"))
    assert solve(tree)[1] == []
