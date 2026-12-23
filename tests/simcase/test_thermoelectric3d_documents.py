# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""simcase's thermoelectric.steady3d and thermoelectric.transient3d documents.

Checks registered before the code:
- K1: a document's result is a direct galerkin call's, bit for bit, on simcase's mesh with arguments this test builds
  from the document's JSON with its own unit table;
- K2: the same problem in two sets of units; every unit-bearing slot of both types is written in both;
- K3: closed forms through the document path on irregular meshes. The engine met them before, so they check the path
  (units, names, mesh, keys) and the error on these meshes, not the physics anew;
- K4: the refusals, by code, path and words;
- K7: two processes write identical summaries;
- K9: the node splitting of a contact (tests/simcase/test_split_regions.py has the mesh's own checks).
Run with -s to print the measured values.
"""
import copy
import json
import os
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

from galerkin.temperature_joule_heating import ConductivityModel
from galerkin.thermal import ThermalConductivityModel
from galerkin.thermoelectric3d import SeebeckModel, solve_steady_thermoelectric_3d
from galerkin.transient_thermoelectric3d import solve_transient_thermoelectric_3d
from thermoelectric3d_cases import series
from simcase import Document, run, slots
from simcase.diagnostics import DocumentError

STEADY, TRANSIENT = "thermoelectric.steady3d", "thermoelectric.transient3d"
LEG = {"electrical_conductivity": "1e5 S/m", "thermal_conductivity": "1.5 W/(m K)", "seebeck_coefficient": "2e-4 V/K",
       "volumetric_heat_capacity": "1.2e6 J/(m^3 K)"}
OTHER = {"electrical_conductivity": "5e4 S/m", "thermal_conductivity": "3 W/(m K)", "seebeck_coefficient": "-1.5e-4 V/K",
         "volumetric_heat_capacity": "1.5e6 J/(m^3 K)"}
TAU, AREA = 1.2e6*1.6e-3**2/1.5, 1.6e-7
T_GRID = [200, 250, 300, 350, 400, 500]
TABLES = {
    "electrical_conductivity": {"model": "temperature_table", "temperature": {"unit": "K", "values": T_GRID},
                                "values": {"unit": "S/m", "values": [1.9e5, 1.4e5, 1e5, 8e4, 6.5e4, 5e4]}},
    "thermal_conductivity": {"model": "temperature_table", "temperature": {"unit": "K", "values": T_GRID},
                             "values": {"unit": "W/(m K)", "values": [2.0, 1.7, 1.5, 1.45, 1.5, 1.9]}},
    "seebeck_coefficient": {"model": "temperature_table", "temperature": {"unit": "K", "values": T_GRID},
                            "values": {"unit": "V/K", "values": [1.5e-4, 1.8e-4, 2e-4, 2.15e-4, 2.2e-4, 1.9e-4]}}}


def document(kind=STEADY, size="0.1 mm", physics=None, materials=None, layers=(("leg", 1.6),), time=None, fixed="300 K"):
    entry = {"type": kind, "prescribed_electric_potential": {"z1": "0 V"}, "initial_temperature": "300 K",
             "prescribed_temperature": {"z0": fixed, "z1": "300 K"}, "iteration": {"temperature_tolerance": "1e-7 K"}}
    entry.update(physics or {})
    features = [{"name": "stack", "type": "layers", "z0": 0, "layers": [
        {"name": name, "thickness": t, "material": name} for name, t in layers]}]
    data = {"openphysics": "0.3", "name": "te", "geometry": {"version": 1, "components": {"te": {
        "dimension": "3d", "length_unit": "mm", "background": {"material": None}, "features": features,
        "domain": {"xmin": 0, "xmax": 0.4, "ymin": 0, "ymax": 0.4, "zmin": 0, "zmax": sum(t for _n, t in layers)}}}},
        "materials": copy.deepcopy(materials or {"leg": LEG}), "physics": {"te": entry}, "mesh": {"element_size": size}}
    if kind == TRANSIENT:
        data["study"] = {"type": "transient", "time": {"unit": "s", "values": list(time if time is not None else (0, 1))}}
    return data


def solve(data):
    return run(Document.from_dict(data), verbose=False)


def face_mean(mesh, tag, values):
    faces = np.asarray(mesh.tagged_faces[tag])
    p = mesh.nodes[faces]
    area = np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
    return values[..., faces].mean(axis=-1)@area/area.sum()


# --- K1: the document's result is the engine's ------------------------------------------------------------------

UNIT = {"V": 1, "mV": Fraction(1, 1000), "A": 1, "mA": Fraction(1, 1000), "K": 1, "S/m": 1, "S/cm": 100, "W/(m K)": 1,
        "V/K": 1, "uV/K": Fraction(1, 10**6), "S/m^2": 1, "J/(m^3 K)": 1, "Ohm": 1, "mOhm": Fraction(1, 1000), "W/m^2": 1,
        "W/cm^2": 10**4, "W/(m^2 K)": 1, "W/(cm^2 K)": 10**4, "s": 1, "ms": Fraction(1, 1000)}


def si(text):
    value, unit = text.split(" ", 1)
    return float(Fraction(value) + Fraction("273.15")) if unit == "degC" else float(Fraction(value)*UNIT[unit])


def array(tagged):
    return np.array([si(f"{v!r} {tagged['unit']}") for v in tagged["values"]])


def law(prop, value):
    if isinstance(value, str):
        return si(value)
    t, v = array(value["temperature"]), array(value["values"])
    slope = np.diff(v)/np.diff(t)
    of = {"electrical_conductivity": ConductivityModel, "thermal_conductivity": ThermalConductivityModel,
          "seebeck_coefficient": SeebeckModel}[prop]
    return of(lambda x: np.interp(x, t, v), (t[0], t[-1]),
              lambda x: slope[np.clip(np.searchsorted(t, x, side="right") - 1, 0, len(slope) - 1)])


def direct(data, mesh):
    """The engine's result for a document whose boundary names are the mesh's own tags."""
    (_n, p), = data["physics"].items()
    material = {r: data["materials"][r] for r in mesh.region_names}
    fixed = {int(i): si(v) for tag, v in p["prescribed_temperature"].items() for i in np.unique(mesh.tagged_faces[tag])}
    start = np.full(mesh.num_nodes, si(p["initial_temperature"]))
    kwargs = {prop: {r: law(prop, m[prop]) for r, m in material.items()} for prop in TABLES}
    kwargs.update(prescribed_temperature=dict(sorted(fixed.items())), iteration_limit=50,
                  temperature_tolerance=si(p["iteration"]["temperature_tolerance"]),
                  prescribed_electric_potential={k: si(v) for k, v in p["prescribed_electric_potential"].items()})
    if "inward_current" in p:
        def stepped(s):
            t, v = array(s["times"]), array(s["values"])
            return lambda x: float(v[np.flatnonzero(t <= x)[-1]])
        kwargs["inward_current"] = {k: si(v) if isinstance(v, str) else stepped(v) for k, v in p["inward_current"].items()}
    if "external_resistor" in p:
        kwargs["external_resistor"] = {tuple(p["external_resistor"]["boundaries"]): si(p["external_resistor"]["resistance"])}
    if "inward_heat_flux" in p:
        kwargs["inward_heat_flux"] = {k: si(v) for k, v in p["inward_heat_flux"].items()}
    if "convection" in p:
        kwargs["convection"] = {k: (si(c["heat_transfer_coefficient"]), si(c["ambient_temperature"]))
                                for k, c in p["convection"].items()}
    for q in ("electrical_contact_conductance", "thermal_contact_conductance") if "contact" in p else ():
        kwargs[q] = {tuple(f"contact:{name}:{region}" for region in c["between"]): si(c[q])
                     for name, c in p["contact"].items()}
    if p["type"] == STEADY:
        return solve_steady_thermoelectric_3d(mesh, initial_temperature=start, **kwargs)
    start[list(fixed)] = list(fixed.values())
    return solve_transient_thermoelectric_3d(
        mesh, initial_temperature=start, time=array(data["study"]["time"]),
        volumetric_heat_capacity={r: si(m["volumetric_heat_capacity"]) for r, m in material.items()}, **kwargs)


TWO = (("leg", 0.8), ("other", 0.8))
PAIR = {"leg": LEG, "other": OTHER}
COOLED = {"left": {"heat_transfer_coefficient": "50 W/(m^2 K)", "ambient_temperature": "295 K"}}
CONTACT = {"joint": {"between": ["leg", "other"], "electrical_contact_conductance": "1e8 S/m^2",
                     "thermal_contact_conductance": "5e3 W/(m^2 K)"}}
CASES = {
    "current": document(physics={"inward_current": {"z0": "0.4 A"}}),
    "resistor, tables, two materials": document(
        fixed="400 K", layers=TWO, materials={"leg": {**LEG, **TABLES}, "other": OTHER},
        physics={"external_resistor": {"boundaries": ["z0", "z1"], "resistance": "0.1 Ohm"}}),
    "voltage, convection, heat flux": document(
        physics={"prescribed_electric_potential": {"z0": "0.05 V", "z1": "0 V"}, "convection": COOLED,
                 "inward_heat_flux": {"right": "2000 W/m^2"}}),
    "transient, stepped current": document(
        TRANSIENT, layers=TWO, materials={"leg": {**LEG, **TABLES}, "other": OTHER}, time=(0, 0.1, 0.2, 0.35, 0.5),
        fixed="310 K", physics={"convection": COOLED, "inward_current": {"z0": {
            "times": {"unit": "s", "values": [0, 0.2]}, "values": {"unit": "A", "values": [0.3, 0.8]}}}}),
    "contact": document(layers=TWO, materials=PAIR, fixed="310 K",
                        physics={"inward_current": {"z0": "0.3 A"}, "contact": CONTACT, "convection": COOLED}),
    "transient, contact": document(TRANSIENT, layers=TWO, materials=PAIR, time=(0, 0.1, 0.3), fixed="310 K",
                                   physics={"inward_current": {"z0": "0.3 A"}, "contact": CONTACT}),
}


@pytest.mark.parametrize("name", CASES)
def test_k1_bit_equal_to_a_direct_call(name):
    data = CASES[name]
    ours = solve(data)
    want = direct(data, ours.mesh)
    for key in ("temperature", "electric_potential", "reaction_heat_rate", "outward_convective_heat_rate",
                "outward_prescribed_heat_rate", "contact_heat_rate"):
        assert np.array_equal(getattr(ours.solution, key), getattr(want, key)), key
    balance = ours.balance()
    assert {k: np.asarray(v).tolist() for k, v in balance["inward_current"].items()} == {
        k: np.asarray(v).tolist() for k, v in want.inward_current.items()}
    assert np.array_equal(balance["inward_electric_power"], want.inward_electric_power)
    assert np.max(want.relative_conservation_residual) <= 1e-10
    # the per-boundary rates and the total are the engine's nodal rates, regrouped
    total = sum(balance["outward_heat_rate_by_boundary"].values())
    assert np.allclose(total, balance["outward_heat_rate"], rtol=1e-9, atol=1e-15)
    stored = balance.get("heat_storage_rate", 0.)
    size = np.max(np.abs(balance["outward_heat_rate"])) + np.max(np.abs(balance["inward_electric_power"]))
    assert np.max(np.abs(balance["inward_electric_power"] - balance["outward_heat_rate"] - stored)) <= 1e-9*size


# --- K2: two sets of units --------------------------------------------------------------------------------------

def twins():
    """The same transient and steady problems in SI and in mm, mA, mV, uV/K, degC, S/cm, mOhm, ms, W/cm^2."""
    def linear(sigma, reference, slope, valid):
        return {"model": "linear_resistivity", "reference_conductivity": sigma, "reference_temperature": reference,
                "resistivity_temperature_coefficient": slope, "valid": {"temperature": valid}}

    def table(prop, unit, values, temperature):
        return {**TABLES[prop], "values": {"unit": unit, "values": values}, "temperature": temperature}
    kelvin = {"unit": "K", "values": [223.15, 273.15, 323.15, 423.15]}
    celsius = {"unit": "degC", "values": [-50, 0, 50, 150]}
    both = []
    for si_units in (True, False):
        grid = kelvin if si_units else celsius
        leg = {"electrical_conductivity": table("electrical_conductivity", *(("S/m", [1.5e5, 1.2e5, 9e4, 6e4]) if si_units
                                                                              else ("S/cm", [1500, 1200, 900, 600])), grid),
               "thermal_conductivity": table("thermal_conductivity", *(
                   ("W/(m K)", [1.75, 1.5, 1.45, 1.6]) if si_units else ("W/(cm K)", [0.0175, 0.015, 0.0145, 0.016])), grid),
               "seebeck_coefficient": table("seebeck_coefficient", *(
                   ("V/K", [1.7e-4, 1.9e-4, 2.1e-4, 2.2e-4]) if si_units else ("uV/K", [170, 190, 210, 220])), grid),
               "volumetric_heat_capacity": "1.2e6 J/(m^3 K)" if si_units else "1.2 J/(cm^3 K)"}
        other = {"electrical_conductivity": linear("5e4 S/m", "300.15 K", "0.003 1/K", ["223.15 K", "423.15 K"]) if si_units
                 else linear("500 S/cm", "27 degC", "0.003 1/K", ["-50 degC", "150 degC"]),
                 "thermal_conductivity": "3 W/(m K)" if si_units else "0.03 W/(cm K)",
                 "seebeck_coefficient": "-1.5e-4 V/K" if si_units else "-150 uV/K",
                 "volumetric_heat_capacity": "1.5e6 J/(m^3 K)" if si_units else "1.5 J/(cm^3 K)"}
        base = {"prescribed_electric_potential": {"z1": "0.004 V" if si_units else "4 mV"},
                "initial_temperature": "300.15 K" if si_units else "27 degC",
                "prescribed_temperature": {"z0": "310.15 K" if si_units else "37 degC",
                                           "z1": "300.15 K" if si_units else "27 degC"},
                "contact": {"joint": {
                    "between": ["leg", "other"],
                    "electrical_contact_conductance": "1e8 S/m^2" if si_units else "1e4 S/cm^2",
                    "thermal_contact_conductance": "5e3 W/(m^2 K)" if si_units else "0.5 W/(cm^2 K)"}},
                "inward_heat_flux": {"right": "2000 W/m^2" if si_units else "0.2 W/cm^2"},
                "convection": {"left": {"heat_transfer_coefficient": "50 W/(m^2 K)" if si_units else "0.005 W/(cm^2 K)",
                                        "ambient_temperature": "295.15 K" if si_units else "22 degC"}},
                "iteration": {"temperature_tolerance": "1e-7 K" if si_units else "1e-4 mK"}}
        size, materials = "0.2 mm" if si_units else "200 um", {"leg": leg, "other": other}
        steps = {"times": {"unit": "s", "values": [0, 0.2]} if si_units else {"unit": "ms", "values": [0, 200]},
                 "values": {"unit": "A", "values": [0.3, 0.5]} if si_units else {"unit": "mA", "values": [300, 500]}}
        moving = document(TRANSIENT, size, {**base, "inward_current": {"z0": steps}}, materials, TWO, (0, 0.1, 0.2, 0.5))
        if not si_units:
            moving["study"]["time"] = {"unit": "ms", "values": [0, 100, 200, 500]}
        load = {"boundaries": ["z0", "z1"], "resistance": "0.1 Ohm" if si_units else "100 mOhm"}
        both.append((moving, document(STEADY, size, {**base, "external_resistor": load}, materials, TWO),
                     document(STEADY, size, {**base, "inward_current": {"z0": "0.3 A" if si_units else "300 mA"}},
                              materials, TWO), document(TRANSIENT, size, {**base, "external_resistor": load}, materials, TWO),
                     document(TRANSIENT, size, {**base, "inward_current": {"z0": "0.3 A" if si_units else "300 mA"}},
                              {"leg": {**leg, "electrical_conductivity": "1e5 S/m" if si_units else "1000 S/cm"},
                               "other": other}, TWO)))
    return list(zip(*both))


@pytest.mark.parametrize("which", range(5))
def test_k2_two_sets_of_units_give_one_answer(which):
    one, other = (solve(d) for d in twins()[which])
    assert np.max(np.abs(other.temperature/one.temperature - 1)) <= 1e-12
    assert np.max(np.abs(other.electric_potential - one.electric_potential)) <= 1e-10*np.abs(one.electric_potential).max()
    a, b = one.balance(), other.balance()
    for key in ("inward_current", "outward_heat_rate_by_boundary"):
        for name in a[key]:
            assert np.allclose(a[key][name], b[key][name], rtol=1e-10, atol=1e-10*np.max(np.abs(list(a[key].values()))))


def test_k2_every_unit_bearing_slot_is_written_in_two_units():
    from physmat import units
    from simcase.registry import kinds
    kind = next(k for k in kinds() if k.name == "thermoelectric3d")
    table, seen = slots.table_for(kind), {}

    def walk(data, node, path):
        if isinstance(node, dict) and set(node) == {"unit", "values"}:
            found = [node["unit"]]
        elif isinstance(node, dict):
            for k, v in node.items():
                walk(data, v, [*path, k])
            return
        else:
            found = [v.split(" ", 1)[1] for v in (node if isinstance(node, list) else [node])
                     if isinstance(v, str) and " " in v]
        for e in table.match(path, data):
            seen.setdefault(e["pattern"], set()).update(found)

    for pair in twins():
        for data in pair:
            walk(data, data, [])
    wanted = {e["pattern"] for e in kind.slots if e["kind"] == "quantity" and units.quantity(e["quantity"]).unit != "1"}
    wanted |= {p for p in slots_of_materials(table) if p.count(".") < 4 or ".valid." in p}
    missing = sorted(p for p in wanted if len(seen.get(p, ())) < 2 and "resistivity_temperature_coefficient" not in p)
    assert not missing, missing


def slots_of_materials(table):
    """The unit-bearing slots of the properties these documents read (1/K has one spelling and is left out above)."""
    read = tuple(f"materials.*.{prop}" for prop in (*TABLES, "volumetric_heat_capacity"))
    return {e["pattern"] for _c, e in table.entries if e["pattern"].startswith(read)
            and e["kind"] in ("quantity", "material_property")}


def _at(data, path):
    for k in path:
        data = data[k]
    return data


# --- K3: closed forms through the document path -----------------------------------------------------------------

SIZES = [pytest.param("0.1 mm", id="0.1mm"), pytest.param("0.05 mm", id="0.05mm", marks=pytest.mark.slow)]


@pytest.mark.parametrize("size", SIZES)
def test_k3a_largest_cooling(size):
    r = solve(document(size=size, physics={"inward_current": {"z0": "0.459339 A"}, "prescribed_temperature": {"z1": "300 K"}}))
    mean = face_mean(r.mesh, "z0", r.temperature) - 229.66933
    worst = np.max(np.abs(r.temperature[np.unique(r.mesh.tagged_faces["z0"])] - 229.66933))
    print(f"K3a {size}, {r.mesh.num_nodes} nodes: cold face mean {mean} K, largest nodal error {worst} K")
    assert abs(mean) <= .05 and worst <= .3


@pytest.mark.parametrize("size", SIZES)
@pytest.mark.parametrize("current, kelvin", [("0.3 A", 348.1132075), ("-0.3 A", 275.3731343)])
def test_k3b_peltier_heat_of_a_junction(size, current, kelvin):
    r = solve(document(size=size, layers=TWO, materials=PAIR, physics={"inward_current": {"z0": current}}))
    i, k1, r1 = float(current.split()[0]), 1.5*AREA/8e-4, 8e-4/(1e5*AREA)
    z = r.mesh.nodes[:, 2]
    middle = np.isclose(z, 8e-4, atol=1e-9)
    first = r.mesh.tets[r.mesh.regions == r.mesh.region_names.index("leg")]
    faces = np.array([f for f in first[:, [[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]]].reshape(-1, 3) if middle[f].all()])
    p = r.mesh.nodes[faces]
    area = np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
    mean = r.temperature[faces].mean(axis=1)@area/area.sum() - kelvin
    worst = np.max(np.abs(r.temperature[middle] - kelvin))
    taken = 2e-4*300*i + k1*(300 - kelvin) - i*i*r1/2          # the heat entering at z0
    rate = -r.balance()["outward_heat_rate_by_boundary"]["z0"]/taken - 1
    print(f"K3b {size} {current}: junction mean {mean} K, largest {worst} K, heat rate {rate}")
    assert abs(mean) <= .05 and worst <= .3 and abs(rate) <= 1e-3


K3C = [("0.3 A", "300 K"), ("-0.3 A", "300 K"), ("0 A", "340 K")]


@pytest.mark.parametrize("size", SIZES)
@pytest.mark.parametrize("current, end", K3C)
def test_k3c_contact_between_two_materials(size, current, end):
    data = document(size=size, layers=TWO, materials=PAIR, physics={
        "inward_current": {"z0": current}, "contact": CONTACT, "prescribed_temperature": {"z0": "300 K", "z1": end}})
    r = solve(data)
    i = float(current.split()[0])
    want, q0, q1, volt = series([(8e-4, 1e5, 1.5, 2e-4), (1e8, 5e3), (8e-4, 5e4, 3., -1.5e-4)], 300., si(end), i)
    b, joint = r.balance(), r.contacts()["joint"]
    means = [float(joint["sides"][region]["mean_temperature"]) - value for region, value in zip(PAIR, want[1:3])]
    worst = max(abs(joint["sides"][region][f"{which}_temperature"] - value) for region, value in zip(PAIR, want[1:3])
                for which in ("minimum", "maximum"))
    rates = [-b["outward_heat_rate_by_boundary"]["z0"]/q0 - 1, b["outward_heat_rate_by_boundary"]["z1"]/q1 - 1,
             b["terminal_electric_potential"]["z0"]/volt - 1]
    print(f"K3c {size} {current}: side means {means} K, largest nodal {worst} K, heat rates and voltage {rates}")
    assert max(map(abs, means)) <= .05 and max(map(abs, rates)) <= 1e-3
    assert joint["area"] == pytest.approx(AREA, rel=1e-12)
    assert joint["contact_current"] == pytest.approx(i, rel=1e-9, abs=1e-12)
    assert b["contact_joule_power"] == pytest.approx(i*i/(1e8*AREA), rel=1e-6, abs=1e-15)
    left, right = (float(joint["sides"][region]["contact_heat_rate"]) for region in PAIR)
    assert -left - right == pytest.approx(b["contact_joule_power"], rel=1e-9, abs=1e-14)
    assert r.solution.relative_conservation_residual <= 1e-10


def three_blocks(contact):
    """Blocks a and b side by side on a block c, bonded where ``contact`` names no pair (meshloom route)."""
    data = document(size="0.2 mm", physics={"contact": {
        name: {**CONTACT["joint"], "between": pair} for name, pair in contact.items()}, "inward_current": {},
        "prescribed_electric_potential": {"z0": "0 V", "a.z1": "5 mV"},
        "prescribed_temperature": {"z0": "300 K", "a.z1": "310 K"}}, materials={"a": LEG, "b": OTHER, "c": LEG})
    component = data["geometry"]["components"]["te"]
    component["features"] = [{"name": n, "type": "box", "xmin": x0, "xmax": x1, "ymin": 0, "ymax": .4, "zmin": z0, "zmax": z1,
                              "material": n} for n, x0, x1, z0, z1 in (("a", 0, .4, .4, .8), ("b", .4, .8, .4, .8),
                                                                       ("c", 0, .8, 0, .4))]
    component["domain"].update(xmax=.8, zmax=.8)
    return data


def test_k9_three_regions_on_a_line():
    r = solve(three_blocks({"side": ["a", "b"], "under": ["a", "c"]}))
    b, sides = r.balance(), r.contacts()
    assert r.solution.relative_conservation_residual <= 1e-10
    # everything that enters a at the top leaves it through its two contacts
    total = sides["side"]["contact_current"] + sides["under"]["contact_current"]
    assert total == pytest.approx(b["inward_current"]["a.z1"], rel=1e-9) and total > 0
    # the nodes of the common line belong to both contacts, so their heat is not divided between the two
    assert not any("contact_heat_rate" in side for joint in sides.values() for side in joint["sides"].values())


def test_k9_a_third_region_bonded_to_both_sides_is_refused():
    with pytest.raises(DocumentError, match="c is bonded to both a and b") as caught:
        solve(three_blocks({"side": ["a", "b"]}))
    assert (caught.value.code, caught.value.path) == ("E-CONTRACT", "physics.te.contact.side")


def test_k9_a_very_good_contact_is_a_bond():
    given = {"inward_current": {"z0": "0.3 A"}}
    good = {"joint": {**CONTACT["joint"], "electrical_contact_conductance": "1e12 S/m^2",
                      "thermal_contact_conductance": "1e9 W/(m^2 K)"}}
    bonded = solve(document(layers=TWO, materials=PAIR, physics=given))
    joined = solve(document(layers=TWO, materials=PAIR, physics={**given, "contact": good}))
    assert joined.mesh.num_nodes > bonded.mesh.num_nodes == joined.bonded_mesh.num_nodes
    worst = np.max(np.abs(joined.temperature - bonded.temperature[joined.split.source]))
    print(f"K9: largest difference from the bonded solution {worst} K")
    assert worst <= 1e-3


def test_k3d_generator():
    load = {"external_resistor": {"boundaries": ["z0", "z1"], "resistance": "0.1 Ohm"}}
    r = solve(document(fixed="500 K", physics={**load, "initial_temperature": "400 K"}))
    b = r.balance()
    heat = -b["outward_heat_rate_by_boundary"]["z0"]
    assert abs(b["inward_current"]["z0"]) == pytest.approx(.2, rel=1e-3)
    assert b["resistor_power"] == pytest.approx(4e-3, rel=1e-3) and b["inward_electric_power"] == pytest.approx(-4e-3, rel=1e-3)
    assert b["resistor_power"]/heat == pytest.approx(1/12, rel=1e-3)


def test_k3e_constant_thomson_coefficient_from_a_table():
    tau, grid = 3e-4, np.arange(290., 391., 2.)
    table = {"model": "temperature_table", "temperature": {"unit": "K", "values": grid.tolist()},
             "values": {"unit": "V/K", "values": (2e-4 + tau*np.log(grid/300.)).tolist()}}
    r = solve(document(size="0.05 mm", materials={"leg": {**LEG, "seebeck_coefficient": table}},
                       physics={"inward_current": {"z0": "1 A"}}))
    j, s = 1.6e-3/AREA, r.mesh.nodes[:, 2]/1.6e-3
    a, b = tau*j/1.5, j/(1e5*tau)
    worst = np.max(np.abs(r.temperature - (300. + b*s - b*np.expm1(a*s)/np.expm1(a))))
    print(f"K3e: largest nodal error {worst} K; the table is within {np.max(np.diff(np.log(grid)))**2/8*tau} V/K")
    assert worst <= .3


@pytest.mark.slow
def test_k3f_pulsed_supercooling():
    """From 300 K at the best current for 4 tau (within 0.01 K of the steady state), then 2.5 times it for 0.1 tau."""
    warm = np.r_[0., np.geomspace(.01, 4., 60)]*TAU
    times = np.r_[warm, warm[-1] + np.linspace(0, .1, 401)[1:]*TAU]
    steps = {"times": {"unit": "s", "values": [0, float(warm[-1])]}, "values": {"unit": "A", "values": [.45934, 2.5*.45934]}}
    r = solve(document(TRANSIENT, "0.05 mm", {"inward_current": {"z0": steps}, "prescribed_temperature": {"z1": "300 K"}},
                       time=times.tolist()))
    cold = face_mean(r.mesh, "z0", r.temperature)
    print(f"K3f: before the pulse {cold[60]} K, lowest {cold.min()} K at {(times[cold.argmin()] - warm[-1])/TAU} tau")
    assert abs(cold[60] - 229.6693) <= .1 and abs(cold.min() - 214.212) <= .5
    assert np.max(r.solution.relative_conservation_residual) <= 1e-10


# --- K4: refusals -----------------------------------------------------------------------------------------------

def changed(data, *path, to=None, drop=False):
    data = copy.deepcopy(data)
    node = _at(data, path[:-1])
    if drop:
        del node[path[-1]]
    else:
        node[path[-1]] = to
    return data


TE = ("physics", "te")
BASE = document(physics={"inward_current": {"z0": "0.4 A"}})
MOVING = CASES["transient, stepped current"]
NARROW = {**TABLES["seebeck_coefficient"], "temperature": {"unit": "K", "values": [290, 295, 300, 305, 310, 315]}}
AS_CELSIUS = {**TABLES["seebeck_coefficient"], "temperature": {"unit": "K", "values": [5, 20, 40, 60, 80, 100]}}
REFUSALS = {
    "no potential": (changed(BASE, *TE, "prescribed_electric_potential", drop=True), "E-KEY-MISSING",
                     "physics.te.prescribed_electric_potential", "leave the potential undetermined"),
    "potential and current": (changed(BASE, *TE, "inward_current", to={"z1": "1 A"}), "E-CONTRACT",
                              "physics.te.inward_current.z1", "both a fixed potential and a terminal current"),
    "no temperature reference": (changed(BASE, *TE, "prescribed_temperature", drop=True), "E-KEY-MISSING",
                                 "physics.te.prescribed_temperature", "no steady state"),
    "one resistor end": (changed(BASE, *TE, "external_resistor", to={"boundaries": ["z0", "z0"], "resistance": "1 Ohm"}),
                         "E-VALUE-FORM", "physics.te.external_resistor.boundaries", "two different boundaries"),
    "resistor between fixed potentials": (
        document(physics={"prescribed_electric_potential": {"z0": "1 mV", "z1": "0 V"},
                          "external_resistor": {"boundaries": ["z0", "z1"], "resistance": "1 Ohm"}}),
        "E-CONTRACT", "physics.te.external_resistor.boundaries", "would change nothing"),
    "resistor on a current": (changed(BASE, *TE, "external_resistor", to={"boundaries": ["z0", "z1"], "resistance": "1 Ohm"}),
                              "E-CONTRACT", "physics.te.external_resistor.boundaries[0]", "follows from the solution"),
    "no resistance": (document(physics={"external_resistor": {"boundaries": ["z0", "z1"], "resistance": "0 Ohm"}}),
                      "E-DOMAIN", "physics.te.external_resistor.resistance", "> 0"),
    "unknown face": (changed(BASE, *TE, "inward_current", to={"top_face": "1 A"}), "E-SELECTION-UNKNOWN",
                     "physics.te.inward_current.top_face", "expected one of"),
    "no Seebeck coefficient": (changed(BASE, "materials", "leg", "seebeck_coefficient", drop=True), "E-PROPERTY-MISSING",
                               "materials.leg.seebeck_coefficient", '"0 V/K"'),
    "zero conductivity": (changed(BASE, "materials", "leg", "electrical_conductivity", to="0 S/m"), "E-DOMAIN",
                          "materials.leg.electrical_conductivity", "> 0"),
    "0 K": (changed(BASE, *TE, "initial_temperature", to="0 K"), None, "physics.te.initial_temperature", ""),
    "a temperature without its unit": (changed(BASE, *TE, "initial_temperature", to=25), None,
                                       "physics.te.initial_temperature", ""),
    "start outside a table, Celsius written as K": (
        changed(changed(BASE, "materials", "leg", "seebeck_coefficient", to=NARROW), *TE, "initial_temperature", to="25 K"),
        "E-OUTSIDE-VALID", "physics.te.initial_temperature", '"25 degC"'),
    "a table whose Celsius temperatures say K": (
        changed(BASE, "materials", "leg", "seebeck_coefficient", to=AS_CELSIUS), "E-OUTSIDE-VALID",
        "physics.te.initial_temperature", "were degrees Celsius"),
    "fixed temperature outside a table": (
        changed(changed(BASE, "materials", "leg", "seebeck_coefficient", to=NARROW), *TE, "prescribed_temperature",
                to={"z0": "350 K", "z1": "300 K"}), "E-OUTSIDE-VALID", "physics.te.prescribed_temperature.z0",
        "not extrapolated"),
    "the solution leaves a table": (
        changed(changed(BASE, "materials", "leg", "seebeck_coefficient", to=NARROW), *TE, "inward_current",
                to={"z0": "1 A"}), "E-OUTSIDE-VALID", "materials.leg.seebeck_coefficient", "not extrapolated"),
    "a key of the other conductivity model": (
        changed(BASE, "materials", "leg", "electrical_conductivity",
                to={**TABLES["electrical_conductivity"], "reference_conductivity": "1 S/m"}), "E-KEY-UNKNOWN",
        "materials.leg.electrical_conductivity.reference_conductivity", "a key of linear_resistivity"),
    "no steady state": (
        document(layers=TWO, materials=PAIR, physics={"inward_current": {"z0": "3 A"}}), "E-LOOP-DIVERGED", "physics.te",
        "ower the current"),
    "iteration limit": (changed(BASE, *TE, "iteration", to={"temperature_tolerance": "1e-7 K", "iteration_limit": 1}),
                        "E-LOOP-DIVERGED", "physics.te", "does not prove"),
    "contact of an unknown region": (
        changed(CASES["contact"], *TE, "contact", "joint", "between", to=["leg", "copper"]), "E-SELECTION-UNKNOWN",
        "physics.te.contact.joint.between[1]", "expected one of leg, other"),
    "contact of a region with itself": (
        changed(CASES["contact"], *TE, "contact", "joint", "between", to=["leg", "leg"]), "E-VALUE-FORM",
        "physics.te.contact.joint.between", "two different regions"),
    "two contacts on one interface": (
        changed(CASES["contact"], *TE, "contact", "again", to={**CONTACT["joint"], "between": ["other", "leg"]}),
        "E-CONTRACT", "physics.te.contact.again.between", "joint and again"),
    "contact without conductance": (
        changed(CASES["contact"], *TE, "contact", "joint", "electrical_contact_conductance", to="0 S/m^2"), "E-DOMAIN",
        "physics.te.contact.joint.electrical_contact_conductance", "perfect bond"),
    "contact of regions that do not touch": (
        document(size="0.2 mm", layers=(("leg", 0.4), ("other", 0.4), ("third", 0.4)), materials={**PAIR, "third": LEG},
                 physics={"contact": {"far": {**CONTACT["joint"], "between": ["leg", "third"]}}}), "E-CONTRACT",
        "physics.te.contact.far.between", "share no face"),
    "step off the study times": (
        changed(MOVING, *TE, "inward_current", "z0", "times", to={"unit": "s", "values": [0, 0.15]}), "E-CONTRACT",
        "physics.te.inward_current.z0.times.values[1]", "not a study time"),
    "step after the start": (
        changed(MOVING, *TE, "inward_current", "z0", "times", to={"unit": "s", "values": [0.1, 0.2]}), "E-CONTRACT",
        "physics.te.inward_current.z0.times", "first study time"),
    "steps and values": (
        changed(MOVING, *TE, "inward_current", "z0", "values", to={"unit": "A", "values": [1]}), "E-VALUE-FORM",
        "physics.te.inward_current.z0.values", "one value per time"),
    "steps in a steady document": (changed(BASE, *TE, "inward_current", to=MOVING["physics"]["te"]["inward_current"]),
                                   "E-VALUE-FORM", "physics.te.inward_current.z0", ""),
    "steady study of a transient": (changed(MOVING, "study", to={"type": "single"}), "E-CONTRACT", "study.type", "transient"),
    "history size": (changed(changed(MOVING, "mesh", "element_size", to="0.03 mm"), "study", "time", to={
        "unit": "s", "values": [0, 0.2, *np.linspace(.3, 9, 900).tolist()]}), "E-MESH-ESTIMATE", "study.time", "limit"),
}


@pytest.mark.parametrize("name", REFUSALS)
def test_k4_refusals_by_code_path_and_words(name):
    data, code, path, words = REFUSALS[name]
    with pytest.raises(DocumentError) as caught:
        solve(data)
    found = caught.value.diagnostics or [caught.value]
    first = next((d for d in found if d.path == path), found[0])
    assert first.path == path and words in str(caught.value), str(caught.value)
    if code is not None:
        assert first.code == code, first.code


@pytest.mark.parametrize("name", ["no potential", "potential and current", "no temperature reference", "one resistor end",
                                  "unknown face", "start outside a table, Celsius written as K",
                                  "step off the study times"])
def test_k4_what_can_be_known_early_is_refused_before_meshing(name):
    with pytest.raises(DocumentError):
        Document.from_dict(REFUSALS[name][0]).validate()


@pytest.mark.parametrize("ambient, hinted", [("25 K", True), ("25 degC", False), ("200 K", False)])
def test_a_solution_that_leaves_a_table_names_an_ambient_written_as_kelvin(ambient, hinted):
    data = changed(changed(BASE, "materials", "leg", "seebeck_coefficient", to=NARROW), *TE, "prescribed_temperature",
                   to={"z1": "300 K"})
    data = changed(data, *TE, "convection", to={"z0": {"heat_transfer_coefficient": "1e4 W/(m^2 K)", "ambient_temperature": ambient}})
    data = changed(data, *TE, "inward_current", to={"z0": "1.5 A" if ambient == "25 degC" else "10 mA"})
    with pytest.raises(DocumentError, match="the solution leaves the 290 to 315 K") as caught:
        solve(data)
    said = str(caught.value)
    assert ("physics.te.convection.z0.ambient_temperature: 25 K would be inside the range as 25 degC" in said) == hinted
    assert hinted or "were degrees Celsius" not in said and "would be inside" not in said


def test_k4_an_interval_of_thermal_runaway_is_named():
    steep = {"model": "temperature_table", "temperature": {"unit": "K", "values": [300, 350, 400, 500]},
             "values": {"unit": "S/m", "values": [1e5, 3.7e4, 1.35e4, 1.8e3]}}
    data = document(TRANSIENT, "0.2 mm", {"inward_current": {"z0": "0.8 A"}}, {"leg": {**LEG, "electrical_conductivity": steep}},
                    time=np.linspace(0, 10, 41).tolist())
    with pytest.raises(DocumentError, match=r"On interval \d+ \(.* s\)") as caught:
        solve(data)
    assert caught.value.code == "E-OUTSIDE-VALID" and caught.value.path == "materials.leg.electrical_conductivity"


@pytest.mark.parametrize("prop, kind", [("seebeck_coefficient", "read by thermoelectric"),
                                        ("electrical_conductivity", "temperature table of electrical_conductivity")])
def test_k4_other_physics_refuse_the_new_material_values(prop, kind):
    data = document()
    data["physics"]["te"] = {"type": "joule.steady3d", "prescribed_electric_potential": {"z0": "1 V", "z1": "0 V"},
                             "prescribed_temperature": {"z1": "300 K"}}
    data["materials"]["leg"] = {k: v for k, v in LEG.items() if k in ("electrical_conductivity", "thermal_conductivity")}
    data["materials"]["leg"][prop] = LEG[prop] if prop == "seebeck_coefficient" else TABLES[prop]
    with pytest.raises(DocumentError, match=kind):
        solve(data)


# --- results ----------------------------------------------------------------------------------------------------

def test_summary_signs_files_and_units(tmp_path):
    r = solve(CASES["transient, stepped current"])
    s = r.summary()
    assert "minus the cold boundary's value" in s["outward_sign"] and "negative for a generator" in s["power_sign"]
    assert s["physics_type"] == TRANSIENT and s["field_units"]["electric_potential"] == "V"
    assert s["balance"]["outward_heat_rate_by_boundary"]["z0"]["unit"] == "W"
    assert not any("peltier" in k.lower() or "thomson" in k.lower() for k in s["balance"])
    out = r.save(tmp_path/"out")
    saved = np.load(os.path.join(out, "fields.npz"))
    assert np.array_equal(saved["temperature"], r.temperature)
    assert json.loads((tmp_path/"out"/"summary.json").read_text(encoding="utf-8"))["result_format"] == r.result_format
    again = run(Document.load(tmp_path/"out"/"model.json"), verbose=False)
    assert np.array_equal(again.temperature, r.temperature)


def test_contact_summary():
    s = solve(CASES["transient, contact"]).summary()
    joint = s["contact"]["joint"]
    assert joint["between"] == ["leg", "other"] and joint["contact_current"]["unit"] == "A"
    assert len(joint["contact_current"]["values"]) == 2 and len(joint["sides"]["leg"]["mean_temperature"]["values"]) == 3
    assert "half of the contact's Joule heat" in s["contact_sign"] and "contact_heat_rate" in s["field_units"]
    assert s["mesh"]["boundary_tags"] == ["bottom", "left", "right", "top", "z0", "z1"]
    bonded = solve(CASES["current"]).summary()
    assert "contact" not in bonded and "contact_sign" not in bonded and "contact_heat_rate" not in bonded["field_units"]


def test_the_cooling_sign_a_reader_sees():
    """At 0.4 A the cold side at 300 K gives up heat to the leg, so its outward rate is negative."""
    b = solve(CASES["current"]).balance()["outward_heat_rate_by_boundary"]
    taken = 2e-4*300*.4 - .4**2*.1/2                             # S T I - I^2 R/2, no temperature difference
    assert -b["z0"] == pytest.approx(taken, rel=1e-3) and b["z1"] > 0


def test_the_meshloom_route():
    """A box feature takes the meshloom route: closed-form cold end of an insulated leg."""
    data = document(size="0.15 mm", physics={"inward_current": {"z0": "0.4 A"}, "prescribed_temperature": {"z1": "300 K"}})
    data["geometry"]["components"]["te"]["features"] = [
        {"name": "leg", "type": "box", "xmin": 0, "xmax": 0.4, "ymin": 0, "ymax": 0.4, "zmin": 0, "zmax": 1.6,
         "material": "leg"}]
    r = solve(data)
    assert r.route != "extrude"
    want = (1.5*AREA/1.6e-3*300 + .4**2*.05)/(2e-4*.4 + 1.5*AREA/1.6e-3)
    mean = face_mean(r.mesh, "z0", r.temperature) - want
    print(f"meshloom route, {r.mesh.num_nodes} nodes: cold face mean {mean} K")
    assert abs(mean) <= .05


def test_k7_two_processes_write_identical_summaries(tmp_path):
    source = tmp_path/"case.json"
    source.write_text(json.dumps(CASES["resistor, tables, two materials"]), encoding="utf-8")
    code = ("import sys; from simcase import Document, results_common, run; s = run(Document.load(sys.argv[1]), "
            "verbose=False).summary(); del s['timing']; print(results_common.dumps_summary(s))")
    seen = [subprocess.run([sys.executable, "-c", code, str(source)], capture_output=True, text=True, check=True,
                           env={**os.environ, "PYTHONHASHSEED": seed}).stdout for seed in ("0", "1")]
    assert seen[0] == seen[1] and len(seen[0]) > 1000


# --- the example documents --------------------------------------------------------------------------------------

EXAMPLES = Path(__file__).resolve().parents[2]/"examples"/"simcase"


def example(name):
    return run(Document.load(EXAMPLES/f"thermoelectric_{name}.json"), verbose=False)


def test_the_cooler_example_against_the_textbook_couple():
    """Heat taken by a p-n couple: (S_p - S_n) I T_c - I^2 R/2 - K (T_h - T_c), legs only; the copper is left out."""
    b = example("couple_cooler").balance()
    want = 4e-4*3*270 - 9*.03/2 - 2e-3*30
    taken = -b["outward_heat_rate_by_boundary"]["bridge.z1"]
    print(f"couple: {taken} W taken, {want} W from the legs alone")
    assert taken == pytest.approx(want, rel=.02)
    assert b["inward_electric_power"] == pytest.approx(3*b["terminal_electric_potential"]["pad_n.z0"], rel=1e-9)


def test_the_generator_example_against_a_one_dimensional_solution():
    """The same equations along the leg only, by scipy's collocation: T, heat flux, potential and the unknown current."""
    from scipy.integrate import solve_bvp
    material = json.loads((EXAMPLES/"thermoelectric_generator_leg.json").read_text(encoding="utf-8"))["materials"]["leg"]
    t = np.array(material["seebeck_coefficient"]["temperature"]["values"], dtype=float)
    sigma, k, s = (lambda x, v=np.array(material[prop]["values"]["values"], dtype=float)*scale: np.interp(x, t, v)
                   for prop, scale in (("electrical_conductivity", 100.), ("thermal_conductivity", 1.),
                                       ("seebeck_coefficient", 1e-6)))
    area, length, load = 1e-6, 1.6e-3, .02

    def rhs(x, y, p):                                    # y = T, q, V; x = z/L; the current density p in A/mm^2
        j = 1e6*p[0]
        slope = (s(y[0])*y[0]*j - y[1])/k(y[0])
        fall = j/sigma(y[0]) + s(y[0])*slope
        return length*np.array([slope, j*fall, -fall])

    x = np.linspace(0, 1, 201)
    guess = np.array([300 + 173.15*x, np.full(x.size, -2e5), -.017*x])
    # V(0) = 0; the current along +z leaves at z1 through the load back to z0
    line = solve_bvp(rhs, lambda a, b, p: np.array([a[0] - 300, b[0] - 473.15, a[2], b[2] - load*area*1e6*p[0]]), x, guess,
                     p=[-.85], tol=1e-8, max_nodes=100000)
    assert line.success, line.message
    b = example("generator_leg").balance()
    current, heat = area*1e6*line.p[0], -area*line.sol(1)[1]
    print(f"generator: {b['inward_current']} A against {current}, "
          f"{b['outward_heat_rate_by_boundary']} W against {heat} entering at z1")
    assert abs(b["inward_current"]["z1"]) == pytest.approx(abs(current), rel=1e-3)
    assert -b["outward_heat_rate_by_boundary"]["z1"] == pytest.approx(heat, rel=1e-3)
    assert -b["inward_electric_power"] == pytest.approx(load*current**2, rel=2e-3)


def test_the_contact_example_against_its_closed_form():
    """A copper plate on a leg: the plate's cold face, its contact face and the leg's end, from three heat balances."""
    current, g, h = .23, 1e8, 5e4
    r_c, k_c, leg, conductance = 1/(g*AREA), h*AREA, 1.6e-3/(1e5*AREA), 1.5*AREA/1.6e-3
    r_p, k_p = 2e-4/(6e7*AREA), 375*AREA/2e-4
    end = (conductance*300 + current**2*(leg/2 + r_c + r_p))/(2e-4*current + conductance)
    plate = end + current**2*(r_p + r_c/2)/k_c
    face = plate + current**2*r_p/2/k_p
    r = example("contact_cooling")
    sides = r.contacts()["solder"]["sides"]
    found = [face_mean(r.mesh, "z0", r.temperature), sides["copper"]["mean_temperature"], sides["p_type"]["mean_temperature"]]
    print(f"contact example: {found} K against {[face, plate, end]} K")
    assert found == pytest.approx([face, plate, end], abs=.02) and plate - end > .15


def test_the_pulse_example_dips_below_its_steady_temperature():
    r = example("pulse_cooling")
    cold = face_mean(r.mesh, "z0", r.temperature)
    after = cold[r.time > 10.5].max()
    steady = (1.5*AREA/1.6e-3*300 + .45**2*.05)/(2e-4*.45 + 1.5*AREA/1.6e-3)
    print(f"pulse: {cold[list(r.time).index(10)]} K before (steady {steady}), {cold.min()} K at {r.time[cold.argmin()]} s, "
          f"at most {after} K after the pulse")
    assert cold[list(r.time).index(10)] == pytest.approx(steady, abs=.5)
    assert 10 < r.time[cold.argmin()] < 10.5 and cold.min() < steady - 5 and after > steady + 5
