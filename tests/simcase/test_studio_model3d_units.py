# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Every unit a field of the 3D model page writes is one the document reader takes for that quantity.

Structure offered N/m^2 for a traction and MN/m^3 for a body force, wrote them, and the reader then refused the document
(found on 2026-12-23 beside the same fault on the page of prestressed modes). The unit lists are read from the page's
modules, and each must stand in ``FIELDS`` with the quantities its fields write, so a list added later is not missed."""
import json
import re
from pathlib import Path

import pytest

import physmat
import simcase
from physmat import units

STATIC = Path(simcase.__file__).parent / "studio" / "static"
MODULES = {p.stem.removeprefix("workspace-model3d").lstrip("-"): p.read_text(encoding="utf-8")
           for p in sorted(STATIC.glob("workspace-model3d*.mjs"))}
#: {module: {the text before a unit list: the quantities written with its units}}
FIELDS = {
    "directions": {"MODULI=": ("youngs_modulus", "shear_modulus"),
                   "linear_expansion_coefficient:{units:": ("linear_expansion_coefficient",)},
    "joule": {"setPotential": ("prescribed_electric_potential",), "setElectricalConductivity": ("electrical_conductivity",)},
    "moisture-edit": {f"{q}:{{kinds:{kinds},units:": (q,) for q, kinds in (
        ("diffusion_coefficient", "BOTH"), ("saturated_moisture_concentration", "BOTH"),
        ("hygroscopic_expansion_coefficient", "STRESS"), ("youngs_modulus", "STRESS"),
        ("linear_expansion_coefficient", "STRESS"))} | {"setTemperatures": ("temperature", "stress_free_temperature")},
    "nonlinear": {"L_UNITS=": ("prescribed_displacement", "position"),
                  "P_UNITS=": ("yield_stress", "isotropic_hardening_modulus", "kinematic_hardening_modulus")},
    "prestressed": {"PRESSURE_UNITS=": ("traction", "gauge_pressure"), "FORCE_UNITS=": ("body_force_density",)},
    "stress": {"E_UNITS=": ("youngs_modulus",), "ALPHA_UNITS=": ("linear_expansion_coefficient",),
               "setStressFree": ("stress_free_temperature",)},
    "structure": {"P_UNITS=": ("traction", "gauge_pressure"), "F_UNITS=": ("body_force_density",)},
}
#: lists of spellings a field reads but does not write: it writes the one unit given here
WRITTEN = {
    "": {"label:'Fixed temperature',unit:'K',aliases:": ("K", "prescribed_temperature"),
         "label:'Heat source',unit:'W/m^3',aliases:": ("W/m^3", "heat_source_density"),
         "label:'Thermal conductivity',unit:'W/(m K)',aliases:": ("W/(m K)", "thermal_conductivity")},
    "transient": {"setInitialTemperature": ("K", "initial_temperature"), "C_UNITS=": ("J/(m^3 K)", "volumetric_heat_capacity")},
}
#: the kinds of unit of workspace-model3d-wave.mjs
WAVE = {"frequency": ("frequency",), "length": ("length", "position", "filter_radius"), "current": ("current",),
        "temperature": ("prescribed_temperature", "ambient_temperature"), "conductivity": ("electrical_conductivity",),
        "thermal": ("thermal_conductivity",), "flux": ("inward_heat_flux",), "htc": ("heat_transfer_coefficient",),
        "speed": ("speed_of_sound",), "density": ("mass_density",), "pressure": ("prescribed_acoustic_pressure",),
        "velocity": ("outward_normal_velocity",), "impedance": ("specific_acoustic_impedance",),
        "flux_density": ("saturation_flux_density", "remanent_flux_density"), "viscosity": ("dynamic_viscosity",),
        "heat_capacity": ("specific_heat_capacity",), "stress": ("traction",), "force_density": ("body_force_density",),
        "voltage": ("electric_potential",)}
#: single quoted words that are units by chance: the names of coordinates and of columns
NOT_UNITS = {"extrude", "compare"}
#: units a field reads and writes no quantity with: an angle becomes two directions
READ_ONLY = {("directions", "setTurn")}


def menus(tree):
    """Every unit in the registry's menus."""
    if isinstance(tree, dict):
        if isinstance(tree.get("menu"), list):
            yield from tree["menu"]
        for value in tree.values():
            yield from menus(value)


def taken(unit, quantity) -> bool:
    found = units.convert(f"1 {unit}", quantity)
    return found.ok or all(d.code == "E-DOMAIN" for d in found.diagnostics if d.severity == "error")


def lists():
    """(module, the text the list stands after or the function it is in, units) of every list of units in the modules."""
    known = set(menus(json.loads((Path(physmat.__file__).parent / "quantities.json").read_text(encoding="utf-8"))))
    for module, text in MODULES.items():
        if module in NOT_UNITS:
            continue
        for m in re.finditer(r"\[('[^']*'(?:,'[^']*')*)\]", text):
            offered = m[1].strip("'").split("','")
            if known & set(offered):
                functions = re.findall(r"function (\w+)\(", text[:m.start()])
                yield module, text[max(0, m.start() - 90):m.start()], functions[-1] if functions else "", offered


def test_every_list_of_units_is_one_the_reader_takes():
    wrong, seen = [], set()
    for module, before, function, offered in lists():
        if (module, function) in READ_ONLY:
            continue
        table = {**FIELDS.get(module, {}), **WRITTEN.get(module, {})}
        key = next((k for k in table if before.endswith(k)), function if function in table else None)
        assert key is not None, f"{module}: a list of units no test knows: {before[-60:]}{offered}"
        seen.add((module, key))
        if key in WRITTEN.get(module, {}):
            unit, quantity = WRITTEN[module][key]
            assert unit in offered
            offered, quantities = [unit], (quantity,)
        else:
            quantities = FIELDS[module][key]
        wrong += [(module, key, u, q) for u in offered for q in quantities if not taken(u, q)]
    assert not wrong, wrong
    assert seen == {(m, k) for table in (FIELDS, WRITTEN) for m, keys in table.items() if m in MODULES for k in keys}


def test_every_unit_of_the_wave_kinds_is_one_the_reader_takes():
    text = MODULES["wave"]
    block = text[text.index("const UNITS=Object.freeze({"):text.index("const SPELLINGS=")]
    found = {kind: [pair.rsplit(":", 1)[0].strip("'") for pair in body.split(",")]
             for kind, body in re.findall(r"(\w+):\{([^}]*)\}", block)}
    assert found.keys() == WAVE.keys()
    wrong = [(kind, u, q) for kind, offered in found.items() for u in offered for q in WAVE[kind] if not taken(u, q)]
    assert not wrong, wrong


def test_the_times_and_lengths_are_units_the_reader_takes():
    offered = re.search(r"const TIME_UNITS=Object.freeze\(\{([^}]*)\}", MODULES["moisture-edit"])[1]
    times = [pair.split(":")[0] for pair in offered.split(",")]
    assert "h" in times and all(taken(u, "time") for u in times if u != "d")         # days are written as hours
    offered = re.search(r"export const UNITS=Object.freeze\(\{([^}]*)\}", MODULES[""])[1]
    lengths = [pair.rsplit(":", 1)[0].strip("'") for pair in offered.split(",")]
    assert "mm" in lengths and all(taken(u, "position") for u in lengths)


@pytest.mark.parametrize("unit, quantity", [("N/m^2", "traction"), ("MN/m^3", "body_force_density")])
def test_the_units_structure_once_offered_are_refused(unit, quantity):
    assert not taken(unit, quantity)
