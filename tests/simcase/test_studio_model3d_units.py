# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Every unit a field of Studio's pages takes is one the document reader takes for that quantity, and the other way.

Structure offered N/m^2 for a traction and MN/m^3 for a body force, wrote them, and the reader then refused the document
(found on 2026-12-23 beside the same fault on the page of prestressed modes). The same day, opening documents in every unit
and changing one number showed the other side: many fields refused the unit their own value was written in (25 degC, 2 GHz,
W/(cm K)). The pages now take their units from ``workspace-unit-menus.mjs``, generated from the registry. No list of units is
written by hand in a page, but for those named here."""
import json
import re
from pathlib import Path

import pytest

import physmat
import simcase
from physmat import units
from simcase.studio import unit_menus

STATIC = Path(simcase.__file__).parent / "studio" / "static"
PAGES = ("magnetics2d", "shell", "physics2d-flow", "physics2d-solids", "physics2d-actuation",
         "physics2d-porous", "physics2d-semiconductor", "physics2d-conjugate")
MODULES = {p.stem.removeprefix("workspace-"): p.read_text(encoding="utf-8")
           for p in [*sorted(STATIC.glob("workspace-model3d*.mjs")), *(STATIC / f"workspace-{name}.mjs" for name in PAGES)]}
#: the lists by hand: {(module, the text before it): the quantity whose units it names}
BY_HAND = {("model3d", "unit:'K',units:"): "prescribed_temperature", ("model3d", "unit:'W/m^3',units:"): "heat_source_density",
           ("model3d", "unit:'W/(m K)',units:"): "thermal_conductivity",
           ("shell", "PLANFORM_UNITS=Object.freeze("): "length",
           ("model3d-directions", "(m[2]!==undefined&&!"): "rotation"}                 # an angle becomes two directions
#: single quoted words that are units by chance: the names of coordinates and of columns, the symbols of energies
NOT_UNITS = {"model3d-extrude", "model3d-compare", "model3d-explicit"}
CALL = re.compile(r"unitsOf\(\[([^\]]*)\],\[([^\]]*)\]\)")


def quoted(text):
    return re.findall(r"'([^']*)'", text)


def taken(unit, quantity) -> bool:
    found = units.convert(f"1 {unit}", quantity)
    return found.ok or all(d.code == "E-DOMAIN" for d in found.diagnostics if d.severity == "error")


def test_the_generated_menus_are_the_registrys():
    assert unit_menus.main(["--check"]) == 0


def test_every_field_names_quantities_of_the_registry_and_offers_units_all_of_them_take():
    calls = [(module, quoted(m[1]), quoted(m[2])) for module, text in MODULES.items() for m in CALL.finditer(text)]
    assert {module for module, *_ in calls} >= {*PAGES, "model3d", "model3d-wave", "model3d-stress", "model3d-joule",
                                               "model3d-structure", "model3d-nonlinear", "model3d-directions",
                                               "model3d-moisture-edit", "model3d-transient"}
    for module, quantities, first in calls:
        assert quantities and set(quantities) <= set(unit_menus.NAMES), (module, quantities)
        common = set.intersection(*(set(units.quantity(q).menu) for q in quantities))
        assert set(first) <= common, (module, quantities, set(first) - common)
        for unit in common:
            assert all(taken(unit, q) for q in quantities), (module, unit, quantities)


def test_no_page_has_a_list_of_units_of_its_own():
    def menus(tree):
        if isinstance(tree, dict):
            yield from tree["menu"] if isinstance(tree.get("menu"), list) else ()
            for value in tree.values():
                yield from menus(value)
    known = set(menus(json.loads((Path(physmat.__file__).parent / "quantities.json").read_text(encoding="utf-8")))) - {"1"}
    for module, text in MODULES.items():
        if module in NOT_UNITS:
            continue
        bare = CALL.sub(lambda m: " " * len(m[0]), text)
        for m in re.finditer(r"\[('[^']*'(?:,'[^']*')*)\]", bare):
            if known & set(quoted(m[1])):
                before = text[max(0, m.start() - 90):m.start()]
                key = next((k for k in BY_HAND if k[0] == module and k[1] in before), None)
                assert key is not None, f"{module}: a list of units by hand: {before[-60:]}{m[0]}"
                assert all(taken(u, BY_HAND[key]) for u in quoted(m[1]) if u in known)
        maps = [m for m in re.finditer(r"\{((?:'[^']*'|\w+):[\d.eE+-]+(?:,(?:'[^']*'|\w+):[\d.eE+-]+)*)\}", bare)
                if known & {pair.rsplit(":", 1)[0].strip("'") for pair in m[1].split(",")}]
        for m in maps:                                    # only the lengths of the 3D geometry, which takes fewer units
            names = {pair.rsplit(":", 1)[0].strip("'") for pair in m[1].split(",")}
            assert module.startswith("model3d") and names <= {"m", "mm", "um", "\u00b5m", "nm"}, (module, m[0])


def test_the_lengths_of_the_geometry_are_units_the_reader_takes():
    offered = re.search(r"export const UNITS=Object.freeze\(\{([^}]*)\}", MODULES["model3d"])[1]
    lengths = [pair.rsplit(":", 1)[0].strip("'") for pair in offered.split(",")]
    assert "mm" in lengths and all(taken(u, "position") for u in lengths)


@pytest.mark.parametrize("unit, quantity", [("N/m^2", "traction"), ("MN/m^3", "body_force_density"), ("mV/m", "electric_field")])
def test_the_units_pages_once_offered_are_refused(unit, quantity):
    assert not taken(unit, quantity)
