# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""A ``"physmat:<record>"`` temperature table written for a property of a physics entry is refused by name.

A property of ``materials.<m>`` may name a table, where a type reads one. The same property written in the physics entry of a document
without regions passed the reader, and the run ended in a ``KeyError`` or a ``TypeError``. Fixed before the code: every such place of the
slot table refuses the reference with ``E-CONTRACT`` at its own path, a number there is taken as before, and ``materials.<m>`` still takes it."""

import copy
import json
from pathlib import Path

import pytest

from simcase import Document, DocumentError
from simcase import materials

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
SLOTS = Path(materials.__file__).with_name("slot_table.json")
#: a record with a table of each property
RECORD = {"thermal_conductivity": "physmat:copper_vs_temperature", "electrical_conductivity": "physmat:copper_vs_temperature",
          "mass_density": "physmat:dry_air_vs_temperature", "dynamic_viscosity": "physmat:dry_air_vs_temperature"}


def places():
    """``[(type, keys below the entry)]`` of the slot table's own properties of a physics entry that a table could stand for."""
    out = []
    for row in json.loads(SLOTS.read_text(encoding="utf-8"))["slots"]:
        pattern = row["pattern"]
        if row["kind"] == "material_property" and row["quantity"] in materials.PROPERTY_REFERENCE_KEYS and pattern.startswith("physics.*{"):
            kind, rest = pattern[len("physics.*{"):].split("}.")
            out.append((kind, rest.replace("*", "xmin").split(".")))
    return out


def example_of(kind, keys):
    """A shipped document of the type, one that gives the property when there is one."""
    found = []
    for path in sorted(EXAMPLES.glob("*.json")):
        data = json.loads(path.read_text(encoding="utf-8"))
        for name, entry in (data.get("physics") or {}).items():
            if isinstance(entry, dict) and entry.get("type") == kind:
                found.append((keys[0] not in entry, path.name, name, data))
    return min(found, key=lambda item: item[:2])[2:]


@pytest.mark.parametrize("kind, keys", places(), ids=lambda v: v if isinstance(v, str) else ".".join(v))
def test_every_property_of_a_physics_entry_refuses_a_table_by_name(kind, keys):
    name, data = example_of(kind, keys)
    entry = data = copy.deepcopy(data)
    entry = entry["physics"][name]
    for key in keys[:-1]:
        entry = entry.setdefault(key, {}) if isinstance(entry.get(key, {}), dict) else entry.update({key: {}}) or entry[key]
    quantity = next(k for k in keys if k in RECORD)
    entry[keys[-1]] = RECORD[quantity]
    with pytest.raises(DocumentError) as err:
        Document.from_dict(data)
    said = [d for d in err.value.diagnostics if d.path == ".".join(["physics", name, *keys])]
    assert [d.code for d in said] == ["E-CONTRACT"], err.value.diagnostics
    assert f'"{RECORD[quantity]}" names a temperature table, and {quantity} takes a value here' in said[0].message


def test_the_places_are_there():
    assert len(places()) >= 19 and ("joule.temperature2d", ["electrical_conductivity"]) in places()


def test_a_material_still_takes_the_table_and_the_entry_a_number():
    data = json.loads((EXAMPLES / "joule_temperature.json").read_text(encoding="utf-8"))
    Document.from_dict(copy.deepcopy(data))
    data = json.loads((EXAMPLES / "buoyant_cavity.json").read_text(encoding="utf-8"))
    assert "physmat:dry_air_vs_temperature" in json.dumps(data["materials"])
    Document.from_dict(data)
