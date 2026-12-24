# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``thermomechanical.json`` as it was before its last change, so that the older pins stay as they were written.

The change gave ``fr4_in_plane`` a thermal conductivity and added words to four records. ``before`` takes exactly
that away again; the tests then compare the result with the digests taken before it. Anything else that changes in
the file, a value, a unit, a source, an uncertainty or a word, still fails them.
"""
import copy
import json
from importlib import resources

FILE = "thermomechanical.json"
# record: where the added remarks begin
ADDED = {"fr4_in_plane": " Thermal conductivity is for heat along the plane",
         "fr4_through_thickness": " Thermal conductivity differs between boards:",
         "aluminum_6061_t6": " The specific heat is probably about 5 % too high:",
         "structural_steel": " Carbon steels lie on both sides of that design equation."}


def before(data):
    data = copy.deepcopy(data)
    records = {r["name"]: r for r in data["materials"]}
    for name, start in ADDED.items():
        text = records[name]["remarks"]
        assert text.count(start) == 1, name
        records[name]["remarks"] = text[:text.index(start)]
    board = records["fr4_in_plane"]
    added = board["properties"].pop("thermal_conductivity")
    board["not_entered"] = {"thermal_conductivity": {"reason": "no independent second source found",
                                                    "value": added["value"], "second_value": None,
                                                    "note": added["how_obtained"]}, **board["not_entered"]}
    records["structural_steel"]["properties"]["thermal_conductivity"]["condition"] = "20 degC (code equation)"
    return data


def raw(name):
    """The data file ``name``, parsed; ``thermomechanical.json`` as it was before."""
    data = json.loads(resources.files("physmat").joinpath(name).read_text(encoding="utf-8"))
    return before(data) if name == FILE else data


def raw_bytes(name):
    """The bytes of the data file ``name``; ``thermomechanical.json`` as they were before."""
    if name == FILE:
        return json.dumps(raw(name), indent=1, ensure_ascii=False).encode("utf-8")
    return resources.files("physmat").joinpath(name).read_bytes()
