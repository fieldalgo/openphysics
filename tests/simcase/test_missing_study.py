# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A document without ``study``, or with a broken one, is read or refused by name, for every physics type.

A type whose slots give no default study (the transient ones) read the missing key in its own checks and ended in a
bare ``KeyError: 'study'``. ``resolve._needs_study`` refuses it before any kind's checks. The document of each type is
the shipped example or the documentation's, else one below: a new type without any fails the first test."""
import copy
import functools
import json
import re
from pathlib import Path

import pytest

from simcase import Document, DocumentError
from simcase.registry import physics_types

ROOT = Path(__file__).resolve().parents[2]
#: the types whose documents hold a list of study times
TRANSIENT = {
    "em.charged_particles3d", "flow.particles3d",
    "em.rotating_machine2d", "em.transient_eddy2d", "em.transient_eddy3d", "flow.darcy_transient2d",
    "flow.richards2d", "thermal.transient_buoyant2d", "thermal.transient_conjugate2d", "em.transient_electroquasistatic2d", "em.transient_electroquasistatic3d",
    "flow.transient_navier_stokes2d", "fsi.transient2d", "flow.transient_navier_stokes3d", "joule.transient3d",
    "mechanics.explicit_dynamics3d", "mechanics.hygrothermal3d", "mechanics.poroelasticity2d", "mechanics.transient3d",
    "mechanics.transient_thermoelastic3d", "moisture.transient3d", "thermal.phase_change2d", "thermal.phase_change3d", "thermal.transient2d", "thermal.transient3d", "thermoelectric.transient3d"}
#: the types refused by name without a study; the ones taken out have a default study and are refused by their own words
NO_DEFAULT = (TRANSIENT - {"joule.transient3d", "mechanics.transient3d", "thermoelectric.transient3d",
                           "em.charged_particles3d", "flow.particles3d"}) | {"em.rotating_machine_static2d", "flow.darcy2d", "fsi.steady2d"}


def _derived(found):
    """Documents of the types no example or page shows alone, made from their neighbour's."""
    moisture = copy.deepcopy(found["mechanics.hygrothermal3d"])
    entry = next(iter(moisture["physics"].values()))
    entry["type"] = "moisture.transient3d"
    del entry["supports"]
    cell = copy.deepcopy(found["mechanics.homogenization3d"])
    next(iter(cell["physics"].values()))["type"] = "thermal.homogenization3d"
    for material in cell["materials"].values():
        material.clear()
        material["thermal_conductivity"] = "1 W/(m K)"
    return {"moisture.transient3d": moisture, "thermal.homogenization3d": cell}


@functools.cache
def documents():
    """{type: a document with this one physics entry}."""
    def shipped():
        for path in sorted((ROOT / "examples/simcase").glob("*.json")):
            yield path.read_text(encoding="utf-8")
        for path in sorted((ROOT / "docs/packages/simcase").glob("*.md")):
            yield from re.findall(r"```json\n(.*?)```", path.read_text(encoding="utf-8"), re.S)
    found = {}
    for text in shipped():
        try:
            data = json.loads(text)
        except ValueError:                      # a fragment on a page
            continue
        if isinstance(data, dict) and data.get("openphysics") == "0.3" and isinstance(data.get("physics"), dict) and len(data["physics"]) == 1 and (
                "mesh_file" not in data.get("geometry", {})):            # such a document needs the folder of its file
            found.setdefault(next(iter(data["physics"].values())).get("type"), data)
    return {**_derived(found), **found}


def test_every_type_has_a_document_here():
    assert physics_types() - set(documents()) == set(), "add a document of the new type to the examples, its page or _derived"


def errors(data):
    """The refusals of a document, [] when it is read. Any other exception is the defect."""
    try:
        Document.from_dict(copy.deepcopy(data))
        return []
    except DocumentError as exc:
        return [d for d in exc.diagnostics if d.severity == "error"]


@pytest.mark.parametrize("kind", sorted(physics_types()))
def test_a_missing_or_broken_study_is_never_a_bare_exception(kind):
    data = documents().get(kind)
    assert data is not None, kind
    without = {k: v for k, v in data.items() if k != "study"}
    assert errors(data) == [], "the document itself must be read, or the refusals below say nothing"
    found = errors(without)
    if kind in NO_DEFAULT:
        assert [(d.code, d.path) for d in found] == [("E-KEY-MISSING", "study")]
        assert kind in found[0].message and '"type": "transient"' in found[0].message
    elif kind in TRANSIENT:
        assert found and all("study" in d.message for d in found)
    else:
        assert found == []                      # a steady type has a default study
    for study in ({}, None, [], "transient", {"type": "transient"}, {"type": "transient", "time": None},
                  {"type": "transient", "time": {"unit": "s", "values": []}}):
        broken = errors({**data, "study": study})
        assert broken or kind not in TRANSIENT, study
