# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What a first magnetics document that is not right yet is told: the permeability left out, the turns, the material's name, the mesh."""
import json
from pathlib import Path

import pytest

from simcase import Document, DocumentError
from simcase.magnetic_defaults import TYPES

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
WORDS = "relative_permeability is not given for "


def example(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text())


def documents():
    for path in sorted(EXAMPLES.glob("*.json")):
        tree = json.loads(path.read_text())
        physics = tree.get("physics")
        if isinstance(physics, dict) and any(isinstance(p, dict) and p.get("type") in TYPES for p in physics.values()):
            yield path.stem


@pytest.mark.parametrize("name", list(documents()))
def test_the_materials_without_a_permeability_are_named(name):
    tree = example(name)
    left_out = [m for m, record in tree["materials"].items()
                if isinstance(record, dict) and not {"relative_permeability", "bh_model"} & set(record)]
    lines = [line for line in Document.from_dict(tree).summary().splitlines() if WORDS in line]
    assert len(lines) == bool(left_out)
    if left_out:
        assert lines[0].split(WORDS)[1].split(":")[0] == ", ".join(left_out)
        for record in tree["materials"].values():
            if isinstance(record, dict) and "bh_model" not in record:
                record["relative_permeability"] = 1
        assert WORDS not in Document.from_dict(tree).summary()


def test_another_kind_says_nothing():
    assert WORDS not in Document.load(EXAMPLES / "gallery_heated_plate.json").summary()


def solenoid():
    return example("em_magnetostatics_solenoid_axisymmetric")


@pytest.mark.parametrize("key", ["turns", "turn_count"])
def test_turns_are_answered_with_ampere_turns(key):
    tree = solenoid()
    tree["physics"]["field"]["conductors"]["winding"][key] = 500
    with pytest.raises(DocumentError, match="one turn: give current as the turns times the current of the wire") as refused:
        Document.from_dict(tree).validate()
    assert refused.value.path == f"physics.field.conductors.winding.{key}"


def test_a_material_the_library_does_not_have():
    tree = solenoid()
    tree["materials"]["winding"] = "physmat:iron"
    with pytest.raises(DocumentError, match="the library has no material 'iron'"):
        Document.from_dict(tree)


def test_a_plain_list_is_answered_with_the_form_it_takes():
    tree = example("transient_eddy_coil_over_plate")
    coil = next(iter(tree["physics"]["field"]["coils"].values()))
    coil["current"] = {"waveform": "table", "time": ["0 ms", "1 ms"], "values": ["0 A", "1 A"]}
    with pytest.raises(DocumentError) as refused:
        Document.from_dict(tree)
    assert 'not a list: {"unit": "s", "values": [..]}' in str(refused.value) and '{"unit": "A", "values": [..]}' in str(refused.value)


def test_the_limit_of_the_mesher_names_the_key(monkeypatch):
    import meshine

    from simcase import run

    def stop(*_args, **_keywords):
        raise meshine.MeshSizeLimitError("more than 300000 points; check sizes / min_angle")
    monkeypatch.setattr(meshine, "generate", stop)
    with pytest.raises(DocumentError, match=r"\(more than 300000 points\). Give a larger mesh.element_size") as refused:
        run(Document.from_dict(solenoid()), verbose=False)
    assert (refused.value.code, refused.value.path) == ("E-MESH-COUNT", "mesh.element_size")
