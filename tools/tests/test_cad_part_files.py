# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Checks of the CAD stage 5a and stage 10 corpora that read repository files outside tests/: the generator of the
hand-made STEP files (studies/) and the attribute that keeps the stored STEP bytes unconverted
(.gitattributes). The installed-package run copies only tests/, examples/ and docs/, so these live
here; tests/simcase/test_cad_part_corpus.py and test_cad_stage10_assembly_corpus.py keep every check that
the stored files alone answer."""

import importlib.util
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def generator(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "studies" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_hand_made_files_are_what_their_generator_writes():
    module = generator("cad_part_step_fixtures")
    for name, text in module.files().items():
        assert (ROOT / "tests/simcase/data/cad_step" / name).read_bytes() == module.encode(text), name


def test_assembly_files_and_their_listings_are_what_their_generator_writes():
    module, stored = generator("cad_assembly_step_fixtures"), ROOT / "tests/simcase/data/cad_step/stage10"
    expected = json.loads((stored / "cad_assembly_step_expected.json").read_text(encoding="utf-8"))
    assert set(module.CASES) == set(expected) == {p.relative_to(stored).as_posix() for p in stored.rglob("*.step")}
    for name, make in module.CASES.items():
        text, listing = make()
        assert (stored / name).read_bytes() == module.encode(text), name
        assert listing["products"] == expected[name]["products"], name


def test_stored_step_files_are_kept_byte_for_byte():
    """The NIST files and the hand-made ones (CR LF included) must not be converted on checkout."""
    attributes = (ROOT / ".gitattributes").read_text(encoding="utf-8")
    assert "tests/simcase/data/cad_step/** -text" in attributes
