# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Checks of the CAD stage 5a corpus that read repository files outside tests/: the generator of the
hand-made STEP files (studies/) and the attribute that keeps the stored STEP bytes unconverted
(.gitattributes). The installed-package run copies only tests/, examples/ and docs/, so these live
here; tests/simcase/test_cad_part_corpus.py keeps every check that the stored files alone answer."""

import importlib.util
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CORPUS = json.loads((ROOT / "tests/simcase/cad_part_cases.json").read_text(encoding="utf-8"))


def test_hand_made_files_are_what_their_generator_writes():
    spec = importlib.util.spec_from_file_location("cad_part_step_fixtures", ROOT / "studies/cad_part_step_fixtures.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    for name, text in module.files().items():
        assert (ROOT / "tests/simcase/data/cad_step" / name).read_bytes() == module.encode(text), name


def test_stored_step_files_are_kept_byte_for_byte():
    """The NIST files and the hand-made ones (CR LF included) must not be converted on checkout."""
    attributes = (ROOT / ".gitattributes").read_text(encoding="utf-8")
    assert "tests/simcase/data/cad_step/** -text" in attributes
