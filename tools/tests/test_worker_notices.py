# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio CAD worker's third-party notices follow its pinned build.

tools/studio_cad/build_worker_notices.py --check compares the notices with the pinned SolidCraft
checkout in the cad-worker CI job; these checks need no checkout: the notices name the revision
build.py pins and carry solidcore's NOTICE, and a worker built from this tree prints them.
"""
import importlib.util
import os
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
NOTICES = ROOT / "tools/studio_cad/THIRD_PARTY_NOTICES"


def _build_module():
    spec = importlib.util.spec_from_file_location("studio_cad_build", ROOT / "tools/studio_cad/build.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_the_notices_name_the_pinned_solidcraft_and_carry_solidcore_s_notice():
    text = NOTICES.read_text(encoding="utf-8")
    revision = _build_module().REVISION
    assert revision in " ".join(text.split()[:80]), "the notices' header names another SolidCraft revision"
    for part in ("SolidCraft v0.55.0 (crates:", "solidcore, vendored in SolidCraft v0.55.0 (crates:",
                 "USD BRep is Copyright (c) 2020-2026, NVIDIA CORPORATION & AFFILIATES",
                 "(Rust standard library)", "(crate)"):
        assert part in text, part


@pytest.mark.skipif(not os.environ.get("OPENPHYSICS_CAD_WORKER"), reason="OPENPHYSICS_CAD_WORKER is not set")
def test_the_worker_prints_its_notices():
    worker = os.environ["OPENPHYSICS_CAD_WORKER"]
    out = subprocess.run([worker, "--notices"], capture_output=True, check=True).stdout
    assert out == NOTICES.read_bytes()
    beside = Path(worker + ".notices.txt")
    if beside.is_file():
        assert beside.read_bytes() == NOTICES.read_bytes()
