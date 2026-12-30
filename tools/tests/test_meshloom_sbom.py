# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""meshloom's wheels carry tools/build_meshloom_notices.py's SBOM, not maturin's.

The SBOM is committed beside the notices (build_meshloom_notices.py --check, in validate.yml, compares both with
Cargo.lock and the toolchain); these checks need no Rust: the committed file lists exactly the notices' components,
names the checked-out Cargo.lock, has no time, serial number or local path, and the build is configured to put it,
and only it, in the wheel. check_distributions.check_wheel applies the same check to every built meshloom wheel.
"""
import importlib.util
import json
from pathlib import Path
import tomllib

import pytest

ROOT = Path(__file__).resolve().parents[2]
PACKAGE = ROOT / "packages" / "meshloom"
SBOM = PACKAGE / "meshloom-kernel.cyclonedx.json"
NOTICES = (PACKAGE / "THIRD_PARTY_NOTICES").read_text(encoding="utf-8")

_spec = importlib.util.spec_from_file_location("check_distributions", ROOT / "tools" / "check_distributions.py")
dist = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(dist)
PINS = {"openphysics:cargo-lock-blob": dist.git_blob(PACKAGE / "Cargo.lock")}


def test_the_committed_sbom_matches_the_notices_and_the_lockfile():
    dist.check_sbom(SBOM.read_bytes(), NOTICES, PINS, "meshloom")
    document = json.loads(SBOM.read_bytes())
    assert "serialNumber" not in document and "timestamp" not in document["metadata"]
    groups = {c.get("group") for c in document["components"]}
    assert groups == {None, "rust-std"}
    text = SBOM.read_text(encoding="utf-8")
    for local in ("file:", "/home/", "/tmp/", "/Users/", "C:\\\\"):
        assert local not in text, local


def test_the_build_puts_this_sbom_and_no_other_in_the_wheel():
    maturin = tomllib.loads((PACKAGE / "pyproject.toml").read_text(encoding="utf-8"))["tool"]["maturin"]
    assert maturin["sbom"] == {"rust": False, "include": [SBOM.name]}
    assert {"path": SBOM.name, "format": "sdist"} in maturin["include"]
    assert dist.COMPILED["meshloom"]["sbom"] == SBOM.name and SBOM.name in dist.COMPILED["meshloom"]["files"]


def edited(change):
    document = json.loads(SBOM.read_bytes())
    change(document)
    return json.dumps(document).encode()


@pytest.mark.parametrize("change, message", [
    (lambda d: d["components"].pop(0), "SBOM and notices differ"),
    (lambda d: d["metadata"]["properties"][0].update(value="0" * 40), "pinned sources"),
    (lambda d: d.update(serialNumber="urn:uuid:0"), "without time or serial number"),
    (lambda d: d["metadata"].update(timestamp="2026-12-30T00:00:00Z"), "without time or serial number"),
    (lambda d: d.update(components=[c for c in d["components"] if c.get("group") != "rust-std"]), "differ"),
    (lambda d: next(c for c in d["components"] if c.get("hashes")).pop("hashes"), "no SHA-256"),
])
def test_an_sbom_that_does_not_match_is_refused(change, message):
    with pytest.raises(RuntimeError, match=message):
        dist.check_sbom(edited(change), NOTICES, PINS, "meshloom")
