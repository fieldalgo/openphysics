# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""tools/check_distributions.py's check of the CAD worker wheel, on wheels tools/studio_cad/build_wheel.py
writes around a stand-in executable (only its first bytes matter to the check)."""

import base64
import json
import hashlib
import importlib.util
from pathlib import Path
import zipfile

import pytest

ROOT = Path(__file__).resolve().parents[2]


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


distributions = _load("check_distributions", ROOT / "tools" / "check_distributions.py")
build_wheel = _load("build_wheel", ROOT / "tools" / "studio_cad" / "build_wheel.py")
MAGIC = {"manylinux_2_17_x86_64": b"\x7fELF", "manylinux_2_17_aarch64": b"\x7fELF",
         "macosx_11_0_arm64": b"\xcf\xfa\xed\xfe", "macosx_11_0_x86_64": b"\xcf\xfa\xed\xfe", "win_amd64": b"MZ"}


def wheel(tmp_path, tag="manylinux_2_17_x86_64", head=None, exe_name=None):
    exe = tmp_path / "worker"
    exe.write_bytes((head if head is not None else MAGIC[tag]) + b"\0" * 64)
    exe.chmod(0o755)
    if exe_name is not None:
        build_wheel.EXE = exe_name
    try:
        return build_wheel.write_wheel(exe, tmp_path / "out", tag, strip=False)
    finally:
        build_wheel.EXE = "openphysics-cad-worker"


def rewrite(path, change):
    """Rewrite the wheel with ``change(names_to_bytes)`` applied, RECORD left as it was."""
    with zipfile.ZipFile(path) as archive:
        files = {info.filename: (info, archive.read(info)) for info in archive.infolist()}
    change(files)
    with zipfile.ZipFile(path, "w") as archive:
        for info, data in files.values():
            archive.writestr(info, data)


@pytest.mark.parametrize("tag", sorted(MAGIC))
def test_built_wheel_passes(tmp_path, tag):
    exe = "openphysics-cad-worker.exe" if tag == "win_amd64" else "openphysics-cad-worker"
    shipped = distributions.check_cad_worker_wheel(wheel(tmp_path, tag, exe_name=exe))
    assert set(shipped) == {"openphysics_cad_worker/__init__.py", "openphysics_cad_worker/THIRD_PARTY_NOTICES",
                            *(f"openphysics_cad_worker-{build_wheel.version()}.dist-info/licenses/{n}"
                              for n in ("LICENSE", "NOTICE", "THIRD_PARTY_NOTICES")),
                            f"openphysics_cad_worker-{build_wheel.version()}.dist-info/sboms/openphysics-cad-worker.cyclonedx.json"}


def test_a_tag_outside_the_release_platforms_is_refused(tmp_path):
    with pytest.raises(RuntimeError, match="the tag must be py3-none-"):
        distributions.check_cad_worker_wheel(wheel(tmp_path, "manylinux_2_35_x86_64", head=b"\x7fELF"))


def test_an_executable_of_another_platform_is_refused(tmp_path):
    with pytest.raises(RuntimeError, match="is not a macosx_11_0_arm64 executable"):
        distributions.check_cad_worker_wheel(wheel(tmp_path, "macosx_11_0_arm64", head=b"\x7fELF"))


def test_changed_notices_are_refused(tmp_path):
    path = wheel(tmp_path)
    rewrite(path, lambda files: files.update({"openphysics_cad_worker/THIRD_PARTY_NOTICES": (
        files["openphysics_cad_worker/THIRD_PARTY_NOTICES"][0], b"other notices\n")}))
    with pytest.raises(RuntimeError, match="THIRD_PARTY_NOTICES differs from the checked-out"):
        distributions.check_cad_worker_wheel(path)


def test_an_extra_file_is_refused(tmp_path):
    path = wheel(tmp_path)
    rewrite(path, lambda files: files.update({"openphysics_cad_worker/libextra.so": (
        zipfile.ZipInfo("openphysics_cad_worker/libextra.so"), b"\x7fELF")}))
    with pytest.raises(RuntimeError, match="libextra.so"):
        distributions.check_cad_worker_wheel(path)


def test_an_executable_that_record_does_not_describe_is_refused(tmp_path):
    path = wheel(tmp_path)
    exe = "openphysics_cad_worker/bin/openphysics-cad-worker"
    rewrite(path, lambda files: files.update({exe: (files[exe][0], b"\x7fELF" + b"\1" * 64)}))
    with pytest.raises(RuntimeError, match="RECORD does not list openphysics_cad_worker/bin"):
        distributions.check_cad_worker_wheel(path)


def test_a_version_other_than_the_release_is_refused(tmp_path):
    path = wheel(tmp_path)
    with pytest.raises(RuntimeError, match="not openphysics-cad-worker 9.9.9"):
        distributions.check_cad_worker_wheel(path, "9.9.9")


def test_record_digest_form_matches_the_wheel_spec():
    data = b"x"
    line = build_wheel._record_line("a", data)
    assert line == f"a,sha256={base64.urlsafe_b64encode(hashlib.sha256(data).digest()).rstrip(b'=').decode()},1"


def test_an_executable_needing_newer_glibc_than_its_tag_is_refused(tmp_path):
    path = wheel(tmp_path, head=b"\x7fELF" + b"\0GLIBC_2.17\0GLIBC_2.35\0")
    with pytest.raises(RuntimeError, match="needs glibc 2.35, newer than its tag manylinux_2_17_x86_64"):
        distributions.check_cad_worker_wheel(path)


def test_a_local_tag_is_accepted_only_when_asked(tmp_path):
    path = wheel(tmp_path, "manylinux_2_35_x86_64", head=b"\x7fELF\0GLIBC_2.35\0")
    with pytest.raises(RuntimeError, match="the tag must be"):
        distributions.check_cad_worker_wheel(path)
    assert distributions.check_cad_worker_wheel(path, platforms=None)


SBOM = ROOT / "tools" / "studio_cad" / "openphysics-cad-worker.cyclonedx.json"
NOTICES = (ROOT / "tools" / "studio_cad" / "THIRD_PARTY_NOTICES").read_text(encoding="utf-8")


def changed_sbom(change):
    document = json.loads(SBOM.read_bytes())
    change(document)
    return json.dumps(document).encode()


def test_the_committed_sbom_matches_the_notices_and_names_no_time_serial_or_local_path():
    distributions.check_cad_worker_sbom(SBOM.read_bytes(), NOTICES)
    document = json.loads(SBOM.read_bytes())
    assert "serialNumber" not in document and "timestamp" not in document["metadata"]
    text = SBOM.read_text(encoding="utf-8")
    for local in ("file:", "/home/", "/tmp/", "/Users/", "C:\\"):
        assert local not in text, local


def test_a_changed_sbom_in_the_wheel_is_refused(tmp_path):
    path = wheel(tmp_path)
    name = f"openphysics_cad_worker-{build_wheel.version()}.dist-info/sboms/openphysics-cad-worker.cyclonedx.json"
    rewrite(path, lambda files: files.update({name: (files[name][0], b"{}")}))
    with pytest.raises(RuntimeError, match="cyclonedx.json differs from the checked-out"):
        distributions.check_cad_worker_wheel(path)


@pytest.mark.parametrize("change, message", [
    (lambda d: d["components"].pop(), "SBOM and notices differ"),
    (lambda d: d["components"].append(dict(d["components"][0], **{"bom-ref": "crate:extra@1.0.0"})), "differ"),
    (lambda d: next(c for c in d["components"] if c.get("purl", "").startswith("pkg:cargo/") and not c.get("group"))
     .update(licenses=[{"expression": "GPL-3.0-only"}]), "other licenses than the notices"),
    (lambda d: next(c for c in d["components"] if c.get("hashes")).pop("hashes"), "no SHA-256"),
    (lambda d: d["metadata"]["properties"][0].update(value="0" * 40), "pinned SolidCraft revision"),
    (lambda d: d["metadata"]["properties"][1].update(value="0" * 40), "pinned SolidCraft revision"),
    (lambda d: d.update(components=[c for c in d["components"] if c.get("group") != "rust-std"]), "differ"),
])
def test_an_sbom_that_does_not_match_the_notices_or_the_pins_is_refused(change, message):
    with pytest.raises(RuntimeError, match=message):
        distributions.check_cad_worker_sbom(changed_sbom(change), NOTICES)
