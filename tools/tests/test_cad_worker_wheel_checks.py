# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""tools/check_distributions.py's check of the CAD worker wheel, on wheels tools/studio_cad/build_wheel.py
writes around a stand-in executable (only its first bytes matter to the check)."""

import base64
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
                              for n in ("LICENSE", "NOTICE", "THIRD_PARTY_NOTICES"))}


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
