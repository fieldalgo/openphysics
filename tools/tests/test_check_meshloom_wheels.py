# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""tools/check_meshloom_wheels.py's rules on fixtures without real wheels: the SHA-256 check, the choice of the
meshloom wheel for an interpreter, and the JUnit rules (no failure, no skip under tests/meshloom, every test file
with results)."""
import hashlib
import importlib.util
from pathlib import Path

import pytest
from packaging.tags import Tag

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location("check_meshloom_wheels", ROOT / "tools" / "check_meshloom_wheels.py")
tool = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tool)

NAMES = ("galerkin", "galerkin_refsol", "meshine", "gmshio", "physmat", "simcase", "sipi", "openphysics")
PLATFORMS = ("manylinux_2_17_x86_64", "manylinux_2_17_aarch64", "macosx_11_0_x86_64", "macosx_11_0_arm64",
             "win_amd64")


def dist(tmp_path):
    for name in NAMES:
        (tmp_path / f"{name}-0.0.2-py3-none-any.whl").write_bytes(name.encode())
    for p in PLATFORMS:
        (tmp_path / f"meshloom-0.0.2-cp312-abi3-{p}.whl").write_bytes(p.encode())
    (tmp_path / "meshloom-0.0.2.tar.gz").write_bytes(b"sdist")
    sums = "".join(f"{hashlib.sha256(f.read_bytes()).hexdigest()}  {f.name}\n" for f in sorted(tmp_path.iterdir()))
    (tmp_path / "SHA256SUMS").write_text(sums, encoding="utf-8")
    return tmp_path


def test_the_wheel_for_this_interpreter_is_chosen_and_its_sha256_checked(tmp_path):
    d = dist(tmp_path)
    for platform in PLATFORMS:
        supported = [Tag("cp312", "abi3", platform), Tag("py3", "none", "any")]   # as CPython >= 3.12 lists
        version, reqs, chosen = tool.requirements(d, "wheel", supported)
        assert version == "0.0.2" and chosen.name == f"meshloom-0.0.2-cp312-abi3-{platform}.whl"
        assert tool.check_sha256(chosen, tool.read_sha256sums(d / "SHA256SUMS"))
    _, reqs, chosen = tool.requirements(d, "sdist", [Tag("cp312", "abi3", "win_amd64"), Tag("py3", "none", "any")])
    assert chosen.name == "meshloom-0.0.2.tar.gz" and sum(r.startswith("meshloom @ ") for r in reqs) == 1


def test_no_wheel_for_this_interpreter_is_refused(tmp_path):
    with pytest.raises(SystemExit, match="exactly one meshloom wheel"):
        tool.requirements(dist(tmp_path), "wheel", [Tag("cp311", "cp311", "manylinux_2_17_x86_64"),
                                                    Tag("py3", "none", "any")])


def test_a_changed_file_fails_the_sha256_check(tmp_path):
    d = dist(tmp_path)
    wheel = d / "meshloom-0.0.2-cp312-abi3-win_amd64.whl"
    sums = tool.read_sha256sums(d / "SHA256SUMS")
    wheel.write_bytes(b"changed")
    with pytest.raises(SystemExit, match="differs from SHA256SUMS"):
        tool.check_sha256(wheel, sums)


def junit(tmp_path, cases):
    body = "".join(f'<testcase classname="{c}" name="t{i}">{x}</testcase>' for i, (c, x) in enumerate(cases))
    path = tmp_path / "junit.xml"
    path.write_text(f'<testsuites><testsuite>{body}</testsuite></testsuites>', encoding="utf-8")
    suite = tmp_path / "suite"
    for d in tool.TEST_DIRS:
        (suite / d).mkdir(parents=True, exist_ok=True)
    (suite / "tests/meshloom/test_a.py").write_text("", encoding="utf-8")
    (suite / "tests/meshine/test_b.py").write_text("", encoding="utf-8")
    return path, suite


def test_junit_rules(tmp_path):
    ok = [("tests.meshloom.test_a", ""), ("tests.meshine.test_b", "<skipped/>")]
    path, suite = junit(tmp_path, ok)
    assert tool.check_junit(path, suite) == (1, ["tests.meshine.test_b::t1"])
    for cases, message in (
            ([("tests.meshloom.test_a", "<skipped/>"), ("tests.meshine.test_b", "")], "tests/meshloom were skipped"),
            ([("tests.meshloom.test_a", "<failure/>"), ("tests.meshine.test_b", "")], "failed or errored"),
            ([("tests.meshloom.test_a", "")], "no results")):
        path, suite = junit(tmp_path, cases)
        with pytest.raises(SystemExit, match=message):
            tool.check_junit(path, suite)


def test_a_file_of_slow_tests_only_needs_no_results(tmp_path):
    path, suite = junit(tmp_path, [("tests.meshloom.test_a", "")])
    with pytest.raises(SystemExit, match="no results"):
        tool.check_junit(path, suite)
    assert tool.check_junit(path, suite, selected={"tests/meshloom/test_a.py"}) == (1, [])


def test_a_module_skipped_at_import_counts_as_a_skip(tmp_path):
    path, suite = junit(tmp_path, [("", "<skipped/>"), ("tests.meshine.test_b", "")])
    text = path.read_text(encoding="utf-8").replace('name="t0"', 'name="tests.meshloom.test_a"')
    path.write_text(text, encoding="utf-8")
    with pytest.raises(SystemExit, match="tests/meshloom were skipped"):
        tool.check_junit(path, suite, selected={"tests/meshine/test_b.py"})
