# Copyright 2027 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

import importlib.util
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
_spec = importlib.util.spec_from_file_location("platform_known_failures", ROOT / "tools" / "platform_known_failures.py")
known = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = known  # dataclasses look their module up
_spec.loader.exec_module(known)

PAGE = """# macOS and Windows test results

| Test | Platform | Registered criterion | Measured there | Linux | Verdict |
|---|---|---|---|---|---|
| `tests/galerkin/test_a.py::test_rounding` | macOS | 1e-12 | 2e-12 | 1e-13 | registered, not met (macOS) |
| `tests/galerkin/test_a.py::test_both` | macOS, Windows | equal | differs | equal | registered, not met (macOS, Windows) |
| `tools/tests/test_examples_smoke.py::test_example_runs[simcase/busbar_losses.py]` | macOS | 900 s | above | 232 s | registered, not met (macOS) |
| `tests/simcase/test_b.py::test_holds_now` | Windows | x | y | z | registered, not met (Windows) |
"""


def _case(classname, name, outcome=""):
    inner = {"failure": '<failure message="assert"/>', "error": '<error message="boom"/>',
             "skipped": '<skipped message="no"/>'}.get(outcome, "")
    return f'<testcase classname="{classname}" name="{name}" time="1">{inner}</testcase>'


def _part(root, os_name, part, cases):
    directory = root / f"platform-tests-{os_name}-{part}-of-8"
    directory.mkdir()
    (directory / f"platform-tests-{part}.xml").write_text(
        f'<?xml version="1.0"?><testsuites><testsuite name="pytest">{"".join(cases)}</testsuite></testsuites>',
        encoding="utf-8")


def _run(tmp_path, parts):
    page = tmp_path / "page.md"
    page.write_text(PAGE, encoding="utf-8")
    artifacts = tmp_path / "artifacts"
    artifacts.mkdir()
    for os_name, part, cases in parts:
        _part(artifacts, os_name, part, cases)
    return known.summary(known.collect(artifacts), known.recorded(page))


def _all_parts(os_name, cases_of_part_1):
    return [(os_name, 1, cases_of_part_1)] + [(os_name, k, [_case("tests.x", "test_ok")]) for k in range(2, 9)]


def test_recorded_and_new_failures_are_counted_with_their_names(tmp_path):
    text, new = _run(tmp_path, _all_parts("macos-15", [
        _case("tests.galerkin.test_a", "test_rounding[cartesian]", "failure"),
        _case("tests.galerkin.test_a", "test_both", "error"),
        _case("tests.galerkin.test_c", "test_fresh", "failure"),
    ]) + _all_parts("windows-2022", []))
    assert "### macOS: new failures 1 / already recorded 2" in text
    assert "- new: `tests.galerkin.test_c.test_fresh`" in text
    assert "- already recorded: `tests.galerkin.test_a.test_rounding[cartesian]`" in text
    assert "### Windows: new failures 0 / already recorded 0" in text
    assert new


def test_a_row_is_recorded_only_for_its_platforms(tmp_path):
    text, new = _run(tmp_path, _all_parts("windows-2022", [
        _case("tests.galerkin.test_a", "test_rounding", "failure")]) + _all_parts("macos-15", []))
    assert "### Windows: new failures 1 / already recorded 0" in text
    assert new


def test_a_row_with_a_parameter_covers_that_parameter_only(tmp_path):
    text, _ = _run(tmp_path, _all_parts("macos-15", [
        _case("tools.tests.test_examples_smoke", "test_example_runs[simcase/busbar_losses.py]", "failure"),
        _case("tools.tests.test_examples_smoke", "test_example_runs[simcase/other.py]", "failure"),
    ]) + _all_parts("windows-2022", []))
    assert "### macOS: new failures 1 / already recorded 1" in text
    assert "- new: `tools.tests.test_examples_smoke.test_example_runs[simcase/other.py]`" in text


def test_only_recorded_failures_are_not_new_but_are_still_listed(tmp_path):
    text, new = _run(tmp_path, _all_parts("macos-15", [
        _case("tests.galerkin.test_a", "test_both", "failure")]) + _all_parts("windows-2022", [
        _case("tests.galerkin.test_a", "test_both", "failure")]))
    assert "### macOS: new failures 0 / already recorded 1" in text
    assert "a recorded failure is still a failure" in text
    assert not new


def test_a_part_without_a_result_is_named_and_is_new(tmp_path):
    parts = [p for p in _all_parts("macos-15", []) if p[1] != 4] + _all_parts("windows-2022", [])
    text, new = _run(tmp_path, parts)
    assert "- parts without a result (not counted): 4 of 8" in text
    assert new


def test_a_recorded_test_that_passed_is_named(tmp_path):
    text, _ = _run(tmp_path, _all_parts("windows-2022", [
        _case("tests.simcase.test_b", "test_holds_now")]) + _all_parts("macos-15", []))
    assert "- recorded, passed in this run: `tests/simcase/test_b.py::test_holds_now`" in text


def test_a_skipped_recorded_test_is_not_said_to_pass(tmp_path):
    text, _ = _run(tmp_path, _all_parts("windows-2022", [
        _case("tests.simcase.test_b", "test_holds_now", "skipped")]) + _all_parts("macos-15", []))
    assert "recorded, passed in this run" not in text


def test_every_row_of_the_page_is_read():
    rows = known.recorded()
    table = [line for line in known.PAGE.read_text(encoding="utf-8").splitlines() if line.startswith("| `")]
    assert len(rows) == len(table) > 0
    assert all(set(r.platforms) <= {"macOS", "Windows"} for r in rows)
    assert all("::" in r.test for r in rows)
