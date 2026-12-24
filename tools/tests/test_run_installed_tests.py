# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Tests for the --shard parts of tools/run_installed_tests.py.

The eight installed-test jobs must together run every test file under tests/
once, and each part's result check must require results from its own files
only.
"""

import importlib.util
import os
import re
import subprocess
import sys
import time
import tomllib
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools"))
_spec = importlib.util.spec_from_file_location("run_installed_tests", ROOT / "tools" / "run_installed_tests.py")
installed = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(installed)


def junit(path, classnames, skipped=()):
    cases = "".join(f'<testcase classname="{name}" name="test_a" time="0.1"/>' for name in classnames)
    cases += "".join(f'<testcase classname="{name}" name="test_s" time="0"><skipped/></testcase>'
                     for name in skipped)
    path.write_text(f'<testsuites><testsuite name="pytest">{cases}</testsuite></testsuites>',
                    encoding="utf-8")
    return path


def test_the_parts_of_the_checkout_cover_every_test_file_once():
    tests = ROOT / "tests"
    every = [p.relative_to(ROOT).as_posix() for p in installed.collected_files(tests)]
    parts = [installed.shard_files(tests, f"{k}/8") for k in range(1, 9)]
    files = [part[0] for part in parts]
    assert sorted(sum(files, [])) == sorted(every)
    assert all(part[2] == every for part in parts)
    estimates = [part[1] for part in parts]
    assert max(estimates) - min(estimates) <= max(installed.load_shards().load_durations().values())


def test_shard_files_names_files_relative_to_the_suite(tmp_path):
    for name in ("tests/a/test_one.py", "tests/test_two.py", "tests/b/three_test.py"):
        (tmp_path / name).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / name).write_text("", encoding="utf-8")
    parts = [installed.shard_files(tmp_path / "tests", f"{k}/3")[0] for k in (1, 2, 3)]
    assert sorted(sum(parts, [])) == ["tests/a/test_one.py", "tests/b/three_test.py", "tests/test_two.py"]
    with pytest.raises(RuntimeError, match="no test files"):
        installed.shard_files(tmp_path / "tests", "4/4")


def test_a_part_needs_results_from_its_own_files_only(tmp_path):
    tests = tmp_path / "tests"
    for name in ("test_one.py", "test_two.py"):
        (tests / name).parent.mkdir(parents=True, exist_ok=True)
        (tests / name).write_text("", encoding="utf-8")
    report = junit(tmp_path / "part.xml", ["tests.test_one"])
    assert installed.check_results(report, tests, ["tests/test_one.py"]) == 1
    with pytest.raises(RuntimeError, match="no results: \\['tests/test_two.py'\\]"):
        installed.check_results(report, tests)
    with pytest.raises(RuntimeError, match="no results: \\['tests/test_two.py'\\]"):
        installed.check_results(report, tests, ["tests/test_one.py", "tests/test_two.py"])
    with pytest.raises(RuntimeError, match="skipped or xfailed"):
        installed.check_results(junit(tmp_path / "skip.xml", ["tests.test_one"], ["tests.test_one"]),
                                tests, ["tests/test_one.py"])


def test_a_bad_shard_is_refused_before_anything_is_built(tmp_path):
    result = subprocess.run([sys.executable, str(ROOT / "tools" / "run_installed_tests.py"),
                             "--output", str(tmp_path / "out"), "--shard", "5/4"],
                            capture_output=True, text=True, encoding="utf-8", timeout=60)
    assert result.returncode == 2
    assert "--shard" in result.stderr
    assert not (tmp_path / "out").exists()


def test_no_test_reads_a_file_the_suite_leaves_behind():
    """The suite carries tests/, examples/ and docs/; a test that opens a studies/ file passes in the checkout only."""
    tests = Path(__file__).resolve().parents[2] / "tests"
    found = [str(p.relative_to(tests)) for p in sorted(tests.rglob("*.py"))
             if re.search(r"""/\s*["']studies(["']|/)""", p.read_text(encoding="utf-8"))]
    assert found == []


def test_no_python_test_runs_a_page_module_from_the_source_tree():
    """A .mjs runner that a test_*.py file starts gets the installed package's static folder as an argument."""
    tests = Path(__file__).resolve().parents[2] / "tests"
    python = "\n".join(p.read_text(encoding="utf-8") for p in sorted(tests.rglob("*.py")))
    found = [p.name for p in sorted(tests.rglob("*.mjs"))
             if f'"{p.name}"' in python and re.search(r"""\.\./packages/|["']packages["']""", p.read_text(encoding="utf-8"))]
    assert found == []


def test_every_module_a_test_may_skip_on_is_installed():
    """A test that skips without an optional module passes in the source environment, which pins everything, and
    fails the installed run, which has the packages' extras and the TEST_ONLY pins alone."""
    declared = set()
    for project in sorted((ROOT / "packages").glob("*/pyproject.toml")):
        data = tomllib.loads(project.read_text(encoding="utf-8"))["project"]
        for requirement in [data["name"], *data.get("dependencies", []),
                            *(r for extra in data.get("optional-dependencies", {}).values() for r in extra)]:
            declared.add(re.match(r"[A-Za-z0-9._-]+", requirement)[0].lower().replace("_", "-"))
    declared |= {pin.split("==")[0] for pin in installed.test_only_pins()}
    # the import name differs, or the module comes with torch
    provided = {"refsol": "galerkin-refsol", "skfem": "scikit-fem", "sympy": "torch", "mpmath": "torch"}
    text = "\n".join(p.read_text(encoding="utf-8") for p in sorted((ROOT / "tests").rglob("*.py")))
    modules = {name.split(".")[0] for name in re.findall(r"""importorskip\(\s*["']([\w.]+)""", text)}
    assert "wavebit" in modules
    missing = {m for m in modules - set(sys.stdlib_module_names) if provided.get(m, m) not in declared}
    assert not missing, f"add an extra, or a pin to TEST_ONLY in tools/run_installed_tests.py: {sorted(missing)}"


def test_two_processes_per_part_still_cover_every_file_once():
    tests = ROOT / "tests"
    every = [p.relative_to(ROOT).as_posix() for p in installed.collected_files(tests)]
    parts = [installed.shard_files(tests, f"{k}/84", 2)[0] for k in range(1, 85)]
    assert sorted(sum(parts, [])) == sorted(every)
    alone, single = installed.load_shards().load_memory_files()
    assert set(sum(parts[::3], [])) == alone & set(every) and not single & set(sum(parts[2::3], []))


def test_commands_run_at_once_to_their_end_and_a_failure_of_any_raises(tmp_path, capfd):
    wait = ("import pathlib, sys, time\nhere = pathlib.Path(sys.argv[1])\n(here / sys.argv[2]).touch()\n"
            "for _ in range(200):\n    if len(list(here.glob('go-*'))) == 2: break\n    time.sleep(0.05)\n"
            "else: sys.exit(9)\nprint('ran', sys.argv[2])\nsys.exit(int(sys.argv[3]))")

    def run(label, first, second):
        folder = tmp_path / label
        folder.mkdir()
        installed.run_at_once([[sys.executable, "-c", wait, folder, "go-1", first],
                               [sys.executable, "-c", wait, folder, "go-2", second]], tmp_path, cwd=tmp_path, env=None)

    run("good", 0, 0)
    out = capfd.readouterr().out
    assert "ran go-1" in out and "ran go-2" in out
    for label, first, second, status in (("a", 3, 0, 3), ("b", 0, 4, 4)):
        with pytest.raises(subprocess.CalledProcessError) as caught:
            run(label, first, second)
        assert caught.value.returncode == status
        assert "ran go-1" in (out := capfd.readouterr().out) and "ran go-2" in out


@pytest.mark.skipif(os.name == "nt", reason="process groups and SIGABRT are POSIX; the job runs on Linux")
def test_tests_that_hang_are_stopped_in_time_and_named(tmp_path, capfd):
    # each process hangs in its second test, one of them inside a child process that ignores SIGTERM
    child = "import signal, time; signal.signal(signal.SIGTERM, signal.SIG_IGN); time.sleep(600)"
    bodies = {"test_one.py": "import time\n\ndef hang_here():\n    time.sleep(600)\n\ndef test_quick():\n    pass\n\n"
                             "def test_wrong():\n    assert 6 * 7 == 43\n\n"
                             "def test_first_hang():\n    hang_here()\n",
              "test_two.py": f"import subprocess, sys\n\ndef test_other_hang():\n    subprocess.run([sys.executable, '-c', {child!r}])\n"}
    for name, body in bodies.items():
        (tmp_path / name).write_text(body, encoding="utf-8")
    (tmp_path / "failures_at_once.py").write_text(installed.FAILURES_AT_ONCE, encoding="utf-8")
    commands = [[sys.executable, "-m", "pytest", "-v", "-p", "no:cacheprovider", "-p", "failures_at_once", name] for name in bodies]
    began = time.monotonic()
    with pytest.raises(SystemExit, match="did not end in time"):
        installed.run_at_once(commands, tmp_path, cwd=tmp_path, env=dict(os.environ, PYTHONPATH=str(tmp_path)), until=began + 6)
    assert time.monotonic() - began < 60
    out, err = capfd.readouterr()
    assert "test_one.py::test_quick PASSED" in out and "test_one.py::test_first_hang" in out
    assert "test_one.py::test_wrong failed (call):" in out and "assert (6 * 7) == 43" in out  # though it never came to the end
    assert "The time is up" in out and "test_two.py::test_other_hang" in out
    assert "in hang_here" in out + err  # where it was
    assert not subprocess.run(["pgrep", "-f", "signal.SIG_IGN\\); time.sleep\\(600"], capture_output=True, text=True).stdout
