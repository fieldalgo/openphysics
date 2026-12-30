# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Tests for the --shard parts of tools/run_installed_tests.py.

The eight installed-test jobs must together run every test file under tests/
once, a large one by test, and each part's result check must require results from
its own files and tests only.
"""

import importlib.util
import json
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


def units_of(parts):
    """The files of the parts, sorted; a split file once if the parts have each of its units exactly once."""
    shards, whole, split, units = installed.load_shards(), [], {}, []
    for files, _, _, kept in parts:
        assert set(kept) <= set(files)
        whole += [file for file in files if file not in kept]
        for file, (how, mine) in kept.items():
            assert mine and split.setdefault(file, how) == how
            units += mine
    assert sorted(units) == sorted(unit for file, how in split.items() for unit in shards._file_units(file, how))
    return sorted(whole + list(split))


def test_the_parts_of_the_checkout_cover_every_test_file_once():
    tests = ROOT / "tests"
    every = [p.relative_to(ROOT).as_posix() for p in installed.collected_files(tests)]
    parts = [installed.shard_files(tests, f"{k}/8") for k in range(1, 9)]
    assert units_of(parts) == sorted(every)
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
    parts = [installed.shard_files(tests, f"{k}/84", 2) for k in range(1, 85)]
    assert units_of(parts) == sorted(every)
    # by the table the runners end within a minute of each other, but for one whose longer share is a single unit
    # (one test of the viscoelastic contraction takes longer than an even share): nothing can be moved off that one
    level, single_unit = [], []
    for n in range(0, 84, 3):
        longer = max(parts[n + 1], parts[n + 2], key=lambda part: part[1])
        (single_unit if len(longer[0]) == 1 and not longer[3] else level).append(parts[n][1] + longer[1])
    assert len(level) >= 14 and max(level) - min(level) < 60
    assert all(end >= min(level) for end in single_unit)
    parts = [part[0] for part in parts]
    alone, single = installed.load_shards().load_memory_files()
    assert set(sum(parts[::3], [])) == alone & set(every) and not single & set(sum(parts[2::3], []))


def test_without_the_slow_tests_every_other_test_still_has_one_part():
    tests, shards = ROOT / "tests", installed.load_shards()
    every = [p.relative_to(ROOT).as_posix() for p in installed.collected_files(tests)]
    parts = [installed.shard_files(tests, f"{k}/36", 2, without_slow=True) for k in range(1, 37)]
    assert units_of(parts) == sorted(every)
    slow = {file for file in installed.slow_tests() if file in every}
    assert slow and slow <= {file for part in parts for file in part[3]}       # the results of each are counted
    ends = [parts[n][1] + max(parts[n + 1][1], parts[n + 2][1]) for n in range(0, 36, 3)]
    assert max(ends) < 0.5 * sum(shards.load_durations().get(file, 0) for file in every) / 24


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


def test_the_tests_of_a_split_file_run_in_one_part_each(tmp_path):
    """The plugin beside the installed packages, with the plans of three parts, one of which has only the empty rest."""
    (tmp_path / "suite" / "tests").mkdir(parents=True)
    (tmp_path / "suite" / "pyproject.toml").write_text("[tool.pytest.ini_options]\ntestpaths = ['tests']\n", encoding="utf-8")
    (tmp_path / "suite" / "tests" / "test_big.py").write_text(
        "import pytest\n@pytest.mark.parametrize('n', [1, 2])\ndef test_long(n):\n    pass\ndef test_other():\n    pass\n", encoding="utf-8")
    (tmp_path / "suite" / "tests" / "test_small.py").write_text("def test_small():\n    pass\n", encoding="utf-8")
    (tmp_path / "keep_units.py").write_text(installed.KEEP_UNITS, encoding="utf-8")
    big, tests = "tests/test_big.py", tmp_path / "suite" / "tests"
    listed = {f"{big}::{name}": f"{big}::{name}" for name in ("test_long[1]", "test_long[2]", "test_other")}

    def run(name, units, *files, how=(listed, [], 1), left_out=()):
        plan, report = installed.write_plan(tmp_path / name, {big: (how, units)}, left_out), tmp_path / f"{name}.xml"
        done = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", "-p", "keep_units", f"--split-plan={plan}",
                               f"--junitxml={report}", big, *files], cwd=tmp_path / "suite", capture_output=True, text=True,
                              env={**os.environ, "PYTHONPATH": str(tmp_path)})
        kept = json.loads((plan / "kept.json").read_text(encoding="utf-8")) if (plan / "kept.json").exists() else None
        return done, report, kept
    done, report, kept = run("a", [f"{big}::test_long[1]", f"{big}::test_other"], "tests/test_small.py")
    assert done.returncode == 0 and kept == {big: [f"{big}::test_long[1]", f"{big}::test_other"]}, done.stdout
    assert installed.check_results(report, tests, [big, "tests/test_small.py"], kept) == 3
    with pytest.raises(RuntimeError, match="2 tests with results, 3 assigned"):
        installed.check_results(report, tests, [big, "tests/test_small.py"], {big: sorted(listed)})
    done, report, kept = run("b", [big])                    # every test has a part of its own
    assert done.returncode == 0 and kept == {big: []} and installed.check_results(report, tests, [big], kept) == 0, done.stdout
    with pytest.raises(RuntimeError, match="no test results"):
        installed.check_results(report, tests, [big])
    done, report, kept = run("c", [f"{big}::test_long[2]"], how=({f"{big}::test_long[2]": f"{big}::test_long[2]"}, [], 1))
    assert done.returncode == 0 and kept == {big: [f"{big}::test_long[2]"]}
    # without the slow tests: the rest of the file, and a file with none left
    done, report, kept = run("d", [big], "tests/test_small.py", how=({}, [], 1), left_out=[f"{big}::test_long[1]", f"{big}::test_long[2]"])
    assert done.returncode == 0 and kept == {big: [f"{big}::test_other"]} and "2 slow tests of these files left out" in done.stdout
    assert installed.check_results(report, tests, [big, "tests/test_small.py"], kept) == 2
    done, report, kept = run("e", [big], how=({}, [], 1), left_out=list(listed))
    assert done.returncode == 0 and kept == {big: []} and installed.check_results(report, tests, [big], kept) == 0


def test_the_plan_of_every_split_file_of_the_checkout_reads_back_the_same(tmp_path):
    shards = installed.load_shards()
    slow = shards.load_slow_tests()[0]
    for number in range(1, 9):
        _, _, _, kept = installed.shard_files(ROOT / "tests", f"{number}/8")
        read = json.loads((installed.write_plan(tmp_path / str(number), kept) / "plan.json").read_text(encoding="utf-8"))
        assert set(read) == set(kept)
        for file, (how, units) in kept.items():
            assert read[file][1] == units and shards._file_units(file, read[file][0]) == shards._file_units(file, how)
            for test in [name for name in slow if name.split("::")[0] == file] + [f"{file}::test_not_listed[a-1]"]:
                assert shards.unit_of(test, {file: read[file][0]}) == shards.unit_of(test, {file: how})


def test_meshlooms_wheel_is_kept_for_the_same_sources_only(tmp_path):
    kept, built = tmp_path / "kept", tmp_path / "built"
    built.mkdir()
    for name in ("meshloom-1.tar.gz", "meshloom-1-cp312-abi3-linux_x86_64.whl", "galerkin-1.tar.gz"):
        (built / name).write_text(name, encoding="utf-8")
    assert not installed.take_kept(kept, tmp_path / "none", "a")               # nothing kept yet
    installed.keep(kept, built, "")                                            # a changed checkout keeps nothing
    assert not kept.exists()
    installed.keep(kept, built, "a")
    assert sorted(file.name for file in kept.iterdir()) == ["meshloom-1-cp312-abi3-linux_x86_64.whl", "meshloom-1.tar.gz",
                                                            "sources.sha256"]
    for sources in ("b", ""):
        assert not installed.take_kept(kept, tmp_path / "none", sources)
    assert not (tmp_path / "none").exists()
    assert installed.take_kept(kept, tmp_path / "dist", "a")
    assert {file.name: file.read_text(encoding="utf-8") for file in (tmp_path / "dist").iterdir()} == {
        name: name for name in ("meshloom-1.tar.gz", "meshloom-1-cp312-abi3-linux_x86_64.whl")}
    (kept / "meshloom-1.tar.gz").unlink()                                      # half a pair is not used
    assert not installed.take_kept(kept, tmp_path / "again", "a")
    assert re.fullmatch("[0-9a-f]{64}|", installed.meshloom_sources())


def metadata_of(package):
    """A package's METADATA as its wheel declares Provides-Extra and Requires-Dist, from its pyproject.toml."""
    from email.message import Message
    project = tomllib.loads((ROOT / "packages" / package / "pyproject.toml").read_text(encoding="utf-8"))["project"]
    message = Message()
    for text in project.get("dependencies", []):
        message["Requires-Dist"] = text
    for extra, requirements in project.get("optional-dependencies", {}).items():
        message["Provides-Extra"] = extra
        for text in requirements:
            marker = text.split(";", 1)
            joined = f"({marker[1].strip()}) and extra == \"{extra}\"" if len(marker) > 1 else f'extra == "{extra}"'
            message["Requires-Dist"] = f"{marker[0].strip()}; {joined}"
    return message


def test_only_the_cad_extra_is_left_out_for_want_of_the_cad_worker():
    # The run builds the nine packages, not the CAD worker; openphysics[cad] is installed by the release's full
    # install instead. No other extra may be left out, so none drops silently.
    left = {package: installed.extras_needing_absent(metadata_of(package), installed.distributions.PACKAGES)
            for package in installed.distributions.PACKAGES}
    assert {package: extras for package, extras in left.items() if extras} == {
        "openphysics": {"cad": ["openphysics-cad-worker"]}}
    full = (*installed.distributions.PACKAGES, installed.distributions.CAD_WORKER)
    assert installed.extras_needing_absent(metadata_of("openphysics"), full) == {}
