# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Tests for tools/shards/openphysics_shard.py, the CI source-test shards.

The parts must together run every collected test exactly once, whatever the
order of collection, and a bad --shard must stop the run instead of running
nothing or everything.
"""

import importlib.util
import json
import os
import random
import re
import shutil
import subprocess
import sys
import warnings
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
PLUGIN_DIR = ROOT / "tools" / "shards"
_spec = importlib.util.spec_from_file_location("openphysics_shard", PLUGIN_DIR / "openphysics_shard.py")
shard = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(shard)


@pytest.mark.parametrize("text, expected", [("1/1", (1, 1)), ("2/4", (2, 4)), ("4/4", (4, 4))])
def test_parse_shard_accepts_k_of_n(text, expected):
    assert shard.parse_shard(text) == expected


@pytest.mark.parametrize("text", ["0/4", "5/4", "1/0", "-1/4", "4", "a/b", "1/2/3", ""])
def test_parse_shard_refuses_other_forms(text):
    with pytest.raises(ValueError, match="--shard"):
        shard.parse_shard(text)


def test_every_file_goes_to_exactly_one_part_whatever_the_order():
    seconds = {f"tests/t{i}.py": float((i * 37) % 23 + 1) for i in range(40)}
    files = list(seconds) + ["tests/new_a.py", "tests/new_b.py"]
    plan = shard.assign(files, seconds, 4)
    assert set(plan) == set(files) and set(plan.values()) == {0, 1, 2, 3}
    for seed in range(5):
        shuffled = files[:]
        random.Random(seed).shuffle(shuffled)
        assert shard.assign(shuffled, seconds, 4) == plan
    assert set(shard.assign(files, seconds, 1).values()) == {0}


def test_a_file_missing_from_the_table_counts_as_the_median():
    seconds = {"a.py": 10.0, "b.py": 2.0, "c.py": 4.0}
    # d is not in the table and counts as the median, 4 s. Largest first, names breaking
    # ties: a (10) to part 0; c (4) to part 1; d (4) to part 1 (4 < 10); b (2) to part 1 (8 < 10).
    assert shard.assign(["a.py", "b.py", "c.py", "d.py"], seconds, 2) == {
        "a.py": 0, "c.py": 1, "d.py": 1, "b.py": 1}
    # With d at 20 s in the table it goes first instead.
    assert shard.assign(["a.py", "b.py", "c.py", "d.py"], dict(seconds, **{"d.py": 20.0}), 2) == {
        "d.py": 0, "a.py": 1, "c.py": 1, "b.py": 1}


@pytest.mark.parametrize("parts", [4, 8])
def test_the_stored_table_balances_the_parts(parts):
    seconds = shard.load_durations()
    plan = shard.assign(list(seconds), seconds, parts)
    load = [sum(seconds[f] for f, i in plan.items() if i == part) for part in range(parts)]
    # Greedy largest-first: no part exceeds the even share by more than the largest file.
    assert max(load) <= sum(load) / parts + max(seconds.values())
    assert all(value > 0 for value in load)


def test_no_file_is_much_longer_than_a_part_of_the_suite():
    # CI assigns whole files (twenty-eight parts on main, eighteen in python-full-suite.yml), so a
    # file far above an eighteenth of the suite would set the run's floor; split such a file instead.
    seconds = shard.load_durations()
    part = sum(seconds.values()) / 18
    assert max(seconds.values()) <= 1.1 * part, max(seconds, key=seconds.get)


def test_the_stored_table_names_existing_test_files():
    data = shard.read_table(shard.DURATIONS)
    missing = [name for name in data["seconds"] if not (ROOT / name).is_file()]
    # A removed file only wastes its estimate; keep the table current when it grows stale.
    assert len(missing) <= len(data["seconds"]) // 10, missing


def collect(tree, *args):
    env = dict(os.environ, PYTHONPATH=str(PLUGIN_DIR))
    return subprocess.run(
        [sys.executable, "-m", "pytest", "--collect-only", "-q", "-p", "no:cacheprovider",
         "-p", "openphysics_shard", *args],
        cwd=tree, env=env, capture_output=True, text=True, encoding="utf-8", timeout=120)


def node_ids(output):
    ids = []
    for line in output.splitlines():
        if not line.strip():
            break
        if "::" in line:
            ids.append(line)
    return ids


@pytest.fixture
def small_suite(tmp_path):
    (tmp_path / "pytest.ini").write_text("[pytest]\n", encoding="utf-8")
    for name, count in [("test_one.py", 3), ("test_two.py", 1), ("sub/test_three.py", 2)]:
        path = tmp_path / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("".join(f"def test_{i}():\n    pass\n" for i in range(count)), encoding="utf-8")
    return tmp_path


def test_parts_of_a_real_collection_add_up_to_the_whole(small_suite):
    whole = collect(small_suite)
    assert whole.returncode == 0, whole.stdout + whole.stderr
    every = node_ids(whole.stdout)
    assert len(every) == 6
    parts = []
    for k in (1, 2, 3):
        result = collect(small_suite, "--shard", f"{k}/3")
        assert result.returncode in (0, 5), result.stdout + result.stderr
        parts.append(node_ids(result.stdout))
        assert f"shard {k}/3:" in result.stdout
    assert sorted(sum(parts, [])) == sorted(every)
    files = [{node.split("::")[0] for node in part} for part in parts]
    assert sum(len(f) for f in files) == 3


def test_a_whole_suite_run_imports_only_its_own_files(small_suite):
    # With testpaths and no path on the command line, a part does not import the files of the others.
    # A test file only the suite's own python_files names is not lost: the first part runs it.
    (small_suite / "pytest.ini").write_text("[pytest]\ntestpaths = sub top\npython_files = test_*.py check_*.py\n",
                                            encoding="utf-8")
    (small_suite / "top").mkdir()
    for name in ("top/test_a.py", "top/test_b.py", "top/check_c.py"):
        (small_suite / name).write_text(
            f"import pathlib\npathlib.Path(__file__ + '.imported').touch()\ndef test_{name[4:-3]}():\n    pass\n",
            encoding="utf-8")
    every = node_ids(collect(small_suite).stdout)
    assert len(every) == 5
    parts = []
    for k in (1, 2, 3):
        for mark in small_suite.rglob("*.imported"):
            mark.unlink()
        result = collect(small_suite, "--shard", f"{k}/3")
        assert result.returncode == 0, result.stdout + result.stderr
        parts.append(node_ids(result.stdout))
        imported = {mark.name[:-len(".imported")] for mark in small_suite.rglob("*.imported")} - {"check_c.py"}
        assert imported == {node.split("::")[0].split("/")[-1] for node in parts[-1]} - {"check_c.py", "test_three.py"}
    assert sorted(sum(parts, [])) == sorted(every)
    assert "top/check_c.py::test_check_c" in parts[0]


def test_a_bad_shard_stops_the_run(small_suite):
    result = collect(small_suite, "--shard", "4/3")
    assert result.returncode == 4  # pytest's usage error
    assert "--shard" in result.stderr


def fast_suite(tree):
    """A copy of the plugin whose list leaves out test_one.py::test_1 and all of test_two.py."""
    plugin = tree / "plugin"
    plugin.mkdir()
    for name in ("openphysics_shard.py", "durations.json", "split_files.json"):
        (plugin / name).write_bytes((PLUGIN_DIR / name).read_bytes())
    (plugin / "slow_tests.json").write_text(json.dumps({
        "source": "test", "limit_seconds": 60, "tests": {"test_one.py::test_1": 90, "test_two.py::test_0": 70},
        "other_tests_seconds": {"test_one.py": 1.0, "test_two.py": 0.0}}), encoding="utf-8")
    return plugin


def collect_fast(tree, plugin, *args):
    env = dict(os.environ, PYTHONPATH=str(plugin))
    return subprocess.run(
        [sys.executable, "-m", "pytest", "--collect-only", "-q", "-p", "no:cacheprovider",
         "-p", "openphysics_shard", *args, "--ignore", str(plugin)],
        cwd=tree, env=env, capture_output=True, text=True, encoding="utf-8", timeout=120)


def test_fast_leaves_out_the_listed_tests_only(small_suite):
    plugin = fast_suite(small_suite)
    every = node_ids(collect_fast(small_suite, plugin).stdout)
    result = collect_fast(small_suite, plugin, "--fast")
    left_out = {"test_one.py::test_1", "test_two.py::test_0"}
    assert len(every) == 6 and set(node_ids(result.stdout)) == set(every) - left_out
    assert "fast: 2 tests" in result.stdout
    # The parts of the fast tier add up to the fast tier.
    parts = [node_ids(collect_fast(small_suite, plugin, "--fast", "--shard", f"{k}/3").stdout) for k in (1, 2, 3)]
    assert sorted(sum(parts, [])) == sorted(set(every) - left_out)


def test_files_with_no_time_left_do_not_pile_up_in_one_part(small_suite):
    # Greedy assignment gives every file of zero seconds to the one part with the least time: on
    # 2026-12-23 one of thirty-six parts got 162 files that way.
    plugin = fast_suite(small_suite)
    names = [f"test_file_{i}.py" for i in range(6)]
    for name in names:
        (small_suite / name).write_text("def test_slow():\n    pass\ndef test_rest():\n    pass\n", encoding="utf-8")
    (plugin / "slow_tests.json").write_text(json.dumps({
        "source": "test", "limit_seconds": 60, "tests": {f"{name}::test_slow": 90 for name in names},
        "other_tests_seconds": dict.fromkeys(names, 0.0)}), encoding="utf-8")
    parts = [node_ids(collect_fast(small_suite, plugin, *names, "--fast", "--shard", f"{k}/3").stdout)
             for k in (1, 2, 3)]
    assert [len(part) for part in parts] == [2, 2, 2]


def test_a_changed_file_keeps_its_slow_tests(small_suite):
    plugin = fast_suite(small_suite)
    changed = small_suite / "changed.txt"
    changed.write_text("test_one.py\nsrc/module.py\n", encoding="utf-8")
    result = collect_fast(small_suite, plugin, "--fast", f"--changed-files={changed}")
    ids = node_ids(result.stdout)
    assert "test_one.py::test_1" in ids and "test_two.py::test_0" not in ids
    assert "(1 changed test files run in full)" in result.stdout


@pytest.mark.parametrize("args", [("--changed-files=x.txt",), ("--fast", "--changed-files=missing.txt")])
def test_bad_fast_options_stop_the_run(small_suite, args):
    assert collect(small_suite, *args).returncode == 4  # pytest's usage error


def test_a_changed_files_path_outside_the_checkout(small_suite, tmp_path_factory):
    # The workflow keeps the list in the runner's temporary folder. Given as a separate value, pytest
    # took it for a test path and chose a root folder above the checkout, so no listed name matched.
    plugin = fast_suite(small_suite)
    changed = tmp_path_factory.mktemp("runner") / "changed-files.txt"
    changed.write_text("test_one.py\n", encoding="utf-8")
    result = collect_fast(small_suite, plugin, "--shard", "1/1", "--fast", f"--changed-files={changed}")
    ids = node_ids(result.stdout)
    assert len(ids) == 5 and "test_two.py::test_0" not in ids and "fast: 1 tests" in result.stdout
    refused = collect_fast(small_suite, plugin, "--shard", "1/1", "--fast", "--changed-files", str(changed))
    assert refused.returncode == 4 and "--changed-files=PATH" in refused.stderr


def test_fast_without_the_suite_configuration_stops_the_run(small_suite):
    (small_suite / "pytest.ini").unlink()
    result = collect(small_suite, "--fast")
    assert result.returncode == 4 and "configuration file" in result.stderr


def run_part(tmp_path, shard_text, processes, python_lines):
    """.github/actions/source-tests/run.sh as the workflow calls it, with a stand-in for git and for python."""
    if os.name == "nt":
        pytest.skip("the step runs in bash on Linux")
    (tmp_path / "bin").mkdir(exist_ok=True)
    for name, lines in {"git": "echo tests/galerkin/test_stokes3d.py", "python": python_lines}.items():
        path = tmp_path / "bin" / name
        path.write_text(f"#!/bin/bash\n{lines}\n", encoding="utf-8")
        path.chmod(0o755)
    env = dict(os.environ, EVENT="pull_request", RUNNER_TEMP=str(tmp_path), PYTHONPATH=str(PLUGIN_DIR),
               SHARD=shard_text, PROCESSES=str(processes), CAD_WORKER="without", RESULTS=f"{tmp_path}/source-tests-",
               PATH=f"{tmp_path / 'bin'}{os.pathsep}{os.environ['PATH']}")
    return subprocess.run(["bash", str(ROOT / ".github" / "actions" / "source-tests" / "run.sh")], cwd=ROOT, env=env,
                          capture_output=True, text=True, encoding="utf-8", timeout=300)


def test_the_workflow_command_collects_the_fast_tier_of_this_checkout(tmp_path):
    # The part as the workflow runs it, with collection only and three files. The changed one needs the memory to
    # itself and runs in full, alone; the others run in two processes afterwards.
    result = run_part(tmp_path, "1/1", 2, f'exec "{sys.executable}" "$@" --collect-only -p no:cacheprovider '
                      "tests/galerkin/test_stokes3d.py tests/galerkin/test_maxwell3d_p2.py tests/gmshio/test_gmshio_scale.py")
    assert result.returncode == 0, result.stdout[-3000:] + result.stderr[-3000:]
    slow = set(shard.load_slow_tests()[0])
    # each process prints its own list, so node_ids, which reads one, sees the first only
    ids = [line for line in result.stdout.splitlines() if line.startswith("tests/") and "::" in line]
    changed = {name for name in slow if name.startswith("tests/galerkin/test_stokes3d.py::")}
    left_out = {name for name in slow if name.startswith("tests/galerkin/test_maxwell3d_p2.py::")}
    assert changed and changed <= set(ids) and left_out and not left_out & set(ids)
    first, _, others = result.stdout.partition("==== share 2 of 3")
    assert "==== share 1 of 3, alone" in first and "==== share 3 of 3, at the same time as share 2" in others
    assert {line.split("::")[0] for line in first.splitlines() if line.startswith("tests/") and "::" in line} == {
        "tests/galerkin/test_stokes3d.py"}
    assert len(ids) == len(set(ids)) and "tests/gmshio/test_gmshio_scale.py::" in others


def test_a_share_with_only_the_empty_rest_of_a_split_file_succeeds(small_suite):
    """All tests of the file are listed, so each is a unit of its own and the rest of the file holds none."""
    (small_suite / "pytest.ini").write_text("[pytest]\ntestpaths = .\n", encoding="utf-8")
    names = [f"test_one.py::test_{k}" for k in range(3)]
    for name, data in {"slow": {"limit_seconds": 1, "tests": dict.fromkeys(names, 400.0), "other_tests_seconds": {"test_one.py": 0}},
                       "seconds": {"source": "x", "seconds": {"test_one.py": 1300.0, "test_two.py": 1.0, "sub/test_three.py": 1.0}},
                       "split": {"files": {}}, "memory": {"alone_from_mb": 2, "one_at_a_time_from_mb": 1, "peak_mb": {}}}.items():
        (small_suite / f"{name}.json").write_text(json.dumps(data), encoding="utf-8")
    (small_suite / "small_plugin.py").write_text(
        "import pathlib, openphysics_shard as s\nhere = pathlib.Path(__file__).parent\n"
        "for function, name in ((s.load_slow_tests, 'slow'), (s.load_durations, 'seconds'), (s.load_split_files, 'split'),\n"
        "                       (s.load_memory_files, 'memory')):\n"
        "    function.__defaults__ = (here / f'{name}.json',)\n", encoding="utf-8")
    shares = [subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", "-p", "openphysics_shard",
                              "-p", "small_plugin", "--shard", f"{k}/18", "--processes", "2"], cwd=small_suite,
                             capture_output=True, text=True, env=dict(os.environ, PYTHONPATH=f"{PLUGIN_DIR}{os.pathsep}{small_suite}"))
              for k in range(1, 19)]
    assert [share.returncode for share in shares] == [0] * 18, [share.stdout for share in shares if share.returncode]
    assert sum("0 of 3 tests collected" in share.stdout for share in shares) == 1
    assert sum(int(m[1]) for share in shares if (m := re.search(r"(\d+) passed", share.stdout))) == 6


def test_files_that_need_much_memory_run_alone_or_one_at_a_time():
    seconds = {f"t/test_{k}.py": 100.0 - k for k in range(60)}
    alone = {f"t/test_{k}.py" for k in range(0, 60, 9)}
    single = {f"t/test_{k}.py" for k in range(1, 60, 5)} - alone
    units = [*seconds, "t/test_0.py::test_big"]  # every unit of a split file needs what its file needs
    seconds["t/test_0.py::test_big"] = 90.0
    plan = shard.assign_lanes(units, seconds, 4, 2, (alone, single))
    lanes = {unit: lane % 3 for unit, lane in plan.items()}
    assert set(plan) == set(units) and set(plan.values()) <= set(range(12))
    for unit, lane in lanes.items():
        file = unit.split("::")[0]
        assert lane == 0 if file in alone else lane == 1 if file in single else lane in (1, 2)
    load = [sum(seconds[unit] for unit in units if plan[unit] == lane) for lane in range(12)]
    ends = [load[3 * r] + load[3 * r + k] for r in range(4) for k in (1, 2)]
    assert max(ends) - min(ends) <= 100
    assert plan == shard.assign_lanes(units[::-1], seconds, 4, 2, (alone, single))


def test_files_that_share_a_solve_run_in_one_process(tmp_path):
    seconds = {f"t/test_{k}.py": 10.0 for k in range(9)}
    group = ["t/test_1.py", "t/test_4.py", "t/test_7.py"]
    units, joined, stands = shard.join_files(set(seconds), seconds, [group])
    assert units == set(seconds) - set(group[1:]) and joined[group[0]] == 30.0
    assert stands == {"t/test_4.py": "t/test_1.py", "t/test_7.py": "t/test_1.py"}
    # one that needs much memory, or is split or not collected, stays where its own rule puts it
    assert shard.join_files(set(seconds), seconds, [group], {"t/test_1.py"})[2] == {"t/test_7.py": "t/test_4.py"}
    assert shard.join_files(set(seconds) - set(group[1:]), seconds, [group])[2] == {}
    for change in ({"why": ""}, {"files": group[:1]}, {"files": group[::-1]}):
        path = tmp_path / "split.json"
        path.write_text(json.dumps({"files": {}, "same_process": {"g": {"files": group, "why": "x", **change}}}), encoding="utf-8")
        with pytest.raises(ValueError, match="same_process g"):
            shard.load_same_process(path)
    twice = {name: {"files": group, "why": "x"} for name in "ab"}
    path.write_text(json.dumps({"files": {}, "same_process": twice}), encoding="utf-8")
    with pytest.raises(ValueError, match="two same_process groups"):
        shard.load_same_process(path)


def test_the_stored_same_process_groups_name_whole_files_of_the_suite():
    # a file that is split, or has a memory rule of its own, would not stay with the others
    heavy, seconds = set().union(*shard.load_memory_files()), shard.load_durations()
    for group in shard.load_same_process():
        assert all((ROOT / file).is_file() for file in group) and not heavy & set(group)
        assert not shard.split_large_files(set(group), seconds, shard.load_slow_tests()[0], shard.load_split_files(), ROOT)[1]


@pytest.mark.parametrize("processes", [1, 2])
def test_a_same_process_group_runs_in_one_part(tmp_path, processes):
    plugin = split_suite(tmp_path, {})
    group = ["t/test_cached.py", "t/test_fix.py", "t/test_small.py"]
    (plugin / "split_files.json").write_text(json.dumps(
        {"files": {}, "same_process": {"g": {"files": group, "why": "x"}}}), encoding="utf-8")
    (plugin / "memory_files.json").write_text(json.dumps(
        {"alone_from_mb": 7000, "one_at_a_time_from_mb": 3000, "peak_mb": {}}), encoding="utf-8")
    every = node_ids(collect_fast(tmp_path, plugin).stdout)
    _, parts = split_parts(tmp_path, plugin, 3 * processes, *(("--processes", "2") if processes == 2 else ()))
    assert sorted(sum(parts, [])) == sorted(every)
    assert len({k for k, part in enumerate(parts) for test in part if test.split("::")[0] in group}) == 1


def test_a_group_listed_with_its_shared_work_many_times_does_not_crowd_out_the_others(tmp_path):
    (tmp_path / "t").mkdir()
    (tmp_path / "t/test_a.py").write_text("def test_x():\n    pass\n", encoding="utf-8")
    slow = {"t/test_a.py::test_x": 700.0, "t/test_a.py::test_y": 690.0, "t/test_a.py::test_z": 600.0, "t/test_a.py::test_own": 280.0}
    seconds, split, _ = shard.split_large_files({"t/test_a.py"}, {"t/test_a.py": 1000.0}, slow,
                                                {"t/test_a.py": ([{"test_x", "test_y", "test_z"}], set(), 1)}, tmp_path)
    assert seconds["t/test_a.py::group 0"] == pytest.approx(720.0) and seconds["t/test_a.py::test_own"] == pytest.approx(280.0)
    assert set(split) == {"t/test_a.py"}


def test_the_stored_memory_list_names_files_of_the_suite(tmp_path):
    alone, single = shard.load_memory_files()
    assert alone and single and not alone & single
    assert all((ROOT / file).is_file() for file in alone | single)
    # one of the two processes takes them all, so they may fill it but not more
    table, every = shard.load_durations(), shard.suite_files(ROOT, ["tests", "tools/tests"])
    assert sum(table.get(file, 0) for file in single) <= 0.5 * sum(table.get(file, 0) for file in every - alone)
    data = {"alone_from_mb": 7500, "one_at_a_time_from_mb": 3000, "peak_mb": {"a.py": 3000, "b.py": 7500}}
    path = tmp_path / "memory.json"
    path.write_text(json.dumps(data), encoding="utf-8")
    assert shard.load_memory_files(path) == ({"b.py"}, {"a.py"})
    for peak in ({"b.py": 7500, "a.py": 3000}, {"a.py": 2999}):
        path.write_text(json.dumps({**data, "peak_mb": peak}), encoding="utf-8")
        with pytest.raises(ValueError, match="peak_mb"):
            shard.load_memory_files(path)


def test_the_shares_of_all_runners_run_every_test_once(small_suite):
    """With --processes the shares cover the suite; one without files ends before it collects."""
    (small_suite / "pytest.ini").write_text("[pytest]\ntestpaths = .\n", encoding="utf-8")
    memory = small_suite / "memory.json"
    memory.write_text(json.dumps({"alone_from_mb": 7500, "one_at_a_time_from_mb": 3000,
                                  "peak_mb": {"test_one.py": 8000, "test_two.py": 4000}}), encoding="utf-8")
    (small_suite / "small_plugin.py").write_text(
        f"import openphysics_shard\nopenphysics_shard.load_memory_files.__defaults__ = ({str(memory)!r},)\n",
        encoding="utf-8")
    # only the unmatched name is unknown to the plan: one share that does collect keeps it
    (small_suite / "conftest.py").write_text(
        "import pytest\ndef pytest_collect_file(file_path, parent):\n    if file_path.name == 'other.py':\n"
        "        return pytest.Module.from_parent(parent, path=file_path)\n", encoding="utf-8")
    (small_suite / "other.py").write_text("def test_unknown():\n    pass\n", encoding="utf-8")

    def run(*args):
        return subprocess.run([sys.executable, "-m", "pytest", "--collect-only", "-q", "-p", "no:cacheprovider", "-p",
                               "openphysics_shard", "-p", "small_plugin", *args], cwd=small_suite, capture_output=True,
                              text=True, env=dict(os.environ, PYTHONPATH=f"{PLUGIN_DIR}{os.pathsep}{small_suite}"))

    every = node_ids(run().stdout)
    shares = [run("--shard", f"{k}/6", "--processes", "2") for k in range(1, 7)]
    empty = [share for share in shares if "the plan has no file for this share" in share.stdout + share.stderr]
    ids = [[] if share in empty else node_ids(share.stdout) for share in shares]
    assert len(every) == 7 and sorted(sum(ids, [])) == sorted(every)
    alone = [k for k in (0, 3) if ids[k]]
    assert len(alone) == 1 and {name.split("::")[0] for name in ids[alone[0]]} == {"test_one.py"}
    assert empty and len(empty) == ids.count([]) and all(share.returncode == 0 for share in shares)
    assert "needs a number of parts" in run("--shard", "1/4", "--processes", "2").stderr


def test_a_slow_test_missing_from_the_list_is_named_with_the_command(small_suite, tmp_path):
    (small_suite / "test_new.py").write_text(
        "import time\ndef test_slow():\n    time.sleep(0.3)\ndef test_quick():\n    pass\n", encoding="utf-8")
    (small_suite / "test_changed.py").write_text(
        "import time\ndef test_slow():\n    time.sleep(0.3)\ndef test_listed():\n    time.sleep(0.3)\n", encoding="utf-8")
    listing, changed, summary = small_suite / "slow.json", small_suite / "changed.txt", small_suite / "summary.md"
    listing.write_text(json.dumps({"limit_seconds": 0.1, "tests": {"test_changed.py::test_listed": 0.3},
                                   "other_tests_seconds": {"test_changed.py": 0.0}}), encoding="utf-8")
    changed.write_text("test_changed.py\n", encoding="utf-8")
    (small_suite / "small_plugin.py").write_text(
        f"import pathlib, openphysics_shard as s\ns.SLOW_TESTS = pathlib.Path({str(listing)!r})\n"
        "s.load_slow_tests.__defaults__ = (s.SLOW_TESTS,)\n", encoding="utf-8")

    def run(*args):
        env = dict(os.environ, PYTHONPATH=f"{PLUGIN_DIR}{os.pathsep}{small_suite}", GITHUB_STEP_SUMMARY=str(summary),
                   GITHUB_RUN_ID="123")
        return subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", "-p", "openphysics_shard",
                               "-p", "small_plugin", *args], cwd=small_suite, env=env, capture_output=True, text=True)

    done = run("--fast", f"--changed-files={changed}")
    assert done.returncode == 0, done.stdout + done.stderr
    for text in (done.stdout, summary.read_text(encoding="utf-8")):
        assert "test_new.py::test_slow" in text and "refresh_from_runs.py 123" in text
        assert "test_changed.py::test_slow" in text and "test_listed" not in text and "test_quick" not in text
    summary.unlink()
    assert "not listed" not in run().stdout and not summary.exists()      # main runs everything on purpose
    # a file whose unlisted slow tests add up to the limit fails the part, and the first line says which
    plugin = small_suite / "small_plugin.py"
    plugin.write_text(plugin.read_text(encoding="utf-8") + "s.UNLISTED_LIMIT = 0.5\n", encoding="utf-8")
    assert run("--fast").returncode == 0                                  # 0.3 s in each of two files
    (small_suite / "test_new.py").write_text("import time\ndef test_slow():\n    time.sleep(0.3)\n"
                                             "def test_slower():\n    time.sleep(0.3)\n", encoding="utf-8")
    summary.unlink()
    failed = run("--fast")
    assert failed.returncode == 1 and "FAILED: 0 min of slow tests of test_new.py" in failed.stdout
    assert "test_changed.py" not in failed.stdout.split("FAILED:")[1].splitlines()[0]
    assert summary.read_text(encoding="utf-8").startswith("## :x: `test_new.py`")
    assert run().returncode == 0


def test_only_files_with_much_unlisted_time_fail_a_pull_request():
    found = [(400.0, "a.py::x"), (220.0, "a.py::y[1]"), (599.0, "b.py::x"), (50.0, "c.py::x")]
    assert shard.unlisted_files(found) == {"a.py": 620.0}


@pytest.mark.skipif(sys.platform != "linux", reason="reads /proc")
def test_the_memory_of_a_test_and_its_children_is_recorded(tmp_path):
    (tmp_path / "pytest.ini").write_text("[pytest]\ntestpaths = .\n", encoding="utf-8")
    (tmp_path / "test_m.py").write_text(
        "import subprocess, sys, time\n"
        "def test_child():\n    code = 'import time; x = bytearray(300_000_000); time.sleep(1.5)'\n"
        "    subprocess.run([sys.executable, '-c', code], check=True)\n"
        "def test_small():\n    pass\n", encoding="utf-8")
    out = tmp_path / "memory.jsonl"
    result = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", "-p", "openphysics_shard",
                             f"--memory-record={out}"], cwd=tmp_path, env=dict(os.environ, PYTHONPATH=str(PLUGIN_DIR)),
                            capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stdout + result.stderr
    peak = dict(map(json.loads, out.read_text(encoding="utf-8").splitlines()))
    assert peak["test_m.py::test_child"] > 250 + peak["test_m.py::test_small"] and peak["test_m.py::test_small"] < 300


def test_the_processes_of_all_parts_run_every_shard_once_and_any_failure_counts(tmp_path):
    echo = 'while [ $# -gt 0 ]; do [ "$1" = --shard ] && echo "ran $2" && [ "$2" = "$BAD" ] && exit 1; shift; done; exit 0'
    ran = []
    for part in (1, 2, 3):
        result = run_part(tmp_path, f"{part}/3", 2, echo)
        assert result.returncode == 0, result.stdout + result.stderr
        assert "least memory available" in result.stdout
        ran += [line.removeprefix("ran ") for line in result.stdout.splitlines() if line.startswith("ran ")]
    assert ran == [f"{k}/9" for k in range(1, 10)]
    for bad in ("4/9", "5/9", "6/9"):
        assert run_part(tmp_path, "2/3", 2, f"BAD={bad}\n{echo}").returncode == 1


def test_no_table_names_a_file_twice():
    """json.loads keeps the last of two equal keys without a word, so a merge could leave both."""
    def unique(pairs):
        names = [name for name, _ in pairs]
        assert len(set(names)) == len(names), sorted({name for name in names if names.count(name) > 1})
        return dict(pairs)

    tables = sorted([*PLUGIN_DIR.glob("*.json"), *PLUGIN_DIR.glob("added/*.json")])
    assert len(tables) >= 5
    for path in tables:
        json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=unique)
    with pytest.raises(AssertionError, match="a.py"):
        json.loads('{"seconds": {"a.py": 1, "b.py": 2, "a.py": 3}}', object_pairs_hook=unique)


def test_the_stored_pieces_can_be_read():
    for path in sorted(PLUGIN_DIR.glob("added/*.json")):
        for table, keys in shard.read_piece(path).items():
            names = {name for key, names in keys.items() if key not in ("removed", "same_process") for name in names}
            names.update(name for group in keys.get("same_process", {}).values() for name in group["files"])
            missing = sorted(name for name in names if not (ROOT / name.split("::")[0]).is_file())
            if missing:  # no failure: another change may have renamed the file after this piece was checked
                warnings.warn(f"{path.name}, {table}: no such test file, correct or remove it: {missing}")


def tables_with_pieces(folder, **pieces):
    """Small tables with the given pieces beside them."""
    tables = {"durations": {"source": "s", "seconds": {"a.py": 10.0, "b.py": 20.0}},
              "slow_tests": {"limit_seconds": 30, "tests": {"b.py::test_x": 40.0}, "other_tests_seconds": {"b.py": 1.0},
                             "listed_below_the_limit": {}, "left_sharing_work": {}, "slow_only_in_the_fast_tier": ["b.py::test_x"],
                             "sharing_a_fixture_with_those": []},
              "memory_files": {"alone_from_mb": 7000, "one_at_a_time_from_mb": 3000, "peak_mb": {"b.py": 3500}},
              "split_files": {"files": {}}, "cad_worker_files": {"files": ["b.py"], "files_that_only_name_it": []}}
    (folder / "added").mkdir()
    for name, table in tables.items():
        (folder / f"{name}.json").write_text(json.dumps(table), encoding="utf-8")
    for name, piece in pieces.items():
        (folder / "added" / f"{name}.json").write_text(json.dumps(piece), encoding="utf-8")
    return tables


def test_pieces_go_before_the_tables_until_they_are_moved_into_them(tmp_path):
    split = {"a.py": {"split": False, "why": "one solve"}}
    before = tables_with_pieces(
        tmp_path, one={"durations": {"seconds": {"a.py": 5.0, "c.py": 7.0}}, "split_files": {"files": split},
                       "slow_tests": {"tests": {"a.py::test_y": 50.0}, "other_tests_seconds": {"a.py": 2.0},
                                      "left_sharing_work": {"a.py::test_z": None}}},
        two={"durations": {"seconds": {"a.py": 6.0}}, "memory_files": {"peak_mb": {"a.py": 8000}},
             "slow_tests": {"left_sharing_work": {"a.py::test_z": 3.0}}, "cad_worker_files": {"files": ["a.py"]}})

    def loaded():
        read = {name: tmp_path / f"{name}.json" for name in shard.PIECES}
        return (shard.load_durations(read["durations"]), shard.load_slow_tests(read["slow_tests"]),
                shard.load_memory_files(read["memory_files"]), shard.load_split_files(read["split_files"]),
                shard.load_cad_files(read["cad_worker_files"]), shard.read_table(read["slow_tests"])["left_sharing_work"])

    merged = loaded()
    assert merged == ({"a.py": 6.0, "b.py": 20.0, "c.py": 7.0},  # before the table, and the larger of two pieces
                      ({"a.py::test_y": 50.0, "b.py::test_x": 40.0}, {"a.py": 2.0, "b.py": 1.0}),
                      ({"a.py"}, {"b.py"}), {"a.py": None}, {"a.py", "b.py"}, {"a.py::test_z": 3.0})
    assert json.loads((tmp_path / "durations.json").read_text(encoding="utf-8")) == before["durations"]
    assert shard.fold_pieces(tmp_path) == ["one.json", "two.json"]
    assert loaded() == merged and not list((tmp_path / "added").iterdir()) and shard.fold_pieces(tmp_path) == []
    # what a run shows goes to a piece without a change of the tables, and only what is new
    tables = {path: path.read_text(encoding="utf-8") for path in tmp_path.glob("*.json")}
    piece = tmp_path / "added" / "three.json"
    old = shard.read_table(tmp_path / "durations.json")
    shard.add_to_piece(piece, "durations", old, {**old, "seconds": {**old["seconds"], "b.py": 21.0, "d.py": 1.0}})
    assert json.loads(piece.read_text(encoding="utf-8")) == {"durations": {"seconds": {"b.py": 21.0, "d.py": 1.0}}}
    assert loaded()[0] == {"a.py": 6.0, "b.py": 21.0, "c.py": 7.0, "d.py": 1.0}
    # a renamed test: the old name goes, from the table and from what the piece itself said of it
    old = shard.read_table(tmp_path / "durations.json")
    new = {**old, "seconds": {**{name: old["seconds"][name] for name in ("a.py", "b.py")}, "e.py": 2.0}}
    shard.add_to_piece(piece, "durations", old, new)
    assert json.loads(piece.read_text(encoding="utf-8")) == {"durations": {
        "removed": {"seconds": ["c.py", "d.py"]}, "seconds": {"b.py": 21.0, "e.py": 2.0}}}
    assert loaded()[0] == {"a.py": 6.0, "b.py": 21.0, "e.py": 2.0}
    assert all(path.read_text(encoding="utf-8") == text for path, text in tables.items())


def test_two_pieces_that_passed_apart_can_be_read_together(tmp_path):
    # one takes the last listed test of b.py away, the other lists another test there and says nothing of its rest
    tables_with_pieces(tmp_path, one={"slow_tests": {"removed": {"tests": ["b.py::test_x"], "other_tests_seconds": ["b.py"]}}},
                       two={"slow_tests": {"tests": {"b.py::test_y": 50.0}}})
    assert shard.load_slow_tests(tmp_path / "slow_tests.json") == ({"b.py::test_y": 50.0}, {"b.py": 0.0})
    (tmp_path / "added" / "two.json").unlink()
    assert shard.load_slow_tests(tmp_path / "slow_tests.json") == ({}, {})
    (tmp_path / "added" / "two.json").write_text("{", encoding="utf-8")
    with pytest.raises(ValueError, match="two.json: not JSON"):
        shard.load_slow_tests(tmp_path / "slow_tests.json")


@pytest.mark.parametrize("pieces, message", [
    ({"one": {"duration": {"seconds": {}}}}, "one.json: duration: a piece holds"),
    ({"one": {"durations": {"second": {"a.py": 1.0}}}}, "one.json: second: a piece holds"),
    ({"one": {"durations": {"removed": {"second": ["a.py"]}}}}, "one.json: second: a piece holds"),
    ({"one": ["durations"]}, "one.json: a piece is an object"),
    ({"one": {"durations": None}}, "one.json: a piece is an object"),
    ({"one": {"durations": {"seconds": {"a.py": "5"}}}}, "one.json: seconds of durations: .*a.py"),
    ({"one": {"slow_tests": {"tests": {"a.py::test_y": None}}}}, "one.json: tests of slow_tests: .*a.py::test_y"),
    ({"one": {"split_files": {"files": {"a.py": {"split": False, "why": "x"}}}},
      "two": {"split_files": {"files": {"a.py": {"split": True, "why": "y"}}}}}, "two.json: another piece .* says otherwise of a.py"),
])
def test_a_wrong_piece_is_refused_by_name(tmp_path, pieces, message):
    tables_with_pieces(tmp_path, **pieces)
    with pytest.raises(ValueError, match=message):
        for table in shard.PIECES:
            shard.read_table(tmp_path / f"{table}.json")


def test_the_stored_slow_list_is_long_tests_of_existing_files():
    data = shard.read_table(shard.SLOW_TESTS)
    tests, rest = shard.load_slow_tests()
    grouped = set(data["sharing_a_fixture_with_those"])
    assert grouped <= set(tests)
    below = shard.listed_below_the_limit()
    assert all(value >= data["limit_seconds"] for name, value in tests.items() if name not in grouped and name not in below)
    missing = [name for name in rest if not (ROOT / name).is_file()]
    # A test of a removed or renamed file is listed for nothing; keep the list current when it grows stale.
    assert len(missing) <= len(rest) // 10, missing


def test_slow_list_takes_the_mean_over_the_runs(small_suite, tmp_path_factory):
    runs = tmp_path_factory.mktemp("runs")
    (small_suite / "test_one.py").write_text("class TestA:\n    def test_x(self):\n        pass\n", encoding="utf-8")
    junit(runs / "a" / "part-1.xml", [("test_one.TestA", 50.0), ("test_one", 2.0), ("test_two", 90.0)])
    junit(runs / "b" / "part-1.xml", [("test_one.TestA", 80.0), ("test_one", 4.0), ("test_two", 20.0)])
    output = tmp_path_factory.mktemp("out") / "slow_tests.json"
    table = shard.update_slow_tests([runs / "a", runs / "b"], 60.0, "runs a and b", output, root=small_suite)
    assert table["tests"] == {"test_one.py::TestA::t0": 65.0}
    assert table["other_tests_seconds"] == {"test_one.py": 3.0}
    assert shard.load_slow_tests(output) == (table["tests"], table["other_tests_seconds"])
    # In the fast tier the next test of the file pays for the solve the left-out one shared.
    junit(runs / "c" / "part-1.xml", [("test_two", 1.0), ("test_one", 45.0), ("test_one", 65.0)])
    table = shard.update_slow_tests([runs / "a", runs / "b"], 60.0, "a, b, fast c", output, root=small_suite,
                                    fast_run_dirs=[runs / "c"])
    assert table["tests"] == {"test_one.py::TestA::t0": 65.0, "test_one.py::t2": 65.0}
    assert table["slow_only_in_the_fast_tier"] == ["test_one.py::t2"]
    assert table["other_tests_seconds"] == {"test_one.py": 45.0}


def test_tests_that_share_a_moved_solve_are_listed_together(tmp_path):
    (tmp_path / "test_plate.py").write_text(
        "import pytest\n\n@pytest.fixture(scope='module')\ndef solved():\n    pass\n\n"
        "@pytest.fixture\ndef cheap():\n    pass\n\n"
        "def test_a(solved):\n    pass\n\ndef test_b(solved, cheap):\n    pass\n\n"
        "def test_c(solved):\n    pass\n\ndef test_d(cheap):\n    pass\n", encoding="utf-8")
    assert shard.shared_fixture_tests(tmp_path / "test_plate.py") == {"solved": {"test_a", "test_b", "test_c"}}

    def run(name, times):
        body = "".join(f'<testcase classname="test_plate" name="{t}" time="{s}"/>' for t, s in times.items())
        (tmp_path / name).mkdir()
        (tmp_path / name / "part.xml").write_text(f"<testsuite>{body}</testsuite>", encoding="utf-8")
        return tmp_path / name

    full = run("full", {"test_a": 90.0, "test_b": 0.1, "test_c[1]": 0.1, "test_d": 5.0})
    fast = run("fast", {"test_b": 95.0, "test_c[1]": 0.1, "test_d": 5.0})
    output = tmp_path / "slow_tests.json"
    # Without test_a, test_b pays for the solve; test_c would be next, so it is listed with them.
    table = shard.update_slow_tests([full], 30.0, "x", output, root=tmp_path, fast_run_dirs=[fast])
    assert set(table["tests"]) == {"test_plate.py::test_a", "test_plate.py::test_b", "test_plate.py::test_c[1]"}
    assert table["sharing_a_fixture_with_those"] == ["test_plate.py::test_c[1]"]
    assert table["other_tests_seconds"] == {"test_plate.py": 5.0}
    # A test only somewhat slower on another runner does not pull its fixture's tests in.
    slower = run("slower", {"test_b": 31.0, "test_c[1]": 0.1, "test_d": 5.0})
    full = run("full2", {"test_a": 90.0, "test_b": 20.0, "test_c[1]": 0.1, "test_d": 5.0})
    table = shard.update_slow_tests([full], 30.0, "x", output, root=tmp_path, fast_run_dirs=[slower])
    assert set(table["tests"]) == {"test_plate.py::test_a", "test_plate.py::test_b"}


def test_a_test_listed_below_the_limit_stays_when_the_list_is_rebuilt(tmp_path):
    (tmp_path / "test_x.py").write_text("def test_a(): pass\ndef test_b(): pass\ndef test_c(): pass\n", encoding="utf-8")
    (tmp_path / "full").mkdir()
    body = "".join(f'<testcase classname="test_x" name="{t}" time="{s}"/>' for t, s in
                   (("test_a", 90.0), ("test_b", 28.0), ("test_c", 28.0)))
    (tmp_path / "full" / "part.xml").write_text(f"<testsuite>{body}</testsuite>", encoding="utf-8")
    output = tmp_path / "slow_tests.json"

    def rebuild(below, tests):
        output.write_text(json.dumps({"tests": tests, "listed_below_the_limit": below}), encoding="utf-8")
        return shard.update_slow_tests([tmp_path / "full"], 30.0, "x", output, root=tmp_path)

    below = {"test_x.py::test_b": "the file's short tests add up"}
    table = rebuild(below, {"test_x.py::test_b": 27.0})
    assert table["tests"] == {"test_x.py::test_a": 90.0, "test_x.py::test_b": 28.0}
    assert table["listed_below_the_limit"] == below and table["other_tests_seconds"] == {"test_x.py": 28.0}
    assert json.loads(output.read_text(encoding="utf-8"))["listed_below_the_limit"] == below
    for bad, tests, message in (({"test_x.py::test_b": " "}, {"test_x.py::test_b": 27.0}, "needs a reason"),
                                (below, {}, "needs a reason"),
                                ({"test_x.py::test_gone": "why"}, {"test_x.py::test_gone": 5.0}, "did not run")):
        with pytest.raises(SystemExit, match=message):
            rebuild(bad, tests)


def junit(path, cases):
    path.parent.mkdir(parents=True, exist_ok=True)
    body = "".join(f'<testcase classname="{c}" name="t{i}" time="{t}"/>' for i, (c, t) in enumerate(cases))
    path.write_text(f'<?xml version="1.0"?><testsuites><testsuite>{body}</testsuite></testsuites>',
                    encoding="utf-8")


def test_slowest_keeps_each_files_longest_run(small_suite, tmp_path_factory):
    # Two runs of the same suite on runners of different speed: per file, the run's sum of
    # its test cases, then the longer of the two runs. A file seen in one run only keeps that time.
    runs = tmp_path_factory.mktemp("runs")
    junit(runs / "a" / "part-1.xml", [("test_one", 1.0), ("test_one", 2.0)])
    junit(runs / "a" / "part-2.xml", [("sub.test_three", 9.0)])
    junit(runs / "b" / "nested" / "part-1.xml", [("test_one", 4.0), ("test_two", 0.5)])
    junit(runs / "b" / "part-2.xml", [("sub.test_three", 5.0)])
    output = tmp_path_factory.mktemp("out") / "durations.json"
    table = shard.update_slowest([runs / "a", runs / "b"], "runs a and b", output, root=small_suite)
    assert table == {"source": "runs a and b", "seconds": {
        "sub/test_three.py": 9.0, "test_one.py": 4.0, "test_two.py": 0.5}}
    assert json.loads(output.read_text(encoding="utf-8")) == table
    # One run's folder alone gives that run's sums, as --update does with its files.
    assert shard.update_slowest([runs / "a"], "a", output, root=small_suite)["seconds"] == \
        shard.update(sorted((runs / "a").glob("*.xml")), "a", output, root=small_suite)["seconds"]


def test_slowest_refuses_a_folder_without_junit(tmp_path):
    with pytest.raises(SystemExit, match="no JUnit XML"):
        shard.update_slowest([tmp_path], "empty", tmp_path / "durations.json", root=tmp_path)


def test_adding_a_fast_run_extends_both_tables(tmp_path):
    fixture = "import pytest\n\n@pytest.fixture(scope='module')\ndef solved():\n    pass\n\n"
    use = "def test_{0}(solved):\n    pass\n\n"
    for name in ("test_old.py", "test_new.py", "test_server.py", "test_cheap.py"):
        (tmp_path / name).write_text(fixture + "".join(use.format(c) for c in "abc"), encoding="utf-8")
    slow, durations = tmp_path / "slow.json", tmp_path / "durations.json"
    slow.write_text(json.dumps({
        "source": "full runs", "limit_seconds": 30, "slow_only_in_the_fast_tier": [],
        "sharing_a_fixture_with_those": [], "tests": {"test_old.py::test_a": 90.0},
        "other_tests_seconds": {"test_old.py": 0.2}}), encoding="utf-8")
    durations.write_text(json.dumps({"source": "t", "seconds": {"test_old.py": 90.2}}), encoding="utf-8")
    times = {"test_old": {"b": 460.0, "c": 15.0},  # pays for the solve of the listed test_a
             "test_new": {"a": 130.0, "b": 0.1, "c": 44.0},  # slow by itself; c is within a slow runner's margin
             "test_server": {"a": 60.0, "b": 12.0, "c": 1.0},  # slow by itself
             "test_cheap": {"a": 60.0, "b": 0.5, "c": 0.5}}  # pays for a solve too short to drop b and c for
    body = "".join(f'<testcase classname="{file}" name="test_{t}" time="{s}"/>'
                   for file, tests in times.items() for t, s in tests.items())
    (tmp_path / "run").mkdir()
    (tmp_path / "run" / "source-tests-1.xml").write_text(f"<testsuite>{body}</testsuite>", encoding="utf-8")
    report = shard.add_fast_runs([tmp_path / "run"], slow, durations, root=tmp_path)
    assert report["slow tests added"] == ["test_new.py::test_a", "test_old.py::test_b", "test_server.py::test_a"]
    assert report["tests sharing their solve added"] == ["test_old.py::test_c"]
    assert report["test files added to the durations"] == ["test_cheap.py", "test_new.py", "test_server.py"]
    data = json.loads(slow.read_text(encoding="utf-8"))
    assert data["tests"]["test_old.py::test_a"] == 90.0 and data["source"] == "full runs"
    assert data["other_tests_seconds"] == {"test_new.py": 44.1, "test_old.py": 0.0, "test_server.py": 13.0}
    assert json.loads(durations.read_text(encoding="utf-8"))["seconds"] == {
        "test_cheap.py": 61.0, "test_new.py": 174.1, "test_old.py": 90.2, "test_server.py": 73.0}
    assert shard.load_slow_tests(slow)[0] == data["tests"]
    # A second time nothing changes.
    before = slow.read_text(encoding="utf-8"), durations.read_text(encoding="utf-8")
    again = shard.add_fast_runs([tmp_path / "run"], slow, durations, root=tmp_path)
    assert not any(again.values())
    assert (slow.read_text(encoding="utf-8"), durations.read_text(encoding="utf-8")) == before


def test_the_mean_times_of_fast_runs_replace_the_old_ones(tmp_path):
    for name in ("test_plain.py", "test_listed.py"):
        (tmp_path / name).write_text("", encoding="utf-8")
    slow, durations = tmp_path / "slow.json", tmp_path / "durations.json"
    slow.write_text(json.dumps({"source": "s", "tests": {"test_listed.py::test_long": 90.0},
                                "other_tests_seconds": {"test_listed.py": 40.0}}), encoding="utf-8")
    durations.write_text(json.dumps({"source": "d", "seconds": {
        "test_listed.py": 130.0, "test_plain.py": 100.0, "test_unseen.py": 7.0}}), encoding="utf-8")
    for run, (plain, short, long) in enumerate([(10.0, 2.0, 0.0), (20.0, 4.0, 95.0)]):  # the second ran the listed test
        (tmp_path / f"run{run}").mkdir()
        cases = [("test_plain", "test_a", plain), ("test_listed", "test_short", short), ("test_not_here", "test_a", 9.0)]
        cases += [("test_listed", "test_long", long)] if long else []
        body = "".join(f'<testcase classname="{c}" name="{n}" time="{t}"/>' for c, n, t in cases)
        (tmp_path / f"run{run}" / "source-tests-1.xml").write_text(f"<testsuite>{body}</testsuite>", encoding="utf-8")
    runs = [tmp_path / "run0", tmp_path / "run1"]
    changed = shard.set_fast_times(runs, slow, durations, root=tmp_path)
    assert changed == {"test_listed.py": (40.0, 3.0), "test_plain.py": (100.0, 15.0)}
    assert json.loads(durations.read_text(encoding="utf-8"))["seconds"] == {
        "test_listed.py": 130.0, "test_plain.py": 15.0, "test_unseen.py": 7.0}
    assert json.loads(slow.read_text(encoding="utf-8"))["tests"] == {"test_listed.py::test_long": 90.0}
    before = slow.read_text(encoding="utf-8"), durations.read_text(encoding="utf-8")
    assert not shard.set_fast_times(runs, slow, durations, root=tmp_path)
    assert (slow.read_text(encoding="utf-8"), durations.read_text(encoding="utf-8")) == before


def test_full_runs_correct_the_listed_times_and_leave_the_others(tmp_path):
    (tmp_path / "test_a.py").write_text("", encoding="utf-8")
    (tmp_path / "test_b.py").write_text("", encoding="utf-8")
    slow, durations = tmp_path / "slow.json", tmp_path / "durations.json"
    slow.write_text(json.dumps({"limit_seconds": 30, "listed_below_the_limit": {}, "tests": {
        "test_a.py::test_far": 100.0, "test_a.py::test_near": 100.0, "test_a.py::test_now_short": 60.0},
        "other_tests_seconds": {"test_a.py": 40.0}}), encoding="utf-8")
    durations.write_text(json.dumps({"seconds": {"test_a.py": 900.0, "test_b.py": 50.0}}), encoding="utf-8")

    def run(**cases):
        body = "".join(f'<testcase classname="{name[:6]}" name="{name[7:]}" time="{t}"/>' for name, t in cases.items())
        (tmp_path / "run").mkdir(exist_ok=True)
        (tmp_path / "run" / "source-tests-1.xml").write_text(f"<testsuite>{body}</testsuite>", encoding="utf-8")
        return shard.set_main_times([tmp_path / "run"], slow, durations, root=tmp_path)

    # 130 s is within what runners differ; the quick test keeps its time
    assert run(test_a_test_far=200.0, test_a_test_near=130.0, test_a_test_now_short=2.0, test_a_test_quick=1.0,
               test_b_test_quick=500.0) == {
                   "test_a.py::test_far": (100.0, 200.0), "test_a.py": (900.0, 333.0), "test_b.py": (50.0, 500.0)}
    data = json.loads(slow.read_text(encoding="utf-8"))
    assert data["tests"] == {"test_a.py::test_far": 200.0, "test_a.py::test_near": 100.0, "test_a.py::test_now_short": 60.0}
    assert data["other_tests_seconds"] == {"test_a.py": 40.0}
    assert json.loads(durations.read_text(encoding="utf-8"))["seconds"] == {"test_a.py": 333.0, "test_b.py": 500.0}
    with pytest.raises(SystemExit, match="no full runs of main"):
        run(test_a_test_quick=1.0)


def test_the_speed_of_each_runner_is_taken_out_of_the_times(tmp_path):
    """Twelve tests, each in a source part and an installed part; one runner takes twice as long as the others."""
    slow, durations = tmp_path / "slow.json", tmp_path / "durations.json"
    slow.write_text(json.dumps({"limit_seconds": 30, "listed_below_the_limit": {}, "tests": {"test_a.py::t0": 30.0, "test_b.py::t0": 58.0},
                                "other_tests_seconds": {}}), encoding="utf-8")
    durations.write_text(json.dumps({"seconds": {"test_a.py": 1500.0, "test_b.py": 700.0}}), encoding="utf-8")
    true = {file: {f"t{n}": 40.0 + 5 * n for n in range(12)} for file in ("test_a", "test_b")}
    (tmp_path / "run").mkdir()
    for name, files, slowness in (("source-tests-1", ["test_a", "test_b"], 1.0), ("installed-tests-1", ["test_a"], 2.0),
                                  ("installed-tests-2", ["test_b"], 1.0)):
        body = "".join(f'<testcase classname="{file}" name="{test}" time="{slowness * t}"/>' for file in files for test, t in true[file].items())
        (tmp_path / "run" / f"{name}.xml").write_text(f"<testsuite>{body}</testsuite>", encoding="utf-8")
        for file in files:
            (tmp_path / f"{file}.py").write_text("", encoding="utf-8")
    shard.set_main_times([tmp_path / "run"], slow, durations, root=tmp_path)
    listed, whole = json.loads(slow.read_text(encoding="utf-8"))["tests"], json.loads(durations.read_text(encoding="utf-8"))["seconds"]
    # both files take the same; plain means would give test_a.py half as much again. Factors have mean 1: 0.75, 1.5, 0.75
    assert listed["test_a.py::t0"] == pytest.approx(listed["test_b.py::t0"], rel=.1) and whole["test_a.py"] == whole["test_b.py"] == 1080.0
    speeds = shard.part_speeds({"x": {f"t{n}": 2.0 for n in range(12)}, "y": {f"t{n}": 4.0 for n in range(12)}, "z": {"t0": 9.0}})
    assert speeds == {"x": pytest.approx(2 / 3), "y": pytest.approx(4 / 3), "z": 1.0}


def test_a_same_process_group_takes_its_times_from_the_source_parts(tmp_path):
    slow, durations = tmp_path / "slow.json", tmp_path / "durations.json"
    slow.write_text(json.dumps({"limit_seconds": 30, "listed_below_the_limit": {}, "tests": {}, "other_tests_seconds": {}}), encoding="utf-8")
    durations.write_text(json.dumps({"seconds": {}}), encoding="utf-8")
    (tmp_path / "run").mkdir()
    for part, second in (("source", 5.0), ("installed", 200.0)):  # installed, test_b.py makes the solve again
        body = "".join(f'<testcase classname="{file}" name="test_x" time="{t}"/>'
                       for file, t in (("test_a", 200.0), ("test_b", second), ("test_c", 40.0)))
        (tmp_path / "run" / f"{part}-tests-1.xml").write_text(f"<testsuite>{body}</testsuite>", encoding="utf-8")
    for name in "abc":
        (tmp_path / f"test_{name}.py").write_text("", encoding="utf-8")
    shard.set_main_times([tmp_path / "run"], slow, durations, root=tmp_path, groups=[["test_a.py", "test_b.py"]])
    assert json.loads(durations.read_text(encoding="utf-8"))["seconds"] == {"test_a.py": 200.0, "test_b.py": 5.0, "test_c.py": 40.0}


def test_several_runs_are_averaged_from_the_last_change_of_each_test():
    runs = {"a.py::steady": {0: [90.0, 110.0], 1: [120.0], 2: [100.0]},
            "a.py::faster": {0: [300.0], 1: [100.0], 2: [110.0]},          # changed after run 0
            "a.py::back": {0: [100.0], 1: [300.0], 2: [100.0]},            # nothing before a change counts
            "a.py::quick": {0: [0.1], 2: [0.5]}, "a.py::gone": {0: [50.0], 1: [50.0]},
            "a.py::new": {2: [70.0]}, "b.py::only_older": {1: [40.0]}}
    assert {name: sorted(values) for name, values in shard.typical_times(runs).items()} == {
        "a.py::steady": [90.0, 100.0, 110.0, 120.0], "a.py::faster": [100.0, 110.0], "a.py::back": [100.0],
        "a.py::quick": [0.1, 0.5], "a.py::new": [70.0], "b.py::only_older": [40.0]}


def cad_suite(tree):
    """A suite in which test_cad.py runs the worker and test_hidden.py does too, unlisted."""
    plugin = tree / "plugin"
    plugin.mkdir()
    for name in ("openphysics_shard.py", "durations.json", "split_files.json", "slow_tests.json", "cad_worker_stand_in"):
        (plugin / name).write_bytes((PLUGIN_DIR / name).read_bytes())
    (plugin / "cad_worker_stand_in").chmod(0o755)
    (plugin / "cad_worker_files.json").write_text(json.dumps({"files": ["t/test_cad.py"]}), encoding="utf-8")
    (tree / "pytest.ini").write_text("[pytest]\ntestpaths = t\n", encoding="utf-8")
    (tree / "t").mkdir()
    use = ("import os, subprocess, pytest\ndef test_{0}():\n"
           "    worker = os.environ.get('OPENPHYSICS_CAD_WORKER')\n"
           "    if not worker:\n        pytest.skip('the CAD worker is not installed')\n"
           "    subprocess.run([worker])\n")  # does not even look at the result
    (tree / "t" / "test_cad.py").write_text(use.format("cad"), encoding="utf-8")
    (tree / "t" / "test_other.py").write_text("def test_other():\n    pass\n", encoding="utf-8")
    return plugin, use


def run_cad(tree, plugin, *args, **env):
    full = {**{k: v for k, v in os.environ.items() if k != "OPENPHYSICS_CAD_WORKER"}, "PYTHONPATH": str(plugin), **env}
    return subprocess.run([sys.executable, "-m", "pytest", "-v", "-p", "no:cacheprovider", "-p", "openphysics_shard",
                           *args], cwd=tree, env=full, capture_output=True, text=True, encoding="utf-8", timeout=120)


@pytest.mark.skipif(os.name == "nt", reason="the stand-in is a shell script; the parts run on Linux")
@pytest.mark.parametrize("shard_args", [(), ("--shard", "1/1")])
def test_a_part_without_the_cad_worker_fails_when_a_test_uses_it(tmp_path, shard_args):
    plugin, use = cad_suite(tmp_path)
    good = run_cad(tmp_path, plugin, *shard_args, "--cad-worker", "without")
    assert good.returncode == 0 and "1 passed" in good.stdout and "test_cad.py" not in good.stdout, good.stdout
    (tmp_path / "t" / "test_hidden.py").write_text(use.format("hidden"), encoding="utf-8")
    bad = run_cad(tmp_path, plugin, *shard_args, "--cad-worker", "without")
    assert bad.returncode == 1 and "t/test_hidden.py::test_hidden" in bad.stdout.split("CAD worker was called")[1]
    assert "skipped" not in bad.stdout and "cad_worker_files.json" in bad.stdout


@pytest.mark.skipif(os.name == "nt", reason="the stand-in is a shell script; the parts run on Linux")
def test_the_cad_part_needs_the_worker_and_the_two_kinds_cover_the_suite(tmp_path):
    plugin, _ = cad_suite(tmp_path)
    missing = run_cad(tmp_path, plugin, "--cad-worker", "only")
    assert missing.returncode == 4 and "OPENPHYSICS_CAD_WORKER" in missing.stderr
    gone = run_cad(tmp_path, plugin, "--cad-worker", "only", OPENPHYSICS_CAD_WORKER=str(tmp_path / "none"))
    assert gone.returncode == 4
    only = run_cad(tmp_path, plugin, "--cad-worker", "only", OPENPHYSICS_CAD_WORKER=shutil.which("true"))
    assert only.returncode == 0 and "1 passed" in only.stdout and "test_cad.py::test_cad PASSED" in only.stdout


def reachable_text(path, seen):
    """The text of a test file and of the repository's test modules it imports, however far."""
    if path in seen or not path.is_file():
        return ""
    seen.add(path)
    text = path.read_text(encoding="utf-8")
    folders = [ROOT / name for name in ("tests/simcase", "tests/simcase/lib", "tests/_support", "tests/galerkin",
                                        "tests/meshloom", "tools/tests")]
    modules = re.findall(r"(?m)^\s*(?:from|import) ([\w.]+)", text)
    return text + "".join(reachable_text(folder / (module.replace(".", "/") + ".py"), seen)
                          for module in modules for folder in folders)


def test_every_file_that_can_reach_the_cad_worker_is_classified():
    # A file with only slow tests runs in no part of a pull request, so the stand-in would find it on main only.
    data = shard.read_table(shard.CAD_FILES)
    runs, names = set(data["files"]), set(data["files_that_only_name_it"])
    assert not runs & names and not [name for name in runs | names if not (ROOT / name).is_file()]
    found = {name for name in shard.suite_files(ROOT, ["tests", "tools/tests"])
             if re.search(r"worker_path|CAD_WORKER|cad_worker\b|studio_cad|cad_replay|cad_\w+_driver"
                          r"|\bcad_(heat|mesh|structure|study|part|physics|coupling|sweep|transfer)\b",
                          reachable_text(ROOT / name, set()))}
    missing = sorted(found - runs - names)
    assert not missing, ("list them under cad_worker_files in tools/shards/added/<topic>.json: under files when a test runs the worker "
                         f"(pytest -p openphysics_shard --cad-worker=without <file> tells), else under the others: {missing}")



def test_refresh_waits_for_every_part_of_both_kinds():
    spec = importlib.util.spec_from_file_location("refresh_from_runs", PLUGIN_DIR / "refresh_from_runs.py")
    refresh = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(refresh)
    plain, cad = [f"source-tests-{k}-of-3" for k in (3, 1, 2)], [f"source-tests-cad-{k}-of-2" for k in (1, 2)]
    assert refresh.complete(plain) and refresh.complete(plain + cad)
    assert not refresh.complete([]) and not refresh.complete(plain[:2] + cad) and not refresh.complete(plain + cad[:1])


def split_suite(tree, reviewed):
    """A suite with three large files: test_free.py shares nothing, test_cached.py a cache, test_fix.py a fixture."""
    plugin = tree / "plugin"
    plugin.mkdir()
    (plugin / "openphysics_shard.py").write_bytes((PLUGIN_DIR / "openphysics_shard.py").read_bytes())
    (tree / "pytest.ini").write_text("[pytest]\ntestpaths = t\n", encoding="utf-8")
    (tree / "t").mkdir()
    body = {
        "test_free.py": "import pytest\n@pytest.mark.parametrize('k', [1, 2, 3])\ndef test_slow(k):\n    pass\n"
                        "class TestIn:\n    def test_long(self):\n        pass\n",
        "test_cached.py": "_SOLVED = {}\ndef solve(k):\n    _SOLVED[k] = k\ndef test_slow():\n    solve(1)\n"
                          "def test_reads():\n    solve(1)\ndef test_alone():\n    pass\n",
        "test_fix.py": "import pytest\n@pytest.fixture(scope='module')\ndef big():\n    pass\ndef test_slow(big):\n"
                       "    pass\ndef test_reads(big):\n    pass\n",
    }
    for name, text in body.items():
        (tree / "t" / name).write_text(text + "def test_quick():\n    pass\ndef test_new():\n    pass\n", encoding="utf-8")
    (tree / "t" / "test_small.py").write_text("def test_small():\n    pass\n", encoding="utf-8")
    slow = {**{f"t/test_free.py::test_slow[{k}]": 200.0 for k in (1, 2, 3)}, "t/test_free.py::TestIn::test_long": 150.0,
            "t/test_cached.py::test_slow": 300.0, "t/test_cached.py::test_reads": 100.0, "t/test_cached.py::test_alone": 90.0,
            "t/test_fix.py::test_slow": 300.0, "t/test_fix.py::test_reads": 100.0}
    rest = {f"t/{name}": 1.0 for name in body}
    (plugin / "slow_tests.json").write_text(json.dumps({"limit_seconds": 30, "tests": slow, "other_tests_seconds": rest}),
                                            encoding="utf-8")
    (plugin / "durations.json").write_text(json.dumps({"seconds": {
        "t/test_free.py": 751.0, "t/test_cached.py": 491.0, "t/test_fix.py": 401.0, "t/test_small.py": 1.0}}), encoding="utf-8")
    (plugin / "split_files.json").write_text(json.dumps({"files": reviewed}), encoding="utf-8")
    return plugin


def split_parts(tree, plugin, parts, *args):
    results = [collect_fast(tree, plugin, "--shard", f"{k}/{parts}", *args) for k in range(1, parts + 1)]
    assert all(result.returncode in (0, 5) for result in results), [result.stdout + result.stderr for result in results]
    return results, [node_ids(result.stdout) for result in results]


@pytest.mark.parametrize("paths", [(), ("t",)])
def test_a_large_file_is_split_and_every_test_runs_once(tmp_path, paths):
    plugin = split_suite(tmp_path, {})
    every = node_ids(collect_fast(tmp_path, plugin).stdout)
    results, parts = split_parts(tmp_path, plugin, 5, *paths)
    assert sorted(sum(parts, [])) == sorted(every) and len(every) == 16
    where = {test: k for k, part in enumerate(parts) for test in part}
    free = [where[f"t/test_free.py::{name}"] for name in ("test_slow[1]", "test_slow[2]", "test_slow[3]")]
    assert len(set(free)) >= 2
    # what the list does not name, a new test too, stays together
    assert where["t/test_free.py::test_quick"] == where["t/test_free.py::test_new"]
    # shared work is seen: these stay whole, and the log says so
    for name in ("test_cached.py", "test_fix.py"):
        assert len({where[test] for test in every if f"/{name}::" in test}) == 1
        assert all(f"kept whole, {8 if 'cached' in name else 7} min: t/{name}" in result.stdout for result in results)
    assert "cache test_cached.py:_SOLVED" in results[0].stdout and "fixture big" in results[0].stdout


def test_a_reviewed_file_is_split_as_it_says(tmp_path):
    plugin = split_suite(tmp_path, {
        "t/test_cached.py": {"split": True, "why": "x", "together": [["test_slow", "test_reads"]],
                             "shares": ["cache test_cached.py:_SOLVED"]},
        "t/test_fix.py": {"split": False, "why": "y"}, "t/test_free.py": {"split": False, "why": "z"}})
    results, parts = split_parts(tmp_path, plugin, 5)
    where = {test: k for k, part in enumerate(parts) for test in part}
    assert len(where) == sum(map(len, parts)) == 16
    assert where["t/test_cached.py::test_slow"] == where["t/test_cached.py::test_reads"]
    assert where["t/test_cached.py::test_alone"] != where["t/test_cached.py::test_slow"]
    for name in ("test_fix.py", "test_free.py"):
        assert len({where[test] for test in where if f"/{name}::" in test}) == 1
    assert "kept whole" not in results[0].stdout and "by test: t/test_cached.py" in results[0].stdout


def test_new_shared_work_in_a_file_to_split_keeps_it_whole(tmp_path):
    plugin = split_suite(tmp_path, {
        "t/test_cached.py": {"split": True, "why": "x", "shares": ["cache test_cached.py:_BEFORE"]}})
    results, parts = split_parts(tmp_path, plugin, 5)
    assert len([part for part in parts if any("test_cached.py" in test for test in part)]) == 1
    assert "kept whole, 8 min: t/test_cached.py" in results[0].stdout
    assert "cache test_cached.py:_SOLVED" in results[0].stdout


def test_the_unlisted_tests_of_a_file_go_in_pieces(tmp_path):
    plugin = split_suite(tmp_path, {"t/test_free.py": {"split": True, "why": "x", "rest": 3}})
    body = "".join(f"def test_more_{k}(): pass\n" for k in range(40))
    path = tmp_path / "t" / "test_free.py"
    path.write_text(path.read_text(encoding="utf-8") + body, encoding="utf-8")
    for name, table, seconds in (("durations.json", "seconds", 1201.0), ("slow_tests.json", "other_tests_seconds", 450.0)):
        data = json.loads((plugin / name).read_text(encoding="utf-8"))
        data[table]["t/test_free.py"] = seconds
        (plugin / name).write_text(json.dumps(data), encoding="utf-8")
    for options in ((), ("--fast",)):  # the fast tier splits the rest too, with no listed test in the run
        results, parts = split_parts(tmp_path, plugin, 5, *options)
        tests = sum(parts, [])
        assert len(tests) == len(set(tests)) and sum("test_more_" in test for test in tests) == 40
        with_more = [part for part in parts if any("test_more_" in test for test in part)]
        assert len(with_more) in (2, 3), options
        # which piece a test is in depends on its name only
        assert split_parts(tmp_path, plugin, 5, *options)[1] == parts


def test_a_pull_request_splits_only_the_large_files_it_changes(tmp_path):
    plugin = split_suite(tmp_path, {})
    changed = tmp_path / "changed.txt"
    changed.write_text("t/test_free.py\n", encoding="utf-8")
    results, parts = split_parts(tmp_path, plugin, 4, "--fast", f"--changed-files={changed}")
    tests = sum(parts, [])
    assert len(tests) == len(set(tests)) == 6 + 2 + 2 + 1  # the whole changed file, the quick tests of the others
    assert len({k for k, part in enumerate(parts) for test in part if "test_free.py" in test}) >= 3
    assert "by test: t/test_free.py" in results[0].stdout and "kept whole" not in results[0].stdout


def test_every_file_that_can_hold_up_a_pull_request_is_reviewed():
    # A file whose tests share work stays whole, which is safe but slow: from twelve minutes on, a pull request
    # that changes it takes more than fifteen, so somebody has to have looked whether it can be split.
    slow, rest = shard.load_slow_tests()
    seconds = {**shard.load_durations(),
               **{file: rest[file] + sum(v for n, v in slow.items() if n.split("::")[0] == file) for file in rest}}
    review = shard.load_split_files()
    assert not [name for name in review if not (ROOT / name).is_file()]
    _, split, unreviewed = shard.split_large_files(set(rest), seconds, slow, review, ROOT)
    long = {file: reasons for file, reasons in unreviewed.items() if seconds[file] >= 720}
    assert not long, f"say in tools/shards/split_files.json whether to split them, and what to keep together: {long}"
    for file, (units, groups, _) in split.items():
        named = {shard._function(test) for test in units} | {test.split("::", 1)[-1] for test in units}
        assert all(group <= named for group in groups), file


def test_a_group_may_name_single_cases():
    tests = [f"t/test_a.py::{name}" for name in ("test_x[False]", "test_x[True]", "test_y", "test_z[1]", "test_z[2]")]
    units = shard.split_units("t/test_a.py", tests, [{"test_x[False]", "test_y"}, {"test_z"}])
    assert units == {tests[0]: "t/test_a.py::group 0", tests[1]: tests[1], tests[2]: "t/test_a.py::group 0",
                     tests[3]: "t/test_a.py::group 1", tests[4]: "t/test_a.py::group 1"}


def test_no_test_starts_after_the_time_is_up_and_the_run_says_which_were_left_out(tmp_path):
    (tmp_path / "pytest.ini").write_text("[pytest]\n", encoding="utf-8")
    (tmp_path / "test_a.py").write_text(
        "import time, pytest\n@pytest.fixture(scope='module')\ndef held():\n    yield\n    print('given back')\n"
        "def test_long(held):\n    time.sleep(1.5)\ndef test_late(held):\n    assert False\n", encoding="utf-8")
    (tmp_path / "test_b.py").write_text("def test_late():\n    assert False\n", encoding="utf-8")

    def run(*more):
        return subprocess.run([sys.executable, "-m", "pytest", "-q", "-s", "-p", "no:cacheprovider", "-p", "openphysics_shard",
                               *more], cwd=tmp_path, env={**os.environ, "PYTHONPATH": str(ROOT / "tools" / "shards")},
                              capture_output=True, text=True)
    stopped = run("--stop-after", "1")
    assert stopped.returncode == 0 and "1 passed" in stopped.stdout and "given back" in stopped.stdout
    assert "stopped after 1 s: 2 tests of 2 files were not run here (test_a.py, test_b.py)" in stopped.stdout
    full = run("--stop-after", "60")
    assert full.returncode == 1 and "2 failed, 1 passed" in full.stdout and "stopped after" not in full.stdout
