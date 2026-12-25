# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Tests a pull request still runs that share a fixture or a cache with a test left out of it.

Without the listed test they do the shared work themselves, so slow_tests.json records them with their times
(tools/shards/openphysics_shard.py, record_shared_work) and a new one must not go unseen.
"""
import copy
import json
from pathlib import Path
import sys

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools" / "shards"))

import openphysics_shard as shard  # noqa: E402

SUITE = '''
import functools
import pytest

@pytest.fixture(scope="module")
def solved():
    return 1

@pytest.fixture
def through(solved):
    return solved

@functools.lru_cache
def cached():
    return 2

def helper():
    return cached()

def test_slow(solved):
    helper()

def test_free():
    pass
'''


def data(**extra):
    return {"tests": {"t/test_a.py::test_slow": 200.0}, "sharing_a_fixture_with_those": [], **extra}


@pytest.fixture
def suite(tmp_path):
    (tmp_path / "t").mkdir()

    def write(more=""):
        (tmp_path / "t" / "test_a.py").write_text(SUITE + more, encoding="utf-8")
        return tmp_path
    return write


def test_every_test_left_with_shared_work_is_recorded():
    stored = shard.read_table(shard.SLOW_TESTS)
    missing = shard.left_with_shared_work(stored["tests"], ROOT).keys() - stored["left_sharing_work"].keys()
    assert not missing, ("these tests share a fixture or a cache with a test pull requests leave out, and would do "
                         "that work there themselves; run `python tools/shards/refresh_from_runs.py --piece "
                         f"<topic>` and commit tools/shards/added/<topic>.json: {sorted(missing)}")


def test_every_long_file_of_a_piece_has_a_listed_test_or_only_short_ones():
    found = shard.files_without_a_list()
    assert not found, ("tools/shards/added gives these files more than 30 s and names none of their slow tests, so every pull "
                       "request would run them. After a run of this pull request run `python tools/shards/refresh_from_runs.py "
                       "<run> --piece <topic>`: it lists the slow tests, or records under `longest_test` that all are short: "
                       f"{found}")


@pytest.mark.parametrize("piece, found", [
    ({"seconds": {"a.py": 5280.0}}, {"a.py": 5280.0}),                             # a guess, and not a word of its slow tests
    ({"seconds": {"a.py": 30.0}}, {}),
    ({"seconds": {"a.py": 90.0}, "longest_test": {"a.py": 44.9}}, {}),              # many short ones
    ({"seconds": {"a.py": 90.0}, "longest_test": {"a.py": 45.0}}, {"a.py": 90.0}),  # a run would list this one
    ({"seconds": {"b.py": 90.0}}, {}),                                              # b.py has a listed test
])
def test_a_long_file_without_a_listed_test_is_found(tmp_path, piece, found):
    (tmp_path / "durations.json").write_text(json.dumps({"seconds": {"c.py": 500.0}}), encoding="utf-8")  # measured before
    (tmp_path / "slow_tests.json").write_text(json.dumps({"limit_seconds": 30, "tests": {"b.py::test_x": 40.0},
                                                          "other_tests_seconds": {"b.py": 1.0}}), encoding="utf-8")
    (tmp_path / "added").mkdir()
    (tmp_path / "added" / "new.json").write_text(json.dumps({"durations": piece}), encoding="utf-8")
    assert shard.files_without_a_list(tmp_path) == found


def test_a_run_answers_for_the_long_files_of_a_piece(tmp_path):
    def file(name, content):
        (tmp_path / name).write_text(content if isinstance(content, str) else json.dumps(content), encoding="utf-8")
        return tmp_path / name
    (tmp_path / "added").mkdir()
    slow = file("slow_tests.json", {"limit_seconds": 30, "tests": {}, "other_tests_seconds": {}, "slow_only_in_the_fast_tier": [],
                                    "sharing_a_fixture_with_those": [], "listed_below_the_limit": {}, "left_sharing_work": {}})
    durations = file("durations.json", {"seconds": {}})
    guess = {"test_long.py": 5280.0, "test_short.py": 90.0}
    piece = file("added/new.json", {"durations": {"seconds": guess}})
    for name in guess:
        file(name, "def test_one():\n    pass\n\n\ndef test_two():\n    pass\n")
    assert shard.files_without_a_list(tmp_path) == guess
    (tmp_path / "run").mkdir()
    cases = [("test_long", "test_one", 700.0), ("test_long", "test_two", 3.0), ("test_short", "test_one", 20.0), ("test_short", "test_two", 25.0)]
    file("run/part.xml", "<testsuite>" + "".join(f'<testcase classname="{c}" name="{n}" time="{t}"/>' for c, n, t in cases) + "</testsuite>")
    shard.add_fast_runs([tmp_path / "run"], slow, durations, root=tmp_path, piece=piece)
    assert json.loads(piece.read_text(encoding="utf-8")) == {
        "durations": {"seconds": guess, "longest_test": {"test_short.py": 25.0}},
        "slow_tests": {"tests": {"test_long.py::test_one": 700.0}, "other_tests_seconds": {"test_long.py": 3.0},
                       "slow_only_in_the_fast_tier": ["test_long.py::test_one"]}}
    assert shard.files_without_a_list(tmp_path) == {}
    for name in shard.PIECES.keys() - {"slow_tests", "durations"}:
        file(f"{name}.json", {})
    shard.fold_pieces(tmp_path)  # what the question was about is now measured
    assert "longest_test" not in json.loads(durations.read_text(encoding="utf-8"))


@pytest.mark.parametrize("body, label", [
    ("def test_new(solved):\n    pass\n", "fixture solved"),
    ("def test_new(through):\n    pass\n", "fixture solved"),
    ("def test_new():\n    helper()\n", "cache test_a.py:cached"),
])
def test_a_new_test_alone_with_the_work_joins_the_list(suite, body, label):
    root, table = suite(body), data()
    assert shard.left_with_shared_work(table["tests"], root) == {"t/test_a.py::test_new": {label}}
    joined = shard.record_shared_work(table, root=root)
    assert joined == ["t/test_a.py::test_new"] and "t/test_a.py::test_new" in table["tests"]
    assert table["left_sharing_work"] == {}


def test_a_new_test_beside_a_measured_one_is_recorded_until_a_run_times_it(suite):
    root = suite("def test_old(solved):\n    pass\n\ndef test_new(solved):\n    pass\n")
    old, new = "t/test_a.py::test_old", "t/test_a.py::test_new"
    table = data(left_sharing_work={old: 12.0})
    assert shard.record_shared_work(table, root=root) == [] and table["left_sharing_work"] == {new: None, old: 12.0}
    # a run that changed the file ran the listed test too: its times say nothing about the shared work
    full = {"t/test_a.py::test_slow": 200.0, old: 0.1, new: 0.1}
    assert shard.record_shared_work(table, full, root) == [] and table["left_sharing_work"] == {new: None, old: 12.0}
    assert shard.record_shared_work(table, {old: 11.0, new: 0.2}, root) == []
    assert table["left_sharing_work"] == {new: 0.2, old: 11.0}
    # an unmeasured test is no proof that the work is paid for
    table["left_sharing_work"] = {old: None}
    assert shard.record_shared_work(table, root=root) == [new] and table["left_sharing_work"] == {old: None}


def test_the_buckling_test_that_solved_its_columns_again_is_found():
    stored = shard.read_table(shard.SLOW_TESTS)
    name = "tests/galerkin/test_buckling3d_columns.py::test_the_clamped_columns_low_order_comes_from_poissons_ratio"
    table = copy.deepcopy(stored)
    file = name.split("::")[0]
    table["tests"] = {test: value for test, value in table["tests"].items() if test.split("::")[0] == file}
    del table["tests"][name]
    assert name in shard.left_with_shared_work(table["tests"], ROOT)
    assert shard.record_shared_work(table, root=ROOT, collect=lambda file, root: [name]) == [name]
