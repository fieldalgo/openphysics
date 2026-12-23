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
    stored = json.loads(shard.SLOW_TESTS.read_text(encoding="utf-8"))
    missing = shard.left_with_shared_work(stored["tests"], ROOT).keys() - stored["left_sharing_work"].keys()
    assert not missing, ("these tests share a fixture or a cache with a test pull requests leave out, and would do "
                         "that work there themselves; run `python tools/shards/refresh_from_runs.py` and commit "
                         f"tools/shards/slow_tests.json: {sorted(missing)}")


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
    stored = json.loads(shard.SLOW_TESTS.read_text(encoding="utf-8"))
    name = "tests/galerkin/test_buckling3d_columns.py::test_the_clamped_columns_low_order_comes_from_poissons_ratio"
    table = copy.deepcopy(stored)
    file = name.split("::")[0]
    table["tests"] = {test: value for test, value in table["tests"].items() if test.split("::")[0] == file}
    del table["tests"][name]
    assert name in shard.left_with_shared_work(table["tests"], ROOT)
    assert shard.record_shared_work(table, root=ROOT, collect=lambda file, root: [name]) == [name]
