# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The re-pin of a stored reference record to its edited generator (tools/repin_reference.py).

Each test builds a small git repository with one synthetic record and a generator that writes the
record's values (taken from an environment variable) into the command's output placeholder. A
re-pin must update the generator's hash, product_commit and clean only when the regenerated values
equal the stored ones bit for bit, and must leave the record untouched otherwise.
"""

import hashlib
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location("repin_reference", ROOT / "tools" / "repin_reference.py")
repin = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(repin)
restamp = repin._restamp_module(ROOT)
# Only tests/**/test_reference_*.py may import the loader (tools/tests/test_reference_values.py audits it),
# so these tests check a record with the hash code of the re-pin itself, which follows the same definitions.


def file_digest(path, text=True):
    return repin.text_digest(path)


def values_digest(arrays):
    return restamp._values_sha256([{"name": k, "dtype": v.dtype.str, "shape": list(v.shape), "data": v.tolist()}
                                   for k, v in arrays.items()])


def content_digest(inputs, values_sha256):
    return hashlib.sha256(restamp._canonical({"inputs": inputs, "values_sha256": values_sha256})).hexdigest()


def load_reference(path):
    """The checks a re-pinned record must still pass: its hashes follow and its chain joins."""
    data = json.loads(Path(path).read_text())
    assert data["values_sha256"] == restamp._values_sha256(data["values"])
    assert data["content_sha256"] == content_digest(data["inputs"], data["values_sha256"])
    restamp._check_chain(Path(path).name, data["regeneration"], data["content_sha256"])
    assert data["generator"]["sha256"] == repin.text_digest(Path(path).parents[4] / data["generator"]["path"])

RECORD = "tests/galerkin/reference_values/synthetic/case.json"
GENERATOR = "tests/galerkin/reference_values/synthetic/generate_case.py"
ARGS = {"reason": "a comment-only generator edit", "review": "a test review", "approval": "a test approval",
        "date": "2026-12-05"}

GENERATOR_TEXT = '''"""Synthetic generator: writes the values of REPIN_TEST_X into the record named by its argument."""
import json, os, sys
from pathlib import Path
out = Path(sys.argv[1])
if out.suffix != ".json":
    out = out / "case.json"
x = [float(v) for v in os.environ["REPIN_TEST_X"].split(",")]
out.write_text(json.dumps({"inputs": {"x": 1}, "references": [{"tool": "synthetic", "version": "1.0"}],
                           "values": [{"name": "x", "unit": "1", "dtype": "<f8", "shape": [len(x)], "data": x}]}))
'''


def git(repo, *args):
    return subprocess.run(["git", *args], cwd=repo, check=True, capture_output=True, text=True).stdout.strip()


def make_record(generator, command):
    x = np.array([1.0, 0.1], dtype="<f8")
    record = {
        "schema": "openphysics.reference-values/1", "case": "synthetic", "physics": "test",
        "comparison": "same-discretization", "role": "synthetic contract test; not physics evidence",
        "references": [{"tool": "synthetic", "version": "1.0", "build": "test",
            "modified": {"value": False, "description": "unmodified"}, "license": "MIT",
            "source": "https://example.org/reference", "install": {"kind": "synthetic", "command": "none", "lock": "none"},
            "settings": {}, "discretization": {"kind": "synthetic"}, "arrays": ["x"],
            "execution": "separate-process", "independence": {"product_loaded": False, "inputs_from_product": False}}],
        "generator": {"path": GENERATOR, "sha256": file_digest(generator, text=True), "command": command,
                      "product_commit": "0" * 40, "clean": True},
        "generated_utc": "2026-10-21T00:00:00Z",
        "environment": {"python": "3.12", "numpy": "2.5.3", "os": "synthetic", "cpu": "synthetic", "dtype": "float64",
                        "backend/device": "cpu"},
        "cost": {"compile_s": 0, "compute_s": 0, "wall_time_s": 0, "peak_rss_mb": 0, "threads": 1, "not_measured": []},
        "inputs": {"x": 1}, "matched": [], "not_matched": [], "reference_self_check": [], "failed_or_discarded": [],
        "not_run": [], "values": [{"name": "x", "unit": "1", "dtype": "<f8", "shape": [2], "data": x.tolist()}],
        "consumers": ["tests/galerkin/test_reference_example.py"], "provenance_status": "complete",
        "not_recorded": {}, "regeneration": [],
    }
    record["values_sha256"] = values_digest({"x": x})
    record["content_sha256"] = content_digest(record["inputs"], record["values_sha256"])
    return record


@pytest.fixture(params=["python " + GENERATOR + " OUTPUT_DIR", "python generate_case.py OUTPUT.json"],
                ids=["OUTPUT_DIR from the root", "OUTPUT.json beside the generator"])
def repo(tmp_path, monkeypatch, request):
    """A committed repository whose generator, as committed, reproduces the stored record."""
    (tmp_path / "studies").mkdir()
    shutil.copy(ROOT / "studies" / "reference_restamp.py", tmp_path / "studies")
    generator = tmp_path / GENERATOR
    generator.parent.mkdir(parents=True)
    generator.write_text(GENERATOR_TEXT)
    (tmp_path / RECORD).write_text(json.dumps(make_record(generator, request.param), indent=1) + "\n")
    git(tmp_path, "init", "-q")
    git(tmp_path, "add", "-A")
    git(tmp_path, "-c", "user.name=t", "-c", "user.email=t@example.org", "commit", "-q", "-m", "base")
    monkeypatch.setenv("REPIN_TEST_X", "1.0,0.1")
    return tmp_path


def edit_generator(repo, commit=True):
    """A comment-only edit, which changes the generator's hash but not its values."""
    generator = repo / GENERATOR
    generator.write_text(GENERATOR_TEXT + "# an edit that changes no value\n")
    if commit:
        git(repo, "-c", "user.name=t", "-c", "user.email=t@example.org", "commit", "-q", "-am", "edit")
    return file_digest(generator, text=True)


def stored(repo):
    return json.loads((repo / RECORD).read_text())


def test_matching_values_update_the_hash_commit_and_clean(repo):
    before = stored(repo)
    new_hash = edit_generator(repo)
    status = repin.repin(repo / RECORD, root=repo, **ARGS)
    after = stored(repo)
    assert status == "re-pinned"
    assert after["generator"]["sha256"] == new_hash != before["generator"]["sha256"]
    assert after["generator"]["product_commit"] == git(repo, "rev-parse", "HEAD")
    assert after["generator"]["clean"] is True
    assert after["generator"]["command"] == before["generator"]["command"]
    assert (after["values"], after["inputs"]) == (before["values"], before["inputs"])
    assert (after["values_sha256"], after["content_sha256"]) == (before["values_sha256"], before["content_sha256"])
    [entry] = after["regeneration"]
    assert entry["mode"] == "restamp"
    assert entry["previous_content_sha256"] == entry["content_sha256"] == before["content_sha256"]
    assert (entry["review"], entry["approval"], entry["date"], entry["tool_version"]) == (
        "a test review", "a test approval", "2026-12-05", "synthetic 1.0")
    assert before["generator"]["sha256"] in entry["reason"] and new_hash in entry["reason"]
    load_reference(repo / RECORD)
    # a second run finds nothing to change and adds no entry
    assert repin.repin(repo / RECORD, root=repo, **ARGS) == "nothing to re-pin"
    assert len(stored(repo)["regeneration"]) == 1


@pytest.mark.parametrize("x", ["1.0,0.10000000000000002", "1.0", "1.0,0.1,0.0"],
                         ids=["one ulp", "fewer entries", "more entries"])
def test_different_values_are_refused_and_the_record_is_untouched(repo, monkeypatch, capsys, x):
    edit_generator(repo)
    before = (repo / RECORD).read_bytes()
    monkeypatch.setenv("REPIN_TEST_X", x)
    with pytest.raises(SystemExit, match="not re-pinned") as refusal:
        repin.repin(repo / RECORD, root=repo, **ARGS)
    assert "docs/stored-reference-values.md#re-pinning-an-edited-generator" in str(refusal.value)
    assert (repo / RECORD).read_bytes() == before
    assert "x: " in capsys.readouterr().err


def test_a_dirty_tree_is_refused_before_running(repo, monkeypatch):
    edit_generator(repo, commit=False)
    before = (repo / RECORD).read_bytes()
    monkeypatch.setenv("REPIN_TEST_X", "not a number")   # the generator would fail if it ran
    with pytest.raises(SystemExit, match=r"tracked changes besides the records.*generate_case\.py.*nothing run"):
        repin.repin(repo / RECORD, root=repo, **ARGS)
    assert (repo / RECORD).read_bytes() == before


def test_allow_dirty_records_clean_false(repo, capsys):
    new_hash = edit_generator(repo, commit=False)
    head = git(repo, "rev-parse", "HEAD")
    assert repin.repin(repo / RECORD, root=repo, allow_dirty=True, **ARGS) == "re-pinned"
    after = stored(repo)
    assert after["generator"]["sha256"] == new_hash
    assert after["generator"]["product_commit"] == head
    assert after["generator"]["clean"] is False
    assert f"uncommitted tracked changes at product_commit: {GENERATOR}" in after["regeneration"][-1]["reason"]
    assert "clean is recorded as false" in capsys.readouterr().out
    load_reference(repo / RECORD)


def test_a_renamed_tracked_file_is_one_change(repo):
    # git status -z gives a rename as "R  new\0old\0": the old path is part of that entry, not one of its own
    (repo / "notes.txt").write_text("a tracked file")
    git(repo, "add", "notes.txt")
    git(repo, "-c", "user.name=t", "-c", "user.email=t@example.org", "commit", "-q", "-m", "notes")
    git(repo, "mv", "notes.txt", "moved.txt")
    assert repin.tree_state(repo, [repo / RECORD]) == (git(repo, "rev-parse", "HEAD"), ["notes.txt -> moved.txt"])
    edit_generator(repo, commit=False)
    assert repin.tree_state(repo, [repo / RECORD])[1] == sorted([GENERATOR, "notes.txt -> moved.txt"])


def test_an_untracked_file_does_not_make_the_tree_dirty(repo):
    edit_generator(repo)
    (repo / "scratch.txt").write_text("untracked")
    repin.repin(repo / RECORD, root=repo, **ARGS)
    assert stored(repo)["generator"]["clean"] is True


def test_dry_run_writes_nothing(repo):
    edit_generator(repo)
    before = (repo / RECORD).read_bytes()
    assert repin.repin(repo / RECORD, root=repo, dry_run=True, reason=None, review=None, approval=None) == "matches"
    assert (repo / RECORD).read_bytes() == before


@pytest.mark.parametrize("missing", ["reason", "review", "approval"])
def test_reason_review_and_approval_are_required(repo, missing):
    edit_generator(repo)
    with pytest.raises(SystemExit, match=missing):
        repin.repin(repo / RECORD, root=repo, **{**ARGS, missing: " "})


def test_a_failing_generator_is_refused(repo, monkeypatch):
    edit_generator(repo)
    before = (repo / RECORD).read_bytes()
    monkeypatch.delenv("REPIN_TEST_X")
    with pytest.raises(SystemExit, match="exited with status"):
        repin.repin(repo / RECORD, root=repo, **ARGS)
    assert (repo / RECORD).read_bytes() == before


@pytest.mark.parametrize("command", ["python other.py OUTPUT_DIR", "python " + GENERATOR,
                                     "sh -c 'python generate_case.py OUTPUT.json'"])
def test_a_command_it_cannot_run_is_refused(repo, command):
    data = stored(repo)
    data["generator"]["command"] = command
    (repo / RECORD).write_text(json.dumps(data, indent=1) + "\n")
    git(repo, "-c", "user.name=t", "-c", "user.email=t@example.org", "commit", "-q", "-am", "command")
    with pytest.raises(SystemExit, match="nothing run"):
        repin.repin(repo / RECORD, root=repo, **ARGS)


def test_a_record_whose_hashes_do_not_follow_is_refused(repo):
    data = stored(repo)
    data["values"][0]["data"][1] = 0.2
    (repo / RECORD).write_text(json.dumps(data, indent=1) + "\n")
    git(repo, "-c", "user.name=t", "-c", "user.email=t@example.org", "commit", "-q", "-am", "tamper")
    with pytest.raises(SystemExit, match="do not follow"):
        repin.repin(repo / RECORD, root=repo, **ARGS)


def test_records_of_a_generator(repo):
    assert repin.records_of(GENERATOR, root=repo) == [repo / RECORD]
    assert repin.records_of("studies/other.py", root=repo) == []
