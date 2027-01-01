# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Tests for tools/preflight_tests.py: each file rule on planted sources, the range's file list on a
small git repository, and the empty-file rule through a real pytest collection."""

import importlib.util
import os
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
_spec = importlib.util.spec_from_file_location("preflight_tests", ROOT / "tools" / "preflight_tests.py")
preflight = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(preflight)


def messages(text):
    return [message.split(":")[0] for _line, message in preflight.source_problems(text)]


@pytest.mark.parametrize("text", [
    'import os, pytest\n@pytest.mark.skipif(not os.environ.get("X"), reason="opt in")\ndef test_a(): pass\n',
    'import os, pytest\nALL = os.environ.get("X") == "1"\nGATED = not ALL\n'
    '@pytest.mark.parametrize("n", [1, pytest.param(2, marks=pytest.mark.skipif(GATED, reason="r"))])\n'
    'def test_a(n): pass\n',
    'import pytest\nfrom os import getenv\npytestmark = pytest.mark.skipif(condition=getenv("X") is None, '
    'reason="r")\ndef test_a(): pass\n',
])
def test_a_skipif_on_the_environment_is_found(text):
    assert messages(text) == ["skipif on an environment variable"]


@pytest.mark.parametrize("text", [
    'from pathlib import Path\nROOT = Path(__file__).parents[2]\n'
    'JS = ROOT / "packages" / "simcase" / "src" / "simcase" / "x.js"\ndef test_a(): pass\n',
    'from pathlib import Path\ndef test_a():\n    Path("packages/simcase/src/simcase/slot_table.json").read_text()\n',
    'def test_a():\n    open("packages\\\\simcase\\\\src\\\\simcase\\\\a.json")\n',
])
def test_a_read_through_the_checkout_is_found(text):
    found = messages(text)
    assert len(found) == 1 and found[0].startswith("reads the checkout's package files")


@pytest.mark.parametrize("text", [
    # an opt-in row defined only when the variable is set; a skipif on anything else
    'import os, sys, pytest\nROWS = [1] + ([2] if os.environ.get("X") else [])\n'
    '@pytest.mark.skipif(sys.platform == "win32", reason="r")\n'
    '@pytest.mark.parametrize("n", ROWS)\ndef test_a(n): pass\n',
    # the imported package's files; documentation paths in docstrings and strings
    '"""See docs/packages/galerkin/x.md and packages/galerkin/src/galerkin/x.py."""\n'
    'from importlib import resources\nimport simcase\nfrom pathlib import Path\n'
    'JS = Path(simcase.__file__).parent / "studio" / "static" / "thermal.js"\n'
    'def test_a():\n    """Reads packages/simcase/src through the package."""\n'
    '    resources.files("simcase").joinpath("slot_table.json")\n'
    '    assert "docs/packages/galerkin/x.md"\n',
])
def test_the_allowed_forms_pass(text):
    assert preflight.source_problems(text) == []


def test_a_duplicate_basename_names_the_other_file():
    tracked = ["tests/a/test_x.py", "tests/b/test_x.py", "tests/a/test_y.py", "tests/a/helper_x.py"]
    assert preflight.duplicate_basenames(["tests/b/test_x.py", "tests/a/test_y.py"], tracked) == \
        {"tests/b/test_x.py": ["tests/a/test_x.py"]}


def git(repo, *args):
    env = dict(os.environ, GIT_AUTHOR_NAME="t", GIT_AUTHOR_EMAIL="t@example.invalid",
               GIT_COMMITTER_NAME="t", GIT_COMMITTER_EMAIL="t@example.invalid")
    return subprocess.run(["git", *args], cwd=repo, env=env, check=True, capture_output=True,
                          text=True).stdout.strip()


def test_the_range_lists_added_copied_and_renamed_test_files_at_its_end(tmp_path):
    repo = tmp_path / "repo"
    (repo / "tests").mkdir(parents=True)
    git(repo, "init", "-q")
    (repo / "tests" / "test_old.py").write_text("def test_a():\n    assert 1 == 1\n" * 5)
    (repo / "tests" / "test_kept.py").write_text("def test_b(): pass\n")
    git(repo, "add", ".")
    git(repo, "commit", "-q", "-m", "base")
    base = git(repo, "rev-parse", "HEAD")
    git(repo, "mv", "tests/test_old.py", "tests/test_renamed.py")
    (repo / "tests" / "test_new.py").write_text("def test_c(): pass\n")
    (repo / "tests" / "helper.py").write_text("X = 1\n")
    (repo / "tests" / "test_kept.py").write_text("def test_b(): assert True\n")
    git(repo, "add", ".")
    git(repo, "commit", "-q", "-m", "change")
    assert preflight.added_test_files(base, "HEAD", cwd=repo) == ["tests/test_new.py", "tests/test_renamed.py"]
    assert preflight.added_helper_files(base, "HEAD", cwd=repo) == ["tests/helper.py"]


def test_a_new_helper_that_reads_the_checkout_fails_the_check(tmp_path, monkeypatch):
    (tmp_path / "helper.py").write_text('STATIC = ROOT / "packages" / "simcase" / "src"\n')
    monkeypatch.setattr(preflight, "added_test_files", lambda base, head: [])
    monkeypatch.setattr(preflight, "added_helper_files", lambda base, head: ["helper.py"])
    monkeypatch.setattr(preflight, "git", lambda *args, **kwargs: "")
    said = []
    assert preflight.check("a", "b", tmp_path, run=False, out=said.append) == 1
    assert said[-1].startswith("FAIL helper.py:1: reads the checkout's package files")


def test_a_file_with_no_default_test_collects_nothing(tmp_path):
    tests = tmp_path / "tests"
    tests.mkdir()
    (tests / "test_gated.py").write_text(
        'import os, pytest\nif not os.environ.get("OPENPHYSICS_PREFLIGHT_PROBE"):\n'
        '    pytest.skip("opt in", allow_module_level=True)\ndef test_a(): pass\n')
    (tests / "test_plain.py").write_text("def test_b(): pass\n")
    env = dict(preflight.default_environment(), OPENPHYSICS_PREFLIGHT_PROBE="1")
    assert preflight.collected_counts(tmp_path, env, ["tests"])[1] == {"tests/test_gated.py": 1,
                                                                       "tests/test_plain.py": 1}
    os.environ["OPENPHYSICS_PREFLIGHT_PROBE"] = "1"
    try:
        code, counts, _ = preflight.collected_counts(tmp_path, preflight.default_environment(), ["tests"])
    finally:
        del os.environ["OPENPHYSICS_PREFLIGHT_PROBE"]
    assert code == 0 and counts == {"tests/test_plain.py": 1}


def test_a_range_must_be_given():
    with pytest.raises(SystemExit):
        preflight.main(["HEAD"])
