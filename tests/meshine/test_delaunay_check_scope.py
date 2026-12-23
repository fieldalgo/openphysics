# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The conforming-Delaunay check of ``conftest.py`` is on for this directory's tests and off for all others."""
import pathlib
import subprocess
import sys

HERE = pathlib.Path(__file__).resolve().parent

BODY = '''
import conftest_under_test as c
import meshine
import pytest


class _Bad:
    pass


@pytest.fixture(scope="module")
def early():
    return c._current["test"]


def test_generate(monkeypatch, early):
    monkeypatch.setattr(c, "_GENERATE", lambda *a, **k: _Bad())
    monkeypatch.setattr(c, "violations", lambda mesh: (1, 1))
    assert EXPECT == (early is not None)
    if EXPECT:
        with pytest.raises(AssertionError, match="not conforming Delaunay"):
            meshine.generate(None)
    else:
        assert isinstance(meshine.generate(None), _Bad)
'''


def test_only_this_directorys_tests_are_checked(tmp_path):
    inside, outside = tmp_path / "inside", tmp_path / "outside"
    for folder, expect in ((inside, True), (outside, False)):
        folder.mkdir()
        (folder / f"test_{folder.name}.py").write_text(BODY.replace("EXPECT", str(expect)), encoding="utf-8")
    text = (HERE / "conftest.py").read_text(encoding="utf-8")
    (inside / "conftest.py").write_text(
        text + "\nimport sys\nsys.modules['conftest_under_test'] = sys.modules[__name__]\n", encoding="utf-8")
    (inside / "delaunay_check.py").write_text((HERE / "delaunay_check.py").read_text(encoding="utf-8"),
                                              encoding="utf-8")
    run = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", str(inside), str(outside)],
                         cwd=tmp_path, capture_output=True, text=True, encoding="utf-8")
    assert run.returncode == 0 and "2 passed" in run.stdout, run.stdout + run.stderr
