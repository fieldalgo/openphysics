# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""tools/shards/kernel_tests.py: which tests a pull request also runs with a forced BLAS kernel."""
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools" / "shards"))
import kernel_tests  # noqa: E402
import openphysics_shard as shard  # noqa: E402

SOURCE = "packages/galerkin/src/galerkin/"


def test_changed_files_come_first_then_the_nearest_and_the_quickest(tmp_path, monkeypatch):
    (tmp_path / "t").mkdir()
    texts = {"t/test_stokes_a.py": "", "t/test_stokes_b.py": "", "t/test_flow.py": "from galerkin._stokes_common import x\n",
             "t/test_uses.py": "from galerkin import _stokes_common\n", "t/test_stokesian.py": "", "t/test_other.py": "",
             "t/test_changed.py": ""}
    for name, text in texts.items():
        (tmp_path / name).write_text(text, encoding="utf-8")
    monkeypatch.setattr(kernel_tests, "ROOT", tmp_path)
    seconds = {"t/test_stokes_a.py": 50.0, "t/test_stokes_b.py": 5.0, "t/test_flow.py": 3.0, "t/test_uses.py": 2.0,
               "t/test_stokesian.py": 1.0, "t/test_other.py": 1.0, "t/test_changed.py": 40.0}
    changed = {SOURCE + "_stokes_common.py", "t/test_changed.py", "docs/index.md", SOURCE + "__init__.py"}
    assert kernel_tests.choose(changed, seconds, 1000) == ["t/test_changed.py", "t/test_stokes_b.py", "t/test_stokes_a.py",
                                                          "t/test_uses.py", "t/test_flow.py"]
    assert kernel_tests.choose(changed, seconds, 50) == ["t/test_changed.py", "t/test_stokes_b.py", "t/test_uses.py",
                                                        "t/test_flow.py"]
    assert kernel_tests.choose({"docs/index.md"}, seconds, 1000) == []


@pytest.mark.parametrize("module, expected", [
    ("_stokes_common", "tests/galerkin/test_stokes_direct_acceptance.py"),        # failed with Haswell only, 2026-12-23
    ("explicit_dynamics3d", "tests/galerkin/test_explicit_dynamics3d_waves.py"),
])
def test_the_tests_of_a_module_of_this_checkout_fit(module, expected):
    seconds = kernel_tests.fast_seconds()
    chosen = kernel_tests.choose({f"{SOURCE}{module}.py"}, seconds, 240)
    assert expected in chosen and sum(seconds[file] for file in chosen) <= 240
    assert not set(chosen) & shard.load_cad_files()
