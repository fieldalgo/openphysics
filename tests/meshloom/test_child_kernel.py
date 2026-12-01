# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The check that a child process meshes with the test run's meshloom (``child_kernel``)."""

import json
import subprocess
import sys
from pathlib import Path

import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import child_kernel  # noqa: E402

HERE = Path(__file__).resolve().parent


def test_compare_names_what_differs():
    parent = child_kernel.identity()
    assert child_kernel.compare(parent, dict(parent)) == ""
    for key in ("package", "kernel", "sha256"):
        child = dict(parent, **{key: "other"})
        msg = child_kernel.compare(parent, child)
        assert key in msg and "not a mesher defect" in msg, msg
    assert "no meshloom identity" in child_kernel.compare(parent, None)


def test_a_child_started_with_env_reports_the_parents_meshloom():
    code = (f"import sys; sys.path.insert(0, {str(HERE)!r}); import child_kernel; child_kernel.report(); "
            "print('rest')")
    proc = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, encoding="utf-8",
                          env=child_kernel.env(), timeout=120)
    assert child_kernel.check(proc.stdout, proc.returncode, proc.stderr) == "rest"


def test_check_fails_on_another_kernel_and_on_a_missing_line():
    other = dict(child_kernel.identity(), sha256="0" * 64)
    with pytest.raises(AssertionError, match="different meshloom"):
        child_kernel.check(child_kernel.TAG + json.dumps(other) + "\nrest")
    with pytest.raises(AssertionError, match="no meshloom identity"):
        child_kernel.check("rest", 1, "Traceback ...")
