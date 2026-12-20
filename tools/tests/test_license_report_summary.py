# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Platform tests' license summary, and the Windows-only pins it audits."""
import importlib.util
from pathlib import Path

from packaging.requirements import Requirement

ROOT = Path(__file__).resolve().parents[2]
_spec = importlib.util.spec_from_file_location("license_report_summary", ROOT / "tools" / "license_report_summary.py")
summary_tool = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(summary_tool)

PENDING = ("torch 2.14.1+cpu: unrecorded bundled native library torch/lib/c10.dll; add a reviewed bundled_files "
           "entry to the inventory")
MOVED = ("jaxlib 0.12.0.1: jaxlib/_jax.so matches 'jaxlib/*.so', recorded for ['linux'], but is installed on macos; "
         "review and update it")
NEW = "pywin32-ctypes 0.2.3: no reviewed entry in tools/third_party_licenses.json"


def stderr(*messages):
    return "".join(f"LICENSE CHECK FAILED: {m}\n" for m in messages) + "Traceback: unrelated line\n"


def test_native_files_of_the_pending_distributions_are_known():
    text, new = summary_tool.summary(summary_tool.errors(stderr(PENDING, MOVED)), 1)
    assert new == 0
    assert "0 new, 2 known, not reviewed off Linux (pending decision)" in text
    assert "jaxlib 1, torch 1" in text
    assert PENDING in text and MOVED in text


def test_any_other_error_is_new():
    messages = summary_tool.errors(stderr(PENDING, NEW, "torch 2.14.1: no reviewed entry in tools/third_party_licenses.json"))
    text, new = summary_tool.summary(messages, 1)
    assert new == 2
    assert "New errors:" in text and NEW in text


def test_a_clean_run(tmp_path):
    path = tmp_path / "stderr.txt"
    path.write_text("", encoding="utf-8")
    assert summary_tool.main([str(path), "--status", "0"]) == 0
    path.write_text(stderr(NEW), encoding="utf-8")
    assert summary_tool.main([str(path), "--status", "1"]) == 1


def test_the_windows_only_pins_apply_on_windows_alone():
    """pywin32 (mcp) and pywin32-ctypes (keyring) are pinned for Windows; a marker typo would leave them unpinned
    there and change nothing visible, since mcp and keyring still pull them in."""
    lines = (ROOT / "tools" / "requirements-py312-linux.txt").read_text(encoding="utf-8").splitlines()
    pins = {r.name: r for r in (Requirement(line) for line in lines if line and not line.startswith("#"))}
    for name, version in (("pywin32", "312"), ("pywin32-ctypes", "0.2.3")):
        requirement = pins[name]
        assert str(requirement.specifier) == f"=={version}"
        assert requirement.marker.evaluate({"sys_platform": "win32"})
        assert not requirement.marker.evaluate({"sys_platform": "linux"})
        assert not requirement.marker.evaluate({"sys_platform": "darwin"})
    assert all(pins[name].marker is None for name in pins if name not in ("pywin32", "pywin32-ctypes"))
