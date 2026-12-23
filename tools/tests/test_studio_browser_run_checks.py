# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""tools/studio_browser/run_checks.py: its lists name the folder's scripts, and the workflow runs what it says."""
import importlib.util
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location("run_checks", ROOT / "tools" / "studio_browser" / "run_checks.py")
checks = importlib.util.module_from_spec(spec)
spec.loader.exec_module(checks)
WORKFLOWS = ROOT / ".github" / "workflows"
WORKFLOW = (WORKFLOWS / "validate.yml").read_text(encoding="utf-8")


def test_every_named_script_is_in_the_folder():
    names = {p.name for p in (ROOT / "tools" / "studio_browser").glob("*.mjs")}
    listed = [*checks.HELPERS, *checks.IN_WORKFLOWS, *(n for n, _ in checks.INSTALLED), *checks.FAST]
    assert sorted(set(listed) - names) == []


def test_the_fast_checks_are_page_checks_and_the_lists_do_not_overlap():
    pages = set(checks.page_checks())
    assert set(checks.FAST) <= pages
    installed = {n for n, _ in checks.INSTALLED}
    assert not (set(checks.HELPERS) & set(checks.IN_WORKFLOWS)) and not (installed & set(checks.IN_WORKFLOWS))
    assert not (pages & (set(checks.HELPERS) | set(checks.IN_WORKFLOWS) | installed))


def test_the_workflows_checks_are_the_ones_they_run_by_name():
    text = "".join(p.read_text(encoding="utf-8") for p in sorted(WORKFLOWS.glob("*.yml")))
    named = set(re.findall(r"node (?:\S*/)?tools/studio_browser/([\w-]+\.mjs)", text))
    assert named <= set(checks.IN_WORKFLOWS)
    assert "python tools/studio_browser/run_checks.py --fast" in WORKFLOW


def test_the_fast_budget_stops_a_slow_check(tmp_path, monkeypatch):
    # a check that would run past the budget is stopped there and the run fails
    monkeypatch.setattr(checks, "FAST", ("slow.mjs",))
    monkeypatch.setattr(checks, "FAST_BUDGET_SECONDS", 0.5)
    monkeypatch.setattr(checks, "HERE", tmp_path)
    (tmp_path / "slow.mjs").write_text("setTimeout(()=>{}, 5000);\n", encoding="utf-8")

    class Stub:
        url = "http://127.0.0.1:1"

        def __init__(self, log):
            pass

        def __enter__(self):
            return self

        def __exit__(self, *exc):
            pass

    monkeypatch.setattr(checks, "Server", Stub)
    assert checks.fast(tmp_path) is False
