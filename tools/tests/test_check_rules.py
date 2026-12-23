# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""tools/check_rules.py and the job that runs it first: its files exist, a failure is reported and fails it."""
from pathlib import Path
import sys

import yaml

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools"))

import check_rules  # noqa: E402


def test_every_listed_file_exists_once():
    files = [file for group in check_rules.TESTS.values() for file in group]
    files += [arguments[0] for arguments in check_rules.COMMANDS.values()]
    assert len(files) == len(set(files)) and all((ROOT / file.split("::")[0]).is_file() for file in files)
    # the two that failed at the end of a source part
    assert {"tests/galerkin/test_layers.py", "tests/simcase/test_galerkin_imports.py"} <= set(files)


def test_a_failed_check_is_shown_with_its_command_and_fails_the_run(tmp_path, capfd):
    broken = tmp_path / "test_broken.py"
    broken.write_text("def test_x():\n    assert 1 == 2\n", encoding="utf-8")
    good, bad = ["-c", "print('quiet')"], ["-m", "pytest", "-q", "-p", "no:cacheprovider", str(broken)]
    assert check_rules.main({"good": good}) == 0
    assert "quiet" not in capfd.readouterr().out
    assert check_rules.main({"bad": bad, "good": good}) == 1
    out = capfd.readouterr().out
    assert "FAILED: bad" in out and "assert 1 == 2" in out and f"python {' '.join(bad)}" in out
    assert "ok: good" in out and "1 of 2 checks failed: bad" in out


def test_the_job_waits_for_nothing_and_the_gate_needs_it():
    jobs = yaml.safe_load((ROOT / ".github/workflows/validate.yml").read_text(encoding="utf-8"))["jobs"]
    job = jobs["repository-rules"]
    assert "needs" not in job and "continue-on-error" not in job and "strategy" not in job
    assert job["steps"][-1]["run"] == "python tools/check_rules.py" and "if" not in job["steps"][-1]
    assert "repository-rules" in jobs["tests"]["needs"]
    # the other jobs do not wait for it either
    assert not [name for name, other in jobs.items()
                if name != "tests" and "repository-rules" in str(other.get("needs", ""))]
