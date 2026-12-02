# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Tests of the validate.yml job studio-3d-faces-browser that need no browser.

The job runs tools/studio_browser/model3d_faces_browser.mjs in Chromium against a real Studio
server; it is the only guard of six call sites of the Studio 3D page. Here:

(a) Playwright is pinned exactly in tools/studio_browser/package.json, and the lock file carries
    the same version with its integrity hash for playwright and playwright-core;
(b) the job skips draft-payload runs like every other job, installs the pinned Playwright with
    npm ci and its Chromium, starts Studio, runs the script and keeps its output whatever happens;
(c) every action is pinned by commit and no step may turn a failure into a pass;
(d) the tests gate needs the job and fails unless it succeeded (since its pull request and the next
    five main pushes were all green).
"""

import json
import re
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[2]
BROWSER = ROOT / "tools" / "studio_browser"
JOB = "studio-3d-faces-browser"
SCRIPT = "tools/studio_browser/model3d_faces_browser.mjs"


def load_job():
    workflow = yaml.safe_load((ROOT / ".github" / "workflows" / "validate.yml").read_text(encoding="utf-8"))
    return workflow, workflow["jobs"][JOB]


def test_playwright_is_pinned_exactly_with_its_integrity_hash():
    package = json.loads((BROWSER / "package.json").read_text(encoding="utf-8"))
    lock = json.loads((BROWSER / "package-lock.json").read_text(encoding="utf-8"))
    version = package["dependencies"]["playwright"]
    assert re.fullmatch(r"\d+\.\d+\.\d+", version), version
    assert package["private"] is True and list(package["dependencies"]) == ["playwright"]
    assert lock["packages"][""]["dependencies"] == {"playwright": version}
    for name in ("playwright", "playwright-core"):
        locked = lock["packages"][f"node_modules/{name}"]
        assert locked["version"] == version, (name, locked["version"])
        assert locked["license"] == "Apache-2.0", name
        assert locked["integrity"].startswith("sha512-"), name
        assert locked["resolved"] == f"https://registry.npmjs.org/{name}/-/{name}-{version}.tgz", name


def test_the_job_runs_the_script_against_a_local_studio_and_skips_drafts():
    _, job = load_job()
    assert job["if"] == "${{ github.event_name != 'pull_request' || !github.event.pull_request.draft }}"
    assert job["runs-on"] == "ubuntu-24.04" and job["timeout-minutes"] == 15
    runs = [(step.get("working-directory"), step["run"].strip()) for step in job["steps"] if "run" in step]
    assert ("tools/studio_browser", "npm ci") in runs
    assert ("tools/studio_browser", "npx playwright install --with-deps chromium") in runs
    script = [run for _, run in runs if SCRIPT in run]
    assert len(script) == 1, script
    assert "python -m simcase.studio --no-browser --port 8765" in script[0]
    assert f"node {SCRIPT} http://127.0.0.1:8765 " in script[0]
    uploads = [s for s in job["steps"] if s.get("uses", "").startswith("actions/upload-artifact@")]
    assert len(uploads) == 1 and uploads[0]["if"] == "always()" and uploads[0]["with"]["name"] == JOB
    cache = [s for s in job["steps"] if s.get("uses", "").startswith("actions/cache@")]
    assert len(cache) == 1 and "tools/studio_browser/package-lock.json" in cache[0]["with"]["key"]


def test_every_action_is_pinned_and_no_step_turns_a_failure_into_a_pass():
    _, job = load_job()
    assert "continue-on-error" not in job
    for step in job["steps"]:
        assert "continue-on-error" not in step, step.get("name") or step.get("uses")
        if "uses" in step:
            assert re.fullmatch(r"[\w./-]+@[0-9a-f]{40}", step["uses"]), step["uses"]


def test_the_tests_gate_needs_the_job():
    workflow, _ = load_job()
    assert JOB in workflow["jobs"]["tests"]["needs"]
    step = workflow["jobs"]["tests"]["steps"][-1]
    assert step["env"]["FACES_RESULT"] == "${{ needs.studio-3d-faces-browser.result }}"
    assert 'test "$FACES_RESULT" = success' in step["run"]
