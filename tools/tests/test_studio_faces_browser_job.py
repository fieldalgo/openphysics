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
    five main pushes were all green);
(e) since 2026-12-03 the job also runs model3d_builder_browser.mjs and model3d_heat_browser.mjs,
    each after the faces check whatever its result, and every one of the three steps starts its own
    Studio server on its own port, fails if that port already answers, and stops its server when it
    ends; the job keeps the three output folders;
(f) it also runs model3d_recovery_browser.mjs (the 3D model in browser recovery) the same way, on
    port 8768, and keeps its folder too;
(g) open_document_browser.mjs (bare JSON documents opened and run), on port 8769;
(h) typing_browser.mjs (a field typed in while the server answers), on port 8770, and page_files_browser.mjs
    (Save and Export on the pages of their own), on port 8771;
(i) unsaved_browser.mjs (nothing typed or changed on those pages goes without a word), on port 8772.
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
    assert ("tools/studio_browser", "npx playwright install chromium") in runs
    lacking = next(s for s in job["steps"] if s.get("id") == "chromium-packages")
    assert "npx playwright install-deps --dry-run chromium" in lacking["run"]
    install = next(s for s in job["steps"] if s.get("uses") == "./.github/actions/apt-packages")
    assert install["with"]["packages"] == "${{ steps.chromium-packages.outputs.names }}"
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
    steps = list(job["steps"])
    for step in job["steps"]:  # an action of this repository comes with the checkout; its own steps count too
        if step.get("uses", "").startswith("./"):
            local = yaml.safe_load((ROOT / step["uses"] / "action.yml").read_text(encoding="utf-8"))
            steps += local["runs"]["steps"]
    for step in steps:
        assert "continue-on-error" not in step, step.get("name") or step.get("uses")
        if "uses" in step and not step["uses"].startswith("./"):
            assert re.fullmatch(r"[\w./-]+@[0-9a-f]{40}", step["uses"]), step["uses"]


def test_the_tests_gate_needs_the_job():
    workflow, _ = load_job()
    assert JOB in workflow["jobs"]["tests"]["needs"]
    step = workflow["jobs"]["tests"]["steps"][-1]
    assert step["env"]["FACES_RESULT"] == "${{ needs.studio-3d-faces-browser.result }}"
    assert 'test "$FACES_RESULT" = success' in step["run"]


BROWSER_STEPS = {
    "tools/studio_browser/model3d_faces_browser.mjs": (8765, "faces-browser"),
    "tools/studio_browser/model3d_builder_browser.mjs": (8766, "model3d-builder-browser"),
    "tools/studio_browser/model3d_heat_browser.mjs": (8767, "model3d-heat-browser"),
    "tools/studio_browser/model3d_recovery_browser.mjs": (8768, "model3d-recovery-browser"),
    "tools/studio_browser/open_document_browser.mjs": (8769, "open-document-browser"),
    "tools/studio_browser/typing_browser.mjs": (8770, "typing-browser"),
    "tools/studio_browser/page_files_browser.mjs": (8771, "page-files-browser"),
    "tools/studio_browser/unsaved_browser.mjs": (8772, "unsaved-browser"),
    "tools/studio_browser/sweep_browser.mjs": (8773, "sweep-browser"),
}

# scripts that run in the step of another, against its server
SAME_SERVER = {"tools/studio_browser/unsaved_browser.mjs": ["tools/studio_browser/open_asks_browser.mjs"]}


def test_each_browser_script_has_its_own_step_server_port_and_folder():
    _, job = load_job()
    steps = [s for s in job["steps"] if "run" in s and "node tools/studio_browser/" in s["run"]]
    names = [s["name"] for s in steps]
    assert len(steps) == len(BROWSER_STEPS) and len(set(names)) == len(names), names
    for step, (script, (port, folder)) in zip(steps, BROWSER_STEPS.items()):
        run = step["run"]
        lines = [line.strip() for line in run.splitlines()]
        assert """trap 'kill "$server" 2>/dev/null; wait "$server" 2>/dev/null || true' EXIT""" in lines, step["name"]
        assert f"if curl -s -o /dev/null http://127.0.0.1:{port}/; then" in lines, step["name"]
        shared = SAME_SERVER.get(script, [])
        assert run.count("tools/studio_browser/") == 1 + len(shared) and script in run, step["name"]
        for other in shared:                  # its failure fails the step, and the first script's does not keep it from running
            assert f"node {other} http://127.0.0.1:{port} " in run and run.count("|| status=$?") == 1 + len(shared), step["name"]
            assert lines[-1] == 'exit "$status"', step["name"]
        assert f'out="$RUNNER_TEMP/{folder}"' in run, step["name"]
        guard = run.index(f"if curl -s -o /dev/null http://127.0.0.1:{port}/; then")
        start = run.index(f"python -m simcase.studio --no-browser --port {port} ")
        assert guard < start and "exit 1" in run[guard:start], step["name"]
        trap = run.index("""trap 'kill "$server" 2>/dev/null; wait "$server" 2>/dev/null || true' EXIT""")
        assert start < trap < run.index(f"node {script} http://127.0.0.1:{port} \"$out\""), step["name"]
        assert 'kill -0 "$server" ||' in run, step["name"]
    assert "if" not in steps[0]
    assert all(step["if"] == "success() || failure()" for step in steps[1:])
    upload = [s for s in job["steps"] if s.get("uses", "").startswith("actions/upload-artifact@")][0]
    paths = upload["with"]["path"].splitlines()
    assert paths == [f"${{{{ runner.temp }}}}/{folder}/" for _, folder in BROWSER_STEPS.values()], paths
