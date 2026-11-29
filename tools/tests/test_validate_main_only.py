# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Tests for .github/workflows/validate-main-only.yml, the narrow manual dispatch.

The workflow holds copies of the validate.yml jobs that a pull_request run does not run,
plus the dispatch-only units-batch-equivalence, and its own gate named main-only. The tests
compare the two files, so they also fail when validate.yml later changes a copied job and the
copy is not updated, or when validate.yml gains a main-only job the copy lacks:

- every copied job equals validate.yml's job of the same id in every key but needs and if;
- the job set is exactly (jobs of a push run) - (jobs of a pull_request run), found by
  evaluating validate.yml's if expressions, plus units-batch-equivalence and the gate;
- no job id or name equals a required check's name, and the trigger is workflow_dispatch only.
"""

import copy
import re
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[2]
VALIDATE = ROOT / ".github" / "workflows" / "validate.yml"
MAIN_ONLY = ROOT / ".github" / "workflows" / "validate-main-only.yml"
# The required status checks of the main ruleset (CONTRIBUTING.md: the single required check).
REQUIRED_CHECKS = {"tests"}
GATE = "main-only"
GATED = ["meshloom-v26-wheel", "meshloom-v26", "meshloom-v26-compare", "geometry3d-full",
         "studio-mesh3d-w8"]
DISPATCH_ONLY = {"units-batch-equivalence"}
# Keys a copy may change: none is needed today, since the copied if expressions hold on a
# dispatch, but needs and if are the ones whose meaning depends on the workflow around the job.
MAY_DIFFER = {"needs", "if"}


def load(path):
    workflow = yaml.safe_load(path.read_text(encoding="utf-8"))
    # PyYAML reads the key on as the boolean True.
    workflow["on"] = workflow.pop(True, workflow.get("on"))
    return workflow


def evaluate(expression, context):
    """Evaluate the subset of GitHub expression syntax validate.yml's job if values use."""
    text = expression.strip()
    if text.startswith("${{") and text.endswith("}}"):
        text = text[3:-2]
    names = {"github.event_name": context["event_name"],
             "github.event.pull_request.draft": context.get("draft", False)}
    for name, value in context.get("inputs", {}).items():
        names["inputs." + name] = value

    def lookup(match):
        name = match.group(0)
        if name in ("always", "true", "false"):
            return {"always": "always", "true": "True", "false": "False"}[name]
        if name not in names:
            # Not an AssertionError, so an unknown name cannot pass for a failed check.
            raise ValueError(f"unknown name in if: {name}")
        return repr(names[name])

    parts = re.split(r"('[^']*')", text)
    for i in range(0, len(parts), 2):  # outside the quoted strings
        part = re.sub(r"[A-Za-z_][\w.-]*(?:\.[\w-]+)*", lookup, parts[i])
        part = part.replace("&&", " and ").replace("||", " or ")
        parts[i] = re.sub(r"!(?!=)", " not ", part)
    text = "".join(parts)
    return bool(eval(text, {"__builtins__": {}}, {"always": lambda: True}))


def selected(workflow, context):
    """Job ids that run (are not skipped by if) in this context; needs are followed."""
    jobs = workflow["jobs"]
    result = set()
    for job_id, job in jobs.items():
        if "if" in job and not evaluate(str(job["if"]), context):
            continue
        needs = job.get("needs", [])
        needs = [needs] if isinstance(needs, str) else needs
        # A job whose if has always() runs whatever its needs did; otherwise a skipped need
        # skips it (no job here depends on a skipped one without always()).
        if "always()" not in str(job.get("if", "")) and not all(
                need in result or "if" not in jobs[need] or evaluate(str(jobs[need]["if"]), context)
                for need in needs):
            continue
        result.add(job_id)
    return result


# On push and pull_request the dispatch inputs are absent (null, which is false).
PUSH = {"event_name": "push", "inputs": {"panel_studies": False}}
PULL_REQUEST = {"event_name": "pull_request", "draft": False, "inputs": {"panel_studies": False}}


def check(validate, main_only):
    """All the assertions, on parsed workflows, so mutations can be tested too."""
    assert set(main_only["on"]) == {"workflow_dispatch"}, main_only["on"]
    assert main_only["permissions"] == {"contents": "read"}
    concurrency = main_only["concurrency"]
    assert concurrency["group"] == "validation-main-only-${{ github.ref }}"
    assert concurrency["queue"] == "single"
    assert concurrency["cancel-in-progress"] == "${{ github.ref != 'refs/heads/main' }}"
    main_only_jobs = (selected(validate, PUSH) - selected(validate, PULL_REQUEST))
    assert main_only_jobs == set(GATED), sorted(main_only_jobs)
    assert set(main_only["jobs"]) == main_only_jobs | DISPATCH_ONLY | {GATE}, sorted(main_only["jobs"])
    for job_id, job in main_only["jobs"].items():
        assert job_id not in REQUIRED_CHECKS and job.get("name", job_id) not in REQUIRED_CHECKS, job_id
        if job_id == GATE:
            continue
        original = validate["jobs"][job_id]
        keys = (set(job) | set(original)) - MAY_DIFFER
        for key in sorted(keys):
            assert job.get(key) == original.get(key), (job_id, key)
    gate = main_only["jobs"][GATE]
    assert gate["name"] == GATE
    assert gate["needs"] == GATED
    assert gate["if"] == "${{ always() }}"
    run = gate["steps"][-1]["run"]
    assert run.strip() == 'test "$RESULTS" = "success success success success success"'
    results = gate["steps"][-1]["env"]["RESULTS"].split()
    assert results == ["${{", "needs.meshloom-v26-wheel.result", "}}", "${{", "needs.meshloom-v26.result",
                       "}}", "${{", "needs.meshloom-v26-compare.result", "}}", "${{",
                       "needs.geometry3d-full.result", "}}", "${{", "needs.studio-mesh3d-w8.result", "}}"]


def test_main_only_workflow_copies_exactly_the_main_only_jobs():
    check(load(VALIDATE), load(MAIN_ONLY))


def test_the_pull_request_and_push_job_sets_of_validate_are_the_ones_measured():
    validate = load(VALIDATE)
    assert selected(validate, PULL_REQUEST) == {
        "linux-py312", "linux-py312-tests", "installed-tests", "blas-kernels", "installed-platforms",
        "tests"}
    assert selected(validate, PUSH) == selected(validate, PULL_REQUEST) | set(GATED)
    assert selected(validate, {"event_name": "workflow_dispatch", "inputs": {"panel_studies": False}}) == (
        selected(validate, PUSH) | DISPATCH_ONLY)


def mutated(change):
    validate, main_only = load(VALIDATE), load(MAIN_ONLY)
    change(validate, main_only)
    return validate, main_only


def change_step(validate, main_only):
    main_only["jobs"]["geometry3d-full"]["steps"][-2]["run"] += "\necho changed"


def change_validate_step(validate, main_only):
    validate["jobs"]["meshloom-v26"]["timeout-minutes"] = 91


def drop_main_only_job(validate, main_only):
    del main_only["jobs"]["studio-mesh3d-w8"]


def add_pull_request_job(validate, main_only):
    main_only["jobs"]["blas-kernels"] = copy.deepcopy(validate["jobs"]["blas-kernels"])


def rename_gate_tests(validate, main_only):
    main_only["jobs"][GATE]["name"] = "tests"


def gate_id_tests(validate, main_only):
    main_only["jobs"]["tests"] = main_only["jobs"].pop(GATE)


def new_main_only_job_in_validate(validate, main_only):
    validate["jobs"]["meshloom-v27"] = copy.deepcopy(validate["jobs"]["meshloom-v26-compare"])


def add_push_trigger(validate, main_only):
    main_only["on"]["push"] = {"branches": ["main"]}


def gate_drops_a_need(validate, main_only):
    main_only["jobs"][GATE]["needs"] = GATED[:-1]


@pytest.mark.parametrize("change", [
    change_step, change_validate_step, drop_main_only_job, add_pull_request_job, rename_gate_tests,
    gate_id_tests, new_main_only_job_in_validate, add_push_trigger, gate_drops_a_need])
def test_mutations_fail(change):
    with pytest.raises(AssertionError):
        check(*mutated(change))
