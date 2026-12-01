# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Tests for .github/workflows/main-only.yml, the one definition of the main-only jobs.

The main-only jobs (meshloom's V26 in full, the stage 5 geometry checks in full and the Studio 3D
mesh job's W8) are written only in main-only.yml. validate.yml calls it on main pushes and manual
dispatch (job main-only, needed by the required tests gate), and validate-main-only.yml calls it on
its own manual dispatch. Until 2026-11-29 the geometry checks were one job, geometry3d-full, which
outgrew its 30-minute limit; they are now six family jobs that run at the same time. These tests:

- pin what the single geometry3d-full job ran (its pytest invocations per test file, their flags and
  every "check that it ran" assertion line, as written on 2026-11-29), plus the steps added after the
  split (marked where they are pinned), and require the families to run exactly that: each test file once with the same flags, each assertion line in exactly one family,
  the skipped/failures/errors line in every family, OPENPHYSICS_GEOMETRY3D_FULL=1 on every step that
  runs pytest, and every file a family runs copied in that family; the modules a family copies but
  does not run are pinned (HELPERS), and pytest gets explicit files only, so a helper is never
  collected and no file runs twice; no job or step sets continue-on-error, which would turn a
  failure into a pass;
- require main-only.yml's gate to need every other job of the file (a job added without it fails),
  and run the gate with bash: one skipped, cancelled or failed job fails it, and through the caller's
  result the required tests gate of validate.yml (simulated as in test_validate_gate.py);
- require that validate.yml defines none of these jobs itself, that both callers use the same file,
  and that no job can produce a check named like a required check: called jobs show as
  "<caller> / <job>", the callers are main-only and dispatch-main-only, and no job id or name in
  either file is a required check's name, so no composed name can equal one either.
"""

import copy
import os
import re
import shlex
import subprocess
from pathlib import Path

import pytest
import yaml

from test_validate_gate import context, evaluate, needs as gate_needs, render, run_gate

ROOT = Path(__file__).resolve().parents[2]
WORKFLOWS = ROOT / ".github" / "workflows"
REQUIRED_CHECKS = {"tests"}
FAMILIES = ["geometry3d-full-g1-boxes", "geometry3d-full-g1p-prisms", "geometry3d-full-curved-builders",
            "geometry3d-full-cavity", "geometry3d-full-estimate", "geometry3d-full-count-transient"]
OTHER_MAIN_ONLY = ["meshloom-v26-wheel", "meshloom-v26", "meshloom-v26-compare", "studio-mesh3d-w8"]
# What geometry3d-full ran before the split: each test file and the pytest flags it ran with (the
# --junitxml path aside), and the "check that it ran" assertion lines of its JUnit checks.
BEFORE_FILES = {
    "test_geometry_engine3d.py": "-q -ra -p no:cacheprovider",
    "test_geometry_engine3d_curved.py": "-q -ra -p no:cacheprovider",
    "test_geometry_engine3d_extrude.py": "-q -ra -p no:cacheprovider",
    "test_thermal_steady3d_builders.py": "-q -ra -p no:cacheprovider",
    "test_geometry_cavity3d.py": "-q -ra -s -p no:cacheprovider -o junit_family=legacy",
    "test_mesh3d_estimate_thin.py": "-q -ra -s -p no:cacheprovider",
    "test_mesh3d_estimate_transition.py": "-q -ra -s -p no:cacheprovider",
    "test_mesh3d_count_limit.py": "-q -ra -s -p no:cacheprovider -k a1",
    "test_thermal_transient3d_main.py": "-q -ra -s -p no:cacheprovider",
    # added after the split: slice 6's stored-reference ladder, in geometry3d-full-curved-builders
    "test_reference_geometry3d_slice6.py": "-q -ra -p no:cacheprovider",
}
# Modules each family copies but does not run (the files it runs import them; before the split every
# step shared one directory, so they were there anyway).
HELPERS = {
    "geometry3d-full-g1-boxes": set(),
    "geometry3d-full-g1p-prisms": {"test_geometry_engine3d.py", "test_geometry_engine3d_curved.py",
                                   "geometry3d_slice1_digests.json"},
    "geometry3d-full-curved-builders": {"test_geometry_engine3d.py", "geometry3d_slice1_digests.json",
                                        "reference_loader.py", "c9_block_cavity.json", "heat_spreader_box_via.json"},
    "geometry3d-full-cavity": set(),
    "geometry3d-full-estimate": {"test_geometry_engine3d.py", "mesh3d_estimate_g5_main.json"},
    "geometry3d-full-count-transient": set(),
}
COUNTS_LINE = 'assert counts == {"skipped": 0, "failures": 0, "errors": 0}, counts'
BEFORE_ASSERTIONS = [
    "assert len(g1) == 200, len(g1)",
    'assert sorted(g89) == ["test_g8_cylinder_volume_converges", "test_g9_sphere_volume_converges"], g89',
    "assert len(p23) == 3, p23",
    "assert len(g1p) == 200, len(g1p)",
    "assert check in names, (check, sorted(names))",
    "assert (len(g1), len(g2)) == (9, 10), (g1, g2)",
    'assert "test_g3_card1_oxide_and_via_at_1_7_um" in names, names',
    'assert "test_a1_the_oxide_controlled_card_at_3_4_um_over_its_limit_is_refused_after_meshing" in names, sorted(names)',
    "assert len(names) == 1, sorted(names)",
    'assert names == ["test_the_series_tends_to_the_exact_steady_profile",',
    # added after the split, with slice 6's step
    'assert "test_hs1_main_tier_ladder" in names, names',
]


def load(name):
    workflow = yaml.safe_load((WORKFLOWS / name).read_text(encoding="utf-8"))
    workflow["on"] = workflow.pop(True, workflow.get("on"))
    return workflow


def pytest_calls(script):
    """(files, flags) of each python -m pytest command in a run script, continuation lines joined."""
    joined = re.sub(r"\\\n\s*", " ", script)
    calls = []
    for line in joined.splitlines():
        line = line.strip()
        if not line.startswith("python -m pytest"):
            continue
        words = shlex.split(line)[3:]
        files = [w for w in words if w.endswith(".py")]
        flags = [w for w in words if not w.endswith(".py") and not w.startswith("--junitxml")]
        # explicit files only: a directory or "." would also collect the copied helper modules
        assert not any(w in (".", "./") or w.endswith("/") for w in words), line
        calls.append((files, " ".join(flags)))
    return calls


def copied(script):
    joined = re.sub(r"\\\n\s*", " ", script)
    names = set()
    for line in joined.splitlines():
        line = line.strip()
        if line.startswith("cp "):
            names.update(Path(w).name for w in shlex.split(line)[1:-1])
    return names


def assertion_lines(script):
    return [line.strip() for line in script.splitlines() if line.strip().startswith("assert ")]


def check(main_only, validate, dispatch):
    jobs = main_only["jobs"]
    assert set(main_only["on"]) == {"workflow_call"}
    assert main_only["permissions"] == {"contents": "read"}
    # no job or step may turn a failure into a pass
    for job_id, job in jobs.items():
        assert "continue-on-error" not in job, job_id
        for step in job.get("steps", []):
            assert "continue-on-error" not in step, (job_id, step.get("name") or step.get("uses"))
    # the families run exactly what geometry3d-full ran
    assert [j for j in jobs if j.startswith("geometry3d-")] == FAMILIES
    ran, asserted, artifacts = {}, [], []
    for family in FAMILIES:
        job = jobs[family]
        assert job["needs"] == "meshloom-v26-wheel" and job["timeout-minutes"] == 30, family
        steps = [s for s in job["steps"] if "run" in s]
        family_copied, family_ran = set(), set()
        for step in steps:
            family_copied |= copied(step["run"])
            calls = pytest_calls(step["run"])
            if calls:
                assert step.get("env", {}).get("OPENPHYSICS_GEOMETRY3D_FULL") == "1", (family, step["name"])
                lines = assertion_lines(step["run"])
                assert COUNTS_LINE in lines, (family, step["name"])
                asserted += [line for line in lines if line != COUNTS_LINE]
            for files, flags in calls:
                for name in files:
                    assert name not in ran, ("run twice", name)
                    ran[name] = flags
                    family_ran.add(name)
        assert family_ran and family_ran <= family_copied, (family, family_ran - family_copied)
        assert family_copied - family_ran == HELPERS[family], (family, family_copied - family_ran)
        uploads = [s for s in job["steps"] if str(s.get("uses", "")).startswith("actions/upload-artifact@")]
        assert len(uploads) == 1 and uploads[0]["with"]["name"] == family, family
        artifacts.append(uploads[0]["with"]["name"])
    assert ran == BEFORE_FILES, ran
    assert sorted(asserted) == sorted(BEFORE_ASSERTIONS), asserted
    assert len(set(artifacts)) == len(artifacts)
    # the gate needs every other job and fails unless each succeeded
    gate = jobs["gate"]
    others = [j for j in jobs if j != "gate"]
    assert gate["needs"] == others, gate["needs"]
    assert gate["if"] == "${{ always() }}"
    assert set(others) == set(FAMILIES + OTHER_MAIN_ONLY), others
    # one definition: validate.yml defines none of these jobs and calls the file on non-PR events
    assert not set(others) & set(validate["jobs"]), set(others) & set(validate["jobs"])
    caller = validate["jobs"]["main-only"]
    assert caller == {"if": "github.event_name != 'pull_request'", "uses": "./.github/workflows/main-only.yml"}, caller
    assert "main-only" in validate["jobs"]["tests"]["needs"]
    assert set(dispatch["on"]) == {"workflow_dispatch"}
    assert dispatch["jobs"]["dispatch-main-only"] == {"uses": "./.github/workflows/main-only.yml"}
    assert dispatch["jobs"]["main-only-gate"]["needs"] == "dispatch-main-only"
    # no check can be named like a required check
    for workflow in (main_only, dispatch):
        for job_id, job in workflow["jobs"].items():
            assert job_id not in REQUIRED_CHECKS and job.get("name", job_id) not in REQUIRED_CHECKS, job_id
    for caller_id in ("main-only", "dispatch-main-only"):
        for job_id, job in jobs.items():
            assert f"{caller_id} / {job.get('name', job_id)}" not in REQUIRED_CHECKS


def inner_results(main_only, names):
    """Each inner job's result when every job that runs succeeds; if-false jobs and their dependants skip."""
    jobs, results = main_only["jobs"], {}
    for job_id, job in jobs.items():
        if job_id == "gate":
            continue
        need = job.get("needs", [])
        need = [need] if isinstance(need, str) else need
        skipped = ("if" in job and not evaluate(str(job["if"]), names)) or any(
            results[n] != "success" for n in need)
        results[job_id] = "skipped" if skipped else "success"
    return results


def run_inner_gate(main_only, results):
    step = main_only["jobs"]["gate"]["steps"][-1]
    names = {f"needs.{job}.result": result for job, result in results.items()}
    env = {**os.environ, **{k: render(v, names) for k, v in step["env"].items()}}
    return subprocess.run(["bash", "-e", "-c", step["run"]], env=env, capture_output=True, text=True).returncode


def outer_gate_passes(main_only, validate, results):
    caller = "success" if run_inner_gate(main_only, results) == 0 else "failure"
    names = context("push", "refs/heads/main", False, gate_needs(**{"main-only": caller}))
    return run_gate(validate, names)[0] == 0


def test_main_only_is_one_definition_and_the_families_run_what_geometry3d_full_ran():
    check(load("main-only.yml"), load("validate.yml"), load("validate-main-only.yml"))


@pytest.mark.parametrize("outcome", ["skipped", "cancelled", "failure"])
def test_one_main_only_job_not_succeeding_fails_the_required_gate(outcome):
    main_only, validate = load("main-only.yml"), load("validate.yml")
    results = inner_results(main_only, context("push", "refs/heads/main"))
    assert set(results.values()) == {"success"}
    assert outer_gate_passes(main_only, validate, results)
    for job in results:
        assert not outer_gate_passes(main_only, validate, {**results, job: outcome}), job


def mutated(change):
    workflows = [load("main-only.yml"), load("validate.yml"), load("validate-main-only.yml")]
    change(*workflows)
    return workflows


def family_removed(m, v, d):
    del m["jobs"]["geometry3d-full-cavity"]
    m["jobs"]["gate"]["needs"].remove("geometry3d-full-cavity")


def file_dropped(m, v, d):
    step = m["jobs"]["geometry3d-full-estimate"]["steps"][-2]
    step["run"] = step["run"].replace(" test_mesh3d_estimate_transition.py \\\n", " \\\n", 1)


def assertion_dropped(m, v, d):
    step = next(s for s in m["jobs"]["geometry3d-full-g1p-prisms"]["steps"] if "g1p" in s.get("run", ""))
    step["run"] = step["run"].replace("assert len(g1p) == 200, len(g1p)", "print(len(g1p))")


def env_removed(m, v, d):
    step = next(s for s in m["jobs"]["geometry3d-full-g1-boxes"]["steps"] if "pytest" in s.get("run", ""))
    del step["env"]


def job_added_without_gate(m, v, d):
    m["jobs"]["geometry3d-full-extra"] = copy.deepcopy(m["jobs"]["geometry3d-full-cavity"])


def job_back_in_validate(m, v, d):
    v["jobs"]["studio-mesh3d-w8"] = copy.deepcopy(m["jobs"]["studio-mesh3d-w8"])


def callers_differ(m, v, d):
    d["jobs"]["dispatch-main-only"]["uses"] = "./.github/workflows/main-only-copy.yml"


def gate_named_tests(m, v, d):
    d["jobs"]["main-only-gate"]["name"] = "tests"


def job_continues_on_error(m, v, d):
    m["jobs"]["geometry3d-full-g1-boxes"]["continue-on-error"] = True


def step_continues_on_error(m, v, d):
    step = next(s for s in m["jobs"]["geometry3d-full-cavity"]["steps"] if "pytest" in s.get("run", ""))
    step["continue-on-error"] = True


def helper_collected(m, v, d):
    step = next(s for s in m["jobs"]["geometry3d-full-g1p-prisms"]["steps"] if "pytest" in s.get("run", ""))
    step["run"] = step["run"].replace("cacheprovider test_geometry_engine3d_extrude.py",
                                      "cacheprovider test_geometry_engine3d.py test_geometry_engine3d_extrude.py")


def directory_collected(m, v, d):
    step = next(s for s in m["jobs"]["geometry3d-full-cavity"]["steps"] if "pytest" in s.get("run", ""))
    step["run"] = step["run"].replace("test_geometry_cavity3d.py --junitxml", "test_geometry_cavity3d.py . --junitxml")


@pytest.mark.parametrize("change", [family_removed, file_dropped, assertion_dropped, env_removed,
                                    job_added_without_gate, job_back_in_validate, callers_differ,
                                    gate_named_tests, helper_collected, directory_collected,
                                    job_continues_on_error, step_continues_on_error])
def test_mutations_fail(change):
    with pytest.raises(AssertionError):
        check(*mutated(change))


def test_an_inner_job_with_if_false_fails_the_required_gate():
    main_only, validate = load("main-only.yml"), load("validate.yml")
    main_only["jobs"]["geometry3d-full-g1p-prisms"]["if"] = "false"
    results = inner_results(main_only, context("push", "refs/heads/main"))
    assert results["geometry3d-full-g1p-prisms"] == "skipped"
    assert not outer_gate_passes(main_only, validate, results)


def test_the_outer_gate_needs_main_only():
    validate = load("validate.yml")
    validate["jobs"]["tests"]["needs"].remove("main-only")
    with pytest.raises(AssertionError):
        check(load("main-only.yml"), validate, load("validate-main-only.yml"))
