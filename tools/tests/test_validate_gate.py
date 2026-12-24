# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Tests that validate.yml's required tests gate never concludes skipped on a pull request.

A job skipped by its if reports success for a required check, and GitHub evaluates only the
newest check suite of a workflow on the head commit. On 2026-11-29 the opened event of #490 (a
draft) created its run after the ready_for_review run of the same head, cancelled it through the
concurrency group and skipped every job, the gate included, so the pull request read as mergeable
with no test run. These tests pin the fix:

(a) the gate job's if is always(), with no draft term;
(b) its first step refuses a draft-payload pull_request run with words and exit 1;
(c) the gate's steps, run with bash for simulated job results, fail a draft-payload run and keep
    today's verdicts for push, manual dispatch and non-draft pull requests;
(d) every other job is still skipped on a draft-payload run;
(e) the concurrency group is today's string for push, dispatch and non-draft pull requests and a
    different one (suffix -draft) for a draft-payload run, so it cannot cancel a real run;
(f) on main a newer push replaces the waiting run and never cancels the running one.
"""

import copy
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[2]
VALIDATE = ROOT / ".github" / "workflows" / "validate.yml"
GATE = "tests"
DRAFT_MESSAGE = ("This run was triggered while the pull request was a draft; "
                 "mark it ready for review to validate.")
PR_JOBS = ["repository-rules", "cad-worker", "linux-py312", "linux-py312-tests", "linux-py312-cad-tests", "blas-kernels",
           "studio-3d-faces-browser"]
# The caller of .github/workflows/main-only.yml, whose own gate fails it unless every main-only job
# succeeded (tools/tests/test_main_only_split.py), and the installed-wheel jobs: pull requests skip all three.
MAIN_ONLY_JOBS = ["main-only", "installed-tests", "installed-platforms"]


def _bash():
    """The bash of a GitHub ``shell: bash`` step. On Windows that is Git's: a bare "bash" makes
    CreateProcess search System32 first, where bash.exe is the WSL launcher (on a runner without a
    WSL distribution it prints that none is installed and exits 1)."""
    if os.name != "nt":
        return "bash"
    system = os.path.normcase(os.path.abspath(os.environ.get("SystemRoot", r"C:\Windows")))
    for folder in filter(None, os.environ.get("PATH", "").split(os.pathsep)):
        found = shutil.which("bash", path=folder)
        if found and not os.path.normcase(os.path.abspath(found)).startswith(system + os.sep):
            return found
    return "bash"  # none on PATH: the run fails and its output says why


BASH = _bash()


def load(path=VALIDATE):
    workflow = yaml.safe_load(path.read_text(encoding="utf-8"))
    workflow["on"] = workflow.pop(True, workflow.get("on"))
    return workflow


def context(event, ref, draft=False, needs=None):
    return {"github.event_name": event, "github.ref": ref, "github.workflow": "Validate packages",
            "github.event.pull_request.draft": draft if event == "pull_request" else None,
            "inputs.panel_studies": False if event == "workflow_dispatch" else None,
            "inputs.installed_slow_tests": False if event == "workflow_dispatch" else None,
            "vars.INSTALLED_SLOW_TESTS": "",
            **{f"needs.{job}.result": result for job, result in (needs or {}).items()}}


def evaluate(expression, names):
    """GitHub expression subset: names, quoted strings, == != && || ! () and always()."""
    text = expression.strip()
    if text.startswith("${{") and text.endswith("}}"):
        text = text[3:-2]

    def lookup(match):
        name = match.group(0)
        if name in ("always", "true", "false", "null"):
            return {"always": "always", "true": "True", "false": "False", "null": "None"}[name]
        if name not in names:
            raise ValueError(f"unknown name: {name}")  # never an AssertionError
        return repr(names[name])

    parts = re.split(r"('[^']*')", text)
    for i in range(0, len(parts), 2):
        part = re.sub(r"[A-Za-z_][\w-]*(?:\.[\w-]+)*", lookup, parts[i])
        part = part.replace("&&", " and ").replace("||", " or ")
        parts[i] = re.sub(r"!(?!=)", " not ", part)
    # Python's and/or return an operand, as GitHub's && and || do.
    return eval("".join(parts), {"__builtins__": {}}, {"always": lambda: True})


def render(template, names):
    """Replace every ${{ ... }} in a string, as GitHub does for env and group values."""
    def value(match):
        result = evaluate(match.group(1), names)
        return "" if result is None else str(result)
    return re.sub(r"\$\{\{(.*?)\}\}", value, str(template))


def run_gate(workflow, names):
    """Run the gate's steps with bash in order, as a job does; return (exit code, output)."""
    gate = workflow["jobs"][GATE]
    output = ""
    for step in gate["steps"]:
        if "if" in step and not evaluate(str(step["if"]), names):
            continue
        env = {**os.environ, **{key: render(value, names) for key, value in step.get("env", {}).items()}}
        result = subprocess.run([BASH, "-e", "-c", step["run"]], env=env, capture_output=True, text=True)
        output += result.stdout + result.stderr
        if result.returncode:
            return result.returncode, output
    return 0, output


def needs(pr="success", main_only="success", **overrides):
    results = {job: pr for job in PR_JOBS}
    results.update({job: main_only for job in MAIN_ONLY_JOBS})
    results.update(overrides)
    return results


PUSH = ("push", "refs/heads/main", False)
DISPATCH = ("workflow_dispatch", "refs/heads/some-branch", False)
PULL_REQUEST = ("pull_request", "refs/pull/490/merge", False)
DRAFT = ("pull_request", "refs/pull/490/merge", True)
GATE_CASES = [
    # (event, job results, passes)
    (PUSH, needs(), True),
    (PUSH, needs(**{"installed-tests": "failure"}), False),
    (PUSH, needs(main_only="skipped"), False),
    (PULL_REQUEST, needs(main_only="skipped", **{"repository-rules": "failure"}), False),
    (PULL_REQUEST, needs(main_only="skipped", **{"repository-rules": "skipped"}), False),
    (DISPATCH, needs(), True),
    (DISPATCH, needs(**{"main-only": "cancelled"}), False),
    (DISPATCH, needs(**{"main-only": "failure"}), False),
    (PULL_REQUEST, needs(main_only="skipped"), True),
    (PULL_REQUEST, needs(main_only="skipped", **{"blas-kernels": "failure"}), False),
    (PULL_REQUEST, needs(main_only="skipped", **{"studio-3d-faces-browser": "skipped"}), False),
    (PULL_REQUEST, needs(main_only="skipped", **{"installed-platforms": "failure"}), False),
    (PUSH, needs(**{"installed-platforms": "skipped"}), False),
    (PULL_REQUEST, needs(main_only="skipped", **{"linux-py312-tests": "failure"}), False),
    (PULL_REQUEST, needs(main_only="skipped", **{"linux-py312-tests": "cancelled"}), False),
    (PULL_REQUEST, needs(main_only="skipped", **{"linux-py312-cad-tests": "failure"}), False),
    (PULL_REQUEST, needs(main_only="skipped", **{"linux-py312-cad-tests": "skipped"}), False),
    (PUSH, needs(**{"linux-py312-cad-tests": "failure"}), False),
    (PULL_REQUEST, needs(main_only="skipped", **{"linux-py312-tests": "skipped"}), False),
    (PULL_REQUEST, needs(main_only="skipped", **{"installed-tests": "failure"}), False),
    (PUSH, needs(**{"installed-tests": "skipped"}), False),
    (PULL_REQUEST, needs(), False),
    (DRAFT, needs(pr="skipped", main_only="skipped"), False),
]


def check(workflow):
    jobs = workflow["jobs"]
    gate = jobs[GATE]
    # (a)
    assert gate["if"] == "${{ always() }}", gate["if"]
    assert "draft" not in gate["if"]
    # (b)
    first = gate["steps"][0]
    assert first.get("if") == "github.event_name == 'pull_request' && github.event.pull_request.draft", first.get("if")
    assert DRAFT_MESSAGE in first.get("run", "") and "exit 1" in first.get("run", ""), first.get("run")
    # (c)
    for (event, ref, draft), results, passes in GATE_CASES:
        names = context(event, ref, draft, results)
        code, output = run_gate(workflow, names)
        assert (code == 0) == passes, (event, draft, results, code, output)
        if draft:
            assert DRAFT_MESSAGE in output, output
    # (d) every other job is skipped on a draft-payload run, and runs on a ready one where it did
    draft_names = context(*DRAFT)
    for job_id, job in jobs.items():
        if job_id == GATE:
            continue
        assert "if" in job and not evaluate(str(job["if"]), draft_names), job_id
    # (e)
    group = workflow["concurrency"]["group"]
    for event, ref, draft in (PUSH, DISPATCH, PULL_REQUEST):
        assert render(group, context(event, ref, draft)) == f"validation-Validate packages-{ref}", (event, ref)
    assert render(group, context(*DRAFT)) == "validation-Validate packages-refs/pull/490/merge-draft"
    # (f)
    assert workflow["concurrency"]["queue"] == "single"
    assert workflow["concurrency"]["cancel-in-progress"] == "${{ github.ref != 'refs/heads/main' }}"
    assert render(workflow["concurrency"]["cancel-in-progress"], context(*PUSH)) == "False"


def test_the_required_gate_never_skips_and_drafts_cannot_cancel_real_runs():
    check(load())


#: the switch that gives the slow tests back to the installed parts: a repository variable, or an input of a manual run
SLOW_INSTALLED = [{**context(*PUSH), "vars.INSTALLED_SLOW_TESTS": "run"}, {**context(*DISPATCH), "inputs.installed_slow_tests": True}]


def numbered(job, names):
    """How many parts the matrix has; their numbers must be 1..n."""
    listed = yaml.safe_load(render(job["strategy"]["matrix"]["shard"].replace("fromJSON", ""), names))
    assert listed == list(range(1, len(listed) + 1))
    return len(listed)


def test_the_source_parts_are_numbered_from_one_to_the_job_count():
    # The part count is strategy.job-total, so the numbers must be 1..n or some tests would run nowhere. The
    # two jobs share the action and split the suite by --cad-worker: one leaves out exactly what the other runs.
    jobs = load()["jobs"]
    cases = {"linux-py312-tests": ("without", 30, 36, 25), "linux-py312-cad-tests": ("only", 6, 4, 3)}
    for name, (cad, on_pull_request, elsewhere, with_slow_installed) in cases.items():
        job = jobs[name]
        for event, parts in ((PULL_REQUEST, on_pull_request), (PUSH, elsewhere), (DISPATCH, elsewhere)):
            assert numbered(job, context(*event)) == parts, (name, event)
        for names in SLOW_INSTALLED:
            assert numbered(job, names) == with_slow_installed
        assert numbered(job, {**context(*PULL_REQUEST), "vars.INSTALLED_SLOW_TESTS": "run"}) == on_pull_request
        call = job["steps"][-1]
        assert call["uses"] == "./.github/actions/source-tests" and "if" not in call
        assert call["with"] == {"shard": "${{ matrix.shard }}", "parts": "${{ strategy.job-total }}", "cad-worker": cad,
                                "processes": "2"}
        assert name in jobs[GATE]["needs"] and "continue-on-error" not in job
    # Only the parts whose tests run the worker wait for it, and only they get it.
    assert jobs["linux-py312-cad-tests"]["needs"] == "cad-worker" and "needs" not in jobs["linux-py312-tests"]
    steps = action("source-tests")
    run = next(step for step in steps if step.get("run") == "bash .github/actions/source-tests/run.sh")
    assert run["env"]["SHARD"] == "${{ inputs.shard }}/${{ inputs.parts }}" and "if" not in run
    assert run["env"]["CAD_WORKER"] == "${{ inputs.cad-worker }}" and run["env"]["PROCESSES"] == "${{ inputs.processes }}"
    for step in steps:
        if "download-artifact" in step.get("uses", "") or "OPENPHYSICS_CAD_WORKER=" in step.get("run", ""):
            assert step["if"] == "inputs.cad-worker == 'only'"


def test_the_installed_parts_are_numbered_from_one_to_the_job_count():
    jobs = load()["jobs"]
    job = jobs["installed-tests"]
    assert list(job["strategy"]["matrix"]) == ["shard"] and "max-parallel" not in job["strategy"]
    steps = " ".join(step.get("run", "") for step in job["steps"])
    # the slow tests are left out exactly when the parts are the few for it
    (command,) = (step["run"] for step in job["steps"] if "run_installed_tests.py" in step.get("run", ""))
    for names, parts in [(context(*PUSH), 16), (context(*DISPATCH), 16), *((names, 28) for names in SLOW_INSTALLED)]:
        switches = {**names, "matrix.shard": 1, "strategy.job-total": parts}
        assert numbered(job, names) == parts and ("--without-slow-tests" in render(command, switches)) == (parts == 16)
    assert "--shard ${{ matrix.shard }}/${{ strategy.job-total }}" in steps
    assert not re.search(r"(/|-of-)\d", str(job["name"]) + steps + str([s.get("with", "") for s in job["steps"]]))
    assert "installed-tests" in jobs[GATE]["needs"] and "continue-on-error" not in job


def test_every_linux_check_runs_in_exactly_one_part():
    job = load()["jobs"]["linux-py312"]
    parts = job["strategy"]["matrix"]["part"]
    assert parts == ["checks", "distributions", "studio"] and job["strategy"]["fail-fast"] is False
    shared = {"Point the CAD worker tests at the worker", "Install Gmsh system libraries",
              "Install the Rust toolchain", "Install pinned validation environment",
              "Install the other packages and check the environment",
              "Verify the optional array libraries import", "Record CPU model and BLAS kernel",
              "Fetch pinned RII database"}
    seen = {part: 0 for part in parts}
    for step in job["steps"]:
        if "uses" in step or step["name"] in shared:
            assert "matrix" not in str(step.get("if", "")), step
            continue
        # a check without a part, or with a misspelled one, would run three times or never
        ran = [part for part in parts if evaluate(str(step["if"]), {"matrix.part": part})]
        assert len(ran) == 1, step["name"]
        seen[ran[0]] += 1
    assert seen == {"checks": 16, "distributions": 1, "studio": 4}


def action(name):
    return load(ROOT / ".github" / "actions" / name / "action.yml")["runs"]["steps"]


def test_ubuntu_packages_come_from_the_one_action():
    # A run has more than thirty of these jobs; each fetched 15 MB of package lists for two files of 185 kB, and
    # one slow mirror failed the run.
    folder = ROOT / ".github" / "actions" / "apt-packages"
    users = {}
    for file in sorted(VALIDATE.parent.glob("*.yml")) + sorted(folder.parent.glob("*/action.yml")):
        assert "apt-get" not in file.read_text(encoding="utf-8"), file
        assert "--with-deps" not in "".join(step.get("run", "") for job in load(file).get("jobs", {}).values()
                                            for step in job.get("steps", [])), file
        users[file.stem] = {name for name, job in load(file).get("jobs", {}).items() for step in job.get("steps", [])
                            if step.get("uses") == "./.github/actions/gmsh-libraries"}
    assert users["validate"] == {"linux-py312", "installed-tests", "studio-3d-faces-browser"}
    assert users["latest-deps"] and users["python-versions"] and users["python-full-suite"]
    assert "./.github/actions/gmsh-libraries" in [step.get("uses") for step in action("source-environment")]
    gmsh, = action("gmsh-libraries")
    assert gmsh["uses"] == "./.github/actions/apt-packages"
    assert gmsh["with"]["packages"].split() == ["libglu1-mesa", "libxrender1", "libxcursor1", "libxinerama1"]
    cache = next(step for step in action("apt-packages") if "actions/cache" in step.get("uses", ""))["with"]
    assert all(part in cache["key"] for part in ("outputs.image", "outputs.wanted", "install.sh"))
    # what was downloaded is tried first, every apt call is bounded, and the end without a package is an error
    script = (folder / "install.sh").read_text(encoding="utf-8")
    assert script.count("apt-get -o") == 1 and 'timeout -k 5 "$limit" apt-get' in script
    assert script.index("\ninstall_files && exit 0") < script.index("\ndownload && exit 0")
    assert script.rstrip().endswith("exit 1") and "::error::" in script


def test_the_forced_kernel_runs_a_changes_tests_in_the_environment_of_the_source_parts():
    # Any fast test can be nearest to a change. Without meshloom's kernel those of a 3D document failed there, and
    # without jax and torch about a thousand were skipped in silence.
    for steps in (load()["jobs"]["blas-kernels"]["steps"], action("source-tests")):
        assert [step.get("uses") for step in steps].count("./.github/actions/source-environment") == 1
        assert not re.search(r"pip install|rustup|setup-(python|node)@", str(steps))
    nearest = load()["jobs"]["blas-kernels"]["steps"][-1]
    assert "kernel_tests.py" in nearest["run"] and "PHYSMAT_RII_PATH" in nearest["env"]


def test_the_jobs_with_the_whole_environment_reuse_meshlooms_kernel():
    jobs = load()["jobs"]
    for steps in (jobs["linux-py312"]["steps"], jobs["studio-3d-faces-browser"]["steps"], action("source-environment")):
        assert [step.get("uses") for step in steps].count("./.github/actions/meshloom") == 1
        assert "-e packages/meshloom" not in "".join(step.get("run", "") for step in steps)


def test_the_solidcraft_cache_follows_the_pinned_build():
    # The checkout with its build is reused only for the same cargo command (revision, lockfile, flags) and
    # toolchain, and only when the worker itself has to be rebuilt.
    build = (ROOT / "tools" / "studio_cad" / "build.py").read_text(encoding="utf-8")
    pin = re.search(r'pin = "\+([\d.]+)"', build).group(1)
    steps = action("cad-worker")
    caches = {step["id"]: step for step in steps if step.get("uses", "").startswith("actions/cache@")}
    assert set(caches) == {"cache", "solidcraft"}
    for step in caches.values():
        assert f"-rust{pin}-" in step["with"]["key"] and "restore-keys" not in step["with"]
    assert "hashFiles('tools/studio_cad/**')" in caches["cache"]["with"]["key"]
    assert caches["solidcraft"]["with"]["key"].endswith("-${{ steps.needed.outputs.key }}")
    needed = next(step for step in steps if step.get("id") == "needed")
    assert "solidcraft_key.py tools/studio_cad/build.py" in needed["run"]
    rebuild = "steps.cache.outputs.cache-hit != 'true'"
    assert caches["solidcraft"]["if"] == needed["if"] == rebuild
    for step in steps:
        if "studio_cad/build" in step.get("run", "") and "Fetch" not in step["name"]:
            assert step["if"] == rebuild, step["name"]


def test_the_key_of_the_solidcraft_build_changes_only_with_its_cargo_command(tmp_path):
    script = ROOT / "tools" / "studio_cad" / "solidcraft_key.py"
    text = (ROOT / "tools" / "studio_cad" / "build.py").read_text(encoding="utf-8")

    def key(old="", new=""):
        assert old in text
        path = tmp_path / "build.py"
        path.write_text(text.replace(old, new) if old else text + new, encoding="utf-8")
        return subprocess.run([sys.executable, script, path, tmp_path / "solidcraft"],
                              capture_output=True, text=True, encoding="utf-8")

    now = key()
    assert now.returncode == 0 and re.fullmatch(r"[0-9a-f]{64}\n", now.stdout), now.stderr
    # the worker's own rustc call and a comment leave it; revision, lockfile, flags, toolchain and crates do not
    for old, new in (("", "# a comment\n"), ('"opt-level=2"', '"opt-level=3"')):
        assert key(old, new).stdout == now.stdout, new
    revision, lock = (re.search(rf'^{name} = "(\w+)"', text, re.M).group(1) for name in ("REVISION", "LOCK"))
    changed = [key(*pair).stdout for pair in (
        (revision, "0" * 40), (lock, "0" * 40), ('.join(remap)', '.join([*remap, "-Cdebuginfo=0"])'),
        ('pin = "+', 'pin = "+9'), ('"solidcraft-kernel",', '"solidcraft-kernel", "--release",'))]
    assert len({now.stdout, *changed}) == 6 and "" not in changed
    # a command it does not know stops the job instead of naming a build after half of the command
    unknown = key('pin = "+', 'subprocess.run(["cmake"])\n    pin = "+')
    assert unknown.returncode != 0 and "cmake" in unknown.stderr


def test_the_meshloom_build_is_reused_only_for_the_same_sources():
    # Its sources are dated back only after an exact hit: with restore-keys or without the condition, cargo
    # would take a build of other sources for a current one.
    cache, date, install, check = action("meshloom")
    pin = re.search(r'channel = "([\d.]+)"', (ROOT / "packages/meshloom/rust-toolchain.toml").read_text()).group(1)
    assert cache["id"] == "meshloom" and cache["with"]["path"] == "packages/meshloom/target"
    assert "restore-keys" not in cache["with"]
    assert f"-rust{pin}-" in cache["with"]["key"] and "hashFiles('packages/meshloom/**')" in cache["with"]["key"]
    assert "touch -d" in date["run"] and date["if"] == "steps.meshloom.outputs.cache-hit == 'true'"
    assert "pip install" in install["run"] and "if" not in install
    # Without the kernel its tests would skip: the last step fails, whether the build was cached or not.
    assert "import meshloom._kernel" in check["run"] and "if" not in check


def test_the_caches_are_filled_on_main_with_the_keys_pull_requests_read():
    # warm-caches.yml runs as soon as a change lands, while validate.yml's main runs wait for one another.
    # Keys and paths are written once, in the two actions, which both workflows use.
    warm = load(ROOT / ".github" / "workflows" / "warm-caches.yml")
    validate = load()
    for name, steps in (("cad-worker", validate["jobs"]["cad-worker"]["steps"]), ("meshloom", action("source-environment"))):
        for users in (warm["jobs"][name]["steps"], steps):
            assert [step.get("uses") for step in users].count(f"./.github/actions/{name}") == 1
    for path in (VALIDATE, ROOT / ".github" / "workflows" / "warm-caches.yml",
                 ROOT / ".github" / "actions" / "source-environment" / "action.yml"):
        text = path.read_text(encoding="utf-8")
        assert not re.search(r"key: (cad-worker|solidcraft|meshloom)", text), path
    # every file the keys hash, and the actions themselves (a new key prefix empties the cache too)
    assert set(warm["on"]) == {"push", "workflow_dispatch"} and warm["on"]["push"]["branches"] == ["main"]
    assert {"tools/studio_cad/**", "packages/meshloom/**", ".github/actions/cad-worker/**",
            ".github/actions/meshloom/**"} <= set(warm["on"]["push"]["paths"])
    assert warm["concurrency"]["group"] != validate["concurrency"]["group"]
    assert warm["concurrency"]["cancel-in-progress"] is False and warm["permissions"] == {"contents": "read"}
    # the same runner image, Python and Rust, or the cached builds would not fit
    parts = validate["jobs"]["linux-py312-tests"]
    assert warm["jobs"]["meshloom"]["runs-on"] == parts["runs-on"]
    assert warm["jobs"]["cad-worker"]["runs-on"] == validate["jobs"]["cad-worker"]["runs-on"]
    for text in ("setup-python@", "rustup toolchain install"):
        pick = lambda steps: next((step.get("with"), step.get("run")) for step in steps  # noqa: E731
                                  if text in step.get("uses", "") + step.get("run", ""))
        (given, ran), (warm_given, warm_ran) = pick(action("source-environment")), pick(warm["jobs"]["meshloom"]["steps"])
        assert (given, ran and ran.removeprefix(IN_BACKGROUND + " start rust ")) == (warm_given, warm_ran), text


IN_BACKGROUND = "bash .github/actions/source-environment/background.sh"


def test_what_the_source_environment_starts_in_the_background_it_waits_for_before_it_is_needed():
    steps = action("source-environment")
    runs = [step.get("run", "") + step.get("uses", "") + str(step.get("with", "")) for step in steps]
    place = lambda text: next(k for k, run in enumerate(runs) if text in run)                     # noqa: E731
    started = {"rust": place(IN_BACKGROUND + " start rust"), "gmsh-libraries": place("'background': 'gmsh-libraries'")}
    for name, start in started.items():
        assert start < place("setup-python@") < place("requirements-uv.txt") < place(f"{IN_BACKGROUND} wait {name}")
        assert place(f"{IN_BACKGROUND} wait {name}") < place("actions/meshloom") < place("gmsh --version")
    # nobody else passes a name and forgets to wait
    for file in sorted(VALIDATE.parent.glob("*.yml")):
        assert "background:" not in file.read_text(encoding="utf-8"), file


@pytest.mark.skipif(sys.platform != "linux", reason="setsid")
def test_a_command_in_the_background_reports_its_output_and_its_status(tmp_path):
    script = ROOT / ".github" / "actions" / "source-environment" / "background.sh"

    def run(*args, **env):
        return subprocess.run(["bash", str(script), *args], capture_output=True, text=True, timeout=30,
                              env={**os.environ, "RUNNER_TEMP": str(tmp_path), **env})
    begin = time.monotonic()
    assert run("start", "good", "bash", "-c", 'sleep 1; echo "a  b"').returncode == 0
    assert run("start", "bad", "bash", "-c", "echo why; exit 7").returncode == 0
    assert run("start", "long", "sleep", "20").returncode == 0 and time.monotonic() - begin < 1.0
    good, bad = run("wait", "good"), run("wait", "bad")
    assert good.returncode == 0 and good.stdout == "a  b\n"
    assert bad.returncode == 7 and bad.stdout.startswith("why\n") and "::error::bad ended with status 7" in bad.stdout
    assert run("wait", "long", BACKGROUND_LIMIT="1").returncode == 1
    assert run("wait", "never").returncode == 1 and run("start", "good", "true").returncode != 0


def test_every_workflow_of_a_full_run_repeats_failed_downloads():
    # Some ninety jobs install packages, so one minute of errors from a package server would fail a whole run.
    # The variable is set per file: a called workflow does not inherit its caller's env.
    called = {job["uses"] for job in load()["jobs"].values() if "uses" in job}
    files = {VALIDATE, ROOT / ".github" / "workflows" / "warm-caches.yml", *(ROOT / name for name in called)}
    assert len(files) == 4
    for path in files:
        assert load(path)["env"] == {"PIP_RETRIES": "10"}, path


def gate_regains_draft_term(workflow):
    workflow["jobs"][GATE]["if"] = ("${{ always() && (github.event_name != 'pull_request' || "
                                    "!github.event.pull_request.draft) }}")


def draft_step_removed(workflow):
    workflow["jobs"][GATE]["steps"].pop(0)


def draft_step_does_not_exit(workflow):
    workflow["jobs"][GATE]["steps"][0]["run"] = workflow["jobs"][GATE]["steps"][0]["run"].replace("exit 1", "true")


def concurrency_suffix_removed(workflow):
    workflow["concurrency"]["group"] = "validation-${{ github.workflow }}-${{ github.ref }}"


def other_job_loses_draft_term(workflow):
    workflow["jobs"]["blas-kernels"]["if"] = "${{ always() }}"


@pytest.mark.parametrize("change", [gate_regains_draft_term, draft_step_removed, draft_step_does_not_exit,
                                    concurrency_suffix_removed, other_job_loses_draft_term])
def test_mutations_fail(change):
    workflow = copy.deepcopy(load())
    change(workflow)
    with pytest.raises(AssertionError):
        check(workflow)
