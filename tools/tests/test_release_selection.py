# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What a release uploads: check_distributions.py --select-release, the install checks and release.yml agree on the
ten distributions (the eight of `pip install openphysics`, and meshloom and the CAD worker, which
`openphysics[cad]` adds) and their 27 files; release.yml builds the platform wheels with the jobs the wheels
workflows run, uploads in dependency order with openphysics last, and only its publish job may ask for an OIDC token."""
import hashlib
import importlib.util
from pathlib import Path
import re

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[2]
WORKFLOWS = ROOT / ".github" / "workflows"


def load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "tools" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def workflow(name):
    data = yaml.safe_load((WORKFLOWS / name).read_text(encoding="utf-8"))
    data["on"] = data.pop(True, data.get("on"))          # YAML 1.1 reads the key `on` as true
    return data


dist = load("check_distributions")
RELEASE = workflow("release.yml")
JOBS = RELEASE["jobs"]


@pytest.fixture
def assembled(tmp_path):
    """The files of an --assemble run, with placeholder contents."""
    for name in dist.PACKAGES:
        stem = f"{name.replace('-', '_')}-0.0.2"
        (tmp_path / f"{stem}.tar.gz").write_bytes(stem.encode())
        tags = [f"cp312-abi3-{p}" for p in dist.RELEASE_PLATFORMS] if name in dist.COMPILED else ["py3-none-any"]
        for tag in tags:
            (tmp_path / f"{stem}-{tag}.whl").write_bytes(tag.encode())
    for platform in dist.RELEASE_PLATFORMS:
        (tmp_path / f"openphysics_cad_worker-0.0.2-py3-none-{platform}.whl").write_bytes(platform.encode())
    write_sums(tmp_path)
    return tmp_path


def write_sums(directory):
    files = sorted(p for p in directory.iterdir() if p.name != "SHA256SUMS")
    (directory / "SHA256SUMS").write_text("".join(
        f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.name}\n" for p in files), encoding="utf-8")


def test_a_release_is_27_files_of_ten_distributions(assembled):
    dist.select_release(assembled)
    files = {p.name for p in assembled.iterdir()} - {"SHA256SUMS"}
    assert len(files) == 27 == 9 + 8 + 2 * len(dist.RELEASE_PLATFORMS)
    lines = (assembled / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
    assert {line.split()[1] for line in lines} == files and len(lines) == 27
    for line in lines:
        digest, name = line.split()
        assert hashlib.sha256((assembled / name).read_bytes()).hexdigest() == digest
    assert len([f for f in files if f.startswith("meshloom-") and f.endswith(".whl")]) == 5
    assert len([f for f in files if f.startswith("openphysics_cad_worker-")]) == 5


def test_selection_refuses_a_changed_a_missing_an_extra_and_a_repeated_file(assembled):
    wheel = assembled / "simcase-0.0.2-py3-none-any.whl"
    original = wheel.read_bytes()
    wheel.write_bytes(b"changed")
    with pytest.raises(RuntimeError, match="SHA-256 differs"):
        dist.select_release(assembled)
    wheel.write_bytes(original)
    (assembled / "extra-0.0.2-py3-none-any.whl").write_bytes(b"")
    with pytest.raises(RuntimeError, match="files differ"):
        dist.select_release(assembled)
    write_sums(assembled)
    with pytest.raises(RuntimeError, match=r"extra or repeated \[\('extra', 'any'\)\]"):
        dist.select_release(assembled)
    (assembled / "extra-0.0.2-py3-none-any.whl").unlink()
    (assembled / "openphysics_cad_worker-0.0.2-py3-none-win_amd64.whl").unlink()
    write_sums(assembled)
    with pytest.raises(RuntimeError, match=r"missing \[\('openphysics-cad-worker', 'win_amd64'\)\]"):
        dist.select_release(assembled)


def test_the_install_checks_name_the_same_distributions():
    install = load("check_release_install")
    released = {*dist.PACKAGES, dist.CAD_WORKER} - set(dist.NOT_RELEASED)
    assert dist.NOT_RELEASED == ()
    assert set(install.RELEASED) == released
    assert set(install.PROGRAMS) == {*dist.COMPILED, dist.CAD_WORKER}
    assert set(install.DISTRIBUTIONS) == released - set(install.PROGRAMS)
    cad = load("check_cad_wheel_install")
    assert (set(cad.RELEASE), set(cad.PLATFORM)) == (set(install.DISTRIBUTIONS), set(install.PROGRAMS))
    assert cad.pypi_requirements("0.0.3") == ["openphysics[cad]==0.0.3"]


def test_the_platform_wheels_are_built_by_the_wheels_workflows_own_jobs():
    meshloom = workflow("meshloom-wheels.yml")["jobs"]
    worker = workflow("cad-worker-wheels.yml")["jobs"]["build"]
    assert JOBS["kernel"] == meshloom["kernel"]
    assert {k: v for k, v in JOBS["worker"].items() if k != "needs"} == worker and JOBS["worker"]["needs"] == "build"
    for key in ("SOLIDCRAFT_REVISION", "RUST_TOOLCHAIN"):
        assert RELEASE["env"][key] == workflow("cad-worker-wheels.yml")["env"][key], key
    ours, theirs = JOBS["assemble"]["steps"], meshloom["assemble"]["steps"]
    assert [s for s in ours if s in theirs] == theirs                  # meshloom-wheels.yml's steps, in order
    added = [s for s in ours if s not in theirs]
    assert [s.get("with", {}).get("pattern") for s in added[:1]] == ["cad-worker-*"]
    assert added[1]["run"] == "python tools/check_distributions.py --output dist --select-release"
    assert JOBS["assemble"]["needs"] == ["build", "kernel", "worker"]


def test_every_platform_installs_openphysics_and_openphysics_cad_with_both_pythons():
    for job in ("install", "verify"):
        matrix = JOBS[job]["strategy"]["matrix"]
        assert matrix == {"os": ["ubuntu-24.04", "ubuntu-24.04-arm", "macos-15", "macos-15-intel", "windows-2022"],
                          "python": ["3.12.10", "3.15"]}, job
        assert JOBS[job]["strategy"]["fail-fast"] is False
    run = "\n".join(s.get("run", "") for s in JOBS["install"]["steps"])
    assert "check_release_install.py --wheels dist" in run and "check_cad_wheel_install.py --wheels dist" in run
    run = "\n".join(s.get("run", "") for s in JOBS["verify"]["steps"])
    assert 'check_release_install.py --from-pypi "$VERSION" --sha256sums dist/SHA256SUMS' in run
    assert 'check_cad_wheel_install.py --from-pypi "$VERSION"' in run
    assert JOBS["install"]["needs"] == "assemble" and JOBS["publish"]["needs"] == ["build", "assemble", "install"]


def test_the_upload_goes_in_dependency_order_and_checks_pypi_before_openphysics():
    steps = JOBS["publish"]["steps"]
    split = next(step["run"] for step in steps if "SHA256SUMS" in step.get("run", ""))
    moved = [name for line in split.splitlines() if line.startswith("mv ")
             for name in re.findall(r"(\S+)-\*", line)]
    released = {*dist.PACKAGES, dist.CAD_WORKER}
    assert sorted(moved) == sorted(name.replace("-", "_") for name in released)
    assert moved[0] == "openphysics_cad_worker" and moved[-1] == "openphysics" and "-eq 27" in split
    assert "mv openphysics_cad_worker-* ../worker/" in split
    uploads = [i for i, s in enumerate(steps) if "pypi-publish" in s.get("uses", "")]
    assert len(uploads) == 4 and all(steps[i]["with"]["skip-existing"] is True for i in uploads)
    # the worker alone first: a refusal of its upload (no publisher yet) leaves PyPI untouched
    assert [steps[i]["with"]["packages-dir"] for i in uploads] == ["worker/", "first/", "second/", "last/"]
    compare = next(i for i, s in enumerate(steps) if "PyPI differs from the build" in s.get("run", ""))
    assert uploads[2] < compare < uploads[3]


def test_only_the_publish_job_may_ask_for_an_oidc_token():
    assert RELEASE["permissions"] == {"contents": "read"}
    for name, job in JOBS.items():
        if name == "publish":
            assert job["permissions"] == {"id-token": "write"} and job["if"] == "${{ github.event_name == 'release' }}"
        else:
            assert "id-token" not in str(job.get("permissions", {})), name
    assert RELEASE["on"]["release"] == {"types": ["published"]} and set(RELEASE["on"]) == {"release", "workflow_dispatch"}


def test_a_published_release_can_be_verified_again_without_building_or_uploading():
    inputs = RELEASE["on"]["workflow_dispatch"]["inputs"]
    assert set(inputs) == {"verify_run"} and inputs["verify_run"]["default"] == ""
    # gate is skipped, and with it every job that needs it, directly or not; only verify still runs then
    assert JOBS["gate"]["if"] == "${{ !inputs.verify_run }}"
    assert JOBS["verify"]["if"] == ("${{ !cancelled() && (needs.publish.result == 'success' || inputs.verify_run) }}")
    assert JOBS["verify"]["needs"] == "publish" and JOBS["build"]["needs"] == "gate"
    for name, job in JOBS.items():
        if name in ("gate", "verify"):
            continue
        assert job["needs"], name
        condition = str(job.get("if", ""))
        assert "inputs" not in condition, name
        assert "always()" not in condition and "cancelled()" not in condition \
            or "github.event_name == 'release'" in condition, name
    own, other = (s for s in JOBS["verify"]["steps"] if "download-artifact" in s.get("uses", ""))
    assert own["if"] == "${{ !inputs.verify_run }}" and "run-id" not in own["with"]
    assert other["if"] == other["with"]["run-id"] == "${{ inputs.verify_run }}"


def test_a_step_that_reads_a_shell_variable_on_windows_names_its_shell():
    # Windows' default shell is PowerShell, where "$VERSION" is empty: verify of 0.0.2 asked for `openphysics==`.
    wrong = []
    for path in sorted(WORKFLOWS.glob("*.yml")):
        data = workflow(path.name)
        for name, job in data["jobs"].items():
            if "windows" not in f"{job.get('strategy', '')}{job.get('runs-on', '')}":
                continue
            default = (job.get("defaults") or data.get("defaults") or {}).get("run", {}).get("shell")
            for step in job.get("steps", []):
                shell = step.get("shell", default)
                text = re.sub(r"\$\{\{.*?\}\}", "", step.get("run", ""), flags=re.S)
                # matrix.image names a manylinux image: that step runs on Linux only
                if shell is None and "$" in text and step.get("if") != "matrix.image":
                    wrong.append((path.name, name, step.get("name")))
    assert not wrong, wrong


def test_the_release_gate_does_not_count_a_pull_request_run():
    # A pull request run of validate.yml leaves out the slow tests and the installed-package jobs.
    run = JOBS["gate"]["steps"][0]["run"]
    assert 'status=success' in run and 'select(.event != "pull_request")' in run and "total_count" not in run
