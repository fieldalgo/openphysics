# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""meshloom-wheels.yml (V30 of the 3D plan): it publishes nothing (manual trigger only, no publish job, no
id-token permission, no environment), and its build and kernel jobs stay identical to release.yml's, because V30
judges the files a release would publish. release.yml's assemble runs this assemble's steps, with the CAD worker's
wheels and the release selection added (tools/tests/test_release_selection.py)."""
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[2]
WORKFLOWS = ROOT / ".github" / "workflows"
COPIED = ("build", "kernel")
#: (job, key) pairs allowed to differ from release.yml: build does not wait for release.yml's gate job
ALLOWED = {("build", "needs")}


def load(name):
    data = yaml.safe_load((WORKFLOWS / name).read_text(encoding="utf-8"))
    data["on"] = data.pop(True, data.get("on"))          # YAML 1.1 reads the key `on` as true
    return data


def test_the_copied_jobs_equal_release_yml():
    release, wheels = load("release.yml")["jobs"], load("meshloom-wheels.yml")["jobs"]
    for job in COPIED:
        keys = set(release[job]) | set(wheels[job])
        for key in sorted(keys):
            if (job, key) in ALLOWED:
                continue
            assert wheels[job].get(key) == release[job].get(key), (job, key)
        assert "needs" not in wheels["build"] and release["build"]["needs"] == "gate"


def test_the_workflow_publishes_nothing():
    wf = load("meshloom-wheels.yml")
    assert wf["on"] == {"workflow_dispatch": None}
    assert wf["permissions"] == {"contents": "read"}
    assert wf["concurrency"]["cancel-in-progress"] is False
    text = (WORKFLOWS / "meshloom-wheels.yml").read_text(encoding="utf-8")
    for word in ("id-token", "pypi-publish", "environment:", "gh release", "git tag", "git push"):
        assert word not in text, word
    for name, job in wf["jobs"].items():
        assert "permissions" not in job and "environment" not in job, name
    assert set(wf["jobs"]) == {*COPIED, "assemble", "wheel-tests", "sdist-tests"}


def test_every_kernel_wheel_is_tested_on_its_own_platform_with_both_pythons():
    wf = load("meshloom-wheels.yml")["jobs"]
    built = {entry["platform"] for entry in wf["kernel"]["strategy"]["matrix"]["include"]}
    matrix = wf["wheel-tests"]["strategy"]["matrix"]
    assert set(matrix["platform"]) == built
    assert matrix["python"] == ["3.12", "3.15"]
    runners = {entry["platform"]: entry["os"] for entry in matrix["include"]}
    assert runners == {"manylinux_2_17_x86_64": "ubuntu-24.04", "manylinux_2_17_aarch64": "ubuntu-24.04-arm",
                       "macosx_11_0_x86_64": "macos-15-intel", "macosx_11_0_arm64": "macos-15",
                       "win_amd64": "windows-2022"}
    assert wf["sdist-tests"]["strategy"]["matrix"]["os"] == ["ubuntu-24.04", "macos-15", "windows-2022"]
