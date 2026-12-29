# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""cad-worker-wheels.yml publishes nothing (manual trigger only, no publish job, no id-token permission, no
environment); its jobs that build the release wheels and meshloom's platform wheels stay meshloom-wheels.yml's, so the
full install judges the files a release would make; and every platform runs the full install with both Pythons."""
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[2]
WORKFLOWS = ROOT / ".github" / "workflows"
#: this workflow's job: the meshloom-wheels.yml job it copies
COPIED = {"distributions": "build", "kernel": "kernel", "assemble": "assemble"}
#: keys allowed to differ: the needs that name the renamed job
ALLOWED = {("kernel", "needs"), ("assemble", "needs")}
OSES = ["ubuntu-24.04", "ubuntu-24.04-arm", "macos-15", "macos-15-intel", "windows-2022"]


def load(name):
    data = yaml.safe_load((WORKFLOWS / name).read_text(encoding="utf-8"))
    data["on"] = data.pop(True, data.get("on"))          # YAML 1.1 reads the key `on` as true
    return data


def test_the_copied_jobs_equal_meshloom_wheels_yml():
    ours, theirs = load("cad-worker-wheels.yml")["jobs"], load("meshloom-wheels.yml")["jobs"]
    for job, source in COPIED.items():
        for key in sorted(set(ours[job]) | set(theirs[source])):
            if (job, key) not in ALLOWED:
                assert ours[job].get(key) == theirs[source].get(key), (job, key)
    assert ours["kernel"]["needs"] == "distributions" and ours["assemble"]["needs"] == ["distributions", "kernel"]


def test_the_workflow_publishes_nothing():
    wf = load("cad-worker-wheels.yml")
    assert wf["on"] == {"workflow_dispatch": None}
    assert wf["permissions"] == {"contents": "read"}
    text = (WORKFLOWS / "cad-worker-wheels.yml").read_text(encoding="utf-8")
    for word in ("id-token", "pypi-publish", "environment:", "gh release", "git tag", "git push"):
        assert word not in text, word
    for name, job in wf["jobs"].items():
        assert "permissions" not in job and "environment" not in job, name
    assert set(wf["jobs"]) == {"build", "sums", "install", *COPIED, "full-install"}


def test_every_platform_runs_the_full_install_with_both_pythons():
    job = load("cad-worker-wheels.yml")["jobs"]["full-install"]
    assert job["needs"] == ["sums", "assemble"]
    assert job["strategy"]["matrix"] == {"os": OSES, "python": ["3.12.10", "3.15"]}
    assert job["strategy"]["fail-fast"] is False
    run = "\n".join(step.get("run", "") for step in job["steps"])
    assert "tools/check_cad_wheel_install.py --wheels wheels" in run and "unset OPENPHYSICS_CAD_WORKER" in run
