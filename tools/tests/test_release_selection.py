# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What a release uploads: check_distributions.py --select-release and release.yml agree on the
distributions, and meshloom is not one of them."""
import hashlib
import importlib.util
from pathlib import Path
import re

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[2]


def load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "tools" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


dist = load("check_distributions")


@pytest.fixture
def built(tmp_path):
    """The files of a --build-only run, with placeholder contents."""
    for name in dist.PACKAGES:
        stem = f"{name.replace('-', '_')}-0.0.2"
        tag = "cp312-abi3-linux_x86_64" if name in dist.COMPILED else "py3-none-any"
        for file in (f"{stem}-{tag}.whl", f"{stem}.tar.gz"):
            (tmp_path / file).write_bytes(file.encode())
    write_sums(tmp_path)
    return tmp_path


def write_sums(directory):
    files = sorted(p for p in directory.iterdir() if p.name != "SHA256SUMS")
    (directory / "SHA256SUMS").write_text("".join(
        f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.name}\n" for p in files), encoding="utf-8")


def test_selection_drops_meshloom_and_lists_every_file_left(built):
    dist.select_release(built)
    files = {p.name for p in built.iterdir()} - {"SHA256SUMS"}
    assert len(files) == 16 and not [f for f in files if f.startswith("meshloom")]
    lines = (built / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
    assert {line.split()[1] for line in lines} == files and len(lines) == 16
    for line in lines:
        digest, name = line.split()
        assert hashlib.sha256((built / name).read_bytes()).hexdigest() == digest


def test_selection_refuses_a_changed_a_missing_and_an_unlisted_file(built):
    wheel = built / "simcase-0.0.2-py3-none-any.whl"
    original = wheel.read_bytes()
    wheel.write_bytes(b"changed")
    with pytest.raises(RuntimeError, match="SHA-256 differs"):
        dist.select_release(built)
    wheel.write_bytes(original)
    write_sums(built)
    (built / "extra-0.0.2-py3-none-any.whl").write_bytes(b"")
    with pytest.raises(RuntimeError, match="files differ"):
        dist.select_release(built)
    (built / "extra-0.0.2-py3-none-any.whl").unlink()
    wheel.unlink()
    write_sums(built)
    with pytest.raises(RuntimeError, match="one sdist and one wheel"):
        dist.select_release(built)


def test_the_install_check_and_the_workflow_name_the_same_distributions():
    released = set(dist.PACKAGES) - set(dist.NOT_RELEASED)
    assert dist.NOT_RELEASED == ("meshloom",)
    assert set(load("check_release_install").DISTRIBUTIONS) == released
    jobs = yaml.safe_load((ROOT / ".github" / "workflows" / "release.yml").read_text(encoding="utf-8"))["jobs"]
    assert not {"kernel", "assemble"} & set(jobs) and jobs["install"]["needs"] == "select"
    split = next(step["run"] for step in jobs["publish"]["steps"] if "SHA256SUMS" in step.get("run", ""))
    moved = [name for line in split.splitlines() if line.startswith("mv ")
             for name in re.findall(r"(\S+)-\*", line)]
    assert sorted(moved) == sorted(name.replace("-", "_") for name in released)
    assert f"-eq {2 * len(released)}" in split


def test_the_release_gate_does_not_count_a_pull_request_run():
    # A pull request run of validate.yml leaves out the slow tests and the installed-package jobs.
    jobs = yaml.safe_load((ROOT / ".github" / "workflows" / "release.yml").read_text(encoding="utf-8"))["jobs"]
    run = jobs["gate"]["steps"][0]["run"]
    assert 'status=success' in run and 'select(.event != "pull_request")' in run and "total_count" not in run
