# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Tests for the offline parts of tools/check_release_install.py.

The install itself needs built wheels and network access; the release workflow
runs it. These tests cover how it picks the local wheels and how it compares
PyPI's files with the build.
"""

import importlib.util
from pathlib import Path
import re

import pytest

_spec = importlib.util.spec_from_file_location(
    "check_release_install", Path(__file__).resolve().parents[1] / "check_release_install.py")
install = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(install)

PLATFORMS = ("manylinux_2_17_x86_64", "manylinux_2_17_aarch64", "macosx_11_0_x86_64", "macosx_11_0_arm64", "win_amd64")
SUFFIXES = {"meshloom": [*(f"-cp312-abi3-{p}.whl" for p in PLATFORMS), ".tar.gz"],
            "openphysics-cad-worker": [f"-py3-none-{p}.whl" for p in PLATFORMS]}
FILES = {f"{name.replace('-', '_')}-0.1.0{suffix}": f"{index:064x}"
         for index, (name, suffix) in enumerate(
             (name, suffix) for name in install.RELEASED
             for suffix in SUFFIXES.get(name, ("-py3-none-any.whl", ".tar.gz")))}


def wheels(directory, version="0.1.0", names=install.DISTRIBUTIONS):
    directory.mkdir(exist_ok=True)
    for name in names:
        (directory / f"{name.replace('-', '_')}-{version}-py3-none-any.whl").write_bytes(b"")
    return directory


def release(directory, version="0.1.0"):
    """A release's wheels: the eight and the two programs' platform wheels."""
    wheels(directory, version)
    for name, suffixes in SUFFIXES.items():
        for suffix in suffixes:
            if suffix.endswith(".whl"):
                (directory / f"{name.replace('-', '_')}-{version}{suffix}").write_bytes(b"")
    return directory


def sums(path, files=FILES):
    path.write_text("".join(f"{digest}  {name}\n" for name, digest in files.items()), encoding="utf-8")
    return path


def test_local_requirements_name_every_wheel_by_url(tmp_path):
    version, requirements = install.local_requirements(wheels(tmp_path / "dist"))
    assert version == "0.1.0"
    assert len(requirements) == len(install.DISTRIBUTIONS) == 8
    assert all(" @ file:" in r for r in requirements)
    # the complete product is the plain meta distribution (no extras since 2026-11-08)
    assert [r for r in requirements if r.startswith("openphysics @ ")]
    assert [r for r in requirements if r.startswith("galerkin-refsol @ ")]


def test_pypi_install_reaches_every_distribution():
    # The release check requires all eight at the release version, so what it installs
    # from PyPI (with the product's own requirements) must name each of them.
    import tomllib
    from packaging.requirements import Requirement
    meta = tomllib.loads((install.ROOT / "packages" / "openphysics" / "pyproject.toml").read_text(encoding="utf-8"))
    product = {Requirement(r).name for r in meta["project"]["dependencies"]}
    named = {Requirement(r).name for r in install.pypi_requirements("0.0.2")}
    assert named | product == set(install.DISTRIBUTIONS)
    assert install.pypi_requirements("0.0.2") == ["openphysics==0.0.2"]
    assert "meshloom" not in install.DISTRIBUTIONS


def test_every_requirement_is_installed_from_a_wheel(tmp_path, monkeypatch):
    # A runner has a compiler, so a requirement without a wheel would pass here and fail for a user.
    commands = []

    def record(*args, **options):
        commands.append([str(a) for a in args])
        raise SystemExit("stop after the install command")

    monkeypatch.setattr(install, "run", record)
    monkeypatch.setattr(install.venv.EnvBuilder, "create", lambda self, path: None)
    with pytest.raises(SystemExit, match="stop after"):
        install.main(["--wheels", str(release(tmp_path / "dist")), "--report", str(tmp_path / "report.json")])
    command, = commands
    assert command[command.index("--only-binary") + 1] == ":all:" and "--prefer-binary" not in command
    # `pip install openphysics`: the eight by URL, neither program
    named = [c.split(" @ ")[0] for c in command if " @ file:" in c]
    assert sorted(named) == sorted(install.DISTRIBUTIONS)


def test_a_release_directory_must_hold_the_two_programs_too(tmp_path):
    with pytest.raises(SystemExit, match="expected wheels for each"):
        install.local_requirements(wheels(tmp_path / "a"), present=install.RELEASED)
    version, requirements = install.local_requirements(release(tmp_path / "b"), present=install.RELEASED)
    assert len(requirements) == 8 and not [r for r in requirements if r.startswith(install.PROGRAMS)]


def test_studio_leaves_pyamg_out_where_it_has_no_wheel():
    # PyAMG 5.4.1 has no wheel for these, and building it from source fails without a compiler.
    import tomllib
    from packaging.requirements import Requirement
    meta = tomllib.loads((install.ROOT / "packages" / "simcase" / "pyproject.toml").read_text(encoding="utf-8"))
    extra = [Requirement(r) for r in meta["project"]["optional-dependencies"]["studio"]]
    marker, = [r.marker for r in extra if r.name == "galerkin"]

    def installed(system, machine, python):
        return marker.evaluate({"platform_system": system, "platform_machine": machine, "python_version": python})

    computers = [("Linux", "x86_64"), ("Darwin", "arm64"), ("Darwin", "x86_64"), ("Windows", "AMD64")]
    assert all(installed(*c, python) for c in computers for python in ("3.12", "3.13", "3.14"))
    assert not any(installed(*c, "3.15") for c in computers)
    assert not installed("Linux", "aarch64", "3.12") and not installed("Windows", "ARM64", "3.12")


def test_local_requirements_need_every_distribution_at_one_version(tmp_path):
    with pytest.raises(SystemExit, match="expected wheels for each"):
        install.local_requirements(wheels(tmp_path / "a", names=install.DISTRIBUTIONS[:-1]))
    directory = wheels(tmp_path / "b")
    (directory / "simcase-0.1.0-py3-none-any.whl").unlink()
    (directory / "simcase-0.1.1-py3-none-any.whl").write_bytes(b"")
    with pytest.raises(SystemExit, match="different versions"):
        install.local_requirements(directory)


def test_compiled_distribution_takes_the_wheel_this_interpreter_supports(tmp_path):
    from packaging.tags import Tag
    # as tools/check_meshloom_wheels.py calls it; a release has no compiled distribution
    names = (*install.DISTRIBUTIONS, "meshloom")
    directory = wheels(tmp_path / "dist")
    for tag in ("manylinux_2_17_x86_64", "macosx_11_0_arm64", "win_amd64"):
        (directory / f"meshloom-0.1.0-cp312-abi3-{tag}.whl").write_bytes(b"")
    linux = [Tag("cp312", "abi3", "manylinux_2_17_x86_64"), Tag("py3", "none", "any")]
    _, requirements = install.local_requirements(directory, supported=linux, distributions=names)
    assert [r for r in requirements if r.startswith("meshloom @ ") and r.endswith("manylinux_2_17_x86_64.whl")]
    with pytest.raises(SystemExit, match="exactly one meshloom wheel"):
        install.local_requirements(directory, distributions=names,
                                   supported=[Tag("cp312", "abi3", "musllinux_1_2_x86_64"), Tag("py3", "none", "any")])
    with pytest.raises(SystemExit, match="expected wheels for each"):
        install.local_requirements(directory, supported=linux)          # a release refuses a meshloom wheel


def fake_pypi(monkeypatch, listed):
    def files(name, version):
        found = {f: d for f, d in listed.items() if f.startswith(name.replace("-", "_") + "-")}
        return found or None
    monkeypatch.setattr(install, "pypi_files", files)


def test_pypi_files_must_equal_the_build(tmp_path, monkeypatch):
    fake_pypi(monkeypatch, FILES)
    assert install.wait_for_pypi("0.1.0", sums(tmp_path / "SHA256SUMS"), 0) == dict(sorted(FILES.items()))


def test_pypi_hash_mismatch_fails(tmp_path, monkeypatch):
    changed = dict(FILES, **{"simcase-0.1.0.tar.gz": "f" * 64})
    fake_pypi(monkeypatch, changed)
    with pytest.raises(SystemExit, match=r"hash mismatch \['simcase-0.1.0.tar.gz'\]"):
        install.wait_for_pypi("0.1.0", sums(tmp_path / "SHA256SUMS"), 0)


def test_pypi_file_not_built_here_fails(tmp_path, monkeypatch):
    fake_pypi(monkeypatch, dict(FILES, **{"simcase-0.1.0-py3-none-win_amd64.whl": "e" * 64}))
    with pytest.raises(SystemExit, match="not built here"):
        install.wait_for_pypi("0.1.0", sums(tmp_path / "SHA256SUMS"), 0)


@pytest.mark.parametrize("version", ["", " "])
def test_an_empty_version_is_refused(tmp_path, monkeypatch, capsys, version):
    # an unset shell variable: PyPI answers an empty version with the newest release
    monkeypatch.setattr(install, "wait_for_pypi", lambda *a: pytest.fail("asked PyPI"))
    with pytest.raises(SystemExit):
        install.main(["--from-pypi", version, "--sha256sums", str(tmp_path / "S"), "--report", str(tmp_path / "r.json")])
    assert "got an empty one" in capsys.readouterr().err


def test_missing_release_times_out(tmp_path, monkeypatch):
    fake_pypi(monkeypatch, {f: d for f, d in FILES.items() if not f.startswith("openphysics-")})
    with pytest.raises(SystemExit, match=r"PyPI does not list \['openphysics'\]"):
        install.wait_for_pypi("0.1.0", sums(tmp_path / "SHA256SUMS"), -1)


def test_a_missing_platform_wheel_of_a_program_times_out(tmp_path, monkeypatch):
    gone = "openphysics_cad_worker-0.1.0-py3-none-win_amd64.whl"
    fake_pypi(monkeypatch, {f: d for f, d in FILES.items() if f != gone})
    with pytest.raises(SystemExit, match=re.escape(f"PyPI does not list ['{gone}']")):
        install.wait_for_pypi("0.1.0", sums(tmp_path / "SHA256SUMS"), -1)
