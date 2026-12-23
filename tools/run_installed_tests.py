# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Run the whole tests/ folder against wheels installed outside the checkout.

Builds every package (each wheel from its sdist) and installs the wheels, with
all of their extras, into a fresh venv in a temporary directory outside the
checkout, together with the pinned TEST_ONLY distributions. The tracked files under tests/, examples/ and docs/, the units
batch's fixture documents (tools/units_batch/fixtures/, JSON data the tests
read) and the root pyproject.toml are copied next to it; nothing under
packages/ and no other file under tools/ is copied.
pytest then runs every test with `python -I`, so only the installed packages
can be imported. No test is selected by name: a test that cannot run against
the installed packages fails here.

The run fails if a first-party module does not import from the venv, if any
test is skipped or expected to fail (xfail), or if a test file produced no
results. Run it with Gmsh and the pinned RII data (PHYSMAT_RII_PATH) available:
tests that need them skip otherwise, and a skip fails the run.

With --shard K/N only part K of the test files runs, assigned by
tools/shards/openphysics_shard.py from the copied test files (whole files,
balanced by tools/shards/durations.json); the N parts together run every test
file once, and shard.json in the output names the part's files. Each part
builds and installs its own wheels.
"""

import argparse
import hashlib
import importlib.util
from email.parser import BytesParser
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import venv
import xml.etree.ElementTree as ET
import zipfile

from packaging.utils import parse_wheel_filename

import check_distributions as distributions

ROOT = distributions.ROOT
# Distributions some tests need that are no package's requirement or extra, at their pin in
# tools/requirements-py312-linux.txt: simcase.geometry_wavebit imports Wavebit only when it is called.
TEST_ONLY = ("wavebit",)
# tools/units_batch/fixtures/ holds JSON documents only; the harness code beside it stays behind.
COPIED_ROOTS = ("tests/", "examples/", "docs/", "tools/units_batch/fixtures/")


def wheel_extras(wheel):
    """Names of the optional extras a wheel declares."""
    with zipfile.ZipFile(wheel) as archive:
        name = next(n for n in archive.namelist() if n.endswith(".dist-info/METADATA"))
        metadata = BytesParser().parsebytes(archive.read(name))
    return sorted(metadata.get_all("Provides-Extra") or [])


def test_only_pins():
    """The pinned requirement of every TEST_ONLY distribution."""
    lines = (ROOT / "tools" / "requirements-py312-linux.txt").read_text(encoding="utf-8").splitlines()
    return [next(line.strip() for line in lines if line.startswith(f"{name}==")) for name in TEST_ONLY]


def copied_sources():
    """Tracked files the installed run needs: tests, examples, docs, the units batch's fixture
    documents and the pytest config."""
    return ["pyproject.toml", *sorted(p for p in distributions.tracked_repository()
                                      if p.startswith(COPIED_ROOTS))]


def collected_files(tests):
    """Files pytest collects by default (test_*.py and *_test.py)."""
    return sorted({*tests.rglob("test_*.py"), *tests.rglob("*_test.py")})


def load_shards():
    """tools/shards/openphysics_shard.py, loaded by path (tools/ is not a package)."""
    spec = importlib.util.spec_from_file_location(
        "openphysics_shard", ROOT / "tools" / "shards" / "openphysics_shard.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def shard_files(tests, shard):
    """The test files of part K of N under tests/, as paths relative to its parent.

    Whole files are assigned from every file pytest collects by default, so the parts
    cover every file once; returns (files, estimated seconds, all files)."""
    shards = load_shards()
    part, parts = shards.parse_shard(shard)
    every = [p.relative_to(tests.parent).as_posix() for p in collected_files(tests)]
    seconds = shards.load_durations()
    plan = shards.assign(every, seconds, parts)
    mine = sorted(f for f in every if plan[f] == part - 1)
    if not mine:
        raise RuntimeError(f"shard {shard} has no test files")
    weight = shards.weights(every, seconds)
    return mine, sum(weight[f] for f in mine), every


def check_results(junit, tests, files=None):
    """Every test file (of the part, if files is given) produced results, and nothing was
    skipped or xfailed."""
    root = ET.parse(junit).getroot()
    cases = list(root.iter("testcase"))
    # pytest writes both skips and xfails as <skipped>.
    skipped = [f"{c.get('classname')}::{c.get('name')}" for c in cases if c.find("skipped") is not None]
    if skipped:
        raise RuntimeError(f"{len(skipped)} tests were skipped or xfailed against the installed "
                           f"packages: {skipped[:20]}")
    if not cases:
        raise RuntimeError("no test results")
    reported = {c.get("classname", "") for c in cases}
    silent = []
    paths = collected_files(tests) if files is None else [tests.parent / f for f in files]
    for path in paths:
        module = path.relative_to(tests.parent).with_suffix("").as_posix().replace("/", ".")
        if not any(name == module or name.startswith(module + ".") for name in reported):
            silent.append(path.relative_to(tests.parent).as_posix())
    if silent:
        raise RuntimeError(f"test files with no results: {silent}")
    return len(cases)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / ".validation" / "installed")
    parser.add_argument("--shard", metavar="K/N", default=None,
                        help="run only part K of N time-balanced parts of the test files")
    args = parser.parse_args()
    if args.shard is not None:
        try:
            load_shards().parse_shard(args.shard)
        except ValueError as error:
            parser.error(str(error))
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    if any(output.iterdir()):
        parser.error("output must be empty")
    dist = output / "dist"
    for name in distributions.PACKAGES:
        distributions.run(sys.executable, "-m", "build", "--no-isolation", "--outdir", dist,
                          ROOT / "packages" / name, cwd=ROOT)
    for sdist in sorted(dist.glob("*.tar.gz")):
        distributions.check_sdist(sdist)
    wheels = sorted(dist.glob("*.whl"))
    if len(wheels) != len(distributions.PACKAGES):
        raise RuntimeError("expected one wheel per package")
    import_names = sorted({relative.split("/", 1)[0] for wheel in wheels
                           for relative in distributions.check_wheel(wheel)})

    with tempfile.TemporaryDirectory(prefix="openphysics-installed-tests-") as directory:
        work = Path(directory).resolve()
        if work.is_relative_to(ROOT):
            raise RuntimeError("TMPDIR must be outside the checkout")
        env_root = work / "venv"
        venv.EnvBuilder(with_pip=True).create(env_root)
        bin_dir = env_root / ("Scripts" if os.name == "nt" else "bin")
        python = bin_dir / ("python.exe" if os.name == "nt" else "python")
        env = os.environ.copy()
        # python -I ignores PYTHON* variables but not pytest's own; nothing may deselect tests.
        for name in ("PYTHONPATH", "PYTHONHOME", "PYTEST_ADDOPTS", "PYTEST_PLUGINS"):
            env.pop(name, None)
        # The tests run in a temporary folder; keep caller-relative output and data paths.
        for name in ("OPENPHYSICS_CROSSCHECK_DIR", "PHYSMAT_RII_PATH"):
            if env.get(name):
                env[name] = str(Path(env[name]).resolve())
        env.update(PATH=str(bin_dir) + os.pathsep + env.get("PATH", ""), PYTHONNOUSERSITE="1",
                   MPLBACKEND="Agg", MPLCONFIGDIR=str(work / "matplotlib"),
                   OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
        # Every first-party wheel with all of its extras, resolved against the pins.
        requirements = []
        for wheel in wheels:
            name = parse_wheel_filename(wheel.name)[0]
            extras = wheel_extras(wheel)
            suffix = f"[{','.join(extras)}]" if extras else ""
            requirements.append(f"{name}{suffix} @ {wheel.as_uri()}")
        # galerkin[torch] is tested with the CPU build of torch, installed first from the
        # PyTorch index (the PyPI Linux wheel pulls CUDA packages); the pins then hold it.
        backends = ROOT / "tools" / "requirements-py312-linux-backends.txt"
        torch_pin = next(line.strip() for line in backends.read_text(encoding="utf-8").splitlines()
                         if line.startswith("torch=="))
        distributions.run(python, "-I", "-m", "pip", "install", "--only-binary=:all:",
                          "--index-url", "https://download.pytorch.org/whl/cpu", torch_pin, cwd=work, env=env)
        distributions.run(python, "-I", "-m", "pip", "install", "--only-binary=:all:",
                          "--find-links", dist, "-c", ROOT / "tools" / "requirements-py312-linux.txt",
                          "-c", backends, *requirements, *test_only_pins(), cwd=work, env=env)
        distributions.run(python, "-I", "-m", "pip", "check", cwd=work, env=env)
        distributions.run(sys.executable, ROOT / "tools" / "check_licenses.py", "--python", python,
                          "--report", output / "licenses-installed.json", cwd=ROOT)

        # Tests, examples, docs and fixture documents come from this checkout's tracked files;
        # no package code.
        suite = work / "suite"
        copied = {}
        for relative in copied_sources():
            destination = suite / relative
            destination.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(ROOT / relative, destination)
            copied[relative] = hashlib.sha256(destination.read_bytes()).hexdigest()
        for name in import_names:
            if any(suite.rglob(f"{name}/__init__.py")):
                raise RuntimeError(f"package code {name} must not be copied next to the tests")
        unchanged = subprocess.run(["git", "-C", str(ROOT), "diff", "--quiet", "HEAD", "--", *copied],
                                   check=False).returncode == 0
        (output / "suite-file-hashes.json").write_text(json.dumps(
            {"commit": distributions.source_commit(), "matches_commit": unchanged, "files": copied},
            indent=2, sort_keys=True) + "\n", encoding="utf-8")

        # Every first-party module must come from the venv, never from the suite folder.
        probe = work / "installed_origins.py"
        probe.write_text(
            "import importlib, json, sys\nfrom pathlib import Path\n"
            + "names, suite = " + repr(import_names) + ", Path(sys.argv[2]).resolve()\n"
            + "if not sys.flags.isolated: raise RuntimeError('isolated Python required')\n"
            + "prefix, report = Path(sys.prefix).resolve(), {}\n"
            + "for name in names:\n"
            + "    origin = Path(importlib.import_module(name).__file__).resolve()\n"
            + "    if not origin.is_relative_to(prefix) or origin.is_relative_to(suite):\n"
            + "        raise RuntimeError(f'{name} imports from {origin}, not the installed venv')\n"
            + "    report[name] = str(origin)\n"
            + "Path(sys.argv[1]).write_text(json.dumps(report, indent=2) + '\\n', encoding='utf-8')\n",
            encoding="utf-8")
        distributions.run(python, "-I", probe, output / "installed-origins.json", suite,
                          cwd=suite, env=env)

        targets, files = ["tests"], None
        if args.shard is not None:
            files, estimate, every = shard_files(suite / "tests", args.shard)
            targets = files
            (output / "shard.json").write_text(json.dumps(
                {"shard": args.shard, "estimated_seconds": round(estimate, 1),
                 "all_files": len(every), "files": files}, indent=2) + "\n", encoding="utf-8")
            print(f"shard {args.shard}: {len(files)} of {len(every)} test files, "
                  f"about {estimate / 60:.1f} min by durations.json")
        junit = output / "installed-tests.xml"
        # Keep what passing tests print (numerical diagnostics) in the JUnit file.
        distributions.run(python, "-I", "-m", "pytest", "-q", "-ra", "-p", "no:cacheprovider",
                          "-o", "junit_logging=all", "-o", "junit_log_passing_tests=true",
                          "--confcutdir", suite / "tests", f"--junitxml={junit}", *targets,
                          cwd=suite, env=env)
        count = check_results(junit, suite / "tests", files)
    part = f" (shard {args.shard})" if args.shard else ""
    print(f"{count} tests passed against {len(wheels)} installed wheels{part}; artifacts: {output}")


if __name__ == "__main__":
    main()
