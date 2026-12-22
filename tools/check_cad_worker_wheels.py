# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The CAD worker's built wheels (stage 8), installed and tested on the platform they are built for.

``--wheels DIR`` holds the ``openphysics-cad-worker`` platform wheels that tools/studio_cad/build_wheel.py
made (the ``CAD worker wheels`` workflow's build jobs) and their SHA256SUMS. On this interpreter's platform:

1. the one wheel this interpreter supports passes ``check_distributions.check_cad_worker_wheel`` (exactly its
   package, executable, notices and dist-info, against the checkout) and has the SHA-256 SHA256SUMS lists;
2. a fresh venv in a temporary directory outside the checkout gets that wheel from DIR only (``--no-index``),
   then meshloom, meshine, physmat, galerkin, galerkin-refsol and ``simcase[studio,test]`` from the checkout's
   sources (not editable; meshloom's kernel is compiled, so Rust is needed);
3. with ``OPENPHYSICS_CAD_WORKER`` unset and no worker elsewhere on PATH, ``openphysics_cad_worker`` imports
   from the venv at the release version, its executable is in the venv, ``simcase``'s
   ``cad_replay.worker_path()`` names that executable, and ``--notices`` prints the notices the wheel carries;
4. ``TEST_FILES`` (tools/studio_cad/wheel_checks.py among them, copied in) run with ``python -I -m pytest -m "not slow"`` from a copy of the tracked tests, docs and
   pytest configuration: no test may fail, error or be skipped. ``--all-cad`` also runs every other CAD test
   file (``tests/simcase/test_*cad*.py``); its skips are reported, not refused.

A JSON report is written (``--report``), with the JUnit file next to it. Nothing is uploaded.
"""

import argparse
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
TOOLS = ROOT / "tools"
SOURCES = ("meshloom", "meshine", "physmat", "galerkin", "galerkin-refsol", "simcase[studio,test]")
# Studio replays and meshes through the wheel's worker; the worker's refusals and estimates with the mesher.
# tools/studio_cad/wheel_checks.py is copied into the suite as WHEEL_CHECKS (it needs the wheel, so the default
# and installed runs do not collect it)
WHEEL_CHECKS = "tests/simcase/cad_worker_wheel_checks.py"
TEST_FILES = (WHEEL_CHECKS, "tests/simcase/test_studio_cad_replay.py",
              "tests/simcase/test_studio_cad_estimate.py", "tests/simcase/test_studio_cad_limits.py")


def _load(name):
    spec = importlib.util.spec_from_file_location(name, TOOLS / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.path.insert(0, str(TOOLS))
    try:
        spec.loader.exec_module(module)
    finally:
        sys.path.remove(str(TOOLS))
    return module


def read_sha256sums(path):
    sums = {}
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        digest, name = line.split(maxsplit=1)
        sums[name.lstrip("*")] = digest
    return sums


def supported_wheel(directory, tags=None):
    """The one worker wheel in directory whose tag this interpreter supports (the first supported tag wins,
    as for pip)."""
    from packaging.tags import sys_tags
    from packaging.utils import parse_wheel_filename
    order = {str(t): i for i, t in enumerate(tags if tags is not None else sys_tags())}
    ranked = []
    for path in sorted(Path(directory).glob("openphysics_cad_worker-*.whl")):
        ranks = [order[str(t)] for t in parse_wheel_filename(path.name)[3] if str(t) in order]
        if ranks:
            ranked.append((min(ranks), path))
    if not ranked:
        raise SystemExit(f"no openphysics-cad-worker wheel in {directory} for this interpreter")
    return min(ranked)[1]


def make_venv(work, name):
    import venv
    root = work / name
    venv.EnvBuilder(with_pip=True).create(root)
    bin_dir = root / ("Scripts" if os.name == "nt" else "bin")
    python = bin_dir / ("python.exe" if os.name == "nt" else "python")
    env = {k: v for k, v in os.environ.items() if not k.startswith("PYTHON") and k != "OPENPHYSICS_CAD_WORKER"}
    # no other worker on PATH: drop every directory that holds one
    exe = "openphysics-cad-worker" + (".exe" if os.name == "nt" else "")
    path = [d for d in env.get("PATH", "").split(os.pathsep) if d and not (Path(d) / exe).exists()]
    env.update(PATH=os.pathsep.join([str(bin_dir), *path]), PYTHONNOUSERSITE="1", MPLBACKEND="Agg",
               MPLCONFIGDIR=str(work / "matplotlib"), OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               PIP_DISABLE_PIP_VERSION_CHECK="1", PYTHONUTF8="1")
    return python, env


def run(*args, cwd, env, capture=False):
    command = list(map(str, args))
    print("+", " ".join(command), flush=True)
    result = subprocess.run(command, cwd=cwd, env=env, check=False, text=True, encoding="utf-8",
                            capture_output=capture)
    if result.returncode != 0:
        if capture:
            print(result.stdout, result.stderr, sep="\n")
        raise subprocess.CalledProcessError(result.returncode, command)
    return result.stdout if capture else None


PROBE = r'''
import json, os, subprocess, sys
from pathlib import Path
import openphysics_cad_worker as worker
from simcase.studio import cad_replay
prefix = Path(sys.prefix).resolve()
if os.environ.get("OPENPHYSICS_CAD_WORKER"):
    raise SystemExit("OPENPHYSICS_CAD_WORKER is set")
exe = worker.executable().resolve()
origins = {"package": str(Path(worker.__file__).resolve()), "executable": str(exe)}
outside = {k: v for k, v in origins.items() if not Path(v).is_relative_to(prefix)}
if outside:
    raise SystemExit(f"outside the venv {prefix}: {outside}")
found = cad_replay.worker_path()
if found is None or Path(found).resolve() != exe:
    raise SystemExit(f"cad_replay.worker_path() is {found!r}, not the wheel's {exe}")
notices = subprocess.run([str(exe), "--notices"], capture_output=True, check=True).stdout
carried = (Path(worker.__file__).parent / "THIRD_PARTY_NOTICES").read_bytes()
if notices.replace(b"\r\n", b"\n") != carried.replace(b"\r\n", b"\n"):
    raise SystemExit("--notices differs from the THIRD_PARTY_NOTICES the wheel carries")
print(json.dumps(dict(origins=origins, version=worker.__version__, kernel=worker.SOLIDCRAFT_REVISION,
                      executable_bytes=exe.stat().st_size)))
'''


def check_junit(junit, required):
    """(passed, skipped outside ``required``); raises on any failure or error, a skip in a required file, or
    a required file without results."""
    cases = list(ET.parse(junit).getroot().iter("testcase"))
    if not cases:
        raise SystemExit("no test results")
    bad = [f"{c.get('classname')}::{c.get('name')}" for c in cases
           if c.find("failure") is not None or c.find("error") is not None]
    if bad:
        raise SystemExit(f"{len(bad)} tests failed or errored: {bad[:20]}")
    modules = {f: Path(f).with_suffix("").as_posix().replace("/", ".") for f in required}

    def in_required(case):
        text = f"{case.get('classname', '')}::{case.get('name', '')}"
        return any(m in text or f in text for f, m in modules.items())

    skipped = [c for c in cases if c.find("skipped") is not None]
    refused = [f"{c.get('classname')}::{c.get('name')}" for c in skipped if in_required(c)]
    if refused:
        raise SystemExit(f"{len(refused)} tests of {list(required)} were skipped: {refused[:20]}")
    reported = {c.get("classname", "") for c in cases}
    silent = [f for f, m in modules.items() if not any(n == m or n.startswith(m + ".") for n in reported)]
    if silent:
        raise SystemExit(f"test files with no results: {silent}")
    return len(cases) - len(skipped), [f"{c.get('classname')}::{c.get('name')}" for c in skipped]


def copy_suite(work):
    """The tracked tests, docs and pytest configuration (as run_installed_tests.py copies them)."""
    installed = _load("run_installed_tests")
    suite = work / "suite"
    for relative in installed.copied_sources():
        target = suite / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(ROOT / relative, target)
    shutil.copy2(TOOLS / "studio_cad" / "wheel_checks.py", suite / WHEEL_CHECKS)
    return suite


def check(args, report):
    distributions = _load("check_distributions")
    chosen = supported_wheel(args.wheels)
    sums = read_sha256sums(args.wheels / "SHA256SUMS")
    digest = hashlib.sha256(chosen.read_bytes()).hexdigest()
    if sums.get(chosen.name) != digest:
        raise SystemExit(f"{chosen.name}: SHA-256 {digest} is not the one SHA256SUMS lists ({sums.get(chosen.name)})")
    version = distributions.release_version()
    distributions.check_cad_worker_wheel(chosen, version, None if args.local_tag else distributions.RELEASE_PLATFORMS)
    report.update(version=version, wheel=chosen.name, wheel_sha256=digest, wheel_bytes=chosen.stat().st_size)
    with tempfile.TemporaryDirectory(prefix="cad-worker-wheels-") as directory:
        work = Path(directory).resolve()
        if work.is_relative_to(ROOT):
            raise SystemExit("TMPDIR must be outside the checkout")
        python, env = make_venv(work, "venv")
        run(python, "-I", "-m", "pip", "install", "--no-cache-dir", "--no-index", "--find-links", args.wheels,
            "openphysics-cad-worker", cwd=work, env=env)
        sources = [str(ROOT / "packages" / s.split("[")[0]) + (s[s.index("["):] if "[" in s else "")
                   for s in SOURCES]
        run(python, "-I", "-m", "pip", "install", "--no-cache-dir", *sources, cwd=work, env=env)
        run(python, "-I", "-m", "pip", "check", cwd=work, env=env)
        report["installed"] = json.loads(run(python, "-I", "-m", "pip", "list", "--format", "json", cwd=work,
                                             env=env, capture=True))
        report["probe"] = json.loads(run(python, "-I", "-c", PROBE, cwd=work, env=env, capture=True)
                                     .strip().splitlines()[-1])
        if report["probe"]["version"] != version:
            raise SystemExit(f"installed worker {report['probe']['version']} is not the release {version}")
        if args.no_tests:
            report["passed"] = True
            return
        suite = copy_suite(work)
        files = list(TEST_FILES)
        if args.all_cad:
            files += sorted(p.relative_to(suite).as_posix() for p in (suite / "tests" / "simcase").glob("test_*cad*.py")
                            if p.relative_to(suite).as_posix() not in TEST_FILES)
        junit = args.report.parent / f"{args.report.stem}-junit.xml"
        status = subprocess.run([str(python), "-I", "-m", "pytest", "-q", "-ra", "-p", "no:cacheprovider",
                                 "-m", "not slow", "--confcutdir", str(suite / "tests"),
                                 f"--junitxml={junit.resolve()}", *files], cwd=suite, env=env).returncode
        passed, skipped = check_junit(junit, TEST_FILES)
        if status != 0:
            raise SystemExit(f"pytest exited with {status}")
        report.update(tests_files=len(files), tests_passed=passed, tests_skipped=skipped)
    report["passed"] = True


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--wheels", type=Path, required=True, help="the worker wheels and their SHA256SUMS")
    parser.add_argument("--report", type=Path, required=True, help="JSON report to write")
    parser.add_argument("--all-cad", action="store_true", help="also run every other CAD test file")
    parser.add_argument("--no-tests", action="store_true", help=argparse.SUPPRESS)  # tool tests only
    # a wheel built on this machine, tagged for it (build_wheel.py's default tag), not a release platform
    parser.add_argument("--local-tag", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args(argv)
    args.wheels = args.wheels.resolve()
    report = dict(python=sys.version, implementation=platform.python_implementation(),
                  platform=platform.platform(), machine=platform.machine(), passed=False)
    args.report.parent.mkdir(parents=True, exist_ok=True)
    try:
        check(args, report)
    except BaseException as exc:
        report["error"] = f"{type(exc).__name__}: {exc}"
        raise
    finally:
        args.report.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"openphysics-cad-worker {report['version']} ({report['wheel']}): installed, "
          f"{report.get('tests_passed', 0)} tests passed, {len(report.get('tests_skipped', []))} skipped elsewhere")


if __name__ == "__main__":
    main()
