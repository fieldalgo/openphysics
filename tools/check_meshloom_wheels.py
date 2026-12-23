# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""V30 of the pre-registered 3D plan: meshloom's built wheels and its sdist, installed and tested.

``--dist DIR`` is the output of the release build (``check_distributions.py --build-only`` and
``--assemble``, as release.yml's ``build``, ``kernel`` and ``assemble`` jobs and meshloom-wheels.yml
make it): the nine sdists, the pure wheels, meshloom's platform wheels and SHA256SUMS.

``--mode wheel`` installs, into a fresh venv in a temporary directory outside the checkout, the meshloom
wheel this interpreter supports and the other wheels of DIR, all with ``--only-binary=:all:`` (third-party
requirements come from PyPI, as wheels). ``--mode sdist`` builds meshloom from its sdist instead (Rust
needed); the other distributions are still wheels. Then:

1. the meshloom file installed (wheel mode) has the SHA-256 that SHA256SUMS lists;
2. meshloom and meshine import from the venv, not from the checkout; meshloom's compiled kernel is
   there and was built as the package's version;
3. tests/meshloom and tests/meshine run with ``python -I -m pytest -m "not slow"`` from a copy of the
   tracked tests, docs and pytest configuration: no test may fail or error, no test under tests/meshloom
   may be skipped or xfailed, and every test file must give results (skips under tests/meshine are
   reported);
4. without the kernel: a second venv gets the same install, then the compiled extension file is removed;
   ``import meshloom`` works, ``kernel_available()`` is false, ``generate3d`` raises ``KernelUnavailable``
   naming the kernel, and meshine's 2D mesher and extruder still mesh a unit square and cube.

A JSON report is written (``--report``), with the JUnit file next to it.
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
from urllib.parse import urlparse
from urllib.request import url2pathname
import venv
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
TOOLS = ROOT / "tools"
TEST_DIRS = ("tests/meshloom", "tests/meshine")


def _load(name):
    spec = importlib.util.spec_from_file_location(name, TOOLS / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.path.insert(0, str(TOOLS))           # check_release_install imports nothing of ours; run_installed_tests
    try:                                     # imports check_distributions
        spec.loader.exec_module(module)
    finally:
        sys.path.remove(str(TOOLS))
    return module


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_sha256sums(path):
    sums = {}
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        digest, name = line.split(maxsplit=1)
        sums[name.lstrip("*")] = digest
    return sums


def check_sha256(path, sums):
    """The file's SHA-256 equals the one SHA256SUMS lists for its name."""
    name = Path(path).name
    if name not in sums:
        raise SystemExit(f"{name} is not listed in SHA256SUMS")
    got = sha256(path)
    if got != sums[name]:
        raise SystemExit(f"{name}: SHA-256 {got} differs from SHA256SUMS ({sums[name]})")
    return got


def requirements(dist, mode, supported=None):
    """(version, pip requirements, the meshloom file installed) for this interpreter."""
    release = _load("check_release_install")
    version, reqs = release.local_requirements(
        dist, supported, distributions=(*release.DISTRIBUTIONS, "meshloom"))
    meshloom = next(r for r in reqs if r.startswith("meshloom @ "))
    if mode == "wheel":
        return version, reqs, Path(url2pathname(urlparse(meshloom.split(" @ ", 1)[1]).path))
    sdists = sorted(Path(dist).resolve().glob("meshloom-*.tar.gz"))
    if len(sdists) != 1:
        raise SystemExit(f"expected one meshloom sdist in {dist}, found {[s.name for s in sdists]}")
    reqs = [r for r in reqs if not r.startswith("meshloom @ ")] + [f"meshloom @ {sdists[0].as_uri()}"]
    return version, reqs, sdists[0]


def make_venv(work, name):
    root = work / name
    venv.EnvBuilder(with_pip=True).create(root)
    bin_dir = root / ("Scripts" if os.name == "nt" else "bin")
    python = bin_dir / ("python.exe" if os.name == "nt" else "python")
    env = {k: v for k, v in os.environ.items() if not k.startswith("PYTHON") and k != "PIP_NO_BINARY"}
    env.update(PATH=str(bin_dir) + os.pathsep + env.get("PATH", ""), PYTHONNOUSERSITE="1", MPLBACKEND="Agg",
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


def install(python, env, work, reqs, mode):
    extra = ["--no-binary", "meshloom"] if mode == "sdist" else []
    run(python, "-I", "-m", "pip", "install", "--no-cache-dir", "--only-binary=:all:", *extra, *reqs, "pytest",
        cwd=work, env=env)
    run(python, "-I", "-m", "pip", "check", cwd=work, env=env)


PROBE = r'''
import json, sys
from pathlib import Path
import meshloom, meshine
prefix = Path(sys.prefix).resolve()
origins = {m.__name__: str(Path(m.__file__).resolve()) for m in (meshloom, meshine)}
outside = {k: v for k, v in origins.items() if not Path(v).is_relative_to(prefix)}
if outside:
    raise SystemExit(f"imported from outside the venv {prefix}: {outside}")
if not meshloom.kernel_available():
    raise SystemExit("meshloom's compiled kernel is not available in the installed package")
from meshloom import _kernel
if meshloom.kernel_version() != meshloom.__version__:
    raise SystemExit(f"kernel version {meshloom.kernel_version()} != package {meshloom.__version__}")
print(json.dumps(dict(origins=origins, kernel=str(Path(_kernel.__file__).resolve()), version=meshloom.__version__)))
'''

NO_KERNEL = r'''
import json, sys
from pathlib import Path
import numpy as np
import meshloom
from meshine import Domain, box_sides, extrude, generate, rectangle
if meshloom.kernel_available():
    raise SystemExit("the kernel is still available after its file was removed")
try:
    meshloom.generate3d([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]],
                        [[[0, 2, 1]], [[0, 1, 3]], [[1, 2, 3]], [[0, 3, 2]]], h=1.0)
except meshloom.KernelUnavailable as exc:
    message = str(exc)
else:
    raise SystemExit("generate3d did not raise KernelUnavailable without the kernel")
if "kernel" not in message:
    raise SystemExit(f"KernelUnavailable does not name the kernel: {message!r}")
d = Domain(size=0.25)
d.add_region("square", rectangle(0, 0, 1, 1))
tri = generate(d, box_sides(0, 1, 0, 1))
tet = extrude(tri, [0.0, 1.0], size=0.25)
p = tet.nodes[tet.tetrahedra]
v6 = np.einsum("ij,ij->i", p[:, 1] - p[:, 0], np.cross(p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]))
if len(tri.triangles) == 0 or not (v6 > 0).all() or abs(v6.sum() / 6 - 1.0) > 1e-12:
    raise SystemExit("meshine's 2D mesh or extrusion is wrong without the kernel")
print(json.dumps(dict(message=message, triangles=int(len(tri.triangles)), tetrahedra=int(len(tet.tetrahedra)))))
'''


def check_junit(junit, suite, selected=None):
    """(passed, skipped under tests/meshine) from the JUnit file; raises on any failure, error, skip under
    tests/meshloom, or test file without results. ``selected``: the test files with at least one test selected
    under ``-m "not slow"`` (a file of slow tests only gives none); every test file when None."""
    root = ET.parse(junit).getroot()
    cases = list(root.iter("testcase"))
    if not cases:
        raise SystemExit("no test results")
    bad = [f"{c.get('classname')}::{c.get('name')}" for c in cases
           if c.find("failure") is not None or c.find("error") is not None]
    if bad:
        raise SystemExit(f"{len(bad)} tests failed or errored: {bad[:20]}")
    # a module skipped at import is written with an empty classname and the module in its name
    skipped = [f"{c.get('classname')}::{c.get('name')}" for c in cases if c.find("skipped") is not None]
    loom = [s for s in skipped if "tests.meshloom." in s or "tests/meshloom/" in s]
    if loom:
        raise SystemExit(f"{len(loom)} tests under tests/meshloom were skipped or xfailed: {loom[:20]}")
    reported = {c.get("classname", "") for c in cases}
    silent = []
    for test_dir in TEST_DIRS:
        for path in sorted((suite / test_dir).rglob("test_*.py")):
            if selected is not None and path.relative_to(suite).as_posix() not in selected:
                continue
            module = path.relative_to(suite).with_suffix("").as_posix().replace("/", ".")
            if not any(name == module or name.startswith(module + ".") for name in reported):
                silent.append(path.relative_to(suite).as_posix())
    if silent:
        raise SystemExit(f"test files with no results: {silent}")
    return len(cases) - len(skipped), [s for s in skipped if s not in loom]


def copy_suite(work):
    """The tracked tests, docs and pytest configuration (as run_installed_tests.py copies them)."""
    installed = _load("run_installed_tests")
    suite = work / "suite"
    for relative in installed.copied_sources():
        target = suite / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(ROOT / relative, target)
    if (ROOT / "conftest.py").exists():
        shutil.copy2(ROOT / "conftest.py", suite / "conftest.py")
    return suite


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--dist", type=Path, required=True, help="the release build's output directory")
    parser.add_argument("--mode", choices=("wheel", "sdist"), required=True)
    parser.add_argument("--report", type=Path, required=True, help="JSON report to write")
    parser.add_argument("--no-tests", action="store_true", help=argparse.SUPPRESS)  # tool tests only
    args = parser.parse_args(argv)

    report = dict(mode=args.mode, python=sys.version, implementation=platform.python_implementation(),
                  platform=platform.platform(), machine=platform.machine(), passed=False)
    args.report.parent.mkdir(parents=True, exist_ok=True)
    try:
        check(args, report)
    except BaseException as exc:
        report["error"] = f"{type(exc).__name__}: {exc}"
        raise
    finally:
        args.report.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"meshloom {report['version']} ({args.mode}, {report['meshloom_file']}): installed, "
          f"{report.get('tests_passed', 0)} tests passed, kernel-less install checked")


def check(args, report):
    sums = read_sha256sums(args.dist / "SHA256SUMS")
    version, reqs, chosen = requirements(args.dist, args.mode)
    report.update(version=version, meshloom_file=chosen.name, meshloom_sha256=check_sha256(chosen, sums))
    with tempfile.TemporaryDirectory(prefix="meshloom-wheels-") as directory:
        work = Path(directory).resolve()
        if work.is_relative_to(ROOT):
            raise SystemExit("TMPDIR must be outside the checkout")
        python, env = make_venv(work, "venv")
        install(python, env, work, reqs, args.mode)
        report["installed"] = json.loads(run(python, "-I", "-m", "pip", "list", "--format", "json", cwd=work,
                                             env=env, capture=True))
        report["probe"] = json.loads(run(python, "-I", "-c", PROBE, cwd=work, env=env, capture=True)
                                     .strip().splitlines()[-1])
        if not args.no_tests:
            suite = copy_suite(work)
            def collected(*marker):
                listing = run(python, "-I", "-m", "pytest", "--collect-only", "-q", "-p", "no:cacheprovider",
                              *marker, "--confcutdir", suite / "tests", *TEST_DIRS, cwd=suite, env=env,
                              capture=True)
                return {line.split("::", 1)[0] for line in listing.splitlines() if "::" in line}

            # every tests/meshloom file must collect (a module skipped at import collects nothing); of those, the
            # files with a test selected under -m "not slow" must give results
            every = collected()
            uncollected = sorted(p.relative_to(suite).as_posix() for d in TEST_DIRS
                                 for p in (suite / d).rglob("test_*.py") if p.relative_to(suite).as_posix() not in every)
            loom_uncollected = [f for f in uncollected if f.startswith("tests/meshloom/")]
            if loom_uncollected:
                raise SystemExit(f"tests/meshloom files that collect no test (skipped at import?): {loom_uncollected}")
            report["uncollected_meshine"] = uncollected
            selected = collected("-m", "not slow")
            report["files_selected"] = len(selected)
            junit = args.report.parent / f"{args.report.stem}-junit.xml"
            status = subprocess.run([str(python), "-I", "-m", "pytest", "-q", "-ra", "-p", "no:cacheprovider",
                                     "-m", "not slow", "--confcutdir", str(suite / "tests"),
                                     f"--junitxml={junit.resolve()}", *TEST_DIRS], cwd=suite, env=env).returncode
            passed, skipped = check_junit(junit, suite, selected)
            if status != 0:
                raise SystemExit(f"pytest exited with {status}")
            report.update(tests_passed=passed, tests_skipped_meshine=skipped)
        # without the kernel: the same install, then the extension file removed
        bare, bare_env = make_venv(work, "venv-no-kernel")
        install(bare, bare_env, work, reqs, args.mode)
        kernel = Path(report["probe"]["kernel"].replace(str(work / "venv"), str(work / "venv-no-kernel"), 1))
        if not kernel.is_file():
            raise SystemExit(f"no kernel file at {kernel} to remove")
        kernel.unlink()
        report["no_kernel"] = json.loads(run(bare, "-I", "-c", NO_KERNEL, cwd=work, env=bare_env, capture=True)
                                         .strip().splitlines()[-1])
    report["passed"] = True


if __name__ == "__main__":
    main()
