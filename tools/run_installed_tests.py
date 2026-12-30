# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Run the whole tests/ folder against wheels installed outside the checkout.

Builds every package (each wheel from its sdist) and installs the wheels, with
all of their extras but those that require one of our distributions this run does not
build (openphysics[cad] and the CAD worker, whose install the release's full install
checks; the run names what it leaves out), into a fresh venv in a temporary directory outside the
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

With --shard K/N only part K of the tests runs, assigned by
tools/shards/openphysics_shard.py from the copied test files (whole files, the
large ones by test as in the source parts, balanced by tools/shards/durations.json);
the N parts together run every test once, without those listed in tools/shards/slow_tests.json
if --without-slow-tests is given, and shard.json in the output names the
part's files and tests. Each part builds and installs its own wheels.
"""

import argparse
import functools
import hashlib
import importlib.util
from email.parser import BytesParser
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import tempfile
import threading
import time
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


def wheel_metadata(wheel):
    with zipfile.ZipFile(wheel) as archive:
        name = next(n for n in archive.namelist() if n.endswith(".dist-info/METADATA"))
        return BytesParser().parsebytes(archive.read(name))


def wheel_extras(wheel):
    """Names of the optional extras a wheel declares."""
    return sorted(wheel_metadata(wheel).get_all("Provides-Extra") or [])


def extras_needing_absent(metadata, built):
    """{extra: [our distributions it requires that are not in ``built``]} of one wheel's METADATA.

    Our distributions are check_distributions.PACKAGES and the CAD worker; this run builds the packages only, so an
    extra that requires the worker (openphysics[cad]) cannot be installed here. Third-party requirements do not count.
    """
    from packaging.requirements import Requirement
    from packaging.utils import canonicalize_name
    ours = {canonicalize_name(n) for n in (*distributions.PACKAGES, distributions.CAD_WORKER)}
    built = {canonicalize_name(n) for n in built}
    out = {}
    for extra in metadata.get_all("Provides-Extra") or []:
        for text in metadata.get_all("Requires-Dist") or []:
            requirement = Requirement(text)
            name = canonicalize_name(requirement.name)
            if requirement.marker and requirement.marker.evaluate({"extra": extra}) \
                    and not requirement.marker.evaluate({"extra": ""}) and name in ours and name not in built:
                out.setdefault(extra, []).append(name)
    return {extra: sorted(set(names)) for extra, names in sorted(out.items())}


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


@functools.lru_cache(maxsize=None)
def plan_parts(tests, parts, processes, without_slow=False):
    """({unit: part}, seconds per unit, every test file, how the large files are split), the same for every part."""
    shards = load_shards()
    every = [p.relative_to(tests.parent).as_posix() for p in collected_files(tests)]
    seconds, (slow, rest) = shards.load_durations(), shards.load_slow_tests()
    alone, one_at_a_time = shards.load_memory_files()
    if without_slow:  # as on a pull request: what is left of a file weighs less and needs no runner to itself
        seconds, slow = {**seconds, **{file: max(value, 1.0) for file, value in rest.items()}}, {}
        alone, one_at_a_time = set(), alone | one_at_a_time
    seconds, split, _ = shards.split_large_files(set(every), seconds, slow, shards.load_split_files(), tests.parent)
    units = (set(every) - set(split)) | {unit for file in split for unit in shards._file_units(file, split[file])}
    if processes == 1:
        plan = shards.assign(units, seconds, parts)
    else:
        plan = shards.assign_lanes(units, seconds, parts // (processes + 1), processes, (alone, one_at_a_time))
    return plan, shards.weights(units, seconds), every, split


def shard_files(tests, shard, processes=1, without_slow=False):
    """The test files of part K of N under tests/, as paths relative to its parent.

    Every file pytest collects by default is assigned, whole or, for a large one, by test, so the parts
    cover every test once; returns (files, estimated seconds, all files, plan of the split files). The plan is
    {file: (how openphysics_shard.py split it, its units of this part)}; without the slow tests it also has every
    file with some of them, whole. With two or more processes per
    runner the parts are its shares, one more than processes: the first is run alone, then the others at the
    same time; a share may be empty."""
    part, parts = load_shards().parse_shard(shard)
    plan, weight, every, split = plan_parts(tests, parts, processes, without_slow)
    mine = sorted(unit for unit in plan if plan[unit] == part - 1)
    if not mine and processes == 1:
        raise RuntimeError(f"shard {shard} has no test files")
    files = sorted({unit.split("::")[0] for unit in mine})
    split = {**{file: ({}, [], 1) for file in files if without_slow and file in slow_tests()}, **split}
    kept = {file: (split[file], [unit for unit in mine if unit.split("::")[0] == file]) for file in files if file in split}
    return files, sum(weight[unit] for unit in mine), every, kept


@functools.lru_cache(maxsize=None)
def slow_tests():
    """{file: [its tests in slow_tests.json]}."""
    found = {}
    for test in load_shards().load_slow_tests()[0]:
        found.setdefault(test.split("::")[0], []).append(test)
    return found


def meshloom_sources():
    """The files of packages/meshloom as git has them, and "" when the checkout differs: then nothing is kept."""
    def git(*command):
        return subprocess.run(["git", "-C", str(ROOT), *command, "--", "packages/meshloom"], check=True,
                              capture_output=True, text=True).stdout
    return "" if git("status", "--porcelain") else hashlib.sha256(git("ls-files", "-s").encode()).hexdigest()


def take_kept(folder, dist, sources):
    """Copy the sdist and the wheel in folder to dist, if they were kept for these sources. Every check of the built
    ones follows for them too."""
    stamp, files = folder / "sources.sha256", sorted(folder.glob("meshloom-*"))
    if not sources or not stamp.is_file() or stamp.read_text(encoding="utf-8").strip() != sources or len(files) != 2:
        return False
    dist.mkdir(parents=True, exist_ok=True)
    for file in files:
        shutil.copy2(file, dist / file.name)
    print(f"meshloom of these sources was built before: {[file.name for file in files]}", flush=True)
    return True


def keep(folder, dist, sources):
    """Leave meshloom's sdist and wheel in folder for the next run with the same sources."""
    if not sources:
        return
    shutil.rmtree(folder, ignore_errors=True)
    folder.mkdir(parents=True)
    for file in dist.glob("meshloom-*"):
        shutil.copy2(file, folder / file.name)
    (folder / "sources.sha256").write_text(sources + "\n", encoding="utf-8")


def check_results(junit, tests, files=None, kept=None):
    """Every test file (of the part, if files is given) produced results, and nothing was
    skipped or xfailed. Of a split file exactly the tests in kept, {file: [test]}, produced them."""
    root = ET.parse(junit).getroot()
    cases = list(root.iter("testcase"))
    # pytest writes both skips and xfails as <skipped>.
    skipped = [f"{c.get('classname')}::{c.get('name')}" for c in cases if c.find("skipped") is not None]
    if skipped:
        raise RuntimeError(f"{len(skipped)} tests were skipped or xfailed against the installed "
                           f"packages: {skipped[:20]}")
    kept = kept or {}
    if not cases and (not kept or any(kept.values()) or set(files) - set(kept)):
        raise RuntimeError("no test results")
    reported = {c.get("classname", "") for c in cases}
    for file, expected in kept.items():
        module = Path(file).with_suffix("").as_posix().replace("/", ".")
        # an error in a test's teardown is a second case of the test
        got = {(c.get("classname"), c.get("name")) for c in cases
               if c.get("classname", "") == module or c.get("classname", "").startswith(module + ".")}
        if len(got) != len(expected):
            raise RuntimeError(f"{file}: {len(got)} tests with results, {len(expected)} assigned to this part")
    silent = []
    paths = collected_files(tests) if files is None else [tests.parent / f for f in files if f not in kept]
    for path in paths:
        module = path.relative_to(tests.parent).with_suffix("").as_posix().replace("/", ".")
        if not any(name == module or name.startswith(module + ".") for name in reported):
            silent.append(path.relative_to(tests.parent).as_posix())
    if silent:
        raise RuntimeError(f"test files with no results: {silent}")
    return len(cases)


def least_memory(path, done):
    """Write the least memory available while the tests run, in MB, to path (Linux; elsewhere nothing)."""
    least = None
    while not done.wait(1.0) and Path("/proc/meminfo").exists():
        text = Path("/proc/meminfo").read_text(encoding="utf-8")
        now = int(text.split("MemAvailable:")[1].split()[0]) // 1024
        if least is None or now < least:
            least = now
            path.write_text(f"{least} MB\n", encoding="utf-8")


# A pytest plugin for the tests' environment. pytest prints why a test failed when all have run, and a part that is
# stopped never comes to that.
FAILURES_AT_ONCE = '''"""Print why a test failed as soon as it has."""


def pytest_configure(config):
    config.pluginmanager.register(Failures(config), "failures-at-once")


class Failures:
    def __init__(self, config):
        self.config = config

    def pytest_runtest_logreport(self, report):
        if report.failed:
            out = self.config.pluginmanager.get_plugin("terminalreporter")
            out.write_line("")
            out.write_line(f"{report.nodeid} failed ({report.when}):")
            out.write_line(report.longreprtext)
            out.flush()
'''


# A pytest plugin for the same place: of the split files it keeps the tests of this part's units. --split-plan names
# a folder outside the suite with openphysics_shard.py and plan.json; the tests kept are written there, to kept.json.
KEEP_UNITS = '''"""Keep the tests of a split file that this part runs."""
import importlib.util
import json
from pathlib import Path


def pytest_addoption(parser):
    parser.addoption("--split-plan", type=Path, required=True)


def pytest_collection_modifyitems(config, items):
    folder = config.getoption("--split-plan")
    spec = importlib.util.spec_from_file_location("openphysics_shard", folder / "openphysics_shard.py")
    shards = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(shards)
    plan = json.loads((folder / "plan.json").read_text(encoding="utf-8"))
    split = {file: how for file, (how, _) in plan.items()}
    slow = set(json.loads((folder / "left-out.json").read_text(encoding="utf-8")))
    kept, keep, drop, left_out = {file: [] for file in plan}, [], [], 0
    for item in items:
        test = shards._test_id(item, Path(config.rootpath))
        file = test.split("::")[0]
        if file not in plan:
            keep.append(item)
            continue
        if test in slow:
            drop.append(item)
            left_out += 1
            continue
        unit = shards.unit_of(test, split)
        if unit not in shards._file_units(file, split[file]):
            raise RuntimeError(f"no part runs {test}: {unit} is not in the plan")
        if unit in plan[file][1]:
            keep.append(item)
            kept[file].append(test)
        else:
            drop.append(item)
    items[:] = keep
    config.hook.pytest_deselected(items=drop)
    config._openphysics_only_the_empty_rest = not keep and bool(drop)
    (folder / "kept.json").write_text(json.dumps(kept), encoding="utf-8")
    config._openphysics_left_out = left_out


def pytest_terminal_summary(terminalreporter, config):
    if config._openphysics_left_out:
        terminalreporter.write_line(f"{config._openphysics_left_out} slow tests of these files left out; the source parts run them")


def pytest_sessionfinish(session, exitstatus):
    # a share of a runner may hold only the rest of a split file whose tests all have parts of their own
    if exitstatus == 5 and getattr(session.config, "_openphysics_only_the_empty_rest", False):
        session.exitstatus = 0
'''


def write_plan(folder, kept, left_out=()):
    """The folder KEEP_UNITS reads, for one pytest process."""
    folder.mkdir(parents=True)
    shutil.copy2(ROOT / "tools" / "shards" / "openphysics_shard.py", folder)
    (folder / "plan.json").write_text(json.dumps(kept, default=sorted), encoding="utf-8")  # a group is a set of names
    (folder / "left-out.json").write_text(json.dumps(sorted(left_out)), encoding="utf-8")
    return folder


def stop(process):
    """End a pytest process and what it started; Python first writes where each of its threads is (SIGABRT)."""
    if os.name == "nt":
        process.kill()
    else:
        for name, seconds in ((signal.SIGABRT, 10), (signal.SIGKILL, 10)):
            try:
                os.killpg(process.pid, name)
                process.wait(seconds)
            except (ProcessLookupError, subprocess.TimeoutExpired):
                pass
    process.wait()


def run_at_once(commands, logs, *, cwd, env, until=None):
    """Run the commands at the same time, the first one's output as it comes and the others' when they end.
    Every command runs to its end; then the first that failed raises. At the time.monotonic() value until, those
    still running are stopped: a job that reaches its own limit can lose its log, and with it the test that hung."""
    running = []
    for number, command in enumerate(commands, 1):
        log = None if number == 1 else (logs / f"process-{number}.log").open("w+", encoding="utf-8")
        if log is None:
            print("+", " ".join(map(str, command)), flush=True)
        running.append((command, log, subprocess.Popen(
            list(map(str, command)), cwd=cwd, env=env, stdout=log, stderr=subprocess.STDOUT if log else None,
            start_new_session=os.name != "nt")))
    failure, late = None, False
    try:
        for command, log, process in running:
            try:
                process.wait(None if until is None else max(until - time.monotonic(), 0))
            except subprocess.TimeoutExpired:
                late = True
                print("\nThe time is up: stopping the tests. The last test named above is the one that ran."
                      if log is None else f"\nThe time is up: stopping {Path(log.name).name}.", flush=True)
                stop(process)
            if log is not None:
                log.seek(0)
                print("+", " ".join(map(str, command)), log.read(), sep="\n", flush=True)
            if process.returncode and failure is None:
                failure = subprocess.CalledProcessError(process.returncode, command)
    finally:
        for _, log, process in running:
            if process.poll() is None:
                stop(process)
            if log is not None:
                log.close()
    if late:
        raise SystemExit("the tests did not end in time; see the last test of each process above")
    if failure is not None:
        raise failure


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / ".validation" / "installed")
    parser.add_argument("--shard", metavar="K/N", default=None,
                        help="run only part K of N time-balanced parts of the test files")
    parser.add_argument("--processes", type=int, default=1, metavar="P",
                        help="with --shard K/N: run the part in P processes at the same time, after the files "
                             "that need the memory to themselves (tools/shards/memory_files.json)")
    parser.add_argument("--without-slow-tests", action="store_true",
                        help="with --shard: leave out the tests listed in tools/shards/slow_tests.json, which the source "
                             "parts of the same commit run")
    parser.add_argument("--kept-meshloom", type=Path, default=None, metavar="DIR",
                        help="take meshloom's sdist and wheel from DIR when they are of this checkout's sources, else "
                             "build them and keep them there")
    parser.add_argument("--minutes", type=float, default=None, metavar="M",
                        help="stop the tests M minutes after this script began, and say which ones were running")
    args = parser.parse_args()
    until = None if args.minutes is None else time.monotonic() + 60 * args.minutes
    if args.processes < 1 or (args.processes > 1 and args.shard is None):
        parser.error("--processes needs --shard and a number from 1")
    if args.without_slow_tests and args.shard is None:
        parser.error("--without-slow-tests needs --shard")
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
    kept = args.kept_meshloom is not None and take_kept(args.kept_meshloom, dist, meshloom_sources())
    for name in distributions.PACKAGES:
        if name != "meshloom" or not kept:
            distributions.run(sys.executable, "-m", "build", "--no-isolation", "--outdir", dist,
                              ROOT / "packages" / name, cwd=ROOT)
    if args.kept_meshloom is not None and not kept:
        keep(args.kept_meshloom, dist, meshloom_sources())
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
        # Every first-party wheel with all of its extras, resolved against the pins, but an extra that requires one
        # of our distributions this run does not build (openphysics[cad]: the CAD worker), which the release's full
        # install (tools/check_cad_wheel_install.py) installs and tests instead.
        requirements = []
        built = [parse_wheel_filename(w.name)[0] for w in wheels]
        for wheel in wheels:
            name = parse_wheel_filename(wheel.name)[0]
            absent = extras_needing_absent(wheel_metadata(wheel), built)
            for extra, names in absent.items():
                print(f"not installing {name}[{extra}]: it requires {', '.join(names)}, which this run does not build",
                      flush=True)
            extras = [e for e in wheel_extras(wheel) if e not in absent]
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

        site = subprocess.run([python, "-I", "-c", "import sysconfig; print(sysconfig.get_path('purelib'))"], check=True,
                              capture_output=True, text=True, env=env).stdout.strip()
        (Path(site) / "failures_at_once.py").write_text(FAILURES_AT_ONCE, encoding="utf-8")
        (Path(site) / "keep_units.py").write_text(KEEP_UNITS, encoding="utf-8")

        runs = [(None, output / "installed-tests.xml", None)]
        if args.shard is not None:
            part, parts = map(int, args.shard.split("/"))
            width = args.processes + 1 if args.processes > 1 else 1
            runs, report = [], []
            for number in range((part - 1) * width + 1, part * width + 1):
                shard = f"{number}/{parts * width}"
                files, estimate, every, kept = shard_files(suite / "tests", shard, args.processes, args.without_slow_tests)
                left_out = [test for file in kept for test in slow_tests().get(file, ())] if args.without_slow_tests else []
                report.append({"shard": shard, "estimated_seconds": round(estimate, 1), "all_files": len(every),
                               "files": files, "split_files": {file: units for file, (_, units) in kept.items()}})
                print(f"shard {shard}: {len(files)} of {len(every)} test files, "
                      f"about {estimate / 60:.1f} min by durations.json", flush=True)
                runs.append((files, output / f"installed-tests{f'-{number}' if width > 1 else ''}.xml",
                             write_plan(work / "plans" / str(number), kept, left_out) if kept else None))
            if not any(files for files, _, _ in runs):
                raise RuntimeError(f"part {args.shard} has no test files")
            (output / "shard.json").write_text(json.dumps(report if args.processes > 1 else report[0], indent=2)
                                               + "\n", encoding="utf-8")
        # Keep what passing tests print (numerical diagnostics) in the JUnit file.
        def command(files, junit, plan):
            # -v names each test before it runs, so that the log of a hung one ends with its name
            return [python, "-I", "-m", "pytest", "-v", "-ra", "-p", "no:cacheprovider", "-p", "failures_at_once",
                    *(("-p", "keep_units", f"--split-plan={plan}") if plan else ()),
                    "-o", "junit_logging=all", "-o", "junit_log_passing_tests=true",
                    "--confcutdir", suite / "tests", f"--junitxml={junit}", *(files or ["tests"])]

        # the files that need the memory to themselves first, then the other shares at the same time
        steps = [runs] if args.processes == 1 else [[run for run in step if run[0]] for step in (runs[:1], runs[1:])]
        runs = [run for step in steps for run in step]
        logs = output / "logs"  # in the artifact, whatever ends the job
        logs.mkdir()
        done = threading.Event()
        threading.Thread(target=least_memory, args=(output / "least-memory.txt", done), daemon=True).start()
        try:
            for step in filter(None, steps):
                run_at_once([command(*run) for run in step], logs, cwd=suite, env=env, until=until)
        finally:
            done.set()
        count = 0
        for files, junit, plan in runs:
            kept = json.loads((plan / "kept.json").read_text(encoding="utf-8")) if plan else None
            count += check_results(junit, suite / "tests", files, kept)
    part = f" (shard {args.shard})" if args.shard else ""
    print(f"{count} tests passed against {len(wheels)} installed wheels{part}; artifacts: {output}")


if __name__ == "__main__":
    main()
