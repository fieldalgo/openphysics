# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Run one time-balanced part of the pytest suite, for the CI shards.

As a pytest plugin (the Linux source-test jobs of validate.yml)::

    PYTHONPATH=tools/shards python -m pytest -p openphysics_shard --shard 2/4

When pytest runs the whole suite (its ``testpaths``), the plugin finds the test files by name first and
has pytest import only those of part 2; reading all of them took each part about a minute. With paths on
the command line pytest collects them as usual and the plugin deselects the rest. Files are assigned whole, largest first, each
to the part with the least time so far (ties go to the lower part), using the
per-file seconds in ``durations.json`` beside this file; a file missing from the
table counts as the median of the files listed. Every part computes the same
assignment from the same files, so the parts together run every
collected test exactly once. Without ``--shard`` or ``--fast`` the plugin does nothing.

``--fast`` leaves out the tests listed in ``slow_tests.json``, for pull requests; main pushes
run the suite without it, so every test left out here runs there. A test that is not listed
runs, so a new test always does, and so does every test of a file named in ``--changed-files``
(one repository path per line: the files the pull request changes)::

    git diff --name-only origin/main... > changed.txt
    PYTHONPATH=tools/shards python -m pytest -p openphysics_shard --shard 2/4 --fast --changed-files=changed.txt

Write ``--changed-files=PATH`` with the equals sign: pytest chooses its root folder before it loads
this plugin, and would take a separate value for a test path. The plugin refuses that form.

``--cad-worker only`` keeps the test files listed in ``cad_worker_files.json``, those with a test that runs
the CAD worker, and needs the worker; ``--cad-worker without`` keeps the others, so they need not wait for
its build. Many of the listed tests skip when there is no worker, so a file missing from the list must not
pass by skipping: ``without`` puts a stand-in in the worker's place, which tests find like the worker and
which fails and records every call, and the run fails if there was one::

    PYTHONPATH=tools/shards python -m pytest -p openphysics_shard --shard 2/4 --cad-worker=without

As a script, rebuild the table from the JUnit XML of a complete run (all parts)::

    python tools/shards/openphysics_shard.py --update source-tests-*.xml --source "<run>"

or, with ``--slowest``, from several complete runs, one folder of JUnit XML per run,
keeping each file's longest time: a part runs on one runner, so balancing the parts by
the slowest times seen bounds the longest part when it lands on a slow runner::

    python tools/shards/openphysics_shard.py --slowest run-a run-b --source "<runs>"

``--slow-tests`` writes ``slow_tests.json`` from the same folders: the tests whose mean time over
the runs is at least ``--limit`` seconds, and for each of their files the time of its other tests,
which is what the file weighs under ``--fast``::

    python tools/shards/openphysics_shard.py --slow-tests run-a run-b --fast-runs run-c --limit 30 --source "<runs>"

Leaving out a test can make another one slow: the first test left that uses a shared solve pays for
it. ``--fast-runs`` gives runs of the fast tier, one folder each. Their own slow tests join the list,
and with them every test that asks for the same module or session fixture of the file. Run the fast
tier again after the list changed, until no test is slow in it.

Run it from the repository root: test cases are mapped to files by their
dotted class names.
"""
import argparse
import ast
import json
import os
import shutil
import statistics
import sys
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

DURATIONS = Path(__file__).with_name("durations.json")
SLOW_TESTS = Path(__file__).with_name("slow_tests.json")
CAD_FILES = Path(__file__).with_name("cad_worker_files.json")
CAD_STAND_IN = Path(__file__).with_name("cad_worker_stand_in")


def parse_shard(text):
    """Return (part, parts) from "k/n", with 1 <= k <= n."""
    try:
        part, parts = (int(value) for value in str(text).split("/"))
    except ValueError:
        raise ValueError(f"--shard must be k/n with whole numbers, not {text!r}") from None
    if parts < 1 or not 1 <= part <= parts:
        raise ValueError(f"--shard {text!r}: need 1 <= k <= n")
    return part, parts


def load_durations(path=DURATIONS):
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    seconds = data["seconds"]
    if not all(isinstance(v, (int, float)) and v >= 0 for v in seconds.values()):
        raise ValueError(f"{path}: every duration must be a number >= 0")
    return seconds


def load_slow_tests(path=SLOW_TESTS):
    """Return ({test: seconds}, {file: seconds of its other tests}) of the stored list."""
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    tests, rest = data["tests"], data["other_tests_seconds"]
    if {name.split("::")[0] for name in tests} != set(rest):
        raise ValueError(f"{path}: tests and other_tests_seconds must name the same files")
    return tests, rest


def read_changed_files(path):
    return {line.strip() for line in Path(path).read_text(encoding="utf-8").splitlines() if line.strip()}


def load_cad_files(path=CAD_FILES):
    """The test files with a test that runs the CAD worker."""
    files = json.loads(Path(path).read_text(encoding="utf-8"))["files"]
    if files != sorted(set(files)):
        raise ValueError(f"{path}: files must be sorted, each once")
    return set(files)


def weights(files, seconds):
    """Seconds per file; a file missing from the table counts as the median of those listed."""
    known = [seconds[f] for f in set(files) if f in seconds]
    default = statistics.median(known) if known else 1.0
    return {f: seconds.get(f, default) for f in set(files)}


def assign(files, seconds, parts):
    """Map each file to a part index in range(parts); the result depends only on the set of files."""
    weight = weights(files, seconds)
    load = [0.0] * parts
    result = {}
    for f in sorted(weight, key=lambda name: (-weight[name], name)):
        index = min(range(parts), key=lambda i: (load[i], i))
        result[f] = index
        load[index] += weight[f]
    return result


def pytest_addoption(parser):
    group = parser.getgroup("openphysics shard")
    group.addoption("--shard", default=None, metavar="K/N",
                    help="run only part K of N time-balanced parts of the collected test files")
    group.addoption("--cad-worker", choices=("only", "without"), default=None,
                    help="run only the test files that need the CAD worker, or only the others")
    group.addoption("--fast", action="store_true", default=False,
                    help="leave out the tests listed in slow_tests.json")
    group.addoption("--changed-files", default=None, metavar="PATH",
                    help="with --fast, written --changed-files=PATH: a file naming changed files, "
                         "one per line; their tests all run")


def _configure_cad_worker(config, choice):
    """Set up --cad-worker: the files this run leaves to the other kind of part, and the worker its tests find."""
    import pytest
    config._openphysics_cad = choice, load_cad_files()
    if choice == "only":
        worker = os.environ.get("OPENPHYSICS_CAD_WORKER")
        if not worker or not shutil.which(worker):
            raise pytest.UsageError("--cad-worker only needs OPENPHYSICS_CAD_WORKER to name the built CAD worker; "
                                    "without it the tests would skip")
        return
    folder = Path(tempfile.mkdtemp(prefix="openphysics-no-cad-worker-"))
    config._openphysics_cad_calls = folder / "calls.txt"
    config.add_cleanup(lambda: shutil.rmtree(folder, ignore_errors=True))
    os.environ["OPENPHYSICS_CAD_WORKER"] = str(CAD_STAND_IN)
    os.environ["OPENPHYSICS_CAD_STAND_IN_CALLS"] = str(config._openphysics_cad_calls)


def _left_to_other_parts(config, name):
    choice, listed = getattr(config, "_openphysics_cad", None) or (None, set())
    return choice is not None and (name in listed) != (choice == "only")


def pytest_configure(config):
    import pytest
    text, fast = config.getoption("--shard"), config.getoption("--fast")
    changed = config.getoption("--changed-files")
    if changed is not None and not fast:
        raise pytest.UsageError("--changed-files needs --fast")
    if "--changed-files" in config.invocation_params.args:
        raise pytest.UsageError("write --changed-files=PATH with the equals sign: pytest took the separate "
                                f"value for a test path when it chose its root folder, {config.rootpath}")
    if fast and config.inipath is None:
        raise pytest.UsageError(f"--fast needs the suite's configuration file; none found, root folder "
                                f"{config.rootpath}: the names in {SLOW_TESTS.name} would match no test")
    try:
        if config.getoption("--cad-worker") is not None:
            _configure_cad_worker(config, config.getoption("--cad-worker"))
        if text is not None:
            config._openphysics_shard = parse_shard(text)
        if fast:
            config._openphysics_fast = load_slow_tests(), read_changed_files(changed) if changed else set()
        if text is not None and config.args_source.name == "TESTPATHS":
            files = {name for name in suite_files(Path(config.rootpath), config.getini("testpaths"))
                     if not _left_to_other_parts(config, name)}
            config._openphysics_plan = assign(files, file_weights(config), config._openphysics_shard[1])
    except (OSError, ValueError) as error:
        raise pytest.UsageError(str(error)) from None


def suite_files(root, testpaths):
    """The files under testpaths that pytest's default python_files patterns name."""
    return {path.relative_to(root).as_posix() for folder in testpaths
            for pattern in ("test_*.py", "*_test.py") for path in (root / folder).rglob(pattern)}


def file_weights(config):
    """Seconds per file of what this run keeps of it."""
    seconds = load_durations()
    if getattr(config, "_openphysics_fast", None) is None:
        return seconds
    (_, rest), changed = config._openphysics_fast
    # At least a second a file: files of no weight would all go to the one part with the least time.
    return {**seconds, **{f: max(rest[f], 1.0) for f in rest if f not in changed}}


def pytest_ignore_collect(collection_path, config):
    plan = getattr(config, "_openphysics_plan", None)
    if not collection_path.is_file():
        return None
    try:
        name = collection_path.relative_to(config.rootpath).as_posix()
    except ValueError:
        return None
    if _left_to_other_parts(config, name):
        return True
    if plan is None:
        return None
    # A file the plan does not know is collected by every part and kept by the first one.
    return True if plan.get(name, config._openphysics_shard[0] - 1) != config._openphysics_shard[0] - 1 else None


def _file(item, root):
    path = Path(item.path)
    try:
        return path.relative_to(root).as_posix()
    except ValueError:
        return path.as_posix()


def _test_id(item, root):
    """The test's node id with its file relative to root, as slow_tests.json writes it."""
    return "::".join([_file(item, root), *item.nodeid.split("::")[1:]])


def pytest_collection_modifyitems(session, config, items):
    shard = getattr(config, "_openphysics_shard", None)
    fast = getattr(config, "_openphysics_fast", None)
    if shard is None and fast is None:
        return
    root = Path(config.rootpath)
    seconds = file_weights(config)
    # The plan is made from every file, before any test is left out, so all parts agree.
    files = {_file(item, root) for item in items}
    lines, drop = [], []
    if fast is not None:
        (slow, rest), changed = fast
        slow = {name for name in slow if name.split("::")[0] not in changed}
        left_out = [item for item in items if _test_id(item, root) in slow]
        dropped = {id(item) for item in left_out}
        items[:] = [item for item in items if id(item) not in dropped]
        drop += left_out
        lines.append(f"fast: {len(left_out)} tests of {SLOW_TESTS.name} in the files collected here left out; main pushes run them "
                     f"({len(files & changed)} changed test files run in full)")
    if shard is not None:
        part, parts = shard
        plan = getattr(config, "_openphysics_plan", None)
        collected = "collected tests"
        if plan is None:
            plan = assign(files, seconds, parts)
        else:
            plan = {**dict.fromkeys(files, 0), **plan}
            files, collected = set(plan), "tests collected from them"
        keep = [item for item in items if plan[_file(item, root)] == part - 1]
        drop += [item for item in items if plan[_file(item, root)] != part - 1]
        total, items[:] = len(items), keep
        mine = sorted(f for f, index in plan.items() if index == part - 1)
        weight = weights(files, seconds)
        lines.append(
            f"shard {part}/{parts}: {len(mine)} of {len(files)} test files, {len(keep)} of "
            f"{total} {collected}, about {sum(weight[f] for f in mine) / 60:.1f} min "
            f"by {DURATIONS.name} ({len(files - set(seconds))} files not in it)")
    if drop:
        config.hook.pytest_deselected(items=drop)
    config._openphysics_shard_summary = lines


def _cad_calls(config):
    calls = getattr(config, "_openphysics_cad_calls", None)
    if calls is None or not calls.exists():
        return []
    return sorted(set(calls.read_text(encoding="utf-8").splitlines()))


def pytest_sessionfinish(session, exitstatus):
    if _cad_calls(session.config) and exitstatus in (0, 5):
        session.exitstatus = 1


def pytest_terminal_summary(terminalreporter, config):
    called = _cad_calls(config)
    if called:
        terminalreporter.section("the CAD worker was called", red=True)
        terminalreporter.write_line(f"These tests run the CAD worker, which this part does not have. Add their files "
                                    f"to tools/shards/{CAD_FILES.name}:")
        for test in called:
            terminalreporter.write_line(f"  {test}")
    for line in getattr(config, "_openphysics_shard_summary", None) or []:
        terminalreporter.write_line(line)


def _case_file(classname, root):
    parts = classname.split(".")
    for n in range(len(parts), 0, -1):
        path = root.joinpath(*parts[:n]).with_suffix(".py")
        if path.is_file():
            return path.relative_to(root).as_posix()
    return None


def file_seconds(xml_paths, root=Path(".")):
    """Sum the JUnit test-case times per test file."""
    seconds = {}
    for xml_path in xml_paths:
        for case in ET.parse(xml_path).getroot().iter("testcase"):
            name = _case_file(case.get("classname", ""), root)
            if name is None:
                raise SystemExit(f"{xml_path}: no test file for class {case.get('classname')!r}; "
                                 "run from the repository root")
            seconds[name] = seconds.get(name, 0.0) + float(case.get("time", 0) or 0)
    return seconds


def _write(seconds, source, output):
    table = {"source": source, "seconds": {k: round(v, 1) for k, v in sorted(seconds.items())}}
    Path(output).write_text(json.dumps(table, indent=1) + "\n", encoding="utf-8")
    return table


def update(xml_paths, source, output=DURATIONS, root=Path(".")):
    """Sum the JUnit test-case times per test file and write the table."""
    return _write(file_seconds(xml_paths, root), source, output)


def update_slowest(run_dirs, source, output=DURATIONS, root=Path(".")):
    """Write the table from several runs (one folder of JUnit XML each), keeping per test
    file the longest of the runs' sums."""
    seconds = {}
    for run_dir in run_dirs:
        xml_paths = sorted(Path(run_dir).rglob("*.xml"))
        if not xml_paths:
            raise SystemExit(f"{run_dir}: no JUnit XML files")
        for name, value in file_seconds(xml_paths, root).items():
            seconds[name] = max(seconds.get(name, 0.0), value)
    return _write(seconds, source, output)


def test_seconds(xml_paths, root=Path(".")):
    """The JUnit time of every test, keyed by its node id."""
    seconds = {}
    for xml_path in xml_paths:
        for case in ET.parse(xml_path).getroot().iter("testcase"):
            classname = case.get("classname", "")
            name = _case_file(classname, root)
            if name is None:
                raise SystemExit(f"{xml_path}: no test file for class {classname!r}; "
                                 "run from the repository root")
            classes = classname.split(".")[len(Path(name).parts):]
            seconds["::".join([name, *classes, case.get("name")])] = float(case.get("time", 0) or 0)
    return seconds


def mean_test_seconds(run_dirs, root=Path(".")):
    """The mean time of every test over the runs, one folder of JUnit XML each."""
    times = {}
    for run_dir in run_dirs:
        xml_paths = sorted(Path(run_dir).rglob("*.xml"))
        if not xml_paths:
            raise SystemExit(f"{run_dir}: no JUnit XML files")
        for name, value in test_seconds(xml_paths, root).items():
            times.setdefault(name, []).append(value)
    return {name: statistics.fmean(values) for name, values in times.items()}


def shared_fixture_tests(path):
    """{fixture: names of the test functions that ask for it} for the file's module and session fixtures."""
    functions = [node for node in ast.walk(ast.parse(Path(path).read_text(encoding="utf-8")))
                 if isinstance(node, ast.FunctionDef)]

    def is_shared(node):
        return any(isinstance(d, ast.Call) and ast.unparse(d.func).endswith("fixture")
                   and any(k.arg == "scope" and ast.unparse(k.value).strip("'\"") in ("module", "session")
                           for k in d.keywords) for d in node.decorator_list)

    return {fixture.name: {node.name for node in functions if node.name.startswith("test")
                           and fixture.name in {a.arg for a in node.args.args + node.args.kwonlyargs}}
            for fixture in functions if is_shared(fixture)}


def update_slow_tests(run_dirs, limit, source, output=SLOW_TESTS, root=Path("."), fast_run_dirs=()):
    """List the tests whose mean time over the runs, or whose time in a fast-tier run, is at least
    limit, and what is left of their files. A module or session fixture whose solve moved to another
    test (now at least ten times as slow) would move on with each run: its tests are one group."""
    mean = mean_test_seconds(run_dirs, root)
    # Each fast run follows a longer list, so a shared solve moves from test to test: take the longest.
    fast = {}
    for run_dir in fast_run_dirs:
        for name, value in mean_test_seconds([run_dir], root).items():
            fast[name] = max(fast.get(name, 0.0), value)
    slow = {name: round(max(mean.get(name, 0.0), fast.get(name, 0.0)), 1)
            for name in sorted(mean.keys() | fast.keys())
            if max(mean.get(name, 0.0), fast.get(name, 0.0)) >= limit}
    only_fast = [name for name in slow if name in fast and mean.get(name, 0.0) < limit]

    def function(name):
        return name.split("::")[-1].split("[")[0]

    # Slow only there and at least ten times its time in the full runs: it pays for a solve now.
    paying = [name for name in only_fast if name in mean and fast[name] >= 10 * mean[name]]
    grouped = []
    for file in sorted({name.split("::")[0] for name in paying}):
        moved = {function(name) for name in paying if name.split("::")[0] == file}
        for tests in shared_fixture_tests(Path(root) / file).values():
            if moved & tests:
                grouped += [name for name in mean.keys() | fast.keys() if name.split("::")[0] == file
                            and function(name) in tests and name not in slow]
    grouped = sorted(set(grouped))
    slow.update({name: round(max(mean.get(name, 0.0), fast.get(name, 0.0)), 1) for name in grouped})
    slow = dict(sorted(slow.items()))
    # what is left takes the time it had in the fast tier, where one was measured
    mean.update(fast)
    rest = dict.fromkeys(sorted({name.split("::")[0] for name in slow}), 0.0)
    for name, value in mean.items():
        file = name.split("::")[0]
        if file in rest and name not in slow:
            rest[file] += value
    table = {"source": source, "limit_seconds": limit, "tests": slow,
             "slow_only_in_the_fast_tier": only_fast, "sharing_a_fixture_with_those": grouped,
             "other_tests_seconds": {name: round(value, 1) for name, value in rest.items()}}
    Path(output).write_text(json.dumps(table, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    return table


def add_fast_runs(run_dirs, source, slow_tests=SLOW_TESTS, durations=DURATIONS, root=Path("."),
                  margin=1.5, group_from=300.0):
    """Add to the stored tables what runs of the fast tier show, without the full runs they were made from.

    One run is on fast and slow runners (0.66 to 1.56 times the usual time so far), so a test joins the list
    at margin times its limit. A test at least ten times as slow as every other one left that asks for the same
    module or session fixture pays for their solve, which would move to the next one: from group_from seconds
    they all join; below that none does, since a part has about eight minutes of tests and such a solve does
    not set its length, while the group may be a hundred quick checks. A test file durations.json does not list gets its time."""
    data = json.loads(Path(slow_tests).read_text(encoding="utf-8"))
    table = json.loads(Path(durations).read_text(encoding="utf-8"))
    tests, seconds = data["tests"], {}
    for run_dir in run_dirs:
        for name, value in mean_test_seconds([run_dir], root).items():
            seconds[name] = max(seconds.get(name, 0.0), value)

    def function(name):
        return name.split("::")[-1].split("[")[0]

    slow, grouped = [], set()
    for name in sorted(name for name, value in seconds.items()
                       if value >= margin * data["limit_seconds"] and name not in tests):
        file, listed = name.split("::")[0], True
        for sharing in shared_fixture_tests(Path(root) / file).values():
            others = {other for other in seconds if other.split("::")[0] == file and function(other) in sharing
                      and other != name and other not in tests} if function(name) in sharing else set()
            if others and all(10 * seconds[other] <= seconds[name] for other in others):
                if seconds[name] >= group_from:
                    grouped |= others
                else:
                    listed = False
        if listed:
            slow.append(name)
    grouped -= set(slow)
    tests.update({name: round(seconds[name], 1) for name in [*slow, *grouped]})
    data["tests"] = dict(sorted(tests.items()))
    data["slow_only_in_the_fast_tier"] = sorted({*data["slow_only_in_the_fast_tier"], *slow})
    data["sharing_a_fixture_with_those"] = sorted({*data["sharing_a_fixture_with_those"], *grouped})
    left = dict.fromkeys({name.split("::")[0] for name in seconds}, 0.0)
    total = dict(left)
    for name, value in seconds.items():
        total[name.split("::")[0]] += value
        if name not in tests:
            left[name.split("::")[0]] += value
    rest = data["other_tests_seconds"]
    for file in {name.split("::")[0] for name in tests}:
        if file in left:
            rest[file] = round(left[file], 1)
    data["other_tests_seconds"] = dict(sorted(rest.items()))
    added = sorted(file for file in total if file not in table["seconds"])
    table["seconds"].update({file: round(total[file], 1) for file in added})
    table["seconds"] = dict(sorted(table["seconds"].items()))
    if slow or grouped:
        data["source"] += f"; {source}"
    if added:
        table["source"] += f"; new files: {source}"
    Path(slow_tests).write_text(json.dumps(data, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    Path(durations).write_text(json.dumps(table, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return {"slow tests added": slow, "tests sharing their solve added": sorted(grouped),
            "test files added to the durations": added}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--update", nargs="+", metavar="JUNIT_XML",
                      help="JUnit XML files of one complete run")
    mode.add_argument("--slowest", nargs="+", metavar="RUN_DIR",
                      help="one folder of JUnit XML per complete run; each file's longest time is kept")
    mode.add_argument("--slow-tests", nargs="+", metavar="RUN_DIR",
                      help="one folder of JUnit XML per complete run; writes slow_tests.json")
    parser.add_argument("--fast-runs", nargs="+", default=[], metavar="RUN_DIR",
                        help="with --slow-tests: runs of the fast tier; the tests slow there are listed too")
    parser.add_argument("--limit", type=float, default=30.0,
                        help="with --slow-tests: the mean seconds from which a test is listed (default 30)")
    parser.add_argument("--source", required=True, help="where the times come from (run, commit)")
    parser.add_argument("--output", help="default: durations.json, or slow_tests.json with --slow-tests")
    args = parser.parse_args(argv)
    args.output = args.output or str(SLOW_TESTS if args.slow_tests else DURATIONS)
    if args.slow_tests:
        table = update_slow_tests(args.slow_tests, args.limit, args.source, args.output,
                                  fast_run_dirs=args.fast_runs)
        print(f"{len(table['tests'])} tests of {len(table['other_tests_seconds'])} files, "
              f"{sum(table['tests'].values()) / 60:.1f} min, written to {args.output}")
        return
    if args.slowest:
        table = update_slowest(args.slowest, args.source, args.output)
    else:
        table = update(args.update, args.source, args.output)
    total = sum(table["seconds"].values())
    print(f"{len(table['seconds'])} test files, {total / 60:.1f} min, written to {args.output}")


if __name__ == "__main__":
    sys.exit(main())
