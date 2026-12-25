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

A file of more than five minutes in this run is split: its tests listed in ``slow_tests.json`` go to parts
one by one and the rest of the file together. A file whose tests share work, a module or session fixture or
a cache, stays whole, since each part would repeat it, unless ``split_files.json`` names that work and says
how to split it; the end of the log names the files that stayed whole for work not reviewed there.

``--cad-worker only`` keeps the test files listed in ``cad_worker_files.json``, those with a test that runs
the CAD worker, and needs the worker; ``--cad-worker without`` keeps the others, so they need not wait for
its build. Many of the listed tests skip when there is no worker, so a file missing from the list must not
pass by skipping: ``without`` puts a stand-in in the worker's place, which tests find like the worker and
which fails and records every call, and the run fails if there was one::

    PYTHONPATH=tools/shards python -m pytest -p openphysics_shard --shard 2/4 --cad-worker=without

``--processes 2`` is for a runner that runs two pytest processes at once. Its tests are then three parts in a
row: the first runs alone, the other two then run at the same time. A part without files ends at once, with
status 0.
``memory_files.json`` lists the files that need much memory with the peak measured: the largest go to first
parts, and the others to second parts, so that no two of them ever run at once. Measure a file by itself, since
a process keeps memory of the tests before::

    PYTHONPATH=tools/shards python -m pytest -p openphysics_shard --memory-record=peak.jsonl tests/galerkin/test_x.py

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

A change that adds or moves tests does not edit the tables: two such changes would conflict in them each time. It adds
one file of its own, ``added/<topic>.json``, with the parts of the tables it needs::

    {"durations": {"seconds": {"tests/x/test_new.py": 40.0}},
     "slow_tests": {"tests": {"tests/x/test_new.py::test_long": 90.0}, "other_tests_seconds": {"tests/x/test_new.py": 5.0}}}

A file with more than 30 s in ``seconds`` needs a listed test, or its longest one under ``longest_test`` beside ``seconds``
when all are short; tools/check_rules.py fails otherwise (``files_without_a_list``). A time guessed before the first run
says neither, so take the piece from the pull request's run.

``read_table`` reads a table with these pieces, which go before it; ``refresh_from_runs.py`` writes a piece with
``--piece <topic>``, and without it moves all pieces into the tables.

Run it from the repository root: test cases are mapped to files by their
dotted class names.
"""
import argparse
import ast
import json
import os
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
import threading
import time
import xml.etree.ElementTree as ET
import zlib
from pathlib import Path

DURATIONS = Path(__file__).with_name("durations.json")
SLOW_TESTS = Path(__file__).with_name("slow_tests.json")
MEMORY_FILES = Path(__file__).with_name("memory_files.json")
SPLIT_FILES = Path(__file__).with_name("split_files.json")
# What a piece in added/ may hold of each table: numbers and reviews by name, or lists of names.
PIECES = {
    "durations": {"seconds", "longest_test"}, "memory_files": {"peak_mb"}, "split_files": {"files", "same_process"},
    "cad_worker_files": {"files", "files_that_only_name_it"},
    "slow_tests": {"tests", "other_tests_seconds", "listed_below_the_limit", "left_sharing_work",
                   "slow_only_in_the_fast_tier", "sharing_a_fixture_with_those"}}
UNLISTED_LIMIT = 600.0  # seconds: a pull request fails when one file's slow tests that are not listed take this long
CLOSE = 1.1  # a time of main measured on two runners or more replaces one that is further off
MARGIN = 1.5  # one run is on fast and slow runners: a test joins the slow list at this many times its limit
_SECONDS = {}  # of each test of this session
SPLIT_FROM = 300.0  # seconds of a file in this run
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


def read_piece(path):
    """A piece of the tables, {table: {key: content}}, checked for names nothing reads and values that are no times."""
    try:
        piece = json.loads(Path(path).read_text(encoding="utf-8"))
    except ValueError as error:
        raise ValueError(f"{path}: not JSON: {error}") from None
    if not isinstance(piece, dict) or not all(isinstance(keys, dict) and isinstance(keys.get("removed", {}), dict)
                                              for keys in piece.values()):
        raise ValueError(f"{path}: a piece is an object of tables, each an object of its keys")
    for table, keys in piece.items():
        unknown = sorted({*keys, *keys.get("removed", {})} - PIECES[table] - {"removed"}) if table in PIECES else [table]
        if unknown:
            raise ValueError(f"{path}: {', '.join(unknown)}: a piece holds {json.dumps({k: sorted(v) for k, v in PIECES.items()})}, "
                             "and under removed the names to leave out of them")
        for key, content in keys.items():
            if key in ("seconds", "longest_test", "tests", "other_tests_seconds", "left_sharing_work", "peak_mb"):
                wrong = [name for name, value in content.items() if isinstance(value, bool) or not (
                    isinstance(value, (int, float)) and value >= 0 or value is None and key == "left_sharing_work")]
                if wrong:
                    raise ValueError(f"{path}: {key} of {table}: a number >= 0 is needed for {wrong}")
    return piece


def read_table(path):
    """The table with the pieces in added/ beside it. A piece goes before the table. Of two pieces the larger time or
    memory counts: each was checked without the other, and a run on main must not fail for that."""
    path = Path(path)
    table, given = json.loads(path.read_text(encoding="utf-8")), {}
    files = sorted((path.parent / "added").glob("*.json")) if path.stem in PIECES else []
    pieces = [(source, read_piece(source).get(path.stem, {})) for source in files]
    for _, piece in pieces:  # first what is gone, such as a renamed test; what any piece adds stays
        for key, names in piece.pop("removed", {}).items():
            old = table.get(key, [])
            table[key] = ([name for name in old if name not in names] if isinstance(old, list) else
                          {name: value for name, value in old.items() if name not in names})
    for source, piece in pieces:
        for key, content in piece.items():
            if isinstance(content, list):
                table[key] = sorted({*table.get(key, []), *content})
                continue
            for name, value in content.items():
                old = given.get((key, name), value)
                if None in (old, value):
                    value = value if old is None else old
                elif isinstance(old, (int, float)) and isinstance(value, (int, float)):
                    value = max(old, value)
                elif old != value:
                    raise ValueError(f"{source}: another piece in {source.parent} says otherwise of {name} ({key} of {path.name}); "
                                     "keep one of the two entries")
                table.setdefault(key, {})[name] = given[key, name] = value
            table[key] = dict(sorted(table[key].items()))
    if path.stem == "slow_tests" and pieces:
        # one piece may take the last listed test of a file away while another lists one there without the file's rest
        files = {name.split("::")[0] for name in table["tests"]}
        table["other_tests_seconds"] = {file: table["other_tests_seconds"].get(file, 0.0) for file in sorted(files)}
    return table


def write_table(path, table):
    path = Path(path)
    indent = re.search(r"^{\n( +)", path.read_text(encoding="utf-8")) if path.is_file() else None  # as it is
    path.write_text(json.dumps(table, indent=len(indent[1]) if indent else 1, ensure_ascii=False) + "\n", encoding="utf-8")


def fold_pieces(folder=DURATIONS.parent):
    """Move the pieces in added/ into the tables; return their names."""
    pieces = sorted((Path(folder) / "added").glob("*.json"))
    if pieces:
        tables = {name: read_table(Path(folder) / f"{name}.json") for name in PIECES}  # all read before one is written
        tables["durations"].pop("longest_test", None)  # it answers for the times of the pieces only
        for name, table in tables.items():
            write_table(Path(folder) / f"{name}.json", table)
        for piece in pieces:
            piece.unlink()
    return [piece.name for piece in pieces]


def add_to_piece(path, table, before, after):
    """Write how after differs from before, of the table with this name, to the piece at path."""
    path = Path(path)
    piece = read_piece(path) if path.is_file() else {}
    part = piece.get(table, {})
    for key in sorted(PIECES[table]):
        old, new = before.get(key), after.get(key)
        if isinstance(new, list):
            found = sorted({*part.get(key, []), *(set(new) - set(old or []))})
        else:
            found = {name: value for name, value in (new or {}).items() if name not in (old or {}) or old[name] != value}
            found = dict(sorted({**part.get(key, {}), **found}.items()))
        if found:
            part[key] = found
        gone = sorted({*part.get("removed", {}).get(key, []), *(set(old or []) - set(new or []))})
        if gone:
            part["removed"] = {**part.get("removed", {}), key: gone}
            part[key] = ([name for name in found if name not in set(old or []) - set(new or [])] if isinstance(new, list) else
                         {name: value for name, value in found.items() if name in (new or {})})
            if not part[key]:
                del part[key]
    if part:
        path.parent.mkdir(exist_ok=True)
        write_table(path, dict(sorted({**piece, table: part}.items())))


def load_durations(path=DURATIONS):
    data = read_table(path)
    seconds = data["seconds"]
    if not all(isinstance(v, (int, float)) and v >= 0 for v in seconds.values()):
        raise ValueError(f"{path}: every duration must be a number >= 0")
    return seconds


def load_slow_tests(path=SLOW_TESTS):
    """Return ({test: seconds}, {file: seconds of its other tests}) of the stored list."""
    data = read_table(path)
    tests, rest = data["tests"], data["other_tests_seconds"]
    differ = sorted({name.split("::")[0] for name in tests} ^ set(rest))
    if differ:
        raise ValueError(f"{path}: tests and other_tests_seconds must name the same files: {differ}")
    return tests, rest


def read_changed_files(path):
    return {line.strip() for line in Path(path).read_text(encoding="utf-8").splitlines() if line.strip()}


def load_cad_files(path=CAD_FILES):
    """The test files with a test that runs the CAD worker."""
    files = read_table(path)["files"]
    if files != sorted(set(files)):
        raise ValueError(f"{path}: files must be sorted, each once")
    return set(files)


def load_split_files(path=SPLIT_FILES):
    """{file: (groups of test functions or cases to keep together, the shared work that was reviewed, into how many
    pieces the unlisted tests go)} for the files to split, and None for the files to keep whole. Every entry gives
    its reason."""
    result = {}
    for file, entry in read_table(path)["files"].items():
        if not entry.get("why") or not isinstance(entry["split"], bool):
            raise ValueError(f"{path}: {file} needs a why and split true or false")
        result[file] = ([set(group) for group in entry.get("together", [])],
                        set(entry.get("shares", [])), entry.get("rest", 1)) if entry["split"] else None
    return result


def load_same_process(path=SPLIT_FILES):
    """The groups of files that one process runs, sorted by name, because each needs a solve the process then keeps."""
    groups = []
    for name, entry in read_table(path).get("same_process", {}).items():
        files = entry["files"]
        if not entry.get("why") or len(files) < 2 or files != sorted(set(files)):
            raise ValueError(f"{path}: same_process {name} needs a why and two or more files, sorted, each once")
        groups.append(files)
    known = [file for group in groups for file in group]
    if len(known) != len(set(known)):
        raise ValueError(f"{path}: a file is in two same_process groups")
    return groups


def join_files(units, seconds, groups, apart=()):
    """(units, seconds, {file: the file that stands for its group}): each group counts as its first file, with the
    time of all. Files in ``apart`` (they need much memory) and files that were split stay on their own."""
    units, seconds, stands = set(units), dict(seconds), {}
    for group in groups:
        here = [file for file in group if file in units and file not in apart]
        if len(here) > 1:
            weight = weights(units, seconds)
            seconds[here[0]] = sum(weight[file] for file in here)
            stands.update(dict.fromkeys(here[1:], here[0]))
    return units - set(stands), seconds, stands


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


def load_memory_files(path=MEMORY_FILES):
    """(files that run alone on their runner, files of which one runs at a time), by the memory measured."""
    data = read_table(path)
    peak, alone, listed = data["peak_mb"], data["alone_from_mb"], data["one_at_a_time_from_mb"]
    if list(peak) != sorted(peak) or not all(value >= listed for value in peak.values()):
        raise ValueError(f"{path}: peak_mb must be sorted by name and list files of {listed} MB or more")
    heavy = {file for file, value in peak.items() if value >= alone}
    return heavy, set(peak) - heavy


def assign_lanes(units, seconds, runners, processes, memory):
    """Map each unit to a lane in range(runners * (processes + 1)); the result depends only on the set of units.

    A runner runs its first lane by itself and then the others at the same time, one process each. The files that
    run alone go to first lanes, and those of which one runs at a time to second lanes."""
    alone, one_at_a_time = memory
    weight = weights(units, seconds)
    width = processes + 1
    load, result = [[0.0] * width for _ in range(runners)], {}

    def end(runner, lane):
        """When the runner would come to a further unit in this lane; what runs alone delays all its processes."""
        return load[runner][0] + (load[runner][lane] if lane else max(load[runner][1:]))

    for unit in sorted(weight, key=lambda name: (-weight[name], name)):
        file = unit.split("::")[0]
        lanes = [0] if file in alone else [1] if file in one_at_a_time else range(1, width)
        runner, lane = min(((r, k) for r in range(runners) for k in lanes), key=lambda place: (end(*place), place))
        load[runner][lane] += weight[unit]
        result[unit] = runner * width + lane
    return result


def pytest_addoption(parser):
    group = parser.getgroup("openphysics shard")
    group.addoption("--shard", default=None, metavar="K/N",
                    help="run only part K of N time-balanced parts of the collected test files")
    group.addoption("--processes", type=int, default=1, metavar="P",
                    help="with --shard: a runner has P + 1 parts in a row, the first run alone and the others at "
                         "the same time; memory_files.json says which files need that")
    group.addoption("--memory-record", default=None, metavar="PATH",
                    help="write the largest memory of each test and its child processes, in MB (Linux)")
    group.addoption("--cad-worker", choices=("only", "without"), default=None,
                    help="run only the test files that need the CAD worker, or only the others")
    group.addoption("--fast", action="store_true", default=False,
                    help="leave out the tests listed in slow_tests.json")
    group.addoption("--changed-files", default=None, metavar="PATH",
                    help="with --fast, written --changed-files=PATH: a file naming changed files, "
                         "one per line; their tests all run")
    group.addoption("--stop-after", type=float, default=None, metavar="SECONDS",
                    help="start no test later than this many seconds after the first; the end of the run says how many "
                         "were left out. Only for a job that runs tests again which other parts run in full")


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


def _first(hook):
    import pytest
    return pytest.hookimpl(tryfirst=True)(hook)


class StopAfter:
    """--stop-after: leave out the tests whose turn comes when the time is up."""

    def __init__(self, seconds, clock=time.monotonic):
        self.seconds, self.clock, self.start, self.left = seconds, clock, None, []

    @_first
    def pytest_runtest_protocol(self, item):
        self.start = self.clock() if self.start is None else self.start
        if self.clock() - self.start < self.seconds:
            return None
        self.left.append(item.nodeid)
        return True                                  # said to be done: pytest neither runs nor reports it

    def pytest_terminal_summary(self, terminalreporter):
        if self.left:
            files = sorted({test.partition("::")[0] for test in self.left})
            terminalreporter.write_line(f"stopped after {self.seconds:g} s: {len(self.left)} tests of {len(files)} files "
                                        f"were not run here ({', '.join(files)})")


def pytest_configure(config):
    import pytest
    if config.getoption("--stop-after") is not None:
        config.pluginmanager.register(StopAfter(config.getoption("--stop-after")), "openphysics-stop-after")
    text, fast = config.getoption("--shard"), config.getoption("--fast")
    changed = config.getoption("--changed-files")
    if changed is not None and not fast:
        raise pytest.UsageError("--changed-files needs --fast")
    if "--changed-files" in config.invocation_params.args:
        raise pytest.UsageError("write --changed-files=PATH with the equals sign: pytest took the separate "
                                f"value for a test path when it chose its root folder, {config.rootpath}")
    if config.getoption("--memory-record"):
        config.pluginmanager.register(MemoryRecord(config.getoption("--memory-record")), "openphysics-memory")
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
            _make_plan(config, files)
            part, processes = config._openphysics_shard[0], config.getoption("--processes")
            if processes > 1 and part - 1 not in config._openphysics_plan.values():
                pytest.exit(f"shard {text}: the plan has no file for this share of the runner", returncode=0)
    except (OSError, ValueError) as error:
        raise pytest.UsageError(str(error)) from None


def _make_plan(config, files):
    """Assign the files, or the units of the large ones, to parts: the same in every part."""
    fast = getattr(config, "_openphysics_fast", None)
    slow = fast[0][0] if fast else load_slow_tests()[0]
    if fast:  # the listed tests of the other files do not run
        slow = {name: value for name, value in slow.items() if name.split("::")[0] in fast[1]}
    seconds, split, unreviewed = split_large_files(files, file_weights(config), slow, load_split_files(),
                                                   Path(config.rootpath))
    units = (set(files) - set(split)) | {unit for file in split for unit in _file_units(file, split[file])}
    parts, processes = config._openphysics_shard[1], config.getoption("--processes")
    alone, one_at_a_time = load_memory_files() if processes > 1 else (set(), set())
    units, joined, stands = join_files(units, seconds, load_same_process(), alone | one_at_a_time)
    if processes == 1:
        config._openphysics_plan = assign(units, joined, parts)
    elif parts % (processes + 1):
        raise ValueError(f"--processes {processes} needs a number of parts that {processes + 1} divides, not {parts}")
    else:
        if fast:  # of a file that did not change only the fast tests run, and none of them needs the memory to itself
            alone, one_at_a_time = alone & fast[1], one_at_a_time | (alone - fast[1])
        config._openphysics_plan = assign_lanes(units, joined, parts // (processes + 1), processes,
                                                (alone, one_at_a_time))
    config._openphysics_plan.update({file: config._openphysics_plan[first] for file, first in stands.items()})
    # the part that runs files the plan does not know: one with files, since the others end before they collect
    config._openphysics_keeper = min((part for part in config._openphysics_plan.values()
                                      if processes == 1 or part % (processes + 1)), default=0)
    config._openphysics_split, config._openphysics_unreviewed = split, unreviewed
    config._openphysics_seconds = seconds


def _unit(config, test):
    return unit_of(test, config._openphysics_split)


def unit_of(test, split):
    """The unit of a test: a file, or for a split file the listed test itself, its group or the rest."""
    file = test.split("::")[0]
    tests, groups, rest = split.get(file, ({}, [], 1))
    if test in tests:
        return tests[test]
    for number, group in enumerate(groups):
        if _in_group(test, group) and f"{file}::group {number}" in tests.values():
            return f"{file}::group {number}"
    return _rest_unit(file, rest, zlib.crc32(test.encode("utf-8")) % rest)


def _rest_unit(file, rest, number):
    return file if rest == 1 else f"{file}::rest {number}"


def _file_units(file, split):
    """All units of a split file: its listed tests, their groups and the pieces of the rest."""
    tests, _, rest = split
    return {*tests.values(), *(_rest_unit(file, rest, number) for number in range(rest))}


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
    # A file the plan does not know is collected by every part and kept by one, _openphysics_keeper.
    part = config._openphysics_shard[0] - 1
    split = config._openphysics_split.get(name)
    units = {name} if split is None else _file_units(name, split)
    return None if not units & set(plan) or part in {plan[unit] for unit in units} else True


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
        collected = "tests collected from them"
        if getattr(config, "_openphysics_plan", None) is None:
            _make_plan(config, files)
            collected = "collected tests"
        plan = {**dict.fromkeys(files, config._openphysics_keeper), **config._openphysics_plan}
        keep = [item for item in items if plan[_unit(config, _test_id(item, root))] == part - 1]
        kept = {id(item) for item in keep}
        drop += [item for item in items if id(item) not in kept]
        # a share of a runner may hold only the rest of a split file whose tests are all listed, so no test
        config._openphysics_nothing_left = not keep and config.getoption("--processes") > 1 and collected != "collected tests"
        total, items[:] = len(items), keep
        seconds, split = config._openphysics_seconds, config._openphysics_split
        mine = sorted(unit for unit, index in plan.items() if index == part - 1)
        weight = weights(plan, seconds)
        lines.append(
            f"shard {part}/{parts}: {len({unit.split('::')[0] for unit in mine})} of "
            f"{len({unit.split('::')[0] for unit in plan})} test files, {len(keep)} of "
            f"{total} {collected}, about {sum(weight[unit] for unit in mine) / 60:.1f} min "
            f"by {DURATIONS.name} ({len(set(plan) - set(seconds))} files not in it)")
        if split:
            lines.append(f"split over the parts, by test: {', '.join(sorted(split))}")
        for file, reasons in config._openphysics_unreviewed.items():
            lines.append(f"kept whole, {weight[file] / 60:.0f} min: {file} shares work between its tests "
                         f"({', '.join(reasons)}); say how to split it, or why not, in tools/shards/{SPLIT_FILES.name}")
    if drop:
        config.hook.pytest_deselected(items=drop)
    config._openphysics_shard_summary = lines


def _tree_mb(root_pid):
    """Resident memory of a process and its descendants, in MB, from /proc."""
    page, parents, size = os.sysconf("SC_PAGE_SIZE"), {}, {}
    for entry in os.listdir("/proc"):
        if entry.isdigit():
            try:
                fields = Path("/proc", entry, "stat").read_text(encoding="utf-8", errors="replace").rpartition(")")[2].split()
            except OSError:  # it ended meanwhile
                continue
            parents.setdefault(int(fields[1]), []).append(int(entry))
            size[int(entry)] = int(fields[21]) * page
    todo, total = [root_pid], 0
    while todo:
        pid = todo.pop()
        total += size.get(pid, 0)
        todo += parents.get(pid, ())
    return total / 1e6


class MemoryRecord:
    """The largest memory of the process tree while each test runs, sampled twice a second."""

    def __init__(self, path):
        self.path, self.peak = Path(path), 0.0
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.path.write_text("", encoding="utf-8")
        threading.Thread(target=self._sample, daemon=True).start()

    def _sample(self):
        while True:
            self.peak = max(self.peak, _tree_mb(os.getpid()))
            time.sleep(0.5)

    def pytest_runtest_logstart(self, nodeid, location):
        self.peak = 0.0

    def pytest_runtest_logfinish(self, nodeid, location):
        peak = max(self.peak, _tree_mb(os.getpid()))
        with self.path.open("a", encoding="utf-8") as out:  # line by line: a killed run keeps what it had
            out.write(json.dumps([nodeid, round(peak)]) + "\n")


def _cad_calls(config):
    calls = getattr(config, "_openphysics_cad_calls", None)
    if calls is None or not calls.exists():
        return []
    return sorted(set(calls.read_text(encoding="utf-8").splitlines()))


def pytest_sessionfinish(session, exitstatus):
    if exitstatus in (0, 5) and (_cad_calls(session.config) or unlisted_files(slow_newcomers(session.config, _SECONDS))):
        session.exitstatus = 1
    elif exitstatus == 5 and getattr(session.config, "_openphysics_nothing_left", False):
        session.exitstatus = 0


def pytest_runtest_logreport(report):
    seconds = _SECONDS.setdefault(report.nodeid, 0.0)
    _SECONDS[report.nodeid] = seconds + report.duration


def files_of_pieces(folder=DURATIONS.parent):
    """The test files whose time comes from a piece in added/."""
    return {file for piece in (Path(folder) / "added").glob("*.json")
            for file in read_piece(piece).get("durations", {}).get("seconds", {})}


def files_without_a_list(folder=DURATIONS.parent):
    """{file: seconds} of the files to which a piece in added/ gives more than the limit of slow_tests.json though no
    test of theirs is listed and ``longest_test`` does not say, from a run, that the longest is too short for the list
    (below MARGIN times the limit). Their slow tests would run on every pull request."""
    slow, table = read_table(Path(folder) / SLOW_TESTS.name), read_table(Path(folder) / DURATIONS.name)
    listed = {name.split("::")[0] for name in slow["tests"]}
    limit, longest = slow["limit_seconds"], table.get("longest_test", {})
    return {file: table["seconds"][file] for file in sorted(files_of_pieces(folder) - listed)
            if table["seconds"][file] > limit and not longest.get(file, float("inf")) < MARGIN * limit}


def slow_newcomers(config, seconds):
    """[(seconds, test)] of the tests a pull request ran that slow_tests.json should have: from half again its limit,
    and not on it. In a test file the pull request changes the listed ones run too, on purpose; the others there are
    its own new slow tests, which it can list before it lands."""
    fast = getattr(config, "_openphysics_fast", None)
    if fast is None:
        return []
    limit = MARGIN * read_table(SLOW_TESTS)["limit_seconds"]
    return sorted(((value, name) for name, value in seconds.items()
                   if value >= limit and name not in fast[0][0]), reverse=True)


def unlisted_files(found):
    """{file: seconds} of the files whose tests in ``slow_newcomers`` add up to UNLISTED_LIMIT or more. Such a file is
    not split, so the pull request waits for all of it in one part, and after the merge every other one does too."""
    files = {}
    for value, name in found:
        file = name.split("::")[0]
        files[file] = files.get(file, 0.0) + value
    return {file: value for file, value in files.items() if value >= UNLISTED_LIMIT}


def _report_newcomers(terminalreporter, config):
    found = slow_newcomers(config, _SECONDS)
    if not found:
        return
    failing = unlisted_files(found)
    command = f"python tools/shards/refresh_from_runs.py {os.environ.get('GITHUB_RUN_ID', '<run id>')} --piece <topic>"
    lines = [f"Slow tests that every pull request runs until {SLOW_TESTS.name} lists them. After the run ends: {command}",
             *(f"  {value:.0f} s  {name}" for value, name in found)]
    lines[:0] = [f"FAILED: {value / 60:.0f} min of slow tests of {file} are not listed. After the merge every pull request would "
                 "run them in one part. List them in this pull request." for file, value in failing.items()]
    terminalreporter.section("slow tests not listed")
    for line in lines:
        terminalreporter.write_line(line)
    if os.environ.get("GITHUB_STEP_SUMMARY"):
        with open(os.environ["GITHUB_STEP_SUMMARY"], "a", encoding="utf-8") as out:
            out.write("".join(f"## :x: `{file}`: {value / 60:.0f} min of slow tests are not listed\n\nThis fails the check. "
                              for file, value in failing.items())
                      + f"**Slow tests not listed.** Every pull request runs them until `{SLOW_TESTS.name}` lists them. "
                      f"After the run ends: `{command}`\n\n" + "".join(f"- {v:.0f} s `{n}`\n" for v, n in found) + "\n")


def pytest_terminal_summary(terminalreporter, config):
    _report_newcomers(terminalreporter, config)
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


def _test_modules(path, root):
    """The test file and the test modules it imports, directly or through another: (path, syntax tree) each."""
    folders = [root / name for name in ("tests/simcase", "tests/simcase/lib", "tests/_support", "tests/galerkin",
                                        "tests/meshloom", "tools/tests")]
    todo, seen = [Path(path)], set()
    while todo:
        module = todo.pop()
        if module in seen or not module.is_file():
            continue
        seen.add(module)
        text = module.read_text(encoding="utf-8")
        yield module, ast.parse(text)
        for name in re.findall(r"(?m)^\s*(?:from|import) ([\w.]+)", text):
            todo += [folder / (name.replace(".", "/") + ".py") for folder in folders]


def _functions(tree):
    return [node for node in ast.walk(tree) if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef))]


def _caches(tree):
    """The names in a module that keep work for the next caller: cached functions, and module-level containers
    that start empty, or a None, which a function fills."""
    functions = _functions(tree)
    found = [node.name for node in functions
             if any(re.search(r"\b(lru_cache|cache|cached_property)\b", ast.unparse(d)) for d in node.decorator_list)]
    empty = {target.id for node in tree.body if isinstance(node, ast.Assign)
             and ast.unparse(node.value) in ("{}", "[]", "None", "dict()", "list()", "set()")
             for target in node.targets if isinstance(target, ast.Name)}
    return found + sorted({name for name in empty for node in functions if re.search(
        rf"\b{name}\[[^\n]*\] = |\b{name}\.(append|setdefault|update|add|extend)\(|\bglobal [^\n]*\b{name}\b",
        ast.unparse(node))})


def shared_work(path, root=Path(".")):
    """Why the tests of a file, run in separate parts, would repeat work: its module and session fixtures that
    several tests ask for, and the caches of the file and of the test modules it imports. Empty when none is seen."""
    found = [f"fixture {name}" for name, tests in sorted(shared_fixture_tests(path).items()) if len(tests) > 1]
    return found + [f"cache {module.name}:{name}" for module, tree in _test_modules(path, root) for name in _caches(tree)]


def work_users(path, root=Path(".")):
    """{shared fixture or cache: names of the file's test functions that reach it}, also through helpers and other
    fixtures. Read from the source by name, so it may name a test that does not use the work, never miss a
    use through plain names."""
    work, reaches, tests = {f"fixture {name}": name for name in shared_fixture_tests(path)}, {}, []
    for module, tree in _test_modules(path, root):
        work.update({f"cache {module.name}:{name}": name for name in _caches(tree)})
        for node in tree.body:
            names = [node.name] if hasattr(node, "name") else [
                target.id for target in getattr(node, "targets", [getattr(node, "target", None)])
                if isinstance(target, ast.Name)]
            used = {sub.id for sub in ast.walk(node) if isinstance(sub, ast.Name)}
            used |= {sub.attr for sub in ast.walk(node) if isinstance(sub, ast.Attribute)}
            for function in _functions(node):  # a test or a fixture asks for fixtures by its argument names
                if function.name.startswith("test") or "fixture" in " ".join(map(ast.unparse, function.decorator_list)):
                    used |= {argument.arg for argument in function.args.args + function.args.kwonlyargs}
                if module == Path(path) and function.name.startswith("test"):
                    tests.append(function.name)
                    names = [*names, function.name]
            for name in names:
                reaches.setdefault(name, set()).update(used)
    result = {label: set() for label in work}
    for test in tests:
        todo, seen = [test], set()
        while todo:
            name = todo.pop()
            if name not in seen:
                seen.add(name)
                todo += reaches.get(name, ())
        for label, name in work.items():
            if name in seen:
                result[label].add(test)
    return {label: users for label, users in result.items() if users}


def left_with_shared_work(slow, root=Path(".")):
    """{file::function: the work it shares} for the tests a pull request still runs that share a fixture or a
    cache with a listed test: without that test, they do the work."""
    listed, left = {}, {}
    for test in slow:
        listed.setdefault(test.split("::")[0], set()).add(_function(test))
    for file, functions in sorted(listed.items()):
        if (Path(root) / file).is_file():
            for label, users in work_users(Path(root) / file, Path(root)).items():
                if users & functions:
                    for test in users - functions:
                        left.setdefault(f"{file}::{test}", set()).add(label)
    return left


def collect_ids(file, root=Path(".")):
    """The ids of a test file's tests, as pytest names them."""
    result = subprocess.run([sys.executable, "-m", "pytest", "--collect-only", "-q", "-p", "no:cacheprovider", file],
                            cwd=root, capture_output=True, text=True)
    if result.returncode:
        raise SystemExit(f"{file} cannot be collected:\n{result.stdout}{result.stderr}")
    return [line for line in result.stdout.splitlines() if line.startswith(f"{file}::")]


def record_shared_work(data, seconds=None, root=Path("."), collect=collect_ids, left_out=None):
    """Bring ``left_sharing_work`` of the slow list up to date: the tests that share work with a listed test and
    still run on pull requests, with their time there. Return the tests that joined the list instead.

    seconds holds the times of a fast-tier run, left_out the tests listed when it ran (now, by default). A new
    test is measured there unless the run changed its file, so that the listed tests ran and did the work. Then,
    or without a run, the rule is: when another test left behind, with a measured time, does the same work
    already, the new one costs its own time only and is recorded without a time, which a later run fills in;
    when none does, it would do the work alone, so it joins the list."""
    seconds, tests, before = seconds or {}, data["tests"], data.get("left_sharing_work", {})
    in_full = {name.split("::")[0] for name in seconds if name in (tests if left_out is None else left_out)}
    measured = {}
    for name, value in seconds.items():
        file = name.split("::")[0]
        if name not in tests and file not in in_full:
            key = f"{file}::{_function(name)}"
            measured[key] = max(measured.get(key, 0.0), value)
    left, joined = left_with_shared_work(tests, root), []
    timed = {name for name in left if name in measured or before.get(name) is not None}
    for name in sorted(set(left) - timed - set(before)):
        if all(any(work in left[other] for other in timed if other.split("::")[0] == name.split("::")[0])
               for work in left[name]):
            continue
        file, function = name.split("::")[0], name.split("::")[-1]
        joined += [test for test in collect(file, root) if _function(test) == function]
    tests.update(dict.fromkeys(joined, 0.0))
    data["tests"] = dict(sorted(tests.items()))
    data["sharing_a_fixture_with_those"] = sorted({*data["sharing_a_fixture_with_those"], *joined})
    # a test that joined may leave others behind with work it shares: they are recorded, not listed
    data["left_sharing_work"] = {
        name: round(measured[name], 1) if name in measured else before.get(name)
        for name in sorted(left_with_shared_work(data["tests"], root) if joined else left)}
    return joined


def _function(test):
    return test.split("::")[-1].split("[")[0]


def _in_group(test, group):
    """A group names test functions, or single cases of one as ``test_x[False]``."""
    return _function(test) in group or test.split("::", 1)[-1] in group


def split_units(file, tests, groups):
    """{listed test of the file: the unit it runs in}: its own, or its group's."""
    units = {}
    for test in tests:
        for number, group in enumerate(groups):
            if _in_group(test, group):
                units[test] = f"{file}::group {number}"
                break
        else:
            units[test] = test
    return units


def split_large_files(files, seconds, slow, review, root):
    """Seconds per unit, {file: ({listed test: unit}, groups, pieces of the rest)} for the split files, and the large files kept
    whole because their tests share work and nobody has said how to split them."""
    result, split, unreviewed = {f: s for f, s in seconds.items() if f in files}, {}, {}
    for file in sorted(files):
        total = seconds.get(file, 0.0)
        tests = {name: value for name, value in slow.items() if name.split("::")[0] == file}
        if total <= SPLIT_FROM or review.get(file, ()) is None:
            continue
        groups, reviewed, rest = review.get(file, ([], set(), 1))
        if len(tests) < 2 and rest == 1:
            continue
        reasons = [reason for reason in shared_work(root / file, root) if reason not in reviewed]
        if reasons:  # sharing nobody has looked at, also in a file reviewed before: keep it whole and say so
            unreviewed[file] = reasons
            continue
        units = split_units(file, tests, groups)
        # the listed times and the file's weight come from different runs: keep the file's weight. Each test of a group
        # may be listed with the work they share, so the groups give way first, down to their longest test
        weight, longest = dict.fromkeys(units.values(), 0.0), {}
        for test, value in tests.items():
            weight[units[test]] += value
            longest[units[test]] = max(longest.get(units[test], 0.0), value)
        over, give = sum(weight.values()) - total, sum(weight.values()) - sum(longest.values())
        if over > 0 and give > 0:
            weight = {unit: value - (value - longest[unit]) * min(1.0, over / give) for unit, value in weight.items()}
        scale = total / max(total, sum(weight.values()))
        weight = {unit: scale * value for unit, value in weight.items()}
        result.update(weight)
        for number in range(rest):
            result[_rest_unit(file, rest, number)] = max(total - sum(weight.values()), 1.0) / rest
        split[file] = units, groups, rest
    return result, split, unreviewed


def listed_below_the_limit(path=SLOW_TESTS):
    """{test: reason} for the tests somebody put on the slow list though they take less than its limit, such as
    several of one file that add up. Rebuilding the list keeps them."""
    path = Path(path)
    data = read_table(path) if path.is_file() else {}
    below = data.get("listed_below_the_limit", {})
    wrong = sorted(name for name, why in below.items() if not str(why).strip() or name not in data["tests"])
    if wrong:
        raise SystemExit(f"{path}: every test in listed_below_the_limit needs a reason and its time in tests: {wrong}")
    return below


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
    below = listed_below_the_limit(output)
    unknown = sorted(name for name in below if name not in mean and name not in fast)
    if unknown:
        raise SystemExit(f"{output}: listed_below_the_limit names tests that did not run: {unknown}")
    slow.update({name: round(max(mean.get(name, 0.0), fast.get(name, 0.0)), 1) for name in [*grouped, *below]})
    slow = dict(sorted(slow.items()))
    # what is left takes the time it had in the fast tier, where one was measured
    mean.update(fast)
    rest = dict.fromkeys(sorted({name.split("::")[0] for name in slow}), 0.0)
    for name, value in mean.items():
        file = name.split("::")[0]
        if file in rest and name not in slow:
            rest[file] += value
    table = {"source": source, "limit_seconds": limit, "tests": slow,
             "listed_below_the_limit": below,
             "slow_only_in_the_fast_tier": only_fast, "sharing_a_fixture_with_those": grouped,
             "other_tests_seconds": {name: round(value, 1) for name, value in rest.items()}}
    record_shared_work(table, fast, root, left_out={name for name in mean if name in slow and name not in fast})
    Path(output).write_text(json.dumps(table, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    return table


def add_fast_runs(run_dirs, slow_tests=SLOW_TESTS, durations=DURATIONS, root=Path("."),
                  margin=MARGIN, group_from=300.0, piece=None):
    """Add to the stored tables what runs of the fast tier show, without the full runs they were made from. With
    piece, the path of a file in added/, only that file is written.

    One run is on fast and slow runners (0.66 to 1.56 times the usual time so far), so a test joins the list
    at margin times its limit. A test at least ten times as slow as every other one left that asks for the same
    module or session fixture pays for their solve, which would move to the next one: from group_from seconds
    they all join; below that none does, since a part has about eight minutes of tests and such a solve does
    not set its length, while the group may be a hundred quick checks. A test file durations.json does not list gets its time."""
    data, table = read_table(slow_tests), read_table(durations)
    tests, seconds, left_out = data["tests"], {}, set(data["tests"])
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
    joined = record_shared_work(data, seconds, root, left_out=left_out)
    added = sorted(file for file in total if file not in table["seconds"])
    table["seconds"].update({file: round(total[file], 1) for file in added})
    table["seconds"] = dict(sorted(table["seconds"].items()))
    if piece:
        listed = {name.split("::")[0] for name in tests}
        given = {*added, *files_of_pieces(Path(durations).parent)}
        for file in sorted(given & total.keys() - listed):  # what files_without_a_list asks of them
            if table["seconds"][file] > data["limit_seconds"]:
                table.setdefault("longest_test", {})[file] = round(
                    max(value for name, value in seconds.items() if name.split("::")[0] == file), 1)
        add_to_piece(piece, "slow_tests", read_table(slow_tests), data)
        add_to_piece(piece, "durations", read_table(durations), table)
    else:
        write_table(slow_tests, data)
        write_table(durations, table)
    return {"slow tests added": slow, "tests sharing their solve added": sorted(grouped),
            "tests added that would do a listed test's shared work alone": joined,
            "test files added to the durations": added}


def set_fast_times(run_dirs, slow_tests=SLOW_TESTS, durations=DURATIONS, root=Path("."), piece=None):
    """Give every test file the mean time of its unlisted tests over runs of the fast tier; return {file: (old, new)}.

    The tables keep the longest or the first time measured, which put parts of one run at up to 1.7 times their mean.
    The same test takes 0.76 to 1.24 times its mean on the runners' processors, so give five runs or more. A file of a
    run that this checkout does not have is left out, and the whole time of a file with listed tests stays."""
    data, table = read_table(slow_tests), read_table(durations)
    rest, times, changed = data["other_tests_seconds"], {}, {}
    for run_dir in run_dirs:
        run = {}
        for xml_path in sorted(Path(run_dir).rglob("*.xml")):
            for case in ET.parse(xml_path).getroot().iter("testcase"):
                file = _case_file(case.get("classname", ""), root)
                if file is None:
                    continue
                classes = case.get("classname").split(".")[len(Path(file).parts):]
                listed = "::".join([file, *classes, case.get("name")]) in data["tests"]
                run[file] = run.get(file, 0.0) + (0.0 if listed else float(case.get("time", 0) or 0))
        for file, value in run.items():
            times.setdefault(file, []).append(value)
    for file, values in sorted(times.items()):
        kept = rest if file in rest else table["seconds"]
        value = round(statistics.fmean(values), 1)
        if kept.get(file) != value:
            changed[file] = kept.get(file), value
            kept[file] = value
    table["seconds"] = dict(sorted(table["seconds"].items()))
    if piece:
        add_to_piece(piece, "slow_tests", read_table(slow_tests), data)
        add_to_piece(piece, "durations", read_table(durations), table)
    else:
        write_table(slow_tests, data)
        write_table(durations, table)
    return changed


def part_speeds(parts, rounds=20):
    """How slow each part's machine was, as a factor with mean 1, from {part: {test: seconds}}.

    The same test ran in several parts: the sources and the installed packages of a run, and other runs. A test's time is
    the median over them after division by their factors, and a part's factor the median over its tests. A part with
    fewer than ten such tests of a second or more keeps 1."""
    count = {}
    for tests in parts.values():
        for name in tests:
            count[name] = count.get(name, 0) + 1
    shared = {part: {name: value for name, value in tests.items() if count[name] > 1 and value >= 1.0}
              for part, tests in parts.items()}
    shared = {part: tests for part, tests in shared.items() if len(tests) >= 10}
    speed = dict.fromkeys(shared, 1.0)
    for _ in range(rounds):
        found = {}
        for part, tests in shared.items():
            for name, value in tests.items():
                found.setdefault(name, []).append(value / speed[part])
        typical = {name: statistics.median(values) for name, values in found.items()}
        speed = {part: statistics.median(value / typical[name] for name, value in tests.items())
                 for part, tests in shared.items()}
        mean = statistics.fmean(speed.values()) if speed else 1.0
        speed = {part: value / mean for part, value in speed.items()}
    return {part: speed.get(part, 1.0) for part in parts}


def typical_times(runs):
    """{test: the times to average} from {test: {number of the run: times}}, a higher number for a newer run.

    A test changed when an older run differs from its newest one by more than MARGIN: only the runs since then count.
    A test that the newest run of its file does not have is gone."""
    newest, times = {}, {}
    for name, by_run in runs.items():
        file = name.split("::")[0]
        newest[file] = max(newest.get(file, -1), *by_run)
    for name, by_run in runs.items():
        last = max(by_run)
        if last < newest[name.split("::")[0]]:
            continue
        now = statistics.fmean(by_run[last])
        times[name] = []
        for number in sorted(by_run, reverse=True):
            value = statistics.fmean(by_run[number])
            if not now / MARGIN <= value <= now * MARGIN and max(now, value) >= 10:
                break
            times[name] += by_run[number]
    return times


def set_main_times(run_dirs, slow_tests=SLOW_TESTS, durations=DURATIONS, root=Path("."), piece=None, groups=None):
    """Correct what full runs of main measure: the times of the listed tests and of the whole files.
    Return {name: (old, new)}.

    A run has every test twice, in a source part and in an installed one, each on its own runner, and the runners differ
    by up to 1.7 times; part_speeds takes that out, and typical_times averages the runs, given oldest first. A value measured twice or more stays when it is within CLOSE of
    the new one, and one measured once when it is within MARGIN. The times of the unlisted tests of a file with listed
    ones stay too: there the listed ones pay for the work they share."""
    data, table = read_table(slow_tests), read_table(durations)
    parts, run_of = {}, {}
    for number, run_dir in enumerate(run_dirs):
        for xml_path in sorted(Path(run_dir).rglob("*.xml")):
            tests = parts.setdefault(xml_path, {})
            run_of[xml_path] = number
            for case in ET.parse(xml_path).getroot().iter("testcase"):
                file = _case_file(case.get("classname", ""), root)
                if file is not None:
                    classes = case.get("classname").split(".")[len(Path(file).parts):]
                    name = "::".join([file, *classes, case.get("name")])
                    tests[name] = tests.get(name, 0.0) + float(case.get("time", 0) or 0)
    speed, runs = part_speeds(parts), {}
    # an installed part does not run a same_process group in one process: there every file solves for itself
    together = {file for group in (load_same_process() if groups is None else groups) for file in group}
    for part, tests in parts.items():
        for name, value in tests.items():
            if Path(part).name.startswith("installed-") and name.split("::")[0] in together:
                continue
            runs.setdefault(name, {}).setdefault(run_of[part], []).append(value / speed[part])
    times = typical_times(runs)
    ran = data["tests"].keys() & times.keys()
    if 2 * len(ran) < len(data["tests"]):
        raise SystemExit(f"{len(ran)} of {len(data['tests'])} listed tests ran: these are no full runs of main")
    mean, whole, often, changed = {name: statistics.fmean(values) for name, values in times.items()}, {}, {}, {}
    for name, value in mean.items():
        file = name.split("::")[0]
        whole[file] = whole.get(file, 0.0) + value
        often[name] = len(times[name])
        often[file] = min(often.get(file, often[name]), often[name])
    for kept, new in ((data["tests"], {name: mean[name] for name in ran}), (table["seconds"], whole)):
        for name, value in sorted(new.items()):
            old, value = kept.get(name), round(value, 1)
            # below ten seconds a difference moves no part, and a listed test keeps a time that says why it is listed
            margin = CLOSE if often[name] > 1 else MARGIN
            if old is None or max(old, value) >= 10 and not old / margin <= value <= old * margin:
                if kept is data["tests"] and value < data["limit_seconds"] and name not in data["listed_below_the_limit"]:
                    continue
                changed[name] = old, value
                kept[name] = value
    table["seconds"] = dict(sorted(table["seconds"].items()))
    if piece:
        add_to_piece(piece, "slow_tests", read_table(slow_tests), data)
        add_to_piece(piece, "durations", read_table(durations), table)
    else:
        write_table(slow_tests, data)
        write_table(durations, table)
    return changed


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
    if args.output is None:
        fold_pieces()  # what they say of the memory, the splitting and the CAD worker stays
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
