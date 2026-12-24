# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Bring the shard tables up to date from pull request runs of validate.yml, after they finish::

    python tools/shards/refresh_from_runs.py 51256857334

It downloads the source parts' JUnit files of each run (through ``gh api``, which needs a login that
may read the repository's Actions) and passes them to openphysics_shard.add_fast_runs: tests that took
30 s or more in the fast tier join slow_tests.json, and test files durations.json does not list get
their measured time. It also records the tests that share a fixture or a cache with a listed test and still
run on pull requests (``left_sharing_work``), with their times. Without a run id it does only that, for a test just
written: one that would do a listed test's shared work alone joins the list. Run it from the repository root of a checkout that has the runs' test files, read
the diff and commit it. Nothing is lost by doing it late: a test that is not listed runs.

A change that adds tests gives ``--piece <topic>``, with or without a run: the entries then go to
``tools/shards/added/<topic>.json`` and the tables, which every such change would edit in the same places, stay as they
are. Without it this script also moves all pieces into the tables; that belongs in a commit of its own on main's newest state.

With --times and five or more recent runs, of any branch, it only gives every file the mean time of its fast tests over
them, which keeps the parts even as the suite changes. List the slow tests first.

With --main and full runs of main it only corrects the times of the listed tests and of whole files. It reads the installed
parts too, so that most tests were timed on two runners, takes out how fast each runner was, and averages the runs given; of a
test that changed only the runs since then count. Without --main or --times the runs have to be of pull requests: on main the listed tests
do the work that the others of their file share.
"""
import argparse
import collections
import io
import json
import re
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import openphysics_shard as shard  # noqa: E402


def gh(path):
    return subprocess.run(["gh", "api", path], check=True, capture_output=True).stdout


def complete(names):
    """Whether the artifacts hold every part of each kind: source-tests-<k>-of-<n>, source-tests-cad-<k>-of-<n> and
    installed-test-results-<k>-of-<n>."""
    kinds = {}
    for name in names:
        kind, part, parts = re.fullmatch(r"(source-tests|source-tests-cad|installed-test-results)-(\d+)-of-(\d+)", name).groups()
        kinds.setdefault(kind, []).append((int(part), int(parts)))
    return bool(kinds) and all(sorted(found) == [(k, len(found)) for k in range(1, len(found) + 1)]
                               for found in kinds.values())


def download(repository, run, folder, installed=False):
    """Unpack the JUnit files of the run's source parts, and of its installed parts, into folder; return how many parts
    there were."""
    kinds = ("source-tests-", "installed-test-results-") if installed else ("source-tests-",)
    parts, page = [], 1
    while True:
        found = json.loads(gh(f"repos/{repository}/actions/runs/{run}/artifacts?per_page=100&page={page}"))["artifacts"]
        parts += [item for item in found if item["name"].startswith(kinds)]
        if len(found) < 100:
            break
        page += 1
    if not complete([item["name"] for item in parts]):
        raise SystemExit(f"run {run}: {len(parts)} parts found; wait until every part has finished")
    for item in parts:
        data = zipfile.ZipFile(io.BytesIO(gh(f"repos/{repository}/actions/artifacts/{item['id']}/zip")))
        for name in data.namelist():
            base = name.rsplit("/", 1)[-1]
            if base.startswith(("source-tests-", "installed-tests-")) and base.endswith(".xml"):
                (folder / base).write_bytes(data.read(name))
    return len(parts)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("runs", nargs="*", metavar="RUN_ID")
    parser.add_argument("--repository", default="fieldalgo/openphysics")
    parser.add_argument("--times", action="store_true",
                        help="only set each file's time to its mean over these runs (five or more)")
    parser.add_argument("--main", action="store_true",
                        help="only correct the times of the listed tests and of whole files, from full runs of main")
    parser.add_argument("--piece", metavar="TOPIC", help="write tools/shards/added/TOPIC.json and leave the tables alone")
    args = parser.parse_args(argv)
    if args.main and (args.times or not args.runs):
        parser.error("--main needs a run and goes without --times")
    if args.piece is not None and not re.fullmatch(r"[a-z0-9][a-z0-9-]*", args.piece):
        parser.error("--piece takes lower-case letters, digits and hyphens, such as the name of the branch")
    piece = shard.SLOW_TESTS.parent / "added" / f"{args.piece}.json" if args.piece else None
    if piece is None:
        folded = shard.fold_pieces()
        print(f"pieces moved into the tables: {', '.join(folded) or 'none'}")
    if args.times and len(set(args.runs)) < 5:
        parser.error("--times needs five runs or more: the runners' processors differ by up to 1.6 times")
    if not args.runs:
        data = shard.read_table(shard.SLOW_TESTS)
        before = set(data.get("left_sharing_work", {}))
        joined = shard.record_shared_work(data)
        if piece:
            shard.add_to_piece(piece, "slow_tests", shard.read_table(shard.SLOW_TESTS), data)
        else:
            shard.write_table(shard.SLOW_TESTS, data)
        print("\n".join(["listed, they would do a listed test's shared work alone:", *(f"  {name}" for name in joined)]
                        if joined else ["no test joined the list"]))
        print("\n".join(["still run on pull requests, recorded:",
                         *(f"  {name}" for name in sorted(set(data["left_sharing_work"]) - before))]))
        return
    with tempfile.TemporaryDirectory(prefix="openphysics-shard-runs-") as directory:
        folders = []
        for run in sorted(set(args.runs), key=int):  # oldest first
            folder = Path(directory) / run
            folder.mkdir()
            print(f"run {run}: {download(args.repository, run, folder, args.main)} parts")
            folders.append(folder)
        times = shard.set_main_times if args.main else shard.set_fast_times if args.times else None
        changed = times(folders, piece=piece) if times else {}
        report = {} if times else shard.add_fast_runs(folders, piece=piece)
    for title, names in report.items():
        print(f"{title}: {len(names)}")
        for file, count in sorted(collections.Counter(name.split("::")[0] for name in names).items()):
            print(f"  {file}" + (f" ({count} tests)" if "::" in names[0] else ""))
    if times:
        print(f"times set: {len(changed)}; the largest changes:")
        for file, (old, new) in sorted(changed.items(), key=lambda item: -abs(item[1][1] - (item[1][0] or 0)))[:20]:
            print(f"  {file}: {old} -> {new}")


if __name__ == "__main__":
    main()
