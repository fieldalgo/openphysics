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

With --times and five or more recent runs, of any branch, it only gives every file the mean time of its fast tests over
them, which keeps the parts even as the suite changes. List the slow tests first.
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
    """Whether the artifacts hold every part of each kind: source-tests-<k>-of-<n> and source-tests-cad-<k>-of-<n>."""
    kinds = {}
    for name in names:
        kind, part, parts = re.fullmatch(r"source-tests-(cad-)?(\d+)-of-(\d+)", name).groups()
        kinds.setdefault(kind, []).append((int(part), int(parts)))
    return bool(kinds) and all(sorted(found) == [(k, len(found)) for k in range(1, len(found) + 1)]
                               for found in kinds.values())


def download(repository, run, folder):
    """Unpack the JUnit files of the run's source parts into folder; return how many parts there were."""
    parts, page = [], 1
    while True:
        found = json.loads(gh(f"repos/{repository}/actions/runs/{run}/artifacts?per_page=100&page={page}"))["artifacts"]
        parts += [item for item in found if item["name"].startswith("source-tests-")]
        if len(found) < 100:
            break
        page += 1
    if not complete([item["name"] for item in parts]):
        raise SystemExit(f"run {run}: {len(parts)} source parts found; wait until every part has finished")
    for item in parts:
        data = zipfile.ZipFile(io.BytesIO(gh(f"repos/{repository}/actions/artifacts/{item['id']}/zip")))
        for name in data.namelist():
            base = name.rsplit("/", 1)[-1]
            if base.startswith("source-tests-") and base.endswith(".xml"):
                (folder / base).write_bytes(data.read(name))
    return len(parts)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("runs", nargs="*", metavar="RUN_ID")
    parser.add_argument("--repository", default="fieldalgo/openphysics")
    parser.add_argument("--times", action="store_true",
                        help="only set each file's time to its mean over these runs (five or more)")
    args = parser.parse_args(argv)
    if args.times and len(set(args.runs)) < 5:
        parser.error("--times needs five runs or more: the runners' processors differ by up to 1.6 times")
    if not args.runs:
        data = json.loads(shard.SLOW_TESTS.read_text(encoding="utf-8"))
        before = set(data.get("left_sharing_work", {}))
        joined = shard.record_shared_work(data)
        shard.SLOW_TESTS.write_text(json.dumps(data, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
        print("\n".join(["listed, they would do a listed test's shared work alone:", *(f"  {name}" for name in joined)]
                        if joined else ["no test joined the list"]))
        print("\n".join(["still run on pull requests, recorded:",
                         *(f"  {name}" for name in sorted(set(data["left_sharing_work"]) - before))]))
        return
    with tempfile.TemporaryDirectory(prefix="openphysics-shard-runs-") as directory:
        folders = []
        for run in args.runs:
            folder = Path(directory) / run
            folder.mkdir()
            print(f"run {run}: {download(args.repository, run, folder)} source parts")
            folders.append(folder)
        source = "runs " + ", ".join(args.runs)
        changed = shard.set_fast_times(folders, source) if args.times else {}
        report = {} if args.times else shard.add_fast_runs(folders, source)
    for title, names in report.items():
        print(f"{title}: {len(names)}")
        for file, count in sorted(collections.Counter(name.split("::")[0] for name in names).items()):
            print(f"  {file}" + (f" ({count} tests)" if "::" in names[0] else ""))
    if args.times:
        print(f"file times set: {len(changed)}; the largest changes:")
        for file, (old, new) in sorted(changed.items(), key=lambda item: -abs(item[1][1] - (item[1][0] or 0)))[:20]:
            print(f"  {file}: {old} -> {new}")


if __name__ == "__main__":
    main()
