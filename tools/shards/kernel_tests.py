# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Choose the test files a pull request runs once more with a forced BLAS kernel (blas-kernels in validate.yml).

A runner's CPU decides which OpenBLAS kernel runs, about one job in four gets Haswell, and a test can pass with one
kernel and fail with the other. Given the changed files, one repository path per line, this prints test files that
together take at most ``--seconds`` in the fast tier, by the shard tables::

    python tools/shards/kernel_tests.py changed.txt --seconds 240

First the changed test files. Then the files that test a changed module of a package: those named after it
(``_stokes_common.py``: ``test_stokes_*.py``), then those that import it. Within each of the three the quickest come
first, so that as many as possible fit. A file that does not fit is left out; the other parts run it anyway.
"""
import argparse
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import openphysics_shard as shard  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
NAME_ENDINGS = ("_common", "_adapter", "_iterative")


def modules(changed):
    """{(package, module name)} of the changed package sources."""
    found = set()
    for name in changed:
        match = re.fullmatch(r"packages/[^/]+/src/(\w+)/(?:\w+/)*(\w+)\.py", name)
        if match and match[2] != "__init__":
            found.add((match[1], match[2]))
    return found


def stem(module):
    """The part of a module's name that its tests carry."""
    name = module.strip("_")
    for ending in NAME_ENDINGS:
        name = name.removesuffix(ending)
    return name


def fast_seconds():
    """{test file: seconds of its tests in the fast tier}, without those that need the CAD worker."""
    (_, rest), seconds = shard.load_slow_tests(), shard.load_durations()
    typical = shard.weights(shard.suite_files(ROOT, ["tests"]), seconds)
    cad = shard.load_cad_files()
    return {file: rest.get(file, value) for file, value in typical.items() if file not in cad}


def choose(changed, seconds, limit):
    """The files to run, at most ``limit`` seconds of them; ``seconds`` maps every test file to its time."""
    changed_modules = modules(changed)
    named = {file for file in seconds for _, module in changed_modules
             if re.match(rf"test_{re.escape(stem(module))}(_|\.|\d)", Path(file).name)}
    imports = [re.compile(rf"\b{package}(?:\.\w+)*\.{module}\b|\bfrom {package}(?:\.\w+)* import [^\n]*\b{module}\b")
               for package, module in changed_modules]
    using = {file for file in seconds if imports and any(
        pattern.search((ROOT / file).read_text(encoding="utf-8")) for pattern in imports)}
    chosen, total = [], 0.0
    for group in (set(changed) & set(seconds), named, using):
        for file in sorted(group - set(chosen), key=lambda name: (seconds[name], name)):
            if total + seconds[file] <= limit:
                chosen.append(file)
                total += seconds[file]
    return chosen


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("changed", type=Path)
    parser.add_argument("--seconds", type=float, default=240.0)
    args = parser.parse_args()
    changed = shard.read_changed_files(args.changed)
    print("\n".join(choose(changed, fast_seconds(), args.seconds)))


if __name__ == "__main__":
    main()
