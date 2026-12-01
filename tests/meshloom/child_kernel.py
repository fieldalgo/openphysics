# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Child processes that mesh must use the meshloom of the test run.

Tests that mesh in a child Python (a time limit, fresh-process determinism) used to start it
with ``sys.executable`` alone. The root ``conftest.py`` puts this checkout's ``packages/*/src``
first on the *parent's* ``sys.path``; a child does not inherit that, so it imported the first
meshloom on its own path: an older wheel, an editable install of another checkout. Its failures
then looked like mesher defects, and ``kernel_version()`` (the crate version) gave no hint
(2026-12-01). Here:

- ``env()``: the child's environment, with the parent's meshloom first on ``PYTHONPATH``;
- ``report()``: called first in the child, prints the child's meshloom (package folder,
  compiled kernel file and its SHA-256) on one line;
- ``check(stdout)``: in the parent, fails the test, naming both, unless that line matches the
  parent's meshloom, and returns the child's output without it.
"""

import hashlib
import json
import os
from functools import lru_cache
from pathlib import Path

import meshloom

TAG = "MESHLOOM-CHILD-KERNEL "


def _norm(p):
    return os.path.normcase(str(Path(p).resolve()))


def _sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def identity():
    """This process's meshloom: package folder, compiled kernel file, kernel SHA-256."""
    from meshloom import _kernel
    kernel = _norm(_kernel.__file__)
    return {"package": _norm(Path(meshloom.__file__).parent), "kernel": kernel, "sha256": _sha256(kernel)}


@lru_cache(maxsize=1)
def _parent():
    return identity()


def env():
    """os.environ with the folder holding this process's meshloom first on PYTHONPATH."""
    root = str(Path(meshloom.__file__).resolve().parent.parent)
    e = dict(os.environ)
    e["PYTHONPATH"] = os.pathsep.join([root] + [p for p in [e.get("PYTHONPATH", "")] if p])
    return e


def report():
    """In the child, before anything else: one line naming its meshloom."""
    print(TAG + json.dumps(identity()), flush=True)


def compare(parent, child):
    """'' when both name the same meshloom, else a message naming both."""
    if child is None:
        return "the child printed no meshloom identity line"
    diff = [k for k in ("package", "kernel", "sha256") if parent.get(k) != child.get(k)]
    if not diff:
        return ""
    return ("the child process imported a different meshloom than the test run (" + ", ".join(diff)
            + f" differ): parent {parent}, child {child}. A failure here is not a mesher defect.")


def first(line):
    """The identity on a child's first line, or None."""
    return json.loads(line[len(TAG):]) if line.startswith(TAG) else None


def check(stdout, returncode=0, stderr=""):
    """Fail unless the child's first line names the parent's meshloom (that first: a child on
    another meshloom explains any failure after it), then unless it exited with 0; returns the
    rest of its stdout."""
    lines = stdout.splitlines()
    msg = compare(_parent(), first(lines[0]) if lines else None)
    if msg:
        raise AssertionError(msg + ("\n" + stderr[-2000:] if stderr else ""))
    if returncode != 0:
        raise AssertionError(f"the child exited with {returncode}: {stderr[-2000:]}")
    return "\n".join(lines[1:])
