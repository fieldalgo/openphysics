# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Print a hash of how build.py has cargo compile SolidCraft, the key of the cached build::

    python3 solidcraft_key.py tools/studio_cad/build.py <SolidCraft checkout>

build.py changes more often than its cargo command: with the hash of the file as the key, a new option for the
worker's own rustc call compiled SolidCraft for nine minutes again. So build() runs here with every
command replaced by a canned answer, up to the call of ``cargo build``, whose arguments, added environment, pinned
revision and lockfile are hashed. Nothing is compiled and the checkout need not exist yet.
"""
import hashlib
import json
import os
import runpy
import subprocess
import sys
from pathlib import Path
from unittest import mock


class Reached(Exception):
    """build() has called cargo build."""


def solidcraft_key(build_py, source):
    names = runpy.run_path(str(build_py))
    revision, lock = names["REVISION"], names["LOCK"]
    source, seen = Path(source), {}

    def answer(command, **options):
        command = [str(part) for part in command]
        text = " ".join(command)
        if command[0] == "cargo" and "build" in command:
            added = {name: value for name, value in (options.get("env") or {}).items() if os.environ.get(name) != value}
            seen.update(command=command, env=added, revision=revision, lock=lock)
            raise Reached
        answers = {"git rev-parse HEAD": revision, "git hash-object Cargo.lock": lock, "git status --porcelain": ""}
        if text in answers:
            return answers[text]
        if command[0] == "cargo" and "metadata" in command:
            return json.dumps({"target_directory": str(source / "target")})
        if command[0] == "rustc" and command[-2:] == ["--print", "sysroot"]:
            return "/sysroot"
        raise SystemExit(f"{build_py} runs a command this script does not know: {text}")

    with mock.patch.object(subprocess, "check_output", answer), mock.patch.object(subprocess, "run", answer):
        try:
            names["build"](source, source / "worker")
        except Reached:
            return hashlib.sha256(json.dumps(seen, sort_keys=True).encode()).hexdigest()
    raise SystemExit(f"{build_py} did not call cargo build")


if __name__ == "__main__":
    print(solidcraft_key(*sys.argv[1:]))
