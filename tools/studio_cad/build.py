# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Build the optional Studio worker from a clean pinned SolidCraft checkout."""
import argparse
import json
import os
from pathlib import Path
import subprocess

REVISION = "021f71592a29056834e713a49926b41980b15825"
LOCK = "f4c8c0097cd3259b9eeea2c97212135e6fa9da72"


def build(source, output):
    def git(*args):
        return subprocess.check_output(["git", *args], cwd=source, text=True).strip()

    if (git("rev-parse", "HEAD") != REVISION or git("hash-object", "Cargo.lock") != LOCK
            or git("status", "--porcelain")):
        raise SystemExit("A clean SolidCraft v0.55.0 checkout with its original lockfile is required")
    pin = "+1.99.1"
    log = subprocess.check_output(
        ["cargo", pin, "build", "--locked", "-p", "solidcraft-sketch", "-p", "solidcraft-kernel",
         "--message-format=json-render-diagnostics"], cwd=source, text=True)
    libs = {row["target"]["name"]: Path(file) for row in map(json.loads, log.splitlines())
            if row["reason"] == "compiler-artifact" for file in row["filenames"] if file.endswith(".rlib")}
    # The worker's own code optimized (opt-level 2), with debug assertions and overflow checks kept
    # on, as plain rustc has them at opt-level 0: only its speed changes, not what it checks.
    args = ["rustc", pin, "--edition=2024", "-C", "opt-level=2", "-C", "debug-assertions=on",
            "-C", "overflow-checks=on", Path(__file__).with_name("replay.rs").resolve(),
            "-L", f"dependency={libs['serde_json'].parent}"]
    for name in ("solidcraft_sketch", "solidcraft_kernel", "serde", "serde_json", "robust", "sha2", "spade"):
        args += ["--extern", f"{name}={libs[name]}"]
    output.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run([*args, "-o", output], cwd=source, check=True,
                   env={**os.environ, "SOLIDCRAFT_REVISION": REVISION})
    # The executable's third-party notices beside it (also inside it: --notices).
    notices = Path(__file__).with_name("THIRD_PARTY_NOTICES")
    output.with_name(output.name + ".notices.txt").write_bytes(notices.read_bytes())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    build(args.source.resolve(), args.output.resolve())
