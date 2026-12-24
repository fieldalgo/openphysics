# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Build the optional Studio worker from a clean pinned SolidCraft checkout."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess

REVISION = "021f71592a29056834e713a49926b41980b15825"
LOCK = "f4c8c0097cd3259b9eeea2c97212135e6fa9da72"


def build(source, output, test=False):
    """Build the worker from ``source`` into ``output``; with ``test``, its unit tests (``#[cfg(test)]``) as a
    test executable instead, run like any Rust test binary."""
    def git(*args):
        return subprocess.check_output(["git", *args], cwd=source, text=True).strip()

    if (git("rev-parse", "HEAD") != REVISION or git("hash-object", "Cargo.lock") != LOCK
            or git("status", "--porcelain")):
        raise SystemExit("A clean SolidCraft v0.55.0 checkout with its original lockfile is required")
    pin = "+1.99.1"
    # No path of the building machine in the executable: panic locations and debug file names name
    # the sources by these prefixes instead (rustc applies the last match).
    target = Path(json.loads(subprocess.check_output(
        ["cargo", pin, "metadata", "--format-version", "1", "--no-deps", "--locked"], cwd=source, text=True)
    )["target_directory"])
    cargo_home = Path(os.environ.get("CARGO_HOME") or Path.home() / ".cargo")
    # the toolchain too: with rust-src installed, rustc names the standard library's sources by their path
    # under the toolchain's sysroot rather than /rustc/<commit>
    sysroot = Path(subprocess.check_output(["rustc", pin, "--print", "sysroot"], cwd=source, text=True).strip())
    remap = [f"--remap-path-prefix={path}=/{name}" for path, name in (
        (cargo_home.resolve(), "cargo"), (sysroot.resolve(), "rust"), (source, "solidcraft"),
        (target.resolve(), "target"))]
    # The worker's own folder is named on its rustc call alone: the kernel's crates see none of its files, and
    # cargo compiles them again when their flags change, so a build from another folder would do that each time.
    own = f"--remap-path-prefix={Path(__file__).resolve().parent}=/openphysics/tools/studio_cad"
    env = {**os.environ, "CARGO_ENCODED_RUSTFLAGS": "\x1f".join(remap)}
    log = subprocess.check_output(
        ["cargo", pin, "build", "--locked", "-p", "solidcraft-sketch", "-p", "solidcraft-kernel",
         "--message-format=json-render-diagnostics"], cwd=source, text=True, env=env)
    libs = {row["target"]["name"]: Path(file) for row in map(json.loads, log.splitlines())
            if row["reason"] == "compiler-artifact" for file in row["filenames"] if file.endswith(".rlib")}
    # The worker's own code optimized (opt-level 2), with debug assertions and overflow checks kept
    # on, as plain rustc has them at opt-level 0: only its speed changes, not what it checks.
    args = ["rustc", pin, "--edition=2024", "-C", "opt-level=2", "-C", "debug-assertions=on",
            "-C", "overflow-checks=on", *(["--test"] if test else []), Path(__file__).with_name("replay.rs").resolve(),
            "-L", f"dependency={libs['serde_json'].parent}"]
    for name in ("solidcraft_sketch", "solidcraft_kernel", "solidcore_step", "solidcore_ops", "solidcore", "serde", "serde_json", "robust", "sha2", "spade"):
        args += ["--extern", f"{name}={libs[name]}"]
    args += [*remap, own]
    output.parent.mkdir(parents=True, exist_ok=True)
    # The worker's own sources and how they are compiled, hashed: the defeature's result cache keys
    # what it keeps by this (document.rs, read_keyed), so a worker built otherwise reads none of it.
    here = Path(__file__).resolve().parent
    sources = hashlib.sha256()
    for path in sorted(here.glob("*.rs")) + [Path(__file__).resolve()]:
        sources.update(path.name.encode() + b"\0" + path.read_bytes() + b"\0")
    sources.update(" ".join(str(a) for a in args if "/" not in str(a)).encode())
    subprocess.run([*args, "-o", output], cwd=source, check=True,
                   env={**os.environ, "SOLIDCRAFT_REVISION": REVISION, "OPENPHYSICS_CAD_WORKER_SOURCES": sources.hexdigest()})
    # The executable's third-party notices beside it (also inside it: --notices).
    if test:
        return
    notices = Path(__file__).with_name("THIRD_PARTY_NOTICES")
    output.with_name(output.name + ".notices.txt").write_bytes(notices.read_bytes())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--test", action="store_true", help="build the worker's unit tests instead of the worker")
    args = parser.parse_args()
    build(args.source.resolve(), args.output.resolve(), args.test)
