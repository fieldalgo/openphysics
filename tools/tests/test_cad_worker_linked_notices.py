# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Acceptance case PK1 of the CAD stage 6c corpus (tests/simcase/cad_sweep_cases.json): the worker built by
tools/studio_cad/build.py names every crate it links in its notices.

The check reads the source checkout (build.py's toolchain pin), the pinned SolidCraft checkout the worker was
built from (OPENPHYSICS_SOLIDCRAFT_SOURCE) and the toolchain's rust-src component, so it lives with the other
checks of the source tree here and not in tests/, which tools/run_installed_tests.py runs against the
installed wheels. Without the worker or the checkout it is skipped, and a skip is not a pass: CI's PK1 step
runs it with both and fails on a skip.
"""
import json
import os
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
CORPUS = json.loads((ROOT / "tests/simcase/cad_sweep_cases.json").read_text(encoding="utf-8"))
CASES = {c["id"]: c for c in CORPUS["cases"]}
WIRED = sorted(cid for cid, c in CASES.items()
               if c["status"] == "wired" and c.get("runner", "").startswith(f"pytest:tools/tests/{Path(__file__).name}::"))

RULE = "-" * 78


def notice_entries(text):
    """{(name, version or None): license expression} of the notices' sections, each a rule line, its
    heading (``name version (crate)``, ``... (crates: name version, ...)`` or ``name[-version] (Rust
    standard library)``) and its ``License:`` line."""
    import re
    out, lines = {}, text.splitlines()
    for k in range(len(lines) - 2):
        if lines[k] != RULE or not lines[k + 2].startswith("License: "):
            continue
        head, lic = lines[k + 1], lines[k + 2][len("License: "):]
        if m := re.fullmatch(r"(\S+) (\S+) \(crate\)", head):
            out[(m[1], m[2])] = lic
        elif m := re.fullmatch(r".* \(crates: (.*)\)", head):
            for item in m[1].split(", "):
                name, version = item.split(" ")
                out[(name, version)] = lic
        elif m := re.fullmatch(r"(.+?)(?:-(\d\S*))? \(Rust standard library\)", head):
            out[(m[1], m[2])] = lic
        else:
            raise AssertionError(f"a notice heading of no known form: {head!r}")
    return out


def linked_crates(source, toolchain, host):
    """The crates the worker links for the host: the normal dependencies of the crates build.py builds, as
    cargo resolves them from the lock file (proc-macros and what only they use run at build time and are
    not linked)."""
    import re
    roots = ("solidcraft-sketch", "solidcraft-kernel")
    args = ["cargo", toolchain, "tree", "--locked", "--offline", "-e", "normal", "--target", host,
            "--prefix", "depth", "--no-dedupe", "--format", "{p}|{l}"]
    for r in roots:
        args += ["-p", r]
    text = subprocess.run(args, cwd=source, capture_output=True, text=True, check=True).stdout
    out, skip_below = {}, None
    for line in text.splitlines():
        if not line.strip():
            continue
        depth, rest = re.fullmatch(r"(\d+)(.*)", line).groups()
        depth = int(depth)
        if skip_below is not None and depth > skip_below:
            continue
        skip_below = None
        spec, lic = rest.split("|")
        name, version = re.match(r"(\S+) v(\S+)", spec).groups()
        if "(proc-macro)" in spec:
            skip_below = depth
            continue
        out[(name, version)] = lic
    return out


def std_crates(toolchain, tmp):
    """The standard-library crates rustc links into a binary for the host, with their versions from the
    toolchain's own library lock file (the rust-src component)."""
    import tomllib
    main = tmp / "m.rs"
    main.write_text("fn main() {}\n")
    line = subprocess.run(["rustc", toolchain, "--edition=2024", "--print", "link-args", str(main), "-o",
                           str(tmp / "m")], capture_output=True, text=True, check=True).stdout
    import re
    names = sorted({m.replace("_", "-") for m in re.findall(r"lib([a-z0-9_]+)-[0-9a-f]+\.rlib", line)})
    sysroot = subprocess.run(["rustc", toolchain, "--print", "sysroot"], capture_output=True, text=True,
                             check=True).stdout.strip()
    lock_path = Path(sysroot) / "lib/rustlib/src/rust/library/Cargo.lock"
    if not lock_path.is_file():
        pytest.skip("The toolchain's rust-src component is needed for the standard library's versions")
    packages = tomllib.loads(lock_path.read_text())["package"]
    by_name = {}
    for pkg in packages:
        by_name.setdefault(pkg["name"], []).append(pkg)
    out = []
    for name in names:
        found = by_name.get(name) or by_name.get(name.replace("-", "_"))
        assert found, name
        (pkg,) = found if len(found) == 1 else [p for p in found if "source" in p][:1] or found[:1]
        out.append((pkg["name"], pkg["version"] if "source" in pkg else None))
    return out


def notices(step, tmp):
    import re
    expect = step["expect"]
    worker = os.environ.get("OPENPHYSICS_CAD_WORKER") or shutil.which("openphysics-cad-worker")
    source = os.environ.get("OPENPHYSICS_SOLIDCRAFT_SOURCE")
    if not source:
        pytest.skip("OPENPHYSICS_SOLIDCRAFT_SOURCE (the pinned SolidCraft checkout) is needed for its graph")
    printed = subprocess.run([worker, "--notices"], capture_output=True, check=True).stdout
    beside = Path(worker + ".notices.txt").read_bytes()
    assert expect["file_matches_flag"] and printed == beside, "notices.txt and --notices differ"
    text = printed.decode("utf-8")
    build = (ROOT / "tools/studio_cad/build.py").read_text(encoding="utf-8")
    toolchain = re.search(r'pin = "(\+[0-9.]+)"', build)[1]
    host = re.search(r"host: (\S+)", subprocess.run(["rustc", toolchain, "-vV"], capture_output=True, text=True,
                                                    check=True).stdout)[1]
    listed = notice_entries(text)
    assert expect["crates_from"] == "cargo_metadata_and_std"
    crates = linked_crates(source, toolchain, host)
    missing = {k: v for k, v in crates.items() if listed.get(k) != v}
    print(f"crates: {len(crates)} linked for {host}, {len(missing)} missing or with another license: {missing}")
    std = std_crates(toolchain, tmp)
    absent = [k for k in std if k not in listed]
    print(f"standard library: {len(std)} linked ({', '.join(n + ('-' + v if v else '') for n, v in std)}); "
          f"absent: {absent}")
    if expect["solidcore_notice"]:
        notice = (Path(source) / "solidcore" / "NOTICE").read_text(encoding="utf-8")
        assert notice.strip() in text, "solidcore's NOTICE is not in the notices"
    assert not missing and not absent, (missing, absent)


@pytest.mark.parametrize("cid", WIRED)
def test_case(cid, tmp_path):
    assert CASES[cid]["runner"] == f"pytest:tools/tests/{Path(__file__).name}::test_case[{cid}]"
    worker = os.environ.get("OPENPHYSICS_CAD_WORKER") or shutil.which("openphysics-cad-worker")
    if not worker:
        pytest.skip("The pinned CAD worker is required")
    for step in CASES[cid]["steps"]:
        assert step["op"] == "notices", step["op"]
        notices(step, tmp_path)


def test_pk1_is_run_here():
    assert WIRED == ["PK1"]
