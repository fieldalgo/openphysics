# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Write or check tools/studio_cad/THIRD_PARTY_NOTICES, the notices of the Studio CAD worker.

The optional worker (``openphysics-cad-worker``) is built from source by tools/studio_cad/build.py
from a pinned SolidCraft checkout; OpenPhysics does not distribute it. It statically links SolidCraft's
kernel and sketch crates, solidcore (SolidCraft's vendored Rust port of NVIDIA's SMLib), the crates
they depend on and the Rust standard library, and build.py puts these notices beside the executable
(``<output>.notices.txt``); ``openphysics-cad-worker --notices`` prints them. This script lists:

* SolidCraft's own crates that build.py links, with SolidCraft's license files, NOTICE and
  ATTRIBUTION.md, verbatim;
* solidcore's crates, with solidcore's LICENSE, NOTICE (USD BRep's notice) and ATTRIBUTION.md,
  verbatim;
* every other crate Cargo links into the worker on the platforms of
  tools/build_meshloom_notices.py (normal, non-proc-macro dependencies of ``solidcraft-sketch`` and
  ``solidcraft-kernel``), each with its own license files;
* the Rust standard library components of the worker's toolchain, as for meshloom, and the in-tree
  crates rustc also links (the rustc-std-workspace shims and, on Windows, windows-link).

It refuses any license expression that does not offer a permissive choice. ``--check`` compares
the result with the committed file, so a SolidCraft pin or toolchain change cannot leave the notices
stale. Requires the SolidCraft checkout that build.py accepts, the Rust toolchain build.py pins and
its ``rust-src`` component (``rustup component add rust-src --toolchain 1.99.1``).
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
NOTICES = ROOT / "tools/studio_cad/THIRD_PARTY_NOTICES"
TOOLCHAIN = "1.99.1"
ROOTS = ("solidcraft-sketch", "solidcraft-kernel")
STD_SHIMS = ("rustc-std-workspace-core", "rustc-std-workspace-alloc", "windows_link")


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


base = _load("build_meshloom_notices", ROOT / "tools/build_meshloom_notices.py")
worker_build = _load("studio_cad_build", ROOT / "tools/studio_cad/build.py")


def check_source(source: Path) -> None:
    """The checkout build.py accepts: the pinned revision, its lockfile, nothing changed."""
    head = base.run("git", "rev-parse", "HEAD", cwd=source).strip()
    lock = base.run("git", "hash-object", "Cargo.lock", cwd=source).strip()
    dirty = base.run("git", "status", "--porcelain", cwd=source).strip()
    if head != worker_build.REVISION or lock != worker_build.LOCK or dirty:
        raise SystemExit("A clean SolidCraft v0.55.0 checkout with its original lockfile is required")


def linked(source: Path) -> list[dict]:
    """The packages linked into the worker on any platform: the roots and their normal,
    non-proc-macro dependencies, workspace members included."""
    found = {}
    for target in base.TARGETS:
        meta = json.loads(base.run("cargo", f"+{TOOLCHAIN}", "metadata", "--format-version", "1", "--locked",
                                   "--filter-platform", target, cwd=source))
        packages = {p["id"]: p for p in meta["packages"]}
        nodes = {n["id"]: n for n in meta["resolve"]["nodes"]}
        stack = [i for i, p in packages.items() if p["name"] in ROOTS and p["source"] is None]
        if len(stack) != len(ROOTS):
            raise SystemExit(f"SolidCraft's workspace lacks one of {ROOTS}")
        seen = set()
        while stack:
            node = stack.pop()
            if node in seen:
                continue
            seen.add(node)
            for dep in nodes[node]["deps"]:
                kinds = {k["kind"] for k in dep["dep_kinds"]}
                pkg = packages[dep["pkg"]]
                is_macro = any("proc-macro" in t["kind"] for t in pkg["targets"])
                if kinds & {None, "normal"} and not is_macro:
                    stack.append(dep["pkg"])
        for node in seen:
            pkg = packages[node]
            found[(pkg["name"], pkg["version"])] = pkg
    return [found[k] for k in sorted(found)]


def _files(directory: Path, names: tuple[str, ...]) -> list[tuple[str, str]]:
    out = []
    for name in names:
        path = directory / name
        if not path.is_file():
            raise SystemExit(f"{path} is missing")
        out.append((name, path.read_text(encoding="utf-8").strip()))
    return out


def _standard_mit(pkg: dict, sysroot: Path) -> list[tuple[str, str]] | None:
    """For a crate that ships no license file (the objc2 crates sysinfo uses on macOS) and offers
    MIT: the MIT License's standard text from the toolchain, with the copyright of the authors its
    manifest lists (else of its repository's contributors)."""
    if "MIT" not in pkg["license"].replace("/", " ").replace("(", " ").replace(")", " ").split():
        return None
    holders = ", ".join(a.split(" <")[0] for a in pkg["authors"]) or f"the contributors of {pkg['repository']}"
    return [("MIT, chosen (the crate ships no license file: the license's standard text)",
             f"Copyright (c) {holders}\n\n" + base._mit_body(sysroot))]


def _std_shims(sysroot: Path) -> list[tuple[str, str, Path]]:
    """The standard library's own in-tree crates that rustc also links and tools/build_meshloom_notices.py
    does not list: the rustc-std-workspace shims that re-export core and alloc to the vendored crates
    (every platform) and std's windows-link (Windows targets). A crate whose manifest names no license is
    under std's."""
    library = sysroot / "lib/rustlib/src/rust/library"
    std_expr = _license(library / "std")
    out = []
    for directory in STD_SHIMS:
        manifest = (library / directory / "Cargo.toml").read_text(encoding="utf-8")
        name = re.search(r'^name\s*=\s*"([^"]+)"', manifest, re.M).group(1)
        out.append((name, _license(library / directory) or std_expr, library / directory))
    return out


def _license(crate: Path) -> str | None:
    found = re.search(r"""^license\s*=\s*["']([^"']+)["']""", (crate / "Cargo.toml").read_text(encoding="utf-8"), re.M)
    return found and found.group(1)


def render(source: Path) -> str:
    check_source(source)
    base._PRINTED.clear()
    sysroot = Path(base.run("rustc", f"+{TOOLCHAIN}", "--print", "sysroot", cwd=source).strip())
    toolchain = base.run("rustc", f"+{TOOLCHAIN}", "--version", cwd=source).strip()
    errors, parts = [], []
    parts.append("Third-party notices for the Studio CAD worker\n"
                 "==============================================\n\n"
                 "The optional Studio CAD worker (openphysics-cad-worker) is built from source by\n"
                 "tools/studio_cad/build.py from SolidCraft v0.55.0 (revision\n"
                 f"{worker_build.REVISION}); OpenPhysics does not distribute it. Its\n"
                 "own code (tools/studio_cad) is under the Apache License 2.0 (LICENSE, NOTICE). It\n"
                 "statically links the SolidCraft and solidcore crates, the crates and the Rust\n"
                 "standard library components listed below, and dynamically only the system's C\n"
                 "runtime. Where a component offers a choice of licenses, the license files it ships\n"
                 "are all reproduced.\n\n"
                 f"Generated by tools/studio_cad/build_worker_notices.py with {toolchain}.\n"
                 f"Targets: {', '.join(base.TARGETS)}.\n")
    packages = linked(source)
    own = [p for p in packages if p["source"] is None]
    core = [p for p in own if Path(p["manifest_path"]).resolve().is_relative_to((source / "solidcore").resolve())]
    craft = [p for p in own if p not in core]
    for group in (craft, core):
        for pkg in group:
            if not base.permissive_choice(pkg["license"] or "?"):
                errors.append(f"{pkg['name']} {pkg['version']}: license {pkg['license']!r} offers no permissive choice")
    names = lambda group: ", ".join(f"{p['name']} {p['version']}" for p in group)
    parts.append(base._section(f"SolidCraft v0.55.0 (crates: {names(craft)})",
                               " / ".join(sorted({p['license'] for p in craft})),
                               "https://github.com/tangency-labs/solidcraft",
                               _files(source, ("LICENSE-MIT", "LICENSE-APACHE", "NOTICE", "ATTRIBUTION.md"))))
    parts.append(base._section(f"solidcore, vendored in SolidCraft v0.55.0 (crates: {names(core)})",
                               " / ".join(sorted({p['license'] for p in core})),
                               "https://github.com/tangency-labs/solidcraft (solidcore/)",
                               _files(source / "solidcore", ("LICENSE", "NOTICE", "ATTRIBUTION.md"))))
    for pkg in packages:
        if pkg["source"] is None:
            continue
        expr = pkg["license"] or "?"
        if not base.permissive_choice(expr):
            errors.append(f"{pkg['name']} {pkg['version']}: license {expr!r} offers no permissive choice")
        texts = base.license_texts(Path(pkg["manifest_path"]).parent)
        if not texts:
            texts = _standard_mit(pkg, sysroot)
            if texts is None:
                errors.append(f"{pkg['name']} {pkg['version']}: no license file in the crate, and MIT is not a choice")
        parts.append(base._section(f"{pkg['name']} {pkg['version']} (crate)", expr, pkg.get("repository") or "", texts))
    unicode = sysroot / "share/doc/rust/licenses/Unicode-3.0.txt"
    for name, expr, directory in base.std_components(sysroot):
        if not base.permissive_choice(expr):
            errors.append(f"std component {name}: license {expr!r} offers no permissive choice")
        texts = base.license_texts(directory)
        if not texts and name in base.STD_IN_TREE:
            texts = [("std license (MIT, chosen)", "Copyright (c) The Rust Project Developers "
                      "(see https://thanks.rust-lang.org)\n\n" + base._mit_body(sysroot))]
        if name == "core" and unicode.is_file():
            texts.append(("Unicode data (library/core/src/unicode/unicode_data.rs)",
                          unicode.read_text(encoding="utf-8").strip()))
        parts.append(base._section(f"{name} (Rust standard library)", expr, "https://github.com/rust-lang/rust", texts))
    for name, expr, directory in _std_shims(sysroot):
        if not base.permissive_choice(expr):
            errors.append(f"std component {name}: license {expr!r} offers no permissive choice")
        texts = base.license_texts(directory) or [
            ("std license (MIT, chosen)", "Copyright (c) The Rust Project Developers "
             "(see https://thanks.rust-lang.org)\n\n" + base._mit_body(sysroot))]
        parts.append(base._section(f"{name} (Rust standard library)", expr, "https://github.com/rust-lang/rust", texts))
    if errors:
        raise SystemExit("non-permissive or undocumented components:\n- " + "\n- ".join(errors))
    return "\n".join(parts).rstrip() + "\n"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("source", type=Path, help="the SolidCraft checkout tools/studio_cad/build.py builds from")
    ap.add_argument("--check", action="store_true", help="fail if the committed file differs")
    a = ap.parse_args()
    text = render(a.source.resolve())
    if a.check:
        current = NOTICES.read_text(encoding="utf-8") if NOTICES.is_file() else ""
        if current != text:
            print(f"{NOTICES.relative_to(ROOT)} is stale: run python tools/studio_cad/build_worker_notices.py <SolidCraft>",
                  file=sys.stderr)
            return 1
        print(f"{NOTICES.relative_to(ROOT)} is current")
        return 0
    NOTICES.write_text(text, encoding="utf-8")
    print(f"wrote {NOTICES.relative_to(ROOT)} ({len(text.splitlines())} lines)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
