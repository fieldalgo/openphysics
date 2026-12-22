# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Run the first-15-minutes page as written and compare what it prints with the page.

Every fenced block of docs/getting-started/first-15-minutes.md carries a tag on the line above it,
invisible when rendered:

    <!-- first-run: <id> [<system>,...] -->

``id`` is a command block (``install-posix``, ``install-windows``, ``run``, ``compare``, ``studio``),
an expected output (``<command id>-output``) or ``show`` (shown, never run). Systems are
``linux``, ``macos`` and ``windows``. The Korean page must hold the same tags and byte-identical
blocks.

    python tools/first_run_check.py --check-pages              # tags and EN/KO identity, no network
    python tools/first_run_check.py --run --system linux --output DIR [--constraint FILE ...] [--studio]

``--run`` makes a fresh directory whose name holds a space and a non-ASCII letter, clones the
commit under test into it in place of the page's GitHub URL (the only substitution), and runs the
page's command blocks for that system, in order, in one shell (bash on Linux and macOS, Windows
PowerShell elsewhere) with a fresh HOME, no user site-packages and no inherited pip or Python
variables. Every command's exit status is checked. Output blocks are compared line by line with the
command's stdout: line endings and runs of spaces are normalized, numbers compare within
1e-9 * max(1, |expected|), all other text exactly. With ``--constraint`` the install is held to
the given pin files through PIP_CONSTRAINT and every installed third-party package must be pinned
by one of them. ``--studio`` starts Studio with the page's command, runs the browser check
tools/studio_browser/first_run_browser.mjs against it, and stops Studio on every exit path.
A report is written to DIR/report.json. Standard library only.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import signal
import socket
import subprocess
import sys
import tempfile
import threading
import time
from dataclasses import asdict, dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PAGE = ROOT / "docs" / "getting-started" / "first-15-minutes.md"
PAGE_KO = ROOT / "docs" / "locales" / "ko" / "pages" / "getting-started" / "first-15-minutes.md"
BROWSER = ROOT / "tools" / "studio_browser" / "first_run_browser.mjs"
CLONE_URL = "https://github.com/fieldalgo/openphysics.git"
RUN_DIR = "first run ü"           # a space and a non-ASCII letter (registration S2)
SYSTEMS = ("linux", "macos", "windows")
COMMANDS = ("install-posix", "install-windows", "run", "compare", "studio")
OUTPUTS = tuple(c + "-output" for c in COMMANDS)
STUDIO_URL = "http://127.0.0.1:8765/"
STUDIO_PORT = 8765
FENCE = re.compile(r"^( *)(```+|~~~+)(.*)$")
TAG = re.compile(r"^ *<!--\s*first-run:\s*(\S+)(?:\s+([a-z,]+))?\s*-->\s*$")
NUMBER = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?")
TOLERANCE = 1e-9
# The page's own packages and the virtual environment's pip are not third-party dependencies
OWN_DISTRIBUTIONS = {"galerkin", "galerkin-refsol", "meshine", "gmshio", "physmat", "simcase", "sipi", "pip"}
LIST_DISTRIBUTIONS = ("import importlib.metadata as m\n"
                      "for d in sorted(m.distributions(), key=lambda d: d.metadata['Name'].lower()):\n"
                      "    print(d.metadata['Name'] + '==' + d.version)")
MARK = "@@first-run:{} {}@@"


@dataclass(frozen=True)
class Block:
    id: str
    systems: tuple[str, ...]
    info: str           # the fence's info string (bash, powershell, text, ...)
    text: str           # the block's lines, joined with "\n", no final newline
    line: int           # 1-based line of the opening fence


def parse(path: Path) -> tuple[list[Block], list[str]]:
    """The tagged blocks of a page and a problem for every untagged or malformed one."""
    lines = path.read_text(encoding="utf-8").splitlines()
    blocks, problems = [], []
    i = 0
    while i < len(lines):
        match = FENCE.match(lines[i])
        if not match:
            i += 1
            continue
        indent, fence, info, start = match.group(1), match.group(2), match.group(3).strip(), i
        j = i + 1
        while j < len(lines) and not lines[j].startswith(indent + fence):
            j += 1
        text = "\n".join(line[len(indent):] if line.startswith(indent) else line for line in lines[i + 1:j])
        tag = TAG.match(lines[i - 1]) if i else None
        where = f"{path.relative_to(ROOT).as_posix() if path.is_relative_to(ROOT) else path}:{start + 1}"
        if not tag:
            problems.append(f"{where}: a code block without a <!-- first-run: ... --> tag on the line above it; "
                            "tag it with its id and systems, or `show` if it is not run")
        else:
            block_id, systems = tag.group(1), tuple(s for s in (tag.group(2) or "").split(",") if s)
            if block_id not in COMMANDS + OUTPUTS + ("show",):
                problems.append(f"{where}: unknown first-run id {block_id!r}")
            elif block_id in COMMANDS and not systems:
                problems.append(f"{where}: command block {block_id} names no system")
            for system in systems:
                if system not in SYSTEMS:
                    problems.append(f"{where}: unknown system {system!r}")
            blocks.append(Block(block_id, systems, info, text, start + 1))
        i = j + 1
    return blocks, problems


def check_pages(en: Path = PAGE, ko: Path = PAGE_KO) -> list[str]:
    """Tags on every English block, ids paired, and Korean blocks identical to the English ones."""
    blocks, problems = parse(en)
    ko_blocks, ko_problems = parse(ko)
    problems += ko_problems
    ids = [b.id for b in blocks]
    for b in blocks:
        if b.id in OUTPUTS and b.id[:-len("-output")] not in ids:
            problems.append(f"{en.name}:{b.line}: output block {b.id} has no command block")
        if b.id != "show" and ids.count(b.id) > 1:
            problems.append(f"{en.name}:{b.line}: id {b.id} is used more than once")
    if len(blocks) != len(ko_blocks):
        problems.append(f"the Korean page has {len(ko_blocks)} tagged blocks, the English page {len(blocks)}")
    for b, k in zip(blocks, ko_blocks):
        if (b.id, b.systems, b.info, b.text) != (k.id, k.systems, k.info, k.text):
            problems.append(f"{ko.name}:{k.line}: block {k.id} differs from the English block at line {b.line}; "
                            "the Korean page must carry the English blocks byte for byte")
    return problems


def tokens(line: str) -> list[str]:
    """Numbers and the text between them, with runs of whitespace collapsed to one space."""
    parts, last = [], 0
    for m in NUMBER.finditer(line):
        parts.append(re.sub(r"\s+", " ", line[last:m.start()]))
        parts.append(m.group(0))
        last = m.end()
    parts.append(re.sub(r"\s+", " ", line[last:]))
    return parts


def same_line(expected: str, actual: str) -> bool:
    a, b = tokens(expected.rstrip()), tokens(actual.rstrip())
    if len(a) != len(b):
        return False
    for k, (x, y) in enumerate(zip(a, b)):
        if k % 2:                                   # a number
            if abs(float(y) - float(x)) > TOLERANCE * max(1.0, abs(float(x))):
                return False
        elif x != y:
            return False
    return True


def compare_output(expected: str, stdout: str, tail: bool) -> list[str]:
    """Mismatches between an output block and a command's stdout (its last lines when ``tail``)."""
    want = expected.split("\n")
    got = [line.rstrip() for line in stdout.replace("\r\n", "\n").replace("\r", "\n").split("\n")]
    while got and not got[-1]:
        got.pop()
    if tail:
        got = got[-len(want):]
    if len(got) != len(want):
        return [f"expected {len(want)} lines, got {len(got)}: {got!r}"]
    return [f"line {n}: expected {w!r}, got {g!r}" for n, (w, g) in enumerate(zip(want, got), 1)
            if not same_line(w, g)]


def shell_for(system: str) -> str:
    return "powershell" if system == "windows" else "bash"


def script(blocks: list[Block], system: str, clone_source: str) -> str:
    """One script of the page's command blocks for a system, each between begin and end markers."""
    shell = shell_for(system)
    out = []
    if shell == "bash":
        out += ["set -eo pipefail"]
    else:
        out += ["$ErrorActionPreference = 'Continue'", "$global:LASTEXITCODE = 0"]
    for b in blocks:
        if b.id not in COMMANDS or b.id == "studio" or system not in b.systems:
            continue
        text = b.text.replace(CLONE_URL, clone_source)
        echo = "echo" if shell == "bash" else "Write-Output"
        out.append(f"{echo} '{MARK.format('begin', b.id)}'")
        for line in text.split("\n"):
            out.append(line)
            if shell == "powershell" and line.strip():
                out.append("if (-not $?) { if ($LASTEXITCODE) { exit $LASTEXITCODE } else { exit 1 } }")
        out.append(f"{echo} '{MARK.format('end', b.id)}'")
    return "\n".join(out) + "\n"


def split_output(stdout: str) -> tuple[dict[str, str], str | None]:
    """Each block's stdout by id, and the id of a block that began but did not end."""
    found, current, lines, open_id = {}, None, [], None
    for line in stdout.replace("\r\n", "\n").split("\n"):
        m = re.fullmatch(r"@@first-run:(begin|end) (\S+)@@", line.strip())
        if m and m.group(1) == "begin":
            current, lines, open_id = m.group(2), [], m.group(2)
        elif m and current:
            found[current] = "\n".join(lines)
            current, open_id = None, None
        elif current:
            lines.append(line)
    return found, open_id


def evaluate(blocks: list[Block], system: str, returncode: int, stdout: str) -> list[str]:
    """Every disagreement between the page and one run of its commands: a non-zero exit status
    (whatever the output), a block that did not finish, and each output block that differs."""
    problems = []
    found, open_id = split_output(stdout)
    if returncode:
        problems.append(f"the page's commands exited with {returncode}"
                        + (f" in block {open_id}" if open_id else "") + "; see stderr.txt")
    by_id = {b.id: b for b in blocks}
    for b in blocks:
        if b.id not in OUTPUTS or b.id == "studio-output":
            continue
        command = b.id[:-len("-output")]
        if system not in by_id[command].systems:
            continue
        if command not in found:
            problems.append(f"{b.id}: block {command} did not finish")
            continue
        problems += [f"{b.id}: {p}" for p in compare_output(b.text, found[command], tail=(command == "run"))]
    return problems


def clean_environment(home: Path, constraints: list[Path]) -> dict[str, str]:
    """The inherited environment without Python, pip and virtual-environment settings, a fresh
    home, no user site-packages, and the constraint files when given (amendment A5)."""
    drop = ("PYTHON", "PIP_", "VIRTUAL_ENV", "CONDA", "UV_")
    env = {k: v for k, v in os.environ.items() if not k.upper().startswith(drop)}
    for key in ("HOME", "USERPROFILE", "APPDATA", "LOCALAPPDATA", "XDG_CACHE_HOME", "XDG_CONFIG_HOME"):
        if key in ("HOME", "XDG_CACHE_HOME", "XDG_CONFIG_HOME") or os.name == "nt":
            sub = home / key.lower()
            sub.mkdir(parents=True, exist_ok=True)
            env[key] = str(home if key in ("HOME", "USERPROFILE") else sub)
    env["PYTHONNOUSERSITE"] = "1"
    env["PIP_CONFIG_FILE"] = os.devnull
    if constraints:
        env["PIP_CONSTRAINT"] = " ".join(str(c) for c in constraints)
    return env


def pins(constraints: list[Path]) -> dict[str, str]:
    found = {}
    for path in constraints:
        for raw in path.read_text(encoding="utf-8").splitlines():
            line = raw.split("#")[0].split(";")[0].strip()
            if "==" in line:
                name, version = line.split("==", 1)
                found[re.sub(r"[-_.]+", "-", name.strip().lower())] = version.strip()
    return found


def unpinned(freeze: str, constraints: list[Path]) -> list[str]:
    """Installed third-party packages that no constraint file pins at the installed version."""
    pinned, problems = pins(constraints), []
    for line in freeze.splitlines():
        line = line.strip()
        if not line or line.startswith(("-e ", "#")) or "==" not in line:
            continue
        name, version = line.split("==", 1)
        key = re.sub(r"[-_.]+", "-", name.lower())
        if pinned.get(key) != version:
            problems.append(f"{name}=={version} (pin: {pinned.get(key, 'none')})")
    return problems


def venv_python(clone: Path) -> Path:
    return clone / ".venv" / ("Scripts/python.exe" if os.name == "nt" else "bin/python")


def port_answers(port: int = STUDIO_PORT) -> bool:
    with socket.socket() as s:
        s.settimeout(0.5)
        return s.connect_ex(("127.0.0.1", port)) == 0


def start_studio(command: str, clone: Path, env: dict[str, str], system: str) -> subprocess.Popen:
    """The page's Studio command in the clone's virtual environment, in its own process group."""
    if system == "windows":
        argv = ["powershell", "-NoProfile", "-ExecutionPolicy", "RemoteSigned", "-Command",
                ".venv\\Scripts\\Activate.ps1; " + command]
        kwargs = {"creationflags": subprocess.CREATE_NEW_PROCESS_GROUP}
    else:
        argv = ["bash", "-c", "source .venv/bin/activate && exec " + command]
        kwargs = {"start_new_session": True}
    return subprocess.Popen(argv, cwd=clone, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            text=True, encoding="utf-8", errors="replace", **kwargs)


def stop_studio(process: subprocess.Popen) -> None:
    """Stop Studio and everything it started (amendment A4)."""
    if process.poll() is None:
        if os.name == "nt":
            subprocess.run(["taskkill", "/F", "/T", "/PID", str(process.pid)], capture_output=True)
        else:
            try:
                os.killpg(process.pid, signal.SIGTERM)
            except ProcessLookupError:
                pass
        try:
            process.wait(10)
        except subprocess.TimeoutExpired:
            if os.name != "nt":
                os.killpg(process.pid, signal.SIGKILL)
            process.kill()
            process.wait(10)


def run_studio(blocks: list[Block], clone: Path, env: dict[str, str], system: str, out: Path,
               report: dict) -> list[str]:
    by_id = {b.id: b for b in blocks}
    command, expected = by_id["studio"].text.strip(), by_id["studio-output"].text
    if port_answers():
        return [f"port {STUDIO_PORT} already answers before Studio starts"]
    # Python buffers stdout into a pipe; a terminal would show the line at once (post hoc, results R2)
    process = start_studio(command, clone, {**env, "PYTHONUNBUFFERED": "1"}, system)
    log: list[str] = []
    problems: list[str] = []
    reader = threading.Thread(target=lambda: [log.append(line.rstrip()) for line in process.stdout], daemon=True)
    reader.start()
    try:
        deadline = time.monotonic() + 60
        while not any(line.strip() for line in log) and process.poll() is None and time.monotonic() < deadline:
            time.sleep(0.1)
        first = [line for line in log if line.strip()][:len(expected.split("\n"))]
        problems += [f"studio-output: {p}" for p in compare_output(expected, "\n".join(first), tail=False)]
        deadline = time.monotonic() + 60
        while not port_answers() and time.monotonic() < deadline:
            time.sleep(0.2)
        if not port_answers():
            problems.append("Studio does not answer on port 8765")
        else:
            node = shutil.which("node")
            argv = [node, str(BROWSER), "--url", STUDIO_URL, "--page", str(PAGE),
                    "--example", str(clone / "examples" / "simcase" / "thermal_slab.json"), "--output", str(out / "browser")]
            browser = subprocess.run(argv, capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=300)
            report["browser"] = {"exit": browser.returncode, "stdout": browser.stdout[-4000:], "stderr": browser.stderr[-4000:]}
            if browser.returncode:
                problems.append("the Studio browser check failed: " + (browser.stdout.strip().splitlines() or ["(no output)"])[-1])
    finally:
        stop_studio(process)
        report["studio_log"] = log
        for _ in range(50):
            if not port_answers():
                break
            time.sleep(0.2)
        report["studio_port_free_after_stop"] = not port_answers()
        if port_answers():
            problems.append(f"port {STUDIO_PORT} still answers after Studio was stopped")
    return problems


def run(system: str, output: Path, constraints: list[Path], studio: bool, workspace: Path = ROOT,
        page: Path = PAGE) -> int:
    started = time.monotonic()
    output.mkdir(parents=True, exist_ok=False)
    blocks, problems = parse(page)
    report: dict = {"system": system, "constraints": [str(c) for c in constraints], "problems": problems,
                    "blocks": [asdict(b) for b in blocks]}
    if problems:
        return finish(report, output, started)
    root = Path(tempfile.mkdtemp(prefix="first-run-"))
    home, base = root / "home", root / RUN_DIR
    base.mkdir()
    env = clean_environment(home, constraints)
    shell = shell_for(system)
    path = root / ("page.ps1" if shell == "powershell" else "page.sh")
    text = script(blocks, system, str(workspace))
    # Windows PowerShell 5.1 reads a script without a byte order mark in the ANSI code page
    path.write_text(text, encoding="utf-8-sig" if shell == "powershell" else "utf-8", newline="\n")
    argv = (["powershell", "-NoProfile", "-ExecutionPolicy", "RemoteSigned", "-File", str(path)]
            if shell == "powershell" else ["bash", str(path)])
    t0 = time.monotonic()
    result = subprocess.run(argv, cwd=base, env=env, capture_output=True, text=True, encoding="utf-8", errors="replace")
    report["script"] = {"argv": argv, "exit": result.returncode, "seconds": round(time.monotonic() - t0, 1),
                        "stdout": result.stdout[-20000:], "stderr": result.stderr[-20000:]}
    (output / "page-script.txt").write_text(text, encoding="utf-8")
    (output / "stdout.txt").write_text(result.stdout, encoding="utf-8")
    (output / "stderr.txt").write_text(result.stderr, encoding="utf-8")
    problems += evaluate(blocks, system, result.returncode, result.stdout)
    clone = base / "openphysics"
    python = venv_python(clone)
    if python.is_file():
        probe = subprocess.run([str(python), "-c", "import site, sys; print(sys.flags.no_user_site, site.ENABLE_USER_SITE)"],
                               env=env, capture_output=True, text=True, encoding="utf-8", errors="replace")
        report["user_site"] = probe.stdout.strip()
        if probe.stdout.split()[:1] != ["1"] or "True" in probe.stdout:
            problems.append(f"the user site is not off in the page's environment: {probe.stdout.strip()!r}")
        # The installed distributions, read by importlib.metadata in the page's environment. Not
        # `pip freeze`: on Windows it fails in a folder whose name is not ASCII (pip's editable-VCS
        # lookup; first CI run 51003066136), and an empty or failed listing must not pass the pin check.
        listing = subprocess.run([str(python), "-c", LIST_DISTRIBUTIONS], env=env, capture_output=True,
                                 text=True, encoding="utf-8", errors="replace")
        freeze = "\n".join(line for line in listing.stdout.splitlines()
                           if line.split("==")[0].lower().replace("_", "-") not in OWN_DISTRIBUTIONS)
        report["freeze"] = freeze.splitlines()
        report["freeze_stderr"] = listing.stderr[-4000:]
        if listing.returncode or not any("==" in line for line in freeze.splitlines()):
            problems.append(f"no installed distributions listed (exit {listing.returncode}); the pin check cannot run")
        if constraints:
            problems += [f"installed but pinned by no constraint file: {p}" for p in unpinned(freeze, constraints)]
        if studio and not problems:
            problems += run_studio(blocks, clone, env, system, output, report)
    elif not result.returncode:
        problems.append(f"no virtual environment at {python}")
    shutil.rmtree(root, ignore_errors=True)
    return finish(report, output, started)


def finish(report: dict, output: Path, started: float) -> int:
    report["seconds"] = round(time.monotonic() - started, 1)
    report["status"] = "fail" if report["problems"] else "pass"
    (output / "report.json").write_text(json.dumps(report, indent=1, ensure_ascii=False), encoding="utf-8")
    for problem in report["problems"]:
        print(problem)
    print(f"first-run {report['system']}: {report['status']} in {report['seconds']} s")
    return 1 if report["problems"] else 0


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check-pages", action="store_true")
    mode.add_argument("--run", action="store_true")
    parser.add_argument("--system", choices=SYSTEMS)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--constraint", type=Path, action="append", default=[])
    parser.add_argument("--studio", action="store_true")
    args = parser.parse_args(argv)
    if args.check_pages:
        problems = check_pages()
        for p in problems:
            print(p)
        print(f"{len(problems)} problems")
        return 1 if problems else 0
    if not args.system or not args.output:
        parser.error("--run needs --system and --output")
    return run(args.system, args.output.resolve(), [c.resolve() for c in args.constraint], args.studio)


if __name__ == "__main__":
    sys.exit(main())
