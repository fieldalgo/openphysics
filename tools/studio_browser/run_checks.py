# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Run Studio's browser checks against a Studio this interpreter serves.

    python tools/studio_browser/run_checks.py --fast [--out DIR]
    python tools/studio_browser/run_checks.py --all [--out DIR] [--chrome PATH]

``--fast`` starts one Studio server and runs the quickest checks against it in turn (FAST, below), within a budget of
60 s for the checks together: over it, the running check is stopped and the run fails. ``--all`` runs every check that
no workflow runs by name: each page check against its own server, then the checks that install and start a Studio of
their own (INSTALLED, with this interpreter). A check that fails does not stop the others; the exit status is 1 when one
failed. Each check's output is written to ``DIR/<name>.log`` and its own report to ``DIR/<name>/``.

Run it from the repository root, after ``(cd tools/studio_browser && npm ci && npx playwright install chromium)``. The
checks start Python with ``-I``, so the interpreter must import this checkout's packages (an editable install, or a
virtual environment whose ``.pth`` names the checkout), not a ``PYTHONPATH``.
"""
from __future__ import annotations

import argparse
import socket
import subprocess
import sys
import time
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]

#: modules the checks import; not checks
HELPERS = ("browser_launch.mjs", "download_wait.mjs", "library_restore_checks.mjs", "region_studio_browser_scenario.mjs",
           "served_origin.mjs", "start_cards.mjs", "studio_thermal_browser.mjs", "transient_studio_browser_scenario.mjs",
           "transient_studio_observations.mjs")
#: checks a workflow runs by name: validate.yml on pull requests, platform-install.yml (first_run) on main
IN_WORKFLOWS = ("first_run_browser.mjs", "model3d_builder_browser.mjs", "model3d_faces_browser.mjs",
                "model3d_heat_browser.mjs", "model3d_recovery_browser.mjs", "open_document_browser.mjs")
#: checks that install and start a Studio of their own: (script, extra arguments)
INSTALLED = (("model3d_tutorial_browser.mjs", ()), ("studio_multiphysics_browser.mjs", ()),
             ("studio_multiphysics_session_browser.mjs", ()), ("studio_project_browser.mjs", ()),
             ("studio_workspace_browser.mjs", ("--suite", "session")),
             ("studio_workspace_browser.mjs", ("--suite", "optical-contexts")))
#: the quickest page checks, run against one server (measured in a cloud container, one thread, seconds each): the
#: vendored three.js (1.5), the geometry lab (2.3), the 3D view (3.4), the boundary-key gate (4.5) and one 3D run with
#: its record (23)
FAST = ("studio_vendor_three_browser.mjs", "geometry_lab_browser.mjs", "model3d_view_browser.mjs",
        "model3d_boundary_keys_gate.mjs", "model3d_p_browser.mjs")
FAST_BUDGET_SECONDS = 60.0


def page_checks() -> list[str]:
    """Every check that takes a Studio's address: the scripts of this folder but the helpers, the workflows'
    checks and the installed ones."""
    skip = set(HELPERS) | set(IN_WORKFLOWS) | {name for name, _ in INSTALLED}
    return sorted(p.name for p in HERE.glob("*.mjs") if p.name not in skip)


def free_port() -> int:
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


class Server:
    """A Studio this interpreter serves on a free port, stopped when the block ends."""

    def __init__(self, log: Path):
        self.port, self.log = free_port(), log

    def __enter__(self):
        self.out = self.log.open("w")
        self.process = subprocess.Popen([sys.executable, "-I", "-m", "simcase.studio", "--no-browser", "--port",
                                         str(self.port)], cwd=ROOT, stdout=self.out, stderr=subprocess.STDOUT)
        for _ in range(120):
            if self.process.poll() is not None:
                raise SystemExit(f"the Studio server exited; see {self.log}")
            try:
                urllib.request.urlopen(self.url, timeout=1).close()
                return self
            except OSError:
                time.sleep(0.5)
        raise SystemExit(f"the Studio server did not answer in 60 s; see {self.log}")

    @property
    def url(self) -> str:
        return f"http://127.0.0.1:{self.port}"

    def __exit__(self, *exc):
        self.process.terminate()
        try:
            self.process.wait(10)
        except subprocess.TimeoutExpired:
            self.process.kill()
            self.process.wait()
        self.out.close()


def run(command: list[str], log: Path, timeout: float | None) -> tuple[int | None, float]:
    """(exit status, or None when stopped at ``timeout``; seconds)."""
    start = time.monotonic()
    with log.open("w") as out:
        try:
            status = subprocess.run(command, cwd=ROOT, stdout=out, stderr=subprocess.STDOUT, timeout=timeout).returncode
        except subprocess.TimeoutExpired:
            status = None
    return status, time.monotonic() - start


def fast(out: Path) -> bool:
    ok, left = True, FAST_BUDGET_SECONDS
    with Server(out / "studio-server.log") as server:
        for name in FAST:
            stem = name.removesuffix(".mjs")
            status, seconds = run(["node", str(HERE / name), server.url, str(out / stem)], out / f"{stem}.log", left)
            left -= seconds
            if status is None:
                print(f"{name}: stopped at the budget of {FAST_BUDGET_SECONDS:g} s for the fast checks")
                return False
            print(f"{name}: {'passed' if status == 0 else f'FAILED (exit {status})'} in {seconds:.1f} s")
            ok = ok and status == 0
    print(f"fast checks: {FAST_BUDGET_SECONDS - left:.1f} s of {FAST_BUDGET_SECONDS:g} s")
    return ok


def every(out: Path, chrome: str | None) -> bool:
    failed = []
    for name in page_checks():
        stem = name.removesuffix(".mjs")
        with Server(out / f"{stem}-server.log") as server:
            status, seconds = run(["node", str(HERE / name), server.url, str(out / stem)], out / f"{stem}.log", 2400)
        print(f"{name}: {'passed' if status == 0 else 'FAILED'} in {seconds:.0f} s")
        if status != 0:
            failed.append(name)
    for name, extra in INSTALLED:
        stem = "-".join([name.removesuffix(".mjs"), *extra[1:]])
        command = ["node", str(HERE / name), "--python", sys.executable, "--output", str(out / stem), *extra]
        status, seconds = run(command + (["--chrome", chrome] if chrome else []), out / f"{stem}.log", 2400)
        print(f"{name} {' '.join(extra)}: {'passed' if status == 0 else 'FAILED'} in {seconds:.0f} s")
        if status != 0:
            failed.append(f"{name} {' '.join(extra)}".strip())
    print(f"{len(failed)} failed" + (f": {', '.join(failed)}" if failed else ""))
    return not failed


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    which = parser.add_mutually_exclusive_group(required=True)
    which.add_argument("--fast", action="store_true", help="the quickest checks against one server, within 60 s")
    which.add_argument("--all", action="store_true", help="every check no workflow runs by name")
    parser.add_argument("--out", type=Path, default=Path("studio-browser-checks"), help="where the logs go")
    parser.add_argument("--chrome", help="the Chrome the installed checks drive (their default when not given)")
    args = parser.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    return 0 if (fast(args.out) if args.fast else every(args.out, args.chrome)) else 1


if __name__ == "__main__":
    sys.exit(main())
