# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Helpers of test_first_examples.py and test_first_examples_f_to_z.py (two files, so that CI can run them in two parts).

The first Python block of every page of docs/packages/galerkin runs exactly as printed.

A reader copies that block first. A new page is tested without being listed anywhere: its first block must build its
own mesh and import what it uses. The exceptions are named below:

- ``COMMANDS``: blocks that start other processes from the repository root.
- ``SLOW``: blocks of 5 s or more, about four minutes together (seconds on Linux, one thread, 2026-12-23). They run
  with ``OPENPHYSICS_ALL_EXAMPLES=1`` only; all passed on that day. Without it they are not collected: a skip fails the
  run against the installed wheels.
- ``ON_MAIN``: blocks of 5 s or more that run everywhere except in the fast tier of pull requests (``--fast``), so on
  every main push.

The Korean page holds the same code, apart from comments and the text it prints.
"""
import contextlib
import io
import os
import re
import subprocess
import tokenize
import warnings
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
ENGLISH, KOREAN = ROOT / "docs/packages/galerkin", ROOT / "docs/locales/ko/pages/packages/galerkin"

COMMANDS = {"transient_heat_independent_validation", "transient_heat_validation"}
SLOW = {"adaptive2d": 50, "adaptive3d": 82, "differentiation": 8, "laminated_plate": 5, "shell": 10,
        "topology_optimization": 10, "topology_optimization3d": 16, "transient_navier_stokes3d": 29}
ON_MAIN = {"shape_derivative": 5, "step_stress_tutorial": 8}
#: Korean pages that send the reader to the English one for the code
WITHOUT_KOREAN_CODE = {"open-box", "panel_electrostatics", "two-ground"}
#: pages that need an optional package or program
NEEDS = {"differentiation": "jax", "shape_derivative": "jax", "step_stress_tutorial": "gmshio"}


def first_block(page):
    found = re.search(r"^```python\n(.*?)^```", page.read_text(encoding="utf-8"), re.S | re.M)
    return found and found.group(1)


PAGES = {page.stem: page for page in sorted(ENGLISH.glob("*.md")) if first_block(page)}
#: the pages whose block does not run here
LEFT_OUT = COMMANDS if os.environ.get("OPENPHYSICS_ALL_EXAMPLES") == "1" else COMMANDS | set(SLOW)


def files_of(page, folder):
    """The two Gmsh scripts that the STEP page tells the reader to save, and the STEP file the first one writes."""
    from gmshio.run import gmsh_command
    command = gmsh_command()
    if command is None:
        pytest.skip("Gmsh is not installed")
    scripts = re.findall(r"^```text\n(.*?)^```", page.read_text(encoding="utf-8"), re.S | re.M)[:2]
    for name, text in zip(("make_bracket.geo", "bracket.geo"), scripts, strict=True):
        (folder / name).write_text(text, encoding="utf-8")
    subprocess.run([*command, "-0", "make_bracket.geo"], cwd=folder, check=True, capture_output=True, timeout=60)


def execute(name, folder, monkeypatch, config):
    if name in ON_MAIN and config.getoption("fast", False):
        pytest.skip("runs on main, not in the fast tier")
    if name in NEEDS:
        pytest.importorskip(NEEDS[name])
    if name == "step_stress_tutorial":
        files_of(PAGES[name], folder)
    monkeypatch.chdir(folder)
    monkeypatch.setenv("MPLBACKEND", "Agg")
    code = compile(first_block(PAGES[name]), PAGES[name].name, "exec")
    with contextlib.redirect_stdout(io.StringIO()), warnings.catch_warnings():
        exec(code, {"__name__": "__main__"})


def tokens(code):
    """The code without comments, line breaks and the contents of strings."""
    skipped = (tokenize.COMMENT, tokenize.NL, tokenize.NEWLINE, tokenize.INDENT, tokenize.DEDENT)
    return [("string" if t.type == tokenize.STRING else t.string)
            for t in tokenize.generate_tokens(io.StringIO(code).readline) if t.type not in skipped]


def runs(first, last):
    """The pages to run whose name starts with a letter from ``first`` to ``last``."""
    return [pytest.param(name, marks=pytest.mark.slow if name in ON_MAIN else ())
            for name in PAGES if name not in LEFT_OUT and first <= name[0] <= last]
