# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The first Python block of every page of docs/packages/galerkin runs exactly as printed.

A reader copies that block first. A new page is tested without being listed anywhere: its first block must build its
own mesh and import what it uses. The exceptions are named below, and each list is checked, so that a page leaves it when
it is repaired:

- ``FRAGMENTS``: older pages whose first block leaves out a name or an argument on purpose. Do not add a page here.
- ``COMMANDS``: blocks that start other processes from the repository root.
- ``SLOW``: older blocks of 5 s or more, about four minutes together (seconds on Linux, one thread, 2026-12-23). They run
  with ``OPENPHYSICS_ALL_EXAMPLES=1`` only; all passed on that day.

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

FRAGMENTS = {
    "axisymmetric_inductance", "axisymmetric_tm0", "cohesive_zone2d", "contact2d", "contact3d", "core_loss",
    "elastic_interface3d", "elasticity_p2", "electrostatics_3d_open", "electrostatics_open_boundary",
    "electrostatics_p2", "enclosure_radiation", "enclosure_radiation_3d", "fracture2d", "homogenization",
    "induction_heating", "induction_heating_3d", "mode_overlap", "non_newtonian",
    "prescribed_temperature_thermoelasticity", "reduced_basis", "shape_derivative", "steady_joule_heat3d",
    "stress_optic_modes", "thermal_flux_robin", "thermal_nonlinear_conductivity", "thermal_p2", "thermal_radiation",
    "thermal_steady2d", "thermoelastic_traction", "thermoelasticity3d", "transient_eddy_current_3d", "transient_heat3d",
    "transient_thermoelasticity3d"}
COMMANDS = {"transient_heat_independent_validation", "transient_heat_validation"}
SLOW = {"adaptive2d": 50, "adaptive3d": 82, "differentiation": 8, "laminated_plate": 5, "shell": 10,
        "topology_optimization": 10, "topology_optimization3d": 16, "transient_navier_stokes3d": 29}
#: Korean pages that send the reader to the English one for the code
WITHOUT_KOREAN_CODE = {"open-box", "panel_electrostatics", "two-ground"}
#: pages that need an optional package or program
NEEDS = {"differentiation": "jax", "shape_derivative": "jax", "step_stress_tutorial": "gmshio"}


def first_block(page):
    found = re.search(r"^```python\n(.*?)^```", page.read_text(encoding="utf-8"), re.S | re.M)
    return found and found.group(1)


PAGES = {page.stem: page for page in sorted(ENGLISH.glob("*.md")) if first_block(page)}
ALL = pytest.mark.skipif(os.environ.get("OPENPHYSICS_ALL_EXAMPLES") != "1", reason="OPENPHYSICS_ALL_EXAMPLES=1 runs it")
RUN = [pytest.param(name, marks=ALL) if name in SLOW else name
       for name in PAGES if name not in FRAGMENTS | COMMANDS]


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


def execute(name, folder, monkeypatch):
    if name in NEEDS:
        pytest.importorskip(NEEDS[name])
    if name == "step_stress_tutorial":
        files_of(PAGES[name], folder)
    monkeypatch.chdir(folder)
    monkeypatch.setenv("MPLBACKEND", "Agg")
    code = compile(first_block(PAGES[name]), PAGES[name].name, "exec")
    with contextlib.redirect_stdout(io.StringIO()), warnings.catch_warnings():
        exec(code, {"__name__": "__main__"})


@pytest.mark.parametrize("name", RUN)
def test_the_first_example_runs_as_printed(name, tmp_path, monkeypatch):
    execute(name, tmp_path, monkeypatch)


def test_the_lists_name_pages_with_an_example():
    assert FRAGMENTS | COMMANDS | set(SLOW) | set(NEEDS) <= set(PAGES)
    assert not FRAGMENTS & (COMMANDS | set(SLOW))


@pytest.mark.parametrize("name", sorted(FRAGMENTS))
def test_a_fragment_is_still_one(name, tmp_path, monkeypatch):
    """Repaired? Take the page out of ``FRAGMENTS``."""
    with pytest.raises((NameError, SyntaxError)):
        execute(name, tmp_path, monkeypatch)


def tokens(code):
    """The code without comments, line breaks and the contents of strings."""
    skipped = (tokenize.COMMENT, tokenize.NL, tokenize.NEWLINE, tokenize.INDENT, tokenize.DEDENT)
    return [("string" if t.type == tokenize.STRING else t.string)
            for t in tokenize.generate_tokens(io.StringIO(code).readline) if t.type not in skipped]


@pytest.mark.parametrize("name", sorted(set(PAGES) - FRAGMENTS - WITHOUT_KOREAN_CODE))
def test_the_korean_page_holds_the_same_code(name):
    assert tokens(first_block(KOREAN / f"{name}.md")) == tokens(first_block(PAGES[name]))
