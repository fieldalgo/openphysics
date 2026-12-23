# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The simcase MCP server (simcase.mcp_server, entry point simcase-mcp).

Each tool must return exactly what the command line prints, byte for byte, when the command
line runs in the same workspace root with the same arguments (``python -X utf8 -P -m simcase``).
Path arguments must stay inside the root, argument values must never become options, and the
limits must stop a call instead of truncating it. Without the SDK the base package still
imports and the entry point says how to install the extra.

The tool logic is tested in process through ``Workspace.call``; the listing and a few calls
also go through a real stdio session with the SDK's client, which CI installs from the pins.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import sysconfig
import time
from pathlib import Path

import pytest

from simcase import examples
from simcase.mcp_server import INSTALL_HINT, Workspace, tool_specs

ROOT = Path(__file__).resolve().parents[2]
EXAMPLES = ROOT / "examples" / "simcase"
FILES = {"thermal_slab.json": "thermal_slab.json", "geometry.json": "geometry_v1_soi_strip.json"}
#: a part that takes a cell's orthotropic record (simcase_material)
SOLID = json.dumps({
    "openphysics": "0.3", "name": "part", "geometry": {"version": 1, "components": {"body": {
        "dimension": "3d", "length_unit": "mm",
        "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 1}, "background": {"material": None},
        "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [
            {"name": "block", "thickness": 1, "material": "resin"}]}]}}},
    "materials": {"resin": {"youngs_modulus": "3 GPa", "poisson_ratio": 0.3}}, "mesh": {"element_size": "0.5 mm"},
    "physics": {"p": {"type": "mechanics.elasticity3d", "supports": {"z0": "fixed"}, "gauge_pressure": {"z1": "1 MPa"}}}})
BROKEN = '{"openphysics": "0.3", "name": "broken"}\n'
#: a design optimization of the thermal slab example with a four-run budget (simcase_optimize)
OPTIMIZE_SPEC = json.dumps({"model": "thermal_slab.json", "max_evaluations": 4, "method": "Nelder-Mead",
                            "variables": [{"name": "k", "path": "physics.heat1.thermal_conductivity",
                                           "lower": "5 W/(m K)", "upper": "50 W/(m K)"}],
                            "objective": {"result": "maximum_temperature", "target": "320 K"}}) + "\n"
#: a unit written without its space, which simcase fix repairs without changing the value
SPELLING = ('"left": "280 K"', '"left": "280K"')


DERIVE = {
    "requests.json": [{"name": "p", "type": "probe", "field": "f", "points": [["250 mm", "0.5 m", "0.5 m"]]},
                      {"name": "i", "type": "integral", "field": "f"},
                      {"name": "q", "type": "flux", "field": "v", "exterior": True}],
    "section.json": [{"name": "s", "type": "section", "field": "f", "output": "s.vtu",
                      "plane": {"point": [0.3, 0, 0], "normal": [1, 0, 0]}}],
    "unknown.json": [{"name": "u", "type": "integral", "field": "nope"}],
}


def _saved_result(directory: Path) -> None:
    """A small saved result (fields.npz and summary.json) for simcase_derive."""
    import numpy as np
    from galerkin.mesh3d import box_mesh
    mesh = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
    nodes = np.asarray(mesh.nodes, dtype=float)
    directory.mkdir()
    np.savez_compressed(directory / "fields.npz", node_coordinates=nodes, tetrahedra=np.asarray(mesh.tets),
                        f=nodes[:, 0], v=np.column_stack([nodes[:, 0], 0 * nodes[:, 0], 0 * nodes[:, 0]]))
    summary = {"field_locations": {"node_coordinates": "nodes", "tetrahedra": "tetrahedron_connectivity",
                                   "f": "nodes", "v": "nodes"},
               "field_units": {"node_coordinates": "m", "f": "K", "v": "W/m^2"}}
    (directory / "summary.json").write_text(json.dumps(summary), encoding="utf-8")


def _saved_cell(directory: Path) -> None:
    """A saved homogenization result reduced to what simcase_material reads."""
    import numpy as np
    tensor = np.diag([3.0, 2.0, 1.0, 0.4, 0.5, 0.6]) * 1e9
    directory.mkdir()
    np.savez_compressed(directory / "fields.npz", elasticity_tensor=tensor)
    summary = {"name": "cell", "physics_type": "mechanics.homogenization3d",
               "component_order": ["xx", "yy", "zz", "yz", "xz", "xy"],
               "cell_size": {"unit": "m", "values": [1e-3, 1e-3, 1e-3]},
               "elasticity_tensor": [{"unit": "Pa", "values": row} for row in tensor.tolist()]}
    (directory / "summary.json").write_text(json.dumps(summary), encoding="utf-8")


def _populate(root: Path) -> Path:
    root.mkdir(parents=True, exist_ok=True)
    for name, source in FILES.items():
        shutil.copyfile(EXAMPLES / source, root / name)
    (root / "broken.json").write_text(BROKEN, encoding="utf-8")
    (root / "solid.json").write_text(SOLID, encoding="utf-8")
    _saved_result(root / "result")
    _saved_cell(root / "cell")
    for name, requests in DERIVE.items():
        (root / name).write_text(json.dumps(requests), encoding="utf-8")
    (root / "optimize_spec.json").write_text(OPTIMIZE_SPEC, encoding="utf-8")       # for simcase_optimize
    return root


@pytest.fixture
def roots(tmp_path):
    """Two identical workspaces: one for the server, one for the reference command line."""
    return _populate(tmp_path / "server"), _populate(tmp_path / "cli")


def cli(root: Path, argv: list[str]):
    """The reference: the command line itself, run in ``root``."""
    done = subprocess.run([sys.executable, "-X", "utf8", "-P", "-m", "simcase", *argv], cwd=root,
                          capture_output=True, stdin=subprocess.DEVNULL, timeout=600)
    return done.returncode, done.stdout, done.stderr


def tree(root: Path) -> dict[str, bytes]:
    return {p.relative_to(root).as_posix(): p.read_bytes() for p in sorted(root.rglob("*")) if p.is_file()}


# -- C4: the same output as the command line, byte for byte ----------------------------------------

CASES = [
    ("simcase_validate", {"model": "thermal_slab.json"}, ["validate", "thermal_slab.json"]),
    ("simcase_validate", {"model": "thermal_slab.json", "json": True}, ["validate", "--json", "thermal_slab.json"]),
    ("simcase_validate", {"model": "thermal_slab.json", "strict": True},
     ["validate", "--strict", "thermal_slab.json"]),
    ("simcase_validate", {"model": "broken.json"}, ["validate", "broken.json"]),
    ("simcase_validate", {"model": "broken.json", "json": True}, ["validate", "--json", "broken.json"]),
    ("simcase_validate", {"model": "spelling.json"}, ["validate", "spelling.json"]),
    ("simcase_explain", {"model": "thermal_slab.json"}, ["explain", "thermal_slab.json"]),
    ("simcase_explain", {"model": "thermal_slab.json", "json": True}, ["explain", "--json", "thermal_slab.json"]),
    ("simcase_explain", {"model": "geometry.json"}, ["explain", "geometry.json"]),
    ("simcase_fix", {"model": "thermal_slab.json"}, ["fix", "thermal_slab.json"]),
    ("simcase_fix", {"model": "spelling.json"}, ["fix", "spelling.json"]),
    ("simcase_fix", {"model": "spelling.json", "in_place": True}, ["fix", "--in-place", "spelling.json"]),
    ("simcase_example", {"name": "thermal_slab"}, ["example", "thermal_slab"]),
    ("simcase_example", {"name": "soi_strip"}, ["example", "soi_strip"]),
    ("simcase_geometry", {"model": "geometry.json"}, ["geometry", "geometry.json"]),
    ("simcase_geometry", {"model": "geometry.json", "component": "nope"},
     ["geometry", "--component=nope", "geometry.json"]),
    ("simcase_geometry", {"model": "thermal_slab.json"}, ["geometry", "thermal_slab.json"]),
    ("simcase_run", {"model": "thermal_slab.json"}, ["run", "thermal_slab.json"]),
    ("simcase_run", {"model": "thermal_slab.json", "quiet": True, "out": "runs/a"},
     ["run", "--quiet", "--out=runs/a", "thermal_slab.json"]),
    ("simcase_run", {"model": "broken.json", "strict": True}, ["run", "--strict", "broken.json"]),
    ("simcase_derive", {"result": "result", "requests": "requests.json"}, ["derive", "result", "requests.json"]),
    ("simcase_derive", {"result": "result", "requests": "requests.json", "json": True},
     ["derive", "--json", "result", "requests.json"]),
    ("simcase_derive", {"result": "result", "requests": "section.json"}, ["derive", "result", "section.json"]),
    ("simcase_derive", {"result": "result", "requests": "unknown.json"}, ["derive", "result", "unknown.json"]),
    ("simcase_material", {"result": "cell"}, ["material", "cell"]),
    ("simcase_material", {"result": "cell", "into": "solid.json", "name": "board", "out": "board.json"},
     ["material", "--into=solid.json", "--name=board", "--out=board.json", "cell"]),
    ("simcase_material", {"result": "cell", "name": "board"}, ["material", "--name=board", "cell"]),
    ("simcase_material", {"result": "result"}, ["material", "result"]),
    ("simcase_optimize", {"spec": "optimize_spec.json"}, ["optimize", "optimize_spec.json"]),
    ("simcase_optimize", {"spec": "optimize_spec.json", "strict": True}, ["optimize", "--strict", "optimize_spec.json"]),
]


#: exit code of each case that test_tool_matches_the_command_line has called in this process
_EXIT_CODES: dict = {}


@pytest.mark.parametrize("name,arguments,argv", CASES, ids=[" ".join(c[2]) for c in CASES])
def test_tool_matches_the_command_line(roots, name, arguments, argv):
    server_root, cli_root = roots
    for root in roots:
        text = (root / "thermal_slab.json").read_text(encoding="utf-8")
        assert SPELLING[0] in text
        (root / "spelling.json").write_text(text.replace(*SPELLING), encoding="utf-8")
    outcome = Workspace(server_root).call(name, arguments)
    assert outcome.refusal is None, outcome.refusal
    _EXIT_CODES[" ".join(argv)] = outcome.exit_code
    assert outcome.argv == argv
    code, out, err = cli(cli_root, argv)
    assert (outcome.exit_code, outcome.stdout, outcome.stderr) == (code, out, err)
    assert outcome.texts() == [out.decode("utf-8")] + ([err.decode("utf-8")] if err else [])
    assert outcome.structured() == {"exit_code": code, "stdout": out.decode("utf-8"),
                                    "stderr": err.decode("utf-8"), "argv": argv, "refusal": None}
    assert outcome.is_error == (code != 0)
    if arguments.get("model") == "spelling.json" and name == "simcase_fix":
        fixed = outcome.stdout + outcome.stderr
        assert b'fixed physics.heat1.prescribed_temperature.left: "280K" -> "280 K"' in fixed
    # what the call wrote: the same files, and the same bytes except the run's own results
    written, expected = tree(server_root), tree(cli_root)
    assert sorted(written) == sorted(expected)
    for path in written:
        if "_results/" not in path and not path.startswith("runs/"):
            assert written[path] == expected[path], path


def test_the_cases_cover_every_tool_and_exit_code(roots):
    assert {c[0] for c in CASES} == {s["name"] for s in tool_specs()}
    codes = {_EXIT_CODES[" ".join(argv)] if " ".join(argv) in _EXIT_CODES
             else Workspace(roots[0]).call(name, arguments).exit_code for name, arguments, argv in CASES}
    assert {0, 2} <= codes


def test_a_second_run_into_the_same_folder_fails_like_the_command_line(roots):
    server = Workspace(roots[0])
    first = server.call("simcase_run", {"model": "thermal_slab.json", "quiet": True})
    second = server.call("simcase_run", {"model": "thermal_slab.json", "quiet": True})
    cli(roots[1], ["run", "--quiet", "thermal_slab.json"])
    code, out, err = cli(roots[1], ["run", "--quiet", "thermal_slab.json"])
    assert first.exit_code == 0
    assert (second.exit_code, second.stdout, second.stderr) == (code, out, err) and code == 1
    assert second.texts()[-1] == err.decode("utf-8") and second.is_error


# -- C6: argument values never become options ------------------------------------------------------

def test_a_model_named_like_an_option_is_read_as_a_file(roots):
    for root in roots:
        shutil.copyfile(root / "thermal_slab.json", root / "--json")
        shutil.copyfile(root / "thermal_slab.json", root / "-o")
    server = Workspace(roots[0])
    for name in ("--json", "-o"):
        outcome = server.call("simcase_validate", {"model": name})
        assert outcome.argv == ["validate", f"./{name}"]
        assert (outcome.exit_code, outcome.stdout, outcome.stderr) == cli(roots[1], ["validate", f"./{name}"])
        assert outcome.exit_code == 0 and not outcome.stdout.lstrip().startswith(b"{")


def test_an_out_named_like_an_option_is_a_folder(roots):
    outcome = Workspace(roots[0]).call("simcase_run", {"model": "thermal_slab.json", "out": "--strict",
                                                       "quiet": True})
    assert outcome.argv == ["run", "--quiet", "--out=--strict", "thermal_slab.json"]
    assert outcome.exit_code == 0, outcome.stderr
    assert (roots[0] / "--strict" / "summary.json").is_file()


def test_a_component_named_like_an_option_is_a_value(roots):
    outcome = Workspace(roots[0]).call("simcase_geometry", {"model": "geometry.json", "component": "--help"})
    assert outcome.argv == ["geometry", "--component=--help", "geometry.json"]
    assert (outcome.exit_code, outcome.stdout, outcome.stderr) == cli(roots[1], outcome.argv)
    assert b"usage:" not in outcome.stdout


def test_a_simcase_folder_in_the_workspace_does_not_shadow_the_package(roots):
    for root in roots:
        (root / "simcase").mkdir()
        (root / "simcase" / "__init__.py").write_text("print('PLANTED')\n", encoding="utf-8")
        (root / "simcase" / "__main__.py").write_text("print('PLANTED')\n", encoding="utf-8")
    outcome = Workspace(roots[0]).call("simcase_example", {"name": "thermal_slab"})
    assert b"PLANTED" not in outcome.stdout and outcome.exit_code == 0
    assert json.loads(outcome.stdout) == examples.EXAMPLES["thermal_slab"]
    assert (outcome.exit_code, outcome.stdout, outcome.stderr) == cli(roots[1], ["example", "thermal_slab"])


# -- C5: refusals and path escapes -----------------------------------------------------------------

@pytest.fixture
def jail(tmp_path):
    """A workspace root next to an outside folder that holds a valid document."""
    root = _populate(tmp_path / "root")
    outside = tmp_path / "outside"
    outside.mkdir()
    shutil.copyfile(EXAMPLES / "thermal_slab.json", outside / "x.json")
    (root / "a").mkdir()
    return root, outside


def _assert_refused(outcome, *words):
    assert outcome.refusal is not None and outcome.refusal.startswith("refused: ")
    assert outcome.argv is None and outcome.exit_code is None and outcome.pid is None   # no process
    assert outcome.is_error and outcome.texts() == [outcome.refusal]
    for word in words:
        assert word in outcome.refusal


@pytest.mark.parametrize("model", ["../outside/x.json", "a/../../outside/x.json", "a/../../../x.json"])
def test_a_model_outside_the_root_is_refused(jail, model):
    root, _ = jail
    _assert_refused(Workspace(root).call("simcase_validate", {"model": model}), "outside the workspace root",
                    str(root))


@pytest.mark.parametrize("model", ["{outside}/x.json", "/etc/passwd", "C:/Windows/win.ini", "C:x.json",
                                   "\\\\server\\share\\x.json", "\\x.json"])
def test_an_absolute_model_is_refused(jail, model):
    root, outside = jail
    _assert_refused(Workspace(root).call("simcase_validate", {"model": model.format(outside=outside)}),
                    "relative", str(root))


def test_a_nul_byte_is_refused(jail):
    _assert_refused(Workspace(jail[0]).call("simcase_validate", {"model": "thermal_slab.json\x00x"}), "NUL")


def test_a_symlink_out_of_the_root_is_refused(jail):
    root, outside = jail
    (root / "link.json").symlink_to(outside / "x.json")
    (root / "linkdir").symlink_to(outside, target_is_directory=True)
    server = Workspace(root)
    _assert_refused(server.call("simcase_validate", {"model": "link.json"}), "outside the workspace root")
    _assert_refused(server.call("simcase_validate", {"model": "linkdir/x.json"}), "outside the workspace root")
    # a symlink that stays inside the root is followed like any path
    (root / "inner.json").symlink_to(root / "thermal_slab.json")
    assert server.call("simcase_validate", {"model": "inner.json"}).exit_code == 0


@pytest.mark.parametrize("out", ["../outside/run", "a/../../outside/run", "{outside}/run", "linkdir/run",
                                 "linkdir"])
def test_an_out_outside_the_root_is_refused(jail, out):
    root, outside = jail
    (root / "linkdir").symlink_to(outside, target_is_directory=True)
    before = tree(outside)
    outcome = Workspace(root).call("simcase_run", {"model": "thermal_slab.json", "out": out.format(outside=outside)})
    _assert_refused(outcome, str(root))
    assert tree(outside) == before


def test_a_default_out_through_a_symlink_is_refused(jail):
    root, outside = jail
    (root / "thermal_slab_results").symlink_to(outside, target_is_directory=True)
    before = tree(outside)
    _assert_refused(Workspace(root).call("simcase_run", {"model": "thermal_slab.json"}), "outside")
    assert tree(outside) == before


def test_the_paths_of_simcase_material_stay_inside(jail):
    root, outside = jail
    server = Workspace(root)
    (root / "links").mkdir()
    (root / "links" / "summary.json").symlink_to(outside / "x.json")
    good = {"result": "cell", "into": "thermal_slab.json", "name": "board", "out": "board.json"}
    before = tree(outside)
    for change in ({"result": "../outside"}, {"result": str(root / "cell")}, {"result": "links"}, {"into": "../x.json"},
                   {"out": "../outside/new.json"}):
        _assert_refused(server.call("simcase_material", {**good, **change}), str(root))
    _assert_refused(server.call("simcase_material", {**good, "result": "thermal_slab.json"}), "is not a folder")
    _assert_refused(server.call("simcase_material", {**good, "name": "a\x00b"}), "NUL")
    assert tree(outside) == before and not (root / "board.json").exists()


def test_other_refusals(jail):
    root, _ = jail
    server = Workspace(root, max_model_bytes=1000)
    (root / "big.json").write_bytes(b" " * 1001)
    refused = {
        ("simcase_validate", '{"model": "missing.json"}'): "does not exist",
        ("simcase_validate", '{"model": "a"}'): "not a file",
        ("simcase_validate", '{"model": "big.json"}'): "1001 bytes; the limit is 1000",
        ("simcase_validate", '{"model": ""}'): "non-empty",
        ("simcase_validate", '{"model": 3}'): "non-empty",
        ("simcase_validate", '{}'): "missing argument(s) model",
        ("simcase_validate", '{"model": "thermal_slab.json", "verbose": true}'): "unknown argument(s) verbose",
        ("simcase_validate", '{"model": "thermal_slab.json", "json": "yes"}'): "json must be true or false",
        ("simcase_run", '{"model": "thermal_slab.json", "out": 1}'): "out must be a string or null",
        ("simcase_example", '{"name": "nope"}'): "unknown example",
        ("simcase_example", '{"name": "--help"}'): "unknown example",
        ("simcase_shell", '{"model": "thermal_slab.json"}'): "unknown tool",
    }
    for (name, arguments), words in refused.items():
        _assert_refused(server.call(name, json.loads(arguments)), words)
    _assert_refused(server.call("simcase_validate", ["thermal_slab.json"]), "object")


# -- C7: limits ------------------------------------------------------------------------------------

def _gone(pid: int) -> bool:
    try:
        os.killpg(pid, 0)
    except ProcessLookupError:
        return True
    return False


def test_a_call_over_its_time_limit_is_stopped(roots):
    server = Workspace(roots[0], run_timeout=0.2)
    start = time.monotonic()
    outcome = server.call("simcase_run", {"model": "thermal_slab.json"})
    elapsed = time.monotonic() - start
    assert outcome.refusal == "refused: simcase run exceeded its time limit of 0.2 s and was stopped"
    assert outcome.is_error and outcome.exit_code is None and outcome.stdout == b""
    assert elapsed < 0.2 + 10
    if os.name != "nt":                      # the process group is gone (on Windows: the child)
        assert _gone(outcome.pid)
    # the other tools keep their own limit
    assert server.call("simcase_validate", {"model": "thermal_slab.json"}).exit_code == 0


def test_output_over_the_cap_is_refused_not_truncated(roots):
    size = len(cli(roots[1], ["example", "soi_strip"])[1])
    outcome = Workspace(roots[0], max_output_bytes=size - 1).call("simcase_example", {"name": "soi_strip"})
    assert outcome.refusal == f"refused: simcase example printed more than {size - 1} bytes on stdout and was stopped"
    assert outcome.stdout == b"" and outcome.texts() == [outcome.refusal] and outcome.is_error
    exact = Workspace(roots[0], max_output_bytes=size).call("simcase_example", {"name": "soi_strip"})
    assert exact.exit_code == 0 and len(exact.stdout) == size


# -- C1, C2: the base install and the missing extra ------------------------------------------------

def _blocked_mcp(tmp_path) -> dict:
    """An environment in which ``import mcp`` fails, as without the extra."""
    fake = tmp_path / "no-mcp" / "mcp"
    fake.mkdir(parents=True)
    (fake / "__init__.py").write_text("raise ImportError('mcp is not installed (test)')\n", encoding="utf-8")
    path = os.pathsep.join(filter(None, [str(fake.parent), os.environ.get("PYTHONPATH")]))
    return dict(os.environ, PYTHONPATH=path)


def _script(name: str) -> str:
    found = shutil.which(name, path=sysconfig.get_path("scripts")) or shutil.which(name)
    assert found, f"the {name} entry point is not installed"
    return found


def test_simcase_imports_without_the_sdk(tmp_path):
    code = ("import sys, simcase, simcase.cli, simcase.mcp_server\n"
            "from simcase.mcp_server import Workspace, tool_specs\n"
            "assert len(tool_specs()) == 9\n"
            "assert not [m for m in sys.modules if m == 'mcp' or m.startswith('mcp.')], sorted(sys.modules)\n"
            "print('ok')\n")
    done = subprocess.run([sys.executable, "-c", code], env=_blocked_mcp(tmp_path), cwd=tmp_path,
                          capture_output=True, text=True, timeout=300)
    assert (done.returncode, done.stdout) == (0, "ok\n"), done.stderr


@pytest.mark.parametrize("how", ["entry point", "module"])
def test_without_the_sdk_the_entry_point_says_how_to_install_it(tmp_path, how):
    command = [_script("simcase-mcp")] if how == "entry point" else [sys.executable, "-m", "simcase.mcp_server"]
    done = subprocess.run(command, env=_blocked_mcp(tmp_path), cwd=tmp_path, capture_output=True, text=True,
                          stdin=subprocess.DEVNULL, timeout=300)
    assert done.returncode == 2 and done.stdout == ""
    assert done.stderr == INSTALL_HINT + "\n"
    assert 'pip install "simcase[mcp]"' in done.stderr


def test_the_base_dependencies_do_not_name_the_sdk():
    from importlib import metadata
    requires = metadata.requires("simcase") or []
    base = [r for r in requires if "extra ==" not in r]
    assert base and not [r for r in base if r.lower().startswith("mcp")]
    extra = [r.replace(" ", "") for r in requires if 'extra=="mcp"' in r.replace(" ", "")]
    assert extra == ['mcp<3,>=2.3;extra=="mcp"'] or extra == ['mcp>=2.3,<3;extra=="mcp"'], extra
    scripts = {e.name: e.value for e in metadata.entry_points(group="console_scripts")
               if e.dist is not None and e.dist.name == "simcase"}
    assert scripts["simcase-mcp"] == "simcase.mcp_server:main"


# -- C3 and C4 over a real stdio session -----------------------------------------------------------

EXPECTED_TOOLS = {
    "simcase_validate": ({"model", "json", "strict"}, ["model"], True),
    "simcase_explain": ({"model", "json"}, ["model"], True),
    "simcase_fix": ({"model", "in_place"}, ["model"], False),
    "simcase_run": ({"model", "out", "strict", "quiet"}, ["model"], False),
    "simcase_example": ({"name"}, ["name"], True),
    "simcase_geometry": ({"model", "component"}, ["model"], True),
    "simcase_derive": ({"result", "requests", "json"}, ["result", "requests"], False),
    "simcase_material": ({"result", "into", "name", "out"}, ["result"], False),
    "simcase_optimize": ({"spec", "out", "strict", "json"}, ["spec"], False),
}


def _session(root: Path, calls):
    """List the tools and make ``calls`` through ``simcase-mcp`` with the SDK's stdio client."""
    import anyio
    from mcp import ClientSession, StdioServerParameters
    from mcp.client.stdio import stdio_client

    async def go():
        params = StdioServerParameters(command=_script("simcase-mcp"), args=["--root", str(root)], cwd=root,
                                       env=dict(os.environ))
        async with stdio_client(params) as (read, write):
            async with ClientSession(read, write) as session:
                await session.initialize()
                listed = await session.list_tools()
                results = [await session.call_tool(name, arguments) for name, arguments in calls]
        return listed, results

    return anyio.run(go)


def test_tool_listing_and_calls_over_stdio(roots):
    calls = [("simcase_validate", {"model": "thermal_slab.json"}),
             ("simcase_example", {"name": "thermal_slab"}),
             ("simcase_validate", {"model": "broken.json"}),
             ("simcase_validate", {"model": "../x.json"})]
    listed, results = _session(roots[0], calls)
    tools = {tool.name: tool for tool in listed.tools}
    assert set(tools) == set(EXPECTED_TOOLS) and len(listed.tools) == 9
    for name, (properties, required, read_only) in EXPECTED_TOOLS.items():
        schema = tools[name].input_schema
        assert set(schema["properties"]) == properties, name
        assert schema["required"] == required and schema["additionalProperties"] is False, name
        assert tools[name].annotations.read_only_hint is read_only, name
        assert tools[name].annotations.open_world_hint is False, name
    assert tools["simcase_example"].input_schema["properties"]["name"]["enum"] == sorted(examples.EXAMPLES)
    for (name, arguments), result, argv in zip(calls[:3], results, (["validate", "thermal_slab.json"],
                                                                     ["example", "thermal_slab"],
                                                                     ["validate", "broken.json"])):
        code, out, err = cli(roots[1], argv)
        assert [c.text for c in result.content] == [out.decode("utf-8")] + ([err.decode("utf-8")] if err else [])
        assert result.structured_content["exit_code"] == code
        assert result.structured_content["stdout"].encode("utf-8") == out
        assert result.structured_content["stderr"].encode("utf-8") == err
        assert result.is_error == (code != 0)
    refused = results[3]
    assert refused.is_error and refused.content[0].text.startswith("refused: ")
    assert "outside the workspace root" in refused.content[0].text
