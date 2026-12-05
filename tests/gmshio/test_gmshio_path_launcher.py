# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""A ``gmsh`` on PATH that is the ``gmsh`` wheel's launcher.

The wheel (gmsh 4.15.2; text read from its manylinux and win_amd64 wheels) installs
``<scripts>/gmsh``, ``#!/usr/bin/env python`` plus ``import gmsh`` and
``gmsh.initialize(sys.argv, run=True)``, and on Windows ``gmsh.bat``,
``@echo off`` and ``python "%~f0\\..\\gmsh" %*``. Both start whichever ``python``
PATH gives. Before, ``gmsh_command()`` returned such a launcher as it was: with
another environment's ``bin`` on PATH behind a ``python`` without the module,
``gmsh_version()`` raised ``RuntimeError`` with ``ModuleNotFoundError: No module
named 'gmsh'``, even when the running Python had the wheel (measured on Linux,
gmsh 4.15.2, Python 3.13). Now the launcher runs with the Python beside it; with
none there, this interpreter's wheel runs; otherwise the launcher runs as it is
and a failure for want of the module says what to do.

These cases use a stand-in ``gmsh`` module, not real Gmsh, and run everywhere,
also under ``python -I``.
"""

import json
import os
import shutil
import stat
import sys
import venv
from pathlib import Path

import pytest

from gmshio import run as gmsh_run
from gmshio import find_gmsh, gmsh_command, gmsh_version

#: The wheel's launchers, byte for byte (gmsh 4.15.2).
LAUNCHER = ("#!/usr/bin/env python\n\nimport sys\nimport gmsh\n\n"
            "gmsh.initialize(sys.argv, run=True)\ngmsh.finalize()\n")
LAUNCHER_BAT = '@echo off\npython "%~f0\\..\\gmsh" %*\n'

#: Imported by the launcher from its own folder (``sys.path[0]``): reports what it got.
STAND_IN = ("import json, sys\n"
            "def initialize(argv, run=False):\n"
            "    print(json.dumps({'argv': list(argv), 'run': run, 'python': sys.executable}))\n"
            "def finalize():\n"
            "    pass\n")

SCRIPTS = "Scripts" if os.name == "nt" else "bin"


def _write(path, text, newline):
    path.write_bytes(text.replace("\n", newline).encode("ascii"))


def _launchers(folder, newline="\n"):
    """The wheel's launchers in ``folder``, as pip installs them; returns the one PATH finds."""
    folder.mkdir(parents=True, exist_ok=True)
    script = folder / "gmsh"
    _write(script, LAUNCHER, newline)
    script.chmod(script.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    if os.name == "nt":
        _write(folder / "gmsh.bat", LAUNCHER_BAT, newline)
    (folder / "gmsh.py").write_text(STAND_IN, encoding="utf-8")
    return script


@pytest.fixture(scope="module")
def other_env(tmp_path_factory):
    """Another virtual environment: a Python without the gmsh module, in ``bin``/``Scripts``."""
    root = tmp_path_factory.mktemp("other-env")
    venv.create(root, with_pip=False, symlinks=os.name != "nt")
    python = root / SCRIPTS / ("python.exe" if os.name == "nt" else "python")
    assert python.is_file()
    return root


@pytest.fixture
def path_without_python(tmp_path, monkeypatch):
    """PATH entries that hold no ``python`` and no ``gmsh``, to put a launcher folder after."""
    folder = tmp_path / "empty"
    folder.mkdir()
    entries = [str(folder)]
    if os.name == "nt":  # cmd.exe and the system DLLs
        entries.append(os.path.join(os.environ.get("SystemRoot", r"C:\Windows"), "System32"))
    monkeypatch.delenv("GMSH_EXECUTABLE", raising=False)
    return entries


def _set_path(monkeypatch, entries):
    monkeypatch.setenv("PATH", os.pathsep.join(str(e) for e in entries))


@pytest.mark.parametrize("newline", ["\n", "\r\n"], ids=["LF", "CRLF"])
def test_a_launcher_on_path_runs_with_the_python_beside_it(other_env, path_without_python,
                                                          monkeypatch, newline):
    scripts = other_env / SCRIPTS
    script = _launchers(scripts, newline)
    _set_path(monkeypatch, [*path_without_python, scripts])
    found = shutil.which("gmsh")
    assert found is not None and Path(found).parent == scripts
    assert find_gmsh() == found  # unchanged: where Gmsh comes from
    command = gmsh_command()
    assert command == [str(scripts / ("python.exe" if os.name == "nt" else "python")), str(script)]
    args = ["-2", "model é.geo", "-o", "a b.msh"]
    proc = gmsh_run._run([*command, *args])
    assert proc.returncode == 0, proc.stdout + proc.stderr
    seen = json.loads(proc.stdout)
    assert seen["argv"][1:] == args
    assert seen["run"] is True
    assert Path(seen["python"]).parent == scripts


def test_with_no_python_beside_it_this_interpreters_wheel_runs(tmp_path, path_without_python,
                                                               monkeypatch):
    folder = tmp_path / "user-scripts"  # as ``pip install --user`` puts it in ~/.local/bin
    _launchers(folder)
    _set_path(monkeypatch, [*path_without_python, folder])
    monkeypatch.setattr(gmsh_run, "_gmsh_module", lambda: "/somewhere/gmsh.py")
    command = gmsh_command()
    assert command[0] == sys.executable
    assert command[-2:] == ["-c", gmsh_run._WHEEL_LAUNCH]


def test_with_no_python_beside_it_and_no_wheel_here_it_runs_as_it_is(tmp_path, path_without_python,
                                                                     monkeypatch):
    folder = tmp_path / "user-scripts"
    _launchers(folder)
    _set_path(monkeypatch, [*path_without_python, folder])
    monkeypatch.setattr(gmsh_run, "_gmsh_module", lambda: None)
    assert gmsh_command() == [shutil.which("gmsh")]


def test_gmsh_executable_naming_a_launcher_is_run_as_it_is(other_env, path_without_python,
                                                          monkeypatch):
    script = _launchers(other_env / SCRIPTS)
    _set_path(monkeypatch, path_without_python)
    monkeypatch.setenv("GMSH_EXECUTABLE", str(script))
    assert gmsh_command() == [str(script)]


@pytest.mark.parametrize("text", [
    "#!/bin/sh\nexec gmsh-real \"$@\"\n",
    "#!/usr/bin/env python\nimport sys\nprint('not the launcher')\n",
    "\x7fELF\x02\x01\x01\x00 not a script",
], ids=["shell-script", "other-python-script", "program"])
def test_other_programs_are_not_launchers(tmp_path, text):
    path = tmp_path / "gmsh"
    path.write_bytes(text.encode("latin-1"))
    assert gmsh_run._launcher_script(str(path)) is None


@pytest.mark.parametrize("newline", ["\n", "\r\n"], ids=["LF", "CRLF"])
def test_the_bat_launcher_names_the_script_beside_it(tmp_path, newline):
    _launchers(tmp_path)
    bat = tmp_path / "gmsh.bat"
    _write(bat, LAUNCHER_BAT, newline)
    assert gmsh_run._launcher_script(str(bat)) == tmp_path / "gmsh"
    _write(bat, '@echo off\n"C:\\Gmsh\\gmsh.exe" %*\n', newline)
    assert gmsh_run._launcher_script(str(bat)) is None


def test_a_python_without_the_module_gets_a_hint(tmp_path, monkeypatch):
    failing = tmp_path / "failing_code.py"
    failing.write_text("import sys\nsys.stderr.write(\"ModuleNotFoundError: No module named "
                       "'gmsh'\\n\")\nsys.exit(1)\n", encoding="utf-8")
    monkeypatch.setattr(gmsh_run, "gmsh_command", lambda: [sys.executable, str(failing)])
    with pytest.raises(RuntimeError) as info:
        gmsh_version()
    message = str(info.value)
    assert "No module named 'gmsh'" in message
    assert "first on PATH" in message and "GMSH_EXECUTABLE" in message
