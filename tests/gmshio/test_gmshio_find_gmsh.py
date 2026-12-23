# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Which Gmsh gmshio starts, and that the command it starts can run.

The ``gmsh`` PyPI wheel (4.15.2, measured from the RECORD of its manylinux_2_24_x86_64,
macosx_10_15_x86_64, macosx_12_0_arm64 and win_amd64 wheels) ships no Gmsh program: it
installs the module ``gmsh.py``, the shared library, and a launcher script
``<scripts>/gmsh`` (``#!/usr/bin/env python``, which imports ``gmsh`` and calls
``gmsh.initialize(sys.argv, run=True)``); the Windows wheel adds ``gmsh.bat``
(``python "%~f0\\..\\gmsh" %*``). Both launchers start whichever ``python`` PATH gives.
Before, when neither ``GMSH_EXECUTABLE`` nor PATH gave Gmsh, gmshio ran the launcher
next to ``sys.executable`` as a program: on Linux with a virtual environment that is
not on PATH it failed with ``ModuleNotFoundError: No module named 'gmsh'`` (measured,
Gmsh 4.15.2, Python 3.12), and ``gmsh_version`` returned that line as the version; on
Windows the launcher has no extension, which CreateProcess cannot start. Now the wheel
is run by this interpreter, ``[sys.executable, -P, -c, <the launcher's code>]``.

The cases marked ``needs_gmsh_module`` run real Gmsh from the wheel; the others use
stand-ins and run everywhere.
"""

import importlib.util
import json
import os
import re
import shutil
import stat
import sys
import tempfile
from pathlib import Path

import pytest

import gmshio
from gmshio import run as gmsh_run
from gmshio import find_gmsh, generate, gmsh_command, gmsh_version

needs_gmsh_module = pytest.mark.skipif(importlib.util.find_spec("gmsh") is None,
                                       reason="the gmsh PyPI wheel is not installed in this Python")

RECTANGLE = ('SetFactory("OpenCASCADE");\nRectangle(1) = {0, 0, 0, 1, 1};\n'
             'Physical Surface("영역") = {1};\nPhysical Curve("bord") = {1, 2, 3, 4};\n')


def _program(folder, name, python_code):
    """An executable ``name`` in ``folder`` that runs ``python_code`` with this Python."""
    folder.mkdir(parents=True, exist_ok=True)
    code = folder / (name + "_code.py")
    code.write_text(python_code, encoding="utf-8")
    if os.name == "nt":
        path = folder / (name + ".bat")
        # %~dp0 is the .bat's own folder: the code page that cmd.exe reads a .bat in may
        # not hold the characters of tmp_path (installed-gmsh puts it under "사용자 é")
        path.write_bytes(f'@"{sys.executable}" "%~dp0{code.name}" %*\r\n'.encode("mbcs"))
    else:
        path = folder / name
        path.write_bytes(f'#!/bin/sh\nexec "{sys.executable}" "{code}" "$@"\n'.encode())
        path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    return path


@pytest.fixture
def wrong_python_on_path(tmp_path, monkeypatch):
    """PATH holds no gmsh and a ``python`` that is not this one and has no gmsh module."""
    folder = tmp_path / "wrong-python"
    _program(folder, "python", "import sys\nsys.stderr.write('wrong python\\n')\nsys.exit(3)\n")
    entries = [str(folder)]
    if os.name == "nt":  # cmd.exe and the system DLLs
        entries.append(os.path.join(os.environ.get("SystemRoot", r"C:\Windows"), "System32"))
    monkeypatch.setenv("PATH", os.pathsep.join(entries))
    monkeypatch.delenv("GMSH_EXECUTABLE", raising=False)
    assert shutil.which("gmsh") is None
    return folder


# -- the order: GMSH_EXECUTABLE, PATH, the wheel ---------------------------------

def test_gmsh_executable_comes_first(tmp_path, monkeypatch):
    on_path = _program(tmp_path / "path", "gmsh", "")
    chosen = _program(tmp_path / "env", "my-gmsh", "")
    monkeypatch.setenv("PATH", str(on_path.parent))
    monkeypatch.setenv("GMSH_EXECUTABLE", str(chosen))
    assert find_gmsh() == str(chosen)
    assert gmsh_command() == [str(chosen)]


def test_gmsh_on_path_comes_before_the_wheel(tmp_path, monkeypatch):
    on_path = _program(tmp_path / "path", "gmsh", "")
    monkeypatch.setenv("PATH", str(on_path.parent))
    monkeypatch.delenv("GMSH_EXECUTABLE", raising=False)
    monkeypatch.setattr(gmsh_run, "_gmsh_module", lambda: "/somewhere/gmsh.py")
    found = shutil.which("gmsh")
    assert found is not None and Path(found).parent == on_path.parent
    assert find_gmsh() == found
    assert gmsh_command() == [found]


def test_a_gmsh_executable_that_does_not_exist_is_skipped(tmp_path, monkeypatch, wrong_python_on_path):
    monkeypatch.setenv("GMSH_EXECUTABLE", str(tmp_path / "missing"))
    monkeypatch.setattr(gmsh_run, "_gmsh_module", lambda: None)
    assert find_gmsh() is None
    assert gmsh_command() is None


def test_nothing_found(monkeypatch, wrong_python_on_path):
    monkeypatch.setattr(gmsh_run, "_gmsh_module", lambda: None)
    assert find_gmsh() is None
    assert gmsh_command() is None
    with pytest.raises(gmshio.GmshNotFound):
        generate(RECTANGLE, 2)


# -- the wheel, without real Gmsh ------------------------------------------------

def test_the_wheel_runs_with_this_interpreter(monkeypatch, wrong_python_on_path):
    monkeypatch.setattr(gmsh_run, "_gmsh_module", lambda: "/somewhere/gmsh.py")
    command = gmsh_command()
    assert command[0] == sys.executable
    assert command[-2] == "-c"
    assert "-P" in command or "-I" in command
    assert "import sys, gmsh" in command[-1] and "gmsh.initialize(sys.argv, run=True)" in command[-1]


def test_find_gmsh_names_the_launcher_that_cmd_can_start(tmp_path, monkeypatch, wrong_python_on_path):
    # The wheel's launchers, as its RECORD lays them out in <scripts>/.
    scripts = tmp_path / "scripts"
    scripts.mkdir()
    (scripts / "gmsh").write_text("#!/usr/bin/env python\n", encoding="utf-8")
    monkeypatch.setattr(gmsh_run, "_script_dirs", lambda: [scripts])
    monkeypatch.setattr(gmsh_run, "_gmsh_module", lambda: str(tmp_path / "gmsh.py"))
    if os.name == "nt":
        # gmsh without an extension cannot be started by CreateProcess: not a launcher here
        assert find_gmsh() == str(tmp_path / "gmsh.py")
        (scripts / "gmsh.bat").write_text("@echo off\n", encoding="utf-8")
        assert find_gmsh() == str(scripts / "gmsh.bat")
    else:
        assert find_gmsh() == str(scripts / "gmsh")
    (scripts / "gmsh").unlink()
    (scripts / "gmsh.bat").unlink(missing_ok=True)
    assert find_gmsh() == str(tmp_path / "gmsh.py")


def test_the_wheel_command_passes_every_argument_unchanged(tmp_path, monkeypatch, wrong_python_on_path):
    # A stand-in gmsh module that reports what gmsh.initialize was given.
    module = tmp_path / "stand-in"
    module.mkdir()
    (module / "gmsh.py").write_text(
        "import json, sys\n"
        "def initialize(argv, run=False):\n"
        "    print(json.dumps({'argv': list(argv), 'run': run, 'python': sys.executable}))\n"
        "def finalize():\n"
        "    pass\n", encoding="utf-8")
    monkeypatch.syspath_prepend(str(module))
    # The child gets the stand-in's folder from its -c code, not from PYTHONPATH, which an
    # isolated (-I) run ignores: the installed-package runs allow no skip.
    monkeypatch.setattr(gmsh_run, "_WHEEL_LAUNCH",
                        f"import sys; sys.path.insert(0, {str(module)!r}); " + gmsh_run._WHEEL_LAUNCH)
    monkeypatch.delitem(sys.modules, "gmsh", raising=False)
    assert gmsh_run._gmsh_module() == str(module / "gmsh.py")
    args = ["-2", str(tmp_path / "공동 é" / "model.geo"), "-o", "a b.msh", "-v", "0"]
    proc = gmsh_run._run([*gmsh_command(), *args])
    assert proc.returncode == 0, proc.stderr
    seen = json.loads(proc.stdout)
    assert seen["argv"][1:] == args
    assert seen["run"] is True
    assert os.path.samefile(seen["python"], sys.executable)


# -- gmsh_version ----------------------------------------------------------------

def test_gmsh_version_raises_when_gmsh_fails(tmp_path, monkeypatch):
    failing = _program(tmp_path, "gmsh-fails",
                       "import sys\nsys.stderr.write('ModuleNotFoundError: boom\\n')\nsys.exit(1)\n")
    monkeypatch.setenv("GMSH_EXECUTABLE", str(failing))
    with pytest.raises(RuntimeError, match=r"(?s)gmsh_version: .*exited with status 1.*boom"):
        gmsh_version()


def test_gmsh_version_returns_the_last_line(tmp_path, monkeypatch):
    fine = _program(tmp_path, "gmsh-ok", "import sys\nsys.stderr.write('Info: x\\n4.15.2\\n')\n")
    monkeypatch.setenv("GMSH_EXECUTABLE", str(fine))
    assert gmsh_version() == "4.15.2"


# -- the wheel with real Gmsh ------------------------------------------------------

@needs_gmsh_module
def test_the_wheel_runs_when_its_folder_is_not_on_path(tmp_path, monkeypatch, wrong_python_on_path):
    # Linux before: ModuleNotFoundError from the wrong python; Windows before: the launcher
    # without an extension, which CreateProcess cannot start.
    assert gmsh_command()[0] == sys.executable
    assert re.fullmatch(r"\d+\.\d+\.\d+", gmsh_version())
    mesh = generate(RECTANGLE, 2, clmax=0.5)
    assert sorted(mesh.physical_names.values()) == ["bord", "영역"]


@needs_gmsh_module
def test_the_wheel_meshes_in_folders_with_non_ascii_names(tmp_path, monkeypatch, wrong_python_on_path):
    # A temporary folder under a user name that is not ASCII, as %TEMP% is on Windows for
    # such a user; the .geo given by path and the .msh written there too.
    temp = tmp_path / "사용자 é" / "Temp"
    temp.mkdir(parents=True)
    monkeypatch.setattr(tempfile, "tempdir", str(temp))
    mesh = generate(RECTANGLE, 2, clmax=0.5)
    assert sorted(mesh.physical_names.values()) == ["bord", "영역"]
    assert list(temp.iterdir()) == []
    script = temp / "모델.geo"
    script.write_bytes(RECTANGLE.encode("utf-8"))
    out = temp / "격자 m.msh"
    again = generate(script, 2, clmax=0.5, out=out)
    # Gmsh writes the .msh in text mode: CRLF on Windows (measured, gmsh 4.15.2 wheel)
    assert out.read_bytes().startswith("$MeshFormat\n4.1 0 8\n".replace("\n", os.linesep).encode())
    assert again.physical_names == mesh.physical_names
    assert (again.points == mesh.points).all()


def test_a_script_that_does_not_exist_is_named(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr("gmshio.run.gmsh_command", lambda: ["gmsh"])
    with pytest.raises(FileNotFoundError, match="no file 'bracket.geo' in "):
        generate("bracket.geo", dim=3)
