# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Drive the Gmsh executable as a separate process.

Gmsh is GPL-licensed. This package never links against it or imports its
Python API; it writes a ``.geo`` script, invokes the ``gmsh`` command-line
program, and reads the resulting ``.msh`` file. That keeps the solver code
that uses this package free to choose its own license.

Gmsh is found from, in order: the ``GMSH_EXECUTABLE`` environment variable,
``gmsh`` on PATH, and the ``gmsh`` PyPI wheel if this Python has it installed
(``gmsh_command``). The wheel ships no Gmsh program, only the ``gmsh`` module, its
shared library and a launcher script that starts whichever ``python`` PATH gives
(``gmsh``, plus ``gmsh.bat`` on Windows; gmsh 4.15.2). gmshio therefore runs the
wheel with this interpreter, ``python -P -c "import sys, gmsh;
gmsh.initialize(sys.argv, run=True); gmsh.finalize()"`` (the launcher's own
code), in a separate process: gmshio itself still never imports ``gmsh``.

A ``gmsh`` on PATH that is such a launcher (another environment's ``bin`` or
``Scripts`` on PATH) would start PATH's ``python``, which may lack the module.
gmshio recognises the launcher by its text and runs it with the Python beside it
instead, or, with no Python there, runs this interpreter's wheel when it has one.

Text crosses the process boundary as UTF-8 whatever the locale: the ``.geo``
script is written as UTF-8, the ``.msh`` is read as UTF-8 (``read_msh``), and
Gmsh's messages are decoded as UTF-8. Gmsh copies the bytes of each physical
name from the script into the ``.msh`` unchanged (Gmsh 4.15.2, measured under
UTF-8, ASCII and cp1252 locales on Linux), so a name that is not ASCII comes
back as written even where the locale encoding is not UTF-8, as with the code
pages Windows uses. A ``.geo`` file passed by path is given to Gmsh as it is:
save it as UTF-8 for its names to read back.
"""

from __future__ import annotations

import importlib.util
import os
import shutil
import subprocess
import sys
import sysconfig
import tempfile
from pathlib import Path

from .mesh import Mesh
from .msh import read_msh


class GmshNotFound(RuntimeError):
    pass


def _run(cmd: list[str]) -> subprocess.CompletedProcess:
    """Run Gmsh and decode what it prints as UTF-8, whatever the locale.

    ``errors="backslashreplace"`` keeps a byte that does not decode visible as
    ``\\xNN`` instead of raising: Gmsh's syntax errors quote the byte at which
    parsing stopped, which can be the first byte of a multi-byte UTF-8 character
    (``syntax error (\\xc3)`` for ``é``), and an exception there would hide
    Gmsh's own message.
    """
    return subprocess.run(cmd, capture_output=True, encoding="utf-8", errors="backslashreplace")


#: What the wheel's launcher script runs (gmsh 4.15.2, ``<scripts>/gmsh``).
_WHEEL_LAUNCH = "import sys, gmsh; gmsh.initialize(sys.argv, run=True); gmsh.finalize()"


#: What ``gmsh.bat`` runs (gmsh 4.15.2 win_amd64 wheel, after ``@echo off``).
_WHEEL_BAT_LINE = 'python "%~f0\\..\\gmsh" %*'


def _gmsh_executable() -> str | None:
    """``GMSH_EXECUTABLE`` if it names an existing path, else None."""
    env = os.environ.get("GMSH_EXECUTABLE")
    if env and Path(env).exists():
        return env
    return None


def _executable() -> str | None:
    """``GMSH_EXECUTABLE`` if it names an existing path, else ``gmsh`` on PATH, else None."""
    return _gmsh_executable() or shutil.which("gmsh")


def _head(path: Path) -> str | None:
    """The first 4 KiB of a file as text (Latin-1, so any byte decodes), or None."""
    try:
        with open(path, "rb") as f:
            return f.read(4096).decode("latin-1")
    except OSError:
        return None


def _launcher_script(path: str) -> Path | None:
    """If ``path`` is the ``gmsh`` wheel's launcher, the Python script it runs, else None.

    The script is ``#!/usr/bin/env python``, then ``import gmsh`` and the
    ``gmsh.initialize(sys.argv, run=True)`` of ``_WHEEL_LAUNCH``; ``gmsh.bat`` holds
    ``@echo off`` and ``python "%~f0\\..\\gmsh" %*``, which runs the script beside it.
    Line endings may be LF or CRLF. Anything else, a Gmsh program included, is None.
    """
    path = Path(path)
    text = _head(path)
    if text is None:
        return None
    if path.suffix.lower() in (".bat", ".cmd"):
        lines = [line.strip() for line in text.splitlines() if line.strip()]
        if lines[:1] and lines[0].lower() == "@echo off":
            lines = lines[1:]
        if lines != [_WHEEL_BAT_LINE]:
            return None
        path = path.parent / "gmsh"
        text = _head(path)
        if text is None:
            return None
    lines = [line.strip() for line in text.splitlines()]
    if not (lines and lines[0].startswith("#!") and "python" in lines[0]):
        return None
    if "import gmsh" not in lines or "gmsh.initialize(sys.argv, run=True)" not in lines:
        return None
    return path


def _python_beside(script: Path) -> str | None:
    """The Python installed with a launcher script: in its folder, or for a Windows
    ``Scripts`` folder, the one above it. None if there is none."""
    folders = [script.parent]
    try:
        resolved = script.resolve().parent
    except OSError:
        resolved = script.parent
    if resolved != script.parent:
        folders.append(resolved)
    for folder in folders:
        if os.name == "nt":
            candidates = [folder / "python.exe"]
            if folder.name.lower() == "scripts":
                candidates.append(folder.parent / "python.exe")
        else:
            candidates = [folder / "python", folder / "python3"]
        for candidate in candidates:
            if candidate.is_file():
                return str(candidate)
    return None


def _gmsh_module() -> str | None:
    """Where this Python would import the ``gmsh`` module from, without importing it."""
    if not sys.executable:
        return None
    try:
        spec = importlib.util.find_spec("gmsh")
    except (ImportError, ValueError):
        return None
    if spec is None:
        return None
    return spec.origin or "gmsh"


def _script_dirs() -> list[Path]:
    """Folders where pip puts this Python's scripts, the wheel's launchers among them."""
    folders = []
    for scheme in (None, f"{os.name}_user"):
        try:
            path = sysconfig.get_path("scripts", scheme) if scheme else sysconfig.get_path("scripts")
        except KeyError:
            continue
        if path:
            folders.append(Path(path))
    folders.append(Path(sys.executable).parent)
    return folders


def _wheel_launcher() -> str | None:
    """The wheel's launcher this Python's pip installed, in a form the OS can start."""
    # CreateProcess starts .exe and, through cmd.exe, .bat; not the extension-less script.
    names = ("gmsh.exe", "gmsh.bat") if os.name == "nt" else ("gmsh",)
    for folder in _script_dirs():
        for name in names:
            if (folder / name).is_file():
                return str(folder / name)
    return None


def _interpreter_flags() -> list[str]:
    """Flags that give the child Python the import path this one has.

    ``-P`` keeps the working directory off ``sys.path``; an isolated parent (``-I``)
    starts an isolated child, so that the child imports the ``gmsh`` found here.
    """
    if sys.flags.isolated:
        return ["-I"]
    flags = ["-P"]
    if sys.flags.ignore_environment:
        flags.append("-E")
    if sys.flags.no_user_site:
        flags.append("-s")
    return flags


def _wheel_command() -> list[str]:
    return [sys.executable, *_interpreter_flags(), "-c", _WHEEL_LAUNCH]


def gmsh_command() -> list[str] | None:
    """The command that starts Gmsh, as the first items of a ``subprocess`` argv, or None.

    ``[GMSH_EXECUTABLE]`` if that names an existing path, else ``[gmsh on PATH]``, else,
    when this Python has the ``gmsh`` PyPI wheel, this interpreter running the wheel's
    launcher code: ``[sys.executable, "-P", "-c", ...]``. Append Gmsh's own arguments.

    A ``gmsh`` on PATH that is the wheel's launcher (``gmsh``, or ``gmsh.bat`` on
    Windows) starts whichever ``python`` PATH gives. It is run instead with the Python
    beside it, ``[<its folder>/python, <its folder>/gmsh]`` (Windows: ``Scripts\\python.exe``
    or the ``python.exe`` above ``Scripts``); with no Python there, by this interpreter
    when it has the wheel; otherwise as it is.
    """
    env = _gmsh_executable()
    if env is not None:
        return [env]
    exe = shutil.which("gmsh")
    if exe is not None:
        script = _launcher_script(exe)
        if script is not None:
            python = _python_beside(script)
            if python is not None:
                return [python, str(script)]
            if _gmsh_module() is not None:
                return _wheel_command()
        return [exe]
    if _gmsh_module() is not None:
        return _wheel_command()
    return None


def find_gmsh() -> str | None:
    """Where Gmsh comes from, or None when there is none.

    The ``GMSH_EXECUTABLE`` path or ``gmsh`` on PATH, which are programs. For the
    ``gmsh`` PyPI wheel it names the launcher this Python's pip installed (``gmsh``;
    ``gmsh.exe`` or ``gmsh.bat`` on Windows), else the ``gmsh`` module's file. A
    launcher starts whichever ``python`` PATH gives, which may not have the module:
    to run Gmsh, use ``gmsh_command()``, which ``generate`` and ``gmsh_version`` use.
    """
    exe = _executable()
    if exe is not None:
        return exe
    module = _gmsh_module()
    if module is None:
        return None
    return _wheel_launcher() or module


def _failure(proc: subprocess.CompletedProcess) -> str:
    """Gmsh's output, with a hint when the Python that a launcher started lacked the module."""
    text = proc.stdout + proc.stderr
    if "No module named 'gmsh'" in text:
        text += ("\ngmshio: the command started a Python without the gmsh module, as a gmsh "
                 "wheel launcher does when the python it finds on PATH lacks the wheel. Put "
                 "the environment that has the wheel first on PATH, install the wheel in this "
                 "Python, or set GMSH_EXECUTABLE to a Gmsh program.\n")
    return text


def gmsh_version() -> str | None:
    """Gmsh's version (the last line it prints for ``-version``), or None without Gmsh."""
    command = gmsh_command()
    if command is None:
        return None
    out = _run([*command, "-version"])
    lines = (out.stdout + out.stderr).strip().splitlines()
    if out.returncode != 0 or not lines:
        raise RuntimeError(f"gmsh_version: {command!r} -version exited with status "
                           f"{out.returncode}:\n" + _failure(out))
    return lines[-1]


def generate(geo: str | Path, dim: int, *, out: str | Path | None = None,
             clmax: float | None = None, clmin: float | None = None,
             order: int = 1, algorithm: int | None = None,
             extra_args: tuple[str, ...] = (), verbosity: int = 1,
             keep_geo: bool = False) -> Mesh:
    """Mesh a ``.geo`` script (path or literal text) with Gmsh and read it back.

    Parameters
    ----------
    geo : path to a .geo file, or the script text itself
    dim : 1, 2 or 3 — highest dimension to mesh
    out : where to write the .msh (default: temporary file, removed afterwards)
    clmax, clmin : global characteristic-length bounds (``-clmax``/``-clmin``)
    order : element order (1 = linear, 2 = quadratic)
    algorithm : Gmsh 2D/3D algorithm id (``-algo``), e.g. 6 = Frontal-Delaunay
    extra_args : any further command-line flags
    verbosity : Gmsh ``-v`` level; 0 silences it
    """
    command = gmsh_command()
    if command is None:
        raise GmshNotFound("gmsh executable not found; install Gmsh (https://gmsh.info) "
                           "or `pip install \"gmsh<5\"`, or set GMSH_EXECUTABLE")
    if dim not in (1, 2, 3):
        raise ValueError("dim must be 1, 2 or 3")
    geo_path = Path(geo) if _looks_like_path(geo) else None
    if geo_path is not None and not geo_path.is_file():        # Gmsh would write an empty mesh for it
        raise FileNotFoundError(f"no file {str(geo_path)!r} in {Path.cwd()}")

    tmpdir = tempfile.mkdtemp(prefix="gmshio_")
    try:
        if geo_path is None:
            geo_path = Path(tmpdir) / "model.geo"
            geo_path.write_text(str(geo), encoding="utf-8")
        msh_path = Path(out) if out is not None else Path(tmpdir) / "model.msh"

        cmd = [*command, f"-{dim}", str(geo_path), "-format", "msh41", "-o", str(msh_path),
               "-order", str(order), "-v", str(verbosity)]
        if clmax is not None:
            cmd += ["-clmax", repr(float(clmax))]
        if clmin is not None:
            cmd += ["-clmin", repr(float(clmin))]
        if algorithm is not None:
            cmd += ["-algo", str(algorithm)]
        cmd += list(extra_args)

        proc = _run(cmd)
        if proc.returncode != 0 or not msh_path.exists():
            raise RuntimeError("gmsh failed:\n" + _failure(proc))
        mesh = read_msh(msh_path)
        if keep_geo and out is not None and geo_path.parent == Path(tmpdir):
            shutil.copy(geo_path, Path(out).with_suffix(".geo"))
        return mesh
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)


def _looks_like_path(geo: str | Path) -> bool:
    if isinstance(geo, Path):
        return True
    s = str(geo)
    if "\n" in s or ";" in s:
        return False
    return s.lower().endswith(".geo") or Path(s).exists()      # no script text is one line ending so
