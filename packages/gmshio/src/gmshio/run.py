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


def _executable() -> str | None:
    """``GMSH_EXECUTABLE`` if it names an existing path, else ``gmsh`` on PATH, else None."""
    env = os.environ.get("GMSH_EXECUTABLE")
    if env and Path(env).exists():
        return env
    return shutil.which("gmsh")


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


def gmsh_command() -> list[str] | None:
    """The command that starts Gmsh, as the first items of a ``subprocess`` argv, or None.

    ``[GMSH_EXECUTABLE]`` if that names an existing path, else ``[gmsh on PATH]``, else,
    when this Python has the ``gmsh`` PyPI wheel, this interpreter running the wheel's
    launcher code: ``[sys.executable, "-P", "-c", ...]``. Append Gmsh's own arguments.
    """
    exe = _executable()
    if exe is not None:
        return [exe]
    if _gmsh_module() is not None:
        return [sys.executable, *_interpreter_flags(), "-c", _WHEEL_LAUNCH]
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


def gmsh_version() -> str | None:
    """Gmsh's version (the last line it prints for ``-version``), or None without Gmsh."""
    command = gmsh_command()
    if command is None:
        return None
    out = _run([*command, "-version"])
    lines = (out.stdout + out.stderr).strip().splitlines()
    if out.returncode != 0 or not lines:
        raise RuntimeError(f"gmsh_version: {command!r} -version exited with status "
                           f"{out.returncode}:\n" + out.stdout + out.stderr)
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
                           "or `pip install gmsh`, or set GMSH_EXECUTABLE")
    if dim not in (1, 2, 3):
        raise ValueError("dim must be 1, 2 or 3")

    tmpdir = tempfile.mkdtemp(prefix="gmshio_")
    try:
        geo_path = Path(geo) if _looks_like_path(geo) else None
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
            raise RuntimeError("gmsh failed:\n" + proc.stdout + proc.stderr)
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
    return Path(s).exists()
