# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio CAD worker, ``openphysics-cad-worker``, as built by tools/studio_cad/build.py from SolidCraft
v0.55.0 and shipped in this platform wheel.

``executable()`` is the path of the bundled executable; simcase's CAD replay finds it there when
``OPENPHYSICS_CAD_WORKER`` is not set. The console script ``openphysics-cad-worker`` runs it with the same
arguments and standard streams. The executable's third-party notices are ``THIRD_PARTY_NOTICES`` beside this
file (also ``openphysics-cad-worker --notices``)."""
import os
import subprocess
import sys
from pathlib import Path

#: the OpenPhysics release this wheel belongs to (tools/check_release_version.py keeps it in lockstep)
__version__ = "0.0.2"

#: the SolidCraft revision the executable was built from (its replies carry it as ``kernel_commit``)
SOLIDCRAFT_REVISION = "021f71592a29056834e713a49926b41980b15825"

_HERE = Path(__file__).resolve().parent


def executable() -> Path:
    """The bundled worker executable."""
    name = "openphysics-cad-worker.exe" if os.name == "nt" else "openphysics-cad-worker"
    path = _HERE / "bin" / name
    if not path.is_file():
        raise FileNotFoundError(f"the wheel's worker executable is missing: {path}")
    return path


def main() -> int:
    """``openphysics-cad-worker``: the bundled executable with this process's arguments and streams."""
    return subprocess.call([str(executable()), *sys.argv[1:]])
