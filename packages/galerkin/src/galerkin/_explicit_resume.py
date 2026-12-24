# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Private: the resume file of a long explicit-dynamics run (galerkin.explicit_dynamics3d._solve, _checkpoint=).

The integrator writes its whole loop state at a checked state, at most every given number of seconds of wall time,
and a later call with the same file resumes from there. The resumed run is bit-identical to an uninterrupted one.

The file is only for the same version and machine: it carries a signature of every source file of the galerkin
package, Python, NumPy, SciPy, the machine, the OpenBLAS kernel setting and the run's mesh and inputs, and a file whose
signature differs is refused. The loads, laws and contact surfaces are the caller's to keep the same (callables cannot
be compared); the signature holds their reprs with callables reduced to their qualified names.

The file is a header line (the format, a space, the signature) followed by a pickle; the header is read and checked
first, so a file of another format or signature is refused by name before anything is unpickled. Past the header
the file is a pickle, and loading a pickle runs code: use only resume files you wrote yourself.
"""

from __future__ import annotations

import hashlib
import io
import os
import pickle
import platform
import sys
from pathlib import Path

import numpy as np
import scipy

FORMAT = "galerkin-explicit-resume-2"
#: the package whose every .py file (by its path below it and its bytes) enters the signature
ROOT = Path(__file__).resolve().parent
#: the longest header line read before the format is known
_HEADER_LIMIT = 256


class ResumeMismatchError(ValueError):
    """A resume file written by another version, machine or run."""


def _describe(value):
    """A repr of an input with callables reduced to their qualified names and arrays to their digest."""
    if callable(value) and not isinstance(value, type):
        return f"<callable {getattr(value, '__module__', '?')}.{getattr(value, '__qualname__', type(value).__name__)}>"
    if isinstance(value, np.ndarray):
        return f"<array {value.dtype} {value.shape} {hashlib.sha256(np.ascontiguousarray(value).tobytes()).hexdigest()}>"
    if isinstance(value, dict):
        return "{" + ", ".join(f"{_describe(k)}: {_describe(v)}" for k, v in sorted(value.items(), key=lambda i: repr(i[0]))) + "}"
    if isinstance(value, (list, tuple)):
        return "[" + ", ".join(_describe(v) for v in value) + "]"
    if hasattr(value, "__dataclass_fields__"):
        return f"{type(value).__name__}(" + ", ".join(f"{k}={_describe(getattr(value, k))}"
                                                     for k in value.__dataclass_fields__) + ")"
    return repr(value)


def signature(mesh, inputs):
    """The signature of a run: every .py file of the galerkin package, Python, NumPy, SciPy, the machine,
    OPENBLAS_CORETYPE, the mesh and the described inputs (a dict of the call's keywords)."""
    h = hashlib.sha256()
    for source in sorted(ROOT.rglob("*.py")):
        h.update(source.relative_to(ROOT).as_posix().encode() + b"\0" + source.read_bytes() + b"\0")
    for part in (sys.version, np.__version__, scipy.__version__, platform.machine(), platform.processor(),
                 os.environ.get("OPENBLAS_CORETYPE", ""), FORMAT):
        h.update(str(part).encode() + b"\0")
    h.update(np.ascontiguousarray(np.asarray(mesh.nodes, dtype=float)).tobytes())
    h.update(np.ascontiguousarray(np.asarray(mesh.tets)).tobytes())
    h.update(_describe(inputs).encode())
    return h.hexdigest()


class _Pickler(pickle.Pickler):
    def __init__(self, file, live):
        super().__init__(file, protocol=pickle.HIGHEST_PROTOCOL)
        self.live = {id(obj): name for name, obj in live.items() if obj is not None}

    def persistent_id(self, obj):
        return self.live.get(id(obj))


class _Unpickler(pickle.Unpickler):
    def __init__(self, file, live):
        super().__init__(file)
        self.live = live

    def persistent_load(self, pid):
        return self.live[pid]


def _picklable(value, live):
    try:
        _Pickler(io.BytesIO(), live).dump(value)
        return True
    except Exception:
        return False


def attributes(obj, live):
    """The picklable attributes of a live object (its others, functions and laws, are rebuilt by the setup)."""
    return {k: v for k, v in vars(obj).items() if _picklable(v, live)}


def write(path, sig, state, live):
    """Write state (a dict) atomically, after the header line, with the live objects pickled as references."""
    path = Path(path)
    buffer = io.BytesIO()
    buffer.write(f"{FORMAT} {sig}\n".encode("ascii"))
    _Pickler(buffer, live).dump(state)
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_bytes(buffer.getvalue())
    os.replace(tmp, path)


def read(path, sig, live):
    """The state of a resume file. Its header is checked before anything is unpickled: a file of another format or
    signature is refused. Unpickling runs code: a resume file must be one you wrote yourself."""
    with open(path, "rb") as fh:
        header = fh.readline(_HEADER_LIMIT)
        fmt, _, found = header.rstrip(b"\n").decode("ascii", "replace").partition(" ")
        if not header.endswith(b"\n") or fmt != FORMAT:
            raise ResumeMismatchError(f"{path}: not a resume file of this engine format (its header names "
                                      f"{fmt[:60]!r}, this engine writes {FORMAT!r})")
        if found != sig:
            raise ResumeMismatchError(f"{path}: written by another engine version, machine or run (its signature "
                                      "differs); a resume file is only for the same version, machine and inputs")
        return _Unpickler(fh, live).load()
