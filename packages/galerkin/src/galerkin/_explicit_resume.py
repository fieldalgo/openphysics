# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Private: the resume file of a long explicit-dynamics run (galerkin.explicit_dynamics3d._solve, _checkpoint=).

The integrator writes its whole loop state at a checked state, at most every given number of seconds of wall time,
and a later call with the same file resumes from there. The resumed run is bit-identical to an uninterrupted one.

The file is only for the same version, machine and run: it carries a signature of every source file of the galerkin
package, Python, NumPy, SciPy, the machine, the OpenBLAS kernel setting, the run's mesh (nodes, elements, regions and
their names, face tags, interfaces) and its inputs, and a file whose signature differs is refused.

Callables among the inputs (loads, drives, surface motions) are signed by what can be read off them: the module and
qualified name, the code (bytecode, constants and names, nested code included), the defaults, the values in the
closure, the bound object of a method, and for a callable object its type, attributes and the code of its class's methods (bases included); a
functools.partial by its function, arguments and keywords. A function's reads by name are signed too: the
module-level numbers, strings and arrays, and the functions of its own module, followed in turn. Not signed: other
module-level objects a function reads (a dict, a list, an object, a class), functions of other modules it calls,
and callables without Python code (built-ins, compiled extensions), which enter by their repr only. A run whose load
depends on one of those, changed between the two calls, is not refused: keep them the same. The signing errs the
other way too: a name the code reads as an attribute (np.pi) that is also a changed module-level number refuses a
run that would have been equal.

The file is a header line (the format, a space, the signature) followed by a pickle; the header is read and checked
first, so a file of another format or signature is refused by name before anything is unpickled. Past the header
the file is a pickle, and loading a pickle runs code: use only resume files you wrote yourself.
"""

from __future__ import annotations

import functools
import hashlib
import io
import os
import pickle
import platform
import sys
import types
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


class ResumeDamagedError(ValueError):
    """A resume file whose header is right and whose state cannot be read (cut or overwritten)."""


_SIMPLE = (type(None), bool, int, float, complex, str, bytes)


def _describe_code(code, seen):
    """The bytecode, constants (nested code described too) and names of a code object."""
    consts = [_describe_code(c, seen) if isinstance(c, types.CodeType) else _describe(c, seen) for c in code.co_consts]
    return (f"<code {code.co_qualname if hasattr(code, 'co_qualname') else code.co_name} "
            f"{hashlib.sha256(code.co_code).hexdigest()} consts=[{', '.join(consts)}] names={code.co_names!r}>")


def _describe(value, seen=None):
    """A repr of an input: arrays by their digest; callables by their code, defaults, closure and attributes
    (module docstring); containers, dataclasses and plain objects by their contents. An object met again inside
    itself is named by its type only."""
    seen = set() if seen is None else seen
    if isinstance(value, _SIMPLE) or isinstance(value, type):
        return repr(value)
    if isinstance(value, np.ndarray):
        return f"<array {value.dtype} {value.shape} {hashlib.sha256(np.ascontiguousarray(value).tobytes()).hexdigest()}>"
    if isinstance(value, np.generic):
        return repr(value)
    if id(value) in seen:
        return f"<again {type(value).__qualname__}>"
    seen = seen | {id(value)}
    if isinstance(value, dict):
        items = sorted(value.items(), key=lambda i: repr(i[0]))
        return "{" + ", ".join(f"{_describe(k, seen)}: {_describe(v, seen)}" for k, v in items) + "}"
    if isinstance(value, (list, tuple, set, frozenset)):
        parts = [_describe(v, seen) for v in value]
        return "[" + ", ".join(sorted(parts) if isinstance(value, (set, frozenset)) else parts) + "]"
    if isinstance(value, functools.partial):
        return (f"<partial {_describe(value.func, seen)} args={_describe(value.args, seen)} "
                f"keywords={_describe(value.keywords, seen)}>")
    if isinstance(value, types.MethodType):
        return f"<method {_describe(value.__func__, seen)} of {_describe(value.__self__, seen)}>"
    if isinstance(value, types.FunctionType):
        cells = [_describe(c.cell_contents, seen) if _filled(c) else "<empty>" for c in (value.__closure__ or ())]
        g = value.__globals__
        # the module-level values it reads, and the functions of its own module it calls (followed in turn)
        values = {name: g[name] for name in sorted(_names(value.__code__)) if name in g and
                  (isinstance(g[name], _VALUES) or (isinstance(g[name], types.FunctionType)
                                                    and g[name].__module__ == value.__module__))}
        return (f"<function {value.__module__}.{value.__qualname__} {_describe_code(value.__code__, seen)} "
                f"defaults={_describe(value.__defaults__, seen)} kwdefaults={_describe(value.__kwdefaults__, seen)} "
                f"closure=[{', '.join(cells)}] globals={_describe(values, seen)}>")
    if hasattr(value, "__dataclass_fields__"):
        return f"{type(value).__qualname__}(" + ", ".join(f"{k}={_describe(getattr(value, k), seen)}"
                                                          for k in value.__dataclass_fields__) + ")"
    # a callable object: the Python functions of its class and bases (its __call__ and the methods it calls)
    methods = ({f"{k.__qualname__}.{name}": f for k in type(value).__mro__ if k is not object
                for name, f in vars(k).items() if isinstance(f, types.FunctionType)} if callable(value) else {})
    code = f" methods={_describe(methods, seen)}" if methods else ""
    if hasattr(value, "__dict__"):
        return f"<{type(value).__module__}.{type(value).__qualname__} {_describe(vars(value), seen)}{code}>"
    if hasattr(value, "__slots__"):
        slots = [k for k in value.__slots__ if hasattr(value, k)]
        return f"<{type(value).__qualname__} {_describe({k: getattr(value, k) for k in slots}, seen)}{code}>"
    return f"<unsigned {type(value).__qualname__} {value!r}>"


#: the module-level values a function reads that are signed with it: plain numbers, strings and arrays
_VALUES = (bool, int, float, complex, str, bytes, np.ndarray, np.generic)


def _names(code):
    """The global names a code object and its nested code read."""
    out = set(code.co_names)
    for c in code.co_consts:
        if isinstance(c, types.CodeType):
            out |= _names(c)
    return out


def _filled(cell):
    try:
        cell.cell_contents
        return True
    except ValueError:
        return False


def _mesh(mesh):
    """The mesh's public contents (nodes, elements, regions and names, tags, interfaces), described."""
    return _describe({k: v for k, v in vars(mesh).items() if not k.startswith("_")})


def signature(mesh, inputs):
    """The signature of a run: every .py file of the galerkin package, Python, NumPy, SciPy, the machine,
    OPENBLAS_CORETYPE, the mesh's contents and the described inputs (a dict of the call's keywords)."""
    h = hashlib.sha256()
    for source in sorted(ROOT.rglob("*.py")):
        h.update(source.relative_to(ROOT).as_posix().encode() + b"\0" + source.read_bytes() + b"\0")
    for part in (sys.version, np.__version__, scipy.__version__, platform.machine(), platform.processor(),
                 os.environ.get("OPENBLAS_CORETYPE", ""), FORMAT):
        h.update(str(part).encode() + b"\0")
    h.update(np.ascontiguousarray(np.asarray(mesh.nodes, dtype=float)).tobytes())
    h.update(np.ascontiguousarray(np.asarray(mesh.tets)).tobytes())
    h.update(_mesh(mesh).encode())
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
                                      "differs); a resume file is only for the same version, machine and inputs "
                                      "(not signed: module-level dicts, lists, objects and classes a load reads, "
                                      "functions of other modules it calls, and compiled callables)")
        try:
            return _Unpickler(fh, live).load()
        except (EOFError, pickle.UnpicklingError, ValueError, TypeError, AttributeError, KeyError, IndexError) as exc:
            raise ResumeDamagedError(f"{path}: the resume file is damaged (its header is right but its state cannot "
                                     f"be read: {type(exc).__name__}); delete it to start the run afresh") from exc
